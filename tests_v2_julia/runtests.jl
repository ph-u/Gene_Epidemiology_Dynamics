# runtests.jl — NFDS Julia model unit tests
# Mirrors the three R test categories:
#   test-src   → @testset "func"   (utility functions)
#   test-nfds  → @testset "nfds"   (simulation properties)
#   test-model → @testset "model"  (ABC-SMC orchestration)
#
# Run with (from the repository root):
#   julia --project=src_v2_julia --threads 4 tests_v2_julia/runtests.jl

using Test, Random, Statistics, Distributions, DataFrames, CSV, JLD2

# Single include: model.jl chains model → nfds → func via @isdefined guards.
# Including all three separately would redefine the ModelState struct,
# which is a hard error in Julia ("cannot redefine constant ModelState").
# (2026-12-01) path updated: the Julia model now lives in src_v2_julia/.
include(joinpath(@__DIR__, "..", "src_v2_julia", "model.jl"))

# ─── Fixture builder ───────────────────────────────────────────────────────────
# Small synthetic dataset: 3 demes, 2 vaccines, 4 genotypes, 6 gene loci.
# Mirrors the R helper-fixture.R fixture (nD=3, nVac=2, 4 lineages, k=1200).

function make_fixture()
    dir = mktempdir()

    # Four genotypes: G1..G4 are lineage markers (one-hot).
    # G5, G6 are accessory genes carried by multiple lineages.
    # VT1 targets lineage 1 only; VT2 targets lineages 1 and 2.
    nLin = 4
    vt1  = [1,0,0,0];  vt2 = [1,1,0,0]
    sc   = [1,2,3,4]
    # gene pattern per lineage
    genes = [1 0 0 0 1 0;   # lineage 1
             0 1 0 0 0 1;   # lineage 2
             0 0 1 0 1 0;   # lineage 3
             0 0 0 1 0 1]   # lineage 4

    times   = [-6, 0, 6, 12]
    # counts per lineage per timepoint (vaccine reduces VT types over time)
    mix_lin = [[2,2,2,2], [2,2,2,2], [1,2,3,2], [1,1,3,3]]
    n_deme  = 3

    rows = []
    for (ti, t) in enumerate(times)
        counts = mix_lin[ti]
        for d in 1:n_deme
            for (lin, c) in enumerate(counts)
                for _ in 1:c
                    push!(rows, (Time=t, Deme="d$d", Age=rand(6:60),
                                 VT1=vt1[lin], VT2=vt2[lin], SC=sc[lin],
                                 G1=genes[lin,1], G2=genes[lin,2],
                                 G3=genes[lin,3], G4=genes[lin,4],
                                 G5=genes[lin,5], G6=genes[lin,6]))
                end
            end
        end
    end
    df = DataFrame(rows)
    CSV.write(joinpath(dir, "data.tsv"), df; delim='\t')

    roll = DataFrame(Deme=["d1","d1","d2","d2","d3"],
                     Vaccine=["VT1","VT2","VT1","VT2","VT1"],
                     StartMonth=[0, 6, 3, 9, 9],
                     AgeWindow=[24,24,24,24,24],
                     Uptake=[1.0,0.8,1.0,0.7,1.0])
    CSV.write(joinpath(dir, "rollout.tsv"), roll; delim='\t')

    cfg = DataFrame(Type=["data","rollout","population","percentage initial infected"],
                    Value=[joinpath(dir,"data.tsv"), joinpath(dir,"rollout.tsv"), "1200", "25"],
                    Note=["","","",""])
    CSV.write(joinpath(dir, "input.csv"), cfg)

    return dir
end

# Helper: build a small ModelState from the fixture
function fixture_state(dir::String)
    Random.seed!(42)
    build_state(joinpath(dir, "input.csv"))
end

# Default parameter vector for the fixture: the middle of every prior range.
# (2026-12-01) θ is now in the units of the v2-R prior (see nfds.jl), so the
# middle of [0,1] would put fSelected / wSelected outside their priors.
function default_θ(nD::Int, nV::Int)
    lo, hi = prior_bounds(nD, nV)
    return (lo .+ hi) ./ 2
end

# Rows of the summary statistic that belong to vaccine-type classes.
vt_rows(s) = [any(s.VTmat[g, v] > 0 for v in 1:s.nV) for g in 1:s.nG]
function vt_class_rows(s)
    vtc = falses(s.n_class)
    for g in 1:s.nG;  vt_rows(s)[g] && (vtc[s.class_idx[g]] = true);  end
    return repeat(vtc, s.nD)
end

# ══════════════════════════════════════════════════════════════════════════════
# TEST GROUP 1 — FUNC (mirrors R's test-src.R)
# ══════════════════════════════════════════════════════════════════════════════
@testset "func" begin

    @testset "read_cfg" begin
        tmp = tempname() * ".csv"
        write(tmp, "Type,Value,Note\npopulation,800000,hosts\nrollout,../data/pp-roll.tsv,\n")
        @test read_cfg(tmp, "population") == "800000"
        @test read_cfg(tmp, "rollout")    == "../data/pp-roll.tsv"
        @test isnothing(read_cfg(tmp, "no_such_key"))
        rm(tmp)
    end

    @testset "jsd — mathematical properties" begin
        # Identical distributions → 0
        @test isapprox(jsd([1.0,2.0,3.0], [1.0,2.0,3.0]), 0.0; atol=1e-10)
        # Completely disjoint → log(2)
        @test isapprox(jsd([1.0,0.0], [0.0,1.0]), log(2); atol=1e-10)
        # Symmetry: JSD(p,q) == JSD(q,p)
        p, q = [3.0,1.0,4.0], [1.0,2.0,3.0]
        @test isapprox(jsd(p, q), jsd(q, p); atol=1e-10)
        # Scale-invariant: only proportions matter
        @test isapprox(jsd([1.0,2.0], [2.0,4.0]), 0.0; atol=1e-10)
        # Non-negative
        @test jsd(rand(5), rand(5)) >= 0.0
        # Empty column → NaN
        @test isnan(jsd([0.0,0.0], [1.0,2.0]))
        @test isnan(jsd([1.0,2.0], [0.0,0.0]))
    end

    @testset "total_jsd" begin
        m = abs.(randn(4, 3)) .+ 0.1
        @test isapprox(total_jsd(m, m), 0.0; atol=1e-9)
        @test total_jsd(m, m) >= 0.0
        # An all-zero column is penalised with log(2)
        obs = copy(m);  obs[:, 2] .= 0
        sim = copy(m)
        d   = total_jsd(sim, obs)
        @test isfinite(d) && d > 0
    end

    @testset "wt_sample" begin
        ws = [0.1, 0.5, 0.4]
        s  = wt_sample(ws, 10_000)
        @test all(1 .<= s .<= 3)                     # all indices are valid
        # Category 2 (weight 0.5) should dominate
        @test count(==(2), s) > count(==(1), s)
        @test count(==(2), s) > count(==(3), s)
        # Single-element pool always returns 1
        @test all(wt_sample([1.0], 5) .== 1)
    end

end   # @testset "func"

# ══════════════════════════════════════════════════════════════════════════════
# TEST GROUP 2 — NFDS (mirrors R's test-nfds.R and the setup checks of test-model.R)
# (2026-12-01) rewritten for the alignment with v2-R: the summary statistic is
# now (VT profile ; SC) × deme counts of an nObs-sized sample, θ uses prior
# units, and the model follows src_v2_r/setup.r + nfds.r.
# ══════════════════════════════════════════════════════════════════════════════
@testset "nfds" begin

    dir   = make_fixture()
    state = fixture_state(dir)
    nD, nV, nG, nC = state.nD, state.nV, state.nG, state.n_class
    nT    = length(state.eqm_dates)
    θ_def = default_θ(nD, nV)
    nmw   = nD * (nD - 1)
    iMW   = N_BASE .+ (1:nmw)                 # mWithin positions in θ (N_BASE = 8)
    iVS   = N_BASE + nmw .+ (1:nV)            # vSelected positions in θ
    iA, iX, iL = 6, 7, 8                      # paretoAlpha, x_m, lambdaC_q

    @testset "build_state — dimensions" begin
        @test state.nD == 3
        @test state.nV == 2
        @test state.nG >= 2
        @test size(state.G0)      == (nG, state.nL)
        @test size(state.VTmat)   == (nG, nV)
        @test size(state.mIg0)    == (nC * nD, nT)
        @test size(state.nObs)    == (nT, nD)
        @test size(state.eqm_pre) == (state.nL, nD)
        @test size(state.mP0)     == (nG, nD)
        @test size(state.vstart)  == (nV, nD)
        @test size(state.a_prob)  == (length(state.a_lev), nD)
        @test length(state.class_idx) == nG && all(1 .<= state.class_idx .<= nC)
    end

    @testset "build_state — biological constraints" begin
        @test all(x -> x ∈ (0.0, 1.0), state.G0)
        @test all(x -> x ∈ (0.0, 1.0), state.VTmat)
        @test isapprox(sum(state.dProp), 1.0; atol=1e-9)
        @test all(isapprox.(sum(state.mP0; dims=1), 1.0; atol=1e-8))
        @test all(isapprox.(sum(state.a_prob; dims=1), 1.0; atol=1e-8))
        @test all(0.0 .<= state.eqm_pre .<= 1.0)
        @test all((state.vstart .>= 0) .| isinf.(state.vstart))
    end

    @testset "locus filter keeps 5–95 % genes of the PRE-vaccine window" begin
        # [= R test-model "the frequency filter uses the PRE-vaccine window"]
        @test all(0.05 .< state.eqm_glb .< 0.95)
    end

    @testset "strongest-NFDS loci = smallest deviation statistic (as v1/v2-R)" begin
        L = state.nL;  strong = state.sel_rank[1:floor(Int, L * 0.25)]
        rest = setdiff(1:L, strong)
        isempty(strong) || isempty(rest) ||
            @test maximum(state.strength[strong]) <= minimum(state.strength[rest])
        @test issorted(state.strength[state.sel_rank])
    end

    @testset "immigrant pool is SC-balanced within each deme" begin
        # every SC present in a deme gets the same total probability
        for d in 1:nD
            tot = Dict{String, Float64}()
            for g in 1:nG
                state.mP0[g, d] > 0 && (tot[state.sc[g]] = get(tot, state.sc[g], 0.0) + state.mP0[g, d])
            end
            v = collect(values(tot))
            @test all(isapprox.(v, 1 / length(v); atol=1e-12))
        end
    end

    @testset "deme sizes partition k; start at 'percentage initial infected'" begin
        @test isapprox(sum(state.kD), state.k)
        @test state.n_init == max.(1, round.(Int, state.kD .* 0.25))   # fixture: 25 %
    end

    @testset "observed statistic matches the isolate counts" begin
        @test vec(sum(state.mIg0; dims=1)) == vec(sum(state.nObs; dims=2))
        for d in 1:nD
            blk = ((d-1)*nC+1):(d*nC)
            @test vec(sum(state.mIg0[blk, :]; dims=1)) == state.nObs[:, d]
        end
    end

    @testset "simulate — shape, and each column samples exactly nObs per deme" begin
        # [= R "each column samples exactly n_t individuals, stratified by deme"]
        Random.seed!(4)
        r = simulate(θ_def, state)
        @test !isnothing(r)
        @test size(r) == (nC * nD, nT)
        @test all(r .>= 0)
        for d in 1:nD
            blk = ((d-1)*nC+1):(d*nC)
            @test vec(sum(r[blk, :]; dims=1)) == state.nObs[:, d]
        end
    end

    @testset "simulate — deterministic under same seed" begin
        Random.seed!(99);  a = simulate(θ_def, state)
        Random.seed!(99);  b = simulate(θ_def, state)
        @test a == b
    end

    @testset "zero uptake is identical to zero efficacy" begin
        s0 = deepcopy(state);  s0.u_pt .= 0
        θ_hi = copy(θ_def);  θ_hi[iVS] .= 0.9
        θ_no = copy(θ_def);  θ_no[iVS] .= 0.0
        Random.seed!(8);  a = simulate(θ_hi, s0)
        Random.seed!(8);  b = simulate(θ_no, state)
        @test a == b
    end

    @testset "hosts older than every age window are never covered" begin
        # every host is 1000 months old: older than any window when each vaccine began
        s0 = deepcopy(state);  s0.a_lev .= 1000.0
        θ_hi = copy(θ_def);  θ_hi[iVS] .= 0.9
        θ_no = copy(θ_def);  θ_no[iVS] .= 0.0
        Random.seed!(9);  a = simulate(θ_hi, s0)
        Random.seed!(9);  b = simulate(θ_no, s0)
        @test a == b
    end

    @testset "stronger vaccine selection lowers the final vaccine-type fraction" begin
        θ_hi = copy(θ_def);  θ_hi[iVS] .= 1.0
        θ_lo = copy(θ_def);  θ_lo[iVS] .= 0.0
        for θ in (θ_hi, θ_lo);  θ[iMW] .= 0.0;  θ[4] = 0.0;  end
        rows = vt_class_rows(state)
        frac(r) = sum(r[rows, end]) / max(1, sum(r[:, end]))
        hi = Float64[];  lo = Float64[]
        for sd in 1:20
            Random.seed!(sd);  r = simulate(θ_hi, state);  isnothing(r) || push!(hi, frac(r))
            Random.seed!(sd);  r = simulate(θ_lo, state);  isnothing(r) || push!(lo, frac(r))
        end
        @test !isempty(hi) && !isempty(lo)
        @test mean(hi) < mean(lo)
    end

    @testset "mWithin moves hosts between demes" begin
        θa = copy(θ_def);  θa[iMW] .= 0.0;  θa[4] = 0.0
        θb = copy(θ_def);  θb[iMW] .= 0.8;  θb[4] = 0.0
        Random.seed!(1);  a = simulate(θa, state)
        Random.seed!(1);  b = simulate(θb, state)
        @test !isequal(a, b)
    end

    # ── Added 2026-12-08: shared C core, Pareto transmission, x_m, strain ceiling ──
    @testset "same explicit seed gives the identical run (C core is deterministic)" begin
        buf1 = alloc_sim_buffer(state);  buf2 = alloc_sim_buffer(state)
        c1, d1 = sim_core!(θ_def, state, buf1; obs = true, seed = UInt64(42))
        c2, d2 = sim_core!(θ_def, state, buf2; obs = true, seed = UInt64(42))
        @test c1 == c2 && d1 == d2 && buf1.result == buf2.result
    end

    @testset "heavier Pareto tail (small paretoAlpha) means more bacteria transmit nothing" begin
        # Same mean λ, but with W ~ Pareto most bacteria get a small W:
        # P(no offspring) = E[exp(−λW)] ≥ exp(−λ) (Jensen), more so for small α.
        # Averaged over several seeds: a very heavy tail can make a single small
        # fixture run die out (and the fixture's host ages are not seeded).
        function p_zero(α)
            out = Float64[]
            for sd in 1:8
                θ = copy(θ_def);  θ[iA] = α;  θ[iX] = 0.0;  θ[iMW] .= 0.0
                buf = alloc_sim_buffer(state);  rec = SimRecord(10^7)
                Random.seed!(sd);  simulate!(θ, state, buf; rec = rec) || continue
                months = state.n_gen - state.t_min
                push!(out, length(rec.h_hid) / (months * length(rec.f_hid)))  # clearances per bacterium-month (≈)
            end
            return out
        end
        heavy, poisson = p_zero(1.1), p_zero(Inf)
        @test length(heavy) >= 3 && length(poisson) >= 3
        @test mean(heavy) > mean(poisson) + 0.1
        @test_throws ArgumentError simulate(setindex!(copy(θ_def), 1.0, iA), state)   # α must be > 1
    end

    @testset "x_m: immunity clears bacteria before they transmit" begin
        function hist(xm)
            θ = copy(θ_def);  θ[iX] = xm
            buf = alloc_sim_buffer(state);  rec = SimRecord(10^7)
            Random.seed!(4);  ok = simulate!(θ, state, buf; rec = rec)
            return ok, rec
        end
        ok0, r0 = hist(0.0);  ok5, r5 = hist(0.5)
        @test ok0 && ok5
        @test !any(r0.h_imm)                         # x_m = 0: never cleared by immunity
        @test 0.2 < mean(r5.h_imm) < 0.95            # x_m = 0.5: a large share of clearances
        ok1, _ = hist(1.0)
        @test !ok1                                   # x_m = 1: nobody transmits, the run fails
    end

    @testset "lambdaC_q → λ_c is the Poisson(2) quantile (R qpois)" begin
        for q in 0.01:0.07:0.99
            @test lambda_c(q) == quantile(Poisson(2), q)
        end
        @test lambda_c(0.0) == 0.0
    end

    @testset "strain ceiling: hosts never exceed it; λ_c = 0 allows one strain" begin
        function run(lq)
            θ = copy(θ_def);  θ[5] = 0.9;  θ[iL] = lq       # coInf high: many landings
            buf = alloc_sim_buffer(state);  rec = SimRecord()
            Random.seed!(5);  simulate!(θ, state, buf; rec = rec) || return nothing
            return rec
        end
        for lq in (0.0, 0.5, 0.99)
            r = run(lq);  @test r !== nothing
            r === nothing && continue
            @test all(r.f_nstr .<= r.f_cap)                # the ceiling holds
            @test all(r.f_cap .>= 1)
            strains = Dict{Int64, Set{Int32}}()            # f_nstr = distinct genotypes per host
            for i in eachindex(r.f_hid);  push!(get!(strains, r.f_hid[i], Set{Int32}()), r.f_geno[i]);  end
            @test all(r.f_nstr[i] == length(strains[r.f_hid[i]]) for i in eachindex(r.f_hid))
            if lq == 0.0
                @test all(r.f_cap .== 1) && all(r.f_nstr .== 1)   # λ_c = 0: no co-infection
                @test sum(r.blocked) > 0                          # new strains were blocked
            else
                @test maximum(r.f_nstr) >= 2
            end
        end
    end

    @testset "early rejection never changes an acceptable run" begin
        buf = alloc_sim_buffer(state)
        for sd in 1:6
            θ = copy(θ_def);  θ[1] = sd / 7
            _, full = sim_core!(θ, state, buf; obs = true, seed = UInt64(sd))
            for eps in (full / 2, full * 1.01, Inf)
                _, d = sim_core!(θ, state, buf; obs = true, eps = eps, seed = UInt64(sd))
                full < eps ? (@test d == full) : (@test d >= eps)
            end
        end
    end

    @testset "each deme is regulated to its own share of k" begin
        # [= R "each deme is regulated to its own share of kappa"]
        # coInf = 0: no landings, so no bursts are blocked by strain ceilings
        # (blocking removes bacteria and lowers the equilibrium below K).
        # x_m = 0: immunity clearance also lowers it, to ≈ (1 − x_m)·K_d (next test).
        θ = copy(θ_def);  θ[iMW] .= 0.0;  θ[4] = 0.0;  θ[5] = 0.0;  θ[iX] = 0.0
        buf = alloc_sim_buffer(state);  rec = SimRecord()
        Random.seed!(7);  ok = simulate!(θ, state, buf; rec = rec)
        @test ok
        n_d = [count(==(d), rec.f_deme) for d in 1:nD]
        @test all(isapprox.(n_d ./ state.kD, 1.0; atol = 0.3))
    end

    @testset "immunity clearance x_m shrinks each deme to ≈ (1 − x_m) of its share" begin
        # E[N(t+1)] = (1 − x_m)·(1 − m)·K_d·mean(F·V): the density term K_d/N_d
        # cancels N but not (1 − x_m), so the equilibrium scales with (1 − x_m).
        θ = copy(θ_def);  θ[iMW] .= 0.0;  θ[4] = 0.0;  θ[5] = 0.0;  θ[iX] = 0.5
        ratios = Float64[]
        for sd in 1:8
            buf = alloc_sim_buffer(state);  rec = SimRecord(1)
            Random.seed!(sd);  simulate!(θ, state, buf; rec = rec) || continue
            push!(ratios, length(rec.f_hid) / sum(state.kD))
        end
        @test length(ratios) >= 5
        @test isapprox(median(ratios), 0.5; atol = 0.15)
    end

    @testset "popRunaway (10 × k) rejects a run" begin
        # [= R "popRunaway rejects a run"]: carrying capacity per deme raised to
        # 20 × k, so the first month's offspring already exceed 10 × k.
        # x_m = 0: every bacterium may transmit (with x_m > 0 fewer offspring are drawn)
        s0 = deepcopy(state);  s0.kD .*= 20
        θ = copy(θ_def);  θ[iX] = 0.0
        Random.seed!(3)
        @test isnothing(simulate(θ, s0))
    end

    @testset "population cap holds with and without co-infection" begin
        K = state.k
        function sizes(ci)
            out = Float64[];  buf = alloc_sim_buffer(state);  rec = SimRecord()
            for sd in 1:20
                θ = copy(θ_def);  θ[5] = ci
                Random.seed!(sd)
                simulate!(θ, state, buf; rec = rec) && push!(out, length(rec.f_hid) / K)
            end
            return out
        end
        p, nb = sizes(0.0), sizes(0.9)
        @test length(p) >= 10 && length(nb) >= 10
        @test all(p .< 11) && all(nb .< 11)            # never above 10 × k + immigrants
        @test abs(median(p) - median(nb)) < 0.5        # blocking shifts the size only a little
    end

    @testset "co-infection puts several genotypes in a host only when coInf > 0" begin
        # [= R test-nfds "co-infection merges hosts across genotypes only when coInf > 0"]
        function max_geno_per_host(ci)
            θ = copy(θ_def);  θ[5] = ci;  θ[iMW] .= 0.0
            buf = alloc_sim_buffer(state);  rec = SimRecord()
            Random.seed!(11);  simulate!(θ, state, buf; rec = rec) || return missing
            seen = Dict{Int64, Set{Int32}}()
            for i in eachindex(rec.f_hid)
                push!(get!(seen, rec.f_hid[i], Set{Int32}()), rec.f_geno[i])
            end
            return maximum(length.(values(seen)))
        end
        @test max_geno_per_host(0.0) == 1
        m = max_geno_per_host(0.8)
        @test !ismissing(m) && m >= 2
    end

    @testset "co-infection never puts bacteria from two demes in one host" begin
        # [= R test-nfds "co-infection never puts bacteria from two demes in one host"]
        # Model owner's decision (2026-12-01): merges pair parents of the same
        # deme only, so bacteria cross demes only with their host or as immigrants.
        @test nD > 1
        function per_host(hids, vals)
            seen = Dict{Int64, Set{Int32}}()
            for i in eachindex(hids);  push!(get!(seen, hids[i], Set{Int32}()), vals[i]);  end
            return maximum(length.(values(seen)))
        end
        n_ok = 0
        for mw in (0.0, 0.1), sd in 1:3
            θ = copy(θ_def);  θ[5] = 0.9;  θ[iMW] .= mw
            buf = alloc_sim_buffer(state);  rec = SimRecord()
            Random.seed!(20 + sd);  simulate!(θ, state, buf; rec = rec) || continue
            n_ok += 1
            @test per_host(rec.f_hid, rec.f_deme) == 1      # one deme per host
            @test per_host(rec.h_hid, rec.h_deme) == 1      # also in the history book
            @test per_host(rec.f_hid, rec.f_geno) >= 2      # co-infection still happens
        end
        @test n_ok >= 4
    end

    @testset "SimRecord keeps the history book and final population" begin
        buf = alloc_sim_buffer(state);  rec = SimRecord(5)
        Random.seed!(6);  ok = simulate!(θ_def, state, buf; rec = rec)
        @test ok
        months = state.n_gen - state.t_min
        @test 0 < length(rec.h_hid) <= 5 * months           # ≤ max_hist per month
        @test all(rec.h_tclr .- rec.h_tinf .== 1)            # one generation per month
        @test all(1 .<= rec.h_geno .<= nG) && all(1 .<= rec.h_deme .<= nD)
        @test all(rec.h_ncoinf .>= 1)
        @test length(rec.f_hid) == length(rec.f_geno) == length(rec.f_ncoinf)
        @test rec.f_tinf == state.n_gen
        # the counts of the final population per host match nCoInf
        cnt = Dict{Int64, Int}();  for h in rec.f_hid;  cnt[h] = get(cnt, h, 0) + 1;  end
        @test all(rec.f_ncoinf[i] == cnt[rec.f_hid[i]] for i in eachindex(rec.f_hid))
    end

    @testset "abc_distance — range and validity" begin
        Random.seed!(2)
        d = abc_distance(θ_def, state)
        @test isfinite(d) && 0.0 <= d <= nT * log(2)
    end

    @testset "nfds_distance — worst value on an empty column (= R nfds_jsd)" begin
        obs = Float64.(state.mIg0);  sim = copy(obs);  sim[:, 1] .= 0
        @test nfds_distance(sim, obs) == nT * log(2)
        @test isapprox(nfds_distance(obs, obs), 0.0; atol = 1e-12)
    end

    @testset "abc_distance — worst value when the run fails" begin
        s0 = deepcopy(state);  s0.kD .*= 20
        θ = copy(θ_def);  θ[iX] = 0.0
        Random.seed!(3)
        @test abc_distance(θ, s0) == nT * log(2)
    end

    @testset "re-used buffers do not leak state between simulations" begin
        buf = alloc_sim_buffer(state)
        Random.seed!(5);  fresh = simulate(θ_def, state)
        θ_other = copy(θ_def);  θ_other[2] = 0.2;  θ_other[5] = 0.9
        Random.seed!(6);  simulate!(θ_other, state, buf; rec = SimRecord())
        Random.seed!(5);  ok = simulate!(θ_def, state, buf)
        @test ok == !isnothing(fresh)
        ok && @test buf.result == fresh
    end

    @testset "BufferPool never hands one buffer to two simulations" begin
        pool  = BufferPool(state, 2)
        inuse = Threads.Atomic{Int}(0);  worst = Threads.Atomic{Int}(0)
        seen  = Base.IdSet{Any}();  lk = ReentrantLock()
        Threads.@threads for i in 1:16
            with_buffer(pool) do buf
                n = Threads.atomic_add!(inuse, 1) + 1
                Threads.atomic_max!(worst, n)
                lock(lk) do; push!(seen, buf); end
                yield()
                Threads.atomic_sub!(inuse, 1)
            end
        end
        @test worst[] <= 2
        @test length(seen) == 2
    end

    @testset "state cache round-trips and ignores old versions" begin
        p = tempname() * ".jld2"
        save_state(p, state)
        s2 = load_state(p)
        @test s2.mIg0 == state.mIg0 && s2.sel_rank == state.sel_rank
        jldsave(p; state = 1)                       # an old-format file
        @test isnothing(load_state(p))
        rm(p)
    end

    rm(dir; recursive = true)

end   # @testset "nfds"

# ══════════════════════════════════════════════════════════════════════════════
# TEST GROUP 3 — MODEL (mirrors R's test-model.R and BRREWABC's algorithm)
# ══════════════════════════════════════════════════════════════════════════════
@testset "model" begin

    @testset "param_names and prior_bounds match the v2-R prior" begin
        nD, nV = 3, 2
        pn = param_names(nD, nV)
        @test length(pn) == 8 + nD*(nD-1) + nV
        @test pn[1:8] == ["propStrong", "fSelected", "wSelected", "migration", "coInf",
                          "paretoAlpha", "x_m", "lambdaC_q"]
        for d1 in 1:nD, d2 in 1:nD
            d1 == d2 || @test "mWithin_$(d1)_$(d2)" ∈ pn
        end
        @test pn[end-nV+1:end] == ["vSelected1", "vSelected2"]
        lo, hi = prior_bounds(nD, nV)
        @test (lo[2], hi[2]) == (1e-6, 0.22)        # fSelected
        @test (lo[3], hi[3]) == (1e-6, 0.15)        # wSelected
        @test (lo[6], hi[6]) == (1.05, 5.0)          # paretoAlpha
        @test all(lo[[1; 4; 5; 7:end]] .== 0) && all(hi[[1; 4; 5; 7:end]] .== 1)
    end

    @testset "sample_prior stays inside the prior" begin
        lo, hi = prior_bounds(3, 2)
        for _ in 1:50
            θ = sample_prior(lo, hi)
            @test all(lo .<= θ .<= hi)
        end
    end

    @testset "lhs_prior uses every slice of every parameter exactly once" begin
        lo, hi = prior_bounds(2, 1);  n = 40
        X = lhs_prior(n, lo, hi)
        @test size(X) == (n, length(lo))
        for j in axes(X, 2)
            slot = floor.(Int, (X[:, j] .- lo[j]) ./ (hi[j] - lo[j]) .* n)
            @test sort(slot) == 0:n-1
        end
    end

    @testset "perturb stays inside the prior, even from the edge" begin
        lo, hi = prior_bounds(2, 1);  sd = (hi .- lo) ./ 3
        for θ in (lo, hi, (lo .+ hi) ./ 2), _ in 1:20
            x = perturb(θ, sd, lo, hi)
            @test all(lo .<= x .<= hi)
        end
        @test perturb((lo .+ hi) ./ 2, sd, lo, hi) != (lo .+ hi) ./ 2
    end

    @testset "log_weight equals BRREWABC's computeWeight formula" begin
        # independent, direct (non-log) implementation of computeWeight
        lo = [0.0, 1e-6];  hi = [1.0, 0.22]
        P  = [0.2 0.10; 0.5 0.05; 0.7 0.20];  w = [0.2, 0.5, 0.3];  sd = [0.1, 0.05]
        x  = [0.4, 0.12]
        num = prod(1 ./ (hi .- lo))
        den = sum(w[i] * prod(pdf(Normal(P[i, j], sd[j]), x[j]) for j in 1:2) for i in 1:3)
        @test isapprox(exp(log_weight(x, P, log.(w), sd, lo, hi)), num / den; rtol = 1e-10)
    end

    @testset "empirical_sd = per-parameter sd (0.01 for a single particle)" begin
        P = [0.1 1.0; 0.3 3.0; 0.5 5.0]
        @test empirical_sd(P) ≈ [0.2, 2.0]
        @test empirical_sd(P[1:1, :]) == [0.01, 0.01]
    end

    @testset "setup has no side effects on the data folder" begin
        dir    = make_fixture()
        before = readdir(dir)
        _      = fixture_state(dir)
        @test Set(before) == Set(readdir(dir))
        rm(dir; recursive = true)
    end

    @testset "run_abc_smc follows BRREWABC and writes its files; export writes model.r's tables" begin
        dir   = make_fixture()
        state = fixture_state(dir)
        out   = mktempdir()
        acc   = redirect_stdout(devnull) do
            run_abc_smc(state, 1; n_particles = 12, max_gen = 3, eps_min = 0.0, out_dir = out)
        end
        pn  = param_names(state.nD, state.nV)
        lo, hi = prior_bounds(state.nD, state.nV)
        csv = joinpath(out, "res", "csv")
        for f in ("all_accepted_particles.csv", "last_accepted_particles.csv",
                  "thresholds.csv", "lhs_for_first_gen.csv")
            @test isfile(joinpath(csv, f))
        end
        all_acc = CSV.read(joinpath(csv, "all_accepted_particles.csv"), DataFrame)
        @test names(all_acc) == ["gen"; "model"; pn; "pWeight"; "dist1"]
        @test nrow(all_acc) == nrow(acc)
        @test all(lo' .<= Matrix(all_acc[:, pn]) .<= hi')
        for g in unique(all_acc.gen)
            sub = all_acc[all_acc.gen .== g, :]
            @test nrow(sub) == 12
            @test isapprox(sum(sub.pWeight), 1.0; atol = 1e-9)
        end
        @test all(all_acc.pWeight[all_acc.gen .== 1] .≈ 1 / 12)      # generation 1: equal weights
        thr = CSV.read(joinpath(csv, "thresholds.csv"), DataFrame)
        for row in eachrow(thr)                                       # later gens: distance < ε
            @test all(all_acc.dist1[all_acc.gen .== row.gen] .< row.dist1)
        end
        # ε of generation g+1 = 90 % quantile of generation g's distances
        if nrow(thr) >= 1
            g = thr.gen[1]
            @test thr.dist1[1] ≈ quantile(all_acc.dist1[all_acc.gen .== g - 1], 0.9)
        end

        # posterior export (= model.r): one file set per particle that re-ran
        path = redirect_stdout(devnull) do
            export_posterior(state, acc, 1, out)
        end
        gt = CSV.read(path, DataFrame)
        @test all(["row", "tag", "SC", "VT1", "VT2", "finalCount", "particle", "seed",
                   "n_d1", "n_d2", "n_d3"] .∈ Ref(names(gt)))
        @test gt.finalCount == gt.n_d1 .+ gt.n_d2 .+ gt.n_d3
        for sP in unique(gt.seed)
            @test isfile(joinpath(out, "nfdsG_$sP.jld2"))
            @test isfile(joinpath(out, "nfdsHHist_$sP.csv"))
            @test isfile(joinpath(out, "nfdsHostState_$sP.csv.gz"))
        end
        sP = first(unique(gt.seed))                                   # new columns (2026-12-08)
        @test "clrImm" ∈ names(CSV.read(joinpath(out, "nfdsHHist_$sP.csv"), DataFrame))
        hs = CSV.read(joinpath(out, "nfdsHostState_$sP.csv.gz"), DataFrame)
        @test all(["nStrain", "strainCap"] .∈ Ref(names(hs))) && all(hs.nStrain .<= hs.strainCap)
        g  = JLD2.load(joinpath(out, "nfdsG_$sP.jld2"))
        @test haskey(g, "blocked") && "lambdaC" ∈ names(g["par"])
        rm(out; recursive = true);  rm(dir; recursive = true)
    end

    @testset "run_abc_smc is reproducible for a seed, whatever the thread timing" begin
        dir   = make_fixture()
        state = fixture_state(dir)
        a = redirect_stdout(devnull) do
            run_abc_smc(state, 7; n_particles = 8, max_gen = 2, eps_min = 0.0, out_dir = mktempdir())
        end
        b = redirect_stdout(devnull) do
            run_abc_smc(state, 7; n_particles = 8, max_gen = 2, eps_min = 0.0, out_dir = mktempdir(), batch = 3)
        end
        @test a.dist1[a.gen .== 1] == b.dist1[b.gen .== 1]     # same LHS and per-simulation seeds
        rm(dir; recursive = true)
    end

    # ── Added 2026-12-08: good-region pilot and stopping rule ──────────────────
    @testset "pilot_good_region returns an ordered region and writes its files" begin
        dir   = make_fixture();  state = fixture_state(dir);  out = mktempdir()
        g = redirect_stdout(devnull) do
            pilot_good_region(state, 1; n0 = 40, n_pre = 10, n_round = 10, reps_score = 2,
                              max_rounds = 3, n_cand = 2, cand_reps = 3, n_reps = 8, csv_dir = out)
        end
        @test 0 <= g.lo <= g.hi <= length(state.eqm_dates) * log(2)
        @test length(g.reps) == 8 && g.lo ≈ quantile(g.reps, 0.05) && g.hi ≈ quantile(g.reps, 0.95)
        @test isfile(joinpath(out, "pilot_good_region.csv")) && isfile(joinpath(out, "pilot_points.csv"))
        rm(out; recursive = true);  rm(dir; recursive = true)
    end

    @testset "with a good region the final ε is clamped inside it and the fit stops there" begin
        dir = make_fixture();  state = fixture_state(dir)
        for (region, final) in (((5.0, 10.0), 5.0),       # next ε below lo  → raised to lo
                                ((0.0, 10.0), nothing))   # next ε inside     → used as is
            out = mktempdir()
            acc = redirect_stdout(devnull) do
                run_abc_smc(state, 2; n_particles = 10, max_gen = 20, eps_min = 0.0,
                            out_dir = out, good_region = region)
            end
            thr = CSV.read(joinpath(out, "res", "csv", "thresholds.csv"), DataFrame)
            @test nrow(thr) == 1 && maximum(acc.gen) == 2            # one final generation, then stop
            @test region[1] <= thr.dist1[end] <= region[2]
            final === nothing || @test thr.dist1[end] == final
            @test !isfile(joinpath(out, "res", "csv", "GOOD_REGION_NOT_REACHED.txt"))
            rm(out; recursive = true)
        end
        out = mktempdir()                                    # unreachable region → flagged
        redirect_stdout(devnull) do
            run_abc_smc(state, 2; n_particles = 10, max_gen = 2, eps_min = 0.0,
                        out_dir = out, good_region = (0.0, 1e-9))
        end
        @test isfile(joinpath(out, "res", "csv", "GOOD_REGION_NOT_REACHED.txt"))
        rm(out; recursive = true);  rm(dir; recursive = true)
    end

    @testset "resume: a cut-off fit continues; a finished fit is left alone" begin
        dir = make_fixture();  state = fixture_state(dir);  out = mktempdir()
        csv = joinpath(out, "res", "csv");  region = (0.0, 0.25)
        full = redirect_stdout(devnull) do
            run_abc_smc(state, 4; n_particles = 10, max_gen = 30, eps_min = 0.0,
                        out_dir = out, good_region = region)
        end
        last = maximum(full.gen)
        @test last >= 2
        # finished fit: resume returns it unchanged
        again = redirect_stdout(devnull) do
            run_abc_smc(state, 4; n_particles = 10, out_dir = out, good_region = region, resume = true)
        end
        @test again == full
        if last >= 3
            # cut the files back to generation last − 1 and resume
            CSV.write(joinpath(csv, "all_accepted_particles.csv"), full[full.gen .<= last - 1, :])
            thr = CSV.read(joinpath(csv, "thresholds.csv"), DataFrame)
            CSV.write(joinpath(csv, "thresholds.csv"), thr[thr.gen .<= last - 1, :])
            res = redirect_stdout(devnull) do
                run_abc_smc(state, 4; n_particles = 10, max_gen = 30, eps_min = 0.0,
                            out_dir = out, good_region = region, resume = true)
            end
            @test res[res.gen .<= last - 1, :] == full[full.gen .<= last - 1, :]   # history kept
            thr2 = CSV.read(joinpath(csv, "thresholds.csv"), DataFrame)
            @test region[1] <= thr2.dist1[end] <= region[2]                        # ends in the region
        end
        rm(out; recursive = true);  rm(dir; recursive = true)
    end

    @testset "good_region_for_fit reuses an earlier pilot's file" begin
        dir = make_fixture();  state = fixture_state(dir);  out = mktempdir()
        CSV.write(joinpath(out, "pilot_good_region.csv"), DataFrame(lo = 0.1, hi = 0.2))
        gr = redirect_stdout(devnull) do
            good_region_for_fit(state, 1; runner = nothing, csv_dir = out)
        end
        @test gr == (0.1, 0.2)
        rm(out; recursive = true);  rm(dir; recursive = true)
    end

    @testset "pilot mode returns one distance per prior draw" begin
        dir   = make_fixture()
        state = fixture_state(dir)
        d = redirect_stdout(devnull) do;  run_pilot(state, 1, 6);  end
        @test length(d) == 6 && all(0 .<= d .<= length(state.eqm_dates) * log(2))
        rm(dir; recursive = true)
    end

end   # @testset "model"

println("\nAll tests passed ✓")
