# model.jl — ABC-SMC parameter estimation and posterior export (Julia port of v2-R)
# Equivalent to src_v2_r/model.r + the BRREWABC package it calls, but every
# simulation runs on a thread of ONE Julia process (no worker processes, no
# CSV files passed between them).
#
# ── ALIGNMENT WITH v2-R (2026-12-01) ─────────────────────────────────────────
# The earlier Julia ABC was a simplified scheme (median threshold, fixed σ = 0.1
# kernel, no importance weights) that did not match the R fit.  It now follows
# BRREWABC::abcsmc (commit 2dd5077) with the settings used in src_v2_r/model.r:
#
#   nb_acc_prtcl_per_gen   = 500     accepted particles per generation
#   max_number_of_gen      = 1000
#   new_threshold_quantile = 0.9     next ε = 90 % quantile of accepted distances
#   distance_threshold_min = 0.05    stop once ε ≤ 0.05
#   acceptance_rate_min    = 0.001   stop when < 0.1 % of ≥ 1000 proposals pass
#   max_attempts           = 100000  (BRREWABC default; model.r does not set it)
#   use_lhs_for_first_iter = TRUE    generation 1 = Latin hypercube over the prior
#
# The steps of each generation are explained in run_abc_smc() below.  Output
# files have the same names and columns as BRREWABC's (res/csv/…), and the
# posterior export writes the same tables as model.r.
#
# Usage (run from inside src_v2_julia/, because data paths are ../data/…):
#   julia --project=. --threads 7 model.jl ../data/input.csv <seed>
#   PILOT=200 julia --project=. --threads 7 model.jl ../data/input.csv <seed>
#
#   --threads 7  = 7 simulation threads (LSF slot count; do NOT use --threads
#                  auto inside Apptainer — it sees the whole node, not the job)
#   <seed>       = integer random seed (run.sh passes the value from raw/seed.csv)
#   PILOT=n      = only run n prior simulations and print the distance range
#                  (same as R's PILOT mode), then stop.
#   NFDS_OUT     = output folder (default ../data/run_<seed>)

@isdefined(abc_distance) || include(joinpath(@__DIR__, "nfds.jl"))

using CSV, DataFrames, Random, Statistics
using CodecZlib: GzipCompressorStream
using Printf: @printf, @sprintf
using LinearAlgebra: BLAS

# ─── Prior, proposals and weights (= BRREWABC helper functions) ──────────────

"""Draw one parameter vector from the uniform prior (= BRREWABC createParticle)."""
sample_prior(lo::AbstractVector, hi::AbstractVector) = lo .+ rand(length(lo)) .* (hi .- lo)

"""
Latin hypercube sample of `n` parameter vectors over the prior box
(= lhs::randomLHS + scales::rescale in BRREWABC createLHSfromPrior).

Analogy: cut every parameter's range into n equal slices and make sure each
slice is used exactly once, so n points cover the box more evenly than n
independent random draws.  Returns an n × d matrix (one row per particle).
"""
function lhs_prior(n::Int, lo::AbstractVector, hi::AbstractVector)
    d = length(lo)
    X = Matrix{Float64}(undef, n, d)
    for j in 1:d
        slot = randperm(n)                        # which slice each row gets
        X[:, j] = lo[j] .+ ((slot .- rand(n)) ./ n) .* (hi[j] - lo[j])
    end
    return X
end

"""
Move a particle by a Gaussian step in every parameter, re-drawing any value
that falls outside the prior range (= BRREWABC createParticleForSMC: the
`while` loop keeps calling rnorm until dunif(value) > 0).
"""
function perturb(θ::AbstractVector, sd::AbstractVector, lo::AbstractVector, hi::AbstractVector)
    x = similar(θ, Float64)
    for j in eachindex(θ)
        while true
            v = θ[j] + sd[j] * randn()
            if lo[j] <= v <= hi[j]
                x[j] = v;  break
            end
        end
    end
    return x
end

"""
Kernel width per parameter = standard deviation of the accepted particles
(= BRREWABC setEmpiricalSd with scaling 1; 0.01 when there is ≤ 1 particle).
"""
empirical_sd(P::AbstractMatrix) =
    size(P, 1) > 1 ? vec(std(P; dims = 1)) : fill(0.01, size(P, 2))

"""
Importance weight of a newly accepted particle x (= BRREWABC computeWeight):

    weight = prior density(x) / Σᵢ wᵢ · Πⱼ Normal(xⱼ; mean = old particle i, sd = sdⱼ)

Why: proposals are made by copying old particles and jiggling them, so some
regions of parameter space are proposed more often than the prior would.  The
weight undoes that bias.  It is computed with logarithms (same value, but no
underflow to 0 when the product of many small densities gets tiny).
"""
function log_weight(x::AbstractVector, P::AbstractMatrix, logw::AbstractVector,
                    sd::AbstractVector, lo::AbstractVector, hi::AbstractVector)
    log_prior = -sum(log.(hi .- lo))             # uniform prior density (a constant)
    terms = similar(logw)
    for i in axes(P, 1)
        s = logw[i]
        for j in eachindex(x)
            z  = (x[j] - P[i, j]) / sd[j]
            s += -0.5 * z^2 - log(sd[j]) - 0.5 * log(2π)
        end
        terms[i] = s
    end
    m = maximum(terms)                           # log-sum-exp
    return log_prior - (m + log(sum(exp.(terms .- m))))
end

"""Turn log weights into weights that sum to 1."""
function normalise_logw(lw::AbstractVector)
    w = exp.(lw .- maximum(lw))
    return w ./ sum(w)
end

# ─── Memory helper ────────────────────────────────────────────────────────────

"""Peak resident memory (RSS) of this Julia process so far, in MB."""
rss_mb() = round(Int, Sys.maxrss() / 2^20)

# ─── Parallel evaluation ─────────────────────────────────────────────────────

"""
Shared machinery for running many simulations in parallel: a BufferPool, a
lock for tidy log lines, and the parameter names for the log header.
"""
struct Runner
    state  ::ModelState
    pool   ::BufferPool
    lk     ::ReentrantLock
    pnames ::Vector{String}
end

function Runner(state::ModelState, n_buf::Int)
    Runner(state, BufferPool(state, n_buf), ReentrantLock(), param_names(state.nD, state.nV))
end

"""
Print one fixed-width log line per simulation, before it starts:
    GEN  PROP  THR  RSS_MB  param1  param2 …
RSS_MB = peak memory of the whole process so far (what LSF measures).
"""
function log_θ(R::Runner, g, i, θ)
    lock(R.lk) do
        vals = join([@sprintf("%9.5f", v) for v in θ], "  ")
        println(@sprintf("%-5d  %-6d  %-3d  %6d  %s", g, i, Threads.threadid(), rss_mb(), vals))
        flush(stdout)
    end
end

log_header(R::Runner) = println(@sprintf("%-5s  %-6s  %-3s  %6s  %s", "GEN", "PROP", "THR",
    "RSS_MB", join([@sprintf("%9s", p) for p in R.pnames], "  ")))

"""
Evaluate the rows of Θ (one parameter vector per row) in parallel and return
their distances.  Each simulation re-seeds its own random-number stream with
seeds[i] (drawn by the caller from the master seed), so results do not depend
on the number of threads or on which thread ran what.
"""
function evaluate(R::Runner, Θ::AbstractMatrix, seeds::AbstractVector, g::Int, offset::Int)
    d = Vector{Float64}(undef, size(Θ, 1))
    Threads.@threads for i in axes(Θ, 1)
        θ = Θ[i, :]
        log_θ(R, g, offset + i, θ)
        d[i] = with_buffer(R.pool) do buf
            Random.seed!(seeds[i])
            abc_distance!(θ, R.state, buf)
        end
    end
    return d
end

# ─── ABC-SMC (= BRREWABC::abcsmc) ─────────────────────────────────────────────

"""
    run_abc_smc(state, seed; n_particles = 500, max_gen = 1000, ...)

Fit the model by ABC-SMC with BRREWABC's algorithm and model.r's settings.

Generation 1: a Latin hypercube of `n_particles` prior points; ALL are kept
              (weight 1), whatever their distance.
Then, after every generation g:
  1. weights are normalised to sum to 1;
  2. stop if g > 1 and ε ≤ eps_min;
  3. kernel sd = sd of the accepted particles (per parameter);
  4. next ε = `q` quantile of the accepted distances; stop if ε did not
     change for the 2nd time;
Generation g+1: repeatedly pick an old particle (by weight), jiggle it
  (`perturb`), simulate, and keep it if distance < ε, with an importance
  weight — until `n_particles` are kept.  The generation is abandoned (and
  the fit ends) if more than `max_attempts` proposals were needed, or if at
  least 1/acc_min proposals were made and fewer than acc_min of them passed.

Output (in `out_dir/res/csv/`, same as BRREWABC):
  all_accepted_particles.csv  gen, model, <parameters>, pWeight, dist1
  last_accepted_particles.csv the most recent generation only
  thresholds.csv              gen, dist1 (= ε), acceptance_rate
  lhs_for_first_gen.csv       the generation-1 Latin hypercube
Returns the all_accepted_particles DataFrame.

Proposals are made `batch` at a time and simulated in parallel; results are
then examined in proposal order, so the outcome is reproducible for a seed.
"""
function run_abc_smc(state::ModelState, seed::Int;
                     n_particles  ::Int     = 500,
                     max_gen      ::Int     = 1000,
                     q            ::Float64 = 0.9,
                     eps_min      ::Float64 = 0.05,
                     acc_min      ::Float64 = 0.001,
                     max_attempts ::Int     = 100_000,
                     out_dir      ::String  = "../data/run_$seed",
                     batch        ::Int     = 4 * Threads.nthreads(),
                     runner       ::Union{Nothing, Runner} = nothing)

    Random.seed!(seed)
    lo, hi = prior_bounds(state.nD, state.nV)
    pnames = param_names(state.nD, state.nV)
    n_dim  = length(pnames)
    csv_dir = joinpath(out_dir, "res", "csv");  mkpath(csv_dir)
    n_cpu  = Threads.nthreads()
    println("ABC-SMC | seed=$seed | $n_cpu threads | $n_dim parameters | N=$n_particles per generation\n")

    # One simulation per Julia thread; OpenBLAS must not add threads of its own.
    BLAS.set_num_threads(1)
    R = something(runner, Runner(state, n_cpu))
    @printf("Simulation buffers: %d × %.0f MB address space | peak RSS so far %d MB\n\n",
            R.pool.size, with_buffer(buffer_mb, R.pool), rss_mb())
    log_header(R);  flush(stdout)

    all_acc    = DataFrame()           # every accepted particle of every generation
    thresholds = DataFrame(gen = Int[], dist1 = Float64[], acceptance_rate = Float64[])
    P = zeros(0, n_dim);  dists = Float64[];  logw = Float64[]   # previous generation
    sd = fill(0.01, n_dim)
    ε  = Inf;  not_improved = 0;  gen = 1
    attempts = 0;  n_acc = 0

    while gen <= max_gen
        @printf("%s | gen %d | threshold %s | kernel sd %s\n", Libc.strftime(time()), gen,
                gen == 1 ? "-" : @sprintf("%.5f", ε), join([@sprintf("%.4g", v) for v in sd], " "))
        flush(stdout)

        if gen == 1
            # ── Generation 1: Latin hypercube, everything accepted ──────────
            Θ = lhs_prior(n_particles, lo, hi)
            CSV.write(joinpath(csv_dir, "lhs_for_first_gen.csv"),
                      hcat(DataFrame(Θ, pnames), DataFrame(model = fill("nfds", n_particles))))
            d = evaluate(R, Θ, rand(UInt64, n_particles), gen, 0)
            newP, newd, newlw = Θ, d, zeros(n_particles)
            attempts = n_particles;  n_acc = n_particles;  broke = false
        else
            # ── Later generations: perturb, simulate, keep if distance < ε ──
            w   = normalise_logw(logw)
            cdf = cumsum(w);  cdf ./= cdf[end]
            keepΘ = Vector{Vector{Float64}}();  keepd = Float64[];  keeplw = Float64[]
            attempts = 0;  n_acc = 0;  broke = false;  done = false
            while !done
                Θ = Matrix{Float64}(undef, batch, n_dim)
                for b in 1:batch
                    i = searchsortedfirst(cdf, rand())   # pick an old particle by weight
                    Θ[b, :] = perturb(view(P, i, :), sd, lo, hi)
                end
                d = evaluate(R, Θ, rand(UInt64, batch), gen, attempts)
                for b in 1:batch                          # examine in proposal order
                    attempts += 1
                    if d[b] < ε
                        n_acc += 1
                        push!(keepΘ, Θ[b, :]);  push!(keepd, d[b])
                        push!(keeplw, log_weight(view(Θ, b, :), P, logw, sd, lo, hi))
                    end
                    if n_acc >= n_particles
                        done = true;  break
                    elseif attempts > max_attempts
                        println("\nThe maximum number of attempts to accept the N particles has been reached!")
                        broke = done = true;  break
                    elseif attempts >= 1 / acc_min && n_acc / attempts < acc_min
                        println("\nThe acceptance rate has become too low (< specified acceptance_rate_min), the algorithm stops!")
                        broke = done = true;  break
                    end
                end
            end
            broke && break                     # [= BRREWABC] an unfinished generation is discarded
            newP  = permutedims(reduce(hcat, keepΘ));  newd = keepd;  newlw = keeplw
        end

        acc_rate = n_acc / attempts
        @printf("%s | gen %d done | attempts %d | acceptance rate %.3f | peak RSS %d MB\n",
                Libc.strftime(time()), gen, attempts, acc_rate, rss_mb())

        # ── Store this generation ─────────────────────────────────────────
        P, dists, logw = newP, newd, newlw
        df = DataFrame(gen = fill(gen, n_particles), model = fill("nfds", n_particles))
        df = hcat(df, DataFrame(P, pnames))
        df.pWeight = normalise_logw(logw)
        df.dist1   = dists
        append!(all_acc, df)
        gen > 1 && push!(thresholds, (gen, ε, acc_rate))
        CSV.write(joinpath(csv_dir, "last_accepted_particles.csv"), df)
        CSV.write(joinpath(csv_dir, "all_accepted_particles.csv"), all_acc)
        CSV.write(joinpath(csv_dir, "thresholds.csv"), thresholds)
        flush(stdout)

        # ── Stopping rules and next generation's settings [= BRREWABC] ────
        if gen > 1 && ε <= eps_min
            println("The distance threshold(s) (epsilon(s)) fall(s) below the predetermined min value!")
            break
        end
        sd    = empirical_sd(P)
        new_ε = quantile(dists, q)
        if gen > 1 && new_ε == ε
            not_improved += 1
            if not_improved >= 2
                println("The distance threshold(s) (epsilon(s)) has not been improved over the last two iterations!")
                break
            end
        end
        ε = new_ε;  gen += 1
        GC.gc()        # free the previous generation's proposal lists
    end

    println("\nExperiment done! | accepted particles → $(joinpath(csv_dir, "all_accepted_particles.csv")) | peak RSS $(rss_mb()) MB")
    flush(stdout)
    return all_acc
end

# ─── Pilot mode (= R model.r PILOT) ───────────────────────────────────────────

"""
Run `n` prior simulations and print the distance range, to choose eps_min.
Same output as R's `PILOT=200 Rscript model.r …`.
"""
function run_pilot(state::ModelState, seed::Int, n::Int; runner = nothing)
    Random.seed!(seed);  BLAS.set_num_threads(1)
    lo, hi = prior_bounds(state.nD, state.nV)
    R = something(runner, Runner(state, Threads.nthreads()))
    Θ = permutedims(reduce(hcat, [sample_prior(lo, hi) for _ in 1:n]))
    log_header(R)
    d = evaluate(R, Θ, rand(UInt64, n), 0, 0)
    q = quantile(d, [0, 0.25, 0.5, 0.75, 1])
    @printf("   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.\n%7.4f %7.4f %7.4f %7.4f %7.4f %7.4f\n",
            q[1], q[2], q[3], mean(d), q[4], q[5])
    @printf("     1%%      5%%     10%%\n%7.4f %7.4f %7.4f\n", quantile(d, [0.01, 0.05, 0.10])...)
    println("rejected simulations: ", count(==(length(state.eqm_dates) * log(2)), d), " of ", n)
    return d
end

# ─── Posterior export (= R model.r "Export") ──────────────────────────────────

"""Headline statistics of an infection-history table (= R hist_stats in src.r)."""
function hist_stats(h::DataFrame)
    nrow(h) == 0 && return (n_inf = 0, n_host = 0, mean_dur = NaN, median_dur = NaN,
                            pct_coInf = NaN, mean_coInf_size = NaN)
    dur = h.tClr .- h.tInf
    cx  = h.nCoInf[h.nCoInf .> 1]
    return (n_inf = nrow(h), n_host = length(unique(h.hID)),
            mean_dur = mean(dur), median_dur = median(dur),
            pct_coInf = 100 * mean(h.nCoInf .> 1),
            mean_coInf_size = isempty(cx) ? NaN : mean(cx))
end

"""
Re-run every particle of the last generation once more, keeping the full
genotype and host detail, and write (as model.r does):

  nfdsG_<s>.jld2            G, genotypes, demeCount, hHistStats, par (+ gene names)
  nfdsHostState_<s>.csv.gz  one row per bacterium at the final month
  nfdsHHist_<s>.csv         cleared infections (≤ 500 per month)
  nfdsGenotypes_<date>_<seed>.csv   all particles' genotype tables together

<s> = seed + particle number; each re-run is seeded with <s>.  A particle
whose re-run fails (extinction / runaway with the new seed) is skipped, as in R.
(R writes .rds; Julia writes JLD2 / CSV, which R can read with
data.table::fread, and Python/Julia with their usual tools.)
"""
function export_posterior(state::ModelState, all_acc::DataFrame, seed::Int, out_dir::String;
                          runner = nothing)
    R = something(runner, Runner(state, Threads.nthreads()))
    pnames = param_names(state.nD, state.nV)
    post = all_acc[all_acc.gen .== maximum(all_acc.gen), :]
    np   = nrow(post)
    println("\nExporting $np posterior particles…");  flush(stdout)
    tabs = Vector{Union{Nothing, DataFrame}}(nothing, np)

    Threads.@threads for p in 1:np
        sP  = seed + p
        θ   = Float64[post[p, c] for c in pnames]
        rec = SimRecord()
        ok  = with_buffer(R.pool) do buf
            Random.seed!(sP)
            simulate!(θ, state, buf; rec = rec)
        end
        ok || continue

        # Genotype table [= R r$genotypes + demeCount]
        cnt = zeros(Int, state.nG, state.nD)
        for i in eachindex(rec.f_geno);  cnt[rec.f_geno[i], rec.f_deme[i]] += 1;  end
        gT = DataFrame(row = 1:state.nG, tag = state.tags, SC = state.sc)
        for (v, c) in enumerate(state.vt_cols);  gT[!, c] = Int.(state.VTmat[:, v]);  end
        gT.finalCount = vec(sum(cnt; dims = 2))
        gT.particle   = fill(p, state.nG);  gT.seed = fill(sP, state.nG)
        for (d, nm) in enumerate(state.deme_lvls);  gT[!, "n_$nm"] = cnt[:, d];  end
        tabs[p] = gT

        # Infection history [= R hHist]
        hH = DataFrame(hID = rec.h_hid, geno = rec.h_geno, deme = rec.h_deme, age = rec.h_age,
                       tInf = rec.h_tinf, tClr = rec.h_tclr, nCoInf = rec.h_ncoinf)
        CSV.write(joinpath(out_dir, "nfdsHHist_$sP.csv"), hH)

        # Host state at the final month [= R hostState]
        # (one row per bacterium, ~1–2 million rows).  tag / SC are VIEWS into
        # the per-genotype vectors and copycols = false re-uses the SimRecord
        # vectors, so building the table copies as little as possible.
        nb = length(rec.f_hid)
        hs = DataFrame(hID = rec.f_hid, geno = rec.f_geno,
                       tag = view(state.tags, rec.f_geno), SC = view(state.sc, rec.f_geno),
                       deme = rec.f_deme, tInf = fill(rec.f_tinf, nb),
                       duration_now = fill(state.n_gen - rec.f_tinf, nb),
                       nCoInf = rec.f_ncoinf, coInfected = rec.f_ncoinf .> 1; copycols = false)
        open(GzipCompressorStream, joinpath(out_dir, "nfdsHostState_$sP.csv.gz"), "w") do io
            CSV.write(io, hs)
        end

        jldsave(joinpath(out_dir, "nfdsG_$sP.jld2");
                G = state.G0, genes = state.gene_names, genotypes = gT, demeCount = cnt,
                hHistStats = hist_stats(hH), par = DataFrame(post[p:p, :]))
    end

    ok = filter(!isnothing, tabs)
    stamp = replace(Libc.strftime("%a %b %e %H:%M:%S %Y", time()), " " => "-")
    path  = joinpath(out_dir, "nfdsGenotypes_$(stamp)_$seed.csv")
    CSV.write(path, isempty(ok) ? DataFrame() : reduce(vcat, ok))
    println("Exported $(length(ok)) of $np particles → $out_dir | peak RSS $(rss_mb()) MB")
    flush(stdout)
    return path
end

# ─── Entry point ───────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) < 2 && error("""
    Usage (run inside src_v2_julia/):
      julia --project=. --threads 7 model.jl <input_csv> <seed>
      PILOT=200 julia --project=. --threads 7 model.jl <input_csv> <seed>
    """)

    input_csv  = ARGS[1]
    seed       = parse(Int, ARGS[2])
    # Output folder: ../data/run_<seed> unless NFDS_OUT names another one
    # (run.sh sets ../data/run_v2_julia_<seed>).
    out_dir    = get(ENV, "NFDS_OUT", "../data/run_$seed")
    state_path = joinpath(out_dir, "setup_state.jld2")
    mkpath(out_dir)

    state = isfile(state_path) ? load_state(state_path) : nothing
    if state === nothing      # no cache, or a cache from an older model version
        println("Building model state from $input_csv…")
        state = build_state(input_csv)
        save_state(state_path, state)
        println("State saved → $state_path")
    else
        println("Loaded cached state from $state_path")
    end
    flush(stdout)

    if haskey(ENV, "PILOT") && !isempty(ENV["PILOT"])
        run_pilot(state, seed, parse(Int, ENV["PILOT"]))
    else
        R = Runner(state, Threads.nthreads())
        acc = run_abc_smc(state, seed; out_dir = out_dir, runner = R)
        export_posterior(state, acc, seed, out_dir; runner = R)
    end
end
