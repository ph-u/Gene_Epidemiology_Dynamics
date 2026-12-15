# nfds.jl — NFDS population genetics model (Julia port of v2-R)
# Equivalent to R's setup.r + nfds.r (src_v2_r/) combined.
#
# Entry points used by model.jl:
#   build_state(input_csv)        → ModelState   (call ONCE — reads and prepares the data)
#   abc_distance!(θ, state, buf)  → Float64      (call MANY TIMES in the ABC loop)
#   simulate!(θ, state, buf; rec) → true/false   (rec = SimRecord to keep genotype/host output)
#
# ── ALIGNMENT WITH v2-R (2026-12-01) ─────────────────────────────────────────
# Until 2026-12-01 this file was a loose port that did NOT reproduce v1 / v2-R
# (median distance 0.95 vs 0.17 at the published 2017 values).  It now follows
# src_v2_r/setup.r and src_v2_r/nfds.r step by step.  Every place that changed
# is marked "[= R setup.r]" or "[= R nfds.r]" with the matching R line, so the
# two versions can be read side by side.  Things that differ ONLY in how the
# computer does the work (pre-allocated buffers, loops instead of vectors,
# random-number streams) are intentional — the model itself is the same.
#
# ── PLAIN-ENGLISH MODEL DESCRIPTION ──────────────────────────────────────────
# We simulate a population of bacteria carried by people.  Each bacterium has a
# "genotype" — a 0/1 pattern over the intermediate-frequency accessory genes.
# Each simulated month:
#   A. Count every genotype in every deme (sub-population / site).
#   B. NFDS fitness: a gene that is RARER now than before the vaccine gives its
#      carriers an advantage, so gene frequencies are pulled back to their
#      pre-vaccine values.
#   C. Every host gets an age drawn from its deme's observed age distribution.
#   D. Vaccine pressure: vaccine-type bacteria in vaccinated hosts reproduce less.
#   E. Each bacterium is first cleared by immunity with probability x_m; if not,
#      its offspring number is Poisson(λ).
#   F. Each parent's offspring travel as one burst into one host.  With
#      coInf > 0 a burst may land in a host already infected this month in the
#      same deme (co-infection); coInf is FIXED at 0 (see COINF_FIXED), so a
#      burst always founds a new host unless a travelling or immigrant
#      bacterium joins one.  Every host has a strain ceiling
#      C = 1 + floor(Exponential(mean λ_c)); a NEW strain arriving at a full
#      host is blocked and lost.  A host never holds bacteria from two demes.
#   G. Hosts may travel between demes; outside bacteria immigrate.
#   H. In survey months, draw as many bacteria as were sequenced in the real
#      survey and count them by (vaccine type × sequence cluster × deme).
# Steps A–H run in the shared C core src_v2_c/nfds_core.c (since 2026-12-08),
# which the R model uses too.  This file prepares the data (build_state) and
# calls the core (simulate!, abc_distance!).
# The ABC (model.jl) compares these counts with the real survey using the
# Jensen–Shannon divergence and searches for parameters that make them close.

# @isdefined guard: if func.jl was already included (e.g. from runtests.jl),
# skip re-loading it.  joinpath(@__DIR__, ...) works from any working directory.
@isdefined(jsd) || include(joinpath(@__DIR__, "func.jl"))

using CSV, DataFrames, JLD2          # (random draws now happen in the C core)
using Statistics: mean, median
using Random
using Printf: @printf
using Libdl

# ─── Data structure ────────────────────────────────────────────────────────────

"""
ModelState: everything the simulation needs, prepared once from the data.
Shapes use: nG = genotypes, nL = loci (genes kept by the filter), nD = demes,
nV = vaccines, nT = survey months after the vaccine, nC = summary classes
(vaccine-type profile × sequence cluster), nA = host-age levels.
"""
struct ModelState
    # ── Genotypes ──────────────────────────────────────────────────────────
    G0       ::Matrix{Float64}   # (nG × nL) 1 = genotype carries the gene  [= R G0]
    VTmat    ::Matrix{Float64}   # (nG × nV) 1 = genotype is targeted by vaccine v  [= R VTmat]
    tags     ::Vector{String}    # (nG) short letter code per genotype  [= R tag0, bcod()]
    sc       ::Vector{String}    # (nG) sequence cluster per genotype  [= R sc0]
    gene_names::Vector{String}   # (nL) names of the genes kept by the 5–95 % filter
    deme_lvls ::Vector{String}   # (nD) deme labels, sorted  [= R dLev]
    vt_cols   ::Vector{String}   # (nV) vaccine column names  [= R vtCols]

    # ── Summary statistic ─────────────────────────────────────────────────
    # Bacteria are counted by CLASS = (vaccine-type profile ; SC), per deme.
    class_idx::Vector{Int}       # (nG) class of each genotype  [= R vtsc.idx]
    n_class  ::Int               # nC  [= R length(vtsc.lev)]
    mIg0     ::Matrix{Int}       # (nC*nD × nT) observed counts; row = (deme-1)*nC + class  [= R mIg0]
    nObs     ::Matrix{Int}       # (nT × nD) isolates sequenced per survey month and deme  [= R nObs]
    eqm_dates::Vector{Int}       # (nT) survey months > 0  [= R eQm.date]
    t_min    ::Int               # earliest month in the data  [= R min(eQm$Month)]
    n_gen    ::Int               # last simulated month  [= R nGen]

    # ── NFDS targets ──────────────────────────────────────────────────────
    eqm_pre  ::Matrix{Float64}   # (nL × nD) pre-vaccine gene frequency per deme  [= R eqm.pre]
    eqm_glb  ::Vector{Float64}   # (nL) pre-vaccine gene frequency, all demes  [= R eqm.glb]
    strength ::Vector{Float64}   # (nL) deviation statistic used for ranking  [= R selMode$strength]
    sel_rank ::Vector{Int}       # gene indices, SMALLEST strength first  [= R order(selMode$strength)]

    # ── Population structure ──────────────────────────────────────────────
    k        ::Float64           # total carrying capacity  [= R k]
    kD       ::Vector{Float64}   # (nD) carrying capacity per deme (not rounded)  [= R kD]
    n_init   ::Vector{Int}       # (nD) starting bacteria per deme  [= R nInit]
    dProp    ::Vector{Float64}   # (nD) share of isolates per deme  [= R dProp]
    mP0      ::Matrix{Float64}   # (nG × nD) immigrant genotype probabilities  [= R mP0]
    tag_pre  ::Vector{Vector{Int}}  # (nD) genotype of every pre-vaccine isolate  [= R tag.pre]

    # ── Vaccine roll-out ──────────────────────────────────────────────────
    vstart   ::Matrix{Float64}   # (nV × nD) start month; Inf = never  [= R vStart]
    a_coh    ::Matrix{Float64}   # (nV × nD) age window (months)  [= R aCoh]
    u_pt     ::Matrix{Float64}   # (nV × nD) uptake 0–1  [= R uPt]

    # ── Host ages ─────────────────────────────────────────────────────────
    a_lev    ::Vector{Float64}   # (nA) possible host ages in months  [= R aLev]
    a_prob   ::Matrix{Float64}   # (nA × nD) probability of each age in each deme  [= R aProb]

    # ── Dimensions ────────────────────────────────────────────────────────
    nD ::Int; nV ::Int; nL ::Int; nG ::Int
end

# ─── Small helpers ────────────────────────────────────────────────────────────

"""
Letter code for genotype number `i` — identical to R's bcod() in src.r:
"AA", "BA", "CA", …, "ZA", "AB", … (first letter changes fastest; at least
two letters, more when there are > 676 genotypes).
"""
function bcod(i::Int, n_total::Int)
    n_let = max(2, ceil(Int, log(n_total) / log(26)))
    io = IOBuffer();  x = i - 1
    for _ in 1:n_let
        print(io, Char('A' + x % 26));  x ÷= 26
    end
    return String(take!(io))
end

"""Text form of a data value, so 1 and 1.0 (or "1") give the same label."""
lbl(x) = x isa AbstractFloat && isinteger(x) ? string(Int(x)) : string(x)

# ─── State build (equiv. R setup.r) ───────────────────────────────────────────

"""
Read and prepare all data files (R setup.r).  Call ONCE; the result is
re-used by every simulation.  `input_csv` = path to data/input.csv.
"""
function build_state(input_csv::String)
    g(key) = read_cfg(input_csv, key)   # g("population") → "800000"   [= R g()]

    println("Reading data files…")
    d0   = CSV.read(g("data"),    DataFrame; delim = '\t')
    roll = CSV.read(g("rollout"), DataFrame; delim = '\t')
    k    = parse(Float64, g("population"))                       # [= R k]
    pct  = parse(Float64, g("percentage initial infected"))

    # ── Columns: Time | Deme | Age | VT1..VTn | SC | genes ────────────────
    sc_pos = findfirst(==("SC"), names(d0))
    isnothing(sc_pos) && error("data file has no SC column")
    all(c -> c in names(d0)[1:sc_pos], ["Time", "Deme", "Age"]) ||
        error("Time, Deme and Age must come before SC")
    vt_cols   = filter(n -> occursin(r"^VT\d+$", n), names(d0))
    gene_all  = names(d0)[sc_pos+1:end]
    deme_lvls = sort(unique(lbl.(d0.Deme)))                        # [= R dLev]
    deme_id   = [findfirst(==(lbl(x)), deme_lvls) for x in d0.Deme]
    nD, nV    = length(deme_lvls), length(vt_cols)
    (nV > 0 && nD > 0) || error("need at least one deme and one VT column")
    n_iso     = nrow(d0)
    times     = Int.(d0.Time)

    # ── Intermediate-frequency filter, PRE-vaccine isolates only ──────────
    # [= R setup.r]  fPre = colMeans(d0[pre, genes]); keep 0.05 < fPre < 0.95
    # A gene that is almost always present (or absent) cannot be under
    # frequency-dependent selection in any useful way, so it is dropped.
    # Only months ≤ 0 are used: a gene that swept AFTER the vaccine must not be
    # removed for that reason.
    pre = times .<= 0
    any(pre) || error("no pre-vaccine (Time ≤ 0) isolates")
    Gall  = Matrix{Float64}(d0[:, gene_all])                      # isolates × all genes
    f_pre = vec(mean(view(Gall, pre, :); dims = 1))
    keep  = (f_pre .> 0.05) .& (f_pre .< 0.95)
    gene_names = gene_all[keep]
    X     = Gall[:, keep]                                          # isolates × nL
    nL    = length(gene_names)
    nL > 0 || error("no gene passes the 5–95 % pre-vaccine frequency filter")

    # ── Unique genotypes (on the KEPT genes only) ────────────────────────
    # [= R setup.r "Barcoding unique genotypes"]  Two isolates whose kept genes
    # are identical are the same genotype, numbered in order of first appearance.
    seen    = Dict{BitVector, Int}()
    geno_id = Vector{Int}(undef, n_iso)
    first_occ = Int[]
    for i in 1:n_iso
        key = BitVector(view(X, i, :) .> 0.5)
        id  = get(seen, key, 0)
        if id == 0
            push!(first_occ, i);  id = length(first_occ);  seen[key] = id
        end
        geno_id[i] = id
    end
    nG = length(first_occ)
    println("  $nG unique genotypes | $nL of $(length(gene_all)) loci kept (5–95 % pre-vaccine) | $nD demes | $nV vaccines")

    G0    = X[first_occ, :]
    VTmat = Matrix{Float64}(d0[first_occ, vt_cols])
    sc    = lbl.(d0.SC[first_occ])
    tags  = [bcod(i, nG) for i in 1:nG]
    # [= R stopifnot]  a genotype must have one SC and one value per VT column
    for i in 1:n_iso
        gi = geno_id[i]
        lbl(d0.SC[i]) == sc[gi] || error("genotype $(tags[gi]) has more than one SC")
        for (v, c) in enumerate(vt_cols)
            Float64(d0[i, c]) == VTmat[gi, v] || error("genotype $(tags[gi]) has more than one $c value")
        end
    end

    # ── Summary-statistic classes: VT profile ; SC ────────────────────────
    # [= R setup.r]  d0.u$paste = paste(VT1, …, SC, sep=";"); vtsc.lev = sort(unique(..))
    cls_key   = [join([lbl.(Int.(VTmat[gi, :])); sc[gi]], ";") for gi in 1:nG]
    cls_lev   = sort(unique(cls_key))
    class_idx = [findfirst(==(c), cls_lev) for c in cls_key]
    nC        = length(cls_lev)

    # ── Monthly gene frequencies ──────────────────────────────────────────
    # [= R setup.r]  eQm = per-month mean of each gene; nGen = max(month, 1)
    months  = sort(unique(times))
    eQm     = vcat([mean(view(X, times .== m, :); dims = 1) for m in months]...)  # months × nL
    n_gen   = max(maximum(months), 1)
    t_min   = minimum(months)
    eqm_dates = filter(>(0), months)
    (all(1 .<= eqm_dates .<= n_gen) && t_min < n_gen) || error("survey months outside 1..nGen")

    # Per-deme pre-vaccine equilibrium (isolate-weighted)  [= R eqm.pre]
    eqm_pre = zeros(nL, nD)
    for d in 1:nD
        s = pre .& (deme_id .== d)
        any(s) || error("deme $(deme_lvls[d]) has no pre-vaccination isolates")
        eqm_pre[:, d] = vec(mean(view(X, s, :); dims = 1))
    end
    eqm_glb = vec(mean(view(X, pre, :); dims = 1))                # [= R eqm.glb]

    # ── Strong / weak NFDS locus ranking ─────────────────────────────────
    # [= R setup.r]
    #   strength = (mean over post-vaccine MONTHS of the monthly frequency − eqm.glb)²
    #              / (1 − eqm.glb × (1 − eqm.glb))
    # [= R nfds.r]  sEl[order(strength)[1:floor(L * propStrong)]] = log1p(fSelected)
    # i.e. the loci with the SMALLEST strength value get the strong coefficient.
    # This is the same in v1 (src_v1/nfds.1.r line 31); it is kept as-is.
    post_rows = findall(>(0), months)
    post_mean = isempty(post_rows) ? fill(NaN, nL) : vec(mean(view(eQm, post_rows, :); dims = 1))
    strength  = (post_mean .- eqm_glb) .^ 2 ./ (1 .- eqm_glb .* (1 .- eqm_glb))
    sel_rank  = sortperm(strength)        # ascending and stable, like R's order()

    # ── Vaccine roll-out ──────────────────────────────────────────────────
    vstart = fill(Inf, nV, nD);  a_coh = zeros(nV, nD);  u_pt = zeros(nV, nD)
    for row in eachrow(roll)
        vi = findfirst(==(string(row.Vaccine)), vt_cols)
        di = findfirst(==(lbl(row.Deme)), deme_lvls)
        (isnothing(vi) || isnothing(di)) && error("roll-out row $(row.Vaccine)/$(row.Deme) does not match the data")
        row.AgeWindow > 0 || error("AgeWindow must be > 0")
        vstart[vi, di] = Float64(row.StartMonth)
        a_coh[vi, di]  = Float64(row.AgeWindow)
        u_pt[vi, di]   = "Uptake" in names(roll) ? Float64(row.Uptake) : 1.0   # [= R default 1]
    end
    all(0 .<= u_pt .<= 1) || error("Uptake must be within 0–1")

    # ── Host ages: per-deme distribution from the isolates ────────────────
    ages   = Float64.(d0.Age)
    a_lev  = sort(unique(ages))                                    # [= R aLev]
    a_prob = Float64[count((deme_id .== d) .& (ages .== a)) for a in a_lev, d in 1:nD]
    a_prob ./= sum(a_prob; dims = 1)                               # columns sum to 1

    # ── Carrying capacity per deme (proportional to isolates) ─────────────
    dProp  = Float64[count(==(d), deme_id) / n_iso for d in 1:nD]  # [= R dProp]
    kD     = k .* dProp                                            # [= R kD]  (not rounded)
    n_init = max.(1, round.(Int, kD .* pct ./ 100))                # [= R nInit]

    # ── Immigrant pool: SC-balanced within each deme ──────────────────────
    # [= R setup.r mP0]  P(genotype g) = (isolates of g) / (number of SCs × isolates of g's SC)
    # Each SC gets an equal share; inside an SC, genotypes are weighted by how
    # often they were sampled.
    mP0 = zeros(nG, nD)
    for d in 1:nD
        s     = deme_id .== d
        nGeno = zeros(Int, nG);  for i in findall(s); nGeno[geno_id[i]] += 1; end
        nSC   = Dict{String, Int}()
        for i in findall(s); key = lbl(d0.SC[i]); nSC[key] = get(nSC, key, 0) + 1; end
        Sd    = length(nSC)
        for gi in 1:nG
            nGeno[gi] > 0 && (mP0[gi, d] = nGeno[gi] / (Sd * nSC[sc[gi]]))
        end
    end
    all(abs.(sum(mP0; dims = 1) .- 1) .< 1e-8) || error("immigrant pool does not sum to 1")

    # ── Starting pool: one entry per pre-vaccine isolate in each deme ─────
    tag_pre = [geno_id[pre .& (deme_id .== d)] for d in 1:nD]     # [= R tag.pre]

    # ── Observed summary statistic and sampling effort ────────────────────
    nT   = length(eqm_dates)
    mIg0 = zeros(Int, nC * nD, nT)
    nObs = zeros(Int, nT, nD)
    for i in 1:n_iso
        ti = findfirst(==(times[i]), eqm_dates)
        isnothing(ti) && continue
        mIg0[(deme_id[i] - 1) * nC + class_idx[geno_id[i]], ti] += 1
        nObs[ti, deme_id[i]] += 1
    end

    @printf("  classes = %d (%d VT|SC x %d demes) | zero cells = %.1f%% | median isolates/timepoint = %.0f | ages = %d | params = %d\n",
            size(mIg0, 1), nC, nD, 100 * mean(==(0), mIg0),
            nT == 0 ? 0.0 : median(vec(sum(mIg0; dims = 1))), length(a_lev),
            N_BASE + nD * (nD - 1) + nV)   # N_BASE, not a literal: cannot go stale

    return ModelState(G0, VTmat, tags, sc, gene_names, deme_lvls, vt_cols,
                      class_idx, nC, mIg0, nObs, eqm_dates, t_min, n_gen,
                      eqm_pre, eqm_glb, strength, sel_rank,
                      k, kD, n_init, dProp, mP0, tag_pre,
                      vstart, a_coh, u_pt, a_lev, a_prob,
                      nD, nV, nL, nG)
end

# The key name changes whenever ModelState changes, so an old cached file is
# simply ignored (model.jl then rebuilds it) instead of failing to load.
const STATE_KEY = "state_v2r_20261201"

"""Save a ModelState to disk (JLD2 format, loads back in < 1 s)."""
save_state(path::String, s::ModelState) = jldsave(path; Symbol(STATE_KEY) => s)

"""Load a cached ModelState; returns `nothing` if the file is from an older version."""
load_state(path::String) = jldopen(f -> haskey(f, STATE_KEY) ? f[STATE_KEY] : nothing, path)

# ─── Parameters ───────────────────────────────────────────────────────────────
# θ uses EXACTLY the units of the v2-R prior (src_v2_r/model.r), so a Julia
# posterior and an R posterior can be compared column by column.  The C core
# (src_v2_c/nfds_core.c) converts them to model units.
#
#  Idx  Name            prior (= R)       used in the simulation as
#  ───  ──────────────  ────────────────  ────────────────────────────────────
#   1   propStrong      U(0, 1)           share of loci under strong NFDS
#   2   fSelected       U(1e-6, 0.22)     log1p(fSelected)  (strong loci)
#   3   wSelected       U(1e-6, 0.15)     log1p(wSelected)  (weak loci)
#   4   migration       U(0, 1)           × 0.2  immigration per month
#   5   x_m             U(0, 1)           probability a bacterium is cleared by
#                                         immunity before it transmits
#   6   lambdaC_q       U(0, 1)           λ_c = Poisson(2)-quantile(lambdaC_q):
#                                         mean of the host strain-ceiling excess.
#                                         Each host holds at most C = 1 + floor(X)
#                                         strains, X ~ Exponential(mean λ_c); a new
#                                         strain arriving at a full host is blocked.
#                                         Few, host-specific co-colonising strains:
#                                         https://doi.org/10.1128/jcm.00157-11
#                                         https://doi.org/10.1038/s41564-022-01238-1
#   7…  mWithin_d1_d2   U(0, 1)           × 0.1  host travel d1 → d2 per month
#   …   vSelected1..V   U(0, 1)           × 0.5  vaccine efficacy
#
# NOT fitted (user decision, 2026-12-15): coInf is FIXED at COINF_FIXED = 0, so
# co-infection by two independent transmission bursts never happens.  The C
# core still takes coInf as its 5th parameter (the model code is unchanged);
# the front ends insert the constant, so the FITTED vector is one shorter than
# the CORE vector and `param_names` no longer lists coInf.  To study the
# mechanism anyway, pass `coinf = …` to simulate!/abc_distance!/sim_core!.

"""Ordered parameter names for nD demes and nV vaccines (= R prior_dist order)."""
function param_names(nD::Int, nV::Int)
    base = ["propStrong", "fSelected", "wSelected", "migration", "x_m", "lambdaC_q"]
    mw   = ["mWithin_$(d1)_$(d2)" for d1 in 1:nD for d2 in 1:nD if d1 ≠ d2]
    vs   = ["vSelected$v" for v in 1:nV]
    return [base; mw; vs]
end

"""Number of fitted leading (non-deme, non-vaccine) parameters at the start of θ."""
const N_BASE = 6

"""Co-infection parameter: FIXED, not fitted (user decision, 2026-12-15)."""
const COINF_FIXED = 0.0

"""Position of coInf in the CORE parameter vector (src_v2_c/nfds_core.h)."""
const CORE_I_COINF = 5

"""Length of the CORE parameter vector: one more than the fitted one (coInf)."""
n_core_theta(nD::Int, nV::Int) = N_BASE + 1 + nD * (nD - 1) + nV

"""Lower and upper bound of the uniform prior of each parameter (= R model.r)."""
function prior_bounds(nD::Int, nV::Int)
    n  = N_BASE + nD * (nD - 1) + nV
    lo = zeros(n);  hi = ones(n)
    lo[2] = 1e-6;  hi[2] = 0.22         # fSelected
    lo[3] = 1e-6;  hi[3] = 0.15         # wSelected
    return lo, hi
end

"""λ_c (mean strain-ceiling excess) for an auxiliary value lambdaC_q (= C core)."""
lambda_c(q::Real) = ccall(core_fn(:nfds_lambda_c), Float64, (Float64,), q)

# ─── The shared C core (src_v2_c/) ────────────────────────────────────────────
# The monthly simulation lives in ONE C file shared with the R model:
#   src_v2_c/nfds_core.c   model + random numbers (read it for the biology)
#   src_v2_c/nfds_core.h   the interface (struct nfds_data, nfds_simulate)
# Julia calls it with ccall; R calls the same code through .Call.  Same seed →
# same random numbers → identical results in R and Julia.
#
# Where the library is looked for:
#   ENV["NFDS_C_SRC"]  (the Docker image sets /src_c), else ../src_v2_c next to
#   this file.  If lib/libnfds.<so|dylib> is missing or older than the C
#   sources, it is (re)built with build.sh (needs a C compiler).

const NFDS_C_SRC = get(ENV, "NFDS_C_SRC", normpath(joinpath(@__DIR__, "..", "src_v2_c")))
const NFDS_LIB   = joinpath(NFDS_C_SRC, "lib", "libnfds." * Libdl.dlext)

"""Build the C library if it is missing or older than its sources; return its path."""
function ensure_core_lib()
    srcs  = filter(isfile, joinpath.(NFDS_C_SRC, ["nfds_core.c", "nfds_core.h"]))
    stale = !isfile(NFDS_LIB) || (!isempty(srcs) && maximum(mtime.(srcs)) > mtime(NFDS_LIB))
    if stale
        isfile(joinpath(NFDS_C_SRC, "build.sh")) ||
            error("C core not found: $NFDS_LIB (set NFDS_C_SRC to the src_v2_c folder)")
        println("Building the C simulation core in $NFDS_C_SRC …")
        run(`bash $(joinpath(NFDS_C_SRC, "build.sh"))`)
    end
    return NFDS_LIB
end

# Function pointers into the library, looked up once (dlsym) and cached.
const _CORE_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _CORE_FNS    = Dict{Symbol, Ptr{Cvoid}}()
const _CORE_LOCK   = ReentrantLock()
function core_fn(name::Symbol)
    lock(_CORE_LOCK) do
        get!(_CORE_FNS, name) do
            _CORE_HANDLE[] == C_NULL && (_CORE_HANDLE[] = Libdl.dlopen(ensure_core_lib()))
            Libdl.dlsym(_CORE_HANDLE[], name)
        end
    end
end

"""
Julia mirror of the C struct `nfds_data` (src_v2_c/nfds_core.h).  The field
ORDER and TYPES must match the C struct exactly (18 pointers, 1 Float64,
10 Int32) because C reads it as raw memory.
"""
struct CData
    eqm_dates::Ptr{Int32};  nobs::Ptr{Int32};    G0::Ptr{Float64};     eqm_pre::Ptr{Float64}
    sel_rank ::Ptr{Int32};  VT::Ptr{Float64};    vstart::Ptr{Float64}; a_coh::Ptr{Float64}
    u_pt     ::Ptr{Float64}; a_lev::Ptr{Float64}; a_prob::Ptr{Float64}; kD::Ptr{Float64}
    n_init   ::Ptr{Int32};  pre_off::Ptr{Int32}; pre_gen::Ptr{Int32};  mP0::Ptr{Float64}
    dProp    ::Ptr{Float64}; class_idx::Ptr{Int32}
    k        ::Float64
    nG::Int32; nL::Int32; nD::Int32; nV::Int32; nC::Int32; nA::Int32; nT::Int32
    t_min::Int32; n_gen::Int32; mean_std::Int32
end

"""
The ModelState converted to the C core's layout: 0-based Int32 indices,
column-major Float64 matrices.  `arrays` keeps every array alive (the GC must
not move or free them while C holds their addresses); `cdata` holds the
pointers.  Built once per SimBuffer.
"""
struct CoreInput
    arrays::Vector{Any}
    cdata ::Base.RefValue{CData}
end

function CoreInput(s::ModelState)
    i32(x) = Int32.(x)
    pre_off = Int32[0; cumsum(length.(s.tag_pre))]
    A = Any[i32(s.eqm_dates), i32(s.nObs), Float64.(s.G0), Float64.(s.eqm_pre),
            i32(s.sel_rank .- 1), Float64.(s.VTmat), Float64.(s.vstart), Float64.(s.a_coh),
            Float64.(s.u_pt), Float64.(s.a_lev), Float64.(s.a_prob), Float64.(s.kD),
            i32(s.n_init), pre_off, i32(reduce(vcat, s.tag_pre) .- 1), Float64.(s.mP0),
            Float64.(s.dProp), i32(s.class_idx .- 1)]
    p = [pointer(a) for a in A]
    cd = CData(p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11], p[12],
               p[13], p[14], p[15], p[16], p[17], p[18], Float64(s.k),
               s.nG, s.nL, s.nD, s.nV, s.n_class, length(s.a_lev), length(s.eqm_dates),
               s.t_min, s.n_gen, 0)
    return CoreInput(A, Ref(cd))
end

# ─── Forward simulation: convenience wrappers ────────────────────────────────
# These build a fresh SimBuffer per call — fine for tests and interactive use;
# model.jl re-uses buffers through a BufferPool.

"""
Simulate one run for parameter vector θ (prior units, see table above).
Returns the simulated summary-statistic matrix (same shape as state.mIg0),
or `nothing` if the run failed (extinction or population runaway).
"""
function simulate(θ::AbstractVector{<:Real}, s::ModelState; coinf::Real = COINF_FIXED)
    buf = alloc_sim_buffer(s)
    return simulate!(θ, s, buf; coinf = coinf) ? copy(buf.result) : nothing
end

"""Run one simulation for θ and return its distance to the data (see abc_distance!)."""
abc_distance(θ::AbstractVector{<:Real}, s::ModelState; eps::Real = Inf,
             coinf::Real = COINF_FIXED) =
    abc_distance!(θ, s, alloc_sim_buffer(s); eps = eps, coinf = coinf)

# ─── Per-simulation workspace: SimBuffer ─────────────────────────────────────
# Since the C core (2026-12-08) the big per-bacterium arrays live inside the C
# call (malloc'ed per run; the OS only maps touched pages).  A SimBuffer now
# holds the small, re-usable pieces: the C input view of the data, the
# simulated statistic and the observed statistic as Float64.

mutable struct SimBuffer
    core     ::CoreInput         # the data in the C core's layout
    result   ::Matrix{Int32}     # nC*nD × nT  simulated summary statistic (written by C)
    mIg0_f   ::Matrix{Float64}   # Float64 copy of the observed statistic (constant)
    θ64      ::Vector{Float64}   # θ as a contiguous Float64 vector for C
end

"""Allocate one SimBuffer for the given ModelState (one per concurrent simulation)."""
function alloc_sim_buffer(s::ModelState)
    nT = length(s.eqm_dates);  nR = s.n_class * s.nD
    # θ64 is the CORE vector (one longer than the fitted one: it holds coInf).
    return SimBuffer(CoreInput(s), zeros(Int32, nR, nT), Float64.(s.mIg0),
                     zeros(n_core_theta(s.nD, s.nV)))
end

# ─── BufferPool: hand out SimBuffers safely to parallel tasks ────────────────
#
# A BufferPool is a small queue (a Channel) holding exactly N buffers.  A task
# `take!`s one (waiting if all are in use), runs its simulation, and `put!`s it
# back.  No buffer is ever shared, and at most N exist.  (Picking buffers by
# Threads.threadid() is unsafe: tasks can move between threads.)

"""A fixed-size, thread-safe pool of SimBuffers (one per concurrent simulation)."""
struct BufferPool
    ch   ::Channel{SimBuffer}
    size ::Int
end

"""Create a pool of `n` SimBuffers for state `s`."""
function BufferPool(s::ModelState, n::Int)
    ch = Channel{SimBuffer}(n)
    for _ in 1:n; put!(ch, alloc_sim_buffer(s)); end
    return BufferPool(ch, n)
end

"""
    with_buffer(f, pool)

Borrow a buffer, run `f(buf)`, and ALWAYS return the buffer to the pool,
even if `f` throws an error (that is what `try … finally` guarantees).
"""
function with_buffer(f, pool::BufferPool)
    buf = take!(pool.ch)
    try
        return f(buf)
    finally
        put!(pool.ch, buf)
    end
end

"""Approximate memory held by one SimBuffer, in MB (for log messages)."""
buffer_mb(buf::SimBuffer) = Base.summarysize(buf) / 2^20

# ─── Optional detailed output (R keepGenotypes = TRUE) ───────────────────────

"""
SimRecord collects what R's m.nfds(..., keepGenotypes = TRUE) returns besides
the summary statistic (genotype and deme numbers are 1-based here):
  * the infection history book: cleared infections, at most `max_hist` per
    month (a uniform random subset when more cleared, = R maxHist);
    h_imm = true when the clearance was by immunity (x_m);
  * the final population: host ID, genotype, deme, number of bacteria in the
    same host (f_ncoinf), distinct strains in that host (f_nstr) and the
    host's strain ceiling (f_cap);
  * blocked: per simulated month, the offspring bursts blocked by a host's
    strain ceiling.
Pass one to simulate!(θ, s, buf; rec = SimRecord()).
"""
mutable struct SimRecord
    max_hist ::Int
    h_hid    ::Vector{Int64};  h_geno ::Vector{Int32};  h_deme ::Vector{Int32}
    h_age    ::Vector{Float64}; h_tinf ::Vector{Int};   h_tclr ::Vector{Int}
    h_ncoinf ::Vector{Int32};  h_imm  ::Vector{Bool}
    f_hid    ::Vector{Int64};  f_geno ::Vector{Int32};  f_deme ::Vector{Int32}
    f_ncoinf ::Vector{Int32};  f_nstr ::Vector{Int32};  f_cap  ::Vector{Int32}
    f_tinf   ::Int
    blocked  ::Vector{Int}
end
SimRecord(max_hist::Int = 500) =
    SimRecord(max_hist, Int64[], Int32[], Int32[], Float64[], Int[], Int[], Int32[], Bool[],
              Int64[], Int32[], Int32[], Int32[], Int32[], Int32[], 0, Int[])

function reset!(r::SimRecord)
    for v in (r.h_hid, r.h_geno, r.h_deme, r.h_age, r.h_tinf, r.h_tclr, r.h_ncoinf, r.h_imm,
              r.f_hid, r.f_geno, r.f_deme, r.f_ncoinf, r.f_nstr, r.f_cap, r.blocked)
        empty!(v)
    end
    r.f_tinf = 0
    return r
end

"""Julia mirror of the C struct `nfds_record` (field order/types must match)."""
mutable struct CRecord
    max_hist::Int64
    nh::Int64
    h_id::Ptr{Int64}; h_geno::Ptr{Int32}; h_deme::Ptr{Int32}; h_age::Ptr{Float64}
    h_tinf::Ptr{Int32}; h_tclr::Ptr{Int32}; h_ncoinf::Ptr{Int32}; h_imm::Ptr{Int32}
    nf::Int64
    f_id::Ptr{Int64}; f_geno::Ptr{Int32}; f_deme::Ptr{Int32}; f_ncoinf::Ptr{Int32}
    f_nstr::Ptr{Int32}; f_cap::Ptr{Int32}
    f_tinf::Int32
    nmonth::Int32
    blocked::Ptr{Int64}
end
CRecord(max_hist::Integer) = CRecord(max_hist, 0, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL,
                                     C_NULL, C_NULL, 0, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL,
                                     C_NULL, 0, 0, C_NULL)

# Copy n elements from a C array into a new Julia vector of type T (+ shift).
_cp(::Type{T}, p::Ptr, n::Integer, shift = 0) where {T} =
    n == 0 ? T[] : T[T(unsafe_load(p, i)) + shift for i in 1:n]

"""Copy a filled CRecord into the Julia SimRecord (1-based genotype/deme)."""
function copy_record!(r::SimRecord, c::CRecord)
    nh = Int(c.nh);  nf = Int(c.nf)
    r.h_hid = _cp(Int64, c.h_id, nh);         r.h_geno = _cp(Int32, c.h_geno, nh, 1)
    r.h_deme = _cp(Int32, c.h_deme, nh, 1);   r.h_age = _cp(Float64, c.h_age, nh)
    r.h_tinf = _cp(Int, c.h_tinf, nh);        r.h_tclr = _cp(Int, c.h_tclr, nh)
    r.h_ncoinf = _cp(Int32, c.h_ncoinf, nh);  r.h_imm = [unsafe_load(c.h_imm, i) != 0 for i in 1:nh]
    r.f_hid = _cp(Int64, c.f_id, nf);         r.f_geno = _cp(Int32, c.f_geno, nf, 1)
    r.f_deme = _cp(Int32, c.f_deme, nf, 1);   r.f_ncoinf = _cp(Int32, c.f_ncoinf, nf)
    r.f_nstr = _cp(Int32, c.f_nstr, nf);      r.f_cap = _cp(Int32, c.f_cap, nf)
    r.f_tinf = Int(c.f_tinf);                 r.blocked = _cp(Int, c.blocked, Int(c.nmonth))
    return r
end

# ─── The simulation (equiv. R m.nfds) ─────────────────────────────────────────

const _CODE_OK, _CODE_FAIL, _CODE_EARLY = Int32(1), Int32(0), Int32(2)

"""
    sim_core!(θ, s, buf; rec, obs, eps, seed) → (code, dist)

Low-level call into the C core (nfds_simulate in src_v2_c/nfds_core.c).
  * The C core gets its own 64-bit seed drawn from Julia's task-local RNG, so
    `Random.seed!(x)` before the call makes the run reproducible.
  * obs = true → C also computes the distance to the observed statistic and
    may stop early once the running distance reaches `eps`.
  * code: 1 finished, 0 failed (R would return NULL), 2 stopped early.
  * seed = an explicit UInt64 seed for the C generator (default: drawn from
    Julia's RNG).  The R front end accepts the same seed, which is how the
    tests check that R and Julia give identical runs.
  * coinf = the co-infection parameter, which is NOT fitted (COINF_FIXED = 0,
    user decision 2026-12-15).  θ is the FITTED vector (param_names); the
    constant is spliced into position CORE_I_COINF of the core vector here, so
    the C core (and therefore the model) is unchanged.
"""
function sim_core!(θ::AbstractVector{<:Real}, s::ModelState, buf::SimBuffer;
                   rec::Union{Nothing, SimRecord} = nothing, obs::Bool = false, eps::Real = Inf,
                   seed::Union{Nothing, UInt64} = nothing, coinf::Real = COINF_FIXED)
    length(θ) == length(buf.θ64) - 1 ||
        throw(ArgumentError("θ has $(length(θ)) values; expected $(length(buf.θ64) - 1) (see param_names)"))
    # Fitted θ → core θ: … migration | coInf | x_m …   (one splice, no allocation)
    @inbounds for i in eachindex(θ)
        buf.θ64[i < CORE_I_COINF ? i : i + 1] = θ[i]
    end
    @inbounds buf.θ64[CORE_I_COINF] = coinf
    seed = something(seed, rand(UInt64))    # one draw from Julia's RNG seeds the C generator
    dist = Ref(NaN)
    crec = rec === nothing ? nothing : CRecord(rec.max_hist)
    f = core_fn(:nfds_simulate)
    # GC.@preserve: keep the arrays whose addresses C uses alive and unmoved.
    code = GC.@preserve buf begin
        ccall(f, Int32,
              (Ref{CData}, Ptr{Float64}, Int32, UInt64, Ptr{Int32}, Ptr{Float64}, Float64,
               Ref{Float64}, Ptr{CRecord}),
              buf.core.cdata, buf.θ64, Int32(length(buf.θ64)), seed, buf.result,
              obs ? pointer(buf.mIg0_f) : Ptr{Float64}(C_NULL), Float64(eps), dist,
              crec === nothing ? Ptr{CRecord}(C_NULL) : pointer_from_objref(crec))
    end
    if crec !== nothing
        GC.@preserve crec begin
            code == _CODE_OK ? copy_record!(rec, crec) : reset!(rec)
            ccall(core_fn(:nfds_record_free), Cvoid, (Ptr{CRecord},), pointer_from_objref(crec))
        end
    end
    code == -1 && throw(ArgumentError("C core: wrong number of parameters"))
    code == -2 && throw(ArgumentError("C core: total host travel out of a deme ≥ 1"))
    code == -3 && throw(OutOfMemoryError())
    code == -4 && throw(ArgumentError("C core: x_m must be in [0, 1] and coInf ≥ 0"))
    return code, dist[]
end

"""
    simulate!(θ, s, buf; rec = nothing) → Bool

One forward run of the NFDS model (the C core; = R m.nfds()).  Writes the
simulated summary statistic into buf.result and returns true, or returns
false when R would return NULL (a deme empties, the population dies out or
reaches 10 × k).  θ is in prior units (see the parameter table).
"""
function simulate!(θ::AbstractVector{<:Real}, s::ModelState, buf::SimBuffer;
                   rec::Union{Nothing, SimRecord} = nothing, coinf::Real = COINF_FIXED)
    code, _ = sim_core!(θ, s, buf; rec = rec, coinf = coinf)
    return code == _CODE_OK
end

# ─── ABC distance [= R nfds_jsd] ──────────────────────────────────────────────

"""
Distance between a simulated and the observed summary statistic, with R's
rules (src_v2_r/nfds.r nfds_jsd): the sum over survey months of the JSD, or the
maximum nT × log(2) when the simulation failed or any month gives a
non-finite JSD (e.g. an empty column).  (The C core computes the same thing
internally; this Julia version is kept for tests and analysis.)
"""
function nfds_distance(sim::AbstractMatrix, obs::AbstractMatrix)
    worst = size(obs, 2) * log(2)
    d = 0.0
    for t in 1:size(obs, 2)
        d += jsd(view(sim, :, t), view(obs, :, t))
    end
    return isfinite(d) ? d : worst
end

"""
    abc_distance!(θ, s, buf; eps = Inf) → Float64

Run one simulation and return its distance to the observed statistic
(nT × log 2 when the run fails).

EARLY REJECTION: with a finite `eps` (the current ABC threshold) the C core
stops at the first survey month where the running distance already reaches
eps, and the (partial, ≥ eps) distance is returned.  Distances are sums of
non-negative monthly terms, so such a run could never be accepted: the set of
accepted particles is exactly the same as without early stopping, but
rejected runs cost less.
"""
function abc_distance!(θ::AbstractVector{<:Real}, s::ModelState, buf::SimBuffer;
                       eps::Real = Inf, coinf::Real = COINF_FIXED)
    _, d = sim_core!(θ, s, buf; obs = true, eps = eps, coinf = coinf)
    return d
end
