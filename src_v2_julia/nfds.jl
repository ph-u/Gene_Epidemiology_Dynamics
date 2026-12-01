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
#      pre-vaccine values.  (A matrix product — see "★" below.)
#   C. Each bacterium gets a host of a random age (ages taken from the data).
#   D. Vaccine pressure: vaccine-type bacteria in vaccinated hosts reproduce less.
#   E. Offspring numbers are random (Poisson, or Negative-Binomial if coInf > 0).
#   F. Offspring of one parent share a new host; with coInf > 0 some hosts are
#      also shared by offspring of two different parents of the SAME deme
#      (co-infection).  A host therefore never holds bacteria from two demes.
#   G. Hosts may travel between demes; outside bacteria immigrate.
#   H. In survey months, draw as many bacteria as were sequenced in the real
#      survey and count them by (vaccine type × sequence cluster × deme).
# The ABC (model.jl) compares these counts with the real survey using the
# Jensen–Shannon divergence and searches for parameters that make them close.

# @isdefined guard: if func.jl was already included (e.g. from runtests.jl),
# skip re-loading it.  joinpath(@__DIR__, ...) works from any working directory.
@isdefined(jsd) || include(joinpath(@__DIR__, "func.jl"))

using CSV, DataFrames, Distributions, StatsBase, JLD2
using LinearAlgebra: mul!
using Statistics: mean, median
using Random
using Printf: @printf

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
            nT == 0 ? 0.0 : median(vec(sum(mIg0; dims = 1))), length(a_lev), 5 + nD * (nD - 1) + nV)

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
# posterior and an R posterior can be compared column by column:
#
#  Idx  Name            prior (= R)       used in the simulation as
#  ───  ──────────────  ────────────────  ────────────────────────────────────
#   1   propStrong      U(0, 1)           share of loci under strong NFDS
#   2   fSelected       U(1e-6, 0.22)     log1p(fSelected)  (strong loci)
#   3   wSelected       U(1e-6, 0.15)     log1p(wSelected)  (weak loci)
#   4   migration       U(0, 1)           × 0.2  immigration per month
#   5   coInf           U(0, 1)           NegBin overdispersion (0 = Poisson)
#   6…  mWithin_d1_d2   U(0, 1)           × 0.1  host travel d1 → d2 per month
#   …   vSelected1..V   U(0, 1)           × 0.5  vaccine efficacy

"""Ordered parameter names for nD demes and nV vaccines (= R prior_dist order)."""
function param_names(nD::Int, nV::Int)
    base = ["propStrong", "fSelected", "wSelected", "migration", "coInf"]
    mw   = ["mWithin_$(d1)_$(d2)" for d1 in 1:nD for d2 in 1:nD if d1 ≠ d2]
    vs   = ["vSelected$v" for v in 1:nV]
    return [base; mw; vs]
end

"""Lower and upper bound of the uniform prior of each parameter (= R model.r)."""
function prior_bounds(nD::Int, nV::Int)
    n  = 5 + nD * (nD - 1) + nV
    lo = zeros(n);  hi = ones(n)
    lo[2] = 1e-6;  hi[2] = 0.22         # fSelected
    lo[3] = 1e-6;  hi[3] = 0.15         # wSelected
    return lo, hi
end

# ─── Forward simulation: convenience wrappers ────────────────────────────────
# simulate!() below is the only implementation.  These wrappers build a fresh
# SimBuffer per call — fine for tests and interactive use, NOT for the ABC loop
# (model.jl re-uses buffers through a BufferPool).

"""
Simulate one run for parameter vector θ (prior units, see table above).
Returns the simulated summary-statistic matrix (same shape as state.mIg0),
or `nothing` if the run failed (extinction or population runaway).
"""
function simulate(θ::AbstractVector{<:Real}, s::ModelState)
    buf = alloc_sim_buffer(s)
    return simulate!(θ, s, buf) ? copy(buf.result) : nothing
end

"""Run one simulation for θ and return its distance to the data (see abc_distance!)."""
abc_distance(θ::AbstractVector{<:Real}, s::ModelState) =
    abc_distance!(θ, s, alloc_sim_buffer(s))

# ─── Scratch space for one simulation: SimBuffer ─────────────────────────────
#
# Analogy: a SimBuffer is a workbench.  Instead of buying new tools (allocating
# arrays) every simulated month, each worker gets one workbench and re-uses it
# for every simulation.  That keeps memory flat and predictable.
#
# Capacity.  R rejects a month whose offspring total reaches popRunaway = 10 × k,
# and immigration then adds at most round(k) bacteria (a Binomial(round(k), p)
# draw).  So the population can never exceed 11 × k, and every per-bacterium
# vector is sized for that.  For the Massachusetts data (k = 800 000) that is
# 8.8 million slots ≈ 0.5 GB of ADDRESS space per buffer, but the operating
# system only gives a page real memory when it is first written, and a typical
# run only ever touches ~1–2 × k slots (~0.1 GB).  The peak memory therefore
# stays close to what is actually simulated.
#
# Index-like vectors (genotype number, deme number, scratch positions) are
# Int32 (4 bytes, holds values up to ~2.1 billion).  Host IDs are Int64
# because they keep counting up for the whole run.

mutable struct SimBuffer
    # Fixed-shape matrices — same shape every call.
    cnt      ::Matrix{Float64}   # nG × nD  genotype counts per deme (Float64 for fast BLAS)
    freq     ::Matrix{Float64}   # nD × nL  gene frequencies per deme
    adj      ::Matrix{Float64}   # nD × nL  (equilibrium − current) × selection coefficient
    nfds_fit ::Matrix{Float64}   # nG × nD  NFDS fitness per genotype and deme
    result   ::Matrix{Int}       # nC*nD × nT  simulated summary statistic
    result_f ::Matrix{Float64}   # Float64 copy of result for the JSD
    mIg0_f   ::Matrix{Float64}   # Float64 copy of the observed statistic (constant)
    sEl      ::Vector{Float64}   # nL  per-locus selection coefficient
    mW       ::Matrix{Float64}   # nD × nD  host travel probabilities

    # Pre-computed running totals (CDFs) for drawing random categories with a
    # single binary search.
    age_cdf  ::Matrix{Float64}   # nA × nD  host age per deme
    dProp_cdf::Vector{Float64}   # nD       immigrant destination deme
    mP0_cdf  ::Matrix{Float64}   # nG × nD  immigrant genotype per deme

    # Per-bacterium vectors (capacity max_n; the live part is 1:n).
    # gen/dem/hid and new_gen/new_dem/new_hid are swapped each month instead
    # of allocating new arrays.
    gen      ::Vector{Int32}     # genotype of each bacterium
    dem      ::Vector{Int32}     # deme of each bacterium
    hid      ::Vector{Int64}     # host (person) ID of each bacterium
    new_gen  ::Vector{Int32}
    new_dem  ::Vector{Int32}
    new_hid  ::Vector{Int64}
    h_age    ::Vector{Float64}   # host age this month
    λ        ::Vector{Float64}   # expected offspring
    offspring::Vector{Int}       # offspring drawn (Int64: an extreme draw can exceed Int32)
    scr1     ::Vector{Int32}     # scratch: permutation / host deme / index lists
    scr2     ::Vector{Int32}     # scratch: forwarding table / new host deme / host counts

    max_n    ::Int
end

"""
Allocate one SimBuffer for the given ModelState.
One buffer is needed per simultaneously running simulation.
"""
function alloc_sim_buffer(s::ModelState)
    max_n = floor(Int, 10 * s.k) + round(Int, s.k) + 1     # see "Capacity" above
    nT    = length(s.eqm_dates)
    nR    = s.n_class * s.nD

    age_cdf = cumsum(s.a_prob; dims = 1)
    for d in 1:s.nD; age_cdf[:, d] ./= age_cdf[end, d]; end
    dProp_cdf = cumsum(s.dProp); dProp_cdf ./= dProp_cdf[end]
    mP0_cdf   = cumsum(s.mP0; dims = 1)
    for d in 1:s.nD; mP0_cdf[:, d] ./= mP0_cdf[end, d]; end

    return SimBuffer(
        zeros(s.nG, s.nD), zeros(s.nD, s.nL), zeros(s.nD, s.nL), zeros(s.nG, s.nD),
        zeros(Int, nR, nT), zeros(nR, nT), Float64.(s.mIg0),
        zeros(s.nL), zeros(s.nD, s.nD),
        age_cdf, dProp_cdf, mP0_cdf,
        Vector{Int32}(undef, max_n), Vector{Int32}(undef, max_n), Vector{Int64}(undef, max_n),
        Vector{Int32}(undef, max_n), Vector{Int32}(undef, max_n), Vector{Int64}(undef, max_n),
        Vector{Float64}(undef, max_n), Vector{Float64}(undef, max_n), Vector{Int}(undef, max_n),
        Vector{Int32}(undef, max_n), Vector{Int32}(undef, max_n),
        max_n)
end

# ─── BufferPool: hand out SimBuffers safely to parallel tasks ────────────────
#
# A BufferPool is a small queue (a Channel) holding exactly N buffers.  A task
# `take!`s one (waiting if all are in use), runs its simulation, and `put!`s it
# back.  No buffer is ever shared, and at most N exist, so peak memory is fixed
# in advance.  (Picking buffers by Threads.threadid() is unsafe: tasks can move
# between threads, and from Julia 1.12 thread ids no longer start at 1.)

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

"""Approximate address space reserved by one SimBuffer, in MB (for log messages)."""
buffer_mb(buf::SimBuffer) = Base.summarysize(buf) / 2^20

# ─── Optional detailed output (R keepGenotypes = TRUE) ───────────────────────

"""
SimRecord collects what R's m.nfds(..., keepGenotypes = TRUE) returns besides
the summary statistic:
  * the infection history book (hHist): cleared infections, at most 500 per
    month (a random subset when more cleared, = R maxHist);
  * the final population (host ID, genotype, deme, number of bacteria in the
    same host) for the host-state table.
Pass one to simulate!(θ, s, buf; rec = SimRecord()).
"""
mutable struct SimRecord
    max_hist ::Int
    # history book, one entry per recorded clearance
    h_hid    ::Vector{Int64};  h_geno ::Vector{Int32};  h_deme ::Vector{Int32}
    h_age    ::Vector{Float64}; h_tinf ::Vector{Int};   h_tclr ::Vector{Int}
    h_ncoinf ::Vector{Int32}
    # final population
    f_hid    ::Vector{Int64};  f_geno ::Vector{Int32};  f_deme ::Vector{Int32}
    f_ncoinf ::Vector{Int32};  f_tinf ::Int
end
SimRecord(max_hist::Int = 500) =
    SimRecord(max_hist, Int64[], Int32[], Int32[], Float64[], Int[], Int[], Int32[],
              Int64[], Int32[], Int32[], Int32[], 0)

function reset!(r::SimRecord)
    for v in (r.h_hid, r.h_geno, r.h_deme, r.h_age, r.h_tinf, r.h_tclr, r.h_ncoinf,
              r.f_hid, r.f_geno, r.f_deme, r.f_ncoinf)
        empty!(v)
    end
    r.f_tinf = 0
    return r
end

"""
Count how many bacteria share each host.  Host IDs of the live population
always lie in host_base+1 … h_ctr (see simulate!), so a plain array indexed by
(ID − host_base) does the job.  Counts go into buf.scr2[1:h_ctr-host_base].
"""
function count_hosts!(buf::SimBuffer, n::Int, host_base::Int64, h_ctr::Int64)
    m = Int(h_ctr - host_base)
    fill!(view(buf.scr2, 1:m), 0)
    for i in 1:n
        buf.scr2[buf.hid[i] - host_base] += 1
    end
    return m
end

# ─── The simulation (equiv. R m.nfds) ─────────────────────────────────────────

"""
    simulate!(θ, s, buf; rec = nothing) → Bool

One forward run of the NFDS model, following src_v2_r/nfds.r m.nfds().
Writes the simulated summary statistic into buf.result and returns true, or
returns false when R would return NULL (a deme empties, the population dies
out or reaches 10 × k).  θ is in prior units (see the parameter table).
With `rec` (a SimRecord) the infection history and final population are kept.
"""
function simulate!(θ::AbstractVector{<:Real}, s::ModelState, buf::SimBuffer;
                   rec::Union{Nothing, SimRecord} = nothing)
    nD = s.nD;  nV = s.nV;  nL = s.nL;  nG = s.nG;  nC = s.n_class

    # ── Parameters [= R nfds.r "Parameter transformation"] ────────────────
    prop_strong = θ[1]
    f_sel       = θ[2]
    w_sel       = θ[3]
    migration   = θ[4] * 0.2
    co_inf      = θ[5]
    mW = buf.mW;  fill!(mW, 0.0);  pair = 5
    for d1 in 1:nD, d2 in 1:nD
        d1 == d2 && continue
        pair += 1;  mW[d1, d2] = θ[pair] * 0.1
    end
    for d in 1:nD   # [= R stopifnot(rowSums(mWithin) < 1)]
        sum(view(mW, d, :)) < 1 + 1e-9 || throw(ArgumentError("total travel out of deme $d ≥ 1"))
    end
    lVs = [log1p(-θ[5 + nD * (nD - 1) + v] * 0.5) for v in 1:nV]   # log(1 − efficacy) [= R lVs]

    # Per-locus NFDS weights [= R]  sEl = log1p(w); strongest floor(L·propStrong) → log1p(f)
    fill!(buf.sEl, log1p(w_sel))
    n_strong = floor(Int, nL * prop_strong)
    for j in 1:n_strong;  buf.sEl[s.sel_rank[j]] = log1p(f_sel);  end

    pop_runaway = 10 * s.k                       # [= R popRunaway]
    k_round     = round(Int, s.k)
    rec === nothing || reset!(rec)

    # ── Initial population [= R nfds.r "Initial population"] ──────────────
    # nInit bacteria per deme (25 % of kD for the Massachusetts input), each a
    # random pre-vaccine isolate of that deme; every bacterium in its own host.
    n = 0
    for d in 1:nD, _ in 1:s.n_init[d]
        n += 1
        buf.gen[n] = rand(s.tag_pre[d]);  buf.dem[n] = d;  buf.hid[n] = n
    end
    h_ctr     = Int64(n)     # last host ID handed out          [= R hCtr]
    host_base = Int64(0)     # live hosts have IDs host_base+1 … h_ctr
    t_inf     = s.t_min      # month the current infections began [= R tInf]

    fill!(buf.result, 0)
    t_ptr = 1

    # ═══ Main loop: one iteration per month [= R tIme] ═════════════════════
    for t in (s.t_min + 1):s.n_gen

        # ── A. Genotype counts per deme ───────────────────────────────────
        fill!(buf.cnt, 0.0)
        for i in 1:n;  buf.cnt[buf.gen[i], buf.dem[i]] += 1.0;  end
        nPer = vec(sum(buf.cnt; dims = 1))
        any(<(1), nPer) && return false          # [= R if(any(nPer < 1)) return(NULL)]

        # ── B. ★ NFDS fitness [= R nfdsU = exp(G0 %*% ((eqm.pre − t2r) * sEl))] ──
        # freq[d, l]      = share of bacteria in deme d that carry gene l
        # adj[d, l]       = (pre-vaccine share − current share) × weight of gene l
        # nfds_fit[g, d]  = exp( Σ over genes carried by g of adj[d, gene] )
        # A gene that is now rarer than before the vaccine gives a positive term.
        mul!(buf.freq, buf.cnt', s.G0)
        buf.freq ./= nPer
        buf.adj .= (s.eqm_pre' .- buf.freq) .* buf.sEl'
        mul!(buf.nfds_fit, s.G0, buf.adj')
        buf.nfds_fit .= exp.(buf.nfds_fit)

        # ── C–E. Host age, vaccine, offspring ─────────────────────────────
        surv = 1 - migration                     # [= R × (1 − migration)]
        for i in 1:n
            g = buf.gen[i];  d = buf.dem[i]
            # C. new host, new age [= R hAge ~ aProb[, deme]]
            age = s.a_lev[searchsortedfirst(view(buf.age_cdf, :, d), rand())]
            buf.h_age[i] = age
            # D. vaccine [= R cOv = (t ≥ start) & (age − (t − start) < window)] × uptake
            #    "age − (t − start)" = the host's age when the vaccine started;
            #    only hosts YOUNGER than the window at that time were offered it.
            lvp = 0.0
            for v in 1:nV
                sv = s.vstart[v, d]
                (t >= sv && age - (t - sv) < s.a_coh[v, d]) || continue
                lvp += s.u_pt[v, d] * s.VTmat[g, v] * lVs[v]
            end
            # E. expected offspring [= R pi.Omega × kD/nPer]
            λ = buf.nfds_fit[g, d] * exp(lvp) * surv * (s.kD[d] / nPer[d])
            # A non-finite or astronomically large rate means R's rpois/rnbinom
            # would give NA or a total far above popRunaway → R returns NULL.
            (isfinite(λ) && λ < 1e15) || return false
            buf.λ[i] = λ
        end
        total_off = 0
        if co_inf < 1e-5                          # [= R rpois]
            for i in 1:n
                o = rand(Poisson(buf.λ[i]));  buf.offspring[i] = o;  total_off += o
            end
        else                                      # [= R rnbinom(mu = λ, size = 1/coInf)]
            r = 1 / co_inf
            for i in 1:n
                o = rand(NegativeBinomial(r, r / (r + buf.λ[i])))
                buf.offspring[i] = o;  total_off += o
            end
        end
        (total_off < 1 || total_off >= pop_runaway) && return false   # [= R]

        # ── Infection history: record clearances [= R keepGenotypes block] ─
        # A bacterium with no offspring has cleared from its host.
        if rec !== nothing
            count_hosts!(buf, n, host_base, h_ctr)
            nclr = 0
            for i in 1:n
                buf.offspring[i] == 0 && (nclr += 1; buf.scr1[nclr] = i)
            end
            take = min(nclr, rec.max_hist)
            for j in 1:take       # random subset without replacement [= R sample(clr, maxHist)]
                r = rand(j:nclr);  buf.scr1[j], buf.scr1[r] = buf.scr1[r], buf.scr1[j]
                i = buf.scr1[j]
                push!(rec.h_hid, buf.hid[i]);   push!(rec.h_geno, buf.gen[i])
                push!(rec.h_deme, buf.dem[i]);  push!(rec.h_age, buf.h_age[i])
                push!(rec.h_tinf, t_inf);       push!(rec.h_tclr, t)
                push!(rec.h_ncoinf, buf.scr2[buf.hid[i] - host_base])
            end
        end

        # ── F. New hosts and co-infection [= R nfds.r "assign new host IDs"] ─
        # Parent number p (counting only parents with offspring, p = 1..nNew)
        # gets a brand-new host, ID h_ctr + p; all its offspring live there.
        n_new = 0
        for i in 1:n;  buf.offspring[i] > 0 && (n_new += 1);  end
        new_base = h_ctr
        h_ctr   += n_new

        # Cross-genotype co-infection [= R "forwarding-address book"]:
        # Within each deme, nMrg random pairs of parents (A, B) are chosen and
        # B's offspring move into A's host.  Pairs are drawn ONLY among parents
        # of the same deme (2026-12-01, model owner's decision), so a host never
        # holds bacteria from two demes; bacteria change deme only by host
        # travel (mWithin) or immigration.  With one deme this is the same
        # random draws and result as before.
        # scr1 = this deme's parents, shuffled (first nMrg = A, next nMrg = B);
        # scr2[p] = whose host parent p's offspring end up in.
        merged = false
        if co_inf > 0 && n_new >= 2
            p_mrg = co_inf / (1 + co_inf)
            fwd = view(buf.scr2, 1:n_new);  fwd .= 1:n_new
            for dd in 1:nD
                m = 0;  p = 0                     # parents (numbered 1..nNew) living in deme dd
                for i in 1:n
                    buf.offspring[i] > 0 || continue
                    p += 1
                    (nD == 1 || buf.dem[i] == dd) && (m += 1; buf.scr1[m] = p)
                end
                m >= 2 || continue
                n_mrg = rand(Binomial(m ÷ 2, p_mrg))
                (n_mrg > 0 && 2 * n_mrg <= m) || continue
                pm = view(buf.scr1, 1:m)
                for j in 1:2n_mrg                 # only the first 2·nMrg places matter
                    r = rand(j:m);  pm[j], pm[r] = pm[r], pm[j]
                end
                for j in 1:n_mrg;  fwd[pm[n_mrg + j]] = pm[j];  end
                merged = true
            end
        end

        # Expand to the offspring generation [= R kEep = rep(seq_along(gen1), oFf)]
        ptr = 0;  p = 0
        for i in 1:n
            o = buf.offspring[i];  o == 0 && continue
            p += 1
            h = new_base + (merged ? buf.scr2[p] : p)
            g = buf.gen[i];  d = buf.dem[i]
            for _ in 1:o
                ptr += 1
                buf.new_gen[ptr] = g;  buf.new_dem[ptr] = d;  buf.new_hid[ptr] = h
            end
        end
        buf.gen, buf.new_gen = buf.new_gen, buf.gen
        buf.dem, buf.new_dem = buf.new_dem, buf.dem
        buf.hid, buf.new_hid = buf.new_hid, buf.hid
        n = ptr;  host_base = new_base;  t_inf = t

        # ── G1. Host travel between demes [= R "HETEROGENEOUS METAPOPULATION"] ─
        # Decided per HOST so co-infecting bacteria travel together.  A host's
        # "home" deme is the deme of its first bacterium (= R uHdeme0); since
        # merges stay within a deme, all its bacteria share that deme.
        if nD > 1 && any(>(0), mW)
            home = view(buf.scr1, 1:n_new);  fill!(home, 0)
            for i in 1:n
                h = buf.hid[i] - host_base
                home[h] == 0 && (home[h] = buf.dem[i])
            end
            dest = view(buf.scr2, 1:n_new);  dest .= home
            for h in 1:n_new
                dd = home[h];  dd == 0 && continue     # ID not in use (merged away)
                p_leave = sum(view(mW, dd, :))         # diagonal is 0
                (p_leave > 0 && rand() < p_leave) || continue
                u = rand() * p_leave;  acc = 0.0;  to = dd
                for d2 in 1:nD                         # destination ∝ mW[dd, d2]
                    d2 == dd && continue
                    acc += mW[dd, d2];  to = d2
                    u <= acc && break
                end
                dest[h] = to
            end
            for i in 1:n
                h = buf.hid[i] - host_base
                dest[h] != home[h] && (buf.dem[i] = dest[h])
            end
        end

        # ── G2. Immigration from outside [= R nMig ~ Binomial(round(k), min(1, m·k/n))] ─
        # On average m·k immigrants per month; each goes to a deme in proportion
        # to deme size, has a genotype from that deme's SC-balanced pool, and a
        # new host of its own.
        if migration > 0
            n_mig = rand(Binomial(k_round, min(1.0, migration * s.k / n)))
            n + n_mig > buf.max_n && return false    # cannot happen (see "Capacity")
            for _ in 1:n_mig
                d = searchsortedfirst(buf.dProp_cdf, rand())
                n += 1;  h_ctr += 1
                buf.gen[n] = searchsortedfirst(view(buf.mP0_cdf, :, d), rand())
                buf.dem[n] = d;  buf.hid[n] = h_ctr
            end
        end

        # ── H. Survey months: sample like the real survey [= R rec.eQm] ───
        # Draw nObs[month, deme] bacteria (with replacement) from each deme and
        # count them by class.
        if t_ptr <= length(s.eqm_dates) && t == s.eqm_dates[t_ptr]
            for d in 1:nD
                n_td = s.nObs[t_ptr, d];  n_td == 0 && continue
                m = 0
                for i in 1:n;  buf.dem[i] == d && (m += 1; buf.scr1[m] = i);  end
                m == 0 && return false                 # [= R if(!length(iD)) return(NULL)]
                for _ in 1:n_td
                    i = buf.scr1[rand(1:m)]
                    buf.result[(d - 1) * nC + s.class_idx[buf.gen[i]], t_ptr] += 1
                end
            end
            t_ptr += 1
        end
    end   # ═══ end of monthly loop ═════════════════════════════════════════

    # ── Final population snapshot [= R hostState] ─────────────────────────
    if rec !== nothing
        count_hosts!(buf, n, host_base, h_ctr)
        resize!(rec.f_hid, n);  resize!(rec.f_geno, n)
        resize!(rec.f_deme, n); resize!(rec.f_ncoinf, n)
        for i in 1:n
            rec.f_hid[i]  = buf.hid[i];  rec.f_geno[i] = buf.gen[i]
            rec.f_deme[i] = buf.dem[i];  rec.f_ncoinf[i] = buf.scr2[buf.hid[i] - host_base]
        end
        rec.f_tinf = t_inf
    end
    return true
end

# ─── ABC distance [= R nfds_jsd] ──────────────────────────────────────────────

"""
Distance between a simulated and the observed summary statistic, with R's
rules (src_v2_r/nfds.r nfds_jsd): the sum over survey months of the JSD, or the
maximum nT × log(2) when the simulation failed or any month gives a
non-finite JSD (e.g. an empty column).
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
In-place ABC distance: runs simulate! into buf and compares buf.result with
the observed statistic.  Returns nT × log(2) on simulation failure.
"""
function abc_distance!(θ::AbstractVector{<:Real}, s::ModelState, buf::SimBuffer)
    simulate!(θ, s, buf) || return length(s.eqm_dates) * log(2)
    buf.result_f .= buf.result
    return nfds_distance(buf.result_f, buf.mIg0_f)
end
