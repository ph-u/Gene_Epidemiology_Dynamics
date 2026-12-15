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
# ── SPEED (2026-12-08) ───────────────────────────────────────────────────────
# Every simulation runs in the shared C core (src_v2_c/nfds_core.c, see
# nfds.jl).  On top of that, from generation 2 on each proposal is simulated
# with EARLY REJECTION: the core stops at the first survey month where the
# running distance already reaches the current threshold ε (the distance is a
# sum of non-negative monthly terms, so that proposal can never be accepted).
# The accepted particles, their weights and distances are exactly those of a
# full run; only rejected proposals get cheaper.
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
#   NFDS_GOOD_REGION = "lo,hi": use this good region instead of running the pilot
#   PILOT=region = run only the good-region pilot (writes res/csv/pilot_good_region.csv)
#   NFDS_N_PARTICLES = particles per generation (default 500)
#   RESUME: a folder that already holds res/csv/all_accepted_particles.csv is
#           continued automatically (resubmit the same seed after a time-out)
#
# STOPPING (2026-12-08): before the fit, pilot_good_region() finds the range of
# distances that good parameters produce; the fit's final threshold ε is placed
# inside that range and the fit stops (see run_abc_smc).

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

`eps` = the current ABC threshold: a simulation whose running distance reaches
it stops early (see abc_distance!).  Its returned distance is then only a
lower bound (≥ eps) — fine, because such a proposal is rejected anyway.
"""
function evaluate(R::Runner, Θ::AbstractMatrix, seeds::AbstractVector, g::Int, offset::Int;
                  eps::Real = Inf)
    d = Vector{Float64}(undef, size(Θ, 1))
    Threads.@threads for i in axes(Θ, 1)
        θ = Θ[i, :]
        log_θ(R, g, offset + i, θ)
        d[i] = with_buffer(R.pool) do buf
            Random.seed!(seeds[i])
            abc_distance!(θ, R.state, buf; eps = eps)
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
  2. stop if g > 1 and ε ≤ eps_min — or, with `good_region = (lo, hi)`, stop
     right after the generation whose ε was placed inside [lo, hi] (when the
     usual next ε first reaches ≤ hi it is clamped into [lo, hi]; see
     pilot_good_region).  A fit that stops for another reason first writes
     res/csv/GOOD_REGION_NOT_REACHED.txt;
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
                     runner       ::Union{Nothing, Runner} = nothing,
                     good_region  ::Union{Nothing, Tuple{Float64, Float64}} = nothing,
                     resume       ::Bool    = false)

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
    final_gen = false          # true once ε has been placed inside the good region
    reached   = good_region === nothing

    # ── RESUME (2026-12-08) ──────────────────────────────────────────────────
    # A farm job can stop before a fit is done (queue time limit, node
    # failure).  With resume = true the fit carries on
    # from the generations already in res/csv/ (all_accepted_particles.csv,
    # thresholds.csv): the last generation becomes the "previous" one, and the
    # next threshold, kernel and good-region decision are computed exactly as
    # at the end of a generation below.  Random numbers continue from a new
    # stream (seed + last generation), so a resumed fit is valid but not
    # bit-identical to an uninterrupted one.  A fit that already ended inside
    # the good region is returned unchanged.
    acc_path = joinpath(csv_dir, "all_accepted_particles.csv")
    if resume && isfile(acc_path)
        all_acc = CSV.read(acc_path, DataFrame)
        thr_path = joinpath(csv_dir, "thresholds.csv")
        isfile(thr_path) && (thresholds = CSV.read(thr_path, DataFrame;
                                                   types = Dict(:gen => Int, :dist1 => Float64,
                                                                :acceptance_rate => Float64)))
        last = maximum(all_acc.gen)
        sub  = all_acc[all_acc.gen .== last, :]
        P, dists, logw = Matrix{Float64}(sub[:, pnames]), Vector{Float64}(sub.dist1), log.(sub.pWeight)
        n_particles = nrow(sub)
        println("Resuming from generation $last ($(nrow(all_acc)) accepted particles on file)")
        if good_region !== nothing && last > 1 && nrow(thresholds) > 0 &&
           good_region[1] <= thresholds.dist1[end] <= good_region[2]
            println("This fit already ended inside the good region; nothing to do.")
            return all_acc
        end
        Random.seed!(seed + last)
        sd = empirical_sd(P)
        ε  = quantile(dists, q)
        if good_region !== nothing && ε <= good_region[2]
            ε = clamp(ε, good_region[1], good_region[2]);  final_gen = true
        end
        gen = last + 1
    end

    while gen <= max_gen
        t_gen = time()           # for the per-generation run time and throughput below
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
                d = evaluate(R, Θ, rand(UInt64, batch), gen, attempts; eps = ε)   # early rejection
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
        # Run time and throughput: use these to project the remaining run time
        # (next generation ≈ n_particles / acceptance rate simulations).
        dt = time() - t_gen
        @printf("%s | gen %d done | attempts %d | acceptance rate %.3f | %.1f h | %.2f sims/s | peak RSS %d MB\n",
                Libc.strftime(time()), gen, attempts, acc_rate, dt / 3600, attempts / max(dt, 1e-9), rss_mb())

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
        # GOOD REGION (2026-12-08, user decision): with a good region [lo, hi]
        # from pilot_good_region(), the LAST generation is run with ε inside
        # [lo, hi] and the fit stops right after it.  ε is never left above the
        # region (that would stop too early) or pushed below it (that would
        # only select lucky simulations).
        if final_gen
            println("Final generation run with ε = $(round(ε, digits = 5)) inside the good region; the fit stops.")
            reached = true
            break
        end
        if gen > 1 && ε <= eps_min
            println("The distance threshold(s) (epsilon(s)) fall(s) below the predetermined min value!")
            break
        end
        sd    = empirical_sd(P)
        new_ε = quantile(dists, q)
        if good_region !== nothing && new_ε <= good_region[2]
            # The usual next threshold has reached the good region (or jumped
            # past it): clamp it into [lo, hi] and run one final generation.
            new_ε = clamp(new_ε, good_region[1], good_region[2])
            final_gen = true
        end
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

    if !reached
        # The fit stopped (acceptance rate, attempts, stalled ε or max_gen)
        # before ε entered the good region: the result is NOT acceptable.
        msg = "WARNING: the fit stopped before ε entered the good region [$(good_region[1]), $(good_region[2])] " *
              "(last ε = $(round(ε, digits = 5))).  Do not use this posterior; see README §5.1."
        println("\n", msg)
        write(joinpath(csv_dir, "GOOD_REGION_NOT_REACHED.txt"), msg * "\n")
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

# ─── Pilot: the GOOD REGION of distances ──────────────────────────────────────
#
# Why (2026-12-08, user decision): BRREWABC's eps_min = 0.05 is never reached
# on real data — even at good parameter values a simulation is 0.15–0.18 away
# from the data on Massachusetts, purely because of the model's randomness and
# the finite survey.  The fit should stop when its threshold ε is INSIDE the
# range of distances that good parameters produce ("good region"): not above
# it (stopped too early), and not below it (only lucky runs pass).
#
# A pilot of prior draws alone cannot see this region (its best draws are far
# from the best parameters: on Massachusetts prior draws reach 0.195 at best,
# good parameters 0.145–0.175), so the pilot also searches for good parameters:
#
#   1. n0 prior points (Latin hypercube), simulated once each; the n_pre best
#      are re-scored by the mean of reps_score runs.
#   2. Refinement rounds (cross-entropy search): take the n_elite best points
#      by mean score, propose n_round new points around them (Gaussian steps
#      with the elite's spread, kept inside the prior), score each by the mean
#      of reps_score runs.  Stop after `patience` rounds without a ≥ 1 %
#      improvement of the elite's median score (or after max_rounds).
#   3. Luck check: re-simulate the n_cand best points cand_reps times each and
#      keep the one with the lowest MEDIAN distance (θ̂).
#   4. Re-simulate θ̂ n_reps times.  Good region = [q_lo, q_hi] quantiles of
#      those distances (default 5 % – 95 %).

"""
    pilot_good_region(state, seed; runner, …) → (lo, hi, θ̂, reps)

Find the good region of distances (see the comment above) and, when `csv_dir`
is given, write `pilot_good_region.csv` (lo, hi, median, number of
simulations, θ̂) and `pilot_points.csv` (every scored point, its mean distance
and number of runs).

Noise matters: at a fixed θ one simulation's distance varies by about ±0.02 on
Massachusetts — as much as the improvements the search is after — so points
are scored by the MEAN of `reps_score` runs, and the search only stops after
`patience` rounds without a ≥ 1 % improvement of the elite's median score.
"""
function pilot_good_region(state::ModelState, seed::Int;
                           runner = nothing, n0::Int = 300, n_pre::Int = 30,
                           n_round::Int = 60, reps_score::Int = 3, max_rounds::Int = 25,
                           patience::Int = 3, n_elite::Int = 15, n_cand::Int = 5,
                           cand_reps::Int = 12, n_reps::Int = 32,
                           q_lo::Float64 = 0.05, q_hi::Float64 = 0.95,
                           csv_dir::Union{Nothing, String} = nothing)
    Random.seed!(hash((seed, :pilot_good_region)));  BLAS.set_num_threads(1)
    lo, hi = prior_bounds(state.nD, state.nV)
    pnames = param_names(state.nD, state.nV)
    R = something(runner, Runner(state, Threads.nthreads()))
    println("Pilot: searching for the good region of distances …");  flush(stdout)
    n_sims = 0
    # Score points: mean distance over `reps` runs each (one parallel batch).
    function score(Θs::AbstractMatrix, reps::Int)
        X = repeat(Θs, inner = (reps, 1))
        d = evaluate(R, X, rand(UInt64, size(X, 1)), 0, n_sims)
        n_sims += size(X, 1)
        return vec(mean(reshape(d, reps, :); dims = 1))
    end

    # 1. prior points (one run each), then the best n_pre re-scored with reps_score runs
    Θ0 = lhs_prior(n0, lo, hi)
    d0 = score(Θ0, 1)
    top = partialsortperm(d0, 1:min(n_pre, n0))
    Θ = Θ0[top, :];  s = score(Θ, reps_score)
    # 2. refinement rounds around the elite (by mean score)
    best = Inf;  stale = 0
    for r in 1:max_rounds
        el  = partialsortperm(s, 1:min(n_elite, length(s)))
        E   = Θ[el, :]
        sdE = max.(vec(std(E; dims = 1)), 1e-3 .* (hi .- lo))   # keep steps > 0
        med = median(s[el])
        @printf("Pilot round %2d: elite median score %.4f | best %.4f | %d simulations\n",
                r, med, minimum(s), n_sims);  flush(stdout)
        if med < best * 0.99
            best = med;  stale = 0
        else
            (stale += 1) >= patience && break
        end
        Θn = permutedims(reduce(hcat, [perturb(view(E, rand(1:size(E, 1)), :), sdE, lo, hi)
                                       for _ in 1:n_round]))
        Θ = vcat(Θ, Θn);  s = vcat(s, score(Θn, reps_score))
    end
    # 3. luck check: the best few points, scored with more runs; keep the best median
    cand = partialsortperm(s, 1:min(n_cand, length(s)))
    meds = [begin
                X = repeat(Θ[c:c, :], cand_reps)
                v = evaluate(R, X, rand(UInt64, cand_reps), 0, n_sims);  n_sims += cand_reps
                median(v)
            end for c in cand]
    θ̂ = Θ[cand[argmin(meds)], :]
    # 4. the good region at θ̂
    reps = evaluate(R, repeat(θ̂', n_reps), rand(UInt64, n_reps), 0, n_sims);  n_sims += n_reps
    glo, ghi = quantile(reps, q_lo), quantile(reps, q_hi)
    @printf("Pilot done: good region [%.4f, %.4f] (median %.4f) from %d simulations\n",
            glo, ghi, median(reps), n_sims)
    flush(stdout)
    if csv_dir !== nothing
        mkpath(csv_dir)
        CSV.write(joinpath(csv_dir, "pilot_good_region.csv"),
                  hcat(DataFrame(lo = glo, hi = ghi, median = median(reps), q_lo = q_lo, q_hi = q_hi,
                                 n_sims = n_sims), DataFrame(permutedims(θ̂), pnames)))
        CSV.write(joinpath(csv_dir, "pilot_points.csv"),
                  hcat(DataFrame(Θ, pnames), DataFrame(score = s, runs = reps_score)))
    end
    return (lo = glo, hi = ghi, θ̂ = θ̂, reps = reps)
end

"""
Good region to use for a fit, in this order: ENV["NFDS_GOOD_REGION"] = "lo,hi";
an earlier pilot's res/csv/pilot_good_region.csv in the output folder (so a
resubmitted job, or a fit after a PILOT=region job, does not repeat it);
otherwise a new pilot_good_region().
"""
function good_region_for_fit(state::ModelState, seed::Int; runner, csv_dir)
    s = strip(get(ENV, "NFDS_GOOD_REGION", ""))
    if !isempty(s)
        v = parse.(Float64, split(s, ","))
        length(v) == 2 && v[1] <= v[2] || error("NFDS_GOOD_REGION must be \"lo,hi\" with lo ≤ hi")
        println("Good region from NFDS_GOOD_REGION: [$(v[1]), $(v[2])]")
        return (v[1], v[2])
    end
    f = joinpath(csv_dir, "pilot_good_region.csv")      # a pilot already run for this folder
    if isfile(f)
        g = CSV.read(f, DataFrame)
        println("Good region from $f: [$(g.lo[1]), $(g.hi[1])]")
        return (Float64(g.lo[1]), Float64(g.hi[1]))
    end
    g = pilot_good_region(state, seed; runner = runner, csv_dir = csv_dir)
    return (g.lo, g.hi)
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

  nfdsG_<s>.jld2            G, genotypes, demeCount, hHistStats, blocked (bursts
                            blocked by strain ceilings, per month), par (+ λ_c)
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
        # clrImm = true when immunity (x_m) cleared the infection
        hH = DataFrame(hID = rec.h_hid, geno = rec.h_geno, deme = rec.h_deme, age = rec.h_age,
                       tInf = rec.h_tinf, tClr = rec.h_tclr, nCoInf = rec.h_ncoinf,
                       clrImm = rec.h_imm)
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
                       nCoInf = rec.f_ncoinf, coInfected = rec.f_ncoinf .> 1,
                       nStrain = rec.f_nstr, strainCap = rec.f_cap; copycols = false)
        open(GzipCompressorStream, joinpath(out_dir, "nfdsHostState_$sP.csv.gz"), "w") do io
            CSV.write(io, hs)
        end

        jldsave(joinpath(out_dir, "nfdsG_$sP.jld2");
                G = state.G0, genes = state.gene_names, genotypes = gT, demeCount = cnt,
                hHistStats = hist_stats(hH), blocked = rec.blocked,
                # coInf is recorded although it is not fitted, so that the output
                # table states the value the simulation actually used.
                par = hcat(DataFrame(post[p:p, :]),
                           DataFrame(coInf = COINF_FIXED, lambdaC = lambda_c(θ[N_BASE]))))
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

    csv_dir = joinpath(out_dir, "res", "csv")
    pilot   = get(ENV, "PILOT", "")
    if pilot == "region"            # good-region pilot only (a separate, shorter job)
        good_region_for_fit(state, seed; runner = Runner(state, Threads.nthreads()), csv_dir = csv_dir)
    elseif !isempty(pilot)          # quick look at prior-draw distances
        run_pilot(state, seed, parse(Int, pilot))
    else
        R  = Runner(state, Threads.nthreads())
        gr = good_region_for_fit(state, seed; runner = R, csv_dir = csv_dir)
        # Resume automatically when this folder already holds generations
        # (e.g. the job was killed by the queue's time limit and resubmitted).
        np  = parse(Int, get(ENV, "NFDS_N_PARTICLES", "500"))
        acc = run_abc_smc(state, seed; out_dir = out_dir, runner = R, good_region = gr,
                          n_particles = np,
                          resume = isfile(joinpath(csv_dir, "all_accepted_particles.csv")))
        export_posterior(state, acc, seed, out_dir; runner = R)
    end
end
