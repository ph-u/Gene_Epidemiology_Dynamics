# NFDS Gene-Content Dynamics Model

> **Model**: Negative-Frequency-Dependent Selection (NFDS) on accessory-gene
> frequencies + vaccine pressure, individual-based, monthly generations
> **Fitting**: Approximate Bayesian Computation – Sequential Monte Carlo (ABC-SMC)
> **Reference**: Corander *et al.* (2017) *Nature Ecology & Evolution* 1:1950–1960,
> doi:[10.1038/s41559-017-0337-x](https://doi.org/10.1038/s41559-017-0337-x)

This repository holds **three versions** of the same model. They share one data
folder, one container image and one HPC launcher.

| version | folder | language | role | status (2026-12-08) |
|---|---|---|---|---|
| **v1** | `src_v1/` | R + BRREWABC | **Benchmark.** Translation of the 2017 C++ model. Do not modify. | Reproduces the published behaviour. |
| **v2_r** | `src_v2_r/` + `src_v2_c/` | R + BRREWABC, simulation in C | Expanded model (metapopulation, multi-vaccine, age, immunity clearance, co-infection with strain ceiling, host history). | Simulation runs in the shared C core since 2026-12-08 (§7); with the new mechanisms off it matches v1 (§8). |
| **v2_julia** | `src_v2_julia/` + `src_v2_c/` | Julia 1.11, simulation in C | **Latest / default.** Same model as v2_r (the SAME C core) with a multithreaded ABC-SMC that follows BRREWABC. | Gives results identical to v2_r for the same seed (§8). |

---

## 1. Quick start (Sanger farm or OpenStack VM, all versions)

All three versions run from **`src_v2_julia/`** in the same Apptainer image.
Choose the version with the first argument:

```bash
cd src_v2_julia
bash sangerHPC.sh                 # v2_julia (default): 7 threads, 8000 MB, queue "week"
bash sangerHPC.sh v2_r            # expanded R model:   20 slots, 12000 MB, "week"
bash sangerHPC.sh v1              # baseline R model:   20 slots, 12000 MB, "basement"
bash sangerHPC.sh v2_julia 10 12000 long    # override threads, memory (MB), queue
bash sangerHPC.sh v2_julia 5 8000 week 5    # 26-core VM: 5 fits x 5 threads (see below)
```

**On the VM, prefer MORE fits with FEWER threads each.**  One fit scales
1 → 0.36, 4 → 1.39, 8 → 2.05, 11 → 2.3 simulations/s (measured 2026-12-08 on
the real data): near-linear to about 4 threads, then flat.  The seeds are
independent, so what sets the finish time is the total throughput, not one
fit's speed.  On 26 cores:

| layout | cores used | ≈ total | waves for 10 seeds |
|---|---|---|---|
| `… 13 8000 week 2` | 26 | 4.8 sims/s | 5 |
| `… 8 8000 week 3` | 24 | 6.2 sims/s | 4 |
| **`… 5 8000 week 5`** | 25 | **8 sims/s** | **2** |

The fourth argument (queue) is ignored on the VM but must still be given to
reach the fifth.  Memory is not the limit: ~844 MB + ~85 MB per thread per
fit, so 5 concurrent fits need ≈ 6.4 GB during the ABC and ≈ 9 GB while the
posteriors export.  (Those throughput figures come from an Apple machine whose
≥ 8-thread runs land on efficiency cores, so the 8- and 11-thread numbers are
pessimistic for a homogeneous VM — the ranking holds, the gap is smaller.)

`sangerHPC.sh [version] [threads] [memory_MB] [queue] [concurrent]`:

1. pulls `ghcr.io/ph-u/gene_epidemiology_dynamics:latest` (the C simulation
   core is pre-built inside it);
2. writes **one** job script, `sC.sh` (a filled-in copy of
   `sangerHPC_child.sh`), used by **both** stages: the stage is passed in
   `NFDS_STAGE` and the seed entry in `$LSB_JOBINDEX` (farm) or the first
   argument (VM), so there is no separate pilot script;
3. **v2 versions — the pilot runs first** (`NFDS_STAGE=pilot`): it finds the
   *good region* of distances once (§5.1) and writes
   `data/good_region_<version>.csv`;
4. then **one fit per non-blank line of `../raw/seed.csv`** (10 seeds = 10
   fits) — the same file the container reads as `/raw/seed.csv` — with
   **every fit using the same good region**.  The fits follow the pilot
   automatically: on the farm an LSF array job submitted with
   `-w "done(<pilot>)"`, on the VM because the pilot finishes before the loop
   starts;
5. an existing `good_region_<version>.csv` is reused (no new pilot);
   `NFDS_REPILOT=1 bash sangerHPC.sh …` forces a new one (e.g. new data).

**Where it runs** is decided by `$USER`: anything but `ubuntu` is the farm
(LSF), `ubuntu` is the OpenStack VM, where the fits run on the machine itself,
`[concurrent]` of them at a time.  That argument defaults to as many as the
cores allow (`nproc / threads`, at least 1): on a 26-core VM with the default
7 threads that is 3 concurrent fits.  Each concurrent fit also needs about
`[memory_MB]` of RAM, so lower it on a memory-tight VM.  LSF ignores the
argument and schedules the array itself.

**Time limits and restarts.** A fit resumes automatically from the generations
already saved in its folder. Both v2 versions use the `week` queue by default,
so a long fit is expected to need more than one submission: when a job stops
(queue limit, node failure), run the same `sangerHPC.sh` command again — the
pilot is reused and each fit continues where it stopped. The log prints the run time and
simulations per second of every generation (§7.2).

Inside the container each fit runs `run.sh <version> <seed entry>`.
`run.sh` changes into the right model folder, sets the thread count and memory
budget, and launches the model. LSF logs go to `../work/pj01-<version>-<job>-<index>.{o,e}`.

---

## 2. Repository layout

```
├── src_v1/                  v1 baseline (R). Files are *.1.r; the Dockerfile renames
│   ├── model.1.r            them to model.r / setup.r / nfds.r / src.r in /src_v1.
│   ├── setup.1.r  nfds.1.r  src.1.r   (+ legacy p_*.r helpers, run/HPC scripts)
├── src_v2_r/                v2 in R
│   ├── model.r              ABC-SMC driver (BRREWABC) + posterior re-simulation/export
│   ├── setup.r              data preparation  (sourced by model.r and by workers)
│   ├── nfds.r               front end of the C core: m.nfds(), nfds_jsd(), data hand-over
│   ├── src.r                helpers (config lookup, barcodes, class counts, history stats)
│   └── preprocess--mass.r   mass.input → pp-mass.tsv + pp-roll.tsv
├── src_v2_c/                shared C simulation core for BOTH v2 models (since 2026-12-08)
│   ├── nfds_core.c          the monthly simulation (model, random numbers, samplers)
│   ├── nfds_core.h          interface: struct nfds_data, nfds_simulate(), nfds_record
│   ├── nfds_r.c             R glue (.Call); no model logic
│   └── build.sh             builds lib/libnfds.<so|dylib> (Julia) and lib/nfds_r.so (R)
├── src_v2_julia/            v2 in Julia (default) — also holds the HPC scripts for ALL versions
│   ├── model.jl             ABC-SMC (BRREWABC algorithm, threads + buffer pool) + posterior export
│   ├── nfds.jl              ModelState build (= setup.r) + simulate!() → C core + SimBuffer/BufferPool
│   ├── func.jl              JSD, config reader, weighted sampling
│   ├── preprocess--mass.jl  Julia port of the preprocessing
│   ├── Project.toml         Julia packages
│   ├── run.sh               in-container dispatcher: run.sh [v1|v2_r|v2_julia] <seed entry>
│   ├── sangerHPC.sh         submitter:            sangerHPC.sh [version] [threads] [MB] [queue]
│   └── sangerHPC_child.sh   LSF job template (placeholders filled by sangerHPC.sh)
├── analysis/                R plots of a v2 fit (§6): convergence, posteriors, data vs simulation
├── tests_v1/                testthat — technical CI for v1
├── tests_v2_r/              testthat — model-behaviour tests for v2_r
├── tests_v2_julia/          Test.jl  — model-behaviour tests for v2_julia
│   └── p_claude.log         timestamped log of the 2026-12-01 optimisation work
├── data/                    input data + outputs (not in git)
├── raw/                     seed.csv, parameter tables, templates
├── Dockerfile  env.yaml     one image for all three versions
├── .github/workflows/       unit-test.yaml (3 test jobs) · publish.yml (build, sign, test the image)
└── work/                    scratch space (LSF logs); expected to be empty in git
```

---

## 3. Data

### 3.1 `data/input.csv` — master configuration

A three-column CSV (`Type,Value,Note`). Keys used by the models:

| Type | example | used by |
|---|---|---|
| `data` | `../data/pp-mass.tsv` | all (v1 needs the **v1 layout**, see 3.2) |
| `rollout` | `../data/pp-roll.tsv` | v2_r, v2_julia |
| `population` | `800000` | all: carrying capacity *k* |
| `percentage initial infected` | `25` | all: starting population = *k* × 25 % |
| `vaccine start month` | `0` | v1 only |

Paths are relative to the model folder (`src_*`), so `../data/` means the
repository's `data/` (or `/data` inside the container).

### 3.2 Genomic data layouts

| layout | columns | file | read by |
|---|---|---|---|
| v1 | `Taxon, Time, Serotype, VT, SC, <genes…>` | `data/mass.input` | v1 |
| v2 | `Time, Deme, Age, VT1[, VT2 …], SC, <genes…>` | `data/pp-mass.tsv` | v2_r, v2_julia |

* `Time`: month relative to the earliest vaccine introduction (≤ 0 = pre-vaccine).
* `Deme`: site label. `Age`: host age in **months** at sampling.
* `VT1…VTn`: 1 if the genotype is targeted by vaccine *n*.
* `SC`: sequence cluster, and it **must be the last metadata column**; every
  column after it is a 0/1 gene presence column.

`run.sh v1` creates `data/input_v1.csv` (a copy of `input.csv` whose `data` row
points at `../data/mass.input`) the first time it runs.

### 3.3 Vaccine roll-out (`pp-roll.tsv`, v2 only)

```
Deme  Vaccine  StartMonth  AgeWindow  Uptake
d1    VT1      0           84         1
```

A host is covered by vaccine *v* in its deme when the vaccine has started
**and** the host was younger than `AgeWindow` months when it started. `Uptake`
(0–1) scales the effect. See `raw/rollout_template.tsv` for a two-vaccine example.

### 3.4 Pre-processing Massachusetts data for v2

```bash
cd src_v2_r && Rscript preprocess--mass.r        # writes ../data/pp-mass.tsv, pp-roll.tsv, updates input.csv
```

Adds `Deme = "d1"` and an imputed `Age` (uniform 3–84 months shifted by `Time`,
capped at 84; Huang *et al.* 2009), renames `VT → VT1`, and writes a single
PCV7 roll-out starting at month 0 for all ages.
(`src_v2_julia/preprocess--mass.jl` is a port but draws different random ages;
use the R script to reproduce the existing `pp-mass.tsv`.)

---

## 4. The model

### 4.1 Shared core (all versions)

Each simulated month:

1. **Gene frequencies.** Count how often each accessory gene occurs in the current population.
2. **NFDS fitness.** A genotype's fitness is `exp(Σ_genes  σ_l × (eq_l − f_l))`.
   Genes rarer than their pre-vaccine equilibrium (`eq_l`) are favoured.
   A fraction `propStrong` of loci gets the strong coefficient σ_f and the rest the weak one σ_w.
3. **Vaccine.** Vaccine-type (VT) bacteria in vaccinated hosts are multiplied by `(1 − σ_v)`.
4. **Reproduction.** Offspring ~ Poisson(fitness × k / N). This density regulation
   keeps the population near *k* × mean fitness.
5. **Immigration.** New bacteria arrive from an SC-balanced pool at rate *m*.
6. **Sampling.** At the observed months, the simulated population is sampled and
   compared with the observed VT × SC counts using the Jensen–Shannon divergence (JSD).
   ABC-SMC keeps the parameter sets with the smallest total JSD.

### 4.2 v1 — baseline

One population, one vaccine, Poisson offspring. Loci are kept when their
frequency over the **whole** series is between 5 % and 95 %. Strong-NFDS loci
are those whose post-vaccine frequency stays **closest** to equilibrium,
following the 2017 heterogeneous-rate model. A known mismatch between the paper
and its C++ source in this model was resolved in favour of the published behaviour.

### 4.3 v2 — additions (v2_r and v2_julia)

| feature | what it adds | parameters |
|---|---|---|
| **Metapopulation** | `nD` demes, each with its own carrying capacity (∝ isolates) and its own pre-vaccine equilibrium | — |
| **Heterogeneous migration** | directed host movement between every pair of demes | `mWithin_d1_d2` (nD × (nD−1)) |
| **Multiple vaccines** | per-vaccine efficacy, per-deme start month, age window and uptake | `vSelected1…n` |
| **Host age structure** | every host draws an age each month from the observed per-deme distribution; this decides vaccine coverage | — |
| **Immunity clearance** (2026-12-08) | each bacterium is cleared with fixed probability x_m before it transmits; this lowers the equilibrium population to ≈ (1 − x_m)·K (the crowding term does not cancel it) | `x_m` |
| **Co-infection** | each parent's offspring go together into one host; with probability coInf/(1+coInf) they land in a host already infected this month **in the same deme**. A host never carries bacteria from two demes, so bacteria cross demes only with travelling hosts (`mWithin`) or as immigrants. **Since 2026-12-15 `coInf` is FIXED at 0 and no longer fitted**, so a transmission burst always founds a new host; hosts are still shared when a travelling host or an immigrant joins one | *(fixed 0)* |
| **Strain ceiling** (2026-12-08) | each host holds at most C strains, C = 1 + ⌊X⌋, X ~ Exponential(mean λ_c); a new strain arriving at a full host is **blocked and lost**. λ_c has a Poisson(mean 2) prior. Few, host-specific co-colonising strains: J Clin Microbiol 2011 ([10.1128/jcm.00157-11](https://doi.org/10.1128/jcm.00157-11)); Nat Microbiol 2022 ([10.1038/s41564-022-01238-1](https://doi.org/10.1038/s41564-022-01238-1)) | `lambdaC_q` |
| **Host / infection history** | host IDs, cleared-infection book (`hHist`), final host snapshot | — |
| **Locus filter** | 5–95 % computed on **pre-vaccine** isolates only | — |

Other v2 differences from v1 that matter when comparing posteriors:
`fSelected` prior U(1e-6, 0.22) (v1: U(1e-6, 1)); new free parameters
`x_m`, `lambdaC_q` (v1 has neither);
immigrant numbers use the post-reproduction population size; up to 1000 ABC
generations (v1: 500).  Before 2026-12-08 `coInf` was the Negative-Binomial
over-dispersion; it then became the landing probability, and since 2026-12-15 it
is a fixed constant (0), not a fitted parameter.

### 4.4 Parameters and priors

| parameter | v1 | v2_r and v2_julia (prior; used in the model as) |
|---|---|---|
| `propStrong` | U(0,1) | U(0,1) |
| `fSelected` σ_f | U(1e-6, 1) | U(1e-6, 0.22); log1p(σ_f) |
| `wSelected` σ_w | U(1e-6, 0.15) | U(1e-6, 0.15); log1p(σ_w) |
| `migration` *m* | U(0,1) × 0.2 | U(0,1) × 0.2 |
| `coInf` | — | **not fitted**: fixed at 0 (so no co-infection by two transmission bursts). The C core still takes it as its 5th parameter; both front ends supply the constant (`COINF_FIXED` in `src_v2_r/nfds.r`, `nfds.jl`), and the exported parameter tables record `coInf` = 0 |
| `x_m` | — | U(0,1); immunity clearance probability per month |
| `lambdaC_q` | — | U(0,1); λ_c = Poisson(2) quantile of `lambdaC_q`, so λ_c has a Poisson(mean 2) prior (BRREWABC only supports uniform priors). Exports also report `lambdaC` = λ_c |
| `mWithin_d1_d2` | — | U(0,1) × 0.1 |
| `vSelected<v>` σ_v | U(0,1) × 0.5 | U(0,1) × 0.5 |

Both v2 versions store parameters in these **prior units** in their CSVs, so
their posteriors can be compared column by column.

---

## 5. Running a version directly (without the HPC launcher)

All models expect to run **from inside their own folder**, with `data/` one level up.

### 5.1 v2_julia (default)

```bash
cd src_v2_julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'                 # once
julia --project=. --threads 7 model.jl ../data/input.csv 1725353    # seed VALUE (not line number)
```

* Use an explicit `--threads N` equal to the CPU slots you were given (never `auto` on the farm).
* On a shared machine add `--heap-size-hint=<about 60 % of your memory limit>` (`run.sh` does this).
* `PILOT=200 julia … model.jl …` prints the distance range of 200 prior
  simulations and stops (same as v2_r's pilot mode).
* ABC settings are keyword arguments of `run_abc_smc` in `model.jl`; the
  defaults are model.r's BRREWABC settings: 500 particles per generation,
  ≤ 1000 generations, next ε = 90 % quantile, stop when the acceptance rate
  falls below 0.1 % or a generation needs > 100 000 proposals, generation 1 =
  Latin hypercube.
* **Stopping in the good region (2026-12-08, both v2 versions).** ε = 0.05 is
  never reached on real data (good parameters still give 0.15–0.18 on
  Massachusetts), so a fit would only end when the acceptance rate collapses.
  Instead, before the fit a **pilot** finds the *good region*: the spread of
  distances that good parameter values produce (search for good parameters
  with every point scored by the mean of 3 runs; best point re-run 32 times;
  region = 5 %–95 % of those distances). The fit's final threshold is placed
  **inside** that region: as soon as the usual next ε is ≤ the region's upper
  edge it is clamped into [lo, hi], one last generation runs, and the fit
  stops. Files: `res/csv/pilot_good_region.csv` (lo, hi, best parameters),
  `pilot_points.csv`. If the fit stops for another reason first,
  `res/csv/GOOD_REGION_NOT_REACHED.txt` is written and the posterior must
  not be used. `NFDS_GOOD_REGION="lo,hi"` skips the pilot (e.g. to reuse one).
* The log prints, per generation, its run time and simulations per second:
  next generation ≈ 500 / acceptance rate simulations, so the remaining run
  time can be projected from a live job.
* Results are reproducible for a seed whatever the number of threads: every
  simulation gets its own random stream, drawn from the master seed.
* `NFDS_OUT=<folder>` changes the output folder (default `../data/run_<seed>`).
* The simulation runs in the shared C core `../src_v2_c`. Both v2 models build
  it automatically (`bash ../src_v2_c/build.sh`, needs a C compiler) when the
  library is missing or older than its sources; `NFDS_C_SRC=<folder>` points
  elsewhere (the image sets `/src_c`).
* From generation 2 on, a proposal stops early once its running distance
  reaches ε (exact: it would be rejected anyway). With only two survey months
  (Massachusetts) this saves little; it helps data with many survey months.
* Restart: the model state is cached as `<out>/setup_state.jld2`. Delete it
  after changing the data (a cache from an older model version is ignored).

### 5.2 v2_r

```bash
cd src_v2_r
Rscript model.r ../data/input.csv 1                  # 1 = LINE NUMBER in ../raw/seed.csv
PILOT=200 Rscript model.r ../data/input.csv 1        # pilot: print the achievable distance range, then stop
```

CPU workers = `LSB_DJOB_NUMPROC` (default 1). On Linux, BRREWABC's `tmp/` is
placed in `/dev/shm` (RAM disk).  The good-region pilot and stopping rule are
the same as in v2_julia (§5.1): the pilot runs in parallel with
`parallel::mclapply`, and `abcsmc()` is called once per generation, resuming
from the previous generations, so the final threshold can be placed inside
the good region (`distance_threshold_min` is 0; model.r decides when to stop).
`NFDS_N_PARTICLES` changes the particles per generation (default 500; for tests).

### 5.3 v1

v1's scripts `source("setup.r")` etc., but the files are stored as `*.1.r`.
The container has a renamed copy in `/src_v1`. To run it outside the container,
copy `model.1.r, setup.1.r, nfds.1.r, src.1.r` to a folder next to `data/` as
`model.r, setup.r, nfds.r, src.r`. Then run:

```bash
Rscript model.r ../data/input_v1.csv 1               # input_v1.csv: data row → ../data/mass.input
```

### 5.4 Container

```bash
podman build --tag gdyn .
podman run --rm -v $PWD/data:/data -e NFDS_THREADS=7 -e NFDS_MEM_MB=8000 -w /src_j gdyn \
       bash run.sh v2_julia 1                         # or: v2_r 1  |  v1 1
```

| image path | content |
|---|---|
| `/src_v1`, `/src_r`, `/src_j` | the three model versions |
| `/src_c` | shared C core with both libraries pre-built (`NFDS_C_SRC`) |
| `/raw` | `raw/` (includes `seed.csv`) |
| `/data` | mount point for `data/` |
| `/opt/julia-depot` | pre-installed Julia packages (`JULIA_DEPOT_PATH`) |

---

## 6. Outputs

| version | folder (via `run.sh`) | main files |
|---|---|---|
| v1 | `data/run_<seed>/` | BRREWABC `res/` (all accepted particles, thresholds, plots); `nfdsG_<seed>.rds`; `nfdsGenotypes_<date>_<seed>.csv` |
| v2_r | `data/run_v2_r_<seed>/` | as v1, plus `nfdsHostState_*.rds` (final hosts) and `nfdsHHist_*.rds` (cleared infections) |
| v2_julia | `data/run_v2_julia_<seed>/` | as v2_r: `res/csv/` (`all_accepted_particles.csv`, `last_accepted_particles.csv`, `thresholds.csv`, `lhs_for_first_gen.csv`); `nfdsG_*.jld2`, `nfdsHostState_*.csv.gz`, `nfdsHHist_*.csv`, `nfdsGenotypes_<date>_<seed>.csv`; plus `setup_state.jld2` |

Running `model.r`/`model.jl` by hand without `NFDS_OUT` writes to `data/run_<seed>/`.

Columns added on 2026-12-08 (both v2 versions): host state `nStrain` (distinct
strains in the host) and `strainCap` (its ceiling); history `clrImm` (TRUE =
cleared by immunity x_m); `nfdsG_*` gains `blocked` (bursts blocked by strain
ceilings, per month) and `lambdaC` (λ_c) in `par`.

The v2_julia files hold the same tables as v2_r's `.rds` files, in formats R
can read: `.csv` / `.csv.gz` with `data.table::fread`, `.jld2` with Julia's JLD2
(or any HDF5 reader). The posterior is the last generation of
`res/csv/all_accepted_particles.csv` (columns `gen, model, <parameters>, pWeight, dist1`),
exactly as for BRREWABC.

**Reading the Julia log.** One line is printed *before* each simulation:
`GEN PROP THR RSS_MB θ…`. Here `RSS_MB` is the process's peak memory so far,
which is what LSF measures. Each generation prints its threshold ε, the kernel
sd, the number of attempts, the acceptance rate and the peak RSS.

Example: weighted posterior means, in R, for either v2 version.

```r
a  <- read.csv("data/run_v2_julia_1725353/res/csv/all_accepted_particles.csv")
pt <- a[a$gen == max(a$gen), ]
sapply(pt[, 3:(ncol(pt) - 2)], weighted.mean, w = pt$pWeight)
```

Convergence: ε (`thresholds.csv`) should fall across generations while the
acceptance rate stays above the 0.1 % stopping rule. Compare posteriors across seeds.

**Plotting a fit (`analysis/`, v2 output).** `bash resMigrate.sh` copies each
fit's `res/csv/` files (and any `GOOD_REGION_NOT_REACHED.txt`) to
`res/run_<version>_<seed>-<file>`; move them into `data/<date>/`, then from
`analysis/` run `Rscript <script>.r <date> [v2_julia | v2_r]` (default v2_julia).
Plots go to `res/*_<version>_<date>.*`. The posterior is the last generation of
each seed.

| script | output |
|---|---|
| `convergenceCheck.r` | ε drop ratio, parameter median/sd per generation, between-seed agreement, ESS, pairwise plot; warns on fits outside the good region |
| `dyRecap.r` | posterior histograms per seed, with the 2017 published estimates where they exist |
| `smc_coda.r` | `coda` diagnostics; one seed = one "chain" |
| `scMatchPlot.r` | data vs simulated VT;SC proportions per deme and survey month; re-simulates up to 1000 particles via `src_v2_r` (~2.5 s each — run on the farm) |

---

## 7. Performance and memory

### 7.1 Shared C core (2026-12-08)

The monthly simulation of both v2 models now runs in `src_v2_c/nfds_core.c`.
Seconds per simulation, Massachusetts data (k = 800 000, 72 months), one thread:

| | before (own code) | C core |
|---|---|---|
| v2_julia, Poisson, no co-infection | 3.8 s | **2.7 s** |
| v2_julia, co-infection 0.5 (Negative-Binomial before) | 5.8 s | **3.1 s** |
| v2_r | 7.3–11.7 s | **≈ 2.5 s** |
| all new mechanisms on (x_m 0.5, coInf 0.5) | — | 2.3–2.4 s |

Throughput scales 5.4× on 6 threads; peak RSS of a short ABC + export on 6
threads 1.6 GB. What made it faster: one pass per month over the bacteria;
genes stored sparsely per genotype; alias tables for all categorical draws;
the vaccine factor from a small table instead of an `exp` per host; Poisson
inversion without divisions; vectorised `exp`/`log` (accurate to 1–2 ulp) over
blocks of 512 bacteria; strain ceilings revealed lazily (memoryless exponential,
no `log` per host).  Calling C from Julia is not faster in itself — Julia is
already compiled — so the gain in Julia comes from these algorithmic changes;
R gains most because its loop was interpreted.  The core was checked with
AddressSanitizer/UBSan on 1 200 random runs (extreme parameters, up to 4 demes
and 8 vaccines): no errors.

What it does not change: each simulated month still touches every bacterium
(~60 million bacterium-months per run), so a run cannot get much cheaper
without simulating fewer bacteria (a smaller k), which is a modelling decision.

### 7.2 Run-time budget for a fit (30-day limit)

A fit costs about

    run time ≈ t_sim × (pilot simulations + Σ_generations n_particles / acceptance rate) / threads

with `t_sim` ≈ 2.5–3 s per simulation per thread on Massachusetts
(k = 800 000) — roughly proportional to k, so ≈ 5–15 s for the 2–5× larger
next data set. Measured locally (Apple M-series, 10 threads; only to size the
farm runs — the real fits run on the farm):

| step | simulations | result |
|---|---|---|
| good-region pilot (once per data set) | ≈ 5 000 | region **[0.110, 0.154]** (median 0.134); ≈ 40 min on 10 threads |
| fit, 100 particles, stopped after 26 generations | ≈ 7 000 | ε 0.41 → 0.243 in 40 min; acceptance ≈ 20 %; ε falling ≈ 1 % per generation, region not yet reached |

With 500 particles the simulations per generation are 5× those above. The
number of generations to reach the region is set by BRREWABC's
`new_threshold_quantile` (0.9: ε falls ~1 % per generation near the end) and by
how fast acceptance drops; watch the per-generation lines in the log and
project: next generation ≈ 500 / acceptance rate simulations ÷ (sims/s).

### 7.3 Memory and earlier fixes (measured 2026-12-01)

Measured on Massachusetts data (616 isolates, k = 800 000, 72 months), Apple M-series, 24 GB.

| | before | after |
|---|---|---|
| **v2_r**, one simulation with `coInf = 0.3` | > 17 min (stopped) | **11.7 s** (7.3 s with `coInf = 0`) |
| **v2_julia**, peak RSS, 7 threads, short ABC run | 3.06 GB (Julia 1.13: crashed with `--threads 7`) | **1.89 GB** |
| **v2_julia**, same run, wall time | 887 s | **446 s** |
| **v2_julia**, memory per simulation buffer | 336 MB | **229 MB** |
| **v2_julia** after the v2_r alignment, 6 threads, short ABC + export | — | ABC **1.2 GB**, export **1.8 GB** peak RSS; ~3.7 s per simulation |

What was wrong:

* **v2_r**: the earlier profile blamed `read.csv`, but that profile was of the
  BRREWABC *master* process. The master only waits, re-reading the workers' CSV
  files in a loop. The real cost was in the workers: the co-infection merge
  scanned the whole population once per merged pair (O(n²)). It is now one
  vectorised pass, with **bit-identical output**.
* **v2_julia**:
  * The memory was never a population runaway. Co-infection does *not* break the
    cap: with and without `coInf` the population at month 72 is 1.16 × k (median).
  * Simulation buffers were picked with `Threads.threadid()`, which can give one
    buffer to two simulations, and overflows on Julia ≥ 1.12.
  * A second, allocation-heavy copy of the simulation (~67 GB of garbage per run)
    was still used in the pilot phase. On a large farm node Julia's garbage
    collector sizes itself from the *node's* RAM rather than the LSF limit.
  * Fixes: a fixed-size `BufferPool`, one simulation implementation, `Int32`
    index vectors, BLAS pinned to 1 thread, and `--heap-size-hint` from the LSF
    limit. Results are identical to the previous `simulate!` for the same seeds.
  * After the alignment, each buffer reserves room for v2_r's worst case
    (10 × k offspring + k immigrants, ~0.5 GB of address space), but memory is
    only used for the pages a run actually touches (typically 1–2 × k).

Details and every measurement: `tests_v2_julia/p_claude.log`.

---

## 8. Do the versions agree?

Forward simulations at the 2017 point estimates
(p_f 0.25, σ_f 0.15, σ_w 0.003, σ_v 0.10, m 0.02, Poisson offspring), 12 replicates each:

| model | loci | median JSD to data | VT fraction m36 / m72 |
|---|---|---|---|
| observed | — | — | 0.241 / 0.050 |
| v1 | 1062 | 0.171 | 0.118 / 0.075 |
| v2_r | 1090 | 0.174 | 0.133 / 0.064 |
| v2_julia before 2026-12-01 alignment | 5425 | 0.954 | 0.422 / 0.364 |
| **v2_julia (aligned)** | 1090 | **0.164** | 0.103 / 0.075 |

**All three versions now agree.** Further checks of v2_julia against v2_r
(same parameters, independent random seeds, distances compared with a Wilcoxon test):

| data | parameter sets | repeats | result |
|---|---|---|---|
| Massachusetts (1 deme, 1 vaccine) | 5, incl. `coInf` 0.1–0.5 | 8 each | medians within 0.02; p = 0.16–0.64 |
| R test fixture (3 demes, 2 vaccines, host travel, co-infection) | 3 | 40 each (300 for one) | p = 0.19, 0.84; 0.76 with 300 repeats (KS p = 0.72) |
| same fixture after the same-deme co-infection rule (`coInf` 0.6, all `mWithin` 0.1) | 1 | 200 | medians 0.188 / 0.189; p = 0.88 (KS p = 0.79) |

**Since 2026-12-08 both v2 versions run the same C core**, and R and Julia
hand it identical inputs: for the same 64-bit seed the two give the same run
(distances equal to the last digit, checked on the Massachusetts data).

| check (2026-12-15, after the Pareto weight was removed) | result |
|---|---|
| C core with the new mechanisms off (x_m = 0, coInf = 0) at the 2017 values, 12 seeds | median JSD **0.169**; VT fraction m36/m72 0.123 / 0.071 (v1 0.171, 0.118 / 0.075) |
| R vs Julia, same seed, 5 seeds | identical distances (difference ≤ 4e-16, print rounding) |

---

## 9. Tests

```bash
# v2_julia — model behaviour (from the repository root)
julia --project=src_v2_julia --threads 4 tests_v2_julia/runtests.jl

# v2_r — model behaviour
NFDS_SRC=$PWD/src_v2_r Rscript -e 'testthat::test_dir("tests_v2_r")'

# v1 — technical CI (needs a folder with the renamed v1 files, e.g. /src_v1 in the image)
NFDS_SRC=/src_v1 Rscript -e 'testthat::test_dir("tests_v1")'
```

`tests_v1/` checks technical correctness. `tests_v2_*/` check model behaviour,
and the two v2 suites test the same behaviour: the pre-vaccine locus filter,
the strong-locus ranking, the SC-balanced immigrant pool, exact survey-sized
sampling per deme, vaccine coverage rules, deme regulation, the 10 × k runaway
rule, co-infection merging hosts only when `coInf > 0` and only within a deme, and the infection
history.  Added 2026-12-08 in both suites: identical runs for an explicit seed,
offspring are plain Poisson, `x_m` clearance (none
at 0, everyone at 1) and its (1 − x_m) scaling of the population, `lambdaC_q`
→ Poisson(2) quantile, the strain ceiling (never exceeded; λ_c = 0 → one
strain per host, with blocked bursts) and, in Julia, early rejection never
changing an acceptable run. The Julia suite also checks the ABC against BRREWABC's algorithm
(Latin hypercube, truncated kernel, importance weights, thresholds, output
files), reproducibility for a seed, re-used buffers and the buffer pool.

**GitHub Actions.** Every push to `master` and every pull request runs
`.github/workflows/unit-test.yaml`, with one job per version:

| job | runs | on |
|---|---|---|
| `v2_julia` | `tests_v2_julia/runtests.jl` with `--project=src_v2_julia` | Julia 1.11 |
| `v2_r` | `tests_v2_r` with `NFDS_SRC=src_v2_r` | R 4.5 + BRREWABC `2dd5077` + data.table |
| `v1` | `tests_v1` against renamed copies of `src_v1/*.1.r` | R 4.5 + BRREWABC `2dd5077` |

Each job also checks the layout, parses every script and fails if the tests
changed any file in the checkout. `publish.yml` builds, pushes and signs the
image, then checks it can run all three versions: Julia packages load from
`/src_j`, the v2_julia tests pass inside the image, R loads BRREWABC and
data.table, and every v1 and v2_r script parses.

---

## 10. Known issues / open decisions

1. **Resolved 2026-12-01: v2_julia now follows v2_r** (user decision). Before,
   the Julia port had no locus filter, the opposite strong-locus ranking, other
   parameter scales, a different starting size, immigration and summary
   statistic, no host IDs / co-infection merge, and a simplified ABC. The full
   list and every change are in `tests_v2_julia/p_claude.log`. v2_julia output
   produced before that date is not comparable with v1/v2_r.
2. **Resolved 2026-12-01: co-infection stays within a deme (both v2 versions)**
   (user decision). The host merge used to pair parents from any deme, so one
   host could hold bacteria in two demes. Now parents are paired only within
   their own deme, so bacteria move between demes only with a travelling host
   (`mWithin`) or as immigrants. With one deme (Massachusetts) the output is
   bit-identical to before in both versions; with several demes it changes.
3. **Confirmed 2026-12-01: strong-locus ranking (all versions)**: loci with the
   *smallest* deviation statistic get the strong coefficient (`order(strength)`).
   This is intended: they stand for genes core to survival in the scenario.
4. **Resolved 2026-12-01:** `.github/workflows/` now follow the per-version layout (§9).
5. Memory is verified locally (Julia 1.13); confirm on the farm (Julia 1.11) with
   the `RSS_MB` column of the log (expected ≲ 2–3 GB with 7 threads).
6. **2026-12-08 / 2026-12-15: new mechanisms in both v2 versions** (user
   decisions): immunity clearance (`x_m`), strain ceiling (`lambdaC_q`,
   blocked arrivals) and one shared C core.  A Pareto transmission weight
   (`paretoAlpha`) was added on 2026-12-08 and **removed again on
   2026-12-15**: offspring are Poisson(λ) with no weight, and the parameter
   is gone from both priors.  On **2026-12-15** `coInf` also stopped being
   fitted: it is fixed at 0, so the fitted vector is 6 + nD·(nD−1) + nV long
   (`propStrong`, `fSelected`, `wSelected`, `migration`, `x_m`, `lambdaC_q`,
   the directed `mWithin` pairs and the per-vaccine `vSelected`).  v2 output
   from before these dates is not comparable (the parameter set changed and
   `coInf` changed meaning).  Points to keep in mind:
   * `x_m` does **not** cancel against density regulation: it lowers the
     equilibrium population to ≈ (1 − x_m)·K, and together with `migration`'s
     (1 − m) factor it acts mostly through population size (drift), so it may
     be only weakly identifiable from VT × SC proportions.
   * Strain-ceiling blocking also removes bacteria, so with co-infection the
     population settles below K.  With `coInf` fixed at 0 a burst never lands
     in an occupied host, so blocking can only hit travelling hosts and
     immigrants and the ceiling binds rarely; `lambdaC_q` is therefore
     expected to be weakly identified.
   * Host ages are now drawn once per host (shared by all bacteria in it);
     before, each bacterium drew its own age even when co-infected.
   * Farm (Linux, Julia 1.11) and the Docker build of the C core are not yet
     verified; CI now builds the core before the tests.
7. **2026-12-08: good-region stopping rule** (user decision; §5.1). Open
   levers that would shorten fits but change the ABC itself (need a decision):
   a lower `new_threshold_quantile` (BRREWABC default 0.8; model.r uses 0.9 —
   fewer, bigger steps), and a narrower perturbation kernel (BRREWABC uses
   sd = empirical sd; acceptance rises with smaller steps). More threads per
   job scale almost linearly (≈ 85 MB extra memory per thread).

## AI Disclaimer

All code (versions 2 and 3) and documentation in this pipeline were first
generated by Claude and then reviewed by humans.
