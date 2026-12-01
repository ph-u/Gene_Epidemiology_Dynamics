# NFDS Gene-Content Dynamics Model

> **Model**: Negative-Frequency-Dependent Selection (NFDS) on accessory-gene
> frequencies + vaccine pressure, individual-based, monthly generations
> **Fitting**: Approximate Bayesian Computation – Sequential Monte Carlo (ABC-SMC)
> **Reference**: Corander *et al.* (2017) *Nature Ecology & Evolution* 1:1950–1960,
> doi:[10.1038/s41559-017-0337-x](https://doi.org/10.1038/s41559-017-0337-x)

This repository holds **three versions** of the same model. They share one data
folder, one container image and one HPC launcher.

| version | folder | language | role | status (2026-12-01) |
|---|---|---|---|---|
| **v1** | `src_v1/` | R + BRREWABC | **Benchmark.** Translation of the 2017 C++ model. Do not modify. | Reproduces the published behaviour. |
| **v2_r** | `src_v2_r/` | R + BRREWABC | Expanded model (metapopulation, multi-vaccine, age, co-infection, host history). | Forward simulations match v1 on the Massachusetts data (§8). |
| **v2_julia** | `src_v2_julia/` | Julia 1.11 | **Latest / default.** Multithreaded port of v2_r; same model and same ABC-SMC algorithm as BRREWABC. | Aligned with v2_r on 2026-12-01; forward simulations match v1/v2_r (§8). Bounded memory (§7). |

---

## 1. Quick start (Sanger farm, all versions)

All three versions run from **`src_v2_julia/`** in the same Apptainer image.
Choose the version with the first argument:

```bash
cd src_v2_julia
bash sangerHPC.sh                 # v2_julia (default): 7 threads, 8000 MB, queue "week"
bash sangerHPC.sh v2_r            # expanded R model:   20 slots, 12000 MB, "basement"
bash sangerHPC.sh v1              # baseline R model:   20 slots, 12000 MB, "basement"
bash sangerHPC.sh v2_julia 10 12000 long    # override threads, memory (MB), queue
```

`sangerHPC.sh [version] [threads] [memory_MB] [queue]`:

1. pulls `ghcr.io/ph-u/gene_epidemiology_dynamics:latest`;
2. fills the placeholders in `sangerHPC_child.sh` and writes `sC.sh`;
3. submits **one LSF array job with one element per line of `../upload/seed.csv`**.
   On the OpenStack VM (`$USER == ubuntu`) it runs the seeds locally instead, 2 at a time.

Inside the container each array element runs `run.sh <version> <seed entry>`.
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
│   ├── nfds.r               individual-based simulation m.nfds() + distance nfds_jsd()
│   ├── src.r                helpers (config lookup, barcodes, class counts, history stats)
│   └── preprocess--mass.r   mass.input → pp-mass.tsv + pp-roll.tsv
├── src_v2_julia/            v2 in Julia (default) — also holds the HPC scripts for ALL versions
│   ├── model.jl             ABC-SMC (BRREWABC algorithm, threads + buffer pool) + posterior export
│   ├── nfds.jl              ModelState build (= setup.r) + simulate!() (= m.nfds) + SimBuffer/BufferPool
│   ├── func.jl              JSD, config reader, weighted sampling
│   ├── preprocess--mass.jl  Julia port of the preprocessing
│   ├── Project.toml         Julia packages
│   ├── run.sh               in-container dispatcher: run.sh [v1|v2_r|v2_julia] <seed entry>
│   ├── sangerHPC.sh         submitter:            sangerHPC.sh [version] [threads] [MB] [queue]
│   └── sangerHPC_child.sh   LSF job template (placeholders filled by sangerHPC.sh)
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
| **Host age structure** | every transmission draws a new host age from the observed per-deme distribution; this decides vaccine coverage | — |
| **Co-infection** | `coInf > 0` → Negative-Binomial (over-dispersed) offspring, and hosts of different parents **in the same deme** are also merged. A host never carries bacteria from two demes, so bacteria cross demes only with travelling hosts (`mWithin`) or as immigrants | `coInf` |
| **Host / infection history** | host IDs, cleared-infection book (`hHist`), final host snapshot | — |
| **Locus filter** | 5–95 % computed on **pre-vaccine** isolates only | — |

Other v2_r differences from v1 that matter when comparing posteriors:
`fSelected` prior U(1e-6, 0.22) (v1: U(1e-6, 1)); new free parameter `coInf`
(v1 is Poisson); immigrant numbers use the post-reproduction population size;
up to 1000 ABC generations (v1: 500).

### 4.4 Parameters and priors

| parameter | v1 | v2_r and v2_julia (prior; used in the model as) |
|---|---|---|
| `propStrong` | U(0,1) | U(0,1) |
| `fSelected` σ_f | U(1e-6, 1) | U(1e-6, 0.22); log1p(σ_f) |
| `wSelected` σ_w | U(1e-6, 0.15) | U(1e-6, 0.15); log1p(σ_w) |
| `migration` *m* | U(0,1) × 0.2 | U(0,1) × 0.2 |
| `coInf` | — | U(0,1) |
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
  ≤ 1000 generations, next ε = 90 % quantile, stop at ε ≤ 0.05 or when the
  acceptance rate falls below 0.1 %, generation 1 = Latin hypercube.
* Results are reproducible for a seed whatever the number of threads: every
  simulation gets its own random stream, drawn from the master seed.
* `NFDS_OUT=<folder>` changes the output folder (default `../data/run_<seed>`).
* Restart: the model state is cached as `<out>/setup_state.jld2`. Delete it
  after changing the data (a cache from an older model version is ignored).

### 5.2 v2_r

```bash
cd src_v2_r
Rscript model.r ../data/input.csv 1                  # 1 = LINE NUMBER in ../raw/seed.csv
PILOT=200 Rscript model.r ../data/input.csv 1        # pilot: print the achievable distance range, then stop
```

CPU workers = `LSB_DJOB_NUMPROC` (default 1). On Linux, BRREWABC's `tmp/` is
placed in `/dev/shm` (RAM disk).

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

---

## 7. Performance and memory (measured 2026-12-01)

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

The two v2 versions use different random-number generators, so individual
runs differ; their distributions match.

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
history. The Julia suite also checks the ABC against BRREWABC's algorithm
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

## AI Disclaimer

All code (versions 2 and 3) and documentation in this pipeline were first
generated by Claude and then reviewed by humans.
