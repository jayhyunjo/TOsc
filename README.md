# TOsc — Wire-Cell 3+1 Sterile Neutrino Oscillation Fitter

C++/ROOT package implementing the MicroBooNE Wire-Cell 3+1 sterile-neutrino
oscillation analysis (BNB + NuMI, 7 channels × 2 beams), behind the published
Nature result. Original author: **Xiangpan Ji** (winxji).

This repository (`jayhyunjo/TOsc`) is a fork of
[winxji/ToAll_basic_nospeedup](https://github.com/winxji/ToAll_basic_nospeedup).

## Branch map

| Branch | Content |
|---|---|
| `xiangpan-final` (**default**) | Xiangpan's final version (via [jpmendez79/TOsc](https://github.com/jpmendez79/TOsc) commit `ec53810`, "Initial commit of new version from xiangpan", 2025-10). Loads **all 5 NuMI periods** (run1 FHC/RHC, run2 FHC/RHC, run3 RHC) + BNB runs 1–3. Use this. |
| `frozen-2022-local` | The original 2022 GitHub snapshot + local build fixes. Loads NuMI **run1 FHC only** — inconsistent with the full dataset (NuMI appearance template only ~19% covered). Kept for reference; do not use for physics. |
| `master` | Xiangpan's untouched `init` commit (Oct 2022). |

## What TOsc does

`TOsc` is a single class providing:
- **χ² calculation** (`FCN`) — full systematic covariance (flux, geant4, Xs,
  detector, dirt, MC-stat) with CNP statistical errors,
- **Minuit2 minimization** (`Minimization_OscPars_FullCov`),
- **pseudo-experiment generation** (`Set_toy_variations`, `Set_toy2fitdata`),
- goodness-of-fit utilities (`Exe_Goodness_of_fit`).

Oscillation effects are applied **event-by-event** from event lists (true
energy + baseline per event), not by histogram scaling: the CV contributions of
all oscillatable components are subtracted (`Set_oscillation_base`) and added
back weighted by `Prob_oscillaion(Etrue, baseline, mode)` at the requested
oscillation parameters (`Apply_oscillation`).

### Parameter convention (IMPORTANT)

`Set_oscillation_pars(dm2_41, p2, p3, p4)` in the **active** convention
("dm2 vs. t14 vs. t24", see `TOsc::Prob_oscillaion` in `src/TOsc.cxx`):

- `dm2_41` — Δm²₄₁ [eV²]
- `p2` — **sin²θ₁₄** (despite the variable name `sin2_2theta_14`!).
  Internally: effective sin²2θ₁₄ = 4·p2·(1−p2).
- `p3` — **sin²θ₂₄**
- `p4` — sin²θ₃₄ (unused, θ₃₄ = 0)

Probabilities implemented (θ₃₄ = 0):
- ν_e → ν_e : 1 − sin²2θ₁₄ · sin²Δ
- ν_μ → ν_μ : 1 − 4·cos²θ₁₄·sin²θ₂₄·(1 − cos²θ₁₄·sin²θ₂₄) · sin²Δ
- ν_μ → ν_e : sin²2θ₁₄ · sin²θ₂₄ · sin²Δ   (appearance amplitude sin²2θ_μe = sin²2θ₁₄·sin²θ₂₄)
- NC modes: survival of active flavors with the corresponding ν_s mixing.

Two alternative input conventions — (dm2, sin²2θ_μe, sin²θ₂₄) and
(dm2, sin²2θ_ee, sin²θ₂₄) — are present as commented blocks at the top of
`Prob_oscillaion`; swap the active block to use them for appearance /
disappearance-style scans.

## Requirements

- ROOT 6 **with Minuit2** (check: `root-config --features | grep minuit2`, or
  verify `libMinuit2.so` exists in `$ROOTSYS/lib`)
- g++ with C++17 (must be ABI/glibc-compatible with the ROOT build — see
  machine notes below)

## Build

```bash
export ROOTSYS=/path/to/root            # Makefile reads ROOTSYS from the environment
make clean
make                                     # produces ./read_oscillation_v01
```

### Machine-specific notes (jjo workstation)

Two ROOT installs exist; the conda one (first on PATH) cannot link the system
ROOT. Always build with:

```bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
PATH=/usr/local/bin:/usr/bin:$PATH ROOTSYS=/home/jjo/root-build make
```

The binary rpaths `/home/jjo/root-build/lib`, so it runs without sourcing
anything.

## Input files

`inc/WCPLEEANA/Configure_Osc.h` defines all input paths, by default under
`./data_inputs/dataset_input/`:

| Config entry | File | Content |
|---|---|---|
| `default_cv_file` | `merge.root` | Measured data (`hdata_obsch_1-14`, 7 BNB + 7 NuMI channels × 26 bins) + CV predictions (`histo_1-42`: per beam — 7 from regular MC, 7 from EXT, 7 from the ν_μ→ν_e full-oscillation sample) + `matrix_transform` (1092→364 collapse) |
| `default_dirtadd_file` | `merge.root` | `cov_mat_add` (1092², dirt systematics) |
| `default_mcstat_file` | `0.log` | MC-stat uncertainty per bin (from a no-oscillation framework run) |
| `default_fluxXs_dir` | `hist_rootfiles/XsFlux_edit/` | `cov_1..13` flux, `cov_14..16` geant4, `cov_17` Xs — fractional covariances `frac_cov_xf_mat_N`, **1092×1092** (42 histos × 26 bins), NuMI-knob hack applied |
| `default_detector_dir` | `hist_rootfiles/DetVar_edit/` | 9 detector variations `frac_cov_det_mat_N`, 1092², appearance-template blocks filled from overlay (see its `read_obj.cc`) |
| `default_eventlist_dir` | top level | 24 event lists `roofile_obj_{BNB,NuMI}_*.root` (trees of Etrue/Ereco/weight/baseline per component) + POT normalization files `checkout_prodgenie_*.root`, `run*_data_*.root` |

### Option A — use the prepared dataset (this workstation)

The canonical dataset is
`/home/jjo/Work/MicroBooNE/LEEana/BNBNuMI_TOsc_input_numifluxpatched_confirmed/`
— the exact Nature input set provided by Xiangpan (2026-11-19), in the original
dybfs2 `dataset_input` layout. Verified: `merge.root` matches HEPData exactly
(data + 3ν prediction, every bin); the full covariance built from its
`XsFlux_edit` + `DetVar_edit` matches the official HEPData release at 1e-5 in
every block. Wire it up with a single symlink:

```bash
mkdir -p data_inputs
ln -s /home/jjo/Work/MicroBooNE/LEEana/BNBNuMI_TOsc_input_numifluxpatched_confirmed data_inputs/dataset_input
```

(The earlier `BNBNuMI_TOsc_input_combined/` dataset is superseded: its CV and
detector files are identical, but its `XsFlux_edit` was an older flux vintage —
responsible for a localized 15% data-contour discrepancy at 1.3–3.2 eV² and
now kept only for provenance.)

### Option B — regenerate inputs from the LEEana framework

Summary of Xiangpan's recipe (docs: "TOsc Instruction.pdf",
"TOsc_preparation.rtf", data structure in docdb-38700 p12–18; needs the
oscillation-modified wcp-uboone-bdt framework with full-oscillation samples):

1. Configure with fullosc samples, **breakdown mode** in `file_ch.txt`;
   `./convert_hist` (default mode) → `checkout_*.root`; `merge_hist` → `merge.root`.
2. Reconfigure **without** fullosc, non-breakdown, MC-stat mode
   (`cov_input.txt` + `file_ch.txt`); `./convert_hist`; `./run_mcstat.pl` → `0.log`.
3. Back to fullosc + breakdown; switch `convert_checkout_hist.cxx` to roofile
   mode (overlays only); produce each BNB roofile one-by-one via `cv_input.txt`
   (BNB mode), then each NuMI roofile (NuMI mode) → `roofile_obj_*.root`.
4. Run `xf_sys` (flux/Xs covariances, must come out 1092² = 42 histos × 26 bins),
   then apply `XsFlux_edit/read_obj.cc`: zeroes BNB×NuMI cross blocks and keeps
   only knob 3 for the NuMI block ("one knob represents all NuMI knobs") → `XsFlux_edit/`.
5. Run `det_sys`, then `DetVar_edit/read_obj.cc`: copies overlay covariance
   blocks into the appearance-template blocks → `DetVar_edit/`.

## Run

```bash
./read_oscillation_v01            # initialization + whatever example blocks are enabled
```

CLI options: `-pbnb F` / `-pnumi F` (POT scale factors), `-d 1` (interactive
graphics), `-f N`, `-it14/-idm2/-it24 N` (job indices for grid scans — parsed
but unused by the stock driver; intended for batch scan drivers).

The driver `read_oscillation_v01.cxx` is a template: initialization is always
run, then `if( 0 )`-gated example blocks show the API —

```cpp
osc_test->Set_oscillation_pars(dm2, s2t14, s2t24, 0);
osc_test->Apply_oscillation();          // event-by-event reweight
osc_test->Set_apply_POT();              // POT scale + collapse 1092 -> 364
osc_test->Set_meas2fitdata();           // fit real data,  OR
osc_test->Set_asimov2fitdata();         // fit the Asimov set built from current pars
osc_test->Set_toy_variations(N);        // or generate N pseudo-experiments
osc_test->Set_toy2fitdata(i);           //   and fit the i-th one
double chi2 = osc_test->FCN(pars4);     // chi2 at pars4 (internally re-applies oscillation)
osc_test->Minimization_OscPars_FullCov(dm2, t14, t24, 0, "");  // Minuit2 fit ("" = all free;
                                        //  "dm2"/"t14"/"t24" substrings fix parameters)
```

Flip a block to `if( 1 )`, `make`, run.

## Validation (2026-11-16, combined dataset)

- Loads with **zero ROOT errors** (17 systematic matrices, all 1092²).
- No-oscillation closure (self-check block near `src/TOsc.cxx:1657`,
  uncomment to use; it prints once per `Apply_oscillation` — including those
  inside `FCN` — so analyze only the first 546-line block): regular bins close
  to machine zero in both beams; NuMI appearance residue after event-list
  subtraction < 0.003 events.
- Asimov χ² at generation point = 0 exactly.
- Reference values: Asimov@(1.19, 0.8, 0.015) vs (2, 0.3, 0.1) = **2618.71**;
  real data vs (1.19, 0.8, 0.015) = **420.451**.

## Performance (i9-10900X, 10 cores / 20 threads, 31 GB)

- Initialization (one-time per process): ~1.4 s
- One `FCN` evaluation (full event-by-event reweight + collapse + χ²): **0.16 s**
- Peak RSS per process: **0.46 GB** → ~20 parallel single-threaded jobs fit
  comfortably in RAM.

Rule of thumb: a 60×60 Wilks Δχ² grid ≈ 10 CPU-min (≈1 min on 10–20 workers);
a frequentist CLs scan with ~500 toys/point on a ~45×45 grid ≈ overnight on
this machine (matches the "~12 h" experience of the downstream fork).

## Contour production (nue appearance)

`scan_appearance_cls.cxx` computes the χ² grid for the appearance-only
("simple case") analysis: `TOsc::flag_osc_appearance_only` switches
`Prob_oscillaion` to pure ν_μ→ν_e (second oscillation parameter becomes
sin²2θ_μe directly, all survival probabilities 1). Grid: 60×60 log10 bin
centers, Δm²₄₁ ∈ [0.01, 100] eV², sin²2θ_μe ∈ [1e-4, 1].

```bash
make                                              # builds scan_appearance_cls too
for j in $(seq 0 9); do ./scan_appearance_cls -j $j -n 10 & done; wait   # ~2.5 min on 10 cores
root -l -b -q plot_scan_appearance.C              # Gaussian-CLs 95% contours + comparison
```

Per grid point the scan stores χ²(4ν) on the 3ν-Asimov sample (= Δχ²_Asimov)
and on data, plus χ²(3ν|data). `plot_scan_appearance.C` converts these to 95%
CLs contours with the Gaussian CLs approximation (arXiv:1407.5052; sensitivity
contour ⇔ Δχ²_Asimov = 3.84) and overlays the published Nature curves from
`natureReproducer/data/`. First result (2026-11-16): sensitivity and data
curves track the published ones closely on the low-Δm² arm (0.03–2 eV²);
deviations above ~3 eV² are expected since the published appearance plot
profiles the full 3+1 over sin²θ₂₄ and uses toy-based CLs. Outputs:
`contour_appearance_cls.{png,pdf,root}`.

## Related

- `jpmendez79/TOsc` (Jesse Mendez, LSU) — active downstream fork: distributed
  best-fit / χ²-grid tools, CLs machinery, invisible-decay branch. Registered
  here as git remote `jesse`.
- Local docs: `/home/jjo/Work/MicroBooNE/docs/` (TOsc Instruction.pdf,
  TOsc_preparation.rtf, WireCell_OSC_Collab.pdf, talks).
- Published-result curves for comparison: `/home/jjo/Work/MicroBooNE/natureReproducer/data/`.

## Nature Fig. 3a reproduction (2026-11-17)

The published construction is implemented exactly, following Xiangpan's
production CLs stage (`winxji/Frequentist_CL_calculation`,
`ea_frequentis_CLs.cc`) rather than any approximation:

- **χ²**: Pearson statistical covariance + full systematics (the paper's Methods
  state the Pearson format explicitly). Verified point-by-point against the
  official Δχ² map (Zenodo 10.5281/zenodo.17161263) with `check_dchi2_map`:
  χ²_ours − Δχ²_official is constant to rms 5×10⁻⁴ at low Δm².
- **CLs** (`func_cal_CLs`): per grid point, 3ν and 4ν pseudo-experiment
  ensembles (7000 each) give the Δχ² = χ²_4ν − χ²_3ν distributions;
  CL_sb/CL_b; the map stores 1 − CLs and the 0.95 contour is taken with ROOT
  `cont z list`.
- **Data** is profiled over the (θ₁₄, θ₂₄) family at each grid point before
  entering the test statistic.
- **Sensitivity** (`func_CLs_toys` + `func_sensitivity` + `func_quantiles`): a
  separate ensemble of 3ν "SM toys" (500), **each treated exactly like data** —
  profiled, given its own CLs value at every grid point, and its own 95%
  contour. The median and ±1σ/±2σ bands are quantiles across that ensemble of
  contours. (Using "CLs at the median test statistic" instead — an
  approximation — biases the sensitivity high by 15–20% above 3 eV².)

```bash
make scan_3p1_exact
for j in $(seq 0 18); do ./scan_3p1_exact -j $j -n 19 -t 7000 -m 500 -k 50 \
    -gdm2 60 -gamp 60 -o output_scan_3p1_exact > logs_3p1_exact/job_$j.log 2>&1 & done; wait
root -l -b -q 'plot_3p1_exact.C("output_scan_3p1_exact", 60, 60)'
```

60×60 grid (production's CLs grid size), 100 profiling hypotheses per point;
~2.5 h on 19 workers.

**Result vs the published curves** (final run `output_3p1_final2`): confirmed
Nature inputs, production Δm² lattice (80 bins), capping toy recipe, 10000
pseudo-experiments per point, 1000 SM toys, and the toy-coherence seed fix.
Sampled at 200 Δm² values:

| Curve | Region | median ratio | spread (16–84%) | within 10% |
|---|---|---|---|---|
| Data exclusion | 0.03–80 eV² | **1.031** | 0.95–1.10 | 77% |
| Data exclusion | 1.3–4 eV² | **1.006** | 0.97–1.07 | 93% |
| Data exclusion | 10–80 eV² | **0.993** | 0.92–1.07 | 82% |
| Median sensitivity | 0.03–80 eV² | 1.037 | 0.99–1.11 | 79% |
| Median sensitivity | 1.3–4 eV² | 1.128 | 1.08–1.23 | 29% |
| Median sensitivity | 10–80 eV² | 1.085 | 1.05–1.11 | 71% |

±1σ band widths (dex), ours vs published: 0.353/0.319 at 0.5 eV²,
0.298/0.309 at 1 eV², 0.297/0.296 at 2.33 eV², 0.385/0.296 at 14.7 eV²,
0.363/0.297 at 58 eV². Ratios 0.96–1.30, previously 0.53–0.63 everywhere.

**The band bug (fixed 2026-11-20).** The grid is striped over jobs point by
point, and each job generated its own SM toy ensemble with an auto-seeded
TRandom3. "Toy m" was therefore a different pseudo-experiment at each
amplitude, so the per-toy CLs curve used to locate each toy's 95% crossing was
a mixture of unrelated toys: crossings bunched towards the median and the band
collapsed to ~0.6× its correct width. The data curve was unaffected (no toy
ensemble) and the median survived (a mixture still averages near the middle),
which is why the symptom looked like a sensitivity-only problem. `-seed`
(default 20261119) now seeds the two global ensembles identically in every job;
per-point 4ν ensembles keep independent streams. Verified three ways after the
fix: band width 0.195 → 0.309 dex at Δm² = 0.944, row-wise and contour
extractions agree (they differed by 13% before), and per-toy contours are now
1–2 clean pieces of 124–139 points instead of 18–39 fragments.

**History of the remaining discrepancy (solved 2026-11-27).** After the seed
fix, the median still ran 10-20% weak at 1.9-3.0 eV2 and on the high-dm2
plateau, with the data and Asimov curves exact. Over a week, 19 candidate
mechanisms were tested and refuted (profiling conventions, lattice bounds,
grid pitch, toy recipes and counts, quantile conventions, input vintages,
selection switching; see FINDING_toyfree.md for the full ledger), while the
ingredients were certified against every available published object: the
Zenodo NuMI-only chi2 map at seven dm2 slices (rms <= 0.0026), the HEPData
covariance (1e-5), the oscillated spectra of Nature Fig. 1 (1-4%) and the
rate-ratio grid of Extended Data Fig. 1 (0.7% spread over 31 points).

The answer came from Xiangpan's production scripts outside TOsc
(`Xiangpan_reference/`: read_01_cls.cxx, read_02_results.cxx, read_ue_.cc plus
the actual intermediate files): **production profiled every pseudo-experiment
separately** (full Feldman-Cousins-style CLs). Each of the 1000 SM toys gets
its own fitted family member (min chi2_4nu over the lattice-bounded (t14,t24)
family), its own dchi2 at that member, and its own toy ensembles generated AT
that member. For the data (toydata 1) and the Asimov (toydata 2) this
coincides with fixed-hypothesis profiling, which is why those curves
reproduced all along; at the bimodal kink the pseudo-experiments split between
basins and the ensemble of limits strengthens by exactly the missing 15-20%.
The hybrid (per-toy statistic, common ensembles) is refuted (kink 1.26).

This construction is `scan_3p1_exact -fc 2`, with the official lattice bounds
(`-t14max 0.9963 -t24max 0.955`, from the Zenodo grid axes) and the production
toy recipe (`-toyclip 0`, flip+rethrow). Row-level validation against
production: kink median 1.029 (clean construction: 1.18; production files
rebuilt: 1.022), plateau 1.006, per-toy crossing distribution on production's
to <0.01 dex.

One refinement after that run: the lattice caps belong to the toy fits only
(they emulate the production Minuit fits' locality); the DATA fit explores the
full physical family (validated per-point against production's data map). This
is `-fcsel 3`, and the definitive run is:

```bash
# THE definitive run (completed 2026-12-02): both observables confirmed
for j in $(seq 0 18); do ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 \
    -gdm2 80 -gamp 60 -toyclip 0 -fc 2 -fcsel 3 \
    -o output_3p1_fcfinal2 > logs_fcfinal2/job_$j.log 2>&1 & done; wait
root -l -b -q 'plot_3p1_exact.C("output_3p1_fcfinal2", 80, 60)'
```

**Final verdict vs the published curves** (band-resolved): data band means
1.013 / 1.005 / 0.989 / 0.999 across 0.03-0.3 / 0.3-2 / 2-8 / 8-80 eV2
(mean |log ratio| 0.053); median 0.95-1.06 at every dm2 (kink 1.02, mean
|log ratio| 0.027); 1sigma edges within 7%, 2sigma within 10%; per-toy
crossing distributions on the production intermediates to 0.01-0.03 dex.

### Performance note

`TOsc::Set_toy_variations` needs ~66 rejection attempts per accepted toy (the
negativity veto), and each attempt computed the full 364×364 eigenvector
product *before* the scan that breaks at the first bad bin. Fusing the product
into the scan performs the same dot products in the same order on the same
random draws — verified **bit-identical** (43,680 toy values, fixed seed) — and
is 2.4× faster. `dump_toys` is the verification tool.
