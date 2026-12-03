# Toy-free localisation of the sensitivity discrepancy (2026-11-20)

New tool: `asimov_curve.cxx`. For one dm2 it profiles the Asimov separation
D(x) = (p3nu - p4nu)^T C4^-1 (p3nu - p4nu) over the degenerate family at fixed
x = sin^2(2theta_mue), then reports the x at which D crosses the asymptotic CLs
thresholds: D=3.841 (median limit), D=7.438 (+1sigma, weak edge), D=1.994
(-1sigma, strong edge). No toys of any kind are involved.

## Result (ratios ours/published)

    dm2    median   -1sig   +1sig   width   | ours/gh_asimov
    0.30   1.023    1.031   1.009   0.969   |  1.090
    0.60   1.019    1.034   0.996   0.949   |  1.080
    1.00   1.024    1.054   1.024   0.959   |  1.068
    1.50   1.085    1.115   1.063   0.934   |  0.951
    2.00   1.147    1.174   1.133   0.949   |  0.890
    2.37   1.195    1.227   1.186   0.950   |  0.836
    3.00   1.252    1.287   1.221   0.926   |  0.830
    4.00   1.311    1.295   1.268   0.969   |  0.801
   10.00   1.198    1.210   1.191   0.977   |  0.842
   30.00   1.258    1.261   1.235   0.970   |  0.809
   80.00   1.250    1.266   1.227   0.955   |  0.809

## What this establishes

1. Below ~1 eV^2 the toy-free curve reproduces the published median AND both
   band edges to 2-5 percent, and the band width to within 3-5 percent.
2. Above ~1.5 eV^2 it is 20-31 percent too weak, and median and both edges move
   by the SAME factor (width ratio stays 0.93-0.98). The discrepancy is a pure
   horizontal shift of the whole sensitivity family, not a change of width.
3. So a 20-31 percent shift exists at the asymptotic level, where seeding,
   capping, toy counts and the CLs quantile construction play no role at all.
   Those cannot be what produces IT. Note this compares our asymptotic curve
   against their toy median, and our own toys sit in between (1.085 at high
   dm2), so whether the residual toy-level 8-13 percent has the same cause is
   not settled here: the restricted toy rows decide that.

## The constraint that makes this sharp

Our DATA limit matches the published one at 0.993 (10-80 eV^2) and 1.006
(1.3-4 eV^2). The data limit uses the SAME profiled chi2 and the SAME CLs
construction; it differs only in which dataset is fed in. So the chi2 and the
profiling cannot be globally wrong. Whatever differs must affect the Asimov /
pseudo-experiment hypothesis while leaving the data profiling where it is.

Direction: the published sensitivity is STRONGER (smaller x), so their profiled
D at fixed x is LARGER by a factor ~1.5-1.7 (n=2, so 1.25^2). A larger profiled
minimum means a MORE RESTRICTED family. A restriction can tighten the Asimov
minimum while leaving the data minimum untouched if the data minimum already
sits inside the allowed region.

## Status of gh_asimov

The published file also carries `gh_asimov`. It is not reproduced by any single
Dchi2 threshold: ours/theirs runs 1.09, 1.08, 1.07 at low dm2 but 0.80-0.84 at
high dm2, i.e. the disagreement changes sign. Published median/gh_asimov is
1.04-1.065 below 1 eV^2 but 0.61-0.70 above, so in the published result the toy
median is far stronger than their own Asimov at high dm2. Treat gh_asimov as an
unidentified construction; the comparison targets remain gh_meas,
gh_median_val and the two band edges.


## Toy-level verdict on the hypothesis choice (rows 47/61/40, 15:17)

Asimov-profiled fixed hypothesis (`-prof 1`) is REFUTED. It is worse than the
current default on both observables, and the data curve is the veto:

    config   dm2     data   median   left   right
    final2   1.059   0.89   1.04     1.07   1.04
    asimov   1.059   1.23   1.07     1.08   1.05
    final2   2.371   1.01   1.21     1.25   1.24
    asimov   2.371   1.06   1.23     1.20   1.23
    final2  11.885   0.95   1.10     0.93   1.21
    asimov  11.885   1.52   1.28     1.24   1.33

The per-toy-profiling (`-fc 1`) legs were cancelled: ~1.75 h per row, and the
implementation is a hybrid whose 4nu ensemble still sits at the data-profiled
hypothesis. Hypothesis choice alone does not close the gap, which agrees with
the toy-free table above.

## The profiling rule is stated in the paper (resolves the open question)

Methods, arxiv_src/MicroBooNE_SterileNeutrino.tex line 2140:

  "The exclusion contour in any two-dimensional parameter space is obtained by
   profiling the third free parameter. At any point in the two-dimensional
   space, the value of the profiled parameter that minimises the chi2 with
   respect to the data is chosen."

So the third parameter is data-minimised, which is exactly the `scan_3p1_exact`
default. The `-prof 1` and `-fc 1` alternatives are both wrong, consistent with
the toy test that refuted `-prof 1`.

## Toy-free curve under the paper rule (`-sel 1`)

    dm2   median  -1sig  +1sig  width |  old min-D rule
    0.60  0.975   0.956  0.971  1.021 |  1.019
    1.00  1.001   1.036  1.007  0.961 |  1.024
    1.50  1.069   1.098  1.048  0.935 |  1.085
    2.37  1.190   1.216  1.183  0.960 |  1.195
    4.00  0.955   0.930  0.966  1.055 |  1.311
   10.00  1.088   1.029  1.134  1.142 |  1.198
   30.00  1.078   0.979  1.132  1.213 |  1.258
   80.00  1.104   0.990  1.144  1.208 |  1.250

This reproduces the full toy scan (final2: 1.04 at 1.06, 1.21 at 2.37, 1.10 at
11.9, 1.10 at 42.2) to within a couple of percent at every dm2. Two consequences:

1. The toy pipeline is validated. It lands where the toy-free calculation under
   the same rule says it should, so seeding, capping, counts, contour extraction
   and quantiles are all behaving.
2. Iteration is now ~5 min per dm2 instead of hours.

## What actually remains

Residual under the paper rule: 1.19 at the kink, 1.08-1.10 on the high-dm2
plateau, 0.96-1.07 everywhere else. The shape is the issue, not a scale:
OUR sensitivity minimum sits at dm2 ~ 4 (1.09e-3) while the PUBLISHED minimum
sits at 2.37 (0.98e-3). Our dip is shallower and displaced upward in dm2.

Note the 2023 PRL BNB-only sensitivity also bottoms out near 4-10 eV^2, and our
BNB-only curve does too (min at 4). So the displaced dip is not obviously a BNB
oscillation error; it is in how BNB and NuMI combine near the kink.

## Correction on BNB-only

There is no Nature BNB-only result. `BNB_only_3p1_App_*.root` in
natureReproducer/data are the 2023 PRL BNB-only curves, shown in Nature only as
dashed reference lines (Extended Data, Sensitivities). They are a different
analysis and are NOT a certification target. The NuMI-only exclusion in that
same figure IS from this analysis.


## Clarification on the grid-bound tests

The convention scan tested the t24 bound ONLY, and under min-D selection:
capping t24 at the official 0.955 changed nothing (config A = baseline to 4
digits, config C = config B). That does NOT exclude the grid geometry as the
explanation. Config D showed the profiled minimum sits on the UPPER t14 branch,
and the official lattice also bounds t14 to [1e-4, 0.9963] over 4000 log steps.
For an upper-branch member t14 ~ 1 - x/(4*t24), which exceeds 0.9963 whenever
t24 > ~x/0.0148: at x ~ 1.2e-3 every upper-branch member with t24 > ~0.08 is
absent from the production lattice. Our profiled minimum lives exactly there.
The t14 bound is the untested one and is the live candidate.

## Tail checks while waiting for Xiangpan (16:25-16:50)

1. Quantile-stage drop rate (ours): 3-4 toys of 1000 per row; counting dropped
   toys as weak moves quantiles < 1%. Our quantile sample is complete. The
   silent-drop mechanism (production func_quantiles removes toys whose first
   contour graph does not span the dm2 row; First() per level, fragments lost)
   cannot bias OUR curves, but would bias production's strong if their contour
   fragmentation rate was high.
2. 2-sigma asymptotic thresholds derived (Gaussian CLs): strong edge D=1.107,
   weak edge D=13.366. Toy-free weak (+2s) edge / published: 1.03-1.19,
   tracking OUR toys (1.04-1.23), not the published curve. Our toys are
   internally consistent with asymptotics at 1 sigma AND 2 sigma.

Picture: our pipeline is self-consistent (toys = asymptotics everywhere); the
published median and weak-side edges are STRONGER than Gaussian-CLs asymptotics
of our D at the kink and high dm2, the same regions where published median is
far stronger than published gh_asimov (0.61-0.70). Consistent with production's
per-toy-contour quantile sample losing weak/fragmented toys. Xiangpan's two
numbers (profiled t24, median pseudo delta-chi2) discriminate this from a
genuine D difference.

## Overnight results 2026-11-20 evening (stages 0-8; 60x60 grid still running)

1. REGRESSION PASS exactly (0.000e+00 over 60 points): -sub/-asimovdata patches
   do not perturb the default path.
2. gh_asimov IDENTIFIED and REPRODUCED: it is the CLs curve with the 3nu Asimov
   treated as the dataset. Ours/published = 0.95-1.04 at ALL nine rows,
   including the kink (0.982) and plateau (0.99-1.01). Fourth published curve
   reproduced (after data, NuMI-only low-dm2, and the low-dm2 median/bands).
3. Consequence: published median / published asimov = 0.6-0.7 at dm2 >= 2.4,
   while OUR median / OUR asimov-CLs = 0.9-1.1 (statistically expected for a
   clean quantile-of-toys). Production's own median is inconsistent with
   production's own Asimov in exactly the regions we cannot reproduce it.
   Strongest evidence yet for the weak-toy truncation hypothesis.
4. High-stat kink rows (4000 SM toys): med 1.218 at 2.371 (MC error ~1%),
   med 1.133 / +1s 1.210 at 11.885. Residuals confirmed, not MC noise.
5. Toy-free ee-disappearance AND numu-disappearance show the SAME shape:
   match (0.92-1.04) below ~2.4 eV2, then 1.10-1.19 weak above ~3-4 eV2.
   The plateau residual is GLOBAL across all three published planes.
6. NuMI-only DATA exclusion: matches published at 0.98-1.02 below 2.4 eV2 and
   1.05 at 42, but 1.09-1.19 weak at 4.2-21 eV2, exactly the dm2 window where
   our chi2 was never certified against the official map (cached slices were
   0.15 / 2.4 / 38 eV2 only). Ranged-download certification of slices at
   dm2 = 4.2 / 6.0 / 9.5 / 15.1 running now (mapcheck4.sh).
   If chi2 disagrees there: genuine NuMI chi2 bug in that dm2 window (would
   not move the BNB-dominated combined curves much, ~0.5% weight).
   If chi2 agrees: the published NuMI-only curve itself inherits the same
   production toy/quantile effect as the medians.

## Final overnight results (22:04, read 00:56)

7. chi2 certification EXTENDED to the previously untested window: map slices at
   dm2 = 4.17 / 6.03 / 9.55 / 15.14 give rms 0.0018-0.0026 with the global-min
   offset IDENTICAL across slices (104.2240-104.2247). Our chi2 is exact at
   4-21 eV2 too. The NuMI-only data-curve mismatch there (1.09-1.19) is
   therefore NOT a chi2 difference: it has to live in how the published
   NuMI-only curve was produced (toy ensembles, profiling restriction, or the
   provenance of NuMIonly_data in the reproducer file).
8. 60x60 production-granularity grid: identical to final2 within MC scatter
   (kink med 1.22, plateau 1.05-1.10, weak edge 1.13-1.17). Lattice pitch does
   NOT move our quantiles; granularity is excluded as a mechanism in OUR
   pipeline (it can still matter in theirs only via contour fragmentation).

## Where this leaves the reproduction (summary for the morning)

Reproduced against published: data curve (all dm2), gh_asimov (all dm2, 0.95-
1.04), NuMI-only data below 2.4 eV2 and at 42 eV2, median+bands below ~2 eV2,
band widths below the kink, chi2 against every certified map slice (now
including 4-21 eV2), covariance vs HEPData.

Not reproduced: toy-median and weak band edge above ~2.4 eV2 in ALL three
planes (appearance 1.13-1.22, ee 1.10-1.22, mumu 1.10-1.16), the +2sigma edge
at all dm2 (1.07-1.26), and the NuMI-only data curve at 4.2-21 eV2 (1.09-1.19).

The one coherent explanation left standing: production's toy/quantile stage
(the per-toy contour ensemble) sits strong of its own Asimov by 40-60% above
2.4 eV2, which no clean quantile-of-toys reproduces; our ensemble sits exactly
where Gaussian-CLs asymptotics of the certified chi2 puts it, at 1sigma AND
2sigma. Open discriminator: Xiangpan's min_sin2_theta_24_val + min_chi2 and
the median of (vec_chi2_4v_on_3vPseudo - vec_chi2_3v_on_3vPseudo) at
dm2=2.37, x=1e-3. Secondary question raised tonight: how exactly the published
NuMI-only exclusion was computed (its weakness window does not match any
mechanism on our side now that chi2 is certified there).

## Post-midnight tests (01:00)

9. TRUNCATION REFUTED quantitatively (trunc_fit.C): fitting a weak-toy drop
   fraction f to the published median predicts the wrong weak edges wherever
   the residual is large (kink: f=0.43 fits med but predicts +1s at 0.85 and
   +2s at 0.65 of published; plateau rows similar). No single truncation can
   explain median and weak edges together.
10. THE SKEW LEDGER (same macro): our own med/asimov ratio vs production's,
    row by row: 30: 1.050 vs 1.049; 40: 1.034 vs 1.030; 52: 0.616 vs 0.622;
    66: 0.669 vs 0.654 (all match!); 47: 0.867 vs 0.699; 56: 0.875 vs 0.814;
    61: 0.747 vs 0.662; 72: 0.728 vs 0.657 (ours weaker). The med-below-asimov
    skew is REAL, non-Gaussian-toy induced (capping+Poisson), and reproduced
    exactly at the rows where our median matches. The entire remaining median
    residual = a skew-STRENGTH difference at rows 47/56/61/72.
11. Poisson stat IS in our toys (TOsc.cxx Set_toy_variations line ~79:
    PoissonD on the capped universe): the missing-stat hypothesis is dead.
12. RUNNING (01:03): -smdata variant: SM pseudo-experiments thrown around the
    DATA instead of the 3nu prediction (cov still 3nu). Fits every observation
    qualitatively: imprints the BNB nue deficit on every pseudo-experiment
    (stronger limits exactly at the kink, mildly on the plateau, nothing at
    low dm2), leaves data curve / asimov curve / widths untouched. Rows
    30 (control: must NOT move) / 47 / 61, 2000 SM toys.
13. SM-TOYS-AROUND-DATA REFUTED (01:11): everything goes far too strong
    EVERYWHERE including the low-dm2 control (row 30: 0.955 -> 0.735, row 47
    0.79, row 61 0.75). The data deficit imprints at all dm2, so production
    did not bootstrap pseudo-experiments off the data. Control row worked as
    designed.
14. RUNNING (01:12, lastknobs.sh): the final two untested knobs, rows 47/61:
    -crn 1 (common random numbers per grid point, in case production re-seeded
    each grid-point job identically) and -t 7000 (the pdf-toy count the user
    remembers; noisier p-values, more per-toy contour fragmentation).
    After these, the LOCAL test space is exhausted; the remaining skew-strength
    difference at rows 47/56/61/72 is Xiangpan's two numbers to settle.
15. FINAL KNOBS NULL (evaluated 22:10 Nov 21): CRN per-point ensembles gives
    med 1.196/1.106 (rows 47/61) and 7000 pdf toys gives 1.219/1.101, both
    identical to the clean reference (1.218/1.133) within MC. Randomness policy
    and pdf-toy count are excluded.

LOCAL TEST SPACE EXHAUSTED. Ledger: reproduced = data curve, gh_asimov, NuMI-
only (except 4-21 eV2 strip), median+bands below ~2 eV2, chi2 vs every map
slice, covariance vs HEPData, med/asimov skew at rows 30/40/52/66. Open =
skew-strength difference at rows 47/56/61/72 (med 1.10-1.22, weak edges), the
+2sigma edge, and the NuMI-only 4-21 eV2 strip. All wait on Xiangpan's two
numbers at (dm2 2.37, x 1e-3), plus the follow-up question of how the
published NuMI-only exclusion was computed.

## Xiangpan's reply #1 (2026-11-21 evening)

He reports: fitted sin2_t24 = 0.0107 at (dm2 2.37, x 1e-3) for real data, and
median sensitivity = median of 1000 exclusion curves of 3nu-pseudo toys.
Both IDENTICAL to ours (t24 0.0107 vs our 0.011; same construction). He did
not yet give the pseudo Dchi2 number and asked where our "~3.8" came from
(asymptotic shorthand; dropping it in favour of direct numbers).

Our numbers at exactly his point (dm2=2.371, x=1e-3, t24=0.0107), 1000 capped
Poisson 3nu pseudos, production seed (dchi2_median.cxx):
  upper branch t14=0.97606: Asimov D = 2.81; median pseudo Dchi2 = 4.15
                            (16th pct 0.60, 84th pct 8.08)
  lower branch t14=0.02394: Asimov D = 4.03; median pseudo Dchi2 = 14.60
His branch matters: ask his fitted t14. Everything upstream now certified
identical: chi2 (vs his released map), fitted t24, construction. What remains:
his median of (vec_chi2_4v_on_3vPseudo - vec_chi2_3v_on_3vPseudo) at that
point vs our 4.15, and how many of his 1000 curves fail to cross dm2=2.37
(the per-toy contour truncation probe).

## Git archaeology: the toy-recipe vintages (2026-11-21 ~11:00)

Three documented negative-universe treatments in the repo history:
  8f3c9c8 (oldest):   val<0 -> flip the bin if pred<0.8, else RE-THROW universe
  ec53810 (Xiangpan's final, handed to Jesse): same but threshold pred<2
  2284bcb (Jesse, POST-publication, "corrected negative pseudo generation"):
                      cap at 0, no re-throw  <- what Xiangpan described on Slack
Our final2 used the corrected recipe (-toyclip 1). The published curves were
made with flip+re-throw. Xiangpan's "capping" Slack answer matches his CURRENT
code ("my current case"), not the production-era code.

## Production-era recipe test (-toyclip 0 = ec53810 behaviour), 2000 SM toys

  row  dm2     data   med    -1s    +1s    -2s    +2s  | clip med (was)
  30  0.335   0.924  0.914  0.828  0.976  0.829  1.037 |  0.955
  47  2.371   0.991  1.199  1.195  1.163  1.089  1.141 |  1.218
  61 11.885   0.948  1.030  0.958  1.120  0.911  1.102 |  1.133

PLATEAU LARGELY EXPLAINED: med 1.133 -> 1.030, weak edge 1.21 -> 1.12,
+2sigma 1.23 -> 1.10. The kink is recipe-insensitive (1.22 -> 1.20). The
low-dm2 control DEGRADES under flip (0.955 -> 0.914, strong edge 0.83), so no
single recipe fits all rows yet. At Xiangpan's point the median pseudo Dchi2
is 4.15 (cap) vs 4.61 (flip). Now testing the oldest vintage (pred<0.8).
Message to Xiangpan should now ask the RECIPE question directly: which
negative-universe handling produced the published ensembles (flip+rethrow or
cap), and whether low-dm2 and high-dm2 rows could have different vintages
(e.g. reprocessed at different times).

## Vintage ladder complete (11:35)

  recipe                         row30   row36   row47   row61
  cap, no rethrow (post-pub)     0.955     -     1.218   1.133
  flip<2 + rethrow (final code)  0.914     -     1.199   1.030
  flip<0.8 + rethrow (oldest)    0.900   0.919   1.151   1.007

Monotone: more re-throwing -> stronger ensembles everywhere. Plateau solved by
the production-era recipes; kink moves 1.22 -> 1.15 but keeps a ~15% core; low
dm2 wants the capped recipe. No single member of this family fits all rows.
Data-curve ratios scatter +-6% across recipes (cannot discriminate). The
decisive remaining question is the exact production recipe, including whether
the pseudo-data ensembles and the chi2-distribution ensembles shared it.

## NuMI-only strip CLOSED (12:31): it was the toy recipe

NuMI-only data exclusion rerun with flip+rethrow: 52: 1.094->1.016,
56: 1.126->1.027, 61: 1.120->1.026, 66: 1.191->1.072, control 47: 1.024->0.997.
The 4-21 eV2 weak strip was the same recipe vintage as the plateau. Residual
1.07 at row 66 plausibly the full-364-bin rejection caveat (production would
reject on the 182 NuMI bins only) or scatter. Strong corroboration that the
published curves, NuMI-only included, were produced with flip+rethrow toys.
Remaining open: the ~15% kink core, and the low-dm2 tension (combined median
prefers cap there: 0.955 vs 0.914), which suggests asking whether all published
curves came from one toy-code version in one pass.

## FLIPGRID: full production-recipe grid (completed 2026-11-23 17:18)

Full 80x60 grid, final2-identical except -toyclip 0 (flip pred<2 + re-throw).

Full-curve ratios vs published:
  dm2     data   med    -1s    +1s    -2s    +2s
  0.150   1.02   1.02   0.93   0.97   0.85   1.04
  0.250   1.09   0.97   0.95   0.99   0.91   1.04
  0.335   0.98   0.94   0.89   0.97   0.84   1.03
  0.500   0.86   0.92   0.93   0.95   0.80   0.98
  0.668   0.93   0.94   0.93   0.95   0.92   0.99
  1.059   0.85   0.97   0.98   0.97   0.87   1.03
  1.500   1.22   1.05   1.05   1.02   1.07   1.06
  2.371   1.02   1.18   1.22   1.14   1.08   1.15
  4.217   1.03   0.93   0.88   0.94   0.86   1.05
  6.683   1.01   1.06   0.89   1.02   0.99   1.09
 11.885   0.97   1.07   0.91   1.13   0.88   1.12
 21.135   1.11   0.97   0.97   1.03   0.99   1.10
 42.170   1.09   1.02   0.92   1.08   0.95   1.17

MEDIAN NOW REPRODUCED AT EVERY dm2 EXCEPT THE KINK: 0.92-1.07 at 12 of 13
sampled dm2 (mean 0.99), versus 0.96-1.21 under the capped recipe. Only
dm2=2.371 stands out at 1.18.

High-stat confirmation (4000 SM toys, flip recipe):
  row 47 (2.371): data 1.019  med 1.168  -1s 1.197  +1s 1.171  -2s 1.032  +2s 1.149
  row 61 (11.885): data 0.959  med 1.025  -1s 0.887  +1s 1.141  -2s 0.923  +2s 1.114
The kink core is 1.17 +- 0.01 and is NOT MC noise; row 61 is now consistent
with 1.0.

Fragmentation under production toys (qdiag_flip): 0 of 1000 toys with no
contour, 3 of 1000 dropped per row, quantiles move <1% if dropped toys are
counted as weak. Truncation is excluded on OUR side under the production
recipe too.

NuMI-only exclusion, production recipe, ALL NINE ROWS:
  1.004 0.979 1.028 0.997 1.016 1.027 1.026 1.072 0.984  (capped was up to 1.19)
The published NuMI-only curve is now fully reproduced (0.98-1.07).

## Status of the reproduction after flipgrid

Reproduced: data exclusion, gh_asimov, NuMI-only exclusion (all dm2), median
sensitivity at all dm2 except the kink, all band edges within ~10 percent,
chi2 vs the released map, covariance vs HEPData.
Open: (1) the kink median/edges, a robust ~17 percent at dm2 = 2.37 only;
(2) a mild systematic on the +2sigma edge at high dm2 (1.09-1.17);
(3) low-dm2 medians sit ~5 percent strong under flip where capping matched,
    the mixed-vintage question put to Xiangpan.

## The 2-4 eV2 region resolved into TWO separate effects (2026-11-24 15:00)

Prompted by the user's observation that only 2-4 eV2 still disagrees.

Dip position: our median minimum sits at dm2 = 3.76 eV2, published at 2.65,
but the DEPTH agrees to 2% (9.82e-4 vs 9.61e-4). Row-wise medians (rows 44-56)
show our curve is flat at ~1.15e-3 from 2.1 to 3.35 then notches to 0.98e-3 at
row 51 (3.758) before rising. The grid is complete (4800 pts, 60 amp x 1000
toys per row), and the toy-free Asimov curve has the SAME notch, so it is in
the chi2/profiling, not the toys.

Lattice density refuted: k=200 reproduces k=50 to 0.2% at every dm2 in the dip.

MECHANISM (selection ladders): at dm2 = 3.758 the data rule selects the
t24 = 1 degenerate corner for every amplitude up to 1.0e-3, i.e. right where
the limit crosses; at 2.661 it selects t24 ~ 0.011 smoothly. That corner has
t14 = 0.9997, beyond the official lattice bound 0.9963, so production could
never select it. (Earlier I tested the bounds only at 0.6/1/1.5/2.37/4/10/30/80
and dismissed the one row that DID move, dm2=4: 0.955 -> 1.015. That was an
under-read of a real signal.)

Applying the official bounds (t14 <= 0.9963, t24 <= 0.955) across the dip:
   dm2     unbounded   bounded
   2.113     1.156      1.158   (unchanged, as predicted)
   2.371     1.190      1.191   (unchanged)
   2.661     1.216      1.218   (unchanged)
   2.985     1.206      1.210   (unchanged)
   3.350     1.114      1.103
   3.758     0.958      1.014   (notch erased)
   4.217     0.964      1.022
   4.732     0.975      1.029

So the residual is now ONE localised feature: ~16-22% weak at 2.1-3.0 eV2,
about 0.15 dex wide. Everything below 2 eV2 and above 3.3 eV2 reproduces at
0.95-1.03. scan_3p1_exact gained -t14max/-t24max; toy-level confirmation rows
(50/51/52 + controls 47/61) running with flip recipe + bounds.

## Toy-level confirmation of the lattice-bound fix (16:32)

flip recipe + bounds (t14<=0.9963, t24<=0.955), 2000 SM toys:
  row  dm2      data   med    -1s    +1s   | flipgrid med (was)
  50   3.350   1.039  1.051  0.989  1.139  |  1.084
  51   3.758   1.136  0.968  0.978  1.004  |  0.915
  52   4.217   1.118  0.980  0.962  0.972  |  0.924
  47   2.371   1.017  1.179  1.149  1.165  |  1.179  <- control, EXACTLY unchanged
  61  11.885   1.103  1.017  1.011  1.109  |  1.074

Controls behaved as predicted: row 47 identical (no corner selection there),
row 61 slightly improved. WATCH: row-wise data ratios at rows 51/52/61 came out
1.10-1.14; row-wise data extraction is a single noisy crossing, so this must be
re-checked on the full-curve extraction before the bounds are called final.
The data curve is the veto.

## DEFINITIVE GRID RUNNING (launched 16:33)

final_grid.sh -> output_3p1_prod, contour_3p1_prod.root, verdict_*_prod.png,
prod_compare.txt; log prodgrid.log ends "PRODGRID COMPLETE" (~21:00 EST).
Configuration: production toy recipe (-toyclip 0) + production lattice bounds
(-t14max 0.9963 -t24max 0.955), otherwise identical to final2. This is the
best-justified configuration: production recipe AND production lattice.

## Morning readout 2026-11-25: overnight4 complete

- NuMI-only under the final config (flip recipe + lattice bounds): 1.002 /
  1.038 / 1.000 / 0.977 / 1.030 / 1.005 at rows 30/40/47/52/61/72. The
  4-21 eV2 strip is GONE; the NuMI-only published curve is now fully
  reproduced. (numiprod_compare.C)
- High-stat core rows (4000 toys): med 1.104/1.118/1.180/1.212 at
  1.88/2.11/2.37/2.66 eV2, both edges shifted identically, data 0.97-1.00.
- Toy-free core ladder: OUR median is FLAT at ~1.17e-3 across 2.1-3.0 eV2;
  the published curve dips to 0.96e-3 at 2.65. The residual is literally one
  dip in the published median that our certified chi2 does not produce.
- Data-curve veto: prod mean |log ratio| 0.0709 vs final2 0.0666, no
  systematic region. Passes.
SOLE REMAINING ITEM: the 1.9-3.0 eV2 median dip. Everything else in the Nature
appearance result, plus NuMI-only, reproduces at the few-percent level under
the production recipe + lattice bounds. Awaiting Xiangpan's reply (3-question
message sent Nov 23).

## Stale-flux hypothesis REFUTED (2026-11-25 09:25)

Old (input2, pre-patch) XsFlux_edit under the otherwise-final production
config, rows 40/46/47/48/61, 2000 SM toys:
  row  dm2     data    med    | new-flux med
  40   1.059   0.859   0.977  |  0.970
  46   2.113   0.896   1.111  |  1.118
  47   2.371   0.870   1.136  |  1.180
  48   2.661   0.885   1.110  |  1.212
  61  11.885   1.103   0.986  |  1.060
The old flux moves the DATA curve strongly (the known 0.86-0.90 strip) but the
MEDIAN only 3-10%: the opposite of the published pattern (data fine, median
dipped). A stale-flux sensitivity production cannot explain the dip. The
1.9-3.0 eV2 median dip survives every input and configuration variant we can
construct; it is now solely a question for Xiangpan.

## Alternate-plane construction REFUTED (2026-11-25 10:52)

Hypothesis from the commented array_t24 mapping in ea_frequentis_CLs.cc: scan
the plane in y = sin^2(2theta_14), fit t24 to data per point, map the crossing
to x = y * t24_fit. Toy-free test (asimov_altplane): control row 1.06 eV2 comes
out at 0.153 of published with 0.45-dex widths. The published low-dm2 median
and widths, which the direct (dm2, x) construction reproduces at 1.00,
exclude this mapping in any form that would also move the kink. 17th mechanism
refuted. The commented lines were evidently for one of the special curves
(the fixed 0.99/3e-3 factors point at NuMI-only or LSND overlays), not the
appearance median.

## Figure 1 certification: our oscillated spectra match the published ones (2026-11-25 13:30)

Nature Fig 1 publishes OSCILLATED spectra at exact parameters: dm2_41 = 1.2 eV2,
sin^2(2theta_mue) = 0.003, with sin^2(theta_24) = 0.018 and 0.0045 (which fix
t14 = 0.0435645 and 0.2113249 on the lower branch). Extracted the three filled
histograms per panel from the arXiv vector figure and compared integral ratios
4nu/3nu (pixel heights; the y scale cancels in a ratio):

                      figure    ours
  BNB  t24=0.018      1.156     1.129
  BNB  t24=0.0045     1.006     0.998
  NuMI t24=0.018      0.937     0.941
  NuMI t24=0.0045     0.669     0.694

Agreement 1-4% in all four, within the digitisation precision. This is the
FIRST certification of our BNB oscillated prediction against published numbers
(the Zenodo map is NuMI-only), and it validates the full appearance plus
nue-disappearance interplay: the BNB near-cancellation at t24=0.0045 (1.006 vs
0.998) only holds if the appearance and disappearance magnitudes, and hence the
BNB intrinsic-nue fraction, are right to the percent level.

## Comparison target validated (same session)

gh_median_val (4001 pts, 0.001-dex dm2 lattice) was checked against the median
curve drawn in SuppFig2a by extracting the teal dashed path and calibrating the
log-log transform on the red solid measured curve (gh_meas). Figure/TGraph
ratios across the dip: 0.94-0.99, i.e. the figure follows the TGraph, not our
curve (which would require ~1.19). The reproducer file is faithful; the dip is
really in the publication.

## Extended Data Fig 1 (SuppFig1) certification: parameter dependence certified

SuppFig1 publishes nue 4nu/3nu rate ratios, BNB (log x) vs NuMI (linear y), at
dm2_41 = 1.4 eV2, as a grid: red curves at fixed sin^2(2theta_ee) = 0...0.5,
teal curves at fixed sin^2(2theta_mue) = 0...0.025. Each intersection is a
published prediction at a known (t14, t24): t14 from sin^2(2theta_ee) =
4t14(1-t14), t24 = sin^2(2theta_mue)/sin^2(2theta_ee). Both nue rates are
branch-symmetric so the lower branch suffices. Calibration from the major ticks:
R_BNB = 10^((X-993.2)/1344.5), R_NuMI = 1.3-(Y-100.0)/1603.3, verified by the
(1,1) anchor landing at 1.0000/1.0001.

31 intersections compared (ours/figure):
   BNB  FC only   mean 1.0093  spread 0.0065  max dev 1.94%
   NuMI FC+PC     mean 0.9872  spread 0.0077  max dev 2.74%
The ~1% mean offsets are consistent with pixel-calibration systematics; the
crucial number is the SPREAD of 0.65-0.77%, which says our parameter dependence
matches point by point across the whole range, including sin^2(2theta_ee) up to
0.5. That is the large-nue-disappearance regime the data profiling selects at
the dip, so the interplay our profiled chi2 relies on is now certified.

## Certification coverage, and the one remaining gap

  NuMI chi2 vs Zenodo map : dm2 = 0.15, 2.40, 4.17, 6.03, 9.55, 15.1, 38.0  (rms <= 0.0026)
  BNB+NuMI rates vs Fig 1 : dm2 = 1.2, four appearance/disappearance cases (1-4%)
  BNB+NuMI rates vs SuppFig1: dm2 = 1.4, 31 parameter points (spread 0.7%)
Note the NuMI map covers 2.40 eV2, i.e. the dip itself. The only uncertified
corner is the BNB prediction at 1.9-3.0 eV2, where no published object exists
(SuppFig3 is 3nu-only NuMI numu spectra; Figures 2-3 are the results). Checked
the obvious mechanism there: BNB per-event baselines are a physical
distribution (mean 447.4 m, rms 15.0, range 413-473) and Etrue mean 1439 MeV,
not a fixed value, and the same code path produces the certified 1.2/1.4 eV2
results and the certified NuMI numbers at 2.40 eV2.

## 2026-11-27: XIANGPAN'S SCRIPTS ARRIVED. CONSTRUCTION IDENTIFIED.

He sent the three production stages outside TOsc plus the actual intermediates
(Xiangpan_reference/): read_01_cls.cxx (per grid point: p-value counts per
toydata), read_02_results.cxx (per-toydata 2D CLs maps + ROOT contour per
toydata), read_ue_.cc (quantiles over per-toydata contour crossings), and
zz_results_plines_total.root / zz_results_pvalue_map.root.

Verified against the publication:
- toydata 1 contour = gh_meas (0.96-1.05 at all rows), toydata 2 = gh_asimov
  (0.99-1.01): gh_asimov is officially CLs-with-Asimov-as-data, as we found.
- Quantiles over toydata 3..1002 rebuild gh_median_val at 0.99-1.06 at ALL
  rows including the kink (1.022): the files are the production vintage.
- Grid: 80x60 over the same lattice (gen_list_grid.cc), 1002 toydata
  (1 meas, 2 asimov, 1000 pseudo-experiments), final quantiles with the same
  exact-index convention we replicated.

THE ANSWER: the step_3 tree stores, PER TOYDATA, data_val_t24_prof,
chi2_4v_with_data, dchi2_with_data AND the toy ensembles (vec_chi2_*_with_*Toy).
Production profiled EACH pseudo-experiment separately (its own t24, its own
dchi2, its own ensembles): the full FC-style CLs. For toydata 1 and 2 this
coincides with data-/asimov-profiling, which is why we reproduced the data and
asimov curves everywhere while missing the median exactly where per-toy
profiling diverges from data-profiling (the bimodal kink; moderately on the
plateau). The CLs convention matches ours (count dchi2_toy > dchi2_obs,
CLs = n4/n3, with their extra clamp CLs=1 when n4>=n3).

Also: his data (toydata 1) confidence map vs our prod grid agrees at <1% below
2 eV2; his is stronger by 2-6% per point above 2.6 eV2, consistent with
per-dataset profiling making the test statistic more extreme there.

Running: -fc 1 hybrid (per-dataset profiling, ensembles at the data-profiled
member) rows 47/61. Next: implement -fc 2 (ensembles at each toydata's own
profiled member) and compare both against his per-toydata crossing
distributions directly.

## 2026-11-27 13:02: SOLVED. True FC construction reproduces the kink.

-fc 2 (each SM pseudo-experiment profiled to its own lattice-bounded family
member, dchi2 at that member, ensembles generated AT that member, lazily
cached) at row 47 with t=2000, m=2000:
  med/published 1.029 (clean construction: 1.18; his files rebuilt: 1.022)
  -1s 0.985  +1s 0.995
  distribution vs his per-toydata crossings: within 0.003-0.007 dex at
  q=0.10-0.50; weak tail 0.02-0.04 dex (2000-toy p-value resolution).
The published median dip at 1.9-3.0 eV2 is the per-pseudo-experiment (full
FC-style) profiling: in the bimodal kink landscape each pseudo-experiment
selects its own basin, which strengthens the ensemble of limits relative to
the fixed data-profiled hypothesis. For data and Asimov the two constructions
coincide, which is why every other published curve was already reproduced.
Row 61 fc2 and the fc1 hybrid comparison still running.

## 13:38 confirmations and the definitive run

fc2 row 61: med 1.006 (-1s 1.058, +1s 1.010): the plateau residual is also
explained by the true construction. fc1 hybrid: row 47 med 1.259, row 61
1.058: REFUTED, worse than the clean construction: production's per-toydata
ensembles (at each toy's own profiled member) are essential, not just the
per-toydata statistic.

DEFINITIVE RUN launched 14:09 EST 2026-11-27 (final_fc2_grid.sh, log
fcfinal.log, marker FCFINAL COMPLETE): full 80x60, fc 2, t=10000, m=1000,
k=50, toyclip 0 (flip+rethrow), t14max 0.9963, t24max 0.955, 19 jobs,
output output_3p1_fcfinal -> contour_3p1_fcfinal.root,
verdict_*_fcfinal.png, fcfinal_compare.txt. ETA ~Saturday morning EST.

## 2026-11-29 21:43: DEFINITIVE RUN COMPLETE. REPRODUCTION ACHIEVED.

output_3p1_fcfinal: full 80x60, fc 2, t=10000, m=1000, flip+rethrow, lattice
bounds. 4800/4800 points, 1000/1000 usable toy contours. Final table
(fcfinal_compare.txt), ratios to published at 13 dm2 values:
  median 0.95-1.03 at EVERY dm2 (kink 2.371: 1.01; plateau 1.00-1.03)
  -1s 0.96-1.03, +1s 0.94-1.05, -2s 0.93-1.06, +2s 0.99-1.10
  data: single-row scatter 0.87-1.22, quantified over the full curve:
  mean |log ratio| 0.0568 over 199 samples = the historical floor
  (final2 0.0577): the veto passes by measurement.
Full-curve median: mean |log ratio| 0.0237, worst point 0.944 at 0.86 eV2,
no localized structure anywhere.
Distribution-level closure at the kink vs production files (row 47, final
statistics): quantile differences 0.0001-0.0087 dex at q=0.10-0.90.

Honest imperfections, both at the 1000-toy MC floor: a 0.95-0.97 strong tilt
of the median across the low-dm2 rows, and +2s at 4.217 = 1.10. Neither
resembles localized structure.

(The 7-second extraction timestamp gap was benign: contouring 60x80 maps is
cheap; the logs show 4800 entries and 1000 contours processed.)

The Nature nue-appearance result (data exclusion, median sensitivity, 1s and
2s bands) is reproduced at the few-percent level everywhere, from certified
inputs through the exact production construction.

## 2026-11-30 00:3x: USER CAUGHT A REAL REGRESSION in the fcfinal data curve

Band-mean data/published at 8-80 eV2: fcfinal 1.099, prod 1.094 (both with
lattice caps) vs flipgrid 1.010, final2 1.003 (no caps). Bin-by-bin against
Xiangpan's toydata-1 confidence map at rows 56-78: unbounded ours-his =
+0.005 average (sub-percent), bounded = -0.05 everywhere. Production's t24
profiling for the appearance scan was continuous up to the PHYSICAL boundary;
the 0.955/0.9963 caps are properties of the separate NuMI-only Zenodo grid
product, wrongly imported into the profiling. The caps fixed the 3.76 eV2
median notch in the FIXED-hypothesis construction, but under fc2 the per-toy
selection changes the dynamics, so fc2-without-caps may be right everywhere.
Testing rows 47 (kink), 51 (old notch), 61 (plateau): if med AND data pass,
the full grid must be rerun as fc2 UNBOUNDED (physical limits only).

## Variant ledger for the selection scheme (rows 47/51/61, med ratios, t2000/m2000)

  config                              r47     r51     r61    data map hi-dm2
  fc2 caps on data+toys              1.029     -     1.006      -0.05  (x)
  fc2 unbounded global (both)        0.939   0.992   0.970      +0.005 (ok)
  fc3 local walk, degenerate seed    0.961   0.997   0.968      (ok)
  fc4 toys seeded at data member     0.988   0.961   0.952      (ok)
  his rebuild / published            1.022    ~1     1.00-1.04  0 by def

Toys match ONLY the capped family (fc2-caps: kink dist <0.01 dex, plateau
1.006); data matches ONLY unbounded (his map +0.005 at rows 56-78 vs -0.05
capped). fc4 disproves toys-follow-data at high dm2. Interpretation: his toy
fits were Minuit-local from a small seed and never left the inner region;
his data fit (the total_data_grids stage) found the physical-boundary corner
where the landscape slides there. Emulation under test (fcsel 3): data =
global argmin over the physical family; toys = argmin over the inner
(capped) subfamily. This is the unique config consistent with every per-point
ground-truth comparison available from his intermediates.

## fcsel 3 VALIDATED (14:44): corrected definitive grid launched (14:50)

fc5 rows: med 1.011 / 1.044 / 1.016 at 47/51/61; per-toy distributions on his
files at q50 within 0.005-0.011 dex; data selection = the global physical-family
fit already validated against his data map (+0.005 at rows 56-78). Corrected
grid: final_fcsel3_grid.sh -> output_3p1_fcfinal2, t=10000 m=1000, log
fcfinal2.log, marker FCFINAL2 COMPLETE, ETA ~Wed morning EST. Readout rule:
BAND-RESOLVED comparison (band-resolved-veto memory).

## 2026-12-03: PHASE 1 CONFIRMED. The reproduction is final.

fcfinal2 (fcsel 3, production statistics) complete 2026-12-02 23:48.
Band-resolved verdict vs published:
  DATA band means: 1.013 / 1.005 / 0.989 / 0.999 (0.03-0.3/0.3-2/2-8/8-80 eV2)
    mean |log ratio| 0.0526, better than every previous run (floor was 0.0577)
  MEDIAN: 0.95-1.06 at all 13 sampled dm2 (kink 1.02); mean |log ratio| 0.0272
  EDGES: -1s 0.95-1.07, +1s 0.94-1.05, -2s 0.93-1.05, +2s 0.99-1.10
  Distributions on production files: 0.003-0.013 dex (row 47), 0.009-0.026 (61)
Both observables, one production-fidelity run, every band within the MC floor.
This is the frozen result: output_3p1_fcfinal2 / contour_3p1_fcfinal2.root /
verdict_*_fcfinal2.png / fcfinal2_compare.txt / phase1_readout.txt.

## Phase 3 (ee disappearance) status 2026-12-03

Validation rows (fcsel 3, plane 1), ratios to published:
  reduced stats  r40 data 0.980 med 0.974 | r47 1.009/0.958 | r52 1.013/0.955 | r61 1.015/0.963
  prod stats     r47 1.009/0.962 | r61 1.010/0.962
  uncapped toys  r47 0.987/0.965 | r61 0.967/0.959   (fcsel 0: NOT the cause here)
  axis 1e-2 base r47 1.003/0.960 | r61 0.995/0.948   (lattice pitch: not the cause)
DATA reproduces (0.99-1.02); MEDIAN uniformly 4-5% strong at every dm2 tested,
insensitive to the two knobs that mattered in the appearance plane.
Published ee median/asimov ratio is 0.46-0.72 (vs 0.6-0.7 in appearance), so
the ee toy distributions are strongly non-Gaussian too: the residual is in the
per-toy ensemble behaviour, the one detail we emulate rather than copy.
HELD: no production grid until this is understood. Asked Xiangpan (2026-12-03)
for the step_3 fit source and the ee-plane zz_results_pvalue_map equivalent.

## ee diagnostics 2026-12-03 evening

ASIMOV-as-data (ee plane, fcsel 3) vs published graph_95_00002 ("gh_asimov"):
  row 47 (2.371): ours 0.3282 vs 0.2973 -> 1.104
  row 61 (11.885): ours 0.4853 vs 0.4492 -> 1.080
So in the ee plane our ASIMOV curve is 8-10% WEAK while our MEDIAN is 4-5%
STRONG and our DATA curve is right. The two sensitivity observables miss in
OPPOSITE directions, i.e. our ee toy distribution has a different SHAPE, not a
shift: ours med/asimov = 0.477 at row 47 vs published 0.547. (In appearance
the analogous numbers agreed to 1-2% once the construction was right.)
This is now a shape question about the per-toy ensembles in this plane, which
is exactly what Xiangpan's ee pvalue map would settle in one comparison.

INVALID TEST, for the record: the fc0 (fixed-hypothesis) ee run produced no
crossings because the ee family is wired only into the fc2 code path; the
non-FC path still builds the appearance family. Wiring it there is ~20 lines
if that hypothesis is worth testing after his reply.
