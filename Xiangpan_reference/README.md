# Xiangpan's production CLs machinery (received 2026-11-27)

The three out-of-TOsc production stages for the Nature CLs curves, plus one
intermediate: gen_list_grid.cc (80x60 job grid), read_01_cls.cxx (per-point
p-value counts per toydata), read_02_results.cxx (per-toydata CLs maps + ROOT
contours), read_ue_.cc (quantiles over 1002 per-toydata contours -> median,
bands, data curve), zz_results_pvalue_map.root (per-toydata maps/contours;
verified to rebuild every published curve).

NOT in the repo (GitHub 100 MB limit): zz_results_plines_total.root (108 MB,
the per-point p-value digests). Local copies: ToAll_basic_nospeedup working
dir and /home/jjo/Work/MicroBooNE/gpvm_rescue/.
