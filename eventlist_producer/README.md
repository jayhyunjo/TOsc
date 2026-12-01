# TOsc eventlist producer (roofile_obj_*.root)

The two files here are the hacked wcp-uboone-bdt/apps/convert_checkout_hist.cxx
variants that produce the TOsc eventlist files (rescued 2026-12-01 from
uboonegpvm:/pnfs/uboone/scratch/users/jjo/to/shanshan/, where they were at
purge risk). The hack is pure ADDITION to the stock converter: per-channel
TTrees (tree_<channel>_from_<source>_{FC,PC}) with branches e2e_pdg, e2e_Etrue,
e2e_Ereco, e2e_weight_xs, e2e_baseline, written to ./roofile_obj.root; data
samples skipped. BNB vs NuMI variants differ in ONE line (str_postfix "" vs
"_numi").

Usage (per sample, 24 times, per Jay's procedure): strip LEEana cv_input.txt
to the one sample; swap this file in as apps/convert_checkout_hist.cxx;
recompile; run convert_hist; a segfault AFTER the "Finish:..." line is
expected and harmless; rename ./roofile_obj.root to the target
roofile_obj_<BEAM>_<run>_<sample>.root.
