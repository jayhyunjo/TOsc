# Phase 5 prep: audit of every transformation from raw ntuples to TOsc inputs

Evidence tiers: [A] = script/config that demonstrably produced the certified
files; [B] = script present and self-describing, production execution not yet
proven; [C] = inference or recollection, needs confirmation.

## The corrected chain

  raw wcpselection checkout ntuples (gpvm; wcpselection/T_eval, T_BDTvars, ...)
    |
    | 1. [B] NuMI flux CV patch: wcp-uboone-bdt/scripts/patch_numiflux/
    |        patch_ntuples.C(.sh): weight_spline *= (Enu,L) FLUGG->G4-PPFX ratio,
    |        g3Chase volume filter, fullosc species swap. NuMI files only.
    |        MISSING EXTERNAL: ratios_g4_10_4_ppfx_le_g3Chase_standardbin_set1.root
    |        (N. Nayak, hardcoded /home/nitish path).
    | 2. [B] same for universe weights: patch_ntuples_univs.C.
    v
  LEEana/TLee stage (wcp-uboone-bdt apps), configured by
  configurations/bnb_numi_3plus1/*.TOscInput:
    | 3. convert_checkout_hist -> checkout_*.root (tree T = POT + per-channel
    |        TH1F spectra) [A: these files ARE in the certified set]
    | 4. processed_checkout_rootfiles/<sample>/<knob>.root universes
    |        (per xf_input.txt.TOscInput)
    | 5. [B] beamline-geometry injection: extractNuMIGeometryWeights.C (script)
    |        or apps/applyNuMIGeomtryWeights.cxx (same code, compiled app):
    |        writes replacement nucleoninexsec_FluxUnisim.root for NuMI samples
    |        from NuMI_Geometry_Weights_Histograms.root (in repo).
    | 6. merge_xf -> hist_rootfiles/XsFlux/cov_1..17  [A: config present]
    | 7. det chain (det_cov_matrix/merge_det) -> hist_rootfiles/DetVar/cov_*
    |        [A] det_input/det_file_ch .TOscInput: detvar samples are
    |        run1 + run3/run3b ONLY (no run2); the LYDown run3 and run3b
    |        samples are the "_disabled" variants from DisabledDetVarSyst
    |        (/data2/renney/DisabledDetVarSyst on the processing machine;
    |        Jay's copy: uboonegpvm:/pnfs/uboone/scratch/users/jjo/to/shanshan/
    |        DisabledDetVarSyst). Some run1 "_disabled" entries as well (4).
    | 8. merge_hist -> merge.root (CV + dirt + data spectra); 0.log (MC stat)
    | 9. [A] eventlist files roofile_obj_{BNB,NuMI}_*_{intrinsic,nu_overlay,
    |        appnue}.root (24 files; Etrue, baseline, weights per event, read
    |        by TOsc::Set_oscillation_base). Producer: a HACKED
    |        convert_checkout_hist.cxx (Jay's procedure, instructed to a
    |        student; hacked sources preserved at
    |        uboonegpvm:/pnfs/uboone/scratch/users/jjo/to/shanshan/
    |        convert_checkout_hist.cxx.TOscEventList.{BNB,NuMI}, differing
    |        only in output filename). Procedure per sample:
    |          a) strip cv_input.txt to the ONE sample being converted;
    |          b) swap in the hacked convert_checkout_hist.cxx
    |             (comment blocks per the .TOscEventList variant), recompile;
    |          c) run convert_hist; a segfault AT THE END is expected and
    |             harmless provided the "Finish:..." line printed;
    |          d) repeat for all 24 sample/run/horn combinations
    |             (BNB runs 1-3 x {intrinsic, appnue, nu_overlay};
    |              NuMI {r1 FHC,RHC; r2 FHC,RHC; r3 RHC} x same three).
    |        The stock apps/convert_checkout_hist.cxx does NOT contain the
    |        eventlist code (verified: no roofile_obj reference locally).
    v
  post-processing edits inside the input directory:
    | 10. [A] XsFlux_edit/read_obj.cc: zero BNB-NuMI flux cross-cov; NuMI block
    |         keeps slots 3+6 only; slots 14-17 untouched.
    | 11. [A] DetVar_edit/read_obj.cc: drop WMdEdx (slot 5); copy overlay
    |         det-cov into appearance-signal blocks (+cross terms).
    v
  certified TOsc input set (= Xiangpan production, verified)

## What Phase 5 cannot do yet (the ask-list)

  a. RESOLVED for the processing level Phase 5 actually starts from: the
     per-sample processed-checkout trees are all on persistent storage at
     uboonegpvm:/pnfs/uboone/persistent/users/jjo/processed_chekcout_rootfiles/
       bnb/run{1,2,3}/{cv,data,systs}  (runs 4+ exist for future analyses;
         1742 files under bnb/)
       numi_patched/run{1,2,3}/{cv,systs} + numi_latest (post-Nature native)
       numi/ (pre-patch systs used fractionally), numi_before_flux_patch/
     Raw wcpselection ntuples one level further up are only needed if the
     checkout/convert stage itself were to be redone; out of Phase 5 scope.
  b. (dropped) Nitish's PPFX ratio file is only needed to RECREATE
     numi_patched from the pre-patch files; the patched products are
     preserved on persistent storage with documented provenance, so Phase 5
     starts from numi_patched directly. Footnote only.
  c. RESOLVED: the production NuMI processed-checkout tree is
     uboonegpvm:/pnfs/uboone/persistent/users/jjo/processed_chekcout_rootfiles/
     numi_patched/ (note the 'chekcout' typo in the path), runs 1-3 with
     cv/ (8 files per run: nu, intrinsic_nue, fullosc, dirt x horn modes)
     and systs/ (per-sample flux-knob universes). Its README.txt documents
     the patch exactly as reconstructed here (weight_cv*weight_spline applies
     the patch; weight_spline_old reverts; flux syst universes overwritten;
     non-flux systs usable fractionally from ../numi/; DetVar bootstrapped on
     its own CV; patching zeroes ~30% of overlay events via the geometry
     shielding fix). The file NAMES match the certified TOsc inputs exactly.
     PERSISTENT storage, not scratch: no purge risk.
     NOTE on numi_latest/ (history per Jay): when the NuMI flux issue was
     found, the fix for the Nature result was the REWEIGHTING hack applied to
     the existing files -> numi_patched, which is what the publication used.
     AFTER the publication the Geant4 model itself was updated and the
     samples were REGENERATED natively -> numi_latest
     (checkout_prodgenie_numi_newflux_*, extended to runs 4-5, with data).
     The two sets implement the same flux model by different routes
     (reweighted old events vs newly simulated events) and are therefore
     expected to give the same physics within MC statistics: a checkable
     claim (compare per-channel CV spectra patched vs latest), and a natural
     validation item once the Phase 5 chain runs. File-level they are
     disjoint, and numi_latest currently contains NO fullosc and NO dirt
     samples (verified: zero matches), so the 3+1 chain cannot run from it
     alone. For REPRODUCING the Nature result, numi_patched is the source.
     BNB and pre-patch NuMI trees are alongside: bnb/, numi/,
     numi_before_flux_patch/.
  d. det_input/ detvar WCPcheckout files incl. the DisabledDetVarSyst set
     (Jay already has the disabled ones on gpvm scratch).
  e. RESOLVED (step 9): copy the two hacked convert_checkout_hist.cxx
     variants off gpvm scratch. URGENT: /pnfs/uboone/scratch is subject to
     periodic purging; both these files AND the DisabledDetVarSyst copy in
     the same directory should be moved to permanent storage promptly.
  f. TLee/wcp-uboone-bdt commit used for production; local checkout's vintage
     to be compared (local repo has the apps, including applyNuMIGeomtryWeights).

## Resolution of the LY-vs-WMdEdx question (Phase 4 item)

Both recollections are correct and refer to DIFFERENT things:
  - WMdEdx: the detector variation EXCLUDED from the covariance sum
    (DetVar_edit/read_obj.cc skips slot 5; no cov_WMdEdx.root in the set).
  - LYDown run3/run3b: detvar SAMPLES replaced by "_disabled" processing
    variants (det_file_ch.txt.TOscInput points into DisabledDetVarSyst).

## Rescue status (2026-12-02)

SECURED locally in /home/jjo/Work/MicroBooNE/gpvm_rescue/ :
  - both eventlist-producer hacks (also committed to this repo)
  - 7 of 8 DisabledDetVarSyst files (3.5 GB)
  - configuration_check_20261116: production cv/cov/file_ch configs plus FULL
    TARBALLS of LEEana and wcp-uboone-bdt WITH .git histories (the TLee
    vintage question is answerable offline from these)
  - shanshan_merge.root

RESOLVED (2026-12-02): the dCache copy of WCPcheckout_prodgenie_numi_
nu_overlay_WCP_DetVar_LYAttenuation_run1_disabled.root was CORRUPT FROM
UPLOAD: dCache size 3,987,759,104 vs the true 4,036,977,800, with reads
hanging at ~210 MB even on the gpvm. The original (xqian:/data2/renney/
DisabledDetVarSyst, Jun 2023) was pulled over the BNL LAN; the recovered
file opens cleanly in ROOT with the full detvar structure (paired *_cv /
*_det trees under wcpselection). ALL 8 DisabledDetVarSyst files are now
secured locally. FOLLOW-UP for Jay: replace or delete the corrupt dCache
copy on scratch so nobody else trips on it (good copies now exist on xqian
and aswork).

## MC-stat discrepancy (Shanshan, 2026-12-03): CONFIRMED and explained

Shanshan regenerated the TLee stage and found the NuMI MC-stat component
inconsistent with Nature's, and an INTERNAL inconsistency in Nature's own set
(0.log column 3 should equal the merge.root CV but does not in some bins).
Verified locally on the certified set: 71 bins disagree >1%, ALL in the seven
NuMI channels, ZERO in BNB (BNB channel totals match to 1e-5). Per-channel
0.log/merge ratios: nueFC 1.011, nuePC 1.028, numuFC 0.983, numuPC 0.980,
CCpi0FC 0.998, CCpi0PC 0.995, NCpi0 0.959; per-bin spread 0.86-1.09,
non-uniform in energy: the fingerprint of the (Enu, baseline)-dependent NuMI
flux patch. CONCLUSION: when the flux patch regenerated merge.root's NuMI CV,
0.log (MC-stat) was NEVER regenerated: Nature's 0.log carries the PRE-PATCH
NuMI statistics. Not an adjustment by Jay; a production vintage artifact.
Impact on results: tiny (MC-stat is a small diagonal addition to the
covariance); the published curves were produced WITH this 0.log, so an exact
reproduction keeps it as-is.
Phase 5 verification consequence: a regenerated 0.log (as Shanshan did) will
legitimately differ from Nature's in the NuMI block: the correct comparison
is against a PRE-patch 0.log, or acceptance of the difference with this
explanation. Confirmatory test attempted 2026-12-03 with BNBNuMI_TOsc_input2/merge.root:
INCONCLUSIVE: input2's merge is NOT the pre-patch sibling (it differs from
the confirmed merge by up to 99% in some bins: a different production lineage),
and 0.log matches neither vintage bin-by-bin. The patch-shaped ratio pattern
remains the leading explanation but is UNCONFIRMED. Proper test, queued for
Phase 5 execution: regenerate the CV with TLee from the
numi_before_flux_patch checkout tree and compare to 0.log column 3.

## Production snapshot unpacked (2026-12-03): the hack record is complete

The rescued tarballs contain the production worktrees WITH their uncommitted
modifications: LEEana main@a401506 + 77 modified files, wcp-uboone-bdt
main@f30d566 + 16 modified files (merge_hist, xf_cov_matrix, det_cov_matrix,
read_TLee_v20, TLee.cxx, Configure_Lee.h, cuts.h, mcm_2.h,
extractNuMIGeometryWeights.C, convert_checkout_hist.cxx: the latter carries
the eventlist machinery commented out, matching our rescued variants).
Full diffs archived in-repo: ToAll_basic_nospeedup/prod_diffs/. Phase 5
recipe is therefore exact: checkout the two commits, apply the two diffs,
run the documented stages.
