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
    | 9. [C] eventlist files roofile_obj_{BNB,NuMI}_*_{intrinsic,nu_overlay,
    |        appnue}.root (Etrue, baseline, weights per event, read by
    |        TOsc::Set_oscillation_base). Producer NOT FOUND in local repos
    |        (only the reader in TOsc.cxx). ASK XIANGPAN which app wrote them.
    v
  post-processing edits inside the input directory:
    | 10. [A] XsFlux_edit/read_obj.cc: zero BNB-NuMI flux cross-cov; NuMI block
    |         keeps slots 3+6 only; slots 14-17 untouched.
    | 11. [A] DetVar_edit/read_obj.cc: drop WMdEdx (slot 5); copy overlay
    |         det-cov into appearance-signal blocks (+cross terms).
    v
  certified TOsc input set (= Xiangpan production, verified)

## What Phase 5 cannot do yet (the ask-list)

  a. Raw wcpselection checkout ntuples for all samples (gpvm paths / SAM defs).
  b. Nitish's PPFX ratio file (step 1-2) or its gpvm location.
  c. processed_checkout_rootfiles tree for the production (or regenerate via 4).
  d. det_input/ detvar WCPcheckout files incl. the DisabledDetVarSyst set
     (Jay already has the disabled ones on gpvm scratch).
  e. The roofile_obj_* eventlist producer (step 9): the one true unknown.
  f. TLee/wcp-uboone-bdt commit used for production; local checkout's vintage
     to be compared (local repo has the apps, including applyNuMIGeomtryWeights).

## Resolution of the LY-vs-WMdEdx question (Phase 4 item)

Both recollections are correct and refer to DIFFERENT things:
  - WMdEdx: the detector variation EXCLUDED from the covariance sum
    (DetVar_edit/read_obj.cc skips slot 5; no cov_WMdEdx.root in the set).
  - LYDown run3/run3b: detvar SAMPLES replaced by "_disabled" processing
    variants (det_file_ch.txt.TOscInput points into DisabledDetVarSyst).
