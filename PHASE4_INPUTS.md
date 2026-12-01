# Nature 3+1 result: input-file documentation (Phase 4 draft)

Working draft, assembled 2026-12-01 from the certified input set
(`BNBNuMI_TOsc_input_numifluxpatched_confirmed`, byte-identical to Xiangpan's
production inputs; covariance verified against the HEPData release at 1e-5).

## 0. Scope and the production chain

The TOsc inputs are themselves PRODUCTS of the TLee/LEEana package:

  checkout_*.root (per-event trees + systematic weights)   <- TLee INPUT: the
      |                                                        files this document
      |  TLee merge stage, configured by                        must list
      |  configurations/bnb_numi_3plus1/{cv,cov,xf,det,file}_*.TOscInput
      v
  merge.root + hist_rootfiles/XsFlux/cov_1..17 + DetVar/cov_* + eventlists
      |
      |  two post-processing edits (preserved as read_obj.cc in each dir):
      |  the NuMI flux hack (section 2) and the detvar hack (section 3)
      v
  the TOsc input set used for the Nature result

So the primary deliverable is the CHECKOUT FILE list (+ their provenance) and
the TLee configuration that turns them into TOsc inputs; the hacks are the
post-processing steps between TLee output and TOsc input.

## 1. Event samples (checkout_*.root, eventlist + spectra)

BNB (runs 1-3): data, EXT, nu_overlay, intrinsic_nue_overlay,
numu2nue_overlay (appearance signal), dirt_overlay.
NuMI (run1 FHC+RHC, run2 FHC+RHC, run3 RHC): data, EXT, nu_overlay,
intrinsic_nue_overlay, fullosc_overlay (appearance signal), dirt.
CV/dirt spectra from merge.root; MC-stat from 0.log.

## 2. Flux+Xs covariance (hist_rootfiles/XsFlux_edit, cov_1..17)

Slot -> knob (from configurations/bnb_numi_3plus1/xf_input.txt.TOscInput):
  1 expskin_FluxUnisim            8 nucleontotxsec_FluxUnisim
  2 horncurrent_FluxUnisim        9 piminus_SWCentralSplineVariation
  3 kminus_PrimaryHadronNorm     10 pioninexsec_FluxUnisim
  4 kplus_FeynmanScaling         11 pionqexsec_FluxUnisim
  5 kzero_SanfordWang            12 piontotxsec_FluxUnisim
  6 nucleoninexsec_FluxUnisim    13 piplus_SWCentralSplineVariation
  7 nucleonqexsec_FluxUnisim     14-16 Geant4 reinteractions (pi-,pi+,p)
                                 17 UBGenieFluxSmallUni

THE NuMI FLUX HACK (XsFlux_edit/read_obj.cc, preserved in the directory):
for flux slots (1-13):
  a) BNB x NuMI cross-covariance zeroed (fluxes treated as uncorrelated);
  b) in the NuMI block, ALL slots zeroed EXCEPT slot 3 and slot 6.
     Per the script comment: slot 3 carries the NuMI "PPFX-all" universes and
     slot 6 the NuMI beamline-geometry variations, which were stored under the
     nucleoninexsec_FluxUnisim slot name during processing (the "hack": NuMI
     systematics injected into BNB-named slots).  [TO CONFIRM with Xiangpan:
     slot-3 content = PPFX master weight for NuMI samples]
  c) slots 14-17 (Geant4 + Xs) pass through UNEDITED: fully correlated
     across beams (same interaction/detector physics).
The pre-patch vintage kept only slot 3 for NuMI; the "numifluxpatched" fix
added slot 6. This patch is REQUIRED: with the unpatched files the data
exclusion acquires a 17% strip at 1.3-3.2 eV2.

## 3. Detector-variation covariance (hist_rootfiles/DetVar_edit)

Ten standard variations; NINE used:
  LYDown, LYRayleigh, LYatt, Recomb2, SCE, WMThetaXZ, WMThetaYZ, WMX, WMYZ
DISABLED: cov_WMdEdx.root (slot 5 in DetVar_edit/read_obj.cc:
  "if(idx==5) continue;"), absent from both DetVar/ and DetVar_edit/.
  The disabled variation files live at
  uboonegpvm:/pnfs/uboone/scratch/users/jjo/to/shanshan/DisabledDetVarSyst
  [NOTE: recollection says "one of the LY systematics" was disabled; the
  preserved script says WMdEdx. All three LY files are present and used.
  Verify against the gpvm directory contents.]

THE OSCILLATION-SIGNAL HACK (DetVar_edit/read_obj.cc): no detector-variation
samples exist for the appearance-signal (numu2nue/fullosc) samples, so the
script copies the overlay-block fractional covariance into the signal blocks:
BNB signal block (rows 26*14..26*21-1) := BNB overlay block (0..26*7-1),
NuMI signal block := NuMI overlay block, including the corresponding
cross-blocks ("hack oscillation: use the intrinsic").

## 4. Open items for the full document

- Slot-3 NuMI content attribution (PPFX-all): one-line confirmation.
- DetVar run coverage: which runs' detvar samples feed the 9 covariances
  (recollection: run1+run3 only; how run2 is covered).
- The LY-vs-WMdEdx discrepancy above.
- POT normalisations per sample (pot files in LEEana; tabulate).
- Upstream provenance: which productions (uboonegpvm paths / SAM definitions)
  produced the checkout files; the processed_checkout_rootfiles universes
  referenced by xf_input.txt.TOscInput.
- The exact TLee version/commit used for the Nature merge stage.
