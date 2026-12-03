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

THE NuMI FLUX TREATMENT: three upstream operations plus one covariance edit,
all pinned to preserved scripts (wcp-uboone-bdt/scripts/ unless noted):

  (i)  Flux CV patch, the origin of the "numifluxpatched" vintage:
       patch_numiflux/patch_ntuples.C rewrites weight_spline in every NuMI
       checkout file: multiplies (Enu, baseline)-binned species-dependent
       ratios migrating the flux model from FLUGG/g3Chase to G4-10.4 PPFX
       (ratios_g4_10_4_ppfx_le_g3Chase_standardbin_set1.root; N. Nayak's flux
       studies), swaps nue<->numu ratios for the fullosc sample, zeroes events
       failing the g3Chase decay-volume filter, keeps weight_spline_old.
  (ii) PPFX universes: patch_numiflux/patch_ntuples_univs.C applies the same
       migration to the universe weights -> the NuMI content of slot 3.
  (iii) Beamline geometry: extractNuMIGeometryWeights.C +
       NuMI_Geometry_Weights_Histograms.root (both in the repo;
       github.com/BNLIF/wcp-uboone-bdt/blob/main/scripts/) generates
       beamline-variation universes and writes a REPLACEMENT
       nucleoninexsec_FluxUnisim.root per NuMI processed-checkout sample
       -> the NuMI content of slot 6.
  (iv) Covariance edit (XsFlux_edit/read_obj.cc, preserved in the input dir),
       for flux slots 1-13:
       a) BNB x NuMI cross-covariance zeroed (fluxes uncorrelated);
       b) NuMI block: all slots zeroed EXCEPT 3 (PPFX) and 6 (beamline);
       c) slots 14-17 (Geant4 + UBGenieFluxSmallUni) pass through UNEDITED,
          fully correlated across beams.
The pre-patch covariance vintage kept only slot 3 for NuMI; the final fix
added slot 6. Using the unpatched files puts a 17% strip in the data
exclusion at 1.3-3.2 eV2 (measured during this reproduction).

CONFIDENCE NOTE on the slot-6 attribution: items (iii)-(iv b) rest on the
preserved scripts (the read_obj.cc that demonstrably produced the certified
covariance, and extractNuMIGeometryWeights.C whose header describes the
replacement workflow). What is NOT yet established by primary evidence is
that the extractNuMIGeometryWeights workflow was actually executed for the
final Nature production inputs, i.e. that the certified cov_6 NuMI block
contains beamline-geometry universes specifically. Jay's recollection of this
area is explicitly uncertain. CONFIRM WITH XIANGPAN before this document is
circulated: (1) what populated the NuMI block of cov_6, (2) whether
extractNuMIGeometryWeights.C + NuMI_Geometry_Weights_Histograms.root were
used, and for which runs/horn modes.

## 3. Detector-variation covariance (hist_rootfiles/DetVar_edit)

Ten standard variations; NINE used:
  LYDown, LYRayleigh, LYatt, Recomb2, SCE, WMThetaXZ, WMThetaYZ, WMX, WMYZ
DISABLED: cov_WMdEdx.root (slot 5 in DetVar_edit/read_obj.cc:
  "if(idx==5) continue;"), absent from both DetVar/ and DetVar_edit/.
  The disabled variation files live at
  uboonegpvm:/pnfs/uboone/scratch/users/jjo/to/shanshan/DisabledDetVarSyst
  [RESOLVED, see PHASE5_PREP.md: both recollections are true and refer to
  different stages. WMdEdx is the variation excluded from the covariance sum;
  LYDown run3/run3b detvar SAMPLES are the "_disabled" processing variants,
  per det_file_ch.txt.TOscInput pointing into DisabledDetVarSyst.]

THE OSCILLATION-SIGNAL HACK (DetVar_edit/read_obj.cc): no detector-variation
samples exist for the appearance-signal (numu2nue/fullosc) samples, so the
script copies the overlay-block fractional covariance into the signal blocks:
BNB signal block (rows 26*14..26*21-1) := BNB overlay block (0..26*7-1),
NuMI signal block := NuMI overlay block, including the corresponding
cross-blocks ("hack oscillation: use the intrinsic").

## 3b. Known internal inconsistency of the Nature input set (document this)

The MC-stat file 0.log carries the PRE-PATCH NuMI statistics: its column 3
disagrees with the merge.root CV in 71 bins, all in the seven NuMI channels
(BNB matches to 1e-5), with per-channel ratios 0.959-1.028 and per-bin spread
0.86-1.09 in the (Enu, baseline)-dependent shape of the NuMI flux patch.
History: the patch regenerated merge.root's NuMI CV; 0.log was never
regenerated. Quantified impact had production used a consistent post-patch
0.log: median NuMI per-bin total-variance shift 0.3%, 90th percentile 3%,
worst single bin 19% (9% on the error, an MC-stat-dominated low-population
bin); curve-level effect far below the published curves' own MC precision.
Consequences: (a) exact reproduction of the published curves requires using
this 0.log AS-IS (we do); (b) anyone REGENERATING inputs (TLee rerun) gets a
consistent post-patch 0.log and will see this difference: it is expected and
benign (first observed by Shanshan Zhai, 2026-12-03, confirmed here);
(c) future analyses reusing the set should regenerate 0.log.

## 4. Open items for the full document

- DetVar run coverage RESOLVED: run1 + run3/run3b only (det_input config);
  run2 is covered by the fractional covariances of run1/run3 applied to the
  full-run prediction (standard WC practice; state explicitly in final doc).
- The LY-vs-WMdEdx discrepancy above.
- POT normalisations: MC-sample POT extracted from the certified checkout
  files (ToAll_basic_nospeedup/pot_table.txt, 2026-12-03). Data/EXT POT and
  trigger counts still to tabulate from the LEEana pot files.
- Upstream provenance: which productions (uboonegpvm paths / SAM definitions)
  produced the checkout files; the processed_checkout_rootfiles universes
  referenced by xf_input.txt.TOscInput.
- TLee vintage RESOLVED from the rescued production tarballs
  (gpvm_rescue/configuration_check_20261116, snapshot 2026-11-16):
    LEEana          HEAD = main @ a4015069f422b6d1e81552beba12d707ea7425d6
    wcp-uboone-bdt  HEAD = main @ f30d5663519f154af5fcd17abfa23cbe02702315
  (full .git histories preserved inside the tarballs; note the snapshot is
  the configuration-check vintage Jay archived, i.e. the state used for the
  2026-11 verification: confirm with Xiangpan if the 2024 production commit
  must be distinguished from it).
