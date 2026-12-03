# Production worktree diffs (THE authoritative hack record)

Extracted 2026-12-03 from the production snapshot tarballs
(gpvm_rescue/configuration_check_20261116, archived 2026-11-16): both package
worktrees carry UNCOMMITTED modifications relative to their public commits:

  LEEana          main @ a401506  + 77 modified files -> LEEana_worktree.diff
  wcp-uboone-bdt  main @ f30d566  + 16 modified files -> wcp-uboone-bdt_worktree.diff

The wcp diff touches exactly the Phase 4/5 subject matter: the TLee stages
(merge_hist, xf_cov_matrix, det_cov_matrix, read_TLee_v20, TLee.cxx,
Configure_Lee.h, cuts.h, mcm_2.h), the beamline-weights script, and
convert_checkout_hist.cxx, which contains the TOsc eventlist machinery in
commented-out form (identical to eventlist_producer/ up to the comment
toggles). Phase 5 regeneration = these two commits + these two diffs.
