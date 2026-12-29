# Warptile `v0.6.0` Tier 0 Golden CI Fixtures

100% synthetic and public-format micro-fixtures (`< 10 KB` total, zero patient data) for fast
(`< 2 s`) PR CI verification of:
- `mini_ref.fa` & `mini_ref_par_masked.fa`: GA4GH `seqcol` Level-1 RFC-8785 digests and NCBI `chrY`
  PAR1/PAR2 N-masking warning vs. unmasked reference.
- `trio_multiomic.vcf`: synthetic trio (`FATHER`, `MOTHER`, `PROBAND`) with `FXN` rare damaging SNV
  and symbolic `<DEL>` SV.
- `tr_tralala_golden.vcf`: `TRGT`/`tralala`-format tandem-repeat calls (`FXN_GAA` carrier with cis
  `FORMAT/AM`, `FMR1_CGG` premutation, and benign `HTT_CAG` negative control).
- `icr_isodisomy.bedmethyl`: `modkit` `bedMethyl` `5mC` track at `SNURF/SNRPN-IC` (`chr15`
  germline ICR) exhibiting ~96% methylation (`|beta - 0.50| > 0.35 && |z| >= 3.0`).
- `vep_scores_golden.tsv`: `vep-rs`-format clinical score table for `FXN` and SV candidates.
