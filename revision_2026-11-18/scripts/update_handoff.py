from pathlib import Path
import csv,json,shutil
D=Path('revision_2026-11-18');B=Path('revision_2026-11-16')
with (B/'reviewer_action_checklist.tsv').open() as f:rs=list(csv.DictReader(f,delimiter='\t'))
responses=json.loads((D/'audit/microbial_responses.json').read_text())
for r in rs:
 idx=r['source_response_paragraph']
 if idx in responses and not r['reviewer_identifier'].startswith('Shared:'):r['result']=responses[idx]
 if 'Sample-level temperature/salinity' in r['remaining_input'] or r['reviewer_identifier']=='Shared: temperature-specific adjustment':
  r['status']='resolved';r['remaining_input']='One salinity value (WA5927/sample 33) is unavailable due to probe failure; complete-case and all-62 temperature-only analyses document this without imputation.'
  r['code']='scripts/import_ancillary.py; scripts/covariate_diagnostics.R; scripts/adjust_temperature_salinity.R'
  r['analysis_output']='outputs/Table_S5_matched_samples_with_ancillary.tsv; outputs/Table_S6_environmental_associations.tsv; outputs/Table_S7_adjustment_model_summary.tsv'
  r['manuscript_location']='Methods 2.5; Results 3.4; Discussion 4.3; Conclusions; Figures S3/S5; Tables S5–S7'
  if r['reviewer_identifier'].startswith('Shared:'):r['result']='Measured temperature/salinity adjustment completed: 61 complete cases, plus temperature-only models on 62 and 61 and a season-extended sensitivity. No positive BH-significant association in any model.'
with (D/'reviewer_action_checklist.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rs[0].keys(),delimiter='\t');w.writeheader();w.writerows(rs)
# Preserve the earlier parameter record under an explicit reference name.
shutil.copy2(B/'outputs/analysis_parameters.json',D/'outputs/analysis_parameters_site_season_reference.json')
with (D/'outputs/Table_S7_adjustment_model_summary.tsv').open() as f:models=list(csv.DictReader(f,delimiter='\t'))
j={'revision_date':'2026-11-18','primary_nuisance_formula':'rank(kacet) ~ Site + Temperature_C + Salinity; rank(CLR_ASV) ~ Site + Temperature_C + Salinity','covariate_scale':'temperature and salinity in measured units, linear effects on ranks','observations':61,'available_uptake_temperature_samples':62,'missing_salinity_sample':'WA5927 / Sample_Num 33','missing_reason':'salinity probe died','imputation':False,'environmental_full_test_count':888,'historical_candidate_subset_count':14,'environmental_CLR_pseudocount_proportion':2.1299345258126764e-6,'CLR_reference':'fixed 62-sample matrix, 888 bacterial ASVs','seed':555,'nuisance_design_rank':5,'full_model_residual_df':55,'cyclic_shift_combinations':8160,'bootstrap_replicates':2000,'bootstrap_valid_replicates':2000,'bootstrap_block_length_visits':3,'unadjusted_permutations':50000,'temperature_included':True,'salinity_included':True,'models':models}
(D/'outputs/analysis_parameters.json').write_text(json.dumps(j,indent=2)+'\n')
for name in ['covariate_redundancy','temporal_diagnostics']:shutil.copy2(B/f'outputs/{name}.tsv',D/f'outputs/{name}_site_season_reference.tsv')
shutil.copy2(D/'outputs/temporal_diagnostics_primary.tsv',D/'outputs/temporal_diagnostics.tsv')
with (D/'outputs/temperature_salinity_covariate_diagnostics.tsv').open() as f:cov=list(csv.DictReader(f,delimiter='\t'))
with (D/'outputs/covariate_redundancy.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=cov[0].keys(),delimiter='\t');w.writeheader();w.writerows([r for r in cov if r['model']=='site_temperature_salinity'])
old=(B/'handoff.txt').read_text();remaining=old[old.index('Items for Warren / coauthors'):old.index('Reproduction')]
remaining=remaining.replace('1. Supply per-sample temperature and salinity, keyed to Sample_Num or SampleID with date and units. Manuscript Tables 1/2/S1 contain grouped summaries and cannot support adjustment. Check', '1. Temperature/salinity adjustment is now complete. One salinity measurement is documented as unavailable because the probe failed; no replacement is required to reproduce the completed analysis. Still check')
remaining=remaining.replace('Sample-level temperature results may require another revision. ', '')
text='''MICROBIAL REVISION UPDATE — 18 November 2026

The supplied salinity_temp_data.xlsx has been incorporated. All 62 sample IDs, numbers, dates and sites match the uptake/sequencing data. Temperature is complete; salinity is missing only for WA5927/sample 33 (27 December 2021, Site 1), annotated “salinity probe died.” No value was imputed. Original v2 Word files and the complete 16-Nov revision are unchanged. New review copies are in documents/, with before/after text in audit/edit_ledger.txt and JSON.

New result
The primary model adjusts ranked uptake and ranked bacterial CLR for site, measured temperature and salinity in 61 complete cases. Covariates enter as linear measured-unit terms. Nuisance rank is 5, ASV-model residual df 55; VIFs 1.03–2.26. It enumerates 8,160 within-site cyclic residual-shift combinations and uses 2,000 three-visit block-bootstrap resamples. All primary draws are valid. BH corrections are separate for all 888 ASVs and 14 historical incubation candidates.

The four unadjusted positives remain sq3, sq13, sq38 and sq61 in both the 62-sample screen and 61 complete cases. No positive ASV association passes BH correction in any of four adjustment models: primary site+temperature+salinity (61), site+temperature (62), site+temperature on the same 61 rows, and site+season+temperature+salinity (61). The larger season model has temperature VIF 4.46, rank 8 and 52 residual df, with 1,993 valid bootstrap draws. Models were specified for confounding and sensitivity, not to retain significance.

PeM15 sq11: primary adjusted rank correlation −0.120; 95% block-bootstrap interval −0.327 to 0.159; candidate-family BH-adjusted cyclic p=0.526. Its positive unadjusted association is not corroborated by the adjustment. Some pointwise signals persist: 23 full-screen intervals are positive; sq38 has adjusted rho 0.319, interval 0.067–0.603, but full-screen BH p=0.515. Three candidates (sq193, sq99, sq30) have positive intervals but candidate-family BH p=0.174. Pointwise intervals are not equivalent to a multiplicity-adjusted finding. Failure to pass BH does not prove absence of biological use or complete explanation by the measured covariates.

Changed deliverables
Abstract, Methods, Results, Discussion, Conclusions, reviewer responses, Figures S3/S5, and supplementary methods now incorporate measured temperature/salinity. Table S5 with ancillary data, primary Table S6 and new Table S7 model comparisons accompany them. The prior site/season-only result remains as Table_S6_site_season_reference.tsv. Other bacterial filtering, diversity, incubation, family and PICRUSt results are unchanged from the verified 16-Nov revision; PICRUSt raw outputs are linked to that completed run rather than rerun.

The repeated-sampling sensitivity retains circular stationarity and irregular-visit limitations. It assumes linear covariate effects on the ranks and cannot establish causality or taxon-specific metabolism. These remain review copies, pending the separate provenance/laboratory/chemistry items below.

'''+remaining+'''Reproduction
Run scripts/run_revision.sh from the Clark workspace root. It imports and checks the Excel workbook, computes covariate diagnostics and four adjustment models, runs independent formula and reverse-shift validation, and rebuilds the Word review copies. It uses the previously verified bacterial count matrix and preserves the full original rerun in revision_2026-11-16. New code: import_ancillary.py, covariate_diagnostics.R, adjust_temperature_salinity.R, validate_temperature_salinity.R and update_temperature_documents.py. New logs and source hash are in audit/. Software/session details are in outputs/temperature_salinity_sessionInfo.txt.
'''
(D/'handoff.txt').write_text(text)
p=D/'outputs/TABLE_GUIDE.txt';text=(B/'outputs/TABLE_GUIDE.txt').read_text();start=text.index('Table_S5_matched_samples.tsv:');end=text.index('Other outputs:',start)
text=text[:start]+'''Table_S5_matched_samples_with_ancillary.tsv: all 62 uptake/sequencing observations plus supplied measured Temperature_C, Salinity, Salinity_units and source_or_notes. All IDs/dates/sites are verified. One salinity value (WA5927/sample 33) is NA due to probe failure. The older Table_S5_matched_samples.tsv is retained as the original join reference; use the *_with_ancillary.tsv file for the updated supplementary Table S5. ancillary_verified.tsv is the direct checked workbook extraction.

Table_S6_environmental_associations.tsv: PRIMARY site+measured-temperature+salinity model, 61 complete samples, all 888 bacterial ASVs. rho_unadjusted/p_perm/BH_unadjusted refer to these same 61 rows; p_perm uses 50,000 permutations. partial_rho correlates residual ranks after linear adjustment for site and measured-unit temperature/salinity. p_cyclic/BH_cyclic use 8,160 independent within-site cyclic residual shifts and full-screen BH. block_CI_low/high use 2,000 valid within-site three-visit bootstrap draws and are pointwise. Candidate BH columns use only the 14 flagged historical candidates. partial_t_p/BH_partial_t are iid-reference quantities. Table_S6_site_season_reference.tsv preserves the previous 62-sample site/season-only analysis; it is not the primary analysis for this revision.

Table_S7_adjustment_model_summary.tsv: sample sizes, formulas, rank, residual df, cyclic counts, valid bootstrap counts, VIFs and numbers of BH-significant associations for each of four prespecified models. Table_S7_adjustment_model_comparison.tsv contains all 888 ASVs for each model; model=primary is the joint adjustment, temperature_all62 uses site+temperature on all 62, temperature_same61 uses site+temperature on the primary model's rows, and season_extended adds season to the joint model. BH correction is separate within each model and full/candidate family, not pooled across models; the sensitivities are not competing opportunities to choose significance. The all-62 unadjusted screen retains the previous verified values. The CLR reference and pseudocount are fixed across models. Raw-scale continuous covariates are resampled with their observations; only uptake and CLR are reranked in each bootstrap draw. The season model has 1,993 full-rank draws; the other models have 2,000.

temperature_salinity_covariate_diagnostics.tsv: redundancy checks made before testing ASV associations. design_*.tsv contains the actual nuisance matrices; temporal_diagnostics_*.tsv contains site-wise visit gaps and residual lag-one correlations. analysis_parameters.json records the new primary model; *_site_season_reference files preserve the prior revision. temperature_salinity_analysis.rds stores the fixed CLR matrix, metadata, model specifications and results.

'''+text[end:]
p.write_text(text)
print('Updated reviewer status, handoff, analysis parameters and output guide.')
