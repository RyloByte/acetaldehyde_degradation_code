# Downstream methods

## Filtering and composition

For the environmental and incubation subsets separately, retain an ASV if its
relative abundance exceeds 0.05% in at least three samples or reaches 0.5% in
one sample. Then restrict to assigned Bacteria, excluding taxonomic strings
containing chloroplast, mitochondria or plastid. Bacterial cyanobacterial
assignments remain. There is no rarefaction or additional sequencing-depth
cutoff. The resulting matrices contain 888 environmental and 150 incubation
ASVs. Family counts are summed before normalization or transformation; missing
families remain distinct by their complete parent lineage.

## Community comparisons

Observed richness, Shannon diversity and Faith's PD are compared by
Kruskal–Wallis tests and pairwise Wilcoxon tests, with BH correction within each
metric/group comparison family. Bray–Curtis distances on counts drive classical
MDS and one-factor PERMANOVA; proportions provide a depth sensitivity analysis.
PERMANOVA and dispersion tests use 999 permutations. These repeated field
observations do not establish independent experimental effects. MDS ellipses
are descriptive 80% t data ellipses, not significance tests.

## Incubation trajectories

WT is the unamended source baseline; T1, T2 and T3 represent days 1, 2 and 5
from one bottle. CLR uses natural logs after adding half the globally smallest
positive count. A change divided by ln(2) is relative to the changing geometric
mean, not a relative-abundance fold change. Sustained requires nondecreasing
T1–T3 changes and a final change of at least 1. Bloom reaches 1 at a post-baseline
point but fails Sustained. There is no p-value gating of trajectory classes.
Pseudocount sensitivity uses half, one and twice the main pseudocount.

An exploratory limma intercept/time-step model (0–3), using 156 ASVs before
bacterial restriction, selects 16 trajectories for display. It has two residual
degrees of freedom; `eBayes(trend=TRUE, robust=TRUE)` is followed by one-sided
positive-slope p-values and BH correction. This selection is not evidence of a
replicated acetaldehyde treatment effect. Fourteen selected ASVs meet the
environmental abundance rule.

## Uptake associations

Join by numeric Sample_Num; verify unique SampleID, site and collection/rate
dates. Eligibility requires nonmissing `Acet_Deg`, yielding 62 field samples.
Environmental CLR adds half the globally smallest positive relative abundance
before natural-log centering. The 62-sample CLR matrix is held fixed across
adjustment models. Spearman statistics use average-tie ranks and 50,000
two-sided label permutations; p=(1+extreme)/(1+permutations).

The four nuisance formulas are:

1. Site + temperature + salinity, 61 complete observations (primary).
2. Site + temperature, all 62 observations.
3. Site + temperature, the same 61 complete observations.
4. Site + season + temperature + salinity, 61 complete observations.

Ranked CLR and ranked uptake are separately residualized on these designs;
their residual Pearson correlation is the adjusted association. Continuous
covariates enter in measured units. Exhaustive independent within-site circular
residual shifts include identity (8,160 combinations for 61 samples; 8,500 for
62), with shifted residuals projected off the nuisance design again. Circular
stationarity and visit-order assumptions make this a temporal sensitivity
analysis, not an exact experimental randomization test.

Pointwise intervals use 2,000 circular three-visit block-bootstrap draws within
site, reranking and refitting each draw. Rank-deficient draws are omitted. BH is
applied separately across 888 ASVs and 14 candidates within each model. Models
are not pooled to select significant results. Conventional partial-correlation
t-test p-values are reference quantities. Seeds are 555.

## Functional prediction

PICRUSt2 2.6.2 uses the 888 bacterial ASVs, EPA-NG placement, bundled references,
`--stratified --per_sequence_contrib --max_nsti 2 --min_align 0.8`, four processes
and remaining inference defaults. The optional rebuild selects `--in_traits EC
--no_pathways` to generate the EC outputs used in this publication. Table S2's displayed ASV list and four enzyme IDs are
explicit in `config.json`. Missing predictions remain missing. Sample-level EC
predictions are verified by multiplying copy-number predictions by counts
normalized to predicted 16S copy number and rounded to two decimals. Functional
predictions do not demonstrate acetaldehyde-specific metabolism.
