"""Present the study methods/results without manuscript revision history."""
from microbial_sections import rewrite_microbial

def publication_text(kind, text):
    if kind == 'Response':
        return text.replace('We state this explicitly in the Figure 9 caption and replace the rank plot with descriptive relative-abundance trajectories at reported days 0, 1, 2 and 5.', 'Figure 9 now shows descriptive relative-abundance trajectories at days 0, 1, 2 and 5.')
    if kind not in ('Main', 'Supplement'):
        return text
    s = text
    replacements = {
        'The revised bacterial analysis': 'The bacterial analysis',
        'the revised bacterial community': 'the bacterial community',
        'The revised 66-sample bacterial community': 'The 66-sample bacterial community',
        'The revised bacterial ASV screen': 'The bacterial ASV screen',
        'In the bacterial-only rerun,': 'In the bacterial community analysis,',
        'Revised bacterial alpha diversity': 'Bacterial alpha diversity',
        'historical incubation candidates': 'incubation candidates',
        'historical candidates': 'incubation candidates',
        'the original 62-sample bacterial screen': 'the unadjusted 62-sample bacterial screen',
        ' This replaces the inferential volcano plot.': '',
    }
    for old, new in replacements.items():
        s = s.replace(old, new)
    if kind == 'Main':
        if s.startswith('The exported ASV counts,'):
            s = s.replace('The exported ASV counts,', 'ASV counts,')
            s = s.replace('Relative abundances were then recalculated', 'Relative abundances were then calculated')
            s = s.split(' These records support a DADA2/IDTAXA workflow')[0]
            s += ' Processing settings are detailed in the Supporting Information. The connection between these read-processing records and the supplied ASV dataset could not be verified; upstream workflow attribution therefore remains uncertain.'
        if s.startswith('2.5 Statistical analyses.'):
            s = s.replace('the full rerun environment', 'the software environment').replace('Random seed 555 was used for the reruns.', 'Random seed 555 was used for the analyses.')
            s = s.replace('Historical limma trend outputs are retained in the audit but are not used as treatment-effect tests: the design fitted four observations to an intercept and time-step slope (0–3), leaving two residual degrees of freedom and no independent bottle-level treatment replication.', 'For descriptive visualization, 16 incubation ASVs were selected using an exploratory time-step model (Supporting Information). This selection does not establish treatment effects in the absence of independent bottle replication.')
            s = s.replace('limma 3.62.1 was used to audit the historical model, not to infer replicated incubation treatment effects.', 'limma 3.62.1 was used for exploratory selection of the displayed incubation ASVs.')
        if s.startswith('Among 888 bacterial ASVs'):
            s = s.split(' The previous mixed-target outputs')[0]
        if s.startswith('The retained bacterial incubation community'):
            s = s.replace(' These summaries exclude four organelle and two unassigned-domain ASVs from the original 156-ASV incubation set.', ' Four organelle and two unassigned-domain ASVs were excluded before calculating these summaries.')
        if s.startswith('The bacterial-only descriptive analysis'):
            s = s.replace('These trajectory classes differ from the historical selection of 16 ASVs by the exploratory limma time-step model. Figures 9 and 10 retain those 16 ASVs for comparison with the earlier draft, without significance scaling.', 'Figures 9 and 10 display a subset of 16 ASVs selected using an exploratory time-step model, with equal point sizes and line widths (Supporting Information).')
        if s.startswith('Fourteen of the 16 incubation candidates'):
            s = s.replace(' The historical code nevertheless preserved both through its incubation-candidate union rule, producing 16 candidate tests; the revised abundance-qualified screen contains 14.', ' Both ASVs were excluded from the environmental association tests.')
        if s.startswith('Figure 9.'):
            s = s.replace('the 16 historically selected incubation ASVs', 'the 16 incubation ASVs selected for display').replace('the author-reported elapsed days', 'elapsed days')
            s = s.replace(' This replaces the rank plot: in the former plot a smaller numerical rank meant a higher abundance position, and ranks were calculated only within the displayed subset.', '')
        if s.startswith('Figure 10.'):
            s = s.replace('the same historical candidate subset, recalculated after bacterial-target restriction', 'the same 16-ASV subset shown in Figure 9, calculated within the retained bacterial community')
        if s.startswith('Natural bacterial populations'):
            s = s.replace('The small ebb/flood association is sensitive to the corrected sample inclusion and cannot be interpreted independently of the other environmental gradients.', 'The small ebb/flood association cannot be interpreted independently of the other environmental gradients.')
        if s.startswith('PICRUSt2 annotations are predictions'):
            s = s.replace('Chloroplast sequences were retained in the historical analysis and prediction inputs, but have been excluded from the revised bacterial analyses.', 'Chloroplast sequences were excluded from the bacterial analyses and prediction inputs.')
        if s.startswith('The 16S V3–V4'):
            s = s.replace('Measured temperature and salinity are now included', 'Measured temperature and salinity are included')
    else:
        if s.startswith('Table S2.'):
            s = s.replace('from the completed bacterial-only rerun', 'in the bacterial analysis').replace('historical-candidate flags', 'incubation-candidate indicators')
        if s.startswith('Sequence processing and input provenance.'):
            s = ('Sequence processing. ASV counts, taxonomy, sample metadata and representative sequences were supplied in phyloseq.RData/client_ps, containing 42,025 ASVs across 81 samples. Aligning these components with the phylogenetic tree retained 41,666 ASVs across 81 samples before sample and abundance filtering. Read-processing records specify SSU pipeline 0.8.0 under Python 3.10.6 and R 4.1.3, with Cutadapt 4.0, mappy 2.24, Infernal/cmsearch 1.1.4, DADA2 1.22.0, VSEARCH 2.22.1 and IDTAXA (logged version 2.22.0) using SILVA SSU r138 (SILVA_SSU_r138_2019.RData; confidence threshold 50). Recorded settings were terminal-N trimming, maximum ambiguous bases 0, minimum read length 50 bases, quality cutoff 15, removal of 10 bases from each read’s 3′ end, paired filtering with pair-filter any, and removal of V3–V4 primers CCTACGGGNGGCWGCAG and GACTACHVGGGTATCTAATCC. DADA2 commands specify maxEE 12, forward/reverse truncation 0 (no fixed-length truncation), minimum merging overlap 10 bases and maximum mismatch 1. VSEARCH chimera removal used uchime3_denovo with abskew 16. The contaminant-reference contents and release are not established. The connection between these read-processing records and the supplied client_ps dataset could not be verified, so upstream workflow attribution remains uncertain. Supplied taxonomic assignments were used in the analyses. Alignment and masking logs identify SSU-ALIGN/SSU-MASK 0.1.1, the bacterial model, ssu-align-0p1.cm and ssu-align-0p1.mask, with masking parameters --pf 0.9999 --pt 0.9999. Tree construction used FastTree -nt -gtr. The available executable reports FastTree 2.1.11; its version at the time of tree construction is unverified.')
        if s.startswith('Downstream target filtering and diversity.'):
            s = s.replace('On the original retained count totals', 'Before bacterial-target restriction')
            s = s.replace(' The alpha script historically used >0.005 rather than ≥0.005; no threshold equality changes membership here.', '')
            s = s.replace(', matching the historical rooting convention', '')
            s = s.replace('Count-based Bray–Curtis (vegan::vegdist), classical MDS (stats::cmdscale), adonis2 and betadisper/permutest retain the historical core calculations; proportions provide a depth sensitivity.', 'Beta diversity was assessed using count-based Bray–Curtis dissimilarities (vegan::vegdist), classical MDS (stats::cmdscale), adonis2 and betadisper/permutest; proportions provide a depth sensitivity.')
        if s.startswith('Environmental matching and inference.'):
            start = s.index(' The rate table includes July–September')
            end = s.index(' For environmental CLR,')
            s = s[:start] + ' The environmental screen tests 888 abundance-qualified bacterial ASVs with reads in the matched samples and separately reports 14 incubation candidates passing the same abundance rule. Croceibacter sq235 had no environmental reads, and Flavobacteriaceae sq220 did not meet the environmental abundance threshold; both were excluded from these tests.' + s[end:]
            s = s.split(' The original 2,000-resample bootstrap')[0]
        if s.startswith('Incubation response.'):
            s = s.replace('The source document reports one bottle sampled', 'One bottle was sampled').replace('For the revised bacterial ASVs', 'For the retained bacterial ASVs')
            start = s.index(' The historical limma fit')
            end = s.index(' Bottle effects,')
            s = s[:start] + (' To select ASVs for descriptive display, an exploratory model fitted an intercept and a 0–3 time-step slope to CLR profiles for the 156 abundance-qualified incubation ASVs before bacterial-target restriction, with two residual degrees of freedom, limma::lmFit and eBayes(trend=TRUE, robust=TRUE). Positive one-sided p-values were obtained by halving the two-sided p-value for positive slopes and taking 1−p/2 otherwise, followed by BH adjustment across 156 ASVs. Sixteen ASVs had positive slopes and BH-adjusted values below 0.05; all passed bacterial-target restriction and form the display subset in Figures 9–10. This selection is used only to identify trajectories for visualization, not to infer acetaldehyde-specific treatment responses. Trajectory classes are calculated independently of model selection, and Table S3 reports all 150 retained bacterial ASVs.') + s[end:]
        if s.startswith('Measured-environment adjustment.'):
            s = s.replace(' The earlier site/season-only result is retained separately as Table_S6_site_season_reference.tsv.', '')
        if s.startswith('Temporal sensitivity and uncertainty.'):
            s = s.replace('the unadjusted 61-sample baseline uses 50,000 permutations; the previously verified 62-sample baseline is retained unchanged.', 'the unadjusted 61- and 62-sample screens each use 50,000 permutations.')
        if s.startswith('PICRUSt2 interpretation and provenance.'):
            start = s.index(' Sample-level predictions combine')
            end = s.index(' The old wrapper selected')
            definitions = s[start:end]
            start = s.index(' EC 1.2.1.3/1.2.1.4')
            end = s.index(' The old --top-n 8')
            interpretation = s[start:end]
            start = s.index(' The bundled bacterial/archaeal reference files')
            references = s[start:]
            s = ('Functional prediction. PICRUSt2 2.6.2 (Douglas et al., 2020, Nature Biotechnology 38, 685–688; doi:10.1038/s41587-020-0548-6) was used with 888 bacterial input ASVs, EPA-NG placement, default bacterial/archaeal reference files, --stratified --per_sequence_contrib --max_nsti 2 --min_align 0.8, and four processes. Remaining defaults are recorded in picrust2_2.6.2_help.txt and the command log. All 888 ASVs were placed, and 886 were retained for EC metagenome prediction. ASVs sq602 and sq633 exceeded the NSTI cutoff of 2. Minimum per-sample retention was 99.595% of input reads; weighted NSTI ranged from 0.0380 to 0.1567.' + definitions + ' Functional abundance summaries sum taxon_function_abun; Table S2 uses per-ASV predicted copy numbers.' + interpretation + ' The PICRUSt2 environment used EPA-NG 0.3.8, gappa 0.8.5, HMMER 3.1b2, castor 1.8.4, R 4.5.2, Python 3.9.23, NumPy 2.0.2, pandas 2.3.1 and SciPy 1.13.1.' + references)
        if s.startswith('Additional reproducibility tables:'):
            s = s.replace('The full sessionInfo files identify the exact rerun environment; the connection between local per-sample processing outputs and client_ps remains unresolved.', 'The full sessionInfo files identify the analysis environment.')
            s = s.replace('limma 3.62.1 was used to audit the historical model, not to infer replicated incubation treatment effects.', 'limma 3.62.1 was used for exploratory selection of the displayed incubation ASVs.')
            s = s.replace('The complete software_versions_complete.tsv distinguishes run-recorded versions, installed-environment snapshots and unresolved historical versions; it includes available dependency inventories and SHA-256 identifiers for custom revision scripts. No complete 2022 dependency lock was located.', 'The software_versions_complete.tsv inventory provides software versions, their evidence sources, available dependencies and SHA-256 identifiers for custom analysis scripts.')
    if kind == 'Main' and s.startswith('Count-based Bray–Curtis PERMANOVA'):
        anchor = 'and seasons (F = 4.09, R² = 0.165, p = 0.001).'
        detail = (' In the MDS ordination, Site 1 samples generally occupied higher MDS1 values than Sites 2 and 3, which overlapped substantially, although some Site 1 samples also overlapped those sites (Figure 6B). Seasonal structure was visible along MDS2: winter samples generally occupied higher values than summer and fall samples, while spring samples spanned intermediate values and overlapped other seasons (Figure 6C). These are descriptive ordination patterns; the PERMANOVAs test overall differences among sites and seasons.')
        if detail not in s:
            s = s.replace(anchor, anchor + detail)
    if kind == 'Main' and s.startswith('Natural bacterial populations'):
        anchor = 'The small ebb/flood association cannot be interpreted independently of the other environmental gradients.'
        detail = (' Site 1 was partially separated from the more strongly overlapping Sites 2 and 3 in the ordination. The seasonal pattern included displacement of winter samples from summer and fall along MDS2, with spring overlapping several seasons. Thus, the community data show both spatial and seasonal structure, despite overlap among groups (Figure 6B–C).')
        if detail not in s:
            s = s.replace(anchor, anchor + detail)
    return rewrite_microbial(kind, s)
