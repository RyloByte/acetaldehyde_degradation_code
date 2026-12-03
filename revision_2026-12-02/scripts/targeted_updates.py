"""Targeted reviewer updates applied to the ORIGINAL current text, not a rewrite.

Each substitution asserts the original wording and records its reviewer basis.
Original tracked XML is incorporated unchanged by build_submission_packet.py.
"""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from lxml import etree as E
import copy, json, re

D = Path('revision_2026-12-02')
PRIOR = D/'supporting_inputs'
NS = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
W = '{' + NS['w'] + '}'
def read(p):
    with ZipFile(p) as z: return {n:z.read(n) for n in z.namelist()}
def write(p, files):
    with ZipFile(p, 'w', ZIP_DEFLATED) as z:
        for n,v in files.items(): z.writestr(n,v)
def xml(x): return E.tostring(x,xml_declaration=True,encoding='UTF-8',standalone=True)
def current(p): return ''.join(p.xpath('.//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]/text()',namespaces=NS))
def accept(root):
    for x in list(root.iter()):
        if x.getparent() is None or E.QName(x).namespace != NS['w']: continue
        n=E.QName(x).localname
        if n in ['del','moveFrom','moveFromRangeStart','moveFromRangeEnd','moveToRangeStart','moveToRangeEnd'] or n.endswith('PrChange'): x.getparent().remove(x)
        elif n in ['ins','moveTo']:
            p=x.getparent();i=p.index(x)
            for c in list(x):p.insert(i,c);i+=1
            p.remove(x)
    return root
def settext(p,s):
    runs=p.xpath('.//w:r[not(ancestor::w:del) and not(ancestor::w:moveFrom)]',namespaces=NS)
    dominant=max(runs,key=lambda r:len(current(r))) if runs else None
    rp=dominant.find('w:rPr',NS) if dominant is not None else None
    for c in list(p):
        if c.tag!=W+'pPr':p.remove(c)
    r=E.SubElement(p,W+'r')
    if rp is not None:r.append(copy.deepcopy(rp))
    t=E.SubElement(r,W+'t');t.set('{http://www.w3.org/XML/1998/namespace}space','preserve');t.text=s

source=read(D/'originals/Acetaldhyderevtrackchangesv2.docx')
root=accept(E.fromstring(source['word/document.xml']))
ps=root.xpath('//w:body//w:p',namespaces=NS)
original=[current(p) for p in ps]; text=original[:]; ledger=[]
def replace(i,a,b,basis):
    assert text[i].count(a)==1,(i,a)
    text[i]=text[i].replace(a,b)
    ledger.append({'document':'Main','paragraph':i,'basis':basis,'before':a,'after':b})
def whole(i,s,basis):replace(i,text[i],s,basis)
ENV='R1 general/489/543/681; R3 major 1: environmental confounding and causal interpretation'
FILTER='R1 general/246/495; R3 minor 3: bacterial targets and reproducible filtering'
STATS='R1 490; R3 minor 7: actual statistical procedures, versions and uncertainty'
INC='R2 comment 1; R3 major 1/minor 6; R1 526/555: single-bottle inference and response metrics'
FAMILY='R1 general: family aggregation and low-baseline sensitivity'

replace(19,'951 amplicon sequence variants','888 bacterial amplicon sequence variants',FILTER)
replace(19,'Seasonal variation was the primary driver of microbial diversity and community composition, while tidal flow had little effect.','Microbial diversity and community composition varied with site and season, while the tidal association was small and exploratory.',STATS)
replace(19,'with inlet and spring communities most distinct.','with inlet communities most distinct and overlapping seasonal patterns.',STATS)
replace(19,'Twenty-six ASVs, primarily within Flavobacteriales, Rhodobacterales, Micrococcales, and PeM15, were positively associated with kacet.','Four ASVs within Micrococcales and Rhodobacterales had positive associations with kacet after multiple-testing correction in unadjusted analyses; none passed correction after adjustment for site, temperature and salinity.',ENV)
replace(19,'Acetaldehyde enrichment experiments identified 16 responsive ASVs, including Flavobacteriales, Burkholderiales, and PeM15.','A single exploratory acetaldehyde-amended incubation showed increases in ASVs including Flavobacteriales, Burkholderiales, and PeM15, without independent replication or an unamended control.',INC)
replace(19,'Results indicate that diverse heterotrophic bacterial groups contributed to acetaldehyde cycling in this estuarine ecosystem and that uptake rates were highest under conditions favoring microbial activity and community diversity.','Results identify diverse heterotrophic bacterial candidates for functional investigation and show that uptake rates were highest under warmer conditions; they do not establish taxon-specific acetaldehyde uptake.',ENV)
replace(25,'likely reflects differences in microbial population.','may reflect differences in microbial populations and environmental conditions.',ENV)
replace(28,'microorganism community structure impacted acetaldehyde turnover.','microorganism community structure were associated with acetaldehyde turnover.',ENV)
replace(28,'The aim of this study was to test the hypotheses that: 1) a single specialized microorganism would be primarily responsible for acetaldehyde uptake;','The aim of this study was to examine the hypotheses that: 1) acetaldehyde uptake would be associated with a single specialized microorganism;',ENV)
replace(41,'16S amplicon rDNA gene sequencing.Microorganisms','16S rRNA gene amplicon sequencing. Microorganisms',FILTER)
replace(43,'Paired-end reads were merged, filtered for quality, de-replicated, and screened for chimeras. ASVs were assigned taxonomy using the Ribosomal Database Project database (Cole et al., 2014), aligned with ssu-align (Nawrocki, 2009), and used to build phylogenetic trees with FastTree (Price et al., 2010).','Read-processing records specify Cutadapt 4.0, DADA2 1.22.0, VSEARCH 2.22.1 and IDTAXA (logged version 2.22.0) with SILVA SSU r138 at confidence threshold 50. The connection of these processing records to the supplied ASV dataset could not be verified; the supplied counts and taxonomic assignments were used. ASVs were aligned with SSU-ALIGN/SSU-MASK 0.1.1 (Nawrocki, 2009), and phylogenetic trees were built with FastTree (Price et al., 2010; available executable 2.1.11, execution version unverified). Full settings and version evidence are given in the Supplemental Information.',FILTER)
replace(43,'and low-abundance ASVs were removed before downstream analyses.','and low-abundance ASVs were removed before downstream analyses. ASVs were retained if relative abundance exceeded 0.05% in at least three samples or reached 0.5% in at least one sample, applied separately to environmental and incubation subsets. Analyses were then restricted to Bacteria, excluding chloroplast, plastid, mitochondrial and unassigned-domain ASVs; other cyanobacterial assignments were retained. Proportions were recalculated within the retained bacterial community, without rarefaction.',FILTER)
replace(46,'Samples were removed from the incubation on days 0, 1 (T1), 2 (T2), and 5 (T3).','Samples were removed from the incubation on days 0 (WT), 1 (T1), 2 (T2), and 5 (T3). There was one sequence profile per time point, no independent bottle replication and no unamended time-matched control. The exact baseline sampling order relative to the first acetaldehyde addition is not documented.',INC)
replace(46,'In brief, CLR-transformed abundance trajectories, fold changes, and statistical trend analyses identified ASVs that increased during the incubation. ASVs showing sustained or bloom-like increases were classified as candidate responders, and visualizations such as heatmaps, volcano plots, and lollipop plots were used to summarize response patterns.','In brief, relative abundances and centered log-ratio (CLR) trajectories described ASVs that increased during the incubation. Sustained trajectories satisfy ΔCLR(T1) ≤ ΔCLR(T2) ≤ ΔCLR(T3) and ΔCLR(T3)/ln(2) ≥ 1; Bloom trajectories reach ΔCLR/ln(2) ≥ 1 at any post-baseline time point but do not meet the Sustained criterion. These are descriptive classes without a significance requirement, and Sustained does not require an increase from WT to T1. CLR changes describe abundance relative to the changing community geometric mean, not relative-abundance fold changes. Family counts were summed before transformation, retaining missing-family assignments in distinct parent-lineage groups. Trajectory and lollipop plots summarize these patterns.',INC+'; '+FAMILY)
replace(46,'Correlation analyses focused on incubation-responsive taxa, with uncertainty estimated using bootstrap resampling.','Correlation analyses included both the full environmental bacterial ASV set and a separate incubation-candidate subset, with uncertainty estimated using bootstrap resampling.',STATS)
replace(46,'PICRUSt2 to infer','PICRUSt2 2.6.2 to infer',STATS)
replace(46,'(Douglas et al.; 2020)','(Douglas et al., 2020)','R3 minor 8: first PICRUSt2 citation')
replace(46,'to support interpretation of potential microbial roles in acetaldehyde processing.','to support interpretation of potential microbial roles in acetaldehyde processing. Sample-level predictions are abundance-weighted community estimates; ASV-level predictions describe inferred gene-copy potential, not measured genes or acetaldehyde-specific activity.', 'R1 282: meaning of sample-level functional predictions')
replace(48,'Statistical analyses To','2.5 Statistical analyses. To',STATS)
replace(48,'Bray-Curtis dissimilarities were calculated and visualized using multidimensional scaling (MDS),','Count-based Bray-Curtis dissimilarities were calculated and visualized using classical multidimensional scaling (MDS),',STATS)
replace(48,'each implemented with 999 permutations.','each implemented with 999 permutations. Relative-abundance analyses assessed sensitivity to sequencing depth. These one-factor community comparisons are exploratory because sampling was repeated through time.',STATS)
replace(48,'center-log-ratio','centered log-ratio',STATS)
replace(48,'(p_adj, equivalent to BH-adjusted q values)','(BH-adjusted p-values)',STATS)
start=text[48].index('Positive ASV associations were further summarized')
replace(48,text[48][start:], 'The unadjusted screen tested 888 bacterial ASVs across 62 uptake-matched samples, with a separate BH correction across 14 incubation candidates. For environmental adjustment, average-tie ranks of uptake and each ASV CLR profile were separately regressed on site, temperature and salinity; the Pearson correlation of their residuals was the adjusted rank association. Continuous covariates entered in measured units. Missing salinity for one sample left 61 complete observations; no value was imputed. The primary model used all 8,160 within-site cyclic residual-shift combinations, with nuisance effects refitted after each shift, and separate BH corrections across the 888 ASVs and 14 candidates. Pointwise 95% intervals used 2,000 within-site circular moving-block bootstrap resamples of three visits, reranking and refitting each draw. These procedures assess temporal sensitivity and assume circular, approximately stationary visit sequences. Temperature-only and season-extended models were additional sensitivities (Supporting Information; Tables S5–S7). CLR used a half-minimum-positive pseudocount, with full definitions in the Supporting Information. Microbial analyses used R 4.4.3, phyloseq 1.50.0, vegan 2.7-2, picante 1.8.2 and ggplot2 4.0.0; other dependencies, seeds and formulas are given in the Supporting Information. An exploratory limma 3.62.1 model with eBayes(trend = TRUE, robust = TRUE) selected 16 incubation trajectories for display. Its unreplicated time-step trends do not establish acetaldehyde-specific treatment effects.',STATS+'; '+ENV+'; '+INC)
replace(293,'This suggests that other controls like community structure or temperature dependent microbial activity might be more important than the number of bacteria.','Other controls such as temperature-dependent microbial activity or community structure may contribute, but the absence of a correlation with bacteria counts does not establish their relative importance.',ENV)
replace(301,'After quality filtering, 951 unique ASVs from 62 samples were included in the microbial community analysis.','After abundance filtering and exclusion of organelle and unassigned-domain ASVs, 888 bacterial ASVs from 66 samples were included in the microbial community analysis; 62 samples had matched uptake measurements.',FILTER)
replace(301,'33%, 28%, and 23%','34.6%, 29.1%, and 23.9%',FILTER)
replace(301,'The 10 most abundant phyla (Figure 5) were further divided into 21 classes and 79 orders.','The 10 most abundant phylum-level groups (Figure 5), including unassigned phylum labels, contained 20 assigned classes and 77 assigned orders.',FILTER)
replace(301,'148 ASVs','144 ASVs',FILTER)
for a,b in [('H = 9.43','H = 9.56'),('p = 0.00897','p = 0.00839'),('H = 3.48','H = 3.94'),('p = 0.175','p = 0.140'),('H = 1.34','H = 3.93'),('p = 0.512','p = 0.140'),('p.adj = 0.015','p.adj = 0.0102'),('p.adj = 0.026','p.adj = 0.0461'),('p.adj = 0.778','p.adj = 0.714'),('H = 17.93','H = 11.70'),('p = 0.000454','p = 0.00849')]:replace(302,a,b,STATS)
replace(302,'Season showed the strongest effect on alpha diversity:','Seasonal differences depended on the diversity metric:',STATS)
replace(302,'observed richness showed a weaker overall seasonal effect (H = 7.85, df = 3, p = 0.0491), and Faith’s PD showed a marginal seasonal trend (H = 7.53, df = 3, p = 0.0567).','observed richness (H = 6.26, df = 3, p = 0.0994) and Faith’s PD (H = 7.41, df = 3, p = 0.0598) did not differ significantly among seasons.',STATS)
replace(302,'higher values in fall than spring (p.adj = 0.019) and winter (p.adj = 0.003), higher values in spring than winter (p.adj = 0.049), and higher values in summer than winter (p.adj = 0.003).','higher values in fall than spring (p.adj = 0.0421) and winter (p.adj = 0.0404); other seasonal pairwise comparisons were not significant.',STATS)
replace(305,'ordered by sample site and date.','ordered by sample site and date, after bacterial-target restriction (66 samples). Remaining phyla are grouped as Other.',FILTER)
replace(307,'showed no significance (p=0.278, F=1.11, R2=0.028).','showed a small association (n=52; p=0.044, F=1.72, R2=0.0332), interpreted as exploratory because it was not adjusted for site, season or temporal dependence.',STATS)
replace(307,'site: p=0.001, F=4.79, R2=0.109; season: p=0.001, F=3.40, R2=0.127','site: p=0.001, F=3.94, R2=0.111; season: p=0.001, F=4.09, R2=0.165',STATS)
replace(307,'whereas the Spring season was distinct from Fall and Summer, with Winter showing higher variability and overlapping with all other seasons','with overlap among all sites. Winter samples generally occupied higher MDS2 values than Fall and Summer, while Spring spanned intermediate values and overlapped other seasons',STATS)
text[307]+=' Site dispersion differed (p=0.022), whereas seasonal dispersion did not (p=0.811); the site pattern therefore reflects differences in variability as well as composition. These ordination descriptions do not establish pairwise significance. Site and season PERMANOVA p-values were also 0.001 using proportions.'
whole(314,'Figure 6. MDS plot of count-based Bray-Curtis dissimilarities grouped by: A) tidal flow (ebb: orange; flood: green; 52 samples); B) site (site 1: green; site 2: orange; site 3: purple; 66 samples); C) season (Fall: blue; Spring: green; Summer: orange; Winter: pink; 66 samples). Sites are differentiated by marker style (site 1 ○; site 2 □; site 3 ◊). Ellipses show 80% data regions under a multivariate t assumption, highlighting group spread; they are not confidence intervals for group means or tests of separation. Site ellipses also use distinct line styles.', 'Author request: restore original 80% MDS ellipses and preserve supported site/season detail')
whole(317,'Correlation analysis between kacet and the full bacterial ASV dataset (888 ASVs) identified four positive associations passing BH correction in 62 matched samples: Micrococcales sq3 and Rhodobacterales sq13, sq38 and sq61 (Spearman rho = 0.457–0.486; BH-adjusted p = 0.0311–0.0330). The same four passed the unadjusted screen in the 61 complete cases. After adjustment for site, temperature and salinity, their correlations remained positive but weakened (partial rho = 0.196–0.319), and none passed the within-site cyclic-shift BH correction (Table S6; Figure S3). No positive ASV association passed BH correction in any of the four adjustment models (Table S7). Twenty-three ASVs had positive pointwise 95% block-bootstrap intervals in the primary model, but these intervals are not corrected for multiple testing and do not establish independent associations with uptake.',ENV)
for a,b in [('41%','43.1%'),('Bacteroidota (18%)','Bacteroidota (19.0%)'),('(17%)','(18.1%)'),('(15%)','(15.5%)'),('(6%)','(1.1%)'),('(2%)','(2.3%)'),('(21%)','(21.8%)'),('Flavobacteriales (18%)','Flavobacteriales (18.9%)')]:replace(318,a,b,FILTER)
replace(318,'Rhodobacterales (12%), PeM15 (12%), Verrucomicrobiales (10%)','Rhodobacterales (12.7%), PeM15 (12.1%), Verrucomicrobiales (10.5%)',FILTER)
replace(321,'following quality filtering and relative abundance transformation.','following abundance filtering, bacterial-target restriction and relative abundance transformation. Each bar represents one observation from the single bottle.',FILTER+'; '+INC)
replace(325,'Only lineages that reached a relative abundance threshold ≥0.5% in at least one sample are displayed.','The 10 most abundant order-level groups are displayed, with remaining orders aggregated as Other.',FILTER)
replace(327,'Differential analysis of the incubation experiment using limma identified 16 ASVs with significant changes over time (BH-FDR < 0.05) (Figure 9).','An exploratory time-step model selected 16 increasing ASVs for descriptive display (Figure 9); without independent bottles or an unamended control, these trends do not establish acetaldehyde-specific responses.',INC)
replace(327,'Single significant ASVs','Single ASVs',INC)
replace(327,'was the most abundant responder and showed a maximum log2 fold change of 4.99','(sq11) was the most abundant ASV, increasing from 2.44% to 18.56% of bacterial reads, with a T3–WT change in CLR/ln(2) of 5.06',INC)
replace(327,'was the next most abundant responder with a log2 fold change of 6.43','(sq113) was the next most abundant displayed responder, increasing from 0.376% to 7.82%, with a change in CLR/ln(2) of 6.50',INC)
replace(327,'The largest increases in rank abundance were both within Flavobacteriales: an unclassified Flavobacteriaceae ASV (log2 fold change of 9.13) and a Croceibacter ASV (log2 fold change of 12.70).','Large CLR increases also occurred within Flavobacteriales, including an unclassified Flavobacteriaceae ASV (sq220) and Croceibacter sq235. Croceibacter increased from an undetected baseline to 4.35%; its uncorrected relative-abundance ratio is undefined.',INC)
replace(327,'All significant ASVs increased by more than twofold during the incubation, and most increased by more than fivefold.','CLR changes are relative to the changing geometric mean and cannot be interpreted as relative-abundance fold changes.',INC)
replace(327,'the strongest overall increase was observed in the Croceibacter ASV.','the largest CLR increase among the displayed candidates was observed in the Croceibacter ASV.',INC)
replace(327,'Overall, these results show that the taxa increasing in the incubation plots were also the main contributors to the significant directional changes detected by both limma analysis and fold-change measurements.','Across all 150 bacterial ASVs, 41 were classified as Sustained, 27 as Bloom and 82 as neither (Table S3). Family aggregation showed an increase in the PeM15 parent-lineage group from 5.19% to 26.78%, and in Flavobacteriaceae from 18.16% to 27.28% (1.50-fold). Within Flavobacteriaceae, 11 of 27 ASVs increased and 16 decreased, demonstrating heterogeneous responses within the family (Table S4; Figure S6). Varying the pseudocount from 1.5 to 6 reads changed two ASV classes but no family-level classes.',FAMILY)
replace(328,'Of these 16 ASVs, 14 were also present in the environmental samples. Two ASVs, Croceibacter (sq235) and an unclassified Flavobacteriaceae (sq220), were not included in the environmental analysis because their abundance and prevalence were too low to pass filtering thresholds.','Of these 16 ASVs, 14 passed the environmental abundance rule. Croceibacter (sq235) had no environmental reads; unclassified Flavobacteriaceae sq220 had 271 reads, exceeded 0.05% in only one sample and never reached 0.5%, so both were excluded.',FILTER)
replace(328,'after FDR correction (FDR ≤ 0.05).','after adjustment for site, temperature and salinity and separate BH correction across the 14 candidates (threshold 0.05).',ENV)
start=text[328].index('However, 8 ASVs')
replace(328,text[328][start:],'PeM15 sq11 had an unadjusted rho of 0.302, but its adjusted correlation was −0.120 (95% block-bootstrap interval −0.327 to 0.159; BH-adjusted cyclic p = 0.526). Burkholderiales sq193, PeM15 sq99 and Flavobacteriales sq30 had positive pointwise adjusted intervals, but none passed candidate-family BH correction (each adjusted p = 0.174; Supporting Information, Figure S5).',ENV)
whole(330,'Figure 9. Relative-abundance trajectories for the 16 incubation ASVs selected for descriptive display. The horizontal axis shows days 0 (WT), 1, 2 and 5. Each trajectory comprises four observations from one bottle, with equal point sizes and line widths. Red denotes an increase and grey a decrease in relative abundance from WT to T3; colour does not encode statistical significance.',INC)
replace(333,'observed log2 fold change (T3 vs WT) derived from CLR-transformed abundances','observed change in CLR/ln(2) (T3 vs WT)',INC)
replace(333,'ranked by observed effect size at the final incubation interval (T3) relative to the baseline (WT).','ordered by baseline (WT) relative abundance, showing the final incubation interval (T3) relative to WT.',INC)
replace(333,'Point size and line width scale with statistical support (-log10(q)), and the vertical dotted line indicates the threshold for a minimum 2-fold enrichment (log2FC = 1).','Point size and line width are constant. The dotted line at 1 indicates a twofold change relative to the community geometric mean, not a twofold change in relative abundance; categories are descriptive, not significance classes.',INC)
replace(336,'factors that influenced acetaldehyde turnover','factors associated with acetaldehyde turnover',ENV)
replace(336,'both environmental gradients and seasonal changes in microbial communities contributed to variability in acetaldehyde uptake','acetaldehyde uptake and microbial community composition varied across environmental and seasonal gradients',ENV)
replace(343,'Across the 62 samples analyzed, 951 unique ASVs passed quality filtering and abundance thresholds.','Across the 66 community samples analyzed, 888 bacterial ASVs passed abundance and target filtering.',FILTER)
replace(343,'33%, 28%, and 23%','34.6%, 29.1%, and 23.9%',FILTER)
replace(343,'Tidal flow on the other hand did not affect community composition.','The tidal association was small and exploratory, without adjustment for other environmental gradients.',STATS)
replace(343,'10.9%','11.1%',STATS);replace(343,'12.7%','16.5%',STATS)
replace(343,'with spring separating from fall and summer, and winter samples showing greater variability and overlap with other seasons.','with winter generally higher along MDS2 than fall and summer, and spring spanning intermediate values with overlap among seasons.',STATS)
replace(343,'The changes in the community in the spring are likely associated with springtime blooms.','Seasonal community changes may be associated with freshwater inputs and phytoplankton blooms, but their individual contributions were not isolated by these comparisons.',ENV)
replace(343,'Increased variability at site 1 particularly in the winter','Greater community variability at site 1',ENV)
replace(349,'which had strong maxima in the spring and a more diverse microbial community at this time.','which showed seasonal maxima; the community data do not establish that higher diversity explains these uptake correlations.',ENV)
replace(349,'Overall, acetaldehyde uptake was highest when environmental conditions favored both increased metabolic activity and shifts towards a more diverse heterotrophic community.','Overall, acetaldehyde uptake was highest under warmer conditions and varied alongside microbial community composition, but these observations do not separate temperature-dependent activity from community effects.',ENV)
replace(353,'However, our results showed that no single bacterial group was responsible for acetaldehyde uptake. Instead, uptake rate constants were associated with a diverse group of bacteria. Across all samples, 26 ASVs showed positive correlations with kacet; 6 remained significant after statistical corrections. These ASVs belonged to 11 different orders and one unclassified group. The most common groups were Flavobacteriales, Rhodobacterales, Micrococcales, and PeM15. This pattern suggests that acetaldehyde turnover was carried out by a mixed heterotrophic community that changed across seasonal and estuarine gradients, rather than by one specialized acetaldehyde-degrading organism.','Uptake rate constants showed positive unadjusted associations with four ASVs in Micrococcales and Rhodobacterales after BH correction, but none passed correction after adjustment for site, temperature and salinity. Environmental adjustment asks whether the association persists beyond shared variation with those conditions. Correlations remained positive for these four ASVs but weakened, and statistical support was insufficient under the temporal-sensitivity and multiple-testing procedures. This does not exclude bacterial acetaldehyde use; it means that these data cannot identify the responsible taxa or distinguish a single specialist from a mixed heterotrophic community.',ENV)
replace(354,'The clearest connection between the field observations and the acetaldehyde incubation experiment involved','A prominent response in the acetaldehyde incubation experiment involved',ENV)
replace(354,'41%','43.1%',FILTER);replace(354,'12%','12.1%',FILTER)
replace(354,'Sixteen ASVs increased during the incubation,','The displayed subset comprised 16 increasing ASVs,',INC)
replace(354,'When these incubation responders were compared with the environmental samples, PeM15 sq11 was the only ASV whose positive correlation with acetaldehyde uptake remained consistently above zero in the bootstrap analysis. This makes PeM15 the strongest and most internally consistent candidate lineage associated with acetaldehyde uptake in this dataset.','In the environmental samples, however, the positive unadjusted association for PeM15 sq11 did not persist after adjustment for site, temperature and salinity; its adjusted interval crossed zero. PeM15 is therefore a candidate based chiefly on its incubation trajectory and predicted potential, rather than an independently supported field association.',ENV)
replace(354,'the incubation response, environmental correlations, and predicted metabolic potential make PeM15 a high-priority candidate acetaldehyde-associated lineage','the incubation response and predicted metabolic potential make PeM15 a candidate acetaldehyde-associated lineage',ENV)
replace(354,'many aquatic and saline environments, including coastal systems, saline lakes, anchialine caves, wastewater environments, and evaporitic ponds','diverse environments, including anchialine caves, aquaculture systems, evaporitic ponds and volcanic-island soils','Original author checklist: match microbial ecological claims to cited papers')
replace(354,'Previous studies have shown that PeM15-like bacteria respond to nutrient enrichment and changing environmental conditions (Kajan et al., 2022).','Previous studies have shown that PeM15-like bacteria respond to nutrient enrichment and changing environmental conditions (Lee et al., 2017; Kajan et al., 2022).','Original author checklist: cite primary nutrient experiment')
replace(355,'Other microbial organisms were also indicated in acetaldehyde uptake. Several Micrococcales-related ASVs were positively correlated with acetaldehyde uptake rates,','Other microbial organisms also warrant investigation. Micrococcales sq3 was positively correlated with acetaldehyde uptake rates before environmental adjustment,',ENV)
replace(355,'These findings suggest that multiple Actinobacteriota groups, not just PeM15, may contribute to acetaldehyde-related carbon cycling in this system.','These findings identify potential Actinobacteriota candidates, but do not demonstrate their contribution to acetaldehyde uptake.',ENV)
replace(355,'They represented the largest group of positively correlated environmental ASVs and the most common responders in the acetaldehyde incubation.','They were the most common lineage among the 16 displayed incubation candidates, although no positive field association passed the environmentally adjusted BH screen.',ENV)
replace(355,'the repeated appearance of Flavobacteriales in both analyses supports their role as candidate acetaldehyde-associated bacteria.','the incubation responses and predicted potential support investigating Flavobacteriales as candidate acetaldehyde-associated bacteria.',ENV)
replace(355,'Reintjes et al., 2018','Reintjes et al., 2017','Original author checklist: correct microbial reference year')
replace(356,'Rhodobacterales and Rhodobacteraceae also showed strong associations with acetaldehyde uptake, been common among positively correlated environmental ASVs and present among incubation responders.','Rhodobacterales and Rhodobacteraceae were represented among the positive unadjusted field associations and incubation candidates, although their adjusted field associations did not pass BH correction.',ENV)
replace(356,'Their association with acetaldehyde uptake supports the idea that acetaldehyde uptake is connected to broader processing of labile organic matter in coastal waters.','Their occurrence is compatible with a connection to broader processing of labile organic matter in coastal waters, but does not establish acetaldehyde use.',ENV)
replace(356,'with one ASV showing a relatively strong positive correlation with environmental uptake rates.','with sq193 showing a positive pointwise adjusted field interval but not passing candidate-family BH correction.',ENV)
replace(356,'Jiminez-Infante','Jimenez-Infante','Correct microbial citation spelling')
text[356]+=' Chloroplast sequences were excluded from the bacterial analyses. Their presence does not establish phytoplankton uptake; the diatom acetaldehyde production demonstrated by Halsey et al. (2017) is distinct from uptake in this estuary.'
replace(357,'16S V4','16S V3–V4','R3/minor and author checklist: region consistency')
replace(357,'the strongest candidate lineage, PeM15,','the incubation candidate lineage PeM15',ENV)
replace(357,'the absence of replicated incubation treatments','the absence of replicated incubation treatments and an unamended time-matched control',INC)
replace(357,'limit causal interpretation.','limit causal interpretation. Bottle effects, succession and indirect community responses cannot be separated from amendment effects. Environmental adjustment accounts for measured site, temperature and salinity, but temporal dependence, model assumptions and unmeasured covariates remain limitations.',ENV+'; '+INC)
replace(361,'Temperature and microbial community composition appeared to be the main factors controlling changes in acetaldehyde uptake.','Acetaldehyde uptake varied with temperature, site and season, alongside spatial and seasonal changes in microbial community composition.',ENV)
replace(361,'Results support the conclusion that acetaldehyde removal is biologically driven and depends on the structure of the estuarine microbial community.','Results support biological acetaldehyde removal but do not establish its dependence on particular bacterial taxa.',ENV)
replace(361,'while 16S V4 sequencing showed consistent associations with several bacterial groups, especially','while 16S V3–V4 sequencing identified field and incubation candidates including',ENV)
replace(361,'PeM15 was the strongest and most novel candidate because it was enriched in acetaldehyde-amended incubations, became abundant at the end of the incubation, and showed a positive relationship with environmental acetaldehyde uptake rates.','PeM15 was a prominent incubation candidate because it increased in the single acetaldehyde-amended bottle and became the most abundant ASV at the final time point. No positive field ASV association passed BH correction after environmental adjustment, including PeM15 sq11.',ENV)
replace(361,'Overall, the results suggest that acetaldehyde uptake was not controlled by a single organism but instead involved a mixed community of heterotrophic bacteria responding to acetaldehyde along with seasonal changes in temperature, dissolved organic carbon, phytoplankton-derived organic matter, and freshwater input.','Overall, the results identify bacterial candidates for functional testing within an estuary influenced by seasonal changes in temperature, dissolved organic carbon, phytoplankton-derived organic matter, and freshwater input. Controlled, replicated experiments are needed to distinguish direct acetaldehyde use from indirect responses.',ENV)
# Explicit original checklist requested removal of these visible editing artifacts.
for i in (50,350,358):whole(i,'','Original author checklist: remove Top/Bottom of Form artifacts')
whole(430,'Jimenez-Infante, F., Ngugi, D. K., Vinu, M., Alam, I., Kamau, A. A., Blom, J., Bajic, V. B., & Stingl, U. (2016). Comprehensive genomic analyses of the OM43 clade, including a novel species from the Red Sea, indicate ecotype differentiation among marine methylotrophs. Applied and Environmental Microbiology, 82(4), 1215–1226. DOI: 10.1128/AEM.02852-15.','Original author checklist: correct microbial reference against DOI record')
whole(444,'Lee, Z. M.-P., Poret-Peterson, A. T., Siefert, J. L., Kaul, D., Moustafa, A., Allen, A. E., Dupont, C. L., Eguiarte, L. E., Souza, V., & Elser, J. J. (2017). Nutrient stoichiometry shapes microbial community structure in an evaporitic shallow pond. Frontiers in Microbiology, 8, 949. DOI: 10.3389/fmicb.2017.00949.','Original author checklist: correct microbial reference against DOI record')
whole(432,'Kajan, K., Cukrov, N., Cukrov, N., Bishop-Pierce, R., & Orlić, S. (2022). Microeukaryotic and prokaryotic diversity of anchialine caves from eastern Adriatic Sea Islands. Microbial Ecology, 83, 257–270. DOI: 10.1007/s00248-021-01760-5.','Original author checklist: correct microbial reference against primary article')
whole(452,'Meng, L., et al. (2021). Comparative analysis of bacterial communities of water and intestines of silver carp (Hypophthalmichthys molitrix) and bighead carp (H. nobilis) reared in aquaculture pond systems. Aquaculture, 534, 736334. DOI: 10.1016/j.aquaculture.2020.736334.','Original author checklist: complete microbial reference from publisher record')
whole(470,'Reintjes, G., Arnosti, C., Fuchs, B. M., & Amann, R. (2017). An alternative polysaccharide uptake mechanism of marine bacteria. The ISME Journal, 11, 1640–1650. DOI: 10.1038/ismej.2017.26.','Original author checklist: correct microbial reference year/volume and remove editorial note')
whole(492,'Wang, L., Peng, C., Gong, B., Yang, Z., Song, J., Li, L., Xu, L., Yue, T., Wang, X., Yang, M., Xu, H., & Liu, X. (2022). Actinobacteria community and their antibacterial and cytotoxic activity on the Weizhou and Xieyang volcanic islands in the Beibu Gulf of China. Frontiers in Microbiology, 13, 911408. DOI: 10.3389/fmicb.2022.911408.','Original author checklist: correct microbial reference title/habitat against cited DOI')

for i,(a,b) in enumerate(zip(original,text)):
    if a!=b:settext(ps[i],b)
source['word/document.xml']=xml(root)
write(D/'documents/Acetaldehyde_manuscript_v4_CLEAN.docx',source)

# Reviewer responses: insert the already completed microbial answers into OG V2;
# all other reviewer/coauthor paragraphs and all ancillary package parts stay OG.
source=read(D/'originals/Response to Reviewersv2.docx');root=accept(E.fromstring(source['word/document.xml']));ps=root.xpath('//w:body//w:p',namespaces=NS)
prior=E.fromstring(read(PRIOR/'Response_FINAL_CLEAN.docx')['word/document.xml']);pp=prior.xpath('//w:body//w:p',namespaces=NS)
for i in [4,5,6,15,16,23,24,25,26,27,28,31,34,58,60,71,76,83]:
    old=current(ps[i]);new=current(pp[i])
    if i==15:new=new.replace('The supplement records the alpha-script strict >0.5% variant, which does not change this dataset, and the unresolved upstream processing provenance.','The supplement gives the filtering order and qualifies the unresolved upstream processing provenance.')
    if i==26:new=new.replace('in Section 2.4 and Figures 9–10','in Section 2.4, with descriptive classes used in Figures 9–10')
    settext(ps[i],new)
    ledger.append({'document':'Response','paragraph':i,'basis':'Complete microbial reviewer response; preserve all unrelated responses','before':old,'after':new})
source['word/document.xml']=xml(root);write(D/'documents/Response_to_Reviewers_v3_CLEAN.docx',source)

# SI: the verified tables, methods and captions are necessary replacements of the
# original microbial material; retain OG ancillary parts and chemistry content.
source=read(PRIOR/'Supplement_FINAL_CLEAN.docx');root=E.fromstring(source['word/document.xml'])
for p in root.xpath('//w:body//w:p',namespaces=NS):
    s=current(p);n=s.replace('The unadjusted baseline uses','The unadjusted analysis uses').replace('Verified biological/reference sources:','References for functional interpretation:')
    if n.startswith('Downstream target filtering and diversity.'):
        n+=' MDS ellipses use ggplot2::stat_ellipse(type="t", level=0.80) and describe group spread, not uncertainty in group means.'
    if n!=s:settext(p,n)
source['word/document.xml']=xml(root)
og=read(D/'originals/Supporting Informationacetaldehydebiolv3.docx')
for n,b in og.items():
    if any(v in n for v in ('comments','footnotes','endnotes','header','footer')):source[n]=b
write(D/'documents/Supporting_Information_v4_CLEAN.docx',source)
(D/'audit/targeted_substitutions.json').write_text(json.dumps(ledger,indent=2,ensure_ascii=False)+'\n')
(D/'audit/main_expected_text.json').write_text(json.dumps(text,ensure_ascii=False,indent=2)+'\n')
print('Prepared OG-based changes:',sum(a!=b for a,b in zip(original,text)),'main paragraphs; 18 microbial responses; verified SI additions.')
