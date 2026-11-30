# Step 12: pre-registered tests for the eLife revision (items 1–5)

Written 2026-11-30, before any of the new data below were obtained or examined.
Context: the eLife decline (Soldati-Favre, 29 Nov 2026) said origin and biological significance were unresolved, that in vitro piggyBac
essentiality is a weak test of function (especially for exported proteins), and asked what can be inferred from the evolutionary patterns.
Step 11 (exported proteins; PlasmoGEM in vivo) is already done. These tests are added to make the inferences formal.
The rules: every outcome is reported, whichever way it falls. Anything decided after seeing data is labelled post hoc. Thresholds are fixed here.

---

## Item 1. A neutral baseline for tract-length variation in natural infections (Pf8)

**Question.** Is length variation in coding poly-N tracts lower than in repeats of the same kind where protein function plays no part?
If tract length were constrained in the host, coding tracts would vary less than matched non-coding repeats.

**Regions (from the 3D7 v3 reference, Pf8 coordinates; nuclear chromosomes only).**
- C-AAT: the 2,184 dated coding tracts already extracted (step 7).
- N-AAT: non-coding AAT-type triplet repeats: maximal runs of the units AAT/ATA/TAA/ATT/TTA/TAT (either strand), at least 5 pure units.
  Each must lie ≥ 200 bp from any CDS, outside annotated ncRNA and ≥ 100 kb from the chromosome ends (to avoid subtelomeric var/rif regions).
- C-hom / N-hom (positive control): (A)n or (T)n homopolymers ≥ 10 bp inside CDS (every length change is a frameshift) and in non-coding DNA
  under the same exclusion rules as N-AAT.
- Matching: every coding region is matched to non-coding regions by length (bp, ±10%) and, for AAT repeats, by longest pure-unit run
  (±1 unit). Up to 3 matches per coding region, drawn at random with a fixed seed; unmatched coding regions are dropped and counted.

**Metrics (identical code for all classes).** PASS sites overlapping [start−1, end]: (i) any length allele at ≥ 5%;
(ii) length heterozygosity; (iii) frameshift-allele frequency (length change not a multiple of 3), summed over alleles.
Covariates: log length, SNV density, mean AN fraction.

**Positive control (decides whether the test has power).** C-hom vs N-hom: coding homopolymers must show markedly less length variation
(OR for any length allele ≥ 5% below 0.5, p < 0.01). If this fails, Pf8 cannot detect purifying selection on length in these data, and
item 1 is reported as inconclusive.

**Primary test.** C-AAT vs N-AAT, logistic model for any in-frame length allele ≥ 5% with the covariates. Equivalence margin OR 0.67–1.5.
- "Not detectably constrained (equivalent to neutral)": 90% CI of the OR inside 0.67–1.5.
- "Constrained": OR < 0.67 with p < 0.01.
- "More variable than neutral": OR > 1.5 with p < 0.01.
- Otherwise: "inconclusive".
**Secondary.** Frameshift alleles: C-AAT vs N-AAT. Prediction if coding tracts are tolerated: frameshift alleles depleted in coding tracts
(OR < 0.5), in-frame changes not. This contrast is the clearest available read-out of host selection on these genes.
The same primary test is repeated within age classes (young vs all-Laverania), exported vs other genes, and P. berghei in vivo-required vs dispensable genes (descriptive).

## Item 2. Power and equivalence for the null results

For each null result in the manuscript (old vs young essentiality, Fig. 6A; in vivo required vs dispensable, Fig. 7C; MIS continuous;
exported-tract comparisons; "dispensable in vitro, required in vivo" contrast):
- report the 90% CI of the effect and the minimum detectable OR at 80% power (two-sided α = 0.05), from the observed group sizes and base rates;
- equivalence margin OR 0.67–1.5, fixed here. "Equivalent" only if the 90% CI lies inside the margin;
  otherwise the text states the largest effect that can be excluded.
No go/no-go: the purpose is to state precisely what the nulls exclude.

## Item 3. Direct tests of named functional hypotheses

Each hypothesis is stated with the prediction it makes and the prediction made by tolerated by-products. The result counts as support for the
hypothesis only if its specific prediction is met at p < 0.01, in the predicted direction.

**3a. tRNA sponge (Frugier et al., 2010).** Poly-N tracts slow translation by sequestering tRNA-Asn.
- Data: P. falciparum ribosome profiling (Caro et al., 2014). Only processed coverage files are used if available. If only raw reads exist,
  reads are mapped once with standard settings, keeping uniquely mapping reads. Mappability is computed for every codon.
- Prediction (sponge): ribosome footprint density over tracts (mappable codons only) ≥ 1.5× the density over the 30 codons on each side,
  increasing with tract length (Spearman ρ > 0.2).
- Prediction (by-product): ratio near 1 and no length trend. Ratio < 1 from reduced mappability is checked against mappability.
- If no usable data can be obtained in one working session, the test is reported as not done.

**3b. Aggregation / chaperone buffering (Muralidharan et al., 2012).** Tracts are aggregation-prone, and the parasite buffers them with chaperones.
Both a functional reading and a cost-tolerance reading make predictions about expression.
- Prion-like composition is scored per tract with a PLAAC-style log-likelihood (implemented in code, published background frequencies).
- Prediction (tolerated cost): among tract-bearing genes, blood-stage expression is negatively associated with tract length and prion-like score
  (partial Spearman controlling for protein length, ρ < −0.1, p < 0.01), as found for aggregation-prone sequence in yeast.
- Prediction (selected feature): no negative association, or a positive one.
- Supplementary (post hoc unless stated): GO-term enrichment of tract-bearing vs tract-free genes with protein length matched.

**3c. Immune "smokescreen" (Kemp et al., 1987; Verra and Hughes, 1999).** Repeats divert antibody responses away from protective epitopes.
- Data: published P. falciparum protein-microarray seroreactivity from exposed individuals (largest available public table).
- Prediction (smokescreen): proteins with N-rich tracts more seroreactive than length- and expression-matched tract-free proteins (OR > 1.5, p < 0.01).
  Already known against it: depletion of tracts from exported proteins (step 11).
- Prediction (by-product): no excess, apart from any effect of repeat length itself, which is reported separately.

## Item 4. A quantitative origin model

**4a. De novo mutation.** From published P. falciparum mutation-accumulation data (Hamilton et al., 2017), take every de novo indel and classify its
context: AAT-type repeat, (AT)n, homopolymer, other.
- Prediction (slippage origin): de novo indel rate per site rises steeply with the length of the repeat it falls in (at least 10-fold from 3–4 to ≥ 8 units),
  and AAT-type and (AT)n repeats show per-site indel rates far above non-repeat sequence. Rates are reported with Poisson 95% CIs.
- These rates go into 4b.

**4b. Birth–death model.** A forward simulation of AAT-codon tracts along the Laverania tree (branch lengths and divergence from step 6).
Inputs: the point-mutation spectrum (Hamilton et al., 2017), length-dependent slippage from 4a, and AAT→AAC erosion by point mutation.
Tracts are born by slippage from short AAT seeds in disordered segments, grow or shrink by unit slippage, and decay by point mutation.
- Fitted (approximate Bayesian computation, rejection, 10⁵ draws): slippage scale and length exponent (2 parameters), and optionally a
  stem-branch rate multiplier (the "repeat-prone Laverania" hypothesis) as a third parameter, compared by ABC model choice.
- Summary statistics: (1) Pf tract length distribution (deciles); (2) fraction of tracts by origin class; (3) AAT purity by origin class;
  (4) Pf8 fraction with a length allele ≥ 5% by origin class (after scaling by Pf population mutation parameter θ from SNVs).
- Adequacy: the model is "adequate" if the observed value lies within the central 95% of the posterior predictive distribution for at least 3 of the 4
  statistics. Every failure is reported. A required stem rate multiplier > 2 (Bayes factor > 3 against no multiplier) supports a lineage-wide
  rise in slippage rather than a protein-level cause.

**4c. Recombination.** Crossover and non-crossover positions from P. falciparum genetic crosses (Miles et al., 2016).
- Prediction (recombination-driven expansion, e.g. unequal crossing over or gene conversion): young tracts and length-polymorphic tracts
  enriched within 5 kb of crossover/conversion events relative to old, monomorphic tracts (OR > 2, p < 0.01).
- Prediction (replication slippage): no enrichment.

## Item 5. Across eukaryotes

**Question.** Is the link between genome-wide repeat-proneness and homopeptide repeats in proteins general, or specific to Plasmodium?
- Species: about 40 eukaryotes with chromosome-level or high-quality assemblies and annotated proteomes, chosen before measurement to span the tree,
  repeat-rich and repeat-poor lineages, and a wide range of AT content (list fixed in species.tsv before any measurement).
  Genomes > 1 Gb are excluded for practical reasons.
- Per species, measured with the same code: (i) % proteins with a homopeptide tract (any amino acid; and N- and Q-specifically) at the fLPS-equivalent
  threshold used for Plasmodium; (ii) non-coding microsatellite density per Mb (period 1–3, ≥ 8 units for period 2, ≥ 5 for period 3);
  (iii) non-coding and coding AT content.
- Primary test: partial Spearman correlation between (i) and (ii) controlling for AT content, and a phylogenetic generalized least squares (PGLS)
  model on a time-calibrated tree (TimeTree) with AT content as a covariate.
- "General": partial ρ > 0.4 and PGLS slope p < 0.01 in the predicted direction. "Plasmodium-specific": partial ρ < 0.2 or PGLS p > 0.05.
  In between: "suggestive".
- Plasmodium species are entered as one point per genus clade (mean) in the primary test, so that the result is not driven by Laverania.

---

## Amendment 1 to item 1 (2026-11-30, before any Pf8 data for the new regions were extracted or seen)

Building the regions showed that the tract-level matching in item 1 cannot work. Coding poly-N tracts are long, mixed AAT/AAC
stretches (median 153 bp, longest pure AAT-type run median 7 units). Non-coding AAT-type repeats are short, pure runs, and almost none
match a tract on both length and purity (12 of 2,202 tracts matched). The unit of analysis is therefore changed to the substrate of
slippage itself, the maximal pure AAT-type run, which can be compared like with like:
- C-run: maximal pure AAT-type runs of ≥ 5 units lying entirely inside one CDS segment (4,867 in 3D7), with gene and dated-tract membership recorded.
- N-run: the same runs in non-coding DNA ≥ 50 bp from any CDS (the 200-bp buffer left too few: 574), outside ncRNA genes and ≥ 100 kb from chromosome ends (~770).
- C-hom / N-hom: unchanged, except that the non-coding buffer is also 50 bp for consistency. N-hom are matched 3:1 to C-hom by length, as before.
- A variant is assigned to a run when its REF allele overlaps [start−1, end].
- Primary model: any in-frame length allele ≥ 5% ~ coding + run length in units (categorical, 5–11, ≥ 12) + SNV density + AN fraction.
  The equivalence margin and verdict rules are unchanged. The positive control (C-hom vs N-hom, any length allele ≥ 5%, OR < 0.5 at p < 0.01) is unchanged.
- Secondary: frameshift alleles (length change not a multiple of 3) ≥ 1%, coding vs non-coding runs, same covariates.
  Descriptive: coding runs inside dated tracts by age class, in exported vs other genes, and in P. berghei in vivo-required vs dispensable genes.
- Noted before data: AAT-type pure runs are about 6-fold more numerous inside CDS (4,867) than in the non-coding remainder (~770),
  even though non-coding DNA is about half the genome. This is a descriptive observation, not a test.

---

## Amendment 2 to item 4 (2026-11-30; written after seeing the mutation-accumulation rates, before any Pf8 data for the loci below)

**4a outcome that forces the change.** In the McDew-White et al. (2019) MA lines, AAT-type trinucleotide loci show no de novo mutations
below 8 units (0 events in 8,479 loci) and 11 at ≥ 8 units. The slippage rate of the short seeds from which tracts would be born is therefore
not identifiable from these data, and the ABC birth–death model in 4b would rest on an assumed, unmeasured parameter. 4b is replaced by a
test that uses only measured rates.

**4b′. Mutation-rate-calibrated neutral test.** Under neutrality, all loci in one population share one effective size. Their population
length variation should then follow a single increasing function of their mutation rate, whatever their sequence or coding status.
- Loci: all 3D7 microsatellites in McDew-White et al. Table S6 (period, repeat unit, location), excluding the 100 kb at each chromosome end.
  Each locus gets the MA mutation rate of its class (period × A/T-only unit × coding/non-coding × repeat-number bin: <5, 5–7, 8–11, 12+),
  as computed in 4a (classes with no observed events get the upper 95% bound and are flagged).
- Pf8 metric (same code as item 1): any length allele ≥ 5% at PASS sites overlapping the locus.
- Calibration: logistic regression of the Pf8 metric on log10(class MA rate) and SNV density, fitted on **non-coding** classes only.
- Test: the coding AAT-type trinucleotide classes (8–11 and 12+ units, where rates are measured) compared with the calibration prediction at
  their own rate. Observed/predicted odds ratio < 0.67 with p < 0.01 → "constrained relative to neutral"; 90% CI within 0.67–1.5 →
  "consistent with neutral"; > 1.5 with p < 0.01 → "more variable than the neutral calibration"; otherwise "inconclusive".
- 4c (recombination) is unchanged.

---

## Amendment 3 (2026-11-30): exact measures for item 5 (written before any item-5 genome was downloaded or measured) and a record of deviations in item 3 (written after 3b and 3c had been run)

**Item 5 species** are fixed in `xeuk/species.tsv`: 39 eukaryotes, the NCBI reference annotated assembly for each taxon (RefSeq preferred), all < 1 Gb.
**Item 5 measures (identical code for every species):**
- Proteome: primary product per gene is not available uniformly, so all annotated proteins are used and each gene is represented by its longest protein
  (via the GFF CDS → protein mapping). (i-a) % proteins with a single-residue low-complexity window, meaning ≥ 14 of 20 consecutive residues identical
  (any amino acid). (i-b) The same for N, and (i-c) the same for Q.
- Genome: non-coding = nuclear sequence outside annotated CDS (± 0 bp), contigs < 10 kb excluded. (ii) Perfect microsatellites per Mb of non-coding
  sequence: period 2 ≥ 8 units, period 3 ≥ 5 units (A/T-only and all units counted separately), period 1 ≥ 12 bp. Primary predictor: period-2 + period-3 density.
- (iii) AT content of non-coding and coding sequence.
- Primary test: partial Spearman of (i-a) on (ii), controlling for non-coding AT content, with the four Plasmodium species averaged into one point.
  PGLS: GLS with Brownian covariance on a tree built from NCBI taxonomy (topology) with Grafen branch lengths (TimeTree is not reachable from here);
  response logit(i-a), predictors log10(ii) and non-coding AT.
- Secondary: (i-b) and (i-c) separately; all species including all four Plasmodium.

**Item 3 deviations (recorded after running 3b and 3c, so these are not pre-registered).**
- 3a (tRNA sponge): ribosome-profiling reads (Caro et al., 2014) come from ENA at about 0.1 MB/s here, and the 20 runs total about 90 GB, so codon-level
  footprint densities cannot be computed in this session. The published per-gene translational efficiencies use pre-2012 gene IDs, and the current ID
  mappings (PlasmoDB downloads, now behind an API key) could not be reached. 3a is therefore reported as **not done** under the pre-registered rule,
  unless the ID mapping becomes available, in which case a gene-level test (TE of tract-bearing vs tract-free genes, length-matched) will be run and
  labelled as a substitute.
- 3c: the largest public proteome-wide antibody dataset is PhIP-seq (Raghavan et al., 2023, eLife; 238,068 tiled 62-aa peptides; 198 Ugandan
  children and adults), not a protein microarray. The pre-registered protein-level test is run on it as written. A peptide-level test (peptides overlapping
  N-rich vs charged LCRs) was added after the protein-level result was seen and is labelled post hoc.
- 3b: PLAAC with a Pf-proteome background needed `-a 0`. The first run silently used the S. cerevisiae background for both runs; this was corrected.

---

## Amendment 4 (2026-11-30, written after obtaining the PlasmoDB previous-ID table and before joining it to any outcome data)

**3a gene-level substitute (labelled as such).** Caro et al. (2014) per-gene ribosome-profiling data (Figure 2–source data 1), with old IDs mapped through
PlasmoDB "Previous ID(s)". If tracts slow elongation (tRNA sponge), ribosome density per mRNA, measured as translational efficiency (log2 TE), should be higher in
tract-bearing genes and rise with the fraction of the protein in tracts. Test: in each of the five stages and in the mean across stages, the partial Spearman
correlation of log2 TE with tract fraction (log protein length and mRNA level controlled), and tract-bearing vs tract-free genes in a regression with the same covariates.
"Sponge prediction met" if the mean-across-stages partial ρ > 0.1 with p < 0.01 *and* tract-bearing genes have higher TE (p < 0.01). Gene-level TE cannot
separate local pausing from initiation, so even a positive result would be weak support. A null or negative result argues against a proteome-wide translational role.

**Exportome benchmark.** Sargeant et al. (2006) exported-protein predictions (506 genes) mapped to current IDs. Report their overlap with our exported set and the
percentage of Sargeant genes carrying an N-rich tract, compared with other genes. Descriptive only.

---

## Amendment 5 (2026-11-30, written before the analyses below were run)

**5a. Is the exported-protein depletion about the secretory pathway or about gene age?**
- Secretory pathway: PlasmoDB SignalP 6.0 probability ≥ 0.5 defines signal-peptide proteins. Among non-exported proteins, compare signal-peptide with non-signal-peptide
  proteins (logistic, with log length, subtelomeric position and background N). If the depletion is a secretory-pathway effect, non-exported signal-peptide proteins
  will also be depleted (OR < 0.5, p < 0.01). If it is specific to export into the host cell, they will not (OR ≥ 0.5).
- Gene age: a gene is "Laverania-restricted" if it has no reciprocal-best-hit ortholog in any of *P. vivax*, *P. knowlesi*, *P. berghei*, *P. yoelii*,
  *P. gallinaceum* or *P. relictum*. Add this term to the exported-protein model, and repeat the exported vs other comparison within Laverania-restricted and within
  broadly conserved genes. If the depletion is a gene-age effect, the exported OR will move towards 1 (above 0.5) once age is controlled; otherwise it stays below 0.5.

**5b. Why do coding AAT runs carry more codon-step length alleles than non-coding runs?**
- Repeat context: for each run, the span of the merged AAT-type repeat region containing it (pure runs of ≥ 3 units merged across gaps ≤ 6 bp; the same
  definition as in item 1), plus the number of AAT-type units within ±60 bp. Refit the item-1 primary model with log context span as an added covariate.
  Prediction if context explains the excess: the coding OR falls below 1.5, or its 90% CI includes 1.
- Rate-matched calibration (replacing the logistic curve): compare each coding AAT class with the non-coding classes whose mutation-accumulation rate lies within
  a factor of two (same Pf8 metric; logistic with SNV density and call rate). Verdicts use the item-1 margins (OR 0.67–1.5).
