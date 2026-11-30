# Step 12: pre-registered tests for the eLife revision (items 1–5)

Date: 2026-11-30. Criteria in `PREREG.md`, fixed before data were seen, with three dated amendments (two written before the relevant data;
the item-3 deviations are recorded as post hoc). Every outcome is reported, including one failed control.

## Summary table

| item | test | pre-registered verdict | key numbers |
|---|---|---|---|
| 1 | coding vs non-coding AAT-type runs, in-frame length allele ≥ 5% (Pf8) | **coding more variable than neutral** | 26.7% vs 11.9%, OR 2.15 (90% CI 1.76–2.62), p = 3e-10 |
| 1 | same, frameshift allele ≥ 1% | **coding constrained** | 0.7% vs 17.4%, OR 0.026, p = 3e-66 |
| 1 | positive control: coding vs non-coding A/T homopolymers | **failed** (OR 0.83, threshold < 0.5) | homopolymer calls ≥ 12 bp are noise-dominated (see below) |
| 2 | power and equivalence for the null results | see table below | in vitro: equivalent; in vivo: constraint excluded (lower 90% bound 0.99) |
| 3a | tRNA sponge (gene-level substitute, amendment 4) | **not met** | tract-bearing genes have lower TE (−0.17 log2, p = 7e-4); partial ρ with tract fraction −0.05 |
| 3b | aggregation cost: tract length / PLAAC vs expression | **cost prediction not met** | partial ρ +0.13 (tract length), +0.14 (PLAAC LLR), both positive |
| 3c | immune smokescreen (PhIP-seq, Raghavan et al. 2023) | **not met** | protein level OR 1.03 (p = 0.77); peptides with N-rich tracts are *less* often targets (OR 0.78–0.81), charged-repeat peptides more (OR 2.2–2.7) |
| 4a | de novo indels in MA lines | **slippage prediction met** | AAT-type loci: 0/8,479 events below 8 units, 11/1,832 at ≥ 8 (p = 4e-7); coding 12+ units 1.5e-5 per locus per cycle, 12× (AT)n and 120× homopolymers of the same bin; 19/19 de novo indels inside tracts are in-frame |
| 4b′ | mutation-rate-calibrated neutral test | **consistent with neutral** | coding AAT 8+ units: observed/predicted OR 0.75 (90% CI 0.69–0.82); calibration self-check on non-coding (AT)n: 0.73; coding homopolymers 0.05 (method detects constraint) |
| 4c | recombination near young / polymorphic tracts | **not met** (OR < 2) | polymorphic vs monomorphic within 5 kb of a crossover/NCO: OR 1.30 (p = 0.003); young vs old OR 1.26 (p = 0.18) |
| 5 | across 39 eukaryotes: proteome homopeptide LCRs vs genome microsatellites | **general** | partial ρ 0.68 (p = 6e-6) controlling AT; PGLS slope p = 1e-9; AT content alone ρ 0.07 |

## Item 1: neutral baseline in Pf8 (amendment 1: unit = maximal pure AAT-type run)

29,786 regions; 4,867 coding (C-run) and 764 non-coding (N-run) AAT-type runs of ≥ 5 units; 7,330 coding and 16,825 matched non-coding A/T homopolymers ≥ 10 bp.
Models control run length (units, categorical), SNV density and AN fraction.

- **In-frame length alleles ≥ 5%**: coding 26.7%, non-coding 11.9%; OR 2.15 (90% CI 1.76–2.62), p = 3.5e-10. At ≥ 1%: 48.4% vs 29.7%, OR 1.96.
  Pre-registered verdict: coding runs are *more* variable than non-coding runs of the same pure length.
- **Frameshift alleles ≥ 1%**: coding 0.7%, non-coding 17.4%; OR 0.026 (90% CI 0.018–0.037), p = 3e-66.
- Splits (each against all non-coding runs; in-frame ≥ 5%): runs in young tracts OR 1.94; old tracts 1.48; outside dated tracts 2.51;
  genes required in vivo (*P. berghei* Essential/Slow) 2.23; dispensable in vivo 1.64; exported genes 1.09 (n = 78, CI 0.60–1.98).
- **Positive control failed as pre-registered.** Coding vs non-coding homopolymers, any length allele ≥ 5%: 16.8% vs 22.7%, OR 0.83 (threshold < 0.5).
  Post hoc diagnosis: in homopolymers of 12–15 bp, 83–93% of coding and 80–85% of non-coding loci carry "frameshift" calls at ≥ 1%. This is the known
  short-read error mode of long homopolymers. The MA lines show no de novo event in 3,082 coding homopolymers ≥ 12 units (item 4a), so the Pf8 calls there
  are mostly noise. At 10–11 bp, coding homopolymers carry frameshift alleles ≥ 5% far less often than non-coding (0.3% vs 5.8%; 2.3% vs 11.0%).
  The frameshift contrast in AAT runs above, and the coding-homopolymer result in 4b′, show that selection against frameshifts is detectable in these data.
- Reading: selection in natural infections removes frameshifts in these genes almost completely, but length changes in whole codons are not restrained;
  they are, if anything, more frequent than at non-coding repeats of the same pure length. The excess is unexplained here. Candidates are the longer repeat
  context of coding runs (most sit inside longer mixed tracts) and better callability; it is not explained by in vivo requirement.

## Item 2: power and equivalence (margin OR 0.67–1.5)

| null result | OR | 90% CI | minimum detectable OR (80% power) | verdict |
|---|---|---|---|---|
| in vitro essential vs dispensable (tracts, length allele ≥ 5%) | 1.11 | 0.95–1.30 | 0.77 / 1.29 | equivalent |
| *P. berghei* in vivo required vs dispensable | 1.23 | 0.99–1.53 | 0.69 / 1.44 | constraint excluded (lower bound 0.99); upper side inconclusive |
| among in vitro-dispensable genes: in vivo required vs not | 1.18 | 0.90–1.54 | 0.63 / 1.56 | reductions > 10% excluded; upper side inconclusive |
| exported vs other tracts (29 tracts) | 0.60 | 0.31–1.17 | 0.32 / 2.91 | underpowered |
| old-only vs young-only tract genes, essential (Fig. 6A) | 0.84 | 0.55–1.28 | 0.47 / 2.05 | underpowered |

## Item 3: named functional hypotheses

**3a tRNA sponge: gene-level substitute run after the PlasmoDB ID table was obtained (amendment 4).** Caro et al. (2014) per-gene log2 TE mapped through PlasmoDB Previous ID(s) (3,484 of 3,601 genes). Mean across stages: tract-bearing genes −0.17 log2 TE vs tract-free (p = 7e-4; log length and log mRNA controlled), partial ρ with tract fraction −0.048 (p = 0.02); ring and trophozoite stages similar, schizont null. Sponge prediction (higher ribosome density) not met. Caveats: gene-level TE mixes initiation and elongation, and repeats reduce footprint mappability. Original note: Codon-level footprint densities need the Caro et al. (2014) reads (20 runs, ~90 GB; ENA ~0.1 MB/s from here). The per-gene
translational-efficiency table (Figure 2–source data 1) uses pre-2012 gene IDs. No reachable mapping covers them: PlasmoDB downloads now need an API key,
and UniProt (158), NCBI (100 old_locus_tag), Ensembl and KEGG do not carry them. With a PlasmoDB API key from the user, the gene-level substitute test
(and the Sargeant 2006 exportome benchmark) can be run.

**3b aggregation cost.** PLAAC (Lancaster et al. 2014) on the Pf proteome, S. cerevisiae background (pre-registered) and Pf background (`-a 0`).
Among 1,275 genes with dated tracts, partial Spearman with blood-stage expression percentile (log protein length controlled):
total tract length +0.134 (p = 2e-6); tract fraction +0.146; PLAAC LLR +0.141 (p = 5e-7); PLAAC PRD score +0.165; LLR with Pf background +0.227.
The tolerated-cost prediction (ρ < −0.1) is not met. More highly expressed genes carry *longer*, more prion-like tracts (median total tract 69 aa in the
lowest expression quintile, 100–121 aa in the top two). This argues against a fitness cost large enough to purge tracts from highly expressed genes, and
fits chaperone buffering (Muralidharan et al. 2012) that would make tracts close to neutral. It does not by itself indicate function. Transcription-associated
mutagenesis, which would raise slippage in highly expressed genes, is an untested alternative.

**3c immune smokescreen.** PhIP-seq of 198 Ugandan children and adults (Raghavan et al. 2023): 4,693 seroreactive 3D7 peptides (4,578 matched
to the proteome sequence) in 1,487 proteins.
- Protein level (pre-registered): 43.9% of tract-bearing vs 20.5% of tract-free proteins have a reactive peptide, entirely explained by protein length
  (logistic with length, expression and exported status: N-rich OR 1.03, p = 0.77). Verdict: not met.
- Peptide level (post hoc): across 157,240 tiled peptides, peptides overlapping an N-rich tract are hits 2.4% of the time, against 2.7% for peptides with neither
  N-rich nor charged LCRs. Peptides overlapping charged (K/E/D) LCRs are hits 7.0% of the time. Adjusted: N-rich OR 0.81 (95% CI 0.72–0.91),
  charged OR 2.72. Within the 1,487 recognised proteins: N-rich OR 0.78 (p = 4e-5), charged OR 2.23.
- Reading: the repeat immunogenicity reported by Raghavan et al. concerns charged repeats; asparagine tracts are, if anything, under-targeted.
  Caveat: PhIP-seq may under-represent long homopeptide peptides through library construction.

## Exportome benchmark (amendment 4)
Sargeant et al. (2006) list: 459 genes mapped; 81% are in our exported set (370), covering 66% of ours. 4.1% carry an N-rich tract vs 35.0% of other genes (OR 0.079, p = 1e-49); the 45 Sargeant genes outside our set: 17.8%.

## Item 4: origin

**4a de novo mutation (MA lines).** Hamilton et al. 2017 (164 de novo indels; 3D7 clone tree) and McDew-White et al. 2019 (106 microsatellite indel
events; 123,722 classified loci).
- AAT-type trinucleotide loci: 0 events at < 8 units (8,479 loci), 11 at ≥ 8 units (1,832 loci), p = 4e-7. Coding ≥ 12 units: 1.49e-5 per locus per
  cycle (95% CI 0.64–2.9e-5); coding 8–11 units: 1.1e-6. Non-coding (AT)n ≥ 12 units: 1.2e-6; homopolymers ≥ 12: 1.2e-7.
- 19 de novo indels fell inside the 2,202 dated tracts, 1.8-fold the uniform expectation (p = 0.01; McDew-White 3.2-fold, p = 2e-4; Hamilton 0.96-fold).
  **All 19 are in-frame**, and 15 of the 19 are in all-Laverania tracts. Tract length mutates in culture today, in codon steps.
- Per-tract length-mutation rate: 0.8–3.1 × 10⁻⁶ per tract per 48-h cycle (Hamilton and McDew-White exposures).

**4b′ calibrated neutral test (amendment 2).** 119,416 3D7 microsatellites, each assigned the MA rate of its class; Pf8 length alleles ≥ 5% calibrated
against log10(rate) on non-coding classes (96,901 loci; slope p = 9e-143).
- Coding AAT-type 8+ units: observed 30.5% vs predicted 36.8%, OR 0.754 (90% CI 0.69–0.82) → pre-registered verdict "consistent with neutral".
  The calibration's own non-coding (AT)n 12+ class scores 0.728, so relative to the calibration's bias coding AAT repeats sit at ≈ 1.0.
- Coding homopolymers 8–11 (every length change a frameshift): 1.9% vs 27.5%, OR 0.051 → constrained. The method detects selection where it should.

**4c recombination.** 1,194 crossovers and 235 non-crossover conversion tracts (Miles et al. 2016 crosses). Within 5 kb: young 55.9% vs old 50.2%
(OR 1.26, p = 0.18); polymorphic 55.8% vs monomorphic 49.3% (OR 1.30, p = 0.003; logistic with length and age OR 1.26, p = 0.01).
Below the pre-set OR 2. Recombination is at most a minor modifier of length variation, not the engine of tract birth.

**Reading.** The origin is quantitatively accounted for by replication slippage. AAT-type runs mutate only once they reach about 8 units, then at rates 10–100× those
of other microsatellites. Tract length changes occur today in codon steps, and length variation in the field matches what these rates predict without selection.
Seed formation below 8 units cannot be measured in MA lines (no events), so the birth rate of new tracts remains a parameter this study cannot pin down.

## Item 5: across eukaryotes

39 eukaryotes (NCBI reference annotated assemblies, < 1 Gb), the four Plasmodium averaged into one point (36 points).
- % proteins with a single-residue LCR (≥ 14/20 identical) vs non-coding period-2 + 3 microsatellite density: partial Spearman (AT controlled) ρ = 0.68,
  p = 6e-6; raw ρ = 0.68; with AT content alone ρ = 0.07 (p = 0.68).
- PGLS (NCBI-taxonomy tree, Grafen branch lengths): slope 1.64 per log10 unit, p = 1e-9; AT p = 0.79. All 39 species: ρ 0.66, PGLS p = 6e-9.
- Residue-specific: N-tract proteins partial ρ 0.52 (PGLS p = 1e-6; AT also contributes, p = 1e-4, because AT-rich codons encode N);
  Q-tract proteins partial ρ 0.45 (PGLS p = 3e-6; AT n.s.).
- Examples: P. falciparum 2,758 microsatellites/Mb, 22.1% proteins with a homopeptide LCR; Dictyostelium 821/Mb, 32.7%. The AT-rich ciliates
  (*Tetrahymena*, *Paramecium*; non-coding AT 0.78–0.83) carry few microsatellites (33–36/Mb) and few homopeptide LCRs (2.4–3.7%). So does *Entamoeba*
  (AT 0.79; 23/Mb; 1.8%). GC-rich *Chlamydomonas* has many microsatellites and many (alanine/glycine) homopeptides.
- Pre-registered verdict: **general**. Across eukaryotes, the abundance of homopeptide repeats in proteins follows the genome's tendency to form short tandem
  repeats, not its base composition. The amino acid in the repeat follows the codon composition.
- Caveats: assembly quality varies, and collapsed repeats under-count microsatellites. The tree is taxonomy-based, without dated branch lengths.

## Files
PREREG.md; power_equivalence.py/json; make_baseline_regions.py, regions_step12.tsv, reg_js.json, pf8_scan_node.js, pf8_scan_records.tsv.gz,
neutral_baseline.py/json, neutral_baseline_regions.tsv; denovo_indels.py/json; make_ms_regions.py, ms_regions.tsv, pf8_scan_ms_records.tsv.gz,
calibrated_neutral.py/json; recombination_test.py/json; plaac_pf*.tsv, aggregation_expression.py/json; seroreactivity_test.py/json;
species_taxa.tsv, species.tsv, fetch_genomes.sh, measure_species.py, species_measures.tsv, lineages.json, xeuk_stats.py/json.
External inputs (public): Hamilton et al. 2017 NAR Supp Tables; McDew-White et al. 2019 GBE Supp Tables; Miles et al. 2016 Pf-crosses tbl_co.txt
and tbl_conversion_tracts.txt (Zenodo 18760865); Raghavan et al. 2023 eLife Supplementary file 1; NCBI RefSeq Pf3D7 genome (GCF_000002765.6);
39 NCBI genome packages listed in species.tsv; PLAAC (github.com/whitehead/plaac).
