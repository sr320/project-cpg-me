# project-cpg-me: plan

Comparative germline methylation (CpG O/E) across invertebrate taxa, computed from public
sequence data on whatever machine is free, merged into one dataset, and tested against
resilience and invasion traits.

Starting point: Dimond & Roberts 2015 (Mol Ecol, doi:10.1111/mec.13414). Across six coral
transcriptomes, CpG O/E was bimodal; low-CpG O/E (historically methylated) genes were enriched
for housekeeping functions, high-CpG O/E (sparsely methylated) genes for inducible functions,
and environmentally responsive genes sat in the high-CpG O/E class. This project asks whether
that structure, measured the same way in many species, carries signal about how a species
copes with new or changing environments.

## 1. Questions

1. How do the shape of the CpG O/E distribution (bimodality, fraction of low-CpG O/E genes,
   separation of the two modes) and its functional partitioning vary within and among taxa?
2. For shared orthologs, which genes keep the same methylation class across taxa and which
   switch?
3. Do species-level CpG O/E features covary with resilience or invasion traits once phylogeny
   is accounted for?

Question 3 is a hypothesis test, not a given. "Prediction" is the last phase and only
happens if 1 and 2 show a signal worth modelling.

## 2. Taxa

| Group | Seed species (genome-annotated first) | Contrast available |
|---|---|---|
| Bivalves | *Crassostrea gigas*, *C. virginica*, *Ostrea lurida*, *Mytilus galloprovincialis*, *M. edulis*, *Dreissena polymorpha*, *D. rostriformis*, *Corbicula fluminea*, *Mercenaria*, *Pecten*, *Panopea* | global invaders vs. range-restricted natives |
| Corals | *Acropora* spp., *Pocillopora*, *Stylophora pistillata*, *Montipora capitata*, *Porites* spp., *Orbicella faveolata*; the six species from the 2015 paper for replication | bleaching-susceptible vs. tolerant |
| Lanternfly relatives | *Lycorma delicatula* plus other Hemiptera: planthoppers (*Nilaparvata*, *Laodelphax*, *Sogatella*), *Halyomorpha halys*, *Bemisia tabaci*, aphids, *Homalodisca* | invasive pests vs. non-invasive congeners |
| Tunicates | *Ciona intestinalis/robusta*, *Botryllus schlosseri*, *Botrylloides*, *Styela clava*, *Didemnum vexillum*, *Halocynthia*, *Oikopleura* | several of the best-known marine invaders |
| Sea stars | *Acanthaster planci*, *Asterias rubens*, *A. amurensis*, *Pisaster ochraceus*, *Pycnopodia helianthoides*, *Patiria miniata* | outbreak/invasive species; wasting-disease susceptible vs. resistant |

Two things to settle before building the manifest:

- **"Flies."** The spotted lanternfly (*Lycorma delicatula*; invasive in Japan, Korea, and the
  US) is a planthopper (Hemiptera: Fulgoridae), not a dipteran. Its relatives are Hemiptera,
  which have functional DNMT1/DNMT3 and gene body methylation. True flies (Diptera) have lost
  most of that machinery and show a single CpG O/E mode near 1. The plan uses Hemiptera as the
  group and keeps two or three Diptera (*Drosophila*, *Aedes*) as a negative control.
  Confirmed 2026-11-23: Hemiptera is the focal insect group.
- **Outgroup/controls.** One well-characterised species per mode: *Apis mellifera* and
  *Nematostella vectensis* (clear bimodality), *Drosophila* (none).

## 3. Data sources

Priority order per species; record which tier was used, because tiers are not interchangeable.

1. **Annotated genome** (NCBI Datasets, RefSeq then GenBank; Ensembl Metazoa as a second
   source). Gives CDS, mRNA, and full gene bodies including introns.
2. **Transcriptome assembly** (NCBI TSA, or the assemblies behind published papers). This is
   what the 2015 paper used. Coral TSA assemblies need symbiont and bacterial contigs removed.
3. **Raw RNA-seq only** (SRA). Deferred; assembling is the only expensive step in the whole
   project and should be used only to fill important gaps.

Validation data: published WGBS/MBD-BS gene-level methylation where it exists (*C. gigas*,
*C. virginica*, *Acropora*, *Stylophora*, *Montipora*, *Pocillopora*, *Ciona*, *Nilaparvata*,
*Apis*) to check how well CpG O/E tracks measured methylation in each taxon.

Trait data: WRiMS/WoRMS and GISD (introduced/invasive status), NEMESIS, OBIS/GBIF (range
size, latitudinal and thermal breadth), EPPO/CABI for insects, coral trait database
(bleaching response), literature for thermal limits and disease susceptibility.

## 4. Per-species computation

One command per accession, same on every machine, no cross-species dependencies.

```
cpgme run GCF_902806645.1        # fetch -> extract -> compute -> fit -> write
```

Steps:

1. Fetch genome, GFF, CDS, protein with `datasets download genome accession`; verify checksums.
2. Build feature sets: longest-isoform CDS per gene, mRNA, full gene body, introns, and 1 kb
   upstream. CDS is the cross-species comparable unit; gene body is the biologically closer one.
3. Compute per feature: length, counts of C, G, CG, GC, then

   `CpG O/E = (n_CG / (n_C * n_G)) * (L^2 / (L - 1))`

   plus GpC O/E as a control for base-composition effects, and GC content. Drop features
   under 300 bp or with more than 5% N.
4. Fit 1- and 2-component Gaussian mixtures; record BIC for each, component means, SDs,
   mixing proportion, the intersection threshold, and a per-gene posterior for the low class.
5. Functional annotation: eggNOG-mapper on the protein set (GO, KEGG, COG), mapped to GO Slim
   as in the 2015 paper.
6. Write outputs (below) and a provenance file.

Output contract, one directory per accession:

```
results/<accession>/
  features.tsv.gz    gene_id, feature, length, n_C, n_G, n_CG, n_GC, gc, cpg_oe, gpc_oe, p_low
  summary.json       n_genes, mixture fits, BIC delta, frac_low, mode means, threshold
  annotation.tsv.gz  gene_id, GO, GO Slim, KEGG, COG, eggNOG OG
  provenance.json    accession, source tier, tool versions, git commit, host, date, checksums
```

Everything downstream reads only these files. Sequence data is never committed.

## 5. Running on many machines

The per-species job is small (minutes, a few GB of RAM for most genomes), so the design goal
is zero coordination, not throughput.

- **Manifest.** `manifest/species.tsv` in git is the single source of truth: taxon group,
  species, taxid, accession, tier, status of trait data. Adding a species is a pull request.
- **Sharding instead of locking.** Each machine runs `cpgme run-shard --shard k/N`, which
  takes the accessions whose hash falls in its slice. No machine needs to know what the others
  are doing, and re-running is harmless because a job is skipped if `provenance.json` exists
  with matching manifest row and code version.
- **Same environment everywhere.** One locked conda/pixi environment (Linux x86-64 and
  macOS arm64), so laptops and Raven produce identical numbers. A test fixture (one small
  genome with known output) runs on each machine before it contributes.
- **Division of labour.** The plan (2026-11-23) was one shard each on hete, chlo, raven and
  klone. In practice (2026-11-28) Raven does everything (`manifest/machines.tsv`): Phase 2
  runs as eight parallel shards on Raven (`scripts/run_phase2.sh`, `--shard k/8`; more
  shards hit NCBI rate limits), followed by BUSCO, eggNOG-mapper (`scripts/annotate_all.sh`),
  and later OrthoFinder and the merge. hete and chlo did not resolve and klone needs Duo 2FA.
  Sharding still lets another machine join later without coordination.
- **Collecting results.** Results stay on Raven (`~/github/project-cpg-me/results`), which
  builds the merged tables. Analysis and dashboard builds on the Mac copy what they need with
  scp or tar over ssh (rsync to Raven hangs). The planned Gannet sync is not used. Outputs
  are small enough that the merged tables can also be versioned as release assets.
- **Status.** `cpgme status` compares manifest against the shared results directory and
  prints what is done, missing, or stale.

## 6. Merge and comparative analysis

1. **Merged tables** (Parquet): all per-gene rows; one species-level row per accession.
2. **Orthology.** OrthoFinder across all proteomes, with BUSCO metazoa single-copy genes as a
   conservative core set. Each orthogroup gets a vector of methylation class across species.
3. **Species-level features.** Bimodality (BIC delta, dip test), fraction low, mode
   separation, median CpG O/E of stress-response/immune/housekeeping GO Slim sets, and the
   CpG O/E of genes in expanded families.
4. **Similarities.** Orthogroups with conserved class across all five groups; test whether
   the housekeeping/inducible split from corals holds everywhere.
5. **Differences.** Orthogroups that switch class between clades or between contrasted
   species within a clade; lineage-specific shifts in the whole distribution.
6. **Expression link.** Where public stress-response RNA-seq exists, test whether
   differentially expressed genes sit in the high-CpG O/E class, as in the 2015 paper.

## 7. Trait association and prediction

- Build `traits/species_traits.tsv` with a source citation for every value.
- Test association with phylogenetic methods (PGLS, phylogenetic logistic regression) on a
  time-calibrated tree (TimeTree plus published phylogenies). Species are not independent
  data points; uncorrected correlations across five phyla would mostly recover phylogeny.
- Prefer within-clade paired contrasts (invasive vs. non-invasive congeners; tolerant vs.
  susceptible corals) over pooled cross-phylum models.
- Only then fit predictive models, evaluated by leaving out whole clades, and report them
  with the effect sizes from the contrasts rather than as a standalone classifier.

## 8. Known limits

- CpG O/E records methylation over evolutionary time in the germline. It is not the current
  methylome and says nothing directly about plastic, environmentally induced methylation.
- Genome and transcriptome tiers give different values for the same species; compare within
  tier, and use species with both to quantify the offset.
- Annotation quality varies a lot. Fragmented gene models and missing genes shift the
  distribution; BUSCO completeness goes into every species row as a covariate and a filter.
- GC content and mutation bias differ across lineages; GpC O/E is carried through for this.
- Invasion status depends partly on opportunity (shipping, aquaculture) and on which species
  get sequenced. Invaders are over-represented among sequenced genomes.
- The number of independent contrasts per group will be small. Some groups may only support
  descriptive results.

## 9. Phases

| Phase | Work | Done when |
|---|---|---|
| 0. Pilot | Implement `cpgme run`; process two species per group plus controls; reproduce the bimodal distribution and GO Slim ordering for *Acropora* from the 2015 paper | Pilot species match published patterns; controls behave as expected |
| 1. Manifest | Query NCBI for all annotated genomes in the five groups; add TSA assemblies for gaps; review list | Manifest merged, with tier and BUSCO threshold per row |
| 2. Distributed run | Lock environment, validate each machine on the fixture, run shards, collect results | `cpgme status` shows all rows done |
| 3. Validation | Compare CpG O/E with published gene-level methylation per group | Correlation and misclassification rate reported per taxon |
| 4. Merge | Orthology, merged tables, species-level features | Parquet tables and a descriptive report |
| 5. Traits | Assemble trait table; phylogeny; contrasts and PGLS | Association results with effect sizes |
| 6. Prediction | Clade-held-out models, if phase 5 supports it | Written assessment of what is and is not predictable |

## 10. Repository layout

```
manifest/     species.tsv, machines.tsv
cpgme/        fetch, extract, compute, fit, annotate, merge, status
envs/         locked environment
tests/        fixture genome and expected output
traits/       species_traits.tsv with sources
analysis/     Quarto notebooks for phases 3-6
results/      gitignored; synced to shared storage
```

## 11. Decisions needed

Settled:
- Hemiptera is the insect group, with Diptera as negative control.
- Merged results were to live on Gannet (2026-11-23); superseded by the Raven setup in the
  next entry.
- Machines (2026-11-23, revised 2026-11-28): the plan was four shards on hete, chlo, raven
  and klone. In practice everything ran on Raven: the Phase 1 BUSCO scoring, Phase 2 (all
  106 rows, eight parallel shards with `scripts/run_phase2.sh`) and eggNOG-mapper
  (`scripts/annotate_all.sh`). hete and chlo did not resolve, Gannet refused the SSH key and
  klone needs Duo 2FA, so none could be driven unattended. Results live on Raven under
  `~/github/project-cpg-me/results` (data/ is a symlink to shared storage) and are copied to
  the Mac with scp or tar over ssh (rsync to Raven hangs). Section 5 and
  `manifest/machines.tsv` describe this setup.
- Phase 1 genome manifest (2026-11-26): `cpgme candidates` lists every current annotated
  NCBI assembly in Scleractinia, Bivalvia, Hemiptera, Tunicata and Asteroidea, one per
  species (manifest/candidates.tsv, 113 species). Inclusion: BUSCO metazoa_odb10 completeness
  of the annotation >= 0.80, from the NCBI report or, for GenBank annotations NCBI does not
  score, from scripts/busco_candidates.sh (protein mode, one protein per gene; reads about
  0-4 points below NCBI's own scores on two calibration species). 98 pass and are merged into
  species.tsv (102 rows with the two transcriptome rows and two controls). Excluded: Corizus,
  Tegillarca (< 0.71), Aphis glycines, Chamelea, Cyamophila (0.787-0.792), A. digitifera,
  Oikopleura, Diaphorina (atypical) and non-scleractinian anthozoans.
- Phase 1 transcriptome gaps (2026-11-26): seed species from section 2 with no annotated
  genome were searched for NCBI TSA projects (scripts/tsa_search.py) and scored with the same
  BUSCO rule on the longest ORF per contig. Added: *Corbicula fluminea* (GFYR01, 0.968),
  *Dreissena rostriformis bugensis* (GHIX01, 0.920; GHRL01 0.745 not used), *Halocynthia
  roretzi* (GKLY01, 0.918), *Sogatella furcifera* (GFWP01, 0.843). Below 0.80: *Montipora
  capitata* (GFRO01, 0.650), *Pisaster ochraceus* (GAVN01, 0.431). No TSA: *Ostrea lurida*,
  *Panopea generosa*, *Botrylloides leachii/violaceus*, *Didemnum vexillum*, *Pycnopodia
  helianthoides*. Manifest: 106 rows. No coral TSA was added, so symbiont filtering is not
  needed yet.

Open:
1. Whether transcriptome-only species are in scope for the first pass or deferred.
2. The six coral species of the 2015 paper (for replication) are not identified in the
   manifest yet; their transcriptomes would need symbiont filtering.
3. Remaining gaps (no TSA, or TSA below BUSCO 0.80): unannotated genome assemblies would need
   gene prediction, which is out of scope for now.

## 12. Results to date

### Functional annotation, all species (2026-11-27)

`cpgme annotate` (eggNOG-mapper 2.1.13, eggNOG DB 5.0.2) ran on Raven for the 87 manifest
rows not covered by the pilot (`scripts/annotate_all.sh`, about 7-10 min per species, no
failures), so all 106 rows now have a GO Slim test. A median of 45 % of genes per species
get a GO Slim term (24-66 %; lowest in *Mytilus coruscus*).

Housekeeping vs inducible GO Slim genes, focal species (one-sided Mann-Whitney; a gap means
housekeeping genes have significantly lower CpG O/E, p < 0.05). rb = median rank-biserial
correlation, below zero when housekeeping genes are lower:

| Group | Gene body: gap / species | rb | CDS: gap / species | rb |
|---|---|---|---|---|
| Bivalves | 26 / 26 | −0.38 | 28 / 28 | −0.47 |
| Corals | 21 / 21 | −0.39 | 21 / 21 | −0.30 |
| Hemiptera | 31 / 36 | −0.34 | 31 / 38 | −0.21 |
| Tunicates | 11 / 11 | −0.36 | 12 / 12 | −0.19 |
| Sea stars | 4 / 4 | −0.22 | 4 / 4 | −0.24 |
| All | 93 / 98 | | 96 / 103 | |

- The 2015 coral pattern holds in every species of four groups. All exceptions are Hemiptera.
- No gene-body gap: the delphacids *Laodelphax* and *Nilaparvata*, the mirid *Nesidiocoris*,
  and the scale insects *Parthenolecanium* and *Planococcus* (rb +0.36, a reversed gap).
  For CDS, also *Aquarius* and the transcriptome rows *Cyrpoptus* and *Sogatella*.
- Controls: *Apis mellifera* has a gap (gene body −0.39); *Drosophila melanogaster* has none
  (+0.12), as expected.

### GC content and gene length (2026-11-27)

`analysis/covariate_check.py` on all 106 rows (206 species × feature rows; the 38 rows from
the pilot reproduce exactly). CpG O/E is adjusted for GC and length over all genes, and the
housekeeping vs inducible test is repeated on the residuals.

| Group | Gene body: gap kept / gap before | share of raw gap retained | CDS: kept / before | retained |
|---|---|---|---|---|
| Bivalves | 26 / 26 | 0.95 | 28 / 28 | 1.01 |
| Corals | 21 / 21 | 0.79 | 21 / 21 | 0.79 |
| Hemiptera | 30 / 31 | 0.36 | 26 / 31 | 0.22 |
| Tunicates | 11 / 11 | 0.61 | 10 / 12 | 0.40 |
| Sea stars | 4 / 4 | 1.05 | 4 / 4 | 0.83 |
| All | 92 / 93 | | 89 / 96 | |

(Retained: median adjusted / raw difference between classes.)

- Gene body: the gap survives in all but *Apolygus lucorum*, whose raw gap is tiny (−0.08).
- CDS: lost in five Hemiptera (*Laodelphax*, *Apolygus*, *Ranatra*, *Cimex*, *Adelges*) and
  two colonial tunicates (*Botryllus*, *Aplidium*), all with small raw gaps (−0.05 to −0.20).
- In Hemiptera and tunicates the adjustment removes more of the gap. As in *Apis*, where
  housekeeping genes are AT-rich and WGBS shows they are still far more methylated, this
  is expected if methylation itself has lowered GC; it is not evidence against methylation.
- GpC O/E composition control: small housekeeping-lower GpC gaps reach significance in 61 of
  98 gene-body and 30 of 103 CDS tests because each species has thousands of genes, but
  they are much weaker than the CpG gaps (largest in coral gene bodies, median −0.13 vs
  −0.39 for CpG) and often reversed in Hemiptera, tunicates and sea stars.
- Expression breadth is still not included.

Outputs: `analysis/covariate_check.tsv`, `covariate_check_wgbs.tsv`, and the dashboard.

### Orthology (2026-12-01)

OrthoFinder 2.5.5 (DIAMOND, container on Raven) ran on the 106 proteomes, one protein per gene
(the same set eggNOG-mapper used), with `scripts/orthofinder.sh`. It took about 3.5 days
(2026-11-28 to 12-01): searches about 26 h, orthogroups at 28 h, and then one gene tree
(OG0000000, 19,928 genes) took about two days in fastme on one core. Results are on Raven
in `data/orthofinder/all/out/Results_all/` (55 GB).

| | |
|---|---|
| Genes in orthogroups | 2,353,437 of 2,443,299 (96.3 %) |
| Orthogroups | 76,983 (median size 5); 18,362 species-specific (3.5 % of genes) |
| Hierarchical orthogroups (N0) | 89,237 |
| Present in all 106 species | 710; none single-copy in all |
| Present in all five focal groups | 5,775 |
| Single-copy in ≥ 80 % of focal species | 2,961 (2,945 of them in all five groups) |
| Single-copy in ≥ 90 % of focal species | 1,079 |

- No orthogroup is single-copy in every species, so the conserved-class analysis (section 6,
  item 4) will use near-single-copy orthogroups (for example ≥ 80 % of species) or the
  pairwise orthologues, plus the BUSCO core set.
- OrthoFinder's species tree is not usable. Its root separates Hemiptera from everything
  else, putting *Apis* and *Drosophila* with the other groups. Rerooted on corals, every
  group is monophyletic and the insects form one clade, but tunicates come out next to the
  insects and sea stars outside both bivalves and tunicates, a long-branch artefact of
  the fast-evolving tunicates. Phylogenetic tests keep using the Open Tree topology (as
  `analysis/phylo_invasion.py` does).
