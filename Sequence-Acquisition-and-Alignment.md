# Sequence Acquisition, Quarantine & Multiple Sequence Alignment

[← Home & Tool Navigator](Home) • [Next: Phylogenomics & Molecular Clocks →](Phylogenomics-and-Molecular-Clocks)

Sequence quality errors—such as misannotated antisense strands, PCR chimeras, nuclear mitochondrial pseudogenes (`NUMT`s), arbitrary circular mitogenome linearization boundaries, and unanchored hypervariable rDNA expansion segments—propagate exponentially into downstream substitution models and molecular clocks. `crvscience-labs` addresses ingestion, validation, alignment, and visual inspection across five complementary subsystems: **`seqnet-runie`** (`bio-suite-seqnet`), **`super-blast`** (Tool `#34`), **`mafft-native`** / **`gotoh-msa`** (Tool `#1`), **`runie-align-view`**, and **`bio-suite fetch`**.

---

## 1. `bio-suite seqnet-runie` & the `bio-suite-seqnet` Workspace Crate

**Source modules:** `seqnet/src/{lib,config,entrez,db,neurons,neural_tensor,otu,align_nexus}.rs`, `src/seqnet_runie.rs`, `benchmarks/coleoptera_backbone.json`

`bio-suite-seqnet` is a standalone Rust workspace crate (`seqnet/`) integrated into `bio-suite` through `bio-suite seqnet-runie`. Unlike static accession scripts, it queries NCBI Entrez with incremental modification-date (`mdat`) watermarks, routes every accession through deterministic hard gates plus a `candle-core` hybrid neural consensus classifier into a non-destructive SQLite `quarantine_ledger`, assembles voucher-linked OTUs with iterative gap-refill feedback, and scores recovered backbone clades directly against pre-registered phylogenomic ground truths.

### CLI Flags & Defaults

```bash
# Full Coleoptera backbone run (uses default pre-registered Coleoptera spec)
cargo run --release --bin bio-suite -- seqnet-runie \
  --benchmark benchmarks/coleoptera_backbone.json \
  --run-dir runs/seqnet_runie_coleoptera_backbone \
  --db-path cache/seqnet_coleoptera_backbone.sqlite \
  --db-id CRV-COLEOPTERA-BACKBONE-DB01 \
  --retmax 40 \
  --refill-directives 60 \
  --min-coverage 0.75 \
  --max-epochs 8

# Cold offline replay against an existing SQLite archive (zero NCBI network calls)
bio-suite seqnet-runie \
  --benchmark benchmarks/coleoptera_backbone.json \
  --db-path cache/seqnet_coleoptera_backbone.sqlite \
  --db-id CRV-COLEOPTERA-BACKBONE-DB01 \
  --offline \
  --out runs/coleoptera_offline_replay.json
```

| Flag | Default (`src/main.rs`) | Description |
| :--- | :--- | :--- |
| `--benchmark` | `benchmarks/coleoptera_backbone.json` | Path to pre-registered JSON benchmark defining target `loci`, `sampling_families`, `scored_clades`, and `report_only_clades`. |
| `--run-dir` | `runs/seqnet_runie_coleoptera_backbone` | Output workspace for NEXUS matrices, per-epoch logs, and tree/summary artifacts. |
| `--db-path` | `cache/seqnet_coleoptera_backbone.sqlite` | SQLite WAL archive storing cached INSDSeq sequences, `entrez_sync_watermarks`, `quarantine_ledger`, and OTU state. |
| `--db-id` | `CRV-COLEOPTERA-BACKBONE-DB01` | Partition identifier isolating runs inside shared SQLite files (`database_id`). |
| `--retmax` | `40` | Maximum accessions fetched per locus/taxon Entrez `esearch` query (`NCBI_API_KEY` enables `9.5 req/s`, else `2.9 req/s`). |
| `--refill-directives` | `60` | Maximum `GapRefillDirective` passes dispatched per OTU refinement loop. |
| `--min-coverage` | `0.75` | Minimum valid-locus coverage ratio (`min_locus_coverage_ratio`) required for final OTU retention in `seqnet-runie` (`ConsensusConfig` standalone default `0.90`). |
| `--max-epochs` | `8` | Upper bound on iterative RuNIE–SeqNet closed-loop convergence epochs. |
| `--offline` | `false` | Disables all `eutils.ncbi.nlm.nih.gov` HTTP requests and replays strictly from SQLite cache. |

### 5-Stage Closed-Loop Pipeline Architecture

1. **Entrez INSDSeq Stratified Acquisition (`seqnet/src/entrez.rs`):** Executes `esearch.fcgi` (`db=nuccore&retmode=json&idtype=acc`, appending `datetype=mdat&mindate=...&maxdate=...` on incremental syncs) followed by HTTP `POST` `efetch.fcgi` (`rettype=gbc&retmode=xml`). Batch chunk size defaults to `100` (or `40` for complete mitogenomes), with deterministic exponential backoff retries (`[0, 2, 5, 12] s`). The custom INSDSeq parser extracts organism binomen, full taxonomy chain, specimen `voucher_id`, country/locality qualifiers, lat/lon coordinates, and exact CDS/rRNA sub-region coordinates.
2. **SQLite WAL Store & Non-Destructive `quarantine_ledger` (`seqnet/src/db.rs`, `seqnet/src/neurons.rs`, `seqnet/src/neural_tensor.rs`):** All state transitions are persisted atomically in SQLite WAL tables (`sequences`, `entrez_sync_watermarks`, `quarantine_ledger`) partitioned by `database_id`. Before any sequence enters OTU assembly, `neurons.rs` computes a skepticism prior (`skep_prior = 1.0 - exp(-0.38 × max(0, prior_q - 0.5 × prior_pass))`) and evaluates five deterministic hard rejection rules plus an `8 → 16 → 1` `HybridConsensusWeights` neural consensus gate (`tanh` hidden layer, `quarantine_prior_gain = 1.85`, `neural_pass_threshold = 0.62`):
   - `SEQUENCE_LENGTH_OUT_OF_BOUNDS` — violates per-locus `min_bp..max_bp` length bounds.
   - `EXCESS_AMBIGUOUS_BASES` — ambiguous/masked fraction exceeds `max_ambig_fraction` (default `0.05`).
   - `INTERNAL_STOP_CODON_NUMT` — detects premature in-frame stop codons across all 3 forward reading frames under NCBI Table `1` (nuclear) or Table `5` (invertebrate mitochondrial).
   - `REGION_OUTSIDE_LOCUS_CORE` — targeted homologous CDS/rRNA feature falls below `region_min_core_coverage` (`0.60`) or `region_core_support` (`0.50`).
   - `WITHIN_LOCUS_K2P_SAMPLE_SWAP` — flags taxonomic label swaps when within-locus K2P Z-score exceeds `k2p_z > 3.2` (with robust MAD floor `0.035`) AND 5-mer Jaccard similarity drops below `kmer_sim < 0.72`.
   - `LOW_HYBRID_NEURAL_CONSENSUS` — neural gate confidence `< 0.62`. Quarantined records remain auditable and reversible in `quarantine_ledger` rather than being deleted.
3. **Voucher-Aware OTU Assembly & Iterative Gap-Refill (`seqnet/src/otu.rs`):** Merges conspecific accessions prioritizing shared museum/collector `voucher_id`, computes matrix occupancy, and issues `GapRefillDirective` queries for missing loci whenever taxon coverage meets `refill_min_coverage` (`0.55` default; `0.50` in `seqnet-runie`).
4. **Partitioned NEXUS & Supermatrix Export (`seqnet/src/align_nexus.rs`):** Aligns each locus, strips overhanging columns, and writes `TAXA`, `DATA INTERLEAVE=YES`, `SETS` (`CHARSET` per locus and `pos1`/`pos2`/`pos3` codon partitions, `CHARPARTITION GenomicCompartment`, `TAXSET Genus_*`), `NOTES`, and `BIOSUITE_METADATA`.
5. **Pre-Registered Clade Validation & Multi-Regime Scoring (`src/seqnet_runie.rs`):** Runs ModelTest + BIONJ-NNI ML (`unrecoded` and `RY3`) + Quartet MSC (`LPP`) on the assembled matrix and checks monophyly / stem recovery against pre-registered clades in `benchmarks/*.json`.

### Benchmark Input (`benchmarks/coleoptera_backbone.json`) & Report JSON (`SeqnetRunieReport`)

Input benchmark specification snippet (`benchmarks/coleoptera_backbone.json`):

```json
{
  "benchmark_id": "coleoptera-backbone-v1",
  "loci": ["SSU_18S", "LSU_28S", "COI", "rrnL_16S"],
  "sampling_families": {
    "archostemata_myxophaga": ["Cupedidae", "Hydroscaphidae"],
    "adephaga": ["Carabidae", "Dytiscidae", "Gyrinidae", "Haliplidae"],
    "polyphaga_early": ["Scirtidae", "Clambidae", "Staphylinidae", "Hydrophilidae", "Scarabaeidae"],
    "elateriformia_bostrichiformia": ["Buprestidae", "Elateridae", "Lampyridae", "Dermestidae", "Ptinidae"],
    "cucujiformia": ["Cleridae", "Nitidulidae", "Coccinellidae", "Tenebrionidae", "Meloidae", "Cerambycidae", "Chrysomelidae", "Curculionidae"]
  },
  "scored_clades": [
    { "id": "polyphaga", "label": "Polyphaga", "families": ["Scirtidae", "Staphylinidae", "Scarabaeidae", "Elateridae", "Coccinellidae", "Tenebrionidae", "Cerambycidae", "Chrysomelidae", "Curculionidae"] },
    { "id": "phytophaga", "label": "Phytophaga (Chrysomeloidea + Curculionoidea)", "families": ["Cerambycidae", "Chrysomelidae", "Curculionidae"] }
  ],
  "report_only_clades": ["hydradephaga", "staphyliniformia", "scarabaeoidea"]
}
```

Representative `SeqnetRunieReport` output fields (`src/seqnet_runie.rs`):

```json
{
  "benchmark_id": "coleoptera-backbone-v1",
  "run_dir": "runs/seqnet_runie_coleoptera_backbone",
  "seqnet_run_id": "seqnet-run-coleoptera-backbone-v1",
  "seqnet_converged": true,
  "seqnet_epochs": 3,
  "sequences_cached": 412,
  "sequences_fetched_live": 118,
  "sequences_quarantined": 27,
  "otus_assembled": 24,
  "families_sampled": ["Carabidae", "Cerambycidae", "Chrysomelidae", "Coccinellidae", "Curculionidae"],
  "families_missing": [],
  "matrix_occupancy": 0.918,
  "supermatrix_length": 4820,
  "supermatrix_ln_l": -41892.3412,
  "supermatrix_ry3_ln_l": -31904.1185,
  "supermatrix_rcfv_4state": 0.0894,
  "supermatrix_rcfv_ry3": 0.0241,
  "msc_normalized_quartet_score": 0.9462,
  "validation_supermatrix_ry3": { "clades_scored": 9, "clades_recovered": 9 },
  "stage_seconds": { "seqnet_acquisition": 4.82, "supermatrix_ml_ry3": 1.34, "quartet_msc": 0.09 }
}
```

---

## 2. Tool `#34` — `super-blast` & `super-blast-compare` (`barcode-blast`, `jit-blast`)

**Source modules:** `src/super_blast.rs`, `src/super_blast_calibration.rs`
**Validation cohort & speedup:** `VAL-SET-022` (`12` cohorts: 6 Dev + 6 Untouched Reserve, `4,964` residues) — `0.0000` MAE on Raw score, Bit-score, `%Identity`, and `K2P` (`r = 1.0000`), `100%` rev-comp & chimera accuracy, `4.06×` speedup vs. `Biopython v1.88` (`Bio.Align.PairwiseAligner`) + `SciPy v1.18.1`.

```bash
bio-suite super-blast --out ../labs/releases/super-blast-calibration.json
# Equivalent aliases:
bio-suite super-blast-compare
bio-suite barcode-blast
bio-suite jit-blast
```

### Five Algorithmic Stages (`src/super_blast.rs`)

1. **Automatic 4-Biotype Detection & 32-bp DUST Filter (`detect_sequence_biotype`, `compute_dust_low_complexity_fraction`):**
   Every query and subject string is profiled on character frequencies and `32-bp` sliding-window Shannon entropy (`h2 < 1.65` or dominant mono-residue fraction `≥ 0.68` triggers DUST low-complexity masking) before selecting Karlin–Altschul scoring matrices:

| `SuperBlastBiotype` | Detection Gate | Word Size `w` | Karlin–Altschul `(λ, K)` | Match / Mismatch or Matrix | Gap Open / Extend |
| :--- | :--- | :---: | :--- | :--- | :---: |
| **`DNA`** | Valid DNA proportion with `U ≤ T` | `7` / `9` | `(0.625, 0.410)` | `+2 / −3` | `−5 / −2` |
| **`RNA`** | `U > T` and `(A+C+G+U) ≥ 0.88` | `7` / `9` | `(0.625, 0.410)` | `+2 / −3` (`U ≡ T`) | `−5 / −2` |
| **`Protein`** | Amino-acid composition outside ACGTU dominance | `3` | `(0.267, 0.041)` | `BLOSUM62` | `−11 / −1` |
| **`Other` (Standard Language)** | Printable text / non-biological corpus | `4` | `(0.385, 0.120)` | `+3 / −2` | `−4 / −1` |

2. **Execution Sensitivity Crossover Router (`analyze_execution_strategy`):** Computes `M*` crossover batch threshold between index-build cost and linear Smith–Waterman–Gotoh scan cost (`smith_waterman_gotoh_strand`):
   - **`OnTheFlyDirectInMemory`**: chosen when `num_targets ≤ 4`, `total_target_volume < 350,000`, and `expected_query_batches == 1`. Avoids hash-index allocation overhead entirely.
   - **`JustInTimeTransientIndex`**: chosen when `expected_query_batches < M*` and `total_target_volume < 500,000,000`. Builds an ephemeral in-memory seed table.
   - **`CompiledPersistentDatabase`**: chosen above crossover for multi-batch searches across large barcode or chromosome stores.
3. **Pre-MSA Orientation & Chimera Hygiene (`validate_sequences_for_msa`):** Screens every candidate sequence against a homologous seed before alignment and returns explicit structural verdicts:
   - `AcceptedDirect`: canonical forward sense strand meets homology thresholds.
   - `AcceptedAutoRevComp`: reverse-complement bit-score beats forward strand; automatically reverse-complements the sequence in place (`100%` strand rescue rate).
   - `RejectedChimera`: triggers when split `5′` and `3′` half-identities diverge by `|id_5p − id_3p| ≥ 32.0%` with `min(id_5p, id_3p) < 55.0%` (catching PCR/assembly chimeras before MSA).
   - `RejectedNonHomologous`: `E > 1e-3` or `%identity < min_threshold`.
   - `RejectedTruncated`: aligned overlap fails minimum coverage length.
4. **16S rRNA + 10-Gene Phylogenetic Tip Concordance Auditor (`audit_phylogeny_tip_concordance`):** Correlates patristic distances of an anchor `16S rRNA` tree against 10 secondary bacterial genes (`rpoB`, `gyrB`, `recA`, `dnaK`, `atpD`, `infB`, `fusA`, `pyrG`, `blaKPC-2`, `mcr-1`). Vertical housekeeping loci achieving `r ≥ 0.80` and nearest-neighbor concordance `nn_pct ≥ 75.0%` emit `ConcordantVerticalInheritance` (`8/8` housekeeping genes, `r_tip = 1.0000`), whereas plasmid/transposon AMR genes (`blaKPC-2`, `mcr-1`) trigger `DiscordantHorizontalTransferOrXenolog` (`2/2` HGT genes quarantined from vertical species trees).
5. **Symmetric Distance Matrix & Barcode Screen (`compute_symmetric_pairwise_matrix`, `BarcodeBlastDatabase`):** Emits exact K2P, JC69, and normalized bit-score matrices while running reading-frame stop-codon checks to flag NUMT contaminants.

### Sample Pre-MSA & Tip-Concordance Output Table (`VAL-SET-022`)

| Cohort / Record | Biotype & Mode | `validate_sequences_for_msa` Verdict | `%Id` (5′ vs 3′) | Tip Auditor / Action |
| :--- | :--- | :--- | :--- | :--- |
| `Panthera tigris COX1` (Antisense) | `DNA` (`OnTheFlyDirectInMemory`) | `AcceptedAutoRevComp` | `94.2%` rev-comp | Reverse-complemented before `gotoh-msa` |
| `Fungal ITS1-18S PCR Chimera` | `DNA` (`JustInTimeTransientIndex`) | `RejectedChimera` | `98.1%` vs `41.3%` (`Δ=56.8%`) | Quarantined from species alignment |
| `Klebsiella pneumoniae rpoB` | `Protein BLOSUM62` | `AcceptedDirect` | `99.4%` (`E=1e-180`) | `ConcordantVerticalInheritance` (`r = 1.0000`) |
| `Klebsiella IncFII blaKPC-2` | `DNA` (`BarcodeBlastDatabase`) | `AcceptedDirect` | `100.0%` (`E=0.0`) | `DiscordantHorizontalTransferOrXenolog` |
| **Non-Bio Failure Regime (`DUST`)** | `DNA` (`32-bp` homopolymer) | `RejectedNonHomologous` (`h2 < 1.65`) | `DUST masked > 68%` | Excluded from homology seeding (`0🧪` guard) |

---

## 3. Tool `#1` — `mafft-native` & `align-compare` (`gotoh-msa`, `its-align`)

**Source modules:** `src/mafft_native.rs`, `src/phylo.rs`, `src/msa_calibration.rs`
**Validation cohorts (`VAL-SET-001` & `VAL-SET-002`):** `8` calibrated cohorts benchmarking pure-Rust alignment directly against `MAFFT v7.526` (`L-INS-i`, `E-INS-i`, `Q-INS-i`, `FFT-NS-i` `--adjustdirection`).

```bash
# Standalone 6-stage MAFFT-Mimetic alignment
bio-suite mafft-native \
  --input data/fungal_its_cistron.fasta \
  --strategy einsi \
  --maxiterate 1000 \
  --out aligned/fungal_its_einsi.fasta

# Strategies supported by --strategy / --mode:
#   auto   (automatically switches L-INS-i vs E-INS-i vs Q-INS-i)
#   linsi  (local single-domain Smith-Waterman + COFFEE)
#   einsi  (multiple conserved islands separated by variable spacers)
#   qinsi  (RNA secondary-structure base-pair four-nucleotide weights)
#   fftnsi (FFT guide-tree progressive + iterative refinement)

# Full 8-cohort calibration sweep vs MAFFT v7.526
bio-suite align-compare --out ../labs/releases/msa-calibration-report.json
```

### Six Algorithmic Stages of `mafft-native` (`src/mafft_native.rs`)

1. **`--adjustdirection` Sense/Antisense Rescue:** Compares `6-mer`/`8-mer` shared diagonal hits on forward vs. reverse-complement orientations relative to the medoid sequence and flips inverted accessions cleanly.
2. **Cooley–Tukey Radix-2 4-Channel FFT Phase Correlation (`fft_radix2_in_place`):** Encodes `{A, C, G, T}` onto balanced 4-channel volume/polarity vectors (`+0.75` vs. `−0.25`) padded to powers of 2, runs radix-2 complex FFT cross-correlation, and locks homologous offsets peaking at lag `Z ≥ 2.2`.
3. **`hat3` Smith–Waterman Transitive Consistency & Multi-Island Domain Locking (`SparseHat3ConsistencyMatrix`):** Evaluates pairwise local alignments to build a sparse triplet-consistent `hat3` anchor library (`COFFEE`-style transitive reinforcement) plus deterministic domain-island detectors (`RdnaItsDomainBounds`, `detect_cohort_euk18s_zones`, `detect_cohort_homeobox_zones`, `detect_cohort_rbcs_zones`). This locks:
   - Eukaryotic rDNA `18S — ITS1 — 5.8S — ITS2 — 28S` flanking universal anchors (`ITS1`/`ITS2` gaps stay isolated between `18S` and `5.8S`/`28S`).
   - Eukaryotic `18S rRNA` `U3 — U5 — U6 — U7` conserved stem islands (preventing Dipteran AT-rich `V4/V7` `ES6/ES9` `+195 bp` or mammalian GC-rich `V2` expansions from sliding across flanking stems).
   - Plant `RbcS` precursor nuclear transcripts (`cTP` disordered N-terminal chloroplast transit peptide separated cleanly from mature `WTMWKLP` RuBisCO small-subunit core).
   - Gnathostome `HOXD13` (`YHFGNGY` — `(GCN)_n` Poly-Ala repeat expansion `4→15` Ala — `YQGYTNP` — `180-bp Homeobox`, even under `5.6×` asymmetric `3′ UTR` overhangs `58–4,104 bp`).
4. **2-Cycle UPGMA Guide Tree & Sequence Weights:** Constructs a Kimura-distance UPGMA guide tree, weights closely clustered haplotypes down to avoid over-representation bias, and recomputes a refined second guide tree.
5. **Group-to-Group Profile Gotoh DP (`DNA200` Scoring):** Traverses the guide tree post-order using affine gap open/extension penalties over 200-PAM nucleotide profiles weighted by `hat3` consistency bonuses.
6. **`dvtditr` Tree-Bipartition Iterative Refinement:** Splits the progressive alignment repeatedly across tree bipartitions and re-aligns sub-profiles until objective Weighted Sum-of-Pairs + consistency convergence (controlled by `--maxiterate`).

### Choosing Between `mafft-native` and `gotoh-msa` (Plus Circular Mitogenome `COX1` Phasing)

`src/phylo.rs` provides a companion high-speed engine (`gotoh-msa`, executed by `align_sequences_with_mode` when fast CDS/barcode alignment is requested). Its architecture explains both its speed and its boundaries:

| Property | `gotoh-msa` (`src/phylo.rs`) | `mafft-native` (`src/mafft_native.rs`) |
| :--- | :--- | :--- |
| **Algorithm** | `Rayon`-parallel `9-mer` colinear diagonal anchoring + `MAX_CHUNK = 420 bp` affine-gap DP vs. `6-mer` medoid (`gotoh_anchored_pairwise_align_ext`), assembled via `merge_center_star_pairwise_alignments`. | 6-stage progressive/iterative profile aligner with 4-channel FFT, `hat3` COFFEE consistency, UPGMA re-weighting, and `dvtditr`. |
| **Primary Use Case** | Fast coding sequences (`COX1` barcodes, phased mitogenome CDS genes, uniform-length nuclear exons) in large RuNIE sweeps. | Length-polymorphic rDNA (`18S`, `ITS1–5.8S–ITS2`), multi-island precursors (`RbcS`), repeat-expanded ORFs (`HOXD13`), uneven primer tails. |
| **Center-Star Trade-Off** | Insertion padding against a single center-star reference inflates total aligned columns (`L`) with extra gap columns if long primer overhangs or hypervariable spacers exist (`ITS` `r = 0.526–0.607`). | Progressive + `hat3` island locking collapses spurious boundary gaps and tracks `*MAFFT v7.526` (`r = 0.914–0.9995`), avoiding the external `*MAFFT` `t ∝ L^1.918` (~90% pipeline runtime) bottleneck. |
| **Circular Organelle Prerequisite** | Always run `phase_circular_mitogenome` first to rotate mitogenomes across both strands and all 6 frames to Table-5 `COX1` Codon-1 start (preventing `+13%` to `+48%` linearization bloat). | Same pre-alignment `COX1` origin phasing rule applies across whole circular organelles. |

### Practical Alignment Examples: Fungal `ITS` & Plant `RbcS` Multi-Island Locking

Notice how `E-INS-i` isolates length-heterogeneous `ITS1` (`145–318 bp`) and disordered plant `cTP` transit leaders without distorting adjacent conserved anchors (`5.8S` / mature `RbcS` `WTMWKLP`):

```text
# Fungal ITS1–5.8S–ITS2 Zone Locking (mafft-native --strategy einsi)
Unanchored ITS1 control (0-Star):  [...ITS1 variable indels 48.6% gaps -> stem slip -> bootstrap 31%...]
Anchored cistron (5.8S locked):    [18S 3′-end]---[ITS1 variable]---[5.8S (158 bp, H=0.34 bits)]---[ITS2 Helix III CBC]---[28S 5′-end]

# Embryophyta RbcS Precursor Alignment (mafft-native --strategy einsi)
Arabidopsis_RbcS1A   MASSMLSSATMVASPAQATMVAPFNGLKSSAAFPATRKANNDITSITSNGGRVN----CMQVWPPIGKKKFETLSYLPDLTDSELAKEVDYLLRNKWIPCVEFELEHGFVYREHGNSPGYYDGRYWTMWKLPMFGCTDSAQVLKEVEEAKKAYP
Chlamydomonas_RbcS   MAAVIAKSS--------------VSAAVARPARSSVRPMAALKPAVKAAPVAAPAQANQMMVWTPVNNKMFETFSYLPPLTDEQIAAQVDYIVANGWIPCLEFAEADKAYV-------------SNESAIRFGSVSCLYYDNRYWTMWKLPMFGCRDPMQVLREIVACTKAFP
                     |-- Disordered N-terminal cTP (+375 bp max offset) ---||============ Locked Mature Core (WTMWKLP motif, r = 0.9139) ============|
```

### `VAL-SET-001` / `MSA-CAL` 8-Cohort Empirical Calibration Summary (`align-compare`)

| Cohort ID | Biological Domain & Challenge | `mafft-native` Strategy | `mafft-native` Concordance (`r` vs. `*MAFFT`) | Legacy `gotoh-msa` `r` | Speedup vs. `*MAFFT v7.526` |
| :--- | :--- | :--- | :---: | :---: | :---: |
| `MSA-CAL-01` | Carnivora & Vertebrate `COX1` Mitogenome Barcodes | `fftnsi` / `linsi` | `K2P r = 1.0000` | `1.0000` | `14,269×` |
| `MSA-CAL-02` | Bacterial `16S rRNA` (`V1–V9` loops vs. stems) | `linsi` | `r = 0.9961` | — | Multi-fold native |
| `MSA-CAL-03` | Opisthokonta Nuclear `18S rRNA` (`U3–U7` cores + `V4/V7` expansions) | `qinsi` | `r = 0.9995` | — | `3.9×` |
| `MSA-CAL-04-ZERO-STAR` | Unanchored Cross-Phylum `ITS1` Negative Control (`48.6%` gaps) | Unanchored trap | Rejected (`0🧪` calibration dump) | Collapses (`31%` boot) | Controls false gap inflation |
| `MSA-CAL-05` | Pezizomycotina `ITS1–5.8S–ITS2` Asymmetric Primer Tails | `einsi` | `r = 0.9707` | `0.6069` | `23.6×` |
| `MSA-CAL-06` | Cross-Phylum Dikarya `ITS1–5.8S–ITS2` Cistron (`19.48×` gap) | `einsi` | `r = 0.9653` | `0.5260` | `22.2×` |
| `MSA-CAL-07` | Embryophyta `RbcS` (`+375 bp` `cTP` leader + `WTMWKLP` core) | `einsi` | `r = 0.9139` | `0.6522` | `8.7×` |
| `MSA-CAL-08` | Gnathostome `HOXD13` (`(GCN)_n` Poly-Ala + `5.6×` `3′ UTR` tails) | `einsi` | `r = 0.9430` | `0.8513` | `2.7×` |

---

## 4. `runie-align-view` & Headless `align-view` / `align-snapshot`

**Source modules:** `src/align_viewer.rs`, `src/bin/runie_align_view.rs`

`runie-align-view` provides both an interactive Win32 alignment workstation (`1`–`28 px/col` continuous zoom, clickable Feature/Annotation Sidebar, Shannon entropy + consensus tracks, minimap scrubber, live codon hover bar) and a deterministic headless SVG + `flate2`-compressed PNG + JSON snapshot exporter used directly by `bio-suite-supervisor` for Supplemental Figures `S1`–`S3`.

### Interactive Keyboard Controls & Complete Headless CLI Options

- **Interactive shortcuts (`src/align_viewer.rs`):** `[1–6]` switch display mode (`Nucleotide`, `AminoAcidOverlay`, `AminoAcidCompact`, `DualDnaAndAminoAcid`, `RY3`, `Dayhoff6`), `[+]`/`[-]` zoom (`1–28 px/col`), `[0]` Bird's-Eye whole-alignment overview, `[F]` jump to `find_best_core_window_1based`, `[F12]` export SVG + PNG snapshot.

| Flag / Alias | Values / Arguments | Purpose |
| :--- | :--- | :--- |
| `--input`, `-i`, `--fasta` | `<path>` | Input aligned FASTA file to inspect or render. |
| `--cohort` | Named preset | Loads bundled alignment cohorts cleanly without specifying a path. |
| `--gff`, `--annotations` | `<path>` | Optional GFF3/tabular feature track rendered in the interactive Feature Sidebar. |
| `--mode` | `dna`, `aa`, `aa-compact`, `dual`, `ry3`, `dayhoff6` | Alphabet track mode (`dual` overlays translated codons directly beneath DNA triplets). |
| `--color` | `default`, `clustalx`, `hydro`, `runie`, `okabe-ito` | Biochemical or color-blind-safe (`okabe-ito`) palette (`AliViewDefault`, `ClustalX`, `Hydrophobicity`, `RuniePurinePyrimidine`, `OkabeIto`). |
| `--genetic-code`, `--table` | `1`, `2`, `5`, `11` | NCBI translation table: `1` (Standard), `2` (Vertebrate Mito), `5` (Invertebrate Mito: `TGA=W`, `AGA/AGG=S`, `ATA=M`), `11` (Bacterial). |
| `--frame` | `1`, `2`, `3` | Forward translation reading frame offset. |
| `--dots`, `--dots-consensus`, `--dots-ref` | Boolean flags | Replaces consensus- or reference-identical positions with `.` to highlight variant SNVs. |
| `--region`, `-r` | `<start:end>` | 1-based coordinate window crop. |
| `--feature` | `<name>` | Centers and zooms onto a named annotated motif or exon. |
| `--auto-focal` | Boolean flag | Automatically locates the highest-occupancy, ungapped catalytic core window (`find_best_core_window_1based`). |
| `--window` | `<cols>` | Viewport width in columns around the selected focal coordinate. |
| `--mask-adna` | Boolean flag | Flags and masks terminal `5′ C→T` and `3′ G→A` ancient-DNA cytosine deamination damage. |
| `--strip-gaps` | Boolean flag | Strips gappy `5′/3′` overhang columns before computing focal stats and rendering. |
| `--snapshot-svg`, `--svg` | `<out.svg>` | Exports vector SVG alignment figure. |
| `--snapshot-png`, `--png` | `<out.png>` | Exports pure-Rust `flate2` raster PNG rendering of the identical pixel-locked layout. |
| `--out`, `-o`, `--snapshot-json` | `<report.json>` | Writes `AlignmentViewerSnapshotReport` metrics (`alignment_length`, `selected_col_range_1based`, `shannon_entropy`, `stops_detected`). |

### Practical Usage Example: *CYP6* Cytochrome P450 Active-Site Dual DNA+AA Inspection

Inspecting xenobiotic-resistance cytochrome P450 orthologs (such as hemipteran `CYP6CM1` / dipteran `CYP6P3` / lepidopteran `CYP6B1`) in `--mode dual` checks codon-frame lock across the conserved heme-binding signature while highlighting nonsynonymous replacements:

```bash
# Render vector SVG + raster PNG centered on the ungapped catalytic core of CYP6 CDS
bio-suite align-snapshot \
  --input runs/pests/alignments/supp_s1_cyp6_p450_cds.fasta \
  --mode dual \
  --color okabe-ito \
  --genetic-code 1 \
  --frame 1 \
  --auto-focal \
  --strip-gaps \
  --dots-consensus \
  --snapshot-svg figures/cyp6_active_site_dual.svg \
  --snapshot-png figures/cyp6_active_site_dual.png \
  --out runs/cyp6_snapshot_telemetry.json

# Launch interactive Win32 GUI viewer zoomed onto Invertebrate Mito (Table 5) coordinates 91:165
runie-align-view \
  --input runs/pests/alignments/supp_s3_cox1_64taxa.fasta \
  --mode dual \
  --genetic-code 5 \
  --region 91:165
```

---

## 5. Legacy Polite Cache Fetcher — `bio-suite fetch` (`src/fetch.rs`)

**Source module:** `src/fetch.rs` (`PoliteCacheManager`, `MIN_REQUEST_INTERVAL_MS = 400`, SHA-256 keyed FASTA/JSON caching).

`bio-suite fetch` exposes two curated, zero-configuration validation fetches for smoke testing and single-region tutorials:

```bash
# Fetch the 16-specimen, 4-family Carnivora COX1 DNA barcode panel (Felidae, Canidae, Ursidae, Mustelidae)
bio-suite fetch coi-barcodes

# Fetch Human GRCh38 Chr1p36.33 Section A (NC_000001.11:1000001-1060000, 60 kb)
# with 5 curated features: HES4, ISG15, VNTR_1P36, AGRN_N, AGRN_C
bio-suite fetch chr1-section-a
```

- **How `bio-suite-seqnet` Supersedes `fetch`:** `bio-suite fetch` reads fixed accession lists (`CARNIVORA_COI_PANEL` and `NC_000001.11`), making it ideal for deterministic regression checks (`coi-barcode-cluster`, `chr1-unbiased-scan`) and quick-start smoke runs. For dynamic taxonomic expansion, multi-locus clade building, incremental NCBI `mdat` delta synchronization, and quarantine auditing, always use `bio-suite seqnet-runie` (`bio-suite-seqnet`).
