# Comparative Genomics, Pangenomes, and Microbial Mining (`crvscience-labs` v0.4.0)

[← Home](Home) · [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) · [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) · [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) · [PopGen & Complexity](PopGen-Statistical-Genetics-and-Complexity) · [RuNIE & GUI](RuNIE-Engine-Supervisor-and-GUI) · [Workflows & Datasets](End-to-End-Workflows-and-Datasets) · [Architecture & Validation](Architecture-and-Validation)

> **Scope**: Purely dry-lab, in-silico computational sequence-parsing, annotation, graph-theory, and reference-database classification documentation for seven core comparative-genomics engines and their companion `bio-suite` workflows.

## Overview & Master Calibration Summary

This module family covers proteome-wide orthology clustering, whole-chromosome synteny and structural breakpoint calling, *ab initio* coding-gene prediction, Plan-7 profile HMM domain search, reference-tagged pangenome (`rGFA`) superbubble decomposition, hierarchical reference gene/compositional island classification, and architecture-aware biosynthetic gene cluster (`BGC`) mining.

| # | CLI Command & Aliases | `RuNIE` Operator ID & Rust Module(s) | External Reference Tool(s) | Benchmark Scope & Headline Concordance |
| :---: | :--- | :--- | :--- | :--- |
| **6** | `orthology-compare`, `diamond-compare`, `orthology-calibration` | `sw-rbh-orthology` (`src/orthology.rs`) | `DIAMOND v2.2.8` (`blastp --swipe`, fast seed) | 4 cohorts: Matrix `2,646` pairs (`r = 0.99989`); release JSON `1,632` all-vs-all comparisons (`80` proteins, `21` taxa, `r = 1.0000`, `100%` RBH & in/out-paralog classification) |
| **7** | `synteny-compare`, `minimap2-compare`, `synteny-calibration` | `minimizer-synteny-sv` (`src/synteny.rs`) | `Minimap2 v2.31-r1302` (`-c --cs -x asm5/asm10/asm20`) | 4 cohorts: Matrix `376.9 kb` (`100%` SV concordance, BLAST ID MAE `0.06%`, `de` MAE `0.0004`); release JSON `439,822 bp` across `14` pairs (`1.85×` speedup, `de` MAE `0.0001–0.0012` on Cohorts 2–4) |
| **8** | `gene-compare`, `prodigal-compare`, `gene-calibration` | `dicodon-rbs-gene-caller` (`src/gene_caller.rs`) | `Prodigal v2.6.3` (`-f gff -q`) | 6 cohorts (`396,166 bp` total: 5 bacterial `335 kb` / `310` genes + `60 kb` human `APOE`): Matrix `99.71%` 3′-stop, `cscore` `r = 0.99995`, `sscore` `r = 0.9988`; release JSON `100.0%` stop/start (`r = 0.99999996`) |
| **9** | `hmm-compare`, `hmmer-compare`, `hmm-calibration` | `plan7-profile-hmm` (`src/profile_hmm.rs`) | `HMMER v3.4` (`hmmbuild`, `hmmsearch --max`) | 5 Pfam families, `21` targets, `28` domain hits: `100%` sensitivity & specificity, dom bitscore `r = 0.99986` (`0.99985724`), seq bitscore `r = 0.99995` (`0.99995337`), env IoU `0.9892`, ali IoU `0.9913` |
| **13** | `pangenome-compare`, `minigraph-compare`, `gfatools-compare`, `pangenome-calibration`, `pan-cryptic` | `rgfa-superbubble-pangenome` (`src/pangenome.rs`, `src/pipelines.rs`) | `minigraph v0.21-r606` (`-cxggs`, `-cxasm --call`), `gfatools v0.5-r296` (`stat`, `bubble`) | 10 loci (5 Prokaryota + 5 Eukaryota), `60` haplotypes, `1.81 Mb` (`1,809,500 bp`), `50` superbubbles, `300` calls: `100%` segment/link match, `r = 1.000000`, `100%` bubble `F1`, `100%` walk call match, `16.73×` speedup |
| **14** | `amr-compare`, `amrfinder-compare`, `amr-hgt-compare`, `amr-calibration`, `hgt-scan` | `amr-hgt-hierarchy` (`src/amr_hgt.rs`, `src/pipelines.rs`) | `NCBI AMRFinderPlus v4.2.7` (`DB 2026-08-07.1`: `2,253` `fam.tsv` nodes) | 10 cohorts (`79` sequences across 6 ESKAPE taxgroups + control): `72/72` call match, symbol `Jaccard = 1.0000`, `100%` hierarchy node & method match, `9.67×` `D_KL` separation (`0.435` vs `0.045` bits) |
| **15** | `bgc-compare`, `gecco-compare`, `bgc-calibration`, `bgc-detect`, `bgc-round2`–`bgc-round4`, `bgc-mine` | `bgc-detect-v4` (`src/bgc_mine.rs`, `src/pipelines.rs`) | `GECCO v0.11.0` (`-m 0.8`), `MIBiG 4.0` | `VAL-SET-003-MIBIG-BGC-36GENOMES` (`36` genomes, `182.8 Mb`, `127` MIBiG loci, `11` controls): `76/91` (`83.5%`) dev recall (matching GECCO), `19/24` (`79.2%`; `17/17` NRPS/PKS/hybrid, `p = 0.250`) 2nd-reserve recall, `1` vs `35` negative-control hits |

---

## 1. Tool #6 — Orthology & Reciprocal Best-Hit Clustering (`orthology-compare`)

### (a) CLI Commands, Aliases, Flags & Module

- **Calibration CLI**: `bio-suite orthology-compare [--out labs/releases/orthology-native-vs-diamond-calibration.json]`
- **Aliases**: `diamond-compare`, `orthology-calibration`
- **Workflow Mode Selector**: `--orthology native` (default `OrthologyMode::Native`) or `--orthology diamond` (`OrthologyMode::Diamond`, accepting `diamond`, `diamond-swipe`, `diamond-fast`, `blastp` via `OrthologyMode::from_cli_arg`)
- **Operator & Source Module**: `sw-rbh-orthology` in `crvscience-labs/src/orthology.rs` (downstream single-copy orthogroups feed exclusively into `AlignerMode::Native → ModelTestMode::Native → TreeBuilderMode::Native`)
- **Output Flag**: `--out <path>` / `-o <path>` (writes pretty-printed JSON; omits to stdout if `--out` is not passed; prints ASCII summary tables, GyrB focal alignment, and 12-taxon Complex IV supermatrix cladogram to stderr)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — Proteome Record Indexing & Alphabet Encoding (`aa_to_blosum_idx`)**: Loads cached multi-species proteomes (`ProteinRecord`) and maps amino acid residues onto the 24-symbol NCBI `BLOSUM62` matrix (`A R N D C Q E G H I L K M F P S T W Y V B Z X *`) alongside sequence lengths and database residue totals.
2. **Stage 2 — Exact Gotoh 3-State Affine-Gap Local Smith-Waterman (`smith_waterman_blosum62_local`)**: Computes exhaustive local alignments across all query-subject pairs with `BLOSUM62` scoring and NCBI BLAST/DIAMOND gap penalties (`gap_open = 11`, `gap_extend = 1`, so a length-`L` gap costs `11 + L` and opening the first gap residue costs `-12`). Bit-packed traceback (`H`, `E`, `F` states) reconstructs exact alignment length, percent identity, mismatches, gap opens, and 1-based start/end coordinates, discarding noise hits with raw score `< 60` (`≈ 27` bits).
3. **Stage 3 — Karlin-Altschul Statistics & Emms-Kelly Length Normalization (`compute_karlin_altschul_bitscore_and_evalue`, `apply_emms_kelly_length_normalization`)**: Converts raw score `S` to bit-score `S′ = (λ × S − ln K) / ln 2` using gapped `BLOSUM62 (11/1)` constants (`λ = 0.267`, `K = 0.0410`, `H = 0.140`) and Altschul-Gish edge-effect length correction `l′ = floor(ln(K × m × n) / H)`. Fits the OrthoFinder log-linear regression `log10(S′_ij) = a + b × log10(L_i × L_j)` across cross-species top hits (`S′ ≥ 45.0`, clamping `b ∈ [0.10, 0.95]`) and computes `S_norm = S′_ij / ((L_i × L_j) / L_geom^2)^b`, removing systematic score inflation in long proteins (`IleS` 938 aa, `GyrA` 829 aa) relative to short proteins (`HBA1` 142 aa, `COX2` 227 aa).
4. **Stage 4 — Reciprocal Best-Hit (`RBH`) & In/Out-Paralog Orthogroup Graph (`cluster_orthogroups_from_hits`)**: For each cross-species hit (`S′ ≥ 45.0`), identifies reciprocal best hits within `≥ 99.0%` of both species-specific maxima (preserving identical tandem duplicates such as `HBA1`/`HBA2`). Within-species pairs are separated into **Co-Ortholog In-Paralogs** (`S_within ≥ S_RBH`, e.g., `GyrB2` paralogs) versus **Ancient Out-Paralogs** (`S_within < S_RBH`, e.g., `ParC` vs `GyrA`), and connected components are partitioned into `Single-Copy 1:1 Core Orthogroup`, `Multi-Copy Co-Ortholog / In-Paralog Group`, `Partial Clade-Restricted Orthogroup`, or `Lineage-Specific Singleton / Out-Paralog`.

**External Reference & Benchmark Results (`tool_benchmark_matrix.md` + `orthology-native-vs-diamond-calibration.json`)**:
- **External Reference**: `DIAMOND v2.2.8` (`diamond blastp --swipe` exact mode and default fast seed mode).
- **Cohort Summary (4 cohorts, 80 proteins, 21 species)**: Benchmark matrix reports `2,646` pairs with bit-score Pearson `r = 0.99989` and `100%` 1:1 RBH & in/out-paralog classification; the finalized release JSON (`1,632` ordered all-vs-all comparisons) reports `mean_bit_score_pearson_r = 1.0000`, `mean_abs_delta_bit_score = 0.4624` bits, `mean_rbh_jaccard_swipe = 1.0000` (`185/185` RBH ortholog pairs, `3` in-paralog pairs, `68` out-paralogs, `23` orthogroups), and `100.0%` orthogroup concordance.
- **Runtime / Speedup vs. Sensitivity Trade-off**: Native exhaustive Smith-Waterman runs at `0.74×` (`0.7399×`, `3,156 ms` total wall-clock across all 4 cohorts) relative to `DIAMOND` because it performs zero heuristic seed pruning, but in return recovers `100%` (`8/8`) of deeply diverged cross-phylum bacterial `oriC` twilight-zone orthologs (`24%–28%` identity, `< 35%` id) where `DIAMOND` fast seed mode drops to `69.2%` average twilight-zone recall.

| Cohort ID | Scope | Proteins (Taxa) | Bit-Score `r` vs `--swipe` | Mean abs(Δ bitscore) | RBH Pairs / In-Paralogs / Out-Paralogs | RBH Jaccard (`--swipe`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `COHORT-01-PROK-ORIC-PARALOGS` | `dnaA-dnaN-recF-gyrB-gyrA` + `GyrB2`/`ParC` | 16 (3) | 1.0000 | 0.4689 | 13 / 1 / 4 | 1.0000 |
| `COHORT-02-ENTERIC-SYNTENY-10LOCI` | *E. coli* / *S. enterica* 10-locus syntenic core | 20 (2) | 1.0000 | 0.5900 | 10 / 0 / 0 | 1.0000 |
| `COHORT-03-VERTEBRATE-MITO-COX1-COX2` | 12-taxon vertebrate Complex IV (`COX1` + `COX2`) | 24 (12) | 1.0000 | 0.4856 | 132 / 0 / 2 | 1.0000 |
| `COHORT-04-MAMMAL-GLOBIN-APOE-PARALOGS` | Mammalian `HBA1/HBA2/HBB/MB` + `APOE/APOA1` | 20 (4) | 1.0000 | 0.3051 | 30 / 2 / 62 | 1.0000 |

### (c) Concrete Input & CLI Output Snippets

**Input Protein FASTA Snippet (`COHORT-01` bacterial `oriC` proteome records)**:

```fasta
>BACIL_DnaA species=Bacillus_subtilis gene=dnaA len=474
MENILDLWNQALAQIEKKLSKPSFETWMKSTKAHSLQGDTLTITAPNEFARDWLESRYLHLIADTIYELTGEELSIK...
>STAPH_DnaA species=Staphylococcus_aureus gene=dnaA len=453
MSEKEIWEKVLEIAQEKLSAVSYSTFLKDTELYTIKDGEAIVLSSIPFNANWLNQQYAEIIQAILFDVVGYEVKPH...
```

**Representative JSON Output Snippet (`labs/releases/orthology-native-vs-diamond-calibration.json`)**:

```json
{
  "pipeline_id": "bio-suite-orthology-native-vs-diamond",
  "total_cohorts": 4,
  "total_proteins_evaluated": 80,
  "total_pairwise_comparisons": 1632,
  "mean_bit_score_pearson_r": 1.0,
  "mean_abs_delta_bit_score": 0.4624,
  "mean_rbh_jaccard_swipe": 1.0,
  "mean_orthogroup_concordance_pct": 100.0,
  "sample_focal_hit": {
    "query_id": "BACIL_DnaA",
    "subject_id": "STAPH_DnaA",
    "pident": 60.4027,
    "align_length": 447,
    "raw_sw_score": 1385,
    "bit_score": 538.1,
    "length_normalized_score": 636.7018,
    "e_value": 3.1049368262551596e-156,
    "homology_class": "1:1 RBH Ortholog"
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Constructing single-copy core orthogroups for phylogenomic supermatrix trees; separating recent lineage-specific in-paralogs (`HBA1`/`HBA2`, `GyrB2`) from ancient out-paralogs (`ParC`, `MB`); rescuing `< 35%` identity cross-phylum orthologs missed by spaced-seed heuristics.
- **Limitations & Guardrails**: Because Stage 2 executes quadratic exact Gotoh Smith-Waterman without heuristic k-mer pruning, runtime scales `O(N^2 × L_q × L_s)` on massive multi-thousand-proteome datasets (`0.74×` speed vs `DIAMOND` on small cohorts, widening on `> 10^4` proteins); splice-isoform redundancy in uncollapsed eukaryotic proteomes should be pre-filtered to longest isoform per locus prior to RBH clustering.

---

## 2. Tool #7 — Whole-Genome Synteny & Structural Breakpoints (`synteny-compare`)

### (a) CLI Commands, Aliases, Flags & Module

- **Calibration CLI**: `bio-suite synteny-compare [--out labs/releases/synteny-native-vs-minimap2-calibration.json]`
- **Aliases**: `minimap2-compare`, `synteny-calibration`
- **Workflow Mode Selector**: `SyntenyMode::Native` (default) vs `SyntenyMode::Minimap2` (`--synteny minimap2`, `mm2`, `asm5`, `asm10`, `asm20` via `SyntenyMode::from_cli_arg`)
- **Operator & Source Module**: `minimizer-synteny-sv` in `crvscience-labs/src/synteny.rs`
- **Output Flag**: `--out <path>` / `-o <path>` (emits full JSON report; prints ASCII master table, dotplots, cohort comparisons, and focal breakpoint alignments to stderr)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — Double-Stranded Canonical `(w, k)`-Minimizer Sketching (`invertible_hash64`, `MinimizerSeed`)**: Encodes valid 2-bit DNA windows on both strands, skips self-palindromic k-mers (`fwd == rev`), hashes canonical `min(fwd, rev)` via Heng Li / Thomas Wang invertible 64-bit mixing (`invertible_hash64`), and extracts window minima across multi-scale presets `(w = 10, k = 19)` and fine-scale `(w = 5, k = 13)` so collinearity remains detectable across `25%–32%` divergent vertebrate loci where `k = 19` alone drops out.
2. **Stage 2 — Exact Concave-Gap Collinear Chaining (`collect_diagonal_anchors`, `chain_diagonal_anchors`)**: Indexes target minimizers, filters high-copy repeats exceeding `max_occ`, and runs dynamic programming `f(j) = max_i { f(i) + α(i, j) − β(i, j) }` with `α(i, j) = min(dt, dq, w_j)` and Minimap2 Eq. (2) concave gap penalty `β(i, j) = round(0.01 × avg_k × |dt − dq| + 0.5 × log2(max(1, |dt − dq|)))` (plus `0.5 × log2(span)` for large colinear gaps `> 2,500 bp`). Non-overlapping chains are greedily backtracked, partitioned into Primary (`tp:A:P`) vs Secondary (`tp:A:S`, `> 50%` overlap) alignments, and assigned `MAPQ`.
3. **Stage 3 — Two-Piece Affine-Gap Base-Level Alignment & PAF Serialization**: Aligns between monotonic chain anchor waypoints, emits 12-column `PAF` records (`PafAlignmentRecord`) with `cg:Z:` CIGAR strings, `cs:Z:` difference strings (`:len`, `*refalt`, `+ins`, `-del`), `NM` edit distance, BLAST identity percentage, and gap-compressed divergence `de = (mismatches + ins_events + del_events) / (matches + mismatches + ins_events + del_events)`.
4. **Stage 4 — `SyRI`-Style Split-Chain Structural Variant Caller (`call_structural_variants_from_paf`)**: Inspects ordered primary and secondary chains to emit `SYN` (collinear `+` blocks), `INV` (strand-flipped `-` blocks), `INS_GI` (inter-chain query insertion `dq > dt + 500`), `DEL` (inter-chain target deletion `dt > dq + 500`), and `DUP` (high-identity secondary `tp:A:S` segmental duplications), alongside ASCII synteny dotplots and focal breakpoint alignment maps.

**External Reference & Benchmark Results (`tool_benchmark_matrix.md` + `synteny-native-vs-minimap2-calibration.json`)**:
- **External Reference**: `Minimap2 v2.31-r1302` (`minimap2 -c --cs -x asm5`, `asm10`, and `asm20`).
- **Benchmark Summary**: Matrix baseline (`376.9 kb`) records `100%` SV call concordance, BLAST ID MAE `0.06%`, and `de` MAE `0.0004`. In the expanded 4-cohort release JSON (`14` genome pairs, `439,822 bp` aligned): Cohorts 2–3 achieve `100.0%` SV concordance (`1.5–28.7 bp` breakpoint MAE, `de` MAE `0.0001–0.0011`, BLAST ID MAE `0.0076%–0.18%`), Cohort 4 (`GRCh38` Chr19 `APOE–TOMM40–APOC1` `4.0 kb` inversion + `5.0 kb` segmental duplication) achieves `de` MAE `0.0012` and BLAST ID MAE `0.0945%`, and multi-scale `(w=5, k=13) + (w=10, k=19)` sketching preserves vertebrate alignments past the `k = 19` dropout horizon (`1.85×` wall-clock speedup overall: `89.88 ms` native vs `166.12 ms` `Minimap2`).

### (c) Concrete Input & CLI Output Snippets

**Input Genome Pair FASTA Snippet (`COHORT-02` *P. aeruginosa* `PAO1` vs `12.0 kb` inversion / `2.4 kb` deletion haplotype)**:

```fasta
>NC_002516.2_P_aeruginosa_PAO1 (target_len=70000)
ATGTCGCAGGCCAACGAGCTGTTCGCCCTGCTGCAGAACGCCGACCTGAGCCTGCTGGCGATCCTGCAGGGCAGCCTG...
>PAO1_SV_Hap_INV12k_DEL2k4 (query_len=67600)
ATGTCGCAGGCCAACGAGCTGTTCGCCCTGCTGCAGAACGCCGACCTGAGCCTGCTGGCGATCCTGCAGGGCAGCCTG...
```

**Representative JSON Output Snippet (`labs/releases/synteny-native-vs-minimap2-calibration.json`)**:

```json
{
  "report_id": "SYNTENY-NATIVE-VS-MINIMAP2-2026",
  "total_cohorts": 4,
  "total_genome_pairs_evaluated": 14,
  "total_bases_aligned_bp": 439822,
  "native_total_wall_clock_ms": 89.8835,
  "minimap2_total_wall_clock_ms": 166.1163,
  "speedup_factor": 1.8481,
  "sample_paf_record": {
    "query_name": "NC_003197.2_S_enterica_LT2",
    "target_name": "NC_000913.3_E_coli_K12",
    "strand": "+",
    "mapq": 60,
    "alignment_type": "P",
    "chain_score_f1": 3175,
    "anchor_count": 636,
    "blast_identity_pct": 74.5956,
    "gap_compressed_divergence_de": 0.2201
  },
  "sample_sv_call": {
    "sv_id": "SV-01-SYN",
    "sv_class": "SYN",
    "target_start_1based": 107,
    "target_end_1based": 15087,
    "event_size_bp": 14981
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Resolving genomic island insertions (`INS_GI`), large chromosomal inversions (`INV`), and segmental duplications (`DUP`) across bacterial strains or haplotype-resolved eukaryotic loci; screening synteny decay across vertebrate divergence gradients (`10%–32%`).
- **Limitations & Guardrails**: High-copy repeats exceeding `max_occ` are masked during seed indexing, which can attenuate breakpoint precision inside dense `Alu`/tandem-repeat arrays (`COHORT-01` / `COHORT-04` complex split chains vs single-block assemblies); inter-chain `INS_GI` and `DEL` calls require `|dq − dt| > 500 bp`, so micro-indels (`< 500 bp`) are captured inside `cg:Z:`/`cs:Z:` CIGAR/diff strings rather than emitted as separate `StructuralVariantCall` objects.

---

## 3. Tool #8 — *Ab Initio* Gene Calling & Translation Initiation (`gene-compare`)

### (a) CLI Commands, Aliases, Flags & Module

- **Calibration CLI**: `bio-suite gene-compare [--out labs/releases/gene-caller-native-vs-prodigal-calibration.json]`
- **Aliases**: `prodigal-compare`, `gene-calibration`
- **Workflow Mode Selector**: `GeneCallerMode::Native` (default inside `bgc-detect`, `bgc-round3`, `bgc-round4`, and prokaryotic pipelines) vs `GeneCallerMode::Prodigal` (`prodigal -i <fasta> -f gff -q`)
- **Operator & Source Module**: `dicodon-rbs-gene-caller` in `crvscience-labs/src/gene_caller.rs`
- **Output Flag**: `--out <path>` / `-o <path>` (prints GC frame coding track & RBS/Kozak initiation alignment summary to stderr)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — 6-Frame ORF Node Graph (`encode_prodigal_bitmaps`, `add_nodes`, `calc_most_gc_frame`)**: Encodes forward and reverse-complement DNA bitmaps, enumerates candidate start (`ATG`, `GTG`, `TTG`, plus partial contig edge nodes; `MIN_GENE = 90 bp`, `MIN_EDGE_GENE = 60 bp`, `MAX_SAM_OVLP = 60 bp`, `MAX_OPP_OVLP = 200 bp`) and stop nodes across all 6 reading frames, and detects third-codon-position GC frame bias.
2. **Stage 2 — 4,096-Dicodon Hexamer Markov Coding Model (`dprog` Pass 0, `calc_dicodon_gene`, `raw_coding_score`)**: Solves an initial dynamic programming path over preliminary GC-frame ORFs (`OPER_DIST = 60 bp`, `EDGE_BONUS = 0.74`, `EDGE_UPS = -1.00`), trains a fifth-order 4,096-dicodon log-likelihood coding potential table from the high-confidence training set, and scores all candidate intervals (`cscore`).
3. **Stage 3 — 28-Bin Shine-Dalgarno RBS EM Trainer (`rbs_score`, `train_starts_sd`, `determine_sd_usage`)**: Evaluates upstream `-20..-1 bp` windows across 28 Shine-Dalgarno motif × spacer-distance bins (`RBS_MOTIF_LABELS` from `None` and `GGA/GAG/AGG` to `AGGAGG`, `RBS_SPACER_LABELS` spanning `3–4 bp`, `5–10 bp`, `11–12 bp`, and `13–15 bp`), combines RBS weight (`rscore`), upstream motif/composition score (`uscore`), and start-codon prior (`tscore`) into initiation score `sscore`, and automatically falls back to non-SD upstream motif EM when `uses_sd == 0`.
4. **Stage 4 — Operon Overlap DP & Eukaryotic Kozak/`GT-AG` Reconstructor (`dprog` Pass 1, `tweak_final_starts`, `run_eukaryotic_kozak_splice_reconstructor`)**: Executes final gene-chain DP (`score = cscore + sscore`), refines overlapping operon couplings (`-1 bp` / `-4 bp` translational coupling), and provides a dedicated eukaryotic splice-aware reconstructor (`16 bp` seed alignment against mRNA, `GT...AG` donor/acceptor micro-homology trimming, and Kozak `GCCRCCAUGG` consensus scoring).

**External Reference & Benchmark Results (`tool_benchmark_matrix.md` + `gene-caller-native-vs-prodigal-calibration.json`)**:
- **External Reference**: `Prodigal v2.6.3` (`Hyatt et al., 2010`).
- **Benchmark Summary**: Across `6` cohorts (`396,166 bp` total: 5 bacterial chromosomes spanning `32.80%–71.96%` GC totaling `335,000 bp` / `310` genes + `60,000 bp` human `GRCh38` Chr19 `APOE` splice control), `tool_benchmark_matrix.md` records `99.71%` 3′-stop match, `cscore` `r = 0.99995`, and `sscore` `r = 0.9988`; the current release JSON records `100.0%` 3′-stop concordance (`310/310`), `100.0%` 5′-start concordance (`Jaccard = 1.0000`), and `total_score` `r = 0.99999996`.
- **Runtime Comparison**: Native Rust runs in `53.9–137.8 ms` per 60–85 kb bacterial slice (`477.3 ms` cumulative across the 5 bacterial slices vs `543.7 ms` for `Prodigal v2.6.3`, `1.14×` faster without external subprocess I/O).

| Cohort ID | Organism & Accession | Length (bp) | GC (%) | Genes (Native / Prodigal) | 3′-Stop & 5′-Start Match | Native vs Prodigal (ms) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `COHORT-01-ECOLI-K12` | *E. coli* K-12 `NC_000913.3` | 60,000 | 52.03% | 56 / 56 | 100.0% / 100.0% | 99.50 vs 210.17 |
| `COHORT-02-STAPH-AUREUS-LOWGC` | *S. aureus* NCTC 8325 `NC_007795.1` | 60,000 | 32.80% | 48 / 48 | 100.0% / 100.0% | 53.86 vs 66.18 |
| `COHORT-03-BACILLUS-SUBTILIS` | *B. subtilis* 168 `NC_000964.3` | 60,000 | 43.74% | 61 / 61 | 100.0% / 100.0% | 71.22 vs 73.05 |
| `COHORT-04-PSEUDOMONAS-PAO1` | *P. aeruginosa* PAO1 `NC_002516.2` | 70,000 | 65.75% | 63 / 63 | 100.0% / 100.0% | 115.01 vs 87.94 |
| `COHORT-05-STREPTOMYCES-HIGHGC` | *S. coelicolor* A3(2) `NC_003888.3` | 85,000 | 71.96% | 82 / 82 | 100.0% / 100.0% | 137.75 vs 106.40 |
| **Eukaryotic Splice Control** | *H. sapiens* `APOE` (`NC_000019.10` / `NM_000041.4`) | 60,000 + 1,166 | 56–67% | 4 exons (`954 bp` CDS, `317 aa`) | Kozak score `0.914` (`GT...AG`) | — |

### (c) Concrete Input & CLI Output Snippets

**Input Nucleotide FASTA Snippet (*E. coli* K-12 `thrLABC` region, `NC_000913.3`)**:

```fasta
>NC_000913.3:1-60000 Escherichia coli str. K-12 substr. MG1655
AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTG
GTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGGTCACTAAATACTTTAACCAATATAGGCATAGCGCACAGAC
```

**Representative JSON Output Snippet (`labs/releases/gene-caller-native-vs-prodigal-calibration.json`)**:

```json
{
  "tool_pair_slot": 8,
  "total_cohorts": 6,
  "total_bp_evaluated": 396166,
  "overall_3prime_stop_concordance_pct": 100.0,
  "overall_5prime_start_concordance_pct": 100.0,
  "overall_total_score_pearson_r": 0.9999999643203905,
  "sample_predicted_gene": {
    "id": "1_2",
    "seq_id": "NC_000913.3:1-60000",
    "beg": 337,
    "end": 2799,
    "strand": "+",
    "start_type": "ATG",
    "rbs_motif": "GGAG/GAGG",
    "rbs_spacer": "5-10bp",
    "score": 404.0033,
    "cscore": 385.7733,
    "sscore": 18.2300,
    "n_terminal_aa": "MRVLKFGGTSVANAERFL"
  },
  "eukaryotic_intron_horizon": {
    "locus_name": "Human APOE (Apolipoprotein E, Chr19q13.32)",
    "kozak_window_seq": "GGCAGGAAG [ATG] AAG",
    "kozak_consensus_match_score": 0.914,
    "spliced_cds_length_bp": 954,
    "spliced_polypeptide_aa": 317
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Self-contained *ab initio* ORF calling inside `bgc-detect`, `bgc-round3`, `bgc-round4`, and `amr-compare` across extreme bacterial GC regimes (`32.8%` *Staphylococcus* to `72.0%` *Streptomyces* where `GTG` starts rise to `22.2%`) without invoking external binaries.
- **Limitations & Guardrails**: The prokaryotic 4-stage caller assumes translation table 11 without introns; when run unguided on intron-bearing eukaryotic loci (`APOE` `NC_000019.10`), introns fragment coding exons into truncated pseudo-ORFs unless paired with transcript-guided `GT...AG` splice-junction reconstruction (`run_eukaryotic_kozak_splice_reconstructor`). Short contigs `< 20 kb` lack sufficient ORF mass for single-genome dicodon training and require pre-trained or metagenomic mode (`META_PEN = 7.5`).

---

## 4. Tool #9 — Plan-7 Profile Hidden Markov Models (`hmm-compare`)

### (a) CLI Commands, Aliases, Flags & Module

- **Calibration CLI**: `bio-suite hmm-compare [--out labs/releases/profile-hmm-native-vs-hmmer3-calibration.json]`
- **Aliases**: `hmmer-compare`, `hmm-calibration`
- **Workflow Mode Selector**: `ProfileHmmMode::Native` (default) vs `ProfileHmmMode::Hmmer3` (`hmmer`, `hmmer3`, `hmmsearch` via `ProfileHmmMode::from_cli_arg`)
- **Operator & Source Module**: `plan7-profile-hmm` in `crvscience-labs/src/profile_hmm.rs`
- **Output Flag**: `--out <path>` / `-o <path>` (defaults directly to `labs/releases/profile-hmm-native-vs-hmmer3-calibration.json` if omitted)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — `HMMER3/f` Model Parser & Plan-7 Builder (`P7Hmm`, `P7Profile`, `build_native_plan7_from_msa`)**: Either parses released `HMMER3/f [3.4 | Aug 2023]` ASCII profiles or builds Plan-7 models from Stockholm 1.0 MSAs (`--symfrac 0.5`) using Henikoff position-based sequence weights, Dirichlet prior pseudocounts, occupancy entry transitions `B → M_k`, Swiss-Prot 50.8 background frequencies `f_0(x)` (`P7_AMINO_FREQUENCIES`), and special loop/move states `{N, B, E, J, C}`.
2. **Stage 2 — `p7_GMSV` & `p7_GViterbi` Filter + Alignment (`p7_gmsv`, `p7_gviterbi`)**: Evaluates the multi-segment ungapped Viterbi (`MSV`) pre-filter (`p7_gmsv`, used downstream at a `7.0`-bit threshold inside `bgc-detect`) and full gapped Plan-7 Viterbi path with Gumbel extreme-value survival `P(S > s) = 1 − exp(−exp(−λ × (s − μ)))`.
3. **Stage 3 — `p7_GForward`, `p7_GBackward` & Posterior Decoding (`p7_FLogsum`)**: Computes full sum-over-paths Forward and Backward recurrences in log space, per-residue match posterior probabilities `P(M_k | x_i)`, and cumulative domain begin, end, and occupancy expectations (`btot[i]`, `etot[i]`, `mocc[i]`).
4. **Stage 4 — Envelope Definition, `p7_GOptimalAccuracy` & `p7_GNull2` Bias Correction**: Extracts single- and multi-domain envelopes (`ienv..jenv`), re-scores each envelope in unihit local mode (`p7_UNILOCAL`), aligns via Holmes Optimal Posterior Accuracy (`iali..jali`, `hmmfrom..hmmto`, `mean_post_acc`), and applies the `Null2` composition-bias correction (`ω = 1/256`) alongside exponential-tail conditional/independent E-values (`c-Evalue`, `i-Evalue`).

**External Reference & Benchmark Results (`profile-hmm-native-vs-hmmer3-calibration.json`)**:
- **External Reference**: `HMMER v3.4` (`hmmbuild --seed 42 --symfrac 0.5` and `hmmsearch --max --seed 42 -E 10000 --domE 10000`).
- **5 Pfam Calibration Cohorts (`21` target proteins, `28` domain hits)**:
  1. `PF00583.29` (`MBL_Carbapenemase`: `blaNDM-1`, `blaVIM-2`, `blaIMP-1`)
  2. `PF00109.29` (`PKS_KS`: `SCO5087`, `SCO6275`, `pksJ` modular/iterative KS)
  3. `PF00204.28` (`DNA_GyraseB_ATPase`: cross-phylum GHKL ATPase domain)
  4. `PF01442.23` (`ApoLP_Amphipathic_Repeat`: Human `APOE` tandem helical repeats)
  5. `PF00170.25` (`bZIP_vs_Null2_CoiledCoil_Control`: `GCN4`/`JUN` vs low-complexity E/K/Q coiled-coil decoy testing the `Null2` composition gate)
- **Concordance & Runtime**: `100.0%` domain detection sensitivity and specificity, domain bit-score Pearson `r = 0.99985724` (`0.99986`), sequence bit-score Pearson `r = 0.99995337` (`0.99995`), mean `abs(Δ bitscore) = 1.7864` bits, mean envelope IoU Jaccard `0.9892`, mean alignment IoU Jaccard `0.9913`. Total scalar pure-Rust evaluation across all 5 cohorts took `995.38 ms` vs `621.65 ms` for SIMD-accelerated `HMMER v3.4 --max` (`0.62×` speed ratio in unvectorized `--max` calibration, while eliminating subprocess startup in multi-thousand-protein `bgc-detect` sweeps via `p7_gmsv`).

### (c) Concrete Input & CLI Output Snippets

**Input Stockholm 1.0 MSA & Target FASTA Snippet (`PF00583_MBL_Carbapenemase`)**:

```text
# STOCKHOLM 1.0
#=GF ID PF00583_MBL_Carbapenemase
#=GF AC PF00583.29
#=GF DE Class B1/B3 Metallo-Beta-Lactamase Binuclear Zn2+ HxHxDH Fold

NDM1_KLEPN               MPGEIRPTIGQQMETGDQRFGDLVFRQLAPNVWQHTSYLDMPGFGAVASNGLIVRDGGRVLVVDTAWTDDQTAQILN...
VIM2_PSEAE               MFKLLSKLLVYLTASIMAIASPLAFSVDSSGEYPTVSEIPVGEVRLYQIADGVWSHIATQSFDGAVYPSNGLIVRDG...
//
```

```fasta
>WP_004201164.1_blaNDM1 True Homolog: K. pneumoniae NDM-1 (Full Precursor 270 aa)
MELPNIMHPVAKLSTALAAALMLSGCMPGEIRPTIGQQMETGDQRFGDLVFRQLAPNVWQHTSYLDMPGFGAVASNGLIVRDGGRVLVVD...
```

**Representative JSON Output Snippet (`labs/releases/profile-hmm-native-vs-hmmer3-calibration.json`)**:

```json
{
  "tool_comparison_id": "TOOL-COMPARISON-09-PROFILE-HMM-VS-HMMER3",
  "total_cohorts": 5,
  "total_targets_evaluated": 21,
  "total_domain_hits_compared": 28,
  "domain_detection_sensitivity": 1.0,
  "domain_detection_specificity": 1.0,
  "pearson_r_dom_bitscore": 0.99985724,
  "pearson_r_seq_bitscore": 0.99995337,
  "mean_abs_delta_dom_bitscore": 1.7864,
  "mean_env_iou_jaccard": 0.9892,
  "mean_ali_iou_jaccard": 0.9913,
  "sample_domain_comparison": {
    "cohort_id": "PF00583_MBL_Carbapenemase",
    "target_name": "WP_004201164.1_blaNDM1",
    "native_dom_bitscore": 382.01,
    "hmmer3_dom_bitscore": 382.0,
    "delta_dom_bitscore": 0.01,
    "native_i_evalue": 2.961394879777176e-118,
    "hmmer3_i_evalue": 3.1e-118
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Scanning proteomes against Pfam Plan-7 HMMs inside `bgc-detect` (`56` families), detecting divergent metallo-beta-lactamase (`PF00583`), polyketide synthase (`PF00109`), and DNA gyrase (`PF00204`) domains below the `30%` pairwise identity horizon, and separating true bZIP coiled coils from compositionally biased low-complexity decoys.
- **Limitations & Guardrails**: Seed-only alignments containing only `5–8` sequences produce narrower Dirichlet priors than official full Pfam releases (as documented in `bgc-round3`/`bgc-round4`, where released Pfam `.hmm` files raise domain recall vs `GECCO` from `0.661` to `0.891`); native scalar Forward-Backward does not use `HMMER3`’s striped SSE2/AVX2 vector intrinsics (`0.62×` speed in `--max` mode without `p7_gmsv` gating), so large scans should always keep the `7.0`-bit `p7_gmsv` pre-filter enabled.

---

## 5. Tool #13 — `rGFA` Pangenome Graphs & Superbubbles (`pangenome-compare` & `pan-cryptic`)

### (a) CLI Commands, Aliases, Flags & Modules

- **Calibration CLI**: `bio-suite pangenome-compare [--out labs/releases/pangenome-minigraph-gfatools-calibration.json]`
- **Aliases**: `minigraph-compare`, `gfatools-compare`, `pangenome-calibration`
- **Companion Multi-Modal Pipeline**: `bio-suite pan-cryptic [--out runs/pan-cryptic-report.json]`
- **Operator & Source Modules**: `rgfa-superbubble-pangenome` in `crvscience-labs/src/pangenome.rs` (`pangenome-compare`) and `crvscience-labs/src/pipelines.rs` (`pan-cryptic`)
- **Generated Artifacts & Flags**: `--out <path>` / `-o <path>` (plus per-locus `.gfa` outputs in `runs/pangenome_models/<LOCUS_ID>_native.gfa` and report `runs/pangenome_minigraph_gfatools_calibration_report.json`)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — Iterative Reference-Tagged `rGFA` Construction (`build_native_rgfa_pangenome`)**: Anchors on the reference haplotype `H_0` (`SR:i:0`), discovers structural events across haplotypes `H_1..H_{M-1}` (`min_var_len = 50 bp`), partitions `H_0` at exact cut coordinates into rank-0 backbone segments (`SN:Z:`, `SO:i:`, `LN:i:`, `SR:i:0`), and inserts rank-`≥ 1` alternate allele segments and deletion bypass links (`0M` overlap CIGAR, `L1:i:`, `L2:i:`) in sequential haplotype order.
2. **Stage 2 — Onodera-Sadakane-Shibuya Superbubble Decomposition (`analyze_rgfa_pangenome`)**: Walks rank-0 backbone vertices (`adj_out[src_idx].len() ≥ 2`) to isolate minimal acyclic/acyclic-interior `(s, t)` dominance frontiers where every outgoing edge from `s` enters interior nodes or `t`, and no interior node has external entry or exit outside `(s, t)`.
3. **Stage 3 — Haplotype Walk Genotyping**: Traces each haplotype through each decomposed superbubble, enumerates allele paths (`*` for deletion/skip, `>s_k` / `<s_k` for oriented segment traversals), and outputs exact `<allele_path>:<bp>:<strand>` genotype calls.
4. **Stage 4 — Information-Theoretic & Geometric Graph Analytics**: Computes per-bubble and length-weighted walk Shannon entropy `H_walk = −∑ p_i × log2(p_i)` (reaching `1.5850` bits at maximum 3-allele equiprobability), discrete Ollivier-Ricci edge curvature `κ(u, v) = 1 − W_1(μ_u, μ_v) / d_G(u, v)` via 1-Wasserstein coupling with laziness `0.5` (`κ_min` drops to `-0.2917` across structural bottlenecks), core/shell/private sequence budgets, and exact Panacus subsampling growth curves `E[G(m)]` with Heaps' law openness exponent `γ = ln(G(M) / G(1)) / ln(M)`. In `pan-cryptic` (`src/pipelines.rs`), Stage 1 feeds `rGFA` walk entropy (`H_walk = 4.62` bits, cyclomatic number `β_1`) into ARG coalescence, long-read `5mC` / isoform splicing divergence (`JSD_splice`), and Brandes `RIN` betweenness centrality (`C_B`).

**External Reference & Benchmark Results (`pangenome-minigraph-gfatools-calibration.json`)**:
- **External Reference**: `minigraph v0.21-r606` (`-cxggs` and `-cxasm --call`) + `gfatools v0.5-r296` (`stat` and `bubble`).
- **10-Locus Symmetric Cohort (5 Prokaryota + 5 Eukaryota, `60` haplotypes, `1,809,500 bp` = `1.81 Mb`, `50` superbubbles, `300` genotype calls)**:
  - **Prokaryotic Loci**: `PAN-PROK-01` (*E. coli* `thrLABC-dnaK-IS186`), `PAN-PROK-02` (*K. pneumoniae* `Tn4401a-ISKpn26`), `PAN-PROK-03` (*S. enterica* `SPI-1-hilA-invF`), `PAN-PROK-04` (*P. aeruginosa* `mexZ-fpvA-oprD`), `PAN-PROK-05` (*S. aureus* `SCCmec-agr`).
  - **Eukaryotic Human Loci**: `PAN-EUK-01` (`CACNA1C`), `PAN-EUK-02` (`HBA2-HBA1`), `PAN-EUK-03` (`APOE-TOMM40`), `PAN-EUK-04` (`H19-IGF2-ICR1`), `PAN-EUK-05` (`EGFR`).
  - **Concordance & Speedup**: `100.0%` exact segment count (`126/126`) and link count (`170/170`) match, graph segment-length Pearson `r = 1.00000000`, `100.0%` superbubble recall/precision/`F1` (`50/50` bubbles, mean breakpoint error `0.46 bp`), `100.0%` haplotype walk call concordance (`300/300` genotypes), Panacus openness `γ ∈ [0.0240, 0.0386]`, and **`16.73×` (`16.7×`) runtime speedup** over `minigraph` + `gfatools`.

### (c) Concrete Input (`rGFA` `H`/`S`/`L`/`P`) & CLI Output Snippets

**Input `rGFA` Snippet (explicit `CACNA1C` Intron 30 Braided VNTR Graph from `build_cacna1c_vntr_gfa()` in `src/pipelines.rs`)**:

```text
H	VN:Z:1.0
S	S1	ACGTACGTACGT
S	S2	CACACACACACA
S	S3	CGCGCGCGCGCG
S	S4	TATATATATATA
S	S5	CTCTCTCTCTCT
S	S6	GAGAGAGAGAGA
S	S7	GTGTGTGTGTGT
S	S8	TGCATGCATGCA
L	S1	+	S2	+	0M
L	S1	+	S3	+	0M
L	S1	+	S4	+	0M
L	S2	+	S5	+	0M
L	S2	+	S6	+	0M
L	S3	+	S5	+	0M
L	S3	+	S7	+	0M
L	S4	+	S6	+	0M
L	S4	+	S7	+	0M
L	S5	+	S2	+	0M
L	S6	+	S3	+	0M
L	S5	+	S8	+	0M
L	S6	+	S8	+	0M
L	S7	+	S8	+	0M
P	HAP_GRCh38_WT	S1+,S2+,S5+,S8+	*
P	HAP_HG002_MAT	S1+,S3+,S7+,S8+	*
P	HAP_HG005_PAT	S1+,S4+,S6+,S3+,S5+,S8+	*
P	PATH_HPRC_SV_EXP_38x	S1+,S2+,S5+,S2+,S6+,S3+,S7+,S8+	*
```

**Representative JSON Output Snippet (`labs/releases/pangenome-minigraph-gfatools-calibration.json`)**:

```json
{
  "tool_comparison_id": "DISC-2026-057-PANGENOME-MINIGRAPH-GFATOOLS",
  "num_loci": 10,
  "total_haplotypes_analyzed": 60,
  "total_haplotype_bases_bp": 1809500,
  "total_superbubbles": 50,
  "total_genotype_calls": 300,
  "segment_count_exact_match_rate_pct": 100.0,
  "link_count_exact_match_rate_pct": 100.0,
  "total_graph_len_pearson_r": 1.0,
  "mean_bubble_f1_pct": 100.0,
  "mean_breakpoint_error_bp": 0.46,
  "overall_haplotype_call_concordance_pct": 100.0,
  "mean_speedup_factor": 16.7267,
  "sample_locus_summary": {
    "locus_id": "PAN-PROK-01",
    "num_segments": 14,
    "num_links": 19,
    "num_superbubbles": 5,
    "length_weighted_walk_entropy_bits": 1.1071,
    "min_ollivier_ricci_curvature": -0.2917,
    "core_fraction_pct": 90.3999,
    "panacus_heaps_gamma": 0.0319
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Constructing and genotyping structural-variant bubbles (`DEL`, `INS`, `ALT_BIALLELIC`, `MULTIALLELIC_VNTR`) across bacterial strain panels or phased diploid human haplotypes; quantifying locus complexity via walk entropy `H_walk`, Ollivier-Ricci bottleneck curvature `κ`, and Panacus growth scaling `γ`; prioritizing VNTR hubs in `pan-cryptic`.
- **Limitations & Guardrails**: Because `rGFA` construction is reference-ordered (`H_0` backbone then `H_1..H_{M-1}`), segment coordinates (`SN:Z:`, `SO:i:`) and rank tags (`SR:i:`) are reference-frame dependent rather than order-invariant; `min_var_len = 50 bp` excludes small SNVs/micro-indels from graph branching; `analyze_rgfa_pangenome` anchors superbubble search between rank-0 dominance frontiers (`adj_out` boundaries), whereas cyclic braided tandem loops (`S5 → S2`, `S6 → S3` in `CACNA1C`) are quantified via `pan-cryptic` cyclomatic number `β_1` and walk-entropy/Ollivier-Ricci metrics.

---

## 6. Tool #14 — Hierarchical Reference Classification & Island Composition (`amr-compare` & `hgt-scan`)

### (a) CLI Commands, Aliases, Flags & Modules

- **Calibration CLI**: `bio-suite amr-compare [--out labs/releases/amr-hgt-native-vs-amrfinderplus-calibration.json]`
- **Aliases**: `amrfinder-compare`, `amr-hgt-compare`, `amr-calibration`
- **Companion Scanner Pipeline**: `bio-suite hgt-scan [--out runs/hgt-scan-report.json]`
- **Operator & Source Modules**: `amr-hgt-hierarchy` in `crvscience-labs/src/amr_hgt.rs` (`amr-compare`) and `crvscience-labs/src/pipelines.rs` (`hgt-scan`)
- **Flags & Environment**: `--out <path>` / `-o <path>`; `BIO_SUITE_CACHE_DIR` overrides the local NCBI cache path (`cache/` by default)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

Tool #14 performs strictly dry-lab sequence-reference hierarchy lookup against curated NCBI catalog tables combined with nucleotide composition profiling:

1. **Stage 1 — `fam.tsv` Reference Gene Hierarchy Parser (`load_fam_hierarchy`)**: Loads the `2,253`-node NCBI Reference Gene Hierarchy (`2026-08-07.1`) along with `10,078` `AMRProt.fa` reference proteins, `1,515` `AMRProt-mutation.tsv` point-mutation definitions, and `52` `AMRProt-susceptible.tsv` porin/repressor truncation targets (`FamNode` with `complete_ident`, `complete_wp_coverage`, `partial_ident`, `partial_wp_coverage`, `hmm_tc1`, `hmm_tc2`, and `reportable`).
2. **Stage 2 — `brFam` Ancestor-Climb Rule Classification (`climb_fam_hierarchy`)**: Evaluates candidate alignments from leaf `node_id` up `parent_node_id` toward `ALL`:
   - **`ALLELEP` / `ALLELEX`**: `100%` identity and `100%` coverage matching a curated allele leaf (`P` = protein query, `X` = translated 6-frame nucleotide query).
   - **`EXACTP` / `EXACTX`**: `100%` identity and coverage to a reference protein without a distinct leaf allele designation.
   - **`BLASTP` / `BLASTX`**: Complete hit (`cov_ref ≥ 90%`) satisfying `complete_ident` and `complete_wp_coverage` (defaulting to `90.0%` identity / `90.0%` coverage when `0.0`); if thresholds are missed, climbs `parent_node_id` to the first satisfied reportable ancestor family node (e.g., `blaPDC` family climb from `99.75%` id to `PDC-114`).
   - **`PARTIALP` / `PARTIALX` / `PARTIAL_CONTIG_ENDP` / `INTERNAL_STOP`**: Partial hit (`50% ≤ cov_ref < 90%`) checked against `partial_ident` / `partial_wp_coverage` (default `50%` coverage), climbing to family nodes (e.g., `87.92%` coverage `OXA-436` climbing to `blaOXA-48_fam`).
3. **Stage 3 — Curated Mutational & Disruption Scanner (`align_amr_dna_targets_to_contigs`, `needleman_wunsch_dna`)**: Calls curated protein substitutions (`POINTP` / `POINTX`, e.g., `pmrB_C84R`, `nfsA_R15C`), 17-mer seeded + Needleman-Wunsch promoter/rRNA nucleotide variants (`POINTN`, e.g., `23S_A2058T`, `blaTEMp_G162T`, `ampC_T-14TGT` at `≥ 85%` identity), and frameshift/nonsense porin or siderophore-receptor truncations (`POINT_DISRUPT`, e.g., `cirA_A169insTer10..Q562Ter`, `ompK35_R60LfsTer31`).
4. **Stage 4 — 256-Tetranucleotide `D_KL` & 64-Codon `RSCU` Compositional Analysis (`compute_hgt_compositional_signature` & `hgt-scan`)**: Computes Laplace-smoothed (`α = 1.0`) 256-tetranucleotide probability spectra `P` vs host baseline `Q` via Kullback-Leibler divergence `D_KL(P ∥ Q) = ∑ P(x) × log2(P(x) / Q(x))` in bits and 64-codon `RSCU` cosine distance. In `hgt-scan` (`src/pipelines.rs`), sweeps `5,000 bp` sliding windows (`2,500 bp` step) across assembled contigs, flags anomalous islands (`Z_KL ≥ 1.75` or `Z_skew ≥ 2.0`), and annotates flanking `tRNA-attB`, integrase, and insertion-sequence boundary markers.

**External Reference & Benchmark Results (`amr-hgt-native-vs-amrfinderplus-calibration.json`)**:
- **External Reference**: `NCBI AMRFinderPlus v4.2.7` (`amr_report.exe`, `dna_mutation.exe`, `disruption2genesymbol.exe`, `DB 2026-08-07.1`).
- **Cohort Summary (`10` cohorts, `79` sequences across 6 ESKAPE taxgroups + negative control)**: `72/72` call concordance (`overall_gene_symbol_jaccard = 1.0000`), `100.0%` `fam.tsv` hierarchy node concordance, `100.0%` classification method concordance, `0.00%` mean identity/coverage deviation, and a **`9.67×` compositional separation** between plasmid/island contexts (`mean D_KL = 0.435` bits) and chromosomal intrinsic housekeeping loci (`mean D_KL = 0.045` bits; `COHORT-10` housekeeping control `0/0` false positives with intrinsic `arsR` properly suppressed). Native hierarchy-walk + compositional scoring takes `1 ms` per cohort (`10 ms` total) vs `1,165–2,743 ms` per cohort for the external `AMRFinderPlus` binary suite.

### (c) Concrete Input & CLI Output Snippets

**Input Reference/Query FASTA & Contig Context (`COHORT-04` / `hgt-scan`)**:

```fasta
>blaTEM-156_WP_061158039.1
MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESFRPEERFPMMSTFKVLLCGAVLS...
>rpoB_housekeeping_K12
MVYSYTEKKRIRKDFGKRPQVLDVPYLLSIQLDSFQKFIEQDPEGQYGLEAAFRSVFPIQSYSGNSELQYVSYRLGEPVF...
```

**Representative JSON Output Snippets (`amr-compare` & `hgt-scan`)**:

```json
{
  "database_version": "2026-08-07.1",
  "total_fam_nodes_loaded": 2253,
  "total_amrprot_sequences": 10078,
  "total_curated_mutations": 1515,
  "total_susceptible_targets": 52,
  "total_cohorts": 10,
  "total_native_calls": 72,
  "total_amrfinder_calls": 72,
  "overall_gene_symbol_jaccard": 1.0,
  "overall_hierarchy_node_concordance_pct": 100.0,
  "overall_method_concordance_pct": 100.0,
  "hgt_plasmid_mean_kl_bits": 0.435,
  "chromosomal_baseline_mean_kl_bits": 0.045,
  "hgt_separation_ratio": 9.67,
  "sample_call": {
    "element_symbol": "blaTEM-156",
    "method": "ALLELEP",
    "hierarchy_node": "blaTEM-156",
    "pct_identity_to_reference": 100.0,
    "pct_coverage_of_reference": 100.0,
    "hgt_tetranuc_kl_bits": 0.443,
    "mobile_context_class": "HGT_CONJUGATIVE_PLASMID_REPLICON"
  }
}
```

```json
{
  "pipeline_id": "hgt-scan-v1",
  "host_assembly": "NZ_CP089412.1_Pseudomonas_aeruginosa_ENV26",
  "total_length_bp": 90000,
  "background_gc_percent": 60.0333,
  "windows_scanned": 35,
  "sample_anomalous_window": {
    "window_id": "HGT-W15",
    "start_bp": 35000,
    "end_bp": 40000,
    "gc_percent": 39.56,
    "tetranucleotide_kl_bits": 0.4957,
    "tetranucleotide_kl_z": 1.8592,
    "is_candidate_island": true
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: Auditing assembled bacterial contigs or predicted proteomes against curated NCBI Reference Gene Hierarchy classifications; distinguishing plasmid/island-borne genes (`D_KL ≈ 0.40–0.49` bits) from chromosomal core housekeeping mutations (`D_KL ≈ 0.04–0.05` bits); validating organism-specific suppression rules (`AMRProt-suppress.tsv`, e.g., `arsR` suppression in *Escherichia*).
- **Limitations & Guardrails**: Classification strictly reflects curated entries in the reference database (`2026-08-07.1`) and cannot assign phenotypic function to uncharacterized novel sequences outside `fam.tsv` / `AMRProt.fa`; compositional `D_KL` signals decay over evolutionary time as horizontally transferred islands ameliorate toward host GC and tetranucleotide equilibrium; `run_native_amr_hgt_cohort` benchmarks ancestor-climb hierarchy resolution and compositional telemetry given reference alignments rather than acting as a standalone raw-read assembler.

---

## 7. Tool #15 — Biosynthetic Gene Cluster Architecture (`bgc-compare`, `bgc-detect`, `bgc-round4`, `bgc-mine`)

### (a) CLI Commands, Aliases, Flags & Modules

- **Genome Detection CLI**: `bio-suite bgc-detect <genome.fasta> [--out runs/bgc-detect.json]`
- **Calibration Harnesses**: `bio-suite bgc-compare` (aliases `gecco-compare`, `bgc-calibration`), `bio-suite bgc-round2` (`bgc-calibrate`), `bio-suite bgc-round3`, `bio-suite bgc-round4`
- **Companion Multi-Stage Pipeline**: `bio-suite bgc-mine [--out runs/bgc-mine-report.json]` (adds MIBiG dereplication, `ARTS`-style self-resistance paralog hooks, and Eisenberg amphipathic peptide profiling)
- **Operator & Source Modules**: `bgc-detect-v4` in `crvscience-labs/src/bgc_mine.rs` and `crvscience-labs/src/pipelines.rs` (`bgc-mine`)
- **Parameters & Flags**: `--out <path>` / `-o <path>`; frozen `RuleSet::V4` (`FROZEN_V3_PARAMS`: `support_window = 6`, `seed_min = 1.2`, `extend_gap = 5000`, `extend_min = 0.9`, `pad = 1000`)

### (b) Stage-by-Stage Computational Algorithm & Empirical Calibration

1. **Stage 1 — 56-Family Plan-7 HMM Library (`build_domain_models_level`)**: Loads `56` biosynthetic marker families across PKS, NRPS, terpene, RiPP, melanin, and siderophore pathways (`34` core `BGC_FAMILIES` + `14` `BGC_FAMILIES_EXTRA` + `8` `BGC_FAMILIES_EXTRA2` from `bgc-round4`), using released official Pfam Plan-7 `.hmm` profiles for `55` of `56` families and a native Henikoff-weighted Stockholm-seed Plan-7 build for `PF13186` (`SPASM`).
2. **Stage 2 — Native 6-Frame ORF Gene Calling (`run_native_prokaryotic_gene_caller`)**: Calls translated proteins directly from the input multi-FASTA genome using Tool #8 (`src/gene_caller.rs`).
3. **Stage 3 — Parallel `MSV`-Prefiltered Plan-7 Domain Scan (`scan_gene_domains`)**: Runs `p7_gmsv` pre-filtering at `7.0` bits (`MSV_PREFILTER_BITS = 7.0`) followed by full `score_sequence_plan7_native` Forward-Backward scoring and filters hits against Pfam curated gathering (`GA`) bit-score thresholds (`CutoffPolicy::Ga`).
4. **Stage 4 — Architecture-Aware Rules & `RuleSet::V4` False-Positive Guards (`classify_core_gene`, `call_clusters_with_params`)**:
   - **Fused-Domain Core Rules**: `PKS-I` requires `PF00109` (`ketoacyl-synt`) fused with `PF00698` (`Acyl_transf_1`), `PF08659` (`KR`), `PF14765` (`PS-DH`), `PF16197`, or `PF16073` (`SAT`), preventing single-domain fatty-acid synthases (`fabB`/`fabF`) from seeding clusters; `NRPS` requires `PF00668` (`Condensation`) or `PF00501` (`AMP-binding`) fused with `PF00550` (`PP-binding`) or `PF07993` (`NAD_binding_4`), excluding housekeeping acyl-CoA synthetases (`fadD`/`acs`).
   - **`RuleSet::V4` Specificity & Recall Guards**: (i) **Immediate-adjacency `NRPS-like` guard** (`partner_reach = 1` instead of `3` genes) requires stand-alone `PF00501` and `PF00550`/`PF03621` (`MbtH`) to be directly adjacent, eliminating false-positive calls in *Treponema pallidum*; (ii) **`RiPP-weak` seed floor (`≥ 1.8`)** restricts broad primary-metabolism-overlapping domains (`PF02624` `YcaO`, `PF04055`+`PF13186` `Radical_SAM`/`SPASM`) so *E. coli* K-12 drops from `3` clusters under `V3` to `1` true cluster (enterobactin); (iii) **Stand-alone `Terpene` & specific `RiPP` seeding (`0.99`)** allows dedicated terpene synthases (`PF03936`, `PF01397`, `PF19086`) and specific precursor/modification markers (`PF19402` `RamS`, `PF13471` `Transglut_core3`, `PF09221` `Bacteriocin_IId`, `PF05114` `MbnB_TglH_ChrH`) to seed autonomously.
   - **Windowed Support & Extension**: Smooths per-gene accessory weights across `±6` genes (`support_window = 6`), extends across gaps `≤ 5,000 bp` while `smoothed_support ≥ 0.9` or `support_weight > 0`, merges adjacent islands, and pads `±1,000 bp`.

**External Reference & Benchmark Results (`VAL-SET-003-MIBIG-BGC-36GENOMES`, `bgc-calibration-round4.json`)**:
- **External Reference**: `GECCO v0.11.0` (`-m 0.8`, CRF over the full Pfam library) and `MIBiG 4.0` curated cluster intervals.
- **36-Genome Two-Stage Reserve Calibration (`182,816,769 bp` = `182.8 Mb`, `127` MIBiG loci, `11` BGC-free controls)**:
  - **Development Cohort (14 bacterial genomes / `91` MIBiG loci + `8` controls)**: Revision 4 (`V4`) recalls **`76/91` (`83.5%`)** loci (`74/91` at `≥ 50%` coverage), matching `GECCO v0.11.0` (`76/91`, `83.5%`) with higher cluster-to-MIBiG overlap share (`29.1%` vs `19.5%`, balanced `F1 = 0.431` vs `0.316`) and **`1` negative-control hit vs `32` for `GECCO`**.
  - **Untouched Second Reserve Cohort (`8` bacterial / `24` loci + `1` fungal `A. fumigatus` chr 4 / `3` loci + `3` controls)**: Revision 4 recalls **`19/24` (`79.2%`)** bacterial loci vs `22/24` for `GECCO` (discordant pairs `(3, 0)`, exact McNemar `p = 0.250`), **`17/17` (`100%`) across all canonical NRPS/PKS/hybrid classes**, `3/3` (`100%`) fungal chr 4 loci in `5` clusters (vs `26` for `GECCO`), and **`0` hits across all `3` BGC-free reserve controls vs `3` for `GECCO`**.
  - **Pooled Negative-Control Guardrail**: Across all `11` BGC-free negative-control chromosomes, `RuleSet::V4` reduces false-positive cluster calls from **`35` (`GECCO`) down to `1`**.

| Stage / Configuration | Scope (`VAL-SET-003`) | Loci Recalled / Total | Clusters Called | Negative-Control Calls | Mean Boundary IoU |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Published `V2` (34 seed families) | Dev (`14` bacterial + `8` controls) | 42 / 91 (46.2%) | 156 | 1 | 0.575 |
| Revision `V3` (48 families) | Dev (`14` bacterial + `8` controls) | 65 / 91 (71.4%) | 222 | 2 | 0.504 |
| **Revision `V4` (56 families, frozen)** | **Dev (`14` bacterial + `8` controls)** | **76 / 91 (83.5%)** | **251** | **1** | **0.460** |
| `GECCO v0.11.0 (-m 0.8)` | Dev (`14` bacterial + `8` controls) | 76 / 91 (83.5%) | 365 | 32 | 0.524 |
| **Revision `V4` (56 families, frozen)** | **2nd Reserve (`8` bacterial + `3` controls)** | **19 / 24 (79.2%; 17/17 NRPS/PKS)** | **142** | **0** | **0.553** |
| `GECCO v0.11.0 (-m 0.8)` | 2nd Reserve (`8` bacterial + `3` controls) | 22 / 24 (91.7%) | 193 | 3 | 0.621 |

### (c) Concrete Input & CLI Output Snippets

**Input Genome FASTA & Pfam Stockholm Seed Snippet (`bgc-detect` on *E. coli* `U00096.3`, enterobactin locus)**:

```fasta
>U00096.3 Escherichia coli str. K-12 substr. MG1655, complete genome (4,641,652 bp)
AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTG
```

```text
# STOCKHOLM 1.0
#=GF ID MbtH
#=GF AC PF03621
#=GF GA 25.0 25.0;
D2B244_STRRD/1  MSNPFEN-ADGTYLALINDEGQYSLWPSWA--EIPAGWTVAF---GE---DTRQACLDHI
//
```

**Representative JSON Output Snippets (`bgc-detect` & `bgc-mine`)**:

```json
{
  "genome": "U00096.3",
  "genome_bp": 4641652,
  "genes_called": 4319,
  "rules": "V4",
  "model_source": "official-pfam (55 of 56 families), remainder seed-built",
  "families": 56,
  "params": { "support_window": 6, "seed_min": 1.2, "extend_gap": 5000, "extend_min": 0.9, "pad": 1000 },
  "sample_cluster": {
    "cluster_id": "U00096.3_native_1",
    "seq_id": "U00096.3",
    "start": 607065,
    "end": 635746,
    "gene_count": 22,
    "core_gene_count": 2,
    "classes": ["NRPS", "NRPS-like"],
    "domains": ["PF00155", "PF00425", "PF00501", "PF00550", "PF00668", "PF00975", "PF03621", "PF08659", "PF13193"]
  }
}
```

```json
{
  "pipeline_id": "bgc-mine-v1",
  "input_mag_or_genome": "Streptomyces_marinus_SCSIO64_MAG.fasta",
  "total_clusters_detected": 3,
  "known_clusters_dereplicated": 1,
  "novel_prioritized_clusters": 2,
  "sample_dossier": {
    "cluster_id": "BGC-NRPS-SCSIO64-02",
    "bgc_class": "Hybrid Non-Ribosomal Peptide Synthetase / Type-I Polyketide (NRPS-T1PKS)",
    "mibig_domain_jaccard_similarity": 0.342,
    "passes_dereplication_novelty_gate": true,
    "medicinal_chemistry_priority_score": 94.6
  }
}
```

### (d) Usage Cases & Guardrails

- **Practical Usage Cases**: High-specificity genome mining across bacterial chromosomes and MAG assemblies (`bgc-detect`, `~25 s` total on `4.64 Mb` *E. coli* K-12); eliminating housekeeping primary-metabolism false positives (`fabB`/`fabF`, `fadD`/`acs`, lone `YcaO`/radical-SAM) before downstream annotation; dereplicating novel orphan scaffolds against `MIBiG` (`< 0.80` domain Jaccard) in `bgc-mine`.
- **Limitations & Guardrails**: Because `RuleSet::V4` requires canonical synthase or defined precursor signatures (`56` families), non-canonical `"other"` and `"saccharide"` clusters lacking a core synthase (`2/7` reserve recall vs `5/7` for `GECCO` CRF) should be cross-checked with full-Pfam CRF tools (`GECCO`); `bgc-detect` invokes the prokaryotic gene caller without eukaryotic intron-splice modeling, so multi-exon fungal chromosomes (`A. nidulans`, `A. fumigatus`) are marked out-of-regime and rely on single-exon core predictions.

---

## Cross-Wiki References

- [Home](Home) — Repository overview and quick start
- [Sequence Acquisition and Alignment](Sequence-Acquisition-and-Alignment) — `fetch`, `mafft-native`, `super-blast`
- [Phylogenomics and Molecular Clocks](Phylogenomics-and-Molecular-Clocks) — `modeltest-compare`, `tree-compare`, `coalescent-compare`, `selection-compare`, `timetree-compare`, `mcmc-skyline`
- [Structural Biophysics, RNA, and Docking](Structural-Biophysics-RNA-and-Docking) — `nonb-dna-compare`, `rna-fold-compare`, `pocket-dock-compare`, `kabsch-tm-compare`, `anm-compare`
- [PopGen, Statistical Genetics, and Complexity](PopGen-Statistical-Genetics-and-Complexity) — `popgen-compare`, `finemap-compare`, `mr-compare`, `complexity-compare`
- [RuNIE Engine, Supervisor, and GUI](RuNIE-Engine-Supervisor-and-GUI) — `runie`, `supervisor`, `align-view`
- [End-to-End Workflows and Datasets](End-to-End-Workflows-and-Datasets) — `VAL-SET-*` dataset provenance and multi-stage pipelines
- [Architecture and Validation](Architecture-and-Validation) — `0🧪`–`5🧪` calibration protocol and crate architecture
