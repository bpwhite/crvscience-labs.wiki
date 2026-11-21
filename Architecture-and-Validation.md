# Crate Architecture, Module Map & 3-Tier Validation Framework

[Home](Home) · [RuNIE Engine, Supervisor & GUI](RuNIE-Engine-Supervisor-and-GUI) · [End-to-End Workflows & Datasets](End-to-End-Workflows-and-Datasets) · **Architecture & Validation**

> Technical architecture, crate dependencies, full source module map, automated `tests/core_fidelity.rs` invariants, and empirical validation safeguards for `crvscience-labs` (`bio-suite` v0.4.0 / `RuNIE` v2.0.2).

---

## 1. Repository & Cargo Workspace Architecture (`Cargo.toml`)

The Cargo workspace (`Cargo.toml`) defines two crates—the root `bio-suite` crate (`version = "0.4.0"`, `edition = "2021"`, `license = "GPL-3.0-or-later"`) and the `seqnet` member crate (`bio-suite-seqnet`)—targeting CPU-native, zero-Python-runtime execution under `[profile.release]` (`opt-level = 3`, `lto = false`, `codegen-units = 16`, `incremental = true`).

### 1.1 Crate Dependencies (`Cargo.toml`)

| Dependency | Version / Path | Role in `crvscience-labs` |
| :--- | :--- | :--- |
| `bio-suite-seqnet` | `path = "seqnet"` (`default-features = false`) | 3-stage hybrid sequence acquisition, SQLite cache with soft-quarantine ledger, locus region coherence, chimeric species OTU assembly & NEXUS export |
| `candle-core` | `0.11.1` | Pure-Rust CPU tensors (`Device::Cpu`), `W_ctx` attention matmuls (`RuNIE`), `Mk+ASC` transition matrices, `SE(3)` frame diffusion, `mfDCA` covariance inversion, Kabsch SVD, ridge regression, chromatin Laplacians & `NNLS` |
| `candle-nn` | `0.11.1` | `log_softmax` & `softmax` posterior probability normalization over operator DAGs |
| `flate2` | `1.1` | Native `DEFLATE` / zlib compression for standalone PNG framebuffer snapshots (`bio_suite_gui`, `align_viewer`, `figure_generator`) |
| `rayon` | `1.10` | Work-stealing data parallelism (`16 MB` global worker stacks) across 32-chain sweeps, `UFBoot2` replicates, `Super-BLAST` audits, `mafft-native`, and 16-chain parallel-tempering `GA-MCMC` |
| `serde` / `serde_json` | `1.0` (`derive`) | Deterministic JSON serialization for manifests, release telemetry, `BIO_SUITE_TOOL_REGISTRY`, and `zero-star-calibration-dump.json` |
| `sha2` | `0.10` | Dual-Pass blinded `SHA-256` sequence/cohort de-identification (`BLIND-COHORT-*`) and cache/query hashing |
| `ureq` | `2.10` (`json`) | Polite synchronous HTTP client for NCBI Entrez (`efetch.fcgi` / `esearch.fcgi`) and RCSB PDB retrieval |

### 1.2 Compiled Binaries (`[[bin]]` & `src/bin/`)

| Binary Name | Entrypoint | Purpose |
| :--- | :--- | :--- |
| **`bio-suite`** | `src/main.rs` | Primary CLI dispatching `runie`, `seqnet-runie`, `sweep`, `burn-in`, `registry`, `fetch`, `mafft-native`, `modeltest`, `bgc-detect`, `timetree-compare`, `mcmc-skyline`, `asgard`/`ncldv`/`mito` syntheses, `align-view`, `supervisor`, and all `*-compare` calibrations |
| **`runie-align-view`** | `src/bin/runie_align_view.rs` | Standalone AliView-modeled desktop GUI & headless focal SVG/PNG/JSON alignment snapshot renderer |
| **`bio-suite-supervisor`** | `src/bin/bio_suite_supervisor.rs` | Standalone autonomous end-to-end study orchestrator (`run`, `list`, `inspect`, `figures`, `gui`, `supermatrix-viz`) & 5-tab Win32 desktop GUI |
| **Audit & Clade Binaries** | `src/bin/*.rs` (`12` binaries) | Dedicated 3-way & clade phylogenomic audit runners: `cambrian_biosuite_audit`, `hymenoptera_biosuite_audit`, `lepidoptera_biosuite_audit`, `mammalia_biosuite_audit`, `multifactorial_nx_l_3way`, `ooa_biosuite_audit`, `pancrustacea_3way`, `plastid_biosuite_audit`, `primate_biosuite_audit`, `synapsida_biosuite_audit`, `tetrapod_biosuite_audit`, `theropoda_biosuite_audit` |

### 1.3 Complete Module Map (`src/*.rs` & `seqnet/src/*.rs`)

| Subsystem | Source Modules | Key Responsibilities |
| :--- | :--- | :--- |
| **CLI, RuNIE Core & Shared Utils** | `lib.rs`, `main.rs`, `runie.rs`, `runie_tools.rs`, `seqnet_runie.rs`, `agent.rs`, `pipelines.rs`, `dag_pipelines.rs`, `sweep.rs`, `fetch.rs`, `prng_util.rs`, `privacy.rs` | CLI dispatch, `candle-core` `GA-MCMC` over 38 operators, 6+ synthesized tool calibrations, `seqnet-runie` 5-stage bridge, Pipelines 1–9 + `dag-chain`, Mode A `sweep` vs. Mode B `burn-in`, polite NCBI Entrez cache, shared `splitmix64`/XML/permutation helpers, local path redaction & FASTA header hygiene |
| **Systematics, MSA, Clocks & Skylines** | `mafft_native.rs`, `phylo.rs`, `modeltest.rs`, `partitioned_modeltest.rs`, `tree_builder.rs`, `coalescent.rs`, `codon_selection.rs`, `timetree_calibration.rs`, `mcmc_skyline.rs`, `haplotype.rs`, `avian_systematics.rs` | 6-stage `mafft-native` (`L-INS-i`/`E-INS-i`/`Q-INS-i`/`FFT-NS-i` + `5.8S` lock), center-star Gotoh, 24/28-model Felsenstein `ModelTest`, edge-linked partitioned ML + stratified `UFBoot2`, `BIONJ+NNI` ML trees, Quartet `MSC` + `LPP` + `ABBA-BABA`, 61/60-state Goldman-Yang + `BEB`, active-set `LSD2` relaxed clocks, Bayesian Skyline MCMC, and `MSN`/`k`-core networks |
| **Comparative Genomics, AMR, BGC & Non-B DNA** | `super_blast.rs`, `orthology.rs`, `synteny.rs`, `gene_caller.rs`, `profile_hmm.rs`, `pangenome.rs`, `amr_hgt.rs`, `bgc_mine.rs`, `nonb_dna.rs`, `complexity.rs`, `genome_target.rs`, `disease_panels.rs`, `htt_repeat_expansion.rs` | 5-stage adaptive `Super-BLAST`, `BLOSUM62` SW `RBH`, `(w,k)`-minimizer synteny + `SyRI`, 6-frame dicodon + Shine-Dalgarno `EM` gene caller, Plan-7 Profile HMM, `rGFA` superbubbles, 2,253-node AMR + `D_KL` HGT islands, Pfam `GA` `BGC` caller, G4Hunter + Boltzmann `Z-Hunt-II`, `H1..H6`/`LZ76`/`DFA`, `BIO_SUITE_TOOL_REGISTRY`, 32-panel disease atlas, `HTT` CAG somatic cliff |
| **RNA, 3D Structure & Biophysics** | `rna_fold.rs`, `na_structure_1d2d3d.rs`, `pocket_dock.rs` | Turner-2004 MFE + McCaskill partition function + `rG4`, `SE(3)` 1D→2D→3D nucleic acid tertiary folding, Voronoi α-sphere cavity druggability + `SE(3)` Trott–Olson Vina docking |
| **Step-Up Syntheses & Autonomous Supervisors** | `asgard_tier_synthesis.rs`, `ncldv_tier_synthesis.rs`, `mito_tier_synthesis.rs`, `supervisor.rs`, `supervisor_study.rs`, `supervisor_figures.rs`, `supervisor_manuscript.rs`, `supermatrix_audit_util.rs`, `supermatrix_viz.rs`, `anopheles_biosuite.rs`, `supervisor_acanthochitonidae.rs`, `supervisor_basal_metazoa.rs`, `supervisor_basal_metazoa_figures.rs`, `supervisor_basal_metazoa_manuscript.rs`, `supervisor_china_aus_pests.rs`, `supervisor_china_aus_pests_manuscript.rs`, `supervisor_isoptera.rs`, `supervisor_nematoda.rs`, `supervisor_nudibranchs.rs`, `supervisor_snails.rs`, `supervisor_us_ag_pests.rs`, `supervisor_us_ag_pests_manuscript.rs` | Tier 1→3 *Asgard*, *NCLDV*, and Proto-Mitochondrial syntheses; autonomous `bio-suite-supervisor` engine; shared `>= 80%` supermatrix & 4-regime audit helpers; `Supp Fig S4` positional coverage SVG generator; dedicated clade supervisors for `PREPRINT-05` & `PREPRINT-22`–`PREPRINT-30` |
| **GUI, Graphics & Calibration Harnesses** | `bio_suite_gui.rs`, `align_viewer.rs`, `figure_generator.rs`, `graphical_reports.rs`, `msa_calibration.rs`, `super_blast_calibration.rs`, `pseudo_loss_calibration.rs`, `mk_morpho_calibration.rs`, `kaiabc_allostery_calibration.rs`, `rp16_supermatrix_calibration.rs`, `codon_opt_calibration.rs`, `repeat_motif_calibration.rs`, `kabsch_tm_calibration.rs`, `dca_coevo_calibration.rs`, `popgen_calibration.rs`, `chrom_condensate_calibration.rs`, `clonal_synth_calibration.rs`, `finemap_coloc_calibration.rs`, `mr_twas_calibration.rs`, `splicing_crispr_calibration.rs`, `kmer_complexity_calibration.rs` | 5-tab Win32 GUI, AliView-modeled alignment viewer, Preprint 18/21 locked figure & `.tex`/`.pdf` generator, Tier 3 SVG/PDB reports, and all `Dev + Reserve` external calibration harnesses (`MAFFT`, `MACSE`, `PAML`, `IQ-TREE`, `ViennaRNA`, `Biopython`, `SciPy`) |
| **`seqnet` Member Crate (`seqnet/src/*.rs`)** | `lib.rs`, `main.rs`, `config.rs`, `db.rs`, `entrez.rs`, `region.rs`, `neurons.rs`, `neural_tensor.rs`, `otu.rs`, `align_nexus.rs`, `gui.rs` | `ConsensusConfig` & locus panels, SQLite cache + soft-quarantine ledger (`database_registry`), polite Entrez `mdat` delta fetcher, dominant `k`-mer diagonal core coherence (`region.rs`), 3-stage cyclic neural message passing (`neurons.rs`), 8-feature + 2-layer MLP scoring (`neural_tensor.rs`), species-per-genus OTU assembly (`otu.rs`), parallel Gotoh NEXUS export (`align_nexus.rs`), and live `egui` monitor (`gui.rs`) |

### 1.4 Automated Integration Suite (`tests/core_fidelity.rs`)

Using compact deterministic fixtures (`tests/fixtures/carnivora_coi_mini.fasta`, `tests/fixtures/chr1_agrn_motif_mini.fasta`), `tests/core_fidelity.rs` verifies:
1. **FASTA & IUPAC Reading-Frame Fidelity**: Ensures degenerate IUPAC bases (`W`, `Y`, `R`, `L`) normalize in-frame to `N` without inducing frameshifts.
2. **Phylogenetics, Complexity & Pipelines 1–9**: Tests `K2P`/`TN93`/`NJ`/`ABGD`, sliding-window Shannon/`LZ76`/`DFA`/`Hurst`/`G4Hunter`/`Z-Hunt-II`, Wakefield `ABF`, Pipelines 3–9 + `dag-chain`, 32-panel `disease_atlas`, `mafft-native`/Gotoh, and `bgc_mine` Stockholm/RuleSet V3 gates.
3. **`RuNIE` & Cross-Tool Calibration Fidelity**: Verifies `RuNIE` 3-Tier studies, `MACSE`/`PAML` `RELAX`, and exact `SciPy` / `Biopython` concordance across `chrom`, `clonal`, `finemap`, `mr`, `splicing_crispr`, `kmer_complexity`, and `super_blast`.
4. **Repository Hygiene & Static Estimator Guardrails**: Enforces GitHub `< 384 KB` search-index compliance per tracked text file, `< 100 MB` file cap, valid UTF-8, `<= 10` files in `tests/`, and runs `test_ml_tree_bootstrap_estimator_equivalence_and_source_guardrails`—scanning `src/*.rs` to ban legacy ad-hoc uniform-JC/NJ bootstrap helpers outside `tree_builder.rs` and `phylo.rs` and verifying `estimator_self_consistent == true` (`identity_replicate_concordance_pct >= 95.0%` on the 8-taxon Carnivora `RY3` panel).

---

## 2. Methodological Safeguards & 3-Tier Validation Framework

### 2.1 The 3-Tier Research Scope System

| Scope Tier | Dataset & Partition Policy | Validation Gate |
| :--- | :--- | :--- |
| **Tier 1: Exploratory** | Surveys newly acquired, classic reference, or previously unseen datasets, or runs initial `*-compare` / `burn-in` probes | Profiles sequence biotypes, marker entropy, and dataset anomalies; surfaces `K_min` capability gaps |
| **Tier 2: Validation** | Evaluates curated validation cohorts (`VAL-SET-001`–`VAL-SET-069`) strictly partitioned into **Development (`Dev`)** parameter-tuning splits and frozen **Untouched Reserve (`Res`)** verification splits | Replicates primary peer-reviewed literature parameters (`r ≥ 0.99`, `100%` regime match) and executes Dual-Pass Blinded `SHA-256` audits |
| **Tier 3: Scientific** | Integrates validated cohorts with expanded `≥ 1.0 Mb` multi-modal datasets across 5–8 chained `RuNIE` operators | Tests mechanistic hypotheses (`H1`–`H3`) alongside a dedicated **Hypothesis Falsification Control (`H4`)**, emitting vector `.svg` reports and 3D `.pdb` bundles |

### 2.2 Bayesian Prior → Posterior `0–5 Beaker` (`0★–5★`) Scoring Gate

CRV Science Labs decouples **Scope Tier (`Tier 1`–`3`)** from **Analytical Depth & Empirical Signal (`0★`–`5★` / `0🧪`–`5🧪`)**. An initial depth prior (`B_prior`) is strictly calibrated down or up to the empirical posterior (`B_posterior`) based on observed `Z`-scores, cohort scale, and negative controls:

| Rank / Beakers | Classification | Quantitative Gate Criteria | Public Standalone? |
| :---: | :--- | :--- | :---: |
| **`0★` (`0🧪`)** | **Null Noise / Marker Failure / Reject** | Collapsed barcoding gap `≤ 0.0`, bootstrap `< 70%`, HGT sliding-window `Z < 2.50 SD`, `0` BGC synthases, or somatic `JSD < 0.05 bits` | **No** (`generate_article: false`; dumped to `runs/zero-star-calibration-dump.json`) |
| **`1★` (`1🧪`)** | **Baseline / Review Note** | Single-locus benchmark (`N = 1` contig with `Z ≥ 2.50 SD`), intragenomic paralog baseline, known `MIBiG` rediscovery (`Jaccard ≥ 0.80`), or falsified `H4` negative control stratum | Yes (explicit baseline scope note) |
| **`2★` (`2🧪`)** | **Technical Validation** | Multi-locus (`≥ 5` loci/operons) or multi-family (`10–24` taxa) reproducible validation across Dev + Reserve cohorts (`r ≥ 0.99`) | Yes |
| **`3★` (`3🧪`)** | **Comparative Synthesis** | Cross-clade (`≥ 25` taxa) or multi-chromosome (`≥ 5` chromosomes / `≥ 250 kb`) synthesis across `≥ 2` engines (`Z ≥ 3.00 SD`) | Yes |
| **`4★` (`4🧪`)** | **Strong Emergent Signal** | Chained 3–4 pipeline convergence across `≥ 250 kb` (`Z ≥ 3.50 SD`) or coupled epistatic barrier `ΔE ≥ 12.0 kcal/mol` | Yes |
| **`5★` (`5🧪`)** | **Significant Biological Signal** | Multi-omic convergence across `≥ 1.0 Mb` and `≥ 50` taxa/loci, `≥ 4` chained `RuNIE` engines, positive-stratum `Z ≥ 4.80 SD` and all-stratum `Z ≥ 4.50 SD` (including `H4`) | Yes |

### 2.3 Dual-Pass `SHA-256` Blinded Concordance (`D_ctx`)

To verify that signals derive from sequence and structural biophysics rather than metadata priors (`popgen-blind-dualpass`), Tier 2 validation runs a two-pass audit:
1. **Pass 1 (Blinded De-Identified Extrapolation)**: Species names, locus symbols, accessions, and subpopulation tags are replaced with `SHA-256` opaque tokens (`BLIND-COHORT-*`). `RuNIE` infers biotype, evolutionary regime, and signal strength (`Z_blind`) purely from sequence/structure tensors (`H_pos2`, 4-mer `D_KL`, `Dayhoff-6` `RCFV`, `TM-score`).
2. **Pass 2 (Context-Aware Unblinding)**: Original labels are restored to compute `Z_ctx` and the discordance score `D_ctx = abs(Z_blind - Z_ctx)`. Clean benchmarks yield `D_ctx = 0.0000 SD`; cohorts with `D_ctx ≥ 2.50 SD` automatically flag repository context errors (misclassified `NUMT` paralogs, sample swaps, chimeric MAG host contigs, `5′`/`3′` PCR chimeras, or HGT events).

### 2.4 Supermatrix Inclusion Gate, Coalescent Routing & Estimator Self-Consistency

- **Strict `≥ 80%` Total-Site & `≥ 2`-Locus Supermatrix Gate (`passes_supermatrix_phylogram_coverage_gate`)**: In `src/supervisor_study.rs` and `src/supermatrix_audit_util.rs`, an OTU enters concatenated phylograms, chronograms, ML tree search (`UFBoot2`), and `ModelTest` (`Figure 1`, `Figure 2`, `Table 3A`) **only** when `valid_bases / total_supermatrix_cols ≥ 0.80` (measured strictly over **total alignment columns**, never locus count alone) **and** `loci_present ≥ 2`. Single-locus (`COX1`-only) and sparse OTUs (`< 80%` of supermatrix columns) are excluded from concatenated trees so missing-data blocks cannot distort branch lengths, while remaining included in **coalescent and population-genetic analyses** (per-locus Quartet MSC `Figure 3`, `ABBA-BABA`, single/multi-locus Skylines `Figure 4`, and `TCS`/`MSN` haplotype networks). Sparse nuclear rRNA partitions (`SSU_18S` / `LSU_28S`) also require `≥ 50%` taxon occupancy before entering the supermatrix, and asymmetric `N_nuc << N_mito` padding (`> 70%` missing data) is prohibited for molecular clocks.
- **Model-Matched `UFBoot2` & Runtime Self-Consistency (`estimator_self_consistent == true`)**: `tree_builder::infer_native_ml_tree_with_bootstrap` and `partitioned_modeltest::infer_partitioned_supermatrix_ml_with_bootstrap` carry each regime’s exact fitted `(Q, π, p_inv, rate_cats)` and mixed 4-state/2-state `RY3` column alphabet directly into bootstrap resampling, extract canonical bipartitions via recursive post-order traversal (`extract_canonical_splits_from_ml_nodes`), explore RELL candidate trees strictly from bootstrap-resampled replicates without `w^0` unresampled memorization, and abort if the runtime Dual Likelihood + Identity-Replicate Self-Consistency Gate fails (`lnl_deficit_nats ≤ max_allowed_deficit` and `identity_replicate_concordance_pct ≥ 85.0%` or `st_gain ≤ 2.0`).
- **Circular Mitogenome `COX1` Codon-1 Phasing & `Raw-0Beaker` Dense-Control Rules**: `phase_circular_mitogenome` (`src/supervisor_study.rs`) rotates circular mitogenomes (`≥ 8,000 bp`) across both strands and all 6 Table-5 mitochondrial reading frames to canonical `COX1` Codon-1 start before alignment (preventing `+13%` to `+48%` arbitrary linearization boundary bloat). For Regime 4 negative controls (`build_raw0_for` in `src/supermatrix_audit_util.rs`), `Raw-0Beaker` matrices prohibit `-` gap padding to `L` (which would artificially lower pruning penalties) and prohibit repeatedly tiling a short `~658 bp` barcode slice (which artificially inflates `UFBoot2`); instead, `Raw-0Beaker` fills dense `ACGT` length `L` from rotated unphased mitogenomes plus quarantined outlier records.

### 2.5 Mode A vs. Mode B Provenance Separation & Privacy Sanitization

- **Mode A (Empirical Real Data) vs. Mode B (Procedural Burn-In)**: Empirical runs (`bio-suite sweep`, `bio-suite runie`, `bio-suite-supervisor`, `bio-suite seqnet-runie`) operate exclusively on real cached NCBI RefSeq/GenBank and RCSB PDB sequences (`data_provenance: "EMPIRICAL DATA: NCBI REFSEQ/GENBANK CACHED"`, synced across `crvscience-labs/cache/` and 5 tiered Google Drive cohort folders via `ingest-tools/labs-gdrive-datasets.js`). Procedural threshold testing (`bio-suite burn-in` / `bio-suite sweep --burn-in`) uses deterministic generators across synthetic grids and is hard-stamped `data_provenance: "CALIBRATION DATA: PROCEDURALLY GENERATED"` with `publishable_standalone: false`.
- **Privacy & Metadata Hygiene (`src/privacy.rs`)**: Before writing logs, JSON reports, or prompt summaries, `redact_local_paths` rewrites any absolute local Windows or Unix paths to repo-relative or filename-only tokens, `default_scratch_dir` isolates working scratch directories under the system temporary directory, and `classify_sequence_metadata_false_positives` + `sanitize_fasta_header_for_log` normalize verbose GenBank headers into structured `accession | taxon | gene` strings.

### 2.6 Building & Testing from Source

```bash
# Clone public repository and run verification suite
git clone https://github.com/bpwhite/crvscience-labs.git
cd crvscience-labs

# Type-check all library, binary, and integration targets
cargo check --all-targets

# Run the full unit + integration test suite (including tests/core_fidelity.rs) in release mode
cargo test --release

# Build all three compiled release binaries (bio-suite, runie-align-view, bio-suite-supervisor)
cargo build --release --bins
```
