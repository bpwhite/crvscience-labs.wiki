# CRV Science Labs Wiki (`bio-suite v0.4.0` & `RuNIE v2.0.2`)

[![Zenodo DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.23969275-1d4ed8.svg)](https://doi.org/10.5281/zenodo.23969275) [![Figshare DOI](https://img.shields.io/badge/Figshare-10.6084%2Fm9.figshare.34919469-0f766e.svg)](https://doi.org/10.6084/m9.figshare.34919469) [![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-334155.svg)](https://github.com/bpwhite/crvscience-labs/blob/main/LICENSE) [![Labs Portal](https://img.shields.io/badge/Portal-crvscience.com%2Flabs-0369a1.svg)](https://crvscience.com/labs)

High-throughput GPL-3.0 bioinformatics, chemoinformatics, molecular systematics, and information-theoretic genome complexity suite with deterministic worker-agent pipelines.

> **Dry-Lab Computational Scope:** All modules documented in this wiki perform in-silico sequence curation, multiple sequence alignment, likelihood phylogenomics, molecular-clock dating, coalescent skyline MCMC, pangenome graph decomposition, structural biophysics, and statistical genetics over public NCBI, RCSB PDB, Pfam, and OMIM/ClinVar reference archives.

## Executive Architecture Overview

- **Core Workspace Crate:** `bio-suite v0.4.0` (`RuNIE v2.0.2`, `GPL-3.0-or-later`)
- **Companion Workspace & GUI Binaries:** `bio-suite-seqnet` (`seqnet/`), `bio-suite-supervisor` (`src/bin/bio_suite_supervisor.rs`), and `runie-align-view` (`src/bin/runie_align_view.rs`)
- **Numerical & Parallel Foundation:** `candle-core v0.11.1`, `candle-nn v0.11.1`, `rayon v1.10`, `ureq`, `sha2`, `flate2`, `serde_json`
- **Empirical Validation Portfolio:** `37` calibrated tools (`23.19×` aggregate benchmark speedup vs. external reference binaries), `30` published preprints (`PREPRINT-01`–`PREPRINT-30`), `143` published discoveries, and `68` curated empirical cohorts (`VAL-SET-001`–`VAL-SET-069`, `VAL-SET-066` unallocated)
- **Indexed Source Inventory:** `86` Rust source modules and `1` integration test suites

### Public Repositories, Archives & Release Mirrors

| Resource | Location | Role |
| :--- | :--- | :--- |
| **CRV Science Labs Portal** | [https://crvscience.com/labs](https://crvscience.com/labs) | Interactive discoveries, preprints, SVG figures, and validation tables |
| **Zenodo Software & Archive DOI** | [10.5281/zenodo.23969275](https://doi.org/10.5281/zenodo.23969275) | Versioned source and preprint citation record (`CITATION.cff` v2.0.1) |
| **Figshare Collection DOI** | [10.6084/m9.figshare.34919469](https://doi.org/10.6084/m9.figshare.34919469) | Companion preprint bundle archive |
| **GitHub Primary** | [https://github.com/bpwhite/crvscience-labs](https://github.com/bpwhite/crvscience-labs) | Primary source mirror and issue tracker |
| **Codeberg Mirror** | [https://codeberg.org/crvscience/crvscience-labs](https://codeberg.org/crvscience/crvscience-labs) | Independent European Forgejo Git mirror |
| **GitLab Mirror** | [https://gitlab.com/bpcwhite/crvscience-labs](https://gitlab.com/bpcwhite/crvscience-labs) | Secondary Git mirror |
| **Hugging Face Mirror** | [https://huggingface.co/crvscience/crvscience-labs](https://huggingface.co/crvscience/crvscience-labs) | Public research hub mirror |
| **SourceForge Code & Files** | [Code](https://sourceforge.net/p/crv-science-apps/code/ci/main/tree/) / [Files](https://sourceforge.net/projects/crv-science-apps/files/) | Git mirror plus downloadable release tarballs and preprints |

---

## Quick-Start Build, Test & Global CLI Flags

```bash
git clone https://github.com/bpwhite/crvscience-labs.git
cd crvscience-labs

# Run the full Rust unit and core-fidelity integration suite
cargo test --release

# Build all workspace binaries in release mode
cargo build --release
```

Compiled workspace binaries live under `target/release/`:
- `bio-suite` (`src/main.rs`) — master CLI dispatching Tools `#1`–`#36`, `seqnet-runie`, synthesis sweeps (`asgard-tier3`, `ncldv-tier3`, `mito-tier3`, `htt-somatic-repeat`), `agent`, `avian-sweep`, `disease-atlas`, `sweep`, and `burn-in`.
- `bio-suite-seqnet` (`seqnet/src/main.rs`) — standalone Entrez INSDSeq ingestion, SQLite `mdat` delta-cache, soft-quarantine ledger, OTU assembler, and partitioned NEXUS builder.
- `bio-suite-supervisor` (`src/bin/bio_suite_supervisor.rs`) — multi-compartment phylogenomic orchestrator and native Win32 5-tab GUI.
- `runie-align-view` (`src/bin/runie_align_view.rs`) — GPU-free Win32 multiple sequence alignment viewer and headless SVG/PNG snapshot renderer.

### Global CLI Flags & Environment Variables

| Flag / Env Var | Accepted Values / Default | Behavior |
| :--- | :--- | :--- |
| `--out`, `-o` | `<path>` (per-command default under `../labs/releases/` or `runs/`) | Overrides the JSON calibration or summary report output path (`emit_json_output`). |
| `--aligner` | `native` (default) or `mafft` | Switches pipelines such as `agent coi-barcode-cluster` and `runie` between pure-Rust MSA (`gotoh-msa` / `mafft-native`) and external `MAFFT v7.526`. |
| `BIO_SUITE_CACHE_DIR` | Path string (default `cache`) | Overrides the local NCBI Entrez and PDB polite-cache directory managed by `PoliteCacheManager` (`src/fetch.rs`). |
| `NCBI_API_KEY` | Optional NCBI E-utilities key | Raises `seqnet` Entrez request pacing from `≤ 2.9 req/s` to `≤ 9.5 req/s` (`seqnet/src/entrez.rs`). |

---

## Master Tool & Pipeline Navigator (Tools `#1`–`#37` + Orchestrators)

Every calibrated tool (`#1`–`#37`), auxiliary workspace crate, and multi-stage synthesis pipeline maps to an in-depth technical reference page below. Deep dives in this wiki focus first on [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) and [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks).

| ID | Tool / Workflow & CLI Command(s) | Core Module(s) | External Counterpart(s) | Concordance Metric | Speedup | Wiki Deep Dive |
| :---: | :--- | :--- | :--- | :--- | :---: | :--- |
| **A0** | **`bio-suite seqnet-runie`**, **`bio-suite-seqnet`** | `seqnet/src/*.rs`, `src/seqnet_runie.rs` | `Entrez Direct` / `SuperCRUNCH` | Zero silent drops; non-destructive `quarantine_ledger` + Coleoptera backbone clades (`McKenna2019` / `Zhang2018`) | Incremental SQLite `mdat` delta cache | [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) |
| **A1** | **`bio-suite fetch`** (`coi-barcodes`, `chr1-section-a`) | `src/fetch.rs` | `Biopython Entrez` | SHA-256 deterministic polite cache (`400 ms` min interval) | Superseded by `seqnet` for large builds | [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) |
| **A2** | **`runie-align-view`**, **`align-view`**, **`align-snapshot`** | `src/align_viewer.rs`, `src/bin/runie_align_view.rs` | `AliView` / `Jalview` | Identical translated ORFs (Tables `1, 2, 5, 11`), `RY3`/`Dayhoff-6`, SVG + PNG parity | Instant Win32 + headless CLI | [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) |
| **#1** | **`align-compare`**, **`mafft-native`**, **`runie-mafft-linsi`**, **`its-align`** | `src/mafft_native.rs`, `src/phylo.rs`, `src/msa_calibration.rs` | `MAFFT v7.526`, `MUSCLE5`, `trimAl` | `COX1` `r = 1.0000`; `16S` `r = 0.9961`; `18S` `r = 0.9995`; `ITS` `r = 0.9653–0.9707`; `RbcS` `r = 0.9139`; `HOXD13` `r = 0.9430` | `2.7×`–`14,269×` | [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) |
| **#2** | **`modeltest`**, **`modeltest-compare`**, **`phylo-2x2-compare`** | `src/modeltest.rs` | `jModelTest v2.1.9`, `PhyML v3.0` | Mean `Δln L = 0.0086` across 24 models; `100%` top `BIC`/`AICc` match | `14.3×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#2b** | **Edge-Linked Partitioned ModelTest** (`partitioned_modeltest`) | `src/partitioned_modeltest.rs`, `src/supermatrix_viz.rs` | `IQ-TREE v2.4.0 -p` / `ModelFinder` | Stratified `UFBoot2` (`RF = 0`), `RCFV` cut `92.5%` (`0.0600 → 0.0045` on `VAL-SET-069`) | Rayon multi-locus parallel | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#3** | **`tree-compare`** (`bionj-nni-ml-tree`) | `src/tree_builder.rs` | `IQ-TREE v2.4.0`, `RAxML-ng` | 54-taxon vertebrate mitogenomes: `100%` crown recovery, `RF = 0.039`, `estimator_self_consistent = true` | `12.4×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#4** | **`coalescent-compare`**, **`astral-compare`** | `src/coalescent.rs` | `ASTRAL v5.7.8`, `Dsuite` | `1,064` gene trees (3 cohorts): `100%` topology match (`RF = 0.0000`), quartet `r = 1.000000` | Multi-core Rust DP | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#5** | **`selection-compare`**, **`codeml-compare`**, **`paml-compare`** | `src/codon_selection.rs` | `PAML v4.10.10 codeml`, `HyPhy` | `ln L` `r = 0.999999` across `M0`/`M1a`/`M2a`/Branch; `100%` BEB site match | Direct 61/60-state CTMC | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#6** | **`orthology-compare`**, **`diamond-compare`** | `src/orthology.rs` | `DIAMOND v2.2.8`, `OrthoFinder`, `BUSCO` | `2,646` pairs (4 cohorts): bit-score `r = 0.99989`, `100%` 1:1 RBH & in/out-paralog calls | Compiled Rust SW-BLOSUM62 | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#7** | **`synteny-compare`**, **`minimap2-compare`** | `src/synteny.rs` | `Minimap2 v2.31-r1302`, `MUMmer4`, `SyRI` | `376.9 kb` (4 cohorts): `100%` SV call match, BLAST ID MAE `0.06%`, `de` MAE `0.0004` | Parallel `(w, k)` chaining | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#8** | **`gene-compare`**, **`prodigal-compare`** | `src/gene_caller.rs` | `Prodigal v2.6.3`, `AUGUSTUS`, `Helixer` | `396 kb` (6 bacterial genomes): `99.71%` 3′-stop match, `cscore` `r = 0.99995` | 6-frame ORF graph | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#9** | **`hmm-compare`**, **`hmmer-compare`** | `src/profile_hmm.rs` | `HMMER v3.4`, `Infernal` | `21` targets / `28` domains: `100%` Sens/Spec, dom bitscore `r = 0.99986`, env IoU `0.9892` | Plan-7 SIMD/Rayon | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#10** | **`nonb-dna-compare`**, **`g4hunter-compare`**, **`zhunt-compare`** | `src/nonb_dna.rs`, `src/complexity.rs` | `G4Hunter v1.0`, `Z-Hunt-II` (`zhunt3`) | `18,461 bp`: `G4Hunter` `r = 1.000000`, `65/65` G4 & `323/323` Z-DNA `IoU = 1.0000`, `ΔLk_1/2` MAE `0.0111` | Native Boltzmann DP | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#11** | **`rna-fold-compare`**, **`na-1d2d3d-compare`** | `src/rna_fold.rs`, `src/na_structure_1d2d3d.rs` | `ViennaRNA v2.7.2`, `US-align` | 12 RNA families: MFE `r = 0.9992`, `F1 = 0.9854`; 7 PDB 3D benchmarks: mean `RMSD = 1.48 Å`, `TM = 0.724` | Unified 1D→2D→3D | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#12** | **`pocket-dock-compare`**, **`fpocket-compare`**, **`vina-compare`** | `src/pocket_dock.rs` | `fpocket v4.2.3`, `AutoDock Vina v1.2.7` | 10 PDB complexes: druggability `r = 0.9718`, `ΔG_dock` `r = 0.9906` (`MAE = 0.259 kcal/mol`), `100% < 2.0 Å` | SE(3) Rust docking | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#13** | **`pangenome-compare`**, **`minigraph-compare`**, **`gfatools-compare`** | `src/pangenome.rs` | `minigraph v0.21-r606`, `gfatools v0.5-r296` | `1.81 Mb` (`60` haplotypes): `100%` segment/link/walk/bubble `F1`, length `r = 1.000000` | `16.7×` | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#14** | **`amr-compare`**, **`hgt-scan`** | `src/amr_hgt.rs`, `src/pipelines.rs` | `NCBI AMRFinderPlus v4.2.7` | 10 cohorts (`6` ESKAPE taxgroups): `72/72` call match, symbol `Jaccard = 1.0000`, `9.67×` HGT `D_KL` | 2,253-node `fam.tsv` | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#15** | **`bgc-compare`**, **`bgc-round3`**, **`bgc-round4`**, **`bgc-detect`**, **`bgc-mine`** | `src/bgc_mine.rs` | `GECCO v0.11.0`, `MIBiG 4.0`, `antiSMASH 7` | `36` genomes (`182.8 Mb`): `76/91` (`83.5%`) dev, `17/17` NRPS/PKS 2nd-reserve, `1` vs `35` control FPs | 56 Pfam Plan-7 HMMs | [Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining) |
| **#16** | **`pseudo-loss`**, **`relax-compare`**, **`macse-compare`** | `src/pseudo_loss_calibration.rs`, `src/pipelines.rs` | `MACSE v2.07`, `PAML v4.10.10`, `gnomAD v4 pLoF` | 12 cohorts (`120` seqs): `100%` `!`/`*` recall/precision, `ln L` `r = 1.0000`, `RELAX k` `MAE = 0.0033` | 3-frame codon DP + CTMC | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#17** | **`mk-compare`**, **`mk-morpho-compare`**, **`morpho-compare`** | `src/mk_morpho_calibration.rs`, `src/runie_tools.rs` | `IQ-TREE v2.4.0 -st MORPH`, `MrBayes`, `ape::pic` | 12 clades: `abs(Δln L_MK) = 0.0000`, `abs(Δln L_MK+ASC) = 0.0001` (`r = 1.0000`), `PIC LOO R² = 0.9990` | `2,484.2×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#18** | **`anm-compare`**, **`kaiabc-compare`**, **`allostery-compare`** | `src/kaiabc_allostery_calibration.rs`, `src/runie_tools.rs` | `SciPy v1.18.1` (`eigh` + `solve_ivp`), `NumPy v2.5.4` | 12 cohorts: GNM `abs(Δλ₁) = 0.000000`, B-factor `r = 1.000000`, period `MAE = 0.0000 h` | `137.0×` | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#19** | **`rp16-compare`**, **`supermatrix-compare`**, **`dayhoff6-compare`** | `src/rp16_supermatrix_calibration.rs`, `src/runie_tools.rs` | `IQ-TREE v2.4.0` (`-st AA` / `MORPH`), `PhyloBayes-MPI` | 12 cohorts: `abs(Δln L) = 0.0000` (`r = 1.000000`), `93.08%` bias reduction, `12/12` LBA reversal | `630.9×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#20** | **`codon-opt-compare`**, **`mrna-compare`**, **`codon-opt`** | `src/codon_opt_calibration.rs`, `src/runie_tools.rs` | `ViennaRNA v2.7.2`, `LinearDesign v1.0`, `codonW` | `VAL-SET-009` (12 cohorts): `MAE ΔMFE = 0.0000`, `MAE ΔG_ens = 0.0000 kcal/mol`, `100%` AA identity | `10.48×` | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#21** | **`repeat-motif-compare`**, **`spidroin-compare`**, **`silk-compare`** | `src/repeat_motif_calibration.rs`, `src/runie_tools.rs` | `SciPy v1.18.1`, `NumPy v2.5.4`, `Spider Silkome DB` | `VAL-SET-010`: `MAE ΔTensile = 0.0000 GPa`, `MAE ΔToughness = 0.0000 MJ/m³`, empirical `r = 0.9979` | `853.3×` | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#22** | **`kabsch-tm-compare`**, **`motif-rmsd-compare`**, **`scaffold-rmsd-compare`** | `src/kabsch_tm_calibration.rs`, `src/runie_tools.rs` | `SciPy v1.18.1` (`scipy.linalg.svd`), `US-align` | `VAL-SET-011` (12 PDBs): `MAE ΔRMSD = 0.0000 Å`, `MAE ΔTM-score = 0.0000`, `det(R) = +1.00` | `320.2×` | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#23** | **`dca-compare`**, **`co-evo`**, **`mfdca-compare`**, **`potts-compare`** | `src/dca_coevo_calibration.rs`, `src/dag_pipelines.rs` | `SciPy v1.18.1` (`linalg.inv`), `plmDCA` | `VAL-SET-012`: `MAE ΔDCA_APC = 0.0000`, `100.0%` Top-3 contact precision, `692.28×` trap separation | `90.68×` | [Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking) |
| **#24** | **`popgen-compare`**, **`haplo-cluster`**, **`haplo-compare`**, **`msn-compare`** | `src/popgen_calibration.rs`, `src/haplotype.rs` | `SciPy v1.18.1`, `DnaSP v6`, `PopART` | `VAL-SET-013` (12 cohorts): `MAE Δπ = 0.0000`, `MAE ΔTajima D = 0.0000`, `MAE ΔF_ST = 0.0000`, `100%` MST | `7.90×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#25** | **`popgen-tier2-validate`**, **`popgen-tier2-deep-sweep`** | `src/popgen_calibration.rs` | `SciPy v1.18.1`, `ViennaRNA v2.7.2` | `VAL-SET-014`/`015` (`684 kb`): `MAE Δ(W1/W5) = 0.0000`, `MAE ΔC_B = 0.0000`, `100%` k-core match | `26.5×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#26** | **`popgen-tier2-blind-validate`**, **`popgen-blind-validate`** | `src/popgen_calibration.rs` | Pass 1 Blinded vs. Pass 2 Unblinded `RuNIE` | `520 kb` (16 cohorts): `D_ctx = 0.00 SD` on 8 clean cohorts; `6/6` (`100%`) trap detection (`2.60–5.76 SD`) | Dual-pass `SHA-256` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#27** | **`popgen-tier3-synthesis`**, **`haplomap-tier3`** | `src/popgen_calibration.rs`, `src/graphical_reports.rs` | Chained `Zuker + mfDCA + k-core + SVG/PDB` | `28` cohorts (`1.08 Mb`): `H1` `+4.84 SD` (`5🧪`), `H2` `+4.74 SD` (`5🧪`), `H3` `+4.18 SD` (`4🧪`), `H4` null (`1🧪`) | Integrated Tier 3 | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#28** | **`chrom-compare`**, **`chrom-condensate`**, **`tad-compare`** | `src/chrom_condensate_calibration.rs`, `src/dag_pipelines.rs` | `SciPy v1.18.1` (`csgraph.laplacian`, `eigh`), `NumPy` | `VAL-SET-016` (`119.36 Mb`): `MAE Δλ₂ = 0.0000`, `MAE ΔS_VN = 0.0000 bits`, `12/12` regime match | `10.94×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#29** | **`clonal-compare`**, **`clonal-synth`**, **`nnls-compare`** | `src/clonal_synth_calibration.rs`, `src/dag_pipelines.rs` | `SciPy v1.18.1` (`entropy`, `jensenshannon`, `nnls`) | `VAL-SET-017` (`12,930` cells / `133,890` SNVs): `MAE ΔH_96 = 0.0000`, `MAE ΔNNLS = 0.0000`, `MAE ΔChronos = 0.0000` | `15.71×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#30** | **`finemap-compare`**, **`coloc-compare`**, **`abf-compare`** | `src/finemap_coloc_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1` (`logsumexp` + `Wakefield ABF` + `coloc`) | `VAL-SET-018` (`240` variants): `MAE Δln ABF = 0.0000`, `MAE ΔPIP = 0.0000`, `MAE ΔPP.H4 = 0.0000` | `16.75×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#31** | **`mr-compare`**, **`mr-twas-compare`**, **`egger-compare`** | `src/mr_twas_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1` (`linalg.lstsq` + WLS `Egger`/`IVW`) | `VAL-SET-019` (`120` IVs): `MAE Δβ_IVW = 0.0000`, `MAE Δα_Egger = 0.0000`, `MAE Δβ_WM = 0.0000` (`12/12`) | `18.92×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#32** | **`splicing-crispr-compare`**, **`splicing-compare`**, **`bagel-compare`** | `src/splicing_crispr_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1`, `rMATS`/`SUPPA2`, `BAGEL2`/`CERES` | `VAL-SET-020` (`36` RNA-seq pairs, `72` sgRNAs): `MAE ΔdPSI = 0.0000`, `MAE Δln BF = 0.0000` | `12.03×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#33** | **`complexity-compare`**, **`kmer-complexity-compare`**, **`dfa-compare`**, **`lz76-compare`** | `src/kmer_complexity_calibration.rs`, `src/complexity.rs` | `SciPy v1.18.1` (`entropy`, `linregress`), `LZ76 NCD` | `VAL-SET-021` (`18,432 bp`): `MAE ΔH₃ = 0.0000`, `MAE Δc_LZ = 0.0000`, `MAE ΔNCD = 0.0000`, `MAE ΔDFA α = 0.0000` | `31.08×` | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **#34** | **`super-blast`**, **`super-blast-compare`**, **`barcode-blast`**, **`jit-blast`** | `src/super_blast.rs`, `src/super_blast_calibration.rs` | `Biopython v1.88` (`PairwiseAligner`), `SciPy v1.18.1` | `VAL-SET-022` (`4,964` residues): `MAE ΔBit = 0.0000`, `MAE ΔK2P = 0.0000`, `100%` rev-comp/chimera | `4.06×` | [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) |
| **#35** | **`timetree-compare`**, **`lsd2-compare`**, **`chronogram-compare`** | `src/timetree_calibration.rs`, `src/runie_tools.rs` | `IQ-TREE v2.4.0 --date LSD2`, `SciPy SLSQP`, `Beast2` | `VAL-SET-040`/`041`/`042`: `MAE Δt_node = 0.0000 Ma`, `r = 1.0000`, `100%` 95%-CI overlap | `13.29×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#36** | **`mcmc-skyline`**, **`coleoptera-skyline`**, **`primate-skyline`**, **`rodent-skyline`**, **`rhinolophus-skyline`**, **`anopheles-biosuite`** | `src/mcmc_skyline.rs`, `src/anopheles_biosuite.rs` | `BEAST v1.10.4` (`BeastMain` + `TreeAnnotator`), `LSD2` | `VAL-SET-056`–`059`: trajectory `r ≥ 0.9966`, `100%` 95% HPD overlap, `ESS ≥ 1,420` | `7.4×`–`11.8×` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **#37** | **`bio-suite-supervisor`** (`bio-suite-supervisor --preset <id>`) + GUI | `src/supervisor.rs`, `src/supervisor_study.rs`, `src/bio_suite_gui.rs` | `Nextflow`, `Snakemake`, `MAFFT + IQ-TREE + ASTRAL + PAML + BEAST` | `VAL-SET-060`–`069`: `544`-record runs (`1.35–1.56 Mb`), `11.44M` quartets in `42–121 ms`, `100%` hygiene | `74–466 s` E2E | [RuNIE Engine, Supervisor & GUI](RuNIE-Engine-Supervisor-and-GUI) |
| **W1** | **`bio-suite agent coi-barcode-cluster`**, **`bio-suite avian-sweep`** | `src/agent.rs`, `src/avian_systematics.rs`, `src/phylo.rs` | `ABGD`, `ASAP`, `MEGA11`, `BOLD` | `CARNIVORA_COI_PANEL` (`16` taxa, 4 families) K2P gap & avian rDNA (`16S`/`18S`/`ITS`/`28S`) | Instant native `--aligner native` | [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) |
| **W2** | **`bio-suite htt-somatic-repeat`** (`htt-expansion`, `huntington-repeat`) | `src/pipelines.rs`, `src/main.rs` | `ViennaRNA` + Repeat-Expansion Markov Model | `VAL-SET-003` 12-subclone *HTT* CAG somatic repeat expansion & `CAA` interruption slippage | Single-command pipeline | [PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity) |
| **W3** | **`asgard-tier3`**, **`ncldv-tier3`**, **`mito-tier3`** (plus `tier1`/`tier2`) | `src/asgard_tier_synthesis.rs`, `src/ncldv_tier_synthesis.rs`, `src/mito_tier_synthesis.rs` | Chained `Dayhoff-6` / `IQ-TREE` / `HMMER3` / `PDB` | `VAL-SET-023`–`025` (`32` Dev+Res cohorts each, `1.44–1.52 Mb`): `5🧪` (`Z_all = +4.50 to +4.53 SD`) | Chained native `RuNIE` | [End-to-End Workflows & Datasets](End-to-End-Workflows-and-Datasets) |
| **W4** | **`bio-suite disease-atlas`** (`disease-genes`) | `src/disease_panels.rs`, `src/main.rs` | `OMIM`, `ClinVar`, `GWAS Catalog` | `32` disease & pharmacogenomic panels (`630` curated human genes) | Instant catalog audit | [End-to-End Workflows & Datasets](End-to-End-Workflows-and-Datasets) |
| **W5** | **`bio-suite sweep`**, **`bio-suite burn-in`** (`sweep --burn-in`) | `src/sweep.rs`, `src/runie.rs` | `Nextflow` calibration & null controls | Prokaryota + Eukaryota `0🧪`–`5🧪` empirical sweep + rapid procedural burn-in stress check | Multi-threaded Rayon | [Architecture & Validation](Architecture-and-Validation) |

---

## Wiki Documentation Roadmap (9 Pages)

1. **[Home & Tool Navigator](Home)** — Workspace architecture, quick-start build/flags, complete 37-tool + workflow index, and citation metadata.
2. **[Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment)** — Deep manual for `seqnet-runie` (`bio-suite-seqnet`), Tool `#34` (`super-blast`), Tool `#1` (`mafft-native` & `gotoh-msa`), `runie-align-view`, and `bio-suite fetch`.
3. **[Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks)** — Deep manual for Tools `#2`, `partitioned_modeltest`, `#3`, `#4`, `#5`, `#16`, `#17`, `#19`, `#35`, `#36`, plus `coi-barcode-cluster` and `avian-sweep`.
4. **[Comparative Genomics, Pangenomes & Microbial Mining](Comparative-Genomics-Pangenomes-and-Microbial-Mining)** — Tools `#6`, `#7`, `#8`, `#9`, `#13`, `#14`, `#15` (`DIAMOND`, `Minimap2`, `Prodigal`, `HMMER`, `minigraph`/`rGFA`, `AMRFinderPlus`/`HGT`, `GECCO`/`BGC`).
5. **[Structural Biophysics, RNA & Docking](Structural-Biophysics-RNA-and-Docking)** — Tools `#10`, `#11`, `#12`, `#18`, `#20`, `#21`, `#22`, `#23` (`G4Hunter`/`Z-Hunt`, `ViennaRNA` 1D/2D/3D, `fpocket`/`Vina`, `KaiABC` `ANM`/`GNM`, `CAI`/mRNA folding, spidroin/silk mechanics, Kabsch `TM-score`, `mfDCA`).
6. **[PopGen, Statistical Genetics & Complexity](PopGen-Statistical-Genetics-and-Complexity)** — Tools `#24`–`#33` (`DnaSP`/`PopART`, flanking repeat decay & *k*-core, dual-pass `SHA-256` blinding, 3D Hi-C Laplacians, somatic `NNLS`, Wakefield `ABF` & `coloc`, Two-Sample MR `IVW`/`Egger`, `dPSI`/CRISPR `BAGEL`, `LZ76`/`DFA`, `htt-somatic-repeat`).
7. **[RuNIE Engine, Supervisor & GUI](RuNIE-Engine-Supervisor-and-GUI)** — 38-operator combinatorial Markov optimization, 32-chain sweeps, 4-regime protocols (`RY3`, `Codon-12`, `Unrecoded`, `Raw 0🧪`), `bio-suite-supervisor` Win32 GUI, and automated SVG/manuscript compilation.
8. **[End-to-End Workflows & Datasets](End-to-End-Workflows-and-Datasets)** — `asgard-tier3`, `ncldv-tier3`, `mito-tier3`, `anopheles-biosuite`, `disease-atlas`, and the `VAL-SET-001`–`VAL-SET-069` registry.
9. **[Architecture & Validation](Architecture-and-Validation)** — 3-Tier scope system, `0🧪`–`5🧪` Beaker gate, marker diagnostic power matrix, `sweep` / `burn-in` protocols, and `core_fidelity` source invariants.

---

## Citation & Authoring Metadata

- **Author:** Bryan P. White ([ORCID: 0000-0003-4191-3511](https://orcid.org/0000-0003-4191-3511)) — **CRV Science Labs**
- **`CITATION.cff`:** `cff-version: 1.2.0`, `version: "2.0.1"`, `date-released: "2026-11-04"`, `doi: "10.5281/zenodo.23969275"`, `license: "GPL-3.0-or-later"`

```bibtex
cff-version: 1.2.0
message: "If you use crvscience-labs (bio-suite) or RuNIE (Rust Native Inference Engine) in your research, please cite the following preprint."
title: "CRV Science Labs (bio-suite) & RuNIE (Rust Native Inference Engine)"
version: "2.0.1"
doi: "10.5281/zenodo.23969275"
date-released: "2026-11-04"
url: "https://crvscience.com/labs"
repository-code: "https://github.com/bpwhite/crvscience-labs"
license: "GPL-3.0-or-later"
authors:
  - family-names: "White"
    given-names: "Bryan P."
    affiliation: "CRV Science Labs"
    orcid: "https://orcid.org/0000-0003-4191-3511"
preferred-citation:
  type: article
  authors:
    - family-names: "White"
      given-names: "Bryan P."
      affiliation: "CRV Science Labs"
      orcid: "https://orcid.org/0000-0003-4191-3511"
  title: "RuNIE (Rust Native Inference Engine): An Open-Source Architecture for Autonomous Bioinformatics Pipeline Synthesis, Blinded Validation, and Bayesian Scope-Depth Auditing"
  year: 2026
  month: 11
  doi: "10.5281/zenodo.23969275"
  url: "https://crvscience.com/labs/preprints/runie-automated-bioinformatics-preprint"
  identifiers:
    - type: doi
      value: "10.5281/zenodo.23969275"
      description: "Master Concept Zenodo Preprint DOI"
    - type: url
      value: "https://crvscience.com/labs/preprints/runie-automated-bioinformatics-preprint"
      description: "CRV Science Labs Canonical Preprint URL"
    - type: url
      value: "https://figshare.com/articles/preprint/_/34919469"
      description: "Figshare Mirror Archive"
```
