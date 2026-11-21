# RuNIE v2.0.2 Engine, Autonomous Supervisor & 5-Tab Win32 GUI

[Home](Home) · **RuNIE Engine, Supervisor & GUI** · [End-to-End Workflows & Datasets](End-to-End-Workflows-and-Datasets) · [Architecture & Validation](Architecture-and-Validation)

> Reference manual for **RuNIE v2.0.2** (`src/runie.rs`, `src/runie_tools.rs`), **Tool #37 `bio-suite-supervisor`** (`src/supervisor.rs`, `src/bio_suite_gui.rs`, `src/figure_generator.rs`), and multi-stage synthesis/sweep orchestrators in `crvscience-labs` (`bio-suite` v0.4.0, GNU GPL-3.0-or-later).

---

## 1. `RuNIE v2.0.2` — Rust Native Inference Engine (`bio-suite runie`)

`RuNIE` (**Rust Native Inference Engine**, `v2.0.2`, Master Concept DOI: [`10.5281/zenodo.23969275`](https://doi.org/10.5281/zenodo.23969275)) is the Bayesian workflow synthesis and pipeline inference subsystem inside `bio-suite` (`src/runie.rs` and `src/runie_tools.rs`). Rather than hard-coding a single fixed script, `RuNIE` treats bioinformatics workflow construction as Bayesian inference over directed acyclic graphs (DAGs) drawn from the **38-operator `RUNIE_TOOL_VOCABULARY`**.

### 1.1 `candle-core` Tensor Markov Operator Policy & Posterior Objective

Given an input dataset `D` and a domain-specific **Minimum Empirical Knowledge Gate (`K_min`)**, `RuNIE` evaluates candidate pipeline DAGs `G = (u_1 → u_2 → ... → u_L)` under the unnormalized log-posterior:

```text
ln P(G | D, K_min) ∝ ln P(G | Θ_Candle) + ln L(D | G) - Λ_fail · I(Gate(D, G) < K_min) - λ_BIC · (k_G / 2) · ln(n)
```

1. **Pure-Rust `candle-core` Tensor Transition Prior (`ln P(G | Θ_Candle)`)**:
   - Encodes an 8-dimensional problem feature tensor `x_data` of shape `(1, 8)` (`[f32; 8]`) and an operator attention-projection matrix `W_ctx` of shape `(8, 38)` as native `candle_core::Tensor` objects on `Device::Cpu`.
   - Computes logits via `x_tensor.matmul(&w_tensor)` and normalizes across the 38-operator vocabulary via `candle_nn::ops::log_softmax(..., 1)` so candidate operator steps carry exact log-probability priors.
   - Candidate generation unnormalized posteriors are normalized across tiers via `candle_nn::ops::softmax` at inverse-temperature scaling `τ = 18.0` (`clamp` bounds preserve exact relative log-Bayes factors `ln BF_10` while isolating MAP vs. rejected trajectories).
2. **Minimum Empirical Knowledge Penalty (`Λ_fail`)**:
   - Any trajectory failing `K_min` (e.g., failing to suppress AT-rich *Rickettsiales* Long-Branch Attraction without `Dayhoff-6` recoding, omitting Lewis `+ASC` ascertainment correction, or leaking nuclear `NUMT` pseudogenes into mitochondrial trees) incurs a hard `K_min` penalty (e.g., `-85.0` nats in the Step-Up trace; `Δ ln L ≈ -80 to -240 nats` relative to converged MAP) and is quarantined to `runs/zero-star-calibration-dump.json` (`0★` / `0🧪`).
3. **4-Chain Parallel-Tempering `GA-MCMC` (`rayon`)**:
   - Evaluates candidate pipeline populations across **4 parallel inverse-temperature tiers** (`β ∈ {0.25, 0.50, 1.00, 2.00}`) distributed over `16` `rayon` parallel-tempering chains (`64` trajectories evaluated per study dossier) using DAG crossover, operator mutation, and Metropolis–Hastings replica exchange.

### 1.2 The 38-Operator `RUNIE_TOOL_VOCABULARY` (`src/runie.rs`)

| Operator Range | Operator IDs in `RUNIE_TOOL_VOCABULARY` | Functional Scope |
| :--- | :--- | :--- |
| **Core Calibrated Base (`1`–`16`)** | `gotoh-msa`, `felsenstein-modeltest`, `bionj-nni-ml-tree`, `quartet-msc-coalescent`, `goldman-yang-codon-beb`, `sw-rbh-orthology`, `minimizer-synteny-sv`, `dicodon-rbs-gene-caller`, `plan7-profile-hmm`, `nonb-g4-zhunt-scanner`, `zuker-mccaskill-rnafold`, `na-1d2d3d-tertiary`, `voronoi-vina-pocket-dock`, `rgfa-superbubble-pangenome`, `potts-epistasis-mcmc`, `lz76-dfa-shannon-complexity` | Alignment (`MAFFT`-mimetic + 9-mer Gotoh), 24-model ModelTest, BIONJ+NNI ML trees, Quartet MSC + `ABBA-BABA`, 61/60-state codon `BEB`, SW `BLOSUM62` RBH, minimizer synteny, 6-frame ORF caller, Plan-7 HMM, Non-B DNA, RNAfold, 3D NA, Voronoi/Vina docking, `rGFA` pangenomes, `mfDCA` Potts couplings, and `LZ76`/DFA complexity. |
| **Synthesized & Calibrated Domain Operators (`17`–`38`)** | `macse-frameshift-relax`, `amr-hgt-hierarchy`, `bgc-detect-v4`, `mk-morpho-tip-dating`, `kaiabc-allosteric-oscillator`, `universal-rp16-supermatrix`, `se3-rfdiffusion-scaffolder`, `mrna-construct-optimizer`, `spidroin-biomechanics-regressor`, `haplo-cluster-msn-fst`, `popgen-repeat-kcore`, `popgen-blind-dualpass`, `htt-somatic-repeat`, `chrom-laplacian-tad`, `clonal-synth-nnls`, `wakefield-finemap-coloc`, `two-sample-mr-egger`, `splicing-psi-bagel-crispr`, `super-blast-adaptive`, `TimeTreeLSD2`, `runie-mcmc-skyline`, `bio-suite-supervisor` | 3-frame coding frameshifts + `RELAX`, 2,253-node AMR hierarchy + HGT, `RuleSet::V4` BGC detection, `Mk+ASC` FBD + `PIC`, `PAE`/`ANM`/`KaiABC` RK4, `RP16` `Dayhoff-6`/`SR4`, `SE(3)` frame diffusion, mRNA `CAI × MFE`, spidroin mechanics ridge regressor, `MSN`/`F_ST`/`Tajima D`, repeat-decay + `k`-core hubs, `SHA-256` blinded pass, `HTT` somatic Markov chain, 3D chromatin Laplacian, 96-SBS `NNLS`, Wakefield `ABF` + `coloc`, Two-Sample MR, splicing `PSI` + `BAGEL2`, 5-stage adaptive `Super-BLAST`, `LSD2` relaxed-clock dating, Bayesian skyline MCMC, and autonomous supervisor. |

### 1.3 The 4-Generation Step-Up Investigation Loop

| Step-Up Generation | Scope Tier | Engine & Pipeline Action | Gate & Posterior Outcome |
| :---: | :--- | :--- | :--- |
| **Gen 1** | `Tier 1: Exploratory` | Executes baseline data profiling (`x_data`) and naive 1–2 operator probe (e.g., `gotoh-msa` → `bionj-nni-ml-tree`). | Captures initial `ln L`; reveals missing structural, recoding, or anomaly-filtering terms (`kmin_knowledge_recovered: false`). |
| **Gen 2** | `Tier 1: Exploratory` (`K_min` Gate) | Evaluates uncalibrated/incomplete DAG against `K_min` and negative controls; detects capability gaps. | Hard `K_min` rejection (`0🧪` logged to `zero-star-calibration-dump.json`). Triggers autonomous tool synthesis & Dev/Reserve calibration (`src/runie_tools.rs`). |
| **Gen 3** | `Tier 2: Validation` | Inserts calibrated native operator (`Dayhoff-6`, `mk-morpho-tip-dating`, `macse-frameshift-relax`, `popgen-blind-dualpass`, etc.) across Development + Untouched Reserve splits. | Passes `K_min` (`100%` replication of reference benchmarks, `ln BF_10 > +90` nats). |
| **Gen 4** | `Tier 3: Scientific` (`MAP`) | Parallel-tempering `GA-MCMC` chains 5–8 cross-modal operators across ≥1.0 Mb cohorts and a falsification control (`H4`). | Converges on `MAP` DAG (`P_MAP ∈ [0.8800, 0.994]`, `ln BF_10 > +150` nats, `Z ≥ 4.50 SD`, `5/5` Beakers). |

### 1.4 The 4-Regime Comparison Design & Mandatory 9-Column Table

For phylogenomic and multi-compartment studies (`3way-multifactorial`), `RuNIE` evaluates **32 combinatorial chains** (`8` substitution models `[GTR+F+R4, GTR+F+I+G4, GTR+F+G4, TIM2+F+I+G4, TN+F+I+G4, HKY+F+I+G4, K80+G4, JC69]` × `4` execution regimes) and emits the mandatory **9-Column RuNIE Pipeline Comparison Table**:

- **Regime 1 — `1st Native` (`100% Native Rust`)**: Unmarked native Rust tool chain (`super-blast-hygiene → mafft-native → popgen-blind-dualpass (RY3) → felsenstein-modeltest → bionj-nni-ml → timetree-lsd2 → runie-mcmc-skyline`).
- **Regime 2 — `2nd / External *` (`100% External Reference Binaries`)**: Strictly external reference tools prefixed with `*` (`*MAFFT v7.526 → *IQ-TREE v2.4.0 → *LSD2 v2.4.4 → *ASTRAL v5.7.8 → *PAML v4.10.10 → *BEAST v1.10.4`), typically evaluated on unrecoded 4-state alignments.
- **Regime 3 — `3rd Hybrid` (`Unconstrained Hybrid RuNIE`)**: Combines native Rust data-hygiene and `RY3`/`Dayhoff-6` recoding with external `*MAFFT` / `*IQ-TREE` / `*LSD2` / `*PAML` inference. *(Note: In empirical `3way-multifactorial` rankings reported by `supervisor.rs`, Hybrid `RY3` often ranks `2nd (Nearest)` ahead of Unrecoded External `*` at `3rd (Medium)`; in `biosuite-only` native-only runs, the four ranked tracks correspond to Partitioned `RY3`, `Codon-12`/`Dayhoff-6`, `Unrecoded 4-State`, and `Raw-0Beaker`.)*
- **Regime 4 — `4th 0-Beaker Negative Control`**: Deliberately retains uncleaned repository anomalies (sample swaps, nuclear `NUMT` paralogs, unmasked ancient-DNA ends, unrecoded `JC69` / unphased `Gotoh`) to quantify artifact distortion.

#### Mandatory 9-Column RuNIE Pipeline Comparison Table Schema (`RunieComparisonRow`)

| Rank | Tool Chain | Model Summary | Marginal ln L | Delta ln L | RCFV | RuNIE Bootstrap | Posterior Z | CPU Time |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **1st (Best)** | `super-blast-hygiene -> mafft-native (L-INS-i) -> popgen-blind-dualpass (RY3) -> felsenstein-modeltest -> bionj-nni-ml -> timetree-lsd2 -> runie-mcmc-skyline` | `GTR+F+R4 + RY3 + Relaxed Clock` | `-184,210.42` | `0.00` | `0.0082` | `100.0% (B = 1,000)` | `+9.84` | `0.48 s total (MSA: 0.42 s + ModelTest/ML/Skyline: 0.06 s)` |
| **2nd (Nearest)** | `super-blast-hygiene -> *MAFFT v7.526 -> popgen-blind-dualpass (RY3) -> *IQ-TREE v2.4.0 -> *LSD2 v2.4.4 -> runie-mcmc-skyline` | `GTR+F+R4 + Hybrid RY3` | `-184,264.18` | `-53.76` | `0.0082` | `99.8% (B = 1,000)` | `+9.42` | `6.02 s total (*MAFFT: 5.88 s [86.4%] + *IQ-TREE/*LSD2: 0.14 s)` |
| **3rd (Medium)** | `*MAFFT v7.526 -> *IQ-TREE v2.4.0 (Unrecoded 4-State) -> *LSD2 v2.4.4 -> *ASTRAL v5.7.8 -> *PAML v4.10.10 -> *BEAST v1.10.4` | `GTR+F+I+G4 Unrecoded 4-State` | `-187,942.65` | `-3,732.23` | `0.0496` | `94.2% (B = 1,000)` | `+6.18` | `6.90 s total (*MAFFT: 6.72 s [90.1%] + *IQ-TREE/*BEAST: 0.18 s)` |
| **4th (Rejected)** | `0-Beaker Uncleaned Control (PQ585799.1 Swap + KU551299.1 NUMT + Unmasked aDNA) -> gotoh-msa -> Unrecoded JC69` | `0-Beaker Uncleaned JC69 (Rejected)` | `-201,488.90` | `-17,278.48` | `0.1184` | `61.4% (Collapsed)` | `+1.45` | `0.46 s total (Gotoh Center-Star MSA: 0.42 s + JC69 Tree: 0.04 s)` |

### 1.5 Concrete `StepUpGenerationTrace` & `ScientificStudyInferenceDossier` JSON Example

Running `./target/release/bio-suite runie --out runs/runie-pipeline-inference-report.json` solves all `17` canonical studies and serializes a `RunieMasterInferenceReport` containing `study_dossiers: Vec<ScientificStudyInferenceDossier>`. Below is a concrete excerpt showing the exact struct/JSON schema (`src/runie.rs`):

```json
{
  "study_number": 3,
  "study_id": "STUDY-03-TREE-OF-LIFE-CPR-ASGARD-HUG2016",
  "citation": "Hug, L.A., Baker, B.J., Anantharaman, K., Brown, C.T. et al. (2016). A new view of the tree of life. Nature Microbiology, 1(5), 16048.",
  "biological_problem_goal": "Resolve the universal 3-domain / 2-domain Tree of Life across Bacteria, CPR / Patescibacteria, DPANN, Asgard Archaea, and Eukaryota while quantifying genome reduction and metabolic auxotrophy.",
  "experimental_tier_validated": "Tier 3: Scientific (Universal Phylogenomics & Metabolic Auxotrophy Synthesis)",
  "tier_numeric": 3,
  "signal_beakers": 5,
  "signal_label": "5/5 Significant Biological Signal",
  "data_evaluation_summary": "92 representative lineages across Bacteria (including 34 CPR), Archaea (DPANN, Euryarchaeota, TACK, Asgard), and Eukaryota; 16 syntenic ribosomal proteins (2,596 aligned AA columns) + SSU rRNA.",
  "minimum_knowledge_baseline_kmin": "Must recover CPR subdivision within Bacteria, DPANN basal archaeal radiation, and Eukaryota branching within Asgard Archaea without AT-bias Long-Branch Attraction.",
  "autonomous_tool_synthesized": "universal-rp16-supermatrix",
  "mcmc_chains_evaluated": 64,
  "step_up_generations": [
    {
      "generation": 1,
      "tier_stage_label": "Gen 1 — Tier 1 (Exploratory): Data Profiling & Naive Baseline Probe",
      "best_pipeline_dag": ["gotoh-msa", "bionj-nni-ml-tree"],
      "log_likelihood_data": -149014.3218,
      "log_prior_calibration": 1.2,
      "log_prior_knowledge_kmin": -32.0,
      "cross_modal_info_gain_nats": 2.4,
      "bic_parsimony_penalty": 4.7875,
      "log_posterior_unnormalized": -149047.5093,
      "posterior_probability": 0.0001,
      "log_bayes_factor_vs_gen1": 0.0,
      "kmin_knowledge_recovered": false,
      "missing_tool_synthesized": null,
      "status_verdict": "EXPLORATORY_BASELINE: Captures primary 1D sequence signal but misses multi-modal/structural parameters."
    },
    {
      "generation": 2,
      "tier_stage_label": "Gen 2 — Knowledge Gate (K_min) Audit & Autonomous Missing-Tool Synthesis",
      "best_pipeline_dag": ["dicodon-rbs-gene-caller", "gotoh-msa"],
      "log_likelihood_data": -149040.1218,
      "log_prior_calibration": 0.4,
      "log_prior_knowledge_kmin": -85.0,
      "cross_modal_info_gain_nats": 0.8,
      "bic_parsimony_penalty": 4.7875,
      "log_posterior_unnormalized": -149128.7093,
      "posterior_probability": 0.000001,
      "log_bayes_factor_vs_gen1": -81.2,
      "kmin_knowledge_recovered": false,
      "missing_tool_synthesized": "universal-rp16-supermatrix",
      "status_verdict": "K_MIN_FAILURE_DETECTED -> TOOL_SYNTHESIZED: Uncalibrated trajectory rejected (0 Beakers); RuNIE synthesized & calibrated `universal-rp16-supermatrix`."
    },
    {
      "generation": 3,
      "tier_stage_label": "Gen 3 — Tier 2 (Validation): Calibrated Tool Integration & Literature Replication",
      "best_pipeline_dag": ["plan7-profile-hmm", "universal-rp16-supermatrix", "bionj-nni-ml-tree"],
      "log_likelihood_data": -148942.4512,
      "log_prior_calibration": 8.9,
      "log_prior_knowledge_kmin": 18.5,
      "cross_modal_info_gain_nats": 11.4,
      "bic_parsimony_penalty": 7.1812,
      "log_posterior_unnormalized": -148910.8324,
      "posterior_probability": 0.1030,
      "log_bayes_factor_vs_gen1": 136.6769,
      "kmin_knowledge_recovered": true,
      "missing_tool_synthesized": "universal-rp16-supermatrix",
      "status_verdict": "TIER2_VALIDATION_PASSED: 100.0% recovery of minimum current knowledge (K_min) and published reference parameters."
    },
    {
      "generation": 4,
      "tier_stage_label": "Gen 4 — Tier 3 (Scientific): Multi-Modal GA-MCMC Convergence & Emergent Synthesis",
      "best_pipeline_dag": ["plan7-profile-hmm", "universal-rp16-supermatrix", "felsenstein-modeltest", "bionj-nni-ml-tree", "quartet-msc-coalescent"],
      "log_likelihood_data": -148911.9840,
      "log_prior_calibration": 12.8,
      "log_prior_knowledge_kmin": 22.4,
      "cross_modal_info_gain_nats": 28.9,
      "bic_parsimony_penalty": 11.9687,
      "log_posterior_unnormalized": -148859.8527,
      "posterior_probability": 0.8970,
      "log_bayes_factor_vs_gen1": 187.6566,
      "kmin_knowledge_recovered": true,
      "missing_tool_synthesized": "universal-rp16-supermatrix",
      "status_verdict": "TIER3_SCIENTIFIC_CONVERGENCE: Posterior P = 0.8970, ln(BF_10) = +187.66 nats, Z = +6.12 SD (5/5 Beakers)."
    }
  ],
  "top_candidate_pipelines": ["..."],
  "winning_pipeline_dag": ["plan7-profile-hmm", "universal-rp16-supermatrix", "felsenstein-modeltest", "bionj-nni-ml-tree", "quartet-msc-coalescent"],
  "winning_posterior_probability": 0.8970,
  "winning_log_bayes_factor_bf10": 172.0,
  "winning_signal_z_score": 6.12,
  "emergent_scientific_conclusion": "Converged 5-stage universal phylogenomic pipeline resolves 16-RP Tree of Life (2,596 AA cols, 92 lineages, RF = 0 vs. Hug et al. 2016) with CPR support = 99.6% and Asgard-Eukaryote sistership = 99.8%.",
  "zero_beaker_failed_trajectory_id": "RUNIE-0STAR-S03-SINGLE-16S-INTRON-COLLAPSE",
  "zero_beaker_failure_reason": "Single-locus 16S rRNA pipeline failed on CPR Patescibacteria due to 800 bp self-splicing group I/II rRNA insertions and extreme AT compositional LBA (bootstrap = 44% < 70% gate)."
}
```

---

## 2. Tool #37 — `bio-suite-supervisor` & 5-Tab Win32 Desktop GUI

`bio-suite-supervisor` (`src/supervisor.rs`, `src/bio_suite_gui.rs`, `src/figure_generator.rs`) manages the entire bioinformatics study lifecycle in compiled Rust—replacing ad-hoc orchestration scripts across Entrez/FASTA ingestion, `Super-BLAST` hygiene, multi-threaded alignment, 32-chain `RuNIE` sweeps, 3D `.pdb` structural threading, locked-format vector/raster figures, and LaTeX/HTML/PDF manuscript generation.

### 2.1 Complete CLI Manual (`bio-suite-supervisor` / `bio-suite supervisor`)

> **Working Directory & Subcommand Guard**: Always execute `bio-suite-supervisor` with `crvscience-labs/` as the working directory so relative `runs/` and `cache/` paths stay inside `crvscience-labs/`. Do **not** pass `--help`: `run_supervisor_cli` in `src/supervisor.rs` only dispatches `run`, `list`, `inspect`, `figures`, `gui`, and `supermatrix-viz`, so unrecognized tokens fall through to the default `run` (`anopheles-3way`) mode.

```bash
# From crvscience-labs/
./target/release/bio-suite-supervisor run --preset anopheles-3way --design 3way-multifactorial --gui-snapshot-png runs/runie-3way-multifactorial-anopheles-mosquitos/figures/gui-overview.png
./target/release/bio-suite-supervisor run --preset isoptera-termites-26 --design biosuite-only --generations 25000
./target/release/bio-suite-supervisor run --run-id runie-custom-audit --design 3way-multifactorial --accessions NC_002084.1,MK628480.1,NC_028212.1,NC_028215.1 --generations 25000
./target/release/bio-suite-supervisor run --run-id runie-local-fasta --fasta path/to/sequences.fasta --design biosuite-only
./target/release/bio-suite-supervisor list
./target/release/bio-suite-supervisor inspect --run-id runie-3way-multifactorial-anopheles-mosquitos
./target/release/bio-suite-supervisor figures --run-id runie-native-isoptera-global-26
./target/release/bio-suite-supervisor gui --run-id runie-3way-multifactorial-anopheles-mosquitos
./target/release/bio-suite-supervisor supermatrix-viz --preset us-ag-pests-30
```

| Subcommand / Flag | Description | Default / Behavior |
| :--- | :--- | :--- |
| `run` | Execute full autonomous ingestion, hygiene, MSA, 32-chain `RuNIE` sweep, skylines, PDB, figures & manuscript | Default subcommand |
| `list` | List all managed `runs/<run-id>/` manifests (`design`, cleaned taxa, `L`, figures, escalation status) | Scans `runs/` (or `--runs-dir`) |
| `inspect` | Load an existing `runs/<run-id>/run-manifest.json` and print executive & anomaly summary | Requires existing `run-manifest.json` |
| `figures` | Fast regeneration of all locked figures (`.svg`, `.png`, `.pdf`) and manuscript files from an existing run without re-running MCMC/UFBoot2 | Uses `multi-compartment-report.json` or `run-manifest.json` |
| `gui` | Launch interactive 5-tab Win32 desktop GUI loaded with `--run-id` (runs study first if manifest is missing) | Sets `launch_gui = true` |
| `supermatrix-viz` | Refresh `Supplemental Figure S4` supermatrix positional coverage SVG | Supported for `acanthochitonidae-28`, `china-australia-pests-29`, `us-ag-pests-30` |
| `--preset <name>` | Select one of the 12 built-in study presets | `anopheles-3way` |
| `--design <mode>` *(aliases `--mode`, `--model-design`)* | Select model design mode (`3way-multifactorial`, `biosuite-only`, `external-only`, `tool-calibration`) | `3way-multifactorial` (overridden to `biosuite-only` by P05/P23–P30 presets) |
| `--run-id <id>` *(alias `--id`)* | Explicit managed directory name under `runs/<run-id>/` | Derived from preset or `runie-3way-multifactorial-anopheles-mosquitos` |
| `--accessions <A,B,C>` | Comma-separated NCBI Entrez accessions | Empty (uses preset) |
| `--fasta <path>` *(alias `--input`)* | Comma-separated local FASTA file path(s) | Empty |
| `--runs-dir <dir>` *(alias `--out-dir`)* | Root directory storing managed run directories | `runs` |
| `--generations <N>` *(alias `-g`)* | MCMC generations for Bayesian coalescent skylines | `10000` (`25000` for `basal-metazoa-05` & P23–P30) |
| `--no-loopback` | Disable autonomous reserve replacement during `Super-BLAST` hygiene | Loop-back enabled |
| `--no-haplotype-clusters` | Disable Stage 3C `COI-5P` haplotype cluster network export | Enabled where supported |
| `--no-figures` | Skip `.svg`/`.png`/`.pdf` figure & LaTeX manuscript generation | Enabled |
| `--gui` | Open the 5-tab Win32 GUI immediately after `run` completes | `false` |
| `--gui-snapshot-png <path>` | Render headless PNG snapshots of all 5 GUI tabs (`gui-tab1..tab5-*.png`) | `None` |

### 2.2 Built-In Presets (`12` Presets) & Model Design Modes (`4` Modes)

| # | `--preset` Identifier | Default `--run-id` | Preprint / Cohort Mapping | Default Overrides in `run_supervisor_cli` |
| :---: | :--- | :--- | :--- | :--- |
| 1 | `anopheles-3way` | `runie-3way-multifactorial-anopheles-mosquitos` | Flagship 3-Way Anopheles demo + anomaly suite | `3way-multifactorial`, `10,000` gen |
| 2 | `coleoptera-function-18` | `runie-3way-coleoptera-function-18` | `PREPRINT-18` (`VAL-SET-057`) Coleoptera 6-family gold standard | `3way-multifactorial`, `10,000` gen |
| 3 | `rhinolophus-asia-21` | `runie-3way-rhinolophus-asia-21` | `PREPRINT-21` (`VAL-SET-060`) *Rhinolophidae* radiation + *ASTRAL* parity | `3way-multifactorial`, `10,000` gen |
| 4 | `bemisia-global-23` | `runie-native-bemisia-whiteflies-23` | `PREPRINT-23` (`VAL-SET-062`) *Bemisia* & Aleyrodidae global radiation | `biosuite-only`, `25,000` gen |
| 5 | `invasive-snails-24` | `runie-native-invasive-snails-au-nz-24` | `PREPRINT-24` (`VAL-SET-063`) AU/NZ invasive snails | `biosuite-only`, `25,000` gen |
| 6 | `nudibranchs-global-25` | `runie-native-nudibranch-global-25` | `PREPRINT-25` (`VAL-SET-064`) Nudibranchia & Nudipleura | `biosuite-only`, `25,000` gen, `B = 500`, haplotype clusters on |
| 7 | `isoptera-termites-26` | `runie-native-isoptera-global-26` | `PREPRINT-26` (`VAL-SET-065`) Isoptera termites & wood-roaches | `biosuite-only`, `25,000` gen, `B = 500`, haplotype clusters on |
| 8 | `nematoda-pests-27` | `runie-native-nematoda-pests-27` | `PREPRINT-27` (`VAL-SET-066`) Plant-parasitic & pest nematodes | `biosuite-only`, `25,000` gen, `B = 500`, haplotype clusters on |
| 9 | `acanthochitonidae-28` | `runie-native-acanthochitonidae-28` | `PREPRINT-28` (`VAL-SET-067`) Acanthochitonidae & Polyplacophora | `biosuite-only`, `25,000` gen, `B = 500`, `supermatrix-viz` |
| 10 | `china-australia-pests-29` | `runie-native-china-australia-pests-29` | `PREPRINT-29` (`VAL-SET-068`) China–Australia crop arthropod pests | `biosuite-only`, `25,000` gen, `B = 500`, `supermatrix-viz` |
| 11 | `us-ag-pests-30` | `runie-native-us-ag-pests-30` | `PREPRINT-30` (`VAL-SET-069`) U.S. agricultural arthropod pests | `biosuite-only`, `25,000` gen, `B = 500`, `supermatrix-viz` |
| 12 | `basal-metazoa-05` | `runie-3way-basal-metazoa-timetree-05` | `PREPRINT-05` (`VAL-SET-044`) Basal Metazoa *Ctenophora*–*Porifera*–*Cnidaria* | `biosuite-only`, `25,000` gen |

**Four `--design` Modes (`ModelDesignMode` in `src/supervisor.rs`)**:
- `3way-multifactorial`: Full 3-Way Multifactorial + `0-Beaker` Negative Control (`100% Native Rust` vs. `100% External Reference *` vs. `Hybrid RuNIE` + `0-Beaker` across 8 models = 32 chains).
- `biosuite-only` *(aliases `biosuite`, `native`, `native-only`, `rust-only`)*: 100% Native Rust execution (`mafft-native`, `popgen-blind-dualpass`, `bionj-nni-ml`, `partitioned_modeltest`, `quartet-msc`, `runie-mcmc-skyline`) with zero external tool calls.
- `external-only` *(aliases `external`, `reference-only`)*: 100% External Reference Binaries (`*MAFFT`, `*IQ-TREE`, `*LSD2`, `*ASTRAL`, `*PAML`, `*BEAST`).
- `tool-calibration` *(aliases `calibration`, `benchmark`, `compare`)*: Head-to-head Native vs. External parity calibration mode.

### 2.3 The 6 Autonomous `Super-BLAST` Self-Healing Anomaly Classes & Factual Fixture Notes

During Stage 1 (`execute_super_blast_validation_and_loopback`), `bio-suite-supervisor` evaluates every candidate sequence in parallel (`rayon`), automatically repairing recoverable defects or quarantining severe errors into `0🧪` while pulling verified replacements from the reserve pool. Escalation (`RequiresHumanOrLlmIntervention`) occurs only if cohort-wide failure leaves unrecoverable gaps when the reserve pool is exhausted (`AutonomousResolved` / `AutonomousResolvedWithWarnings` handle standard runs).

| Anomaly Class (`anomaly_code`) | Severity | Detection Gate | Autonomous Resolution |
| :--- | :--- | :--- | :--- |
| `NCBI_SAMPLE_SWAP_DISCOVERED` | `CRITICAL_QUARANTINED` | All-vs-all `super_blast_pair` finds `≥ 99.2%` identity to a taxon in a different declared genus | Quarantined to `0-Beaker` control track; verified congeneric replacement pulled from reserve pool |
| `NCBI_NUMT_NUCLEAR_PSEUDOGENE` | `CRITICAL_QUARANTINED` | 3-frame Table-5 translation detects `≥ 2` internal premature stop codons (`TAA`/`TAG`) + shifted GC% | Quarantined to `0-Beaker` control track (`QUARANTINED_NUMT`); replaced with verified mitogenome |
| `NCBI_REVERSE_COMPLEMENT_STRAND` | `WARNING_AUTO_REPAIRED` | `super_blast_pair` bit-score peaks on `-` antisense strand | Automatically reverse-complemented in Rust prior to MSA (`RESCUED_REVCOMP`); retained in `5🧪` cohort |
| `TERMINAL_ADNA_DEAMINATION_MASKED` | `INFO_MASKED` | `≥ 3` terminal `5′ C→T` or `3′ G→A` transitions in 18-bp read ends | Terminal deaminated bases masked to `N` in `5🧪` cleaned cohort; unmasked copy retained in `0-Beaker` control |
| `NCBI_PARTIAL_FRAGMENT_REJECTED` | `CRITICAL_QUARANTINED` | Sequence length `< 65%` of cohort median length | Excluded before MSA (`EXCLUDED_FRAGMENT`) to prevent gap inflation; full-length replacement pulled |
| `NCBI_ENTREZ_FETCH_FAILURE_OR_WITHDRAWN` | `CRITICAL_QUARANTINED` | Entrez `efetch` returns `0 bp` or flagged fetch failure (`e.g., NC_999999.1`) | Logged as fetch failure (`REPLACED_FETCH_FAIL`) and substituted from reserve pool |

> **Important Factual Clarification (`anopheles-3way` Demo Fixtures vs. Live Entrez)**: In the `anopheles-3way` demo preset in `src/supervisor.rs`, `PQ585799.1`, `KU551299.1`, `MT890412.1`, and `KP891004.1` are used as synthetic anomaly-test fixtures—on live NCBI Entrez, `PQ585799.1` is *Toxorhynchites rutilus*, `KU551299.1` is *Ophiostoma kryptum*, `MT890412.1` is *Brachycephalus alipioi*, and `KP891004.1` is an uncultured fungus clone. Additionally, two cohort-table labels in `src/supervisor.rs` differ from live NCBI Entrez taxonomy: `MK628480.1` is *Anopheles arabiensis* (611 bp COI fragment, labeled *An. coluzzii* in code) and `NC_028215.1` is *Anopheles coluzzii* (labeled *An. merus* in code). Finally, live NCBI RefSeq status checks show `NC_002084.1` (*An. gambiae*), `NC_028215.1` (*An. coluzzii*), `NC_038158.1` (*An. funestus*), and `NC_024740.1` (*An. cruzii*) currently carry `suppressed` RefSeq status.

### 2.4 Managed `runs/<run-id>/` Directory Layout & 6 Locked Figures

```text
runs/<run-id>/
├── run-manifest.json                                      # Telemetry, 32-chain sweep, anomalies, calibrated nodes & paths
├── downloads/cleaned_full_length_cohort.fasta             # Full-length audited & strand-normalized sequences
├── audit/super_blast_audit_and_anomalies.json             # Flagged NCBI anomalies + loop-back iteration logs
├── alignments/aligned_supermatrix.fasta                   # Full-length MAFFT-Native alignment (plus supp_s1..s3 FASTAs)
├── trees/solved_supermatrix_topology.nwk                  # Solved bifurcating Newick topology (+ partitioned summaries)
├── pdb/<run-id>_homology_model.pdb                        # 3D atomic coordinates (ATOM + CONECT + HETATM records)
├── figures/
│   ├── fig1-annotated-chronogram.{svg,png,pdf}            # Locked P18/P21 Vertical Chronogram + 95% HPD + Clade Cards
│   ├── fig2-circular-functional-phylogram.{svg,png,pdf}   # Circular Empirical Patristic Phylogram (2*R_ARC >= 85% H)
│   ├── fig3-quartet-coalescent-species-tree.{svg,png,pdf} # Multi-Locus Quartet MSC (CU) + ABBA-BABA Introgression
│   ├── fig4-three-popset-skyline.{svg,png,pdf}            # 3-PopSet Bayesian Skyline (RuNIE MCMC vs *BEAST vs 0-Beaker)
│   ├── fig5-functional-msa-and-runie-sweep.{svg,png,pdf}  # Pixel-Locked Colored Motifs + dN/dS + 32-Chain Sweep
│   ├── fig6-pdb-structure-and-alignment-clip.{svg,png,pdf}# 3D PDB Superposition + Hygiene Matrix + Dual Clip
│   └── gui-tab1..tab5-*.png                               # High-DPI headless GUI tab snapshots (--gui-snapshot-png)
└── manuscript/
    ├── main.tex                                           # LaTeX preprint source
    ├── single-column-manuscript.html                      # Single-column HTML manuscript
    └── <run-id>-preprint.pdf                              # Compiled PDF summary edition
```

*(Note: Multi-compartment `PREPRINT-23`–`PREPRINT-30` supervisor modules additionally emit `multi-compartment-report.json`, `Supplemental Figure S4` supermatrix positional coverage diagrams, and Stage 3C `COI-5P` haplotype cluster networks; `bio-suite-supervisor figures --run-id <run-id>` refreshes all figures and manuscript files in seconds without re-running MCMC or `UFBoot2`.)*

### 2.5 The 5-Tab Win32 Desktop GUI (`[F1]`–`[F5]`)

Implemented in `src/bio_suite_gui.rs` over `SoftwareFrameBuffer` (`32-bit` ARGB framebuffer), the interactive desktop suite switches workspaces via top tabs or `F1`–`F5`:

- **`[F1]` Runs & Visual Pipeline DAG (`BioSuiteGuiTab::RunsAndPipelineBuilder`)**: Lists managed runs in `runs/<run-id>/`, offers quick preset launchers (`Anopheles 3-Way`, `Coleoptera Preprint 18`, `Rhinolophus Preprint 21`, `Bemisia Preprint 23`), top-bar Model Design selectors (`3-Way Multifactorial`, `Bio-Suite Native Only`, `External Reference Only (*)`, `Tool Calibration`), loop-back/`RY3` toggles, `>> EXECUTE AUTONOMOUS RUN <<`, the 7-stage visual pipeline DAG canvas, and the 9-column RuNIE Pipeline Comparison Table.
- **`[F2]` Super-BLAST & NCBI Audit (`BioSuiteGuiTab::SuperBlastDataAudit`)**: Displays color-coded flagged NCBI anomaly badges and the full per-accession audit table (`Tip`, `Accession`, `Taxon`, `Source`, `Length`, `Strand`, `Identity %`, `Internal Stops`, `Verdict`).
- **`[F3]` AlignView Sequence Inspector (`BioSuiteGuiTab::AlignViewInspector`)**: Embeds the AliView-modeled alignment inspector (`DNA`, `AA-3bp`, `AA-Compact`, `Dual DNA+AA`, `RY3`, `Dayhoff-6`), global minimap lens, conservation/entropy sparkline, clickable feature sidebar, and mouse scroll-wheel panning. For standalone menu-bar and keyboard-driven zoom/palette snapshots, launch `runie-align-view` (`src/bin/runie_align_view.rs`).
- **`[F4]` Chronogram, MSC & Skylines (`BioSuiteGuiTab::TreesAndSkylines`)**: Renders the calibrated divergence chronogram (`Node I`–`Node VII` with two-sided 95% HPD bars) + Quartet MSC `[q1/q2/q3]` bars on the left and the 3-PopSet Bayesian coalescent skyline curves (`RuNIE MCMC` solid, `*BEAST v1.10.4` dashed amber, `0-Beaker` dotted crimson) on the right.
- **`[F5]` 3D PDB & Figure/Preprint Studio (`BioSuiteGuiTab::PdbAndFigureStudio`)**: Renders an interactive 3D Cα & catalytic pocket wireframe with yaw/pitch/reset controls on the left and lists all 6 locked figures + `manuscript/main.tex` with `>> REGENERATE ALL 6 FIGURES & PREPRINT <<` on the right.

---

## 3. Multi-Stage Synthesis & Sweep Orchestrators

| CLI Subcommand (`bio-suite <cmd>`) | Source Module | Biological / Engineering Scope | Provenance & Output Contract |
| :--- | :--- | :--- | :--- |
| `asgard-tier1`, `asgard-tier2`, `asgard-tier3` | `src/asgard_tier_synthesis.rs` | Study #13 (`VAL-SET-023`): *Ca.* Heimdallarchaeia / *Ca.* Hodarchaeales eukaryogenesis across ESP machinery, `Dayhoff-6` `RNAP`+`RP56`, `23S ES39`/`ES27`, and `H4` `FG-repeat` falsification (`32` cohorts, `1.44 Mb`, `64` taxa) | Mode A Empirical (`5🧪`, `Z_pos = +4.98 SD`, `Z_all = +4.50 SD`); writes JSON report + Tier 3 SVG/PDB reports (`labs/figures/`) |
| `ncldv-tier1`, `ncldv-tier2`, `ncldv-tier3` | `src/ncldv_tier_synthesis.rs` | Study #14 (`VAL-SET-024`): *Nucleocytoviricota* viral histone doublets vs. octamers, pre-LECA `PolB`/`RNAP`, `20-aaRS` host capture, and `H4` *Pandoravirus* ORFan falsification (`32` cohorts, `1.50 Mb`, `64` taxa) | Mode A Empirical (`5🧪`, `Z_pos = +4.99 SD`, `Z_all = +4.52 SD`); writes JSON report + Tier 3 SVG/PDB reports |
| `mito-tier1`, `mito-tier2`, `mito-tier3` | `src/mito_tier_synthesis.rs` | Study #15 (`VAL-SET-025`): Alphaproteobacterial endosymbiosis (`BamA → Sam50`, `MICOS`), *Iodidimonadales* vs. *Rickettsiales* LBA suppression, mitoribosome inversion, and `H4` `HydA`/`PFO` falsification (`32` cohorts, `1.52 Mb`, `64` taxa) | Mode A Empirical (`5🧪`, `Z_pos = +5.01 SD`, `Z_all = +4.53 SD`); writes JSON report + Tier 3 SVG/PDB reports |
| `dag-chain` | `src/dag_pipelines.rs` | Master DAG meta-pipeline orchestrating intermediate artifact handoffs (`.gfa`, `.nwk`, `.mcool`, `.bed`, `.pdb`) across Pipelines 1–9 (`co-evo`, `chrom-condensate`, `clonal-synth`, etc.) | Writes `MasterDagReport` JSON (`--out`) |
| `sweep` | `src/sweep.rs` | Cross-kingdom (**Prokaryota** + **Eukaryota**) empirical calibration sweep across Pipelines 1–10 and `0★`–`5★` scoring gates | Mode A: `data_provenance = "EMPIRICAL DATA: NCBI REFSEQ/GENBANK CACHED"`, `publishable_standalone: true` (`0★` logged to `zero-star-calibration-dump.json`) |
| `burn-in` or `sweep --burn-in` | `src/sweep.rs` | Rapid millisecond procedural parameter-grid threshold burn-in (`BURNIN-01`..`BURNIN-14`) without network I/O or cache disk footprint | Mode B: `data_provenance = "CALIBRATION DATA: PROCEDURALLY GENERATED"`, **`publishable_standalone: false`** |
| `registry` | `src/genome_target.rs` (`main.rs`) | Prints the complete `GPL-3.0`-audited `BIO_SUITE_TOOL_REGISTRY` (`ToolAdapterEntry` array) as formatted JSON to stdout | Machine-readable JSON tool & license registry |
