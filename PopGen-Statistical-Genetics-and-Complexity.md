# Population Genetics, Statistical Genetics & Sequence Complexity

[← Back to Home](Home) • [Architecture & Validation](Architecture-and-Validation) • **`bio-suite` v0.4.0 (`GNU GPL-3.0`)**

> Comprehensive reference for CRV Science Labs native Rust engines covering haplotype diversity & network topology (**Tools `#24`–`#27`**), somatic 96-channel clonal signatures & DepMap synthetic lethality (**Tool `#29`**), log-space Wakefield fine-mapping & Giambartolomei colocalization (**Tool `#30`**), two-sample Mendelian randomization (**Tool `#31`**), alternative splicing & BAGEL2/CERES CRISPR essentiality (**Tool `#32`**), multi-order Shannon / LZ76 / fractal DFA complexity (**Tool `#33`**), and the 32-panel human target & *APOE* pleiotropy catalog (**`disease-atlas`** / **`apoe-sweep`**).

---

## Quick Navigation & Calibrated Benchmark Summary

| Tool # | CLI Command(s) & `RuNIE` Operator | Rust Module(s) | Calibrated Counterpart(s) | Validation Dataset & Headline Concordance | Speedup |
| :---: | :--- | :--- | :--- | :--- | :---: |
| **#24** | `popgen-compare`, `haplo-cluster` (`haplo-cluster-msn-fst`) | `src/popgen_calibration.rs`, `src/haplotype.rs` | `SciPy v1.18.1` (`minimum_spanning_tree`), `DnaSP v6`, `PopART` | `VAL-SET-013` (`12` cohorts): `0.0000` MAE (`π`, `D`, `F_ST`), `100.0%` MST & regime match (`r = 1.0000`) | `7.90×` |
| **#25** | `popgen-tier2-validate`, `popgen-tier2-deep-sweep` (`popgen-repeat-kcore`) | `src/popgen_calibration.rs`, `src/haplotype.rs` | `SciPy v1.18.1` (`linregress` + `csgraph`), `ViennaRNA v2.7.2` | `VAL-SET-014`/`015`: `0.0000` MAE (`W₁/W₃`, `C_B`), `100.0%` *k*-core & MST match; `4🧪` posterior depth sweep | `26.5×` |
| **#26** | `popgen-tier2-blind-validate` / `popgen-blind-validate` (`popgen-blind-dualpass`) | `src/popgen_calibration.rs` | Blinded `Pass 1` vs. Unblinded `Pass 2` Audit | `VAL-SET-013`–`015`: `100.0%` clean concordance (`D_ctx = 0.00 SD`), `100.0%` context anomaly recall (`0.0%` FP) | — |
| **#27** | `popgen-tier3-synthesis`, `htt-somatic-repeat` | `src/popgen_calibration.rs`, `src/htt_repeat_expansion.rs`, `src/graphical_reports.rs` | Tier 3 `RuNIE` DAG + Two-Phase *HTT* Markov Chain | `28` cohorts / `1.08 Mb` (`H1`–`H3` accepted `4–5🧪`, `H4` falsified `1🧪`); *HTT* onset `r = 0.9994` (`37.76×` cliff JSD) | — |
| **#29** | `clonal-compare`, `clonal-synth` (`clonal-synth-nnls`) | `src/clonal_synth_calibration.rs`, `src/dag_pipelines.rs` | `SciPy v1.18.1` (`entropy`, `jensenshannon`, `nnls`, `ttest_ind`) | `VAL-SET-017` (`12` cohorts, `12,930` cells, `133,890` SNVs): `0.0000` MAE across `H_96`, `JSD`, `NNLS`, `ΔChronos`, `t` | `15.71×` |
| **#30** | `finemap-compare` (`wakefield-finemap-coloc`) | `src/finemap_coloc_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1` (`logsumexp`) + `coloc.abf` | `VAL-SET-018` (`12` cohorts, `240` variants): `0.0000` MAE (`ln ABF`, `PIP`, `H_CS`, `PP.H3`, `PP.H4`), `100.0%` `CS_95` | `16.75×` |
| **#31** | `mr-compare`, `mr-twas-compare` (`two-sample-mr-egger`) | `src/mr_twas_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1` (`linalg.lstsq` WLS) | `VAL-SET-019` (`12` cohorts, `120` instruments): `0.0000` MAE (`IVW`, `Q`, `MR-Egger`, `Weighted Median`), `100.0%` match | `18.92×` |
| **#32** | `splicing-crispr-compare` (`splicing-psi-bagel-crispr`) | `src/splicing_crispr_calibration.rs`, `src/genome_target.rs` | `SciPy v1.18.1` (`norm.logpdf`, `rel_entr`, `expit`), `rMATS`/`BAGEL2` | `VAL-SET-020` (`12` cohorts, `36` RNA-seq pairs, `72` sgRNAs): `0.0000` MAE (`ΔΨ`, `Z`, `JSD_iso`, `ln BF`, `PP_ess`) | `12.03×` |
| **#33** | `complexity-compare`, `agent chr1-unbiased-scan` (`lz76-dfa-shannon-complexity`) | `src/kmer_complexity_calibration.rs`, `src/complexity.rs`, `src/agent.rs` | `SciPy v1.18.1` (`entropy`, `linregress`), `LZ76 NCD` | `VAL-SET-021` (`12` cohorts, `18,432 bp`): `0.0000` MAE (`H₃`, `H₆`, `c_LZ`, `NCD`, `DFA α`, `H`), `100.0%` match | `31.08×` |
| **Atlas** | `disease-atlas`, `apoe-sweep` | `src/disease_panels.rs` | `OMIM` / `ClinVar` / `GWAS` Curated Panels & `0★`–`5★` Sweep | `32` clinical panels (`630` unique genes, `224` pleiotropic) + `chr19q13` *APOE–TOMM40* `10`-run tiered sweep | — |

---

## 1. Tool `#24` — Haplotype Diversity, Differentiation & Minimum Spanning Networks

### CLI Invocation, Aliases & Modules
- **Primary Commands**:
  - `bio-suite popgen-compare [--out runs/popgen-haplo-scipy-calibration.json]`
  - `bio-suite haplo-cluster [--out runs/haplo-cluster-report.json]`
- **Aliases**: `haplo-compare`, `msn-compare`, `fst-compare` (all dispatch to `run_popgen_scipy_benchmark`).
- **`RuNIE` Operator**: `haplo-cluster-msn-fst`
- **Rust Modules**: `src/popgen_calibration.rs`, `src/haplotype.rs` (with `COI-5P` Folmer overlap export/gating in `src/supermatrix_audit_util.rs`).
- **Calibrated Counterparts**: `SciPy v1.18.1` (`scipy.sparse.csgraph.minimum_spanning_tree`) + `NumPy v2.5.4`, `DnaSP v6`, `PopART`.

### Mathematical Formulation & Algorithmic Stages
1. **Haplotype Collapsing & Diversity (`N` aligned sequences of length `L`, `h` unique haplotypes)**:
   - Identical aligned sequences are collapsed into buckets `H01..H_h`, ordered by descending count `n_i` and accession tie-breaker, with frequencies `p_i = n_i / N`.
   - **Nei’s Haplotype Diversity**: `H_d = [N / (N − 1)] × (1 − ∑_{i=1}^h p_i²)`.
   - **Haplotype Shannon Entropy**: `H_hap = −∑_{i=1}^h p_i × log₂(p_i)` bits.
   - **Nucleotide Diversity (`π`)**: `π = k̂ / L`, where mean pairwise nucleotide differences are `k̂ = [∑_{i<j} n_i × n_j × d_ij] / [N(N − 1) / 2]` and `d_ij` counts exact `ACGT` Hamming mismatches.
   - **Watterson’s `θ_W` (per site)**: `θ_W = S / (a₁ × L)`, with segregating sites `S` and harmonic number `a₁ = ∑_{m=1}^{N−1} (1 / m)`.
2. **Tajima’s `D` Neutrality Test (Tajima 1989)**:
   - Using `a₂ = ∑_{m=1}^{N−1} (1 / m²)`, `b₁ = (N + 1) / [3(N − 1)]`, `b₂ = 2(N² + N + 3) / [9N(N − 1)]`, `c₁ = b₁ − 1/a₁`, `c₂ = b₂ − (N + 2)/(a₁ N) + a₂/a₁²`, `e₁ = c₁/a₁`, `e₂ = c₂/(a₁² + a₂)`:
   - `D = (k̂ − S / a₁) / √(e₁ × S + e₂ × S × (S − 1))`.
3. **Hudson, Slatkin & Maddison (1992) Subpopulation Differentiation (`F_ST`)**:
   - Across deme groups indexed by `rec.family`, compute mean within-deme pairwise divergence `π_within` and mean between-deme pairwise divergence `π_between`:
   - `F_ST = clamp((π_between − π_within) / π_between, 0, 1)`.
4. **Minimum Spanning Network (`MSN`), TCS Reticulation & Adaptive Rendering**:
   - Builds an exact Prim MST (matching Kruskal Union-Find / `scipy.sparse.csgraph.minimum_spanning_tree` total mutational steps) over `step_matrix[u][v]`, tagging edges as `intra-cluster-msn` vs. `inter-cluster-bridge` (flagging `crosses_species_boundary`), then adds non-tree TCS parsimony reticulation loops (`≤ 2` SNPs within cluster).
   - **Adaptive Visualization Threshold (`ASCII_DETAILED_HAPLOTYPE_LIMIT = 30`)**: `h ≤ 30` renders the detailed ASCII cluster viewpoint and dot-identity polymorphic site table; `h > 30` switches to coarse-grained super-cluster heatmaps (`░▒▓█`), Graphviz DOT, and vector SVG.
5. **`COI-5P` Folmer Core Windowing Guardrail**:
   - In `export_coi5p_haplotype_pair()` (`src/supermatrix_audit_util.rs`), candidate sequences must retain `≥ 360 bp` clean `ACGT` and pass `Super-BLAST` `COI-5P` core overlap (`query_coverage_pct ≥ 55.0%` or `bit_score ≥ 95.0`). Interior codon-column trimming (`≥ 97%` valid bases, fallback `≥ 90%`) prevents uneven primer lengths (`510–658 bp`) from inducing artificial `2%` gap drops.

### Benchmark Performance (`VAL-SET-013-POPGEN-HAPLO-MSN-12COHORT`)
- **Cohorts**: `12` (`6` Development + `6` Untouched Reserve) spanning mitochondrial `COX1` splits, balancing selection, viral sweeps, and monomorphic controls.
- **Accuracy**: `|Δπ| = 0.0000` (Dev & Reserve), `|ΔTajima D| = 0.0000` (Dev & Reserve, `r = 1.0000`), `|ΔF_ST| = 0.0000` (Dev & Reserve, `r = 1.0000`), `100.0%` (`12/12`) MST total-step match, `100.0%` (`12/12`) evolutionary regime concordance.
- **Runtime**: `16.53 ms` native Rust vs. `130.58 ms` SciPy v1.18.1 (**`7.90×` speedup**).

### Sample Input & Output Snippets

**Input FASTA Subset (`VAL-SET-013` `DEV-01`: *Ursus maritimus* / *U. arctos* `COX1`)**:
```fasta
>NC_003427.1_iso01|Ursus arctos|Eurasia-Beringia|COX1
ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC
>NC_003428.1_iso01|Ursus maritimus|Arctic-Basin|COX1
ATGCGTTCGATCGATCGATCGATCGATCGATCGTTCGATCGATCGATCGATCGATCGATC
```

**ASCII Cluster Viewpoint (`bio-suite haplo-cluster` — `Ursus` 24-Specimen Panel)**:
```text
========================================================================================
HAPLOTYPE CLUSTER VIEWPOINT: Ursus Holarctic, Arctic & ABC-Islands Peripatric Introgression Panel
N = 24 seqs | h = 10 haplotypes | S = 65 SNPs | Hd = 0.8913 | pi = 0.0288 | Tajima's D = -0.0278
========================================================================================
╔══ CLUSTER-01 : Ursus arctos (Eurasia-Beringia) [n = 11 samples | 4 haplotypes | max radius = 2 SNPs] ══╗
║  ★ HUB (H01)  ██████            n=6  ( 25.0%)  Taxon: Ursus arctos [NC_003427.1_iso01]
║    ╠═─(● 1 step)─► (H03) ▓▓         n=2  ( 8.3%) | Ursus arctos | SNPs: [A108G]
║    ╠═─(● 1 step)─► (H04) ▓▓         n=2  ( 8.3%) | Ursus arctos | SNPs: [C42T]
║    ╚═─(●● 2 steps)─► (H09) ▓          n=1  ( 4.2%) | Ursus arctos | SNPs: [C42T, A195T]
╚══════════════════════════════════════════════════════════════════════════════════════╝
        │
        ▼  INTER-CLUSTER MSN BRIDGE: H01 <═══[ 10 Mutational Steps ]═══> H02
```

**Calibration JSON (`runs/popgen-haplo-scipy-calibration.json`)**:
```json
{
  "cohort_id": "DEV-01",
  "biological_system": "Ursus maritimus / U. arctos Mitogenome Clade Split",
  "sample_size_n": 24, "unique_haplotypes_h": 3, "segregating_sites_s": 8,
  "native_hd": 0.5942, "native_pi": 0.0635, "native_watterson_theta": 0.0357,
  "native_tajimas_d": 2.5, "native_hudson_fst": 0.9789,
  "native_mst_total_steps": 8, "scipy_mst_total_steps": 8,
  "predicted_regime": "ALLOPATRIC_SUBDIVISION", "gate_pass": true
}
```

### Usage Cases & Failure / Negative-Control Regimes
- **Wahlund Refugial Admixture vs. Balancing Selection**: Guardrail `REJECT-2026-035-POPGEN-GEN1-MISSING-FST-WAHLUND-CONFOUNDER` prevents positive Tajima’s `D > +1.75` from misclassifying population structure as balancing selection:
  - **Allopatric Subdivision / Wahlund Effect**: `D > +1.75` **and** `F_ST ≥ 0.40` (e.g., `DEV-01` *Ursus* `D = +2.5000`, `F_ST = 0.9789`).
  - **Within-Deme Balancing Selection**: `D > +1.75` **and** `F_ST < 0.40` (e.g., `DEV-02` *HBB* `rs334` HbA/HbS `D = +3.0426`, `F_ST = 0.0000`).
  - **Star-Like Expansion / Selective Sweep**: `D < −1.50` (e.g., `DEV-03` SARS-CoV-2 Spike `D = −2.2981`, `F_ST = 0.0000`).
- **Monomorphic Null Controls**: `DEV-06` / `RES-06` (`S = 0`) cleanly return `D = 0.0000`, `F_ST = 0.0000`, `MST = 0`.

---

## 2. Tool `#25` — Repeat-Proximal Decay & k-Core Connector Hubs

### CLI Invocation, Aliases & Modules
- **Commands**:
  - `bio-suite popgen-tier2-validate [--out runs/popgen-tier2-plos-validation.json]` (aliases: `haplomap-tier2`, `popgen-plos-validate`)
  - `bio-suite popgen-tier2-deep-sweep [--out runs/popgen-tier2-deep-calibration-sweep.json]` (aliases: `haplomap-deep-sweep`, `tier2-bayesian-sweep`)
- **`RuNIE` Operator**: `popgen-repeat-kcore`
- **Rust Modules**: `src/popgen_calibration.rs`, `src/haplotype.rs` (`compute_haplotype_kcore_and_betweenness`)
- **Calibrated Counterparts**: `SciPy v1.18.1` (`linregress` + `csgraph`), `ViennaRNA v2.7.2` (benchmarking McDonald et al. 2011 *PLoS Biol* `10.1371/journal.pbio.1000622` and Hagmann et al. 2008 *PLoS Biol* `10.1371/journal.pbio.0060159`).

### Mathematical Formulation & Algorithmic Stages
1. **McDonald 5-Window Repeat-Flanking Substitution Decay**:
   - Nucleotide diversity `π(W_m)` is computed in 5 distance windows flanking a tandem repeat tract (`W₁: 1–50 bp`, `W₂: 51–100 bp`, `W₃: 101–200 bp`, `W₄: 201–350 bp`, `W₅: 351–500 bp`; or proximal `W₁` vs. distal `W₃` on `60 bp` core alignments).
   - **Enrichment Ratio**: `E_prox = π(W₁) / π(W₅)` (benchmark core uses `π(W₁) / π(W₃)`).
   - **Pol-ζ Error-Prone Processivity Decay Law**: `π(d) ≈ π_bg + Δπ₀ × exp(−d / λ)`, with fitted exponential decay length `λ ≈ 116–119 bp` (`116.4–119.2 bp` in long-repeat yeast loci).
2. **Hagmann Iterative `k`-Core Peeling & Brandes Betweenness Centrality**:
   - **Iterative `k`-Core Decomposition** (Batagelj–Zaveršnik `O(V + E)`): recursively peels vertices with degree `deg(v) ≤ k`, assigning shell index `k_core(v)` and recovering maximal structural core `k_max`.
   - **Normalized Brandes Betweenness Centrality**: across all shortest-path counts `σ_st` and shortest paths passing through node `v` (`σ_st(v)`):
     `C_B(v) = [∑_{s ≠ v ≠ t} (σ_st(v) / σ_st)] / [(V − 1)(V − 2) / 2]` (undirected pair normalization).
   - **Kruskal MST Backbone**: Union-Find sorts edges by `(weight, u, v)` to extract minimum backbone weight.
3. **Bayesian Prior-to-Posterior Signal Depth Calibration**:
   - Prior target `4–5🧪` (`Z ≥ 4.50 SD` required for `5🧪`) is empirically updated across spatial windows (`1–500 bp`) and repeat lengths (`n = 3..10`), mapping exact biological attenuation boundaries rather than cherry-picking peak windows.

### Benchmark Performance (`VAL-SET-014` & `VAL-SET-015`)
- **Tier-2 PLoS Literature Validation (`popgen-tier2-validate`, `12` cohorts: `6` Dev + `6` Reserve)**:
  - McDonald `π` MAE (`Dev` & `Reserve`): `0.0000`; Repeat-proximal enrichment = **`4.74×`** vs. non-repeat indel null = **`1.00×`**.
  - Hagmann `C_B` MAE (`Dev` & `Reserve`): `0.0000`; `k`-core exact match = **`100.0%`**; Kruskal MST match = **`100.0%`**; overall gate pass = **`100.0%`** (`7.31 ms` native; **`26.5×`** benchmark matrix speedup vs. SciPy).
- **Deep Bayesian Beaker Adjustment (`popgen-tier2-deep-sweep` / Discovery `#72`)**:
  - The matrix-registered `18`-cohort `684 kb` (`#72`) and `src/popgen_calibration.rs` `24`-cohort `312,000 bp` (`12` Dev + `12` Reserve) sweeps chain `repeat-motif-compare → popgen-compare → dca-compare → haplo-cluster`.
  - Focal long repeats (`n ≥ 8`) and maximal `k = 6` structural cores achieve `5🧪` (`Z = +4.62` to `+4.94 SD`, focal mean `Z = +4.38 SD`), while attenuation boundaries reduce composite signal to **`Z = +3.59 SD` → `4/5 Beakers` (`4🧪` posterior)**.

### Sample Input & Output Snippet

**Input Windowed Diversity Profile & Adjacency Edge List (`DEEP-DEV-01`)**:
```json
{
  "cohort_id": "DEEP-DEV-01",
  "locus": "NC_001137.3:116000-132000 (S. paradoxus URA3-CAN1, repeat n=9)",
  "pi_windows": { "W1_1_50": 0.0482, "W2_51_100": 0.0314, "W3_101_200": 0.0186, "W4_201_350": 0.0112, "W5_351_500": 0.0094 },
  "network_edges": [[0, 1, 1], [0, 2, 1], [1, 2, 2], [0, 3, 2], [3, 4, 1]]
}
```

**Output Telemetry (`runs/popgen-tier2-deep-calibration-sweep.json`)**:
```json
{
  "cohort_id": "DEEP-DEV-01",
  "w1_to_w5_enrichment_ratio": 5.1277,
  "exponential_decay_constant_bp": 116.4,
  "mfdca_mean_coupling_w1": 0.018,
  "kcore_shell_kmax": 6,
  "connector_hub_cb": 0.2842,
  "empirical_null_z_score": 4.86,
  "prior_target_beakers": 5,
  "earned_posterior_beakers": 5
}
```

### Practical Usage & Attenuation / Control Boundaries
- **Three Biological Attenuation Boundaries Exposed**:
  1. **Pol-ζ Processivity Horizon (`W₅ > 350 bp`)**: Beyond `λ ≈ 118 bp`, flanking diversity drops to baseline (`W₁/W₅ = 1.11×`, `Z = +1.10–1.12 SD`, `1🧪`).
  2. **Proto-Repeat Slippage Floor (`n ≤ 3`)**: Short `n = 3` repeats rarely stall Pol δ/ε (`W₁/W₅ = 1.83–1.87×`, `Z = +2.18–2.24 SD`, `2🧪`).
  3. **Recombination / Gene-Conversion Erosion**: Subtelomeric recombination moderates intermediate `n = 4` tracts (`W₁/W₅ = 2.91–2.98×`, `Z = +3.18–3.24 SD`, `3🧪`).
- **Negative Controls (`0🧪`)**: Non-repeat indel controls (`W₁/W₅ = 1.00–1.02×`, `Z = +0.18 SD`) and acyclic stepping-stone / binary tree networks (`k_max = 1`, `Z = +0.14 SD`).

---

## 3. Tool `#26` — Dual-Pass Blinded SHA-256 Auditing

### CLI Invocation, Aliases & Module
- **Command**: `bio-suite popgen-tier2-blind-validate [--out runs/popgen-tier2-blind-vs-context.json]` (registered as `popgen-blind-validate` in the benchmark matrix).
- **Aliases**: `haplomap-blind-validate`, `tier2-blind-validate`
- **`RuNIE` Operator**: `popgen-blind-dualpass`
- **Rust Module**: `src/popgen_calibration.rs` (`run_popgen_tier2_blind_vs_context_validation`)

### Dual-Pass Blinding Protocol & Discordance Metric
1. **`Pass 1` (Blinded De-Identified Tensor Inference)**:
   - Strips species, locus, accession, genotype, and deme tags behind opaque tokens (`SHA256:...`).
   - Computes 7 raw sequence/graph tensors: 2nd-codon Shannon entropy (`H_pos2`), selection ratio (`d_N/d_S = ω`), 4-mer divergence (`D_KL`), hairpin stability (`ΔG_slip`), flanking enrichment (`π_W1/π_W5`), unsupervised MST latent differentiation (`F_ST,latent`), and `k_max`.
   - Extrapolates biotype, evolutionary regime, and `Z_blind` without touching metadata.
2. **`Pass 2` (Metadata Unblinding & `D_ctx` Audit)**:
   - Unblinds repository annotations (`repository_assigned_biotype`, `context_labeled_fst`, `Z_ctx`) and computes context discordance:
   - `D_ctx = |Z_blind − Z_ctx|` (SD) and `|ΔF_ST| = |F_ST,latent − F_ST,labeled|`.
   - **Anomaly Gate**: Flags `context_anomaly_flagged = true` whenever `biotype_concordant == false`, `|ΔZ| ≥ 1.50 SD`, or `|ΔF_ST| ≥ 0.30`.

### Benchmark Concordance & Context-Anomaly Telemetry
- **Source Suite (`src/popgen_calibration.rs`, `20` cohorts: `10` Dev + `10` Reserve, `16` clean + `4` anomalies)** & **Matrix Registry (`#73`, `16` cohorts / `520 kb`: `8` clean + `6/6` anomalies)**:
  - **Blinded Clean Concordance**: **`100.0%`** biotype/regime accuracy with **`D_ctx = 0.00 SD`** (`mean |ΔZ| = 0.0000`, `mean |ΔF_ST| = 0.0000`) on clean cohorts (`8/8` clean in `#73`, `16/16` clean in `popgen-tier2-blind-vs-context.json`).
  - **Anomaly Detection Recall**: **`100.0%`** (`6/6` at **`D_ctx = 2.60–5.76 SD`** in the `#73` matrix audit; `4/4` in `popgen-tier2-blind-vs-context.json`), with **`0.0%` false positives** (`Z_composite = +3.67 SD`, `4🧪`).

### Sample Blinded Token Input & Audit Output Snippet

**Blinded Pass-1 Token Payload (`BLIND-DEV-09-ANOMALY`)**:
```json
{
  "cohort_id": "BLIND-DEV-09-ANOMALY",
  "blind_sha256_token": "SHA256:e419a702c5d3",
  "blind_runie_chain": "gotoh-msa -> codon-entropy -> paml-branch -> popgen-compare",
  "raw_tensors": { "h_pos2_bits": 0.418, "omega": 0.884, "tetranuc_dkl": 0.054, "latent_fst": 0.784 }
}
```

**Unblinded Pass-2 Discordance Output (`runs/popgen-tier2-blind-vs-context.json`)**:
```json
{
  "cohort_id": "BLIND-DEV-09-ANOMALY",
  "blind_inferred_biotype": "NUCLEAR_NUMT_PSEUDOGENE_PARALOG",
  "repository_assigned_locus": "Claimed Mitochondrial COX1 Sister Species",
  "blind_z_score": 1.18,
  "context_naive_z_score": 4.22,
  "abs_delta_z_blind_vs_context": 3.04,
  "context_anomaly_flagged": true,
  "anomaly_class": "ANOMALY_CAUGHT: Nuclear NUMT Mislabelled as COX1 Sister Species"
}
```

### Anomaly Classes Caught & Failure Guards
| Anomaly Class | Blinded Tensor Signature | Unblinded Trap Caught | `D_ctx` / Distortion Caught |
| :--- | :--- | :--- | :--- |
| **Cryptic `NUMT` Paralog** | Elevated 2nd-codon entropy (`H_pos2 = 0.418 bits`), relaxed `ω = 0.884` | Nuclear pseudogene labelled as mitochondrial `COX1` | `D_ctx = 3.04 SD` (`1.18` vs. `4.22 SD`) |
| **Sample Swap (`rev3Δ` Null)** | `W₁/W₅ ≈ 1.0×` despite `(AT)_12` repeat | Pol-ζ null sample mislabelled as wild-type `Repeat+/Indel+` | `ΔZ = 4.42 SD` |
| **Scrambled Subpopulation Tags** | Unsupervised MST spectral cut recovers 2 basins | Claimed panmictic *Salmo salar* `ND1` (`F_ST = 0.042`) | Latent `F_ST = 0.762` (`ΔF_ST = 0.720`) |
| **Exogenous `HGT` Island** | `7.6×` 4-mer `D_KL = 0.486 bits` at `tRNA-Arg` `attB` | Plasmid junction mislabelled as housekeeping flank | Mechanism misassignment flagged (`Z = 4.42`) |

---

## 4. Tool `#27` — Tier 3 Multi-Hypothesis Synthesis & Somatic Repeat Markov Model

### CLI Invocation, Aliases & Modules
- **Commands**:
  - `bio-suite popgen-tier3-synthesis [--out runs/popgen-tier3-scientific-synthesis.json]` (aliases: `haplomap-tier3`, `tier3-popgen-synthesis`)
  - `bio-suite htt-somatic-repeat [--out runs/htt-somatic-repeat-expansion-report.json]` (aliases: `htt-expansion`, `huntington-repeat`)
- **Rust Modules**: `src/popgen_calibration.rs`, `src/htt_repeat_expansion.rs`, `src/graphical_reports.rs` (SVG vector plots + 3D PDB bundles).

### Tier 3 Multi-Hypothesis Synthesis (`28` Cohorts, `14` Dev + `14` Reserve, `1.08 Mb`)
Chains `zuker-mfe → repeat-motif → popgen-compare → haplo-cluster → kcore-peel → brandes-cb` with `mfDCA` and blinded filters across `VAL-SET-012` through `VAL-SET-015`:

| Hypothesis | Mechanism & Chained `RuNIE` DAG | Cohorts (`bp`) | Observed vs. Null Metric | `Z`-Score & Beakers | Verdict |
| :--- | :--- | :---: | :--- | :---: | :--- |
| **`H1`** | `Repeat+/Indel−` ancestral alleles act as topological `k`-core connector hubs bridging derived indel clades | `8` (`320 kb`) | Hub `C_B = 0.494` vs. Tip `0.082` (`k_max = 5–6`) | **`+4.84 SD`** (`5🧪`) | **ACCEPTED** |
| **`H2`** | `1–2` `CAA`/`CAT` triplet breaks destabilize hairpins (`+4.8 kcal/mol`), collapsing `W₁/W₅` & `k`-core shells | `8` (`320 kb`) | `W₁/W₅ = 4.22× → 1.16×`; `k_max = 5 → 1–2` | **`+4.74 SD`** (`5🧪`) | **ACCEPTED** |
| **`H3`** | Blinded `H_pos2` + 4-mer `D_KL` pre-filter prunes artificial `NUMT` and `HGT` network bridges | `6` (`240 kb`) | `F_ST` distortion `0.342 → 0.000` | **`+4.18 SD`** (`4🧪`) | **ACCEPTED** |
| **`H4`** | Pairwise `mfDCA_APC` epistasis stabilizes `W₁` repeat-flanking substitutions (`dca-compare`) | `6` (`200 kb`) | `mfDCA_APC = 0.044` vs. `0.482` 3D structural controls | **`+0.84 SD`** (`1🧪`) | **FALSIFIED** (Pol-ζ homoplasy) |

- **Study-Wide Composite**: Accepted mean `Z = +4.62 SD`; overall composite across all `28` cohorts (including falsified `H4`) = **`+3.81 SD` → `4/5 Beakers`** (`4🧪`), emitting `labs/figures/popgen-tier3-repeat-kcore-fig1..3.svg` and `labs/pdb/3d-structure-bundle.json`.

### *HTT* Exon 1 Two-Phase Somatic `CAG` Expansion Markov Model (`htt-somatic-repeat`)
1. **Slipped-Strand `(CAG)_n` Hairpin Stability (`ΔG_slip`, kcal/mol at `37 °C`)**:
   `ΔG_slip = −0.68 × max(L_CAG − 10, 0) − 0.22 × min(L_CCG, 10) + 4.10 + 4.85 × max(N_CAA − 1, 0)`
   - Each additional `CAA` interruption adds **`+4.85 kcal/mol`** destabilizing bulge penalty (`caa_interruption_hairpin_penalty_kcal = 4.85`), suppressing MutSβ (`MSH2–MSH3`) capture (`caa_penalty_factor = 0.72` for `N_CAA ≥ 2`, `1.34` when `N_CAA = 0`).
2. **Two-Phase Somatic Expansion & `150-CAG` Toxicity Cliff**:
   - **Phase 0 (`15–35 CAG`)**: Stable homeostasis (`rate = 0.002 CAG/yr`, `JSD = 0.002 bits`).
   - **Phase A (`40–55 CAG`) & Phase B (`56–80 CAG`)**: Slow sub-threshold MutSβ drift (`rate = 0.048 × (L − 35)^1.72 / 12` `CAG/yr`; `JSD = 0.011–0.0124 bits`, transcriptionally indistinguishable from wild type).
   - **Phase C (`81–149 CAG`)**: Crossing the `80-CAG` runaway hinge accelerates expansion (`5.97 CAG/yr` at `105 CAG`) and activates cryptic intron-1 `HTT1a` polyadenylation centered at `115 CAG`.
   - **Phase D (`≥ 150 CAG` Cliff)**: Crossing `150 CAG` triggers sharp logistic decompensation (`cliff_sig = 1 / [1 + exp(−(L − 150)/9.5)]`): SPN identity `log₂FC = −2.86`, transcriptome `JSD = 0.4682 bits` (**`37.76×`** sub-threshold cliff ratio).
   - **First-Passage Onset Law**: `T_150 = 15.8 + exp(9.556 − 0.146 × L_uninterrupted_CAG) + Δ_CAA + 23.0 × (1 − M_MMR)`, where `Δ_CAA = −11.6 yr` (`0 CAA`) or `+6.9 yr` (`≥ 2 CAA`).
- **Benchmark (`8` Cohorts: `4` Dev + `4` Reserve)**: Overall onset age Pearson **`r = 0.9994`**, **`100.0%`** regime concordance.
- **Rejected `0🧪` Models**: `RUNIE-GEN1-HTT-STATIC-GERMLINE-001` (`23.2×` overprediction of sub-threshold JSD `0.2875` vs. `0.0124 bits`) and `RUNIE-GEN2-HTT-POLYQ-CAA-BLIND-002` (`26.0-yr` onset error by ignoring DNA-level `CAA` interruptions).

**Sample *HTT* Trajectory Input & JSON Output (`runs/htt-somatic-repeat-expansion-report.json`)**:
```json
{
  "cohort_id": "RES-04",
  "cell_type_and_genotype": "MSH3 3a-Repeat Hypomorph / FAN1-Intact Striatal SPN (42 CAG Inherited)",
  "uninterrupted_cag_length": 42, "caa_interruptions": 1, "msh3_fan1_modifier_multiplier": 0.64,
  "hairpin_stem_dg_kcal_mol": -19.20, "cliff_to_subthreshold_fold_ratio": 37.7581,
  "predicted_symptom_onset_age_yr": 54.6, "published_ref_onset_age_yr": 54.6
}
```

---

## 5. Tool `#29` — Somatic 96-Channel Mutational Signatures & DepMap Essentiality

### CLI Invocation, Aliases & Modules
- **Commands**: `bio-suite clonal-compare` (calibration vs. SciPy), `bio-suite clonal-synth` (pipeline execution)
- **Aliases**: `somatic-compare`, `nnls-compare`, `chronos-compare`
- **`RuNIE` Operator**: `clonal-synth-nnls`
- **Rust Modules**: `src/clonal_synth_calibration.rs`, `src/dag_pipelines.rs`
- **Calibrated Counterpart**: `SciPy v1.18.1` (`scipy.stats.entropy`, `scipy.spatial.distance.jensenshannon`, `scipy.optimize.nnls`, `scipy.stats.ttest_ind`) + `NumPy v2.5.4`.

### Mathematical Formulation & Algorithmic Stages
1. **96-Channel Trinucleotide Spectrum Metrics**:
   - Normalize `96` SBS counts `p_i = c_i / ∑_{j=1}^{96} c_j`.
   - **Shannon Entropy**: `H_96 = −∑_{i=1}^{96} p_i × log₂(p_i)` bits.
   - **Base-2 Jensen–Shannon Divergence vs. Neutral Clock `q` (`SBS1/SBS5`)**: `JSD(p ∥ q) = ½ ∑ p_i log₂(p_i / m_i) + ½ ∑ q_i log₂(q_i / m_i)`, `m_i = ½(p_i + q_i)`.
   - **Cumulative Spectrum `D_KS`**: `max_k |∑_{i ≤ k} p_i − ∑_{i ≤ k} q_i|`.
2. **`candle-core` Lawson–Hanson `NNLS` COSMIC v3.4 Deconvolution**:
   - Forms normal equations in `candle-core`: `A = S^T S` and `b = S^T p` over the `96 × 6` canonical basis `S` (`SBS1/5` clock, `SBS2/13` APOBEC, `SBS6/15` MMR, `SBS10a/b` *POLE*, `SBS3` HRD, `SBS4/7` exogenous adduct).
   - Solves exact active-set passive subset projection `min_{x ≥ 0} ||S x − p||₂²` across all `63` non-empty subsets (`x_P = (S_P^T S_P)⁻¹ S_P^T p > 0`), normalizes weights `w_k = x_k / ∑ x_j`, and computes cosine similarity `⟨S x, p⟩ / (||S x||₂ ||p||₂)`.
3. **DepMap CRISPR Synthetic Lethality**:
   - `ΔChronos = μ_mut − μ_wt` and Welch’s unequal-variance `t = (μ_mut − μ_wt) / √(s_mut²/n₁ + s_wt²/n₂)`.

### Benchmark Performance (`VAL-SET-017-CLONAL-96SBS-SYNTH-12COHORT`)
- **Scale**: `12` cohorts (`6` Dev + `6` Reserve), **`12,930` single cells**, **`133,890` somatic SNVs**.
- **Accuracy**: `|ΔH_96| = 0.0000 bits`, `|ΔJSD| = 0.0000 bits`, `|ΔNNLS| = 0.0000`, `|ΔChronos| = 0.0000`, `|Δt_Welch| = 0.0000`, **`100.0%` regime concordance** (`NNLS` cosine = `1.0000`).
- **Runtime**: `0.3014 ms` native vs. `4.7353 ms` SciPy v1.18.1 (**`15.71×` speedup**).

### Sample Input & ASCII/JSON Output

**Input Snippet (Focal 96-Channel SBS Counts & Chronos Replicates, `DEV-01`)**:
```json
{
  "cohort_id": "DEV-01", "single_cells_profiled": 1420, "somatic_snv_count": 4890,
  "focal_channels_tca_tct_c_to_t": { "ch48_TCA": 537.9, "ch50_TCT": 537.9, "ch16_TCA_CtoG": 328.4 },
  "mut_chronos_ARID1B": [-1.46, -1.39, -1.44, -1.38, -1.45, -1.41, -1.43, -1.40],
  "wt_chronos_ARID1B":  [-0.12, -0.09, -0.14, -0.10, -0.11, -0.08, -0.13, -0.11]
}
```

**ASCII 96-SBS & Chronos Synthetic Lethality Output (`bio-suite clonal-compare`)**:
```text
PARALOG / METABOLIC SYNTHETIC LETHALITY (DEPMAP CRISPR CHRONOS GENE EFFECT: MUTANT vs. WILD-TYPE LINEAGES)
DEV-01 ARID1A-Null -> ARID1B : Mut = -1.4200 vs WT = -0.1100 | ΔChronos = -1.3100 | Welch t = -104.5018 [2🧪]
DEV-02 MTAP-Del    -> PRMT5  : Mut = -1.5800 vs WT = -0.3400 | ΔChronos = -1.2400 | Welch t =  -93.7351 [2🧪]
DEV-03 MLH1-Null   -> WRN    : Mut = -1.7038 vs WT = -0.0663 | ΔChronos = -1.6375 | Welch t = -139.7760 [2🧪]
DEV-06 Normal HSC  -> Control: Mut = -0.1163 vs WT = -0.1063 | ΔChronos = -0.0100 | Welch t =   -1.1547 [0🧪]
```

### Usage Cases & `0🧪` Negative Controls
- **Target-Discovery Regimes**: Maps *ARID1A*→*ARID1B*, *SMARCA4*→*SMARCA2*, *ENO1*→*ENO2* (APOBEC), *MTAP*→*PRMT5*, *VPS4B*→*VPS4A* (exogenous), *MLH1*/*MSH2*→*WRN* (MMR), *POLE*→*STAG1*, and *BRCA1/2*→*PARP1*/*POLQ* (HRD).
- **Negative-Control Gate (`0🧪`)**: Rejects subclones when `JSD < 0.05 bits`, `ΔChronos > −0.25`, or `Welch t > −3.0` (verified on `DEV-06` normal HSC clock and `RES-06` indolent passenger subclone).

---

## 6. Tool `#30` — Wakefield ABF Fine-Mapping & Giambartolomei Colocalization

### CLI Invocation, Aliases & Modules
- **Command**: `bio-suite finemap-compare [--out <path>]`
- **Aliases**: `coloc-compare`, `abf-compare`, `finemap-calibration`
- **`RuNIE` Operator**: `wakefield-finemap-coloc`
- **Rust Modules**: `src/finemap_coloc_calibration.rs`, `src/genome_target.rs`
- **Calibrated Counterpart**: `SciPy v1.18.1` (`scipy.special.logsumexp`) + Wakefield ABF & Giambartolomei `coloc.abf`.

### Mathematical Formulation & 4-Stage Log-Space Pipeline
1. **Wakefield (2009) Log Approximate Bayes Factor**:
   - Given effect `β`, standard error `SE`, and Gaussian prior variance `W` (default `W_gwas = 0.04`, `W_qtl = 0.0225`):
   - `V = SE²`, `Z = β / SE`, shrinkage factor `r = W / (V + W)`.
   - `ln ABF = 0.5 × ln(1 − r) + 0.5 × r × Z²` (for Trait 1 `ln ABF₁`, Trait 2 `ln ABF₂`, and shared hypothesis `ln ABF₁₂ = ln ABF₁ + ln ABF₂`).
2. **Overflow-Protected `LogSumExp` Posterior Inclusion Probabilities (`PIP`) & `CS_95`**:
   - With `LSE(x) = m + ln ∑_j exp(x_j − m)` where `m = max_j x_j`:
   - `PIP_i = exp(ln ABF_i − LSE(ln ABF))`.
   - Sort variants by descending `PIP` and accumulate into `CS_95` until `∑ PIP_i ≥ 0.95`; credible-set Shannon entropy `H_CS = −∑ PIP_i × log₂(PIP_i)` bits.
3. **Giambartolomei et al. (2014) 5-Hypothesis Colocalization (`PP.H0..PP.H4`)**:
   - Using priors `p₁ = 10⁻⁴`, `p₂ = 10⁻⁴`, `p₁₂ = 10⁻⁵` and `log_diff_exp(a, b) = a + ln(1 − exp(b − a))`:
   - `ln L₀ = 0`, `ln L₁ = ln p₁ + LSE₁`, `ln L₂ = ln p₂ + LSE₂`, `ln L₃ = ln p₁ + ln p₂ + log_diff_exp(LSE₁ + LSE₂, LSE₁₂)`, `ln L₄ = ln p₁₂ + LSE₁₂`.
   - Normalize via `ln norm = LSE([ln L₀..ln L₄])` → `PP.H_k = exp(ln L_k − ln norm)`, and compute pleiotropy ratio `PP.H4 / (PP.H3 + PP.H4)`.
4. **Locus Regime Classification**: Separates `ColocalizedSingleCausalVariant` (`PP.H4 ≥ 0.80` and `CS_95 ≤ 2`), `ColocalizedCredibleLDBlock` (`PP.H4 ≥ 0.80` and `CS_95 > 2`), `DistinctLinkageH3Regime` (`PP.H3 ≥ 0.80`), and `UnderpoweredNullH0Control` (`PP.H0 ≥ 0.80`).

### Benchmark Performance (`VAL-SET-018-FINEMAP-COLOC-12COHORT`)
- **Scale**: `12` human GWAS × cis-eQTL/pQTL/sQTL loci (`6` Dev + `6` Reserve, `240` variants).
- **Accuracy**: `|Δln ABF| = 0.0000`, `|ΔPIP| = 0.0000`, `|ΔH_CS| = 0.0000 bits`, `|ΔPP.H3| = 0.0000`, `|ΔPP.H4| = 0.0000`, `r_PIP = 1.0000`, `r_H4 = 1.0000`, **`100.0%` (`12/12`) `CS_95` and regime concordance**.
- **Runtime**: `0.5076 ms` native vs. `8.50 ms` SciPy v1.18.1 (**`16.75×` speedup**).

### Realistic Summary-Statistics Input Table & Credible-Set JSON

**Input Summary-Statistics Table (`DEV-01` `SORT1 / CELSR2 / PSRC1` `1p13.3` & `RES-06` `17q21.31` `MAPT vs. KANSL1`)**:

| Cohort (`Cytoband`) | `rsid` | `pos_bp` | `EA`/`OA` | `MAF` | `beta_gwas` | `se_gwas` | `beta_qtl` | `se_qtl` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `DEV-01` (`1p13.3`) | `rs12740374` | `109279570` | `G`/`A` | `0.180` | `-0.2700` | `0.0250` | `+0.3192` | `0.0280` |
| `DEV-01` (`1p13.3`) | `rs646776` | `109280820` | `A`/`G` | `0.195` | `-0.2366` | `0.0260` | `+0.2770` | `0.0290` |
| `DEV-01` (`1p13.3`) | `rs599839` | `109282070` | `G`/`A` | `0.210` | `-0.2268` | `0.0270` | `+0.2640` | `0.0300` |
| `RES-06` (`17q21.31`) | `rs8070723` | `45998500` | `G`/`A` | `0.150` | `+0.2895` | `0.0300` | `+0.0102` | `0.0320` |
| `RES-06` (`17q21.31`) | `rs17651549` | `46014750` | `A`/`G` | `0.120` | `+0.0118` | `0.0310` | `-0.2726` | `0.0290` |

**Credible-Set & Colocalization JSON (`labs/releases/finemap-coloc-scipy-calibration.json`)**:
```json
{
  "cohort_id": "DEV-01",
  "locus_name": "SORT1 / CELSR2 / PSRC1", "cytoband": "1p13.3",
  "native_lead_ln_abf_gwas": 55.3356, "native_lead_pip_gwas": 1.0, "native_lead_pip_qtl": 1.0,
  "native_credible_set_95_size": 1, "native_credible_set_entropy_bits": 0.0,
  "native_pp_h0": 0.0, "native_pp_h1": 0.0, "native_pp_h2": 0.0, "native_pp_h3": 0.0, "native_pp_h4": 1.0,
  "native_regime": "ColocalizedSingleCausalVariant",
  "top_variants": [
    { "rsid": "rs12740374", "z_gwas": -10.8, "z_qtl": 11.4, "ln_abf_gwas": 55.3356, "ln_abf_qtl": 61.0965, "pip_gwas": 1.0, "pip_coloc_h4": 1.0, "in_credible_set_95": true },
    { "rsid": "rs646776",   "z_gwas": -9.1,  "z_qtl": 9.5517, "ln_abf_gwas": 38.6683, "ln_abf_qtl": 42.3124, "pip_gwas": 0.0, "pip_coloc_h4": 0.0, "in_credible_set_95": false }
  ]
}
```

### Usage Cases & Negative-Control Decoys (`0🧪`)
- **Target Validation**: Pinpoints single causal variants (*SORT1* `rs12740374`, *IL23R* `rs11209026`, *APOE* `rs429358`, *TYK2* `rs34536443`, *PCSK9* `rs11591147`, *ERAP2* `rs2248374`) vs. multi-SNP LD credible blocks (`9p21 CDKN2A/B` `CS_95 = 4`, *SH2B1*/*TUFM* `CS_95 = 3`).
- **Negative Controls**: `DEV-06` `Chr12q21` (`UnderpoweredNullH0Control`, `CS_95 = 19`, `PIP_1 = 0.0850`) and `RES-06` `17q21.31` *MAPT* vs. *KANSL1* LD contamination decoy (`DistinctLinkageH3Regime`, `PP.H3 = 1.0000`, `PP.H4 = 0.0000`).

---

## 7. Tool `#31` — Two-Sample Mendelian Randomization

### CLI Invocation, Aliases & Modules
- **Commands**: `bio-suite mr-compare` / `bio-suite mr-twas-compare`
- **Aliases**: `egger-compare`, `mr-calibration`
- **`RuNIE` Operator**: `two-sample-mr-egger`
- **Rust Modules**: `src/mr_twas_calibration.rs`, `src/genome_target.rs`
- **Calibrated Counterpart**: `SciPy v1.18.1` (`scipy.linalg.lstsq` WLS `MR-Egger`, `IVW`, `Weighted Median`).

### Mathematical Formulation & 4-Stage Pipeline
1. **Allele Orientation Harmonization**: Flip `(β_exp,j, β_out,j)` by `sign(β_exp,j)` so all exposure effects satisfy `β̂_X,j > 0`; per-SNP instrument strength `F_j = (β̂_X,j / SE_X,j)²`.
2. **Multiplicative Random-Effects `IVW` & Cochran’s `Q`**:
   - With outcome inverse-variance weights `w_j = 1 / SE_out,j²`:
   - `β_IVW = [∑ w_j β̂_X,j β̂_Y,j] / [∑ w_j β̂_X,j²]`, heterogeneity `Q = ∑ w_j (β̂_Y,j − β_IVW β̂_X,j)²`, `I² = max(0, (Q − (K − 1)) / Q) × 100%`.
   - Overdispersion `φ_IVW = max(1, Q / (K − 1))` yields `SE_IVW,MRE = √(φ_IVW / ∑ w_j β̂_X,j²)` and `Z_IVW = β_IVW / SE_IVW,MRE`.
3. **`MR-Egger` WLS & Rücker’s `Q′` Pleiotropy Test**:
   - Weighted regression `β̂_Y,j = α_Egger + β_Egger β̂_X,j + ε_j` (weights `w_j`) estimates directional horizontal pleiotropy intercept `α_Egger` and causal slope `β_Egger`.
   - Residual heterogeneity `Q′ = ∑ w_j (β̂_Y,j − α_Egger − β_Egger β̂_X,j)²`, `φ_Egger = max(1, Q′ / (K − 2))`, intercept test `t_α = α_Egger / SE(α_Egger)`.
4. **`Weighted Median` Estimator (Bowden et al. 2016, 50% breakdown point)**:
   - Sort Wald ratios `θ_j = β̂_Y,j / β̂_X,j`, normalize IV weights `w̃_j = (β̂_X,j² w_j) / ∑ (β̂_X,m² w_m)`, and linearly interpolate `θ` at centered cumulative weight `p_j = ∑_{m ≤ j} w̃_m − 0.5 w̃_j = 0.5`.

### Benchmark Performance (`VAL-SET-019-MR-TWAS-12COHORT`)
- **Scale**: `12` cohorts (`6` Dev + `6` Reserve), **`120` independent genetic instruments**.
- **Accuracy**: `|Δβ_IVW| = 0.0000`, `|ΔSE_IVW| = 0.0000`, `|ΔQ_IVW| = 0.0000`, `|Δβ_Egger| = 0.0000`, `|Δα_Egger| = 0.0000`, `|Δβ_WM| = 0.0000`, `r = 1.0000`, **`100.0%` regime concordance**.
- **Runtime**: `0.3805 ms` native vs. `7.20 ms` SciPy v1.18.1 (**`18.92×` speedup**).

### Sample Instrument Table & Output Snippet

**Input MR Instrument Table (`DEV-01`: *PCSK9* / *HMGCR* LDL-C Lowering → CAD)**:

| `rsid` | `gene_locus` | `effect_allele` | `beta_exp` | `se_exp` | `beta_out` | `se_out` | `F`-stat | Wald Ratio |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `rs1159101` | `PCSK9-R46L` | `G` | `0.0650` | `0.0080` | `-0.0281` | `0.0120` | `66.02` | `-0.4323` |
| `rs1159102` | `PCSK9-E670G` | `A` | `0.0820` | `0.0090` | `-0.0384` | `0.0135` | `83.01` | `-0.4683` |
| `rs1159103` | `HMGCR-rs12916` | `G` | `0.0950` | `0.0100` | `-0.0420` | `0.0150` | `90.25` | `-0.4421` |
| `rs1159104` | `LDLR-rs6511720` | `A` | `0.1100` | `0.0110` | `-0.0505` | `0.0120` | `100.00` | `-0.4591` |

**Output Forest Summary (`bio-suite mr-compare`)**:
```text
  Cohort   Split     Exposure -> Outcome               beta_IVW  beta_WM   beta_Egg  alpha_Egg   Q_IVW   Regime
  ----------------------------------------------------------------------------------------------------------
  DEV-01   DEV       Genetically Proxied PCSK9 & HMG   -0.4505   -0.4510   -0.4528    +0.0004     0.07  ConcordantProtectiveCausalEffect
  DEV-06   DEV       Circulating C-Reactive Protein    +0.0017   +0.0012   -0.0007    +0.0004     0.07  NullNonCausalInstrumentSet
  RES-06   RESERVE   Pleiotropic HDL-Cholesterol Ins   +0.0834   +0.0015   -0.5006    +0.1003   178.10  HorizontalPleiotropyConfoundedReject
```

### Usage Cases & Failure / Negative Controls (`0🧪`)
- **Therapeutic Target Validation**: Recovers protective causal axes (*PCSK9*/*HMGCR* `-0.4505`, *IL6R* `-0.3153`, *ANGPTL3*/*LPL* `-0.3603`, *TYK2*/*IL23R* `-0.4904`, *APOC3* `-0.3954`, *GLP1R* `-0.3403`) and risk axes (*LPA* `+0.3847`, BMI `+0.5197`).
- **Negative Controls**:
  - **`DEV-06` Null Non-Causal**: Circulating CRP → CHD (`|Z_IVW| < 1.96`, `|β_WM| < 0.05`).
  - **`RES-06` Horizontal Pleiotropy Reject**: HDL-C decoy exhibits `|t_α| ≥ 3.0`, `I² ≥ 50%`, `Q_IVW = 178.10`, and `α_Egger = +0.1003`, catching spurious `IVW` distortion (`+0.0834`) while `Weighted Median` (`+0.0015`) and `MR-Egger` reject causality.

---

## 8. Tool `#32` — Alternative Isoform Splicing & BAGEL2 Essentiality

### CLI Invocation, Aliases & Modules
- **Command**: `bio-suite splicing-crispr-compare [--out <path>]`
- **Aliases**: `splicing-compare`, `crispr-compare`, `bagel-compare`, `splicing-calibration`
- **`RuNIE` Operator**: `splicing-psi-bagel-crispr`
- **Rust Modules**: `src/splicing_crispr_calibration.rs`, `src/genome_target.rs`
- **Calibrated Counterparts**: `SciPy v1.18.1` (`scipy.stats.norm.logpdf`, `scipy.special.rel_entr`, `scipy.special.expit`), `rMATS`/`SUPPA2`, `BAGEL2`/`CERES`.

### Mathematical Formulation & Copy-Number Guardrail
1. **Effective-Length Percent-Spliced-In (`Ψ`, `ΔΨ`, Pooled `Z_ΔΨ`)**:
   - For replicate `r` with inclusion reads `I_r`, skipping reads `S_r`, and effective lengths `l_inc`, `l_skip`:
   - `Ψ_r = (I_r / l_inc) / (I_r / l_inc + S_r / l_skip)`, mean difference `ΔΨ = Ψ₁ − Ψ₂`, pooled `Z_ΔΨ = ΔΨ / √[p_pool (1 − p_pool) (1/E₁ + 1/E₂)]`.
2. **Isoform Shannon Entropy & JSD**:
   - `H_iso = −∑ p_m × log₂(p_m)` bits; `JSD_iso(p ∥ q) = H_iso(½(p + q)) − ½(H_iso(p) + H_iso(q))` bits.
3. **`BAGEL2` Log-Bayes Factor + `CERES` Copy-Number Adjustment**:
   - Core essential prior `N(μ_ess = −2.10, σ_ess = 0.65)` vs. non-essential prior `N(μ_non = −0.05, σ_non = 0.35)`.
   - `CERES` copy-number double-strand-break (DSB) correction: `FC_adj,g = log₂FC_g + 0.145 × max(CN_ratio − 1.0, 0.0)`.
   - `ln BF_gene = ∑_g [ln N(FC_adj,g; μ_ess, σ_ess) − ln N(FC_adj,g; μ_non, σ_non)]`.
   - Logistic posterior essentiality (`π₀ = 0.10`): `PP_ess = 1 / [1 + exp(−(ln BF_gene + ln(0.10 / 0.90)))]`.

### Benchmark Performance (`VAL-SET-020-SPLICING-CRISPR-12COHORT`)
- **Scale**: `12` cohorts (`6` Dev + `6` Reserve), `36` RNA-seq replicate pairs and `72` sgRNA guides.
- **Accuracy**: `|Δ(ΔΨ)| = 0.0000`, `|ΔZ_ΔΨ| = 0.0000`, `|ΔJSD_iso| = 0.0000 bits`, `|Δln BF| = 0.0000`, `|ΔPP_ess| = 0.0000`, **`100.0%` regime concordance**.
- **Runtime**: `0.2232 ms` native vs. `2.6852 ms` SciPy v1.18.1 (**`12.03×` speedup**).

### Sample Input & Output Snippets

**Input Replicate Junction Counts & sgRNA Guides (`DEV-01` *BRD9* Poison Exon 14a + `RES-06` *PVT1* `CN=18` Decoy)**:
```json
{
  "cohort_id": "DEV-01", "gene_symbol": "BRD9 (SF3B1-K700E Target)",
  "inc_effective_len": 152.0, "skip_effective_len": 76.0, "copy_number_ratio": 1.0,
  "replicates": [
    { "replicate_id": "REP-1", "cond1_inc_reads": 340, "cond1_skip_reads": 80, "cond2_inc_reads": 30, "cond2_skip_reads": 200 }
  ],
  "guides": [
    { "guide_id": "sgBRD9-1", "log2_fc": -2.25 }, { "guide_id": "sgBRD9-2", "log2_fc": -2.10 },
    { "guide_id": "sgBRD9-3", "log2_fc": -1.95 }, { "guide_id": "sgBRD9-4", "log2_fc": -2.30 }
  ]
}
```

**Output Telemetry (`labs/releases/splicing-crispr-scipy-calibration.json` & ASCII)**:
```text
  Cohort   Split     Gene / Target                 PSI_1   PSI_2    dPSI   JSD(b)   lnBF_adj  PP_ess  Regime
  ----------------------------------------------------------------------------------------------------------
  DEV-01   DEV       BRD9 (SF3B1-K700E Target)     0.6790  0.0692  +0.6098  0.3377  +102.8119  1.0000  SpliceSwitchSyntheticLethalEssential
  DEV-04   DEV       UNC13A (19p13.11 ALS/FTD)     0.5800  0.0200  +0.5600  0.4227   -13.9491  0.0000  PathogenicExonSkippingOrCrypticInclusion
  DEV-06   DEV       GAPDH / AAVS1 (Null Control)  0.9600  0.9500  +0.0100  0.0007   -21.0289  0.0000  NullHousekeepingIsoformNoiseControl
  RES-06   RESERVE   PVT1 (8q24.21 CN=18 Amplicon) 0.5200  0.5000  +0.0200  0.0004   -32.9200  0.0000  OffTargetCopyNumberAmplificationArtifactReject
```

### Usage Cases & Copy-Number Artifact Guard (`0🧪`)
- **Splice-Switch & Essentiality Regimes**: Separates splice-switch synthetic lethals (*SF3B1*→*BRD9*, *SMN2* exon 7, *PKM1/2*, *WRN*, *SRSF2*→*EZH2*, *BCL2L1*) from non-essential pathogenic cryptic exons (*UNC13A*, *STMN2*, *CD19* CART-19 escape) and core spliceosome factors (*PRPF8*).
- **Negative Controls**: `DEV-06` *GAPDH*/*AAVS1* null control and `RES-06` `chr8q24.21` *PVT1* `18`-copy (`CN_ratio = 9.0`) amplicon decoy where raw `ln BF = +25.06` (`≥ 5.0` false positive from Cas9 multi-DSB toxicity) collapses after `CERES` copy-number correction to **`ln BF_adj = −32.92`** (`PP_ess = 0.0000`).

---

## 9. Tool `#33` — Multi-Order Shannon, LZ76 & Fractal DNA Walk DFA

### CLI Invocation, Aliases & Modules
- **Commands**:
  - `bio-suite complexity-compare [--out <path>]` (aliases: `kmer-complexity-compare`, `dfa-compare`, `lz76-compare`, `complexity-calibration`)
  - `bio-suite agent chr1-unbiased-scan [--out runs/chr1-complexity-report.json]` (top-level aliases: `chr1-section-a`, `chr1-unbiased-scan`, `chr1-cds-complexity`)
- **`RuNIE` Operator**: `lz76-dfa-shannon-complexity`
- **Rust Modules**: `src/kmer_complexity_calibration.rs`, `src/complexity.rs`, `src/agent.rs`
- **Calibrated Counterpart**: `SciPy v1.18.1` (`scipy.stats.entropy`, `scipy.stats.linregress`), `LZ76 NCD`.

### Mathematical Formulation & Algorithmic Stages
1. **Multi-Order `k`-mer Shannon Block Entropy & Per-Base Rate**:
   - Over all `N − k + 1` overlapping `k`-mers (`k ∈ {1, 3, 6}`): `H_k = −∑ p(w_k) × log₂ p(w_k)` bits, `h₆ = H₆ / 6` bits/base; codon positional entropies `(H_pos1, H_pos2, H_pos3)` and `CpG_O/E = (n_CpG × N) / (n_C × n_G)`.
2. **Lempel–Ziv 1976 (`LZ76`) Complexity & Normalized Compression Distance (`NCD`)**:
   - Exhaustive `LZ76` phrase count `c(n)` normalized to `c_LZ = c(n) / (n / log₄(n))`.
   - Alignment-free Normalized Compression Distance: `NCD(X, Y) = [C(XY) − min(C(X), C(Y))] / max(C(X), C(Y))`.
3. **Purine–Pyrimidine DNA Walk Fractal `DFA α` & `R/S` Hurst Exponent (`H`)**:
   - Map `u_i = +1` (`A`/`G` purine) and `u_i = −1` (`C`/`T` pyrimidine); integrate centered profile `y(t) = ∑_{i=1}^t (u_i − ū)`.
   - **Detrended Fluctuation Analysis (`DFA α`)**: across box scales `s ∈ {8, 16, 32, 64, 128, 256}` (`2s ≤ N`), fit linear least-squares trend inside each box to compute RMS residual `F(s)`; `α` is the log-log slope of `ln F(s)` vs. `ln s`.
   - **Rescaled-Range (`R/S`) Hurst `H`**: across chunk sizes `w ∈ {16, 32, 64, 128, 256, 512}`, fit the log-log slope of `ln(R/S)` vs. `ln w`.
4. **Unbiased Human `chr1` Sliding-Window Scan (`run_chr1_complexity_agent`)**:
   - Evaluates `GRCh38 NC_000001.11:1000001-1060000` (`60,000 bp` `Chr1p36.33` Section A), profiles extracted CDS (`HES4`, `ISG15`, `AGRN`), and scans `59` annotation-agnostic `2,000 bp` windows (`1,000 bp` step) combining `JSD`, `G4Hunter` (`max |S|`), `Z-DNA` propensity, `CpG_O/E`, `|1 − c_LZ|`, and `|α − 0.5|`, flagging `Z ≥ +1.15 SD` structural anomalies.

### Benchmark Performance (`VAL-SET-021-KMER-COMPLEXITY-DFA-12COHORT`) & `chr1` Scan
- **Scale**: `12` cohorts (`6` Dev + `6` Reserve), **`18,432 bp`** across coding exons, long-range correlated introns/isochores, tandem repeats, and `2` null decoys.
- **Accuracy**: `|ΔH₃| = 0.0000 bits`, `|ΔH₆| = 0.0000 bits`, `|Δc_LZ| = 0.0000`, `|ΔNCD| = 0.0000`, `|ΔDFA α| = 0.0000`, `|ΔHurst H| = 0.0000`, **`100.0%` regime concordance**.
- **Runtime**: `28.1215 ms` native vs. `874.1197 ms` SciPy v1.18.1 (**`31.08×` speedup**).
- **`chr1-unbiased-scan` Telemetry**: `60,000 bp`, `GC = 63.16%`, `H₁ = 1.9460 bits`, `H₃ = 5.7054 bits`, `c_LZ = 0.8532` (`6,450` phrases), `DFA α = 0.6026`, `Hurst H = 0.6234`, `G4Hunter max = 3.12` (`6,721` hits), composite index `76.2418`, intersecting `6` high-complexity windows (`Z ≥ +1.15`).

### Sample Input & Output Snippets

**Input FASTA Window (`DEV-06` Homopolymer Artifact vs. `DEV-02` *HBB* Intron Isochore, `768 bp`)**:
```fasta
>DEV-06_PolyA_AT_Artifact_768bp
AAAAAAAAAAATATATATAAAAAAAAAAAAATATATATAAAAAAAAAAAA...
>DEV-02_HBB_Intron2_LCR_768bp
GGGGAGAGGATGGAGAGAGACCCTCCTCTTTTCCCTCCTGGGGAGAGAGA...
```

**Output Calibration JSON (`labs/releases/kmer-complexity-scipy-calibration.json`)**:
```json
{
  "cohort_id": "DEV-02",
  "locus_label": "HBB Beta-Globin Intron 2 & 3' LCR Isochore (11p15.4)",
  "length_bp": 768,
  "native_shannon_h1_bits": 1.995, "native_shannon_h3_bits": 5.7728, "native_shannon_h6_bits": 9.2333,
  "native_entropy_rate_h6_per_base": 1.5389, "native_lz76_phrases": 154, "native_lz76_normalized": 0.961,
  "native_lz76_ncd": 0.1818, "native_dfa_alpha": 0.7661, "native_hurst_h": 0.6015,
  "native_regime": "LongRangeCorrelatedIntronOrIsochore"
}
```

### Regime Boundaries & Negative Controls (`0🧪`)
- **Regime Classifier**:
  - `HomopolymerOrDinucleotideLowComplexityArtifactReject` (`0🧪` `DEV-06`): `H₃ < 2.20 bits` and `c_LZ < 0.25`.
  - `PathogenicOrTelomericTandemRepeatExpansion` (*HTT* `CAG`, *C9orf72* `GGGGCC`, *Chr1pTER* `TTAGGG`): `H₃ ≤ 4.10 bits` and `c_LZ ≤ 0.45`.
  - `MemorylessIIDBernoulliWhiteNoiseControlReject` (`0🧪` `RES-06`): `H₃ ≥ 5.90`, `H₆ ≥ 9.30`, `c_LZ ≥ 0.95`, `DFA α < 0.65`, `NCD ≥ 0.75`.
  - `LongRangeCorrelatedIntronOrIsochore` (*HBB* `α = 0.7661`, *DMD* Intron 44): `DFA α ≥ 0.68`.
  - `HighComplexityCodingExon` (*TP53*, *rpoB*, *BRCA1*, *COX1*): `DFA α < 0.68` with moderate-high `H₃`/`c_LZ`.

---

## 10. Human Target Catalog & Tiered Pleiotropy Sweeps (`disease-atlas` & `apoe-sweep`)

### CLI Invocation & Module
- **Commands**:
  - `bio-suite disease-atlas [--out runs/disease-genes-atlas.json]` (alias: `disease-genes`)
  - `bio-suite apoe-sweep [--out runs/apoe-tiered-discovery-sweep.json]`
- **Rust Module**: `src/disease_panels.rs`

### `disease-atlas`: 32-Panel / 630-Gene Pleiotropy & Pathway Jaccard Atlas
- **Catalog Metrics (`labs/releases/disease-genes-atlas.json`)**: `32` clinical, neurological, oncological, immunological, cardiometabolic, rare-disease, and pharmacogenomic panels totaling **`953` panel-gene assignments** across **`630` unique human genes**.
- **Pleiotropy Entropy & Hubs**: **`224` pleiotropic genes** (`≥ 2` panels) and **`22` high-pleiotropy hubs** (`≥ 4` panels); top 5-panel hubs (`H_pleiotropy = log₂(5) = 2.3219 bits`) are **`APOE`**, **`COMT`**, **`BDNF`**, and **`DRD2`**, followed by 4-panel hubs such as **`ABCA7`** (`H = 2.0000 bits`).
- **Top Cross-Panel Jaccard Overlaps (`abs(A ∩ B) / abs(A ∪ B)`)**:
  - `ALS, FTD & Motor Neuron` ∩ `RNA Metabolism & Repeat Expansions`: `9` shared genes (*ATXN2*, *C9orf72*, *FUS*, *HTT*, *SMN1*, *SMN2*, *STMN2*, *TARDBP*, *UNC13A*), **`Jaccard = 0.4286`**.
  - `Parkinson’s Disease & Synucleinopathies` ∩ `Endolysosomal Trafficking & Autophagy`: `11` shared genes, **`Jaccard = 0.3548`**.
  - `Alzheimer’s Disease & Tauopathies` ∩ `Amyloid Processing & Lipid Metabolism`: `11` shared genes, **`Jaccard = 0.3056`**.

### `apoe-sweep`: `chr19q13.32` *TOMM40–APOE–APOC1* Tiered G4, Splicing & Epistasis Sweep
Evaluates `GRCh38 NC_000019.10:44,890,001–44,950,000` (`60 kb` core) and `44,750,001–45,070,000` (`320 kb` extended) plus `56` vertebrate/*HPRC* cohorts across **`10` tiered runs** (`45 ms` runtime):
- **Stage A (`5 × 0★` Non-Public Rejects → `runs/zero-star-calibration-dump.json`)**:
  - `3` procedural burn-ins (`APOE-BURNIN-00A` dinucleotide shuffle, `00B` Poisson contact matrix, `00C` column-permuted 317-aa MSA).
  - `2` empirical negative controls: `APOE-EMP-00A` (`162 bp` Exon 3 amplicon upstream of Exon 4 yields `K2P = 0.0`, proving blindness to `ε2`/`ε3`/`ε4` & `R136S`) and `APOE-EMP-00B` (`150 bp` unphased short reads collapsing across the `12.6 kb` *APOC1*–*APOC1P1* `91.8%` paralog).
- **Stage B (`3 × 1★–3★` Unpublished Calibrations)**: `APOE-CAL-01` (`1★` Exon 4 CpG/G4 island `Z = +4.6399 SD`, `GC = 66.10%`, `56` G4 motifs), `APOE-CAL-02` (`2★` `18`-allele / `6`-haplotype Exon 4 + *TOMM40* network `H_d = 0.8301`), `APOE-CAL-03` (`3★` `32`-species `288 kb` phylogeny `RELAX k = 2.48` confirming ancestral `APOE4`).
- **Stage C (`2 × 4★–5★` Published Discoveries)**:
  - `APOE-DISC-04` (`4★`, Discovery `#37` `chr19q13-apoe-tomm40-g4-splicing`): `69.37%` Micro-C Fiedler compaction shift (`Z = +4.48 SD`), `TOMM40-VL` `rs10524523` splicing `JSD = 0.348 bits`.
  - `APOE-DISC-05` (`5★`, Discovery `#38` `apoe-christchurch-epistatic-shield`): `1.142 Mb` / `56` taxa (`Z = +5.58 SD`), mapping 5-panel pleiotropy (`H = 2.3219 bits`), `APOE4` Arg112–Arg61–Glu255 domain lock (`AD OR = 3.68`, `AMD OR = 0.68`), and second-site suppressors `APOE3-Christchurch` (`R136S`, `+14.40 kcal/mol` HSPG tau barrier, `AD OR = 0.11`) and `APOE3-Jacksonville` (`V236E`, `AD OR = 0.14`).

**Sample *APOE* Window & Tiered Output (`labs/releases/apoe-tiered-discovery-sweep.json`)**:
```json
{
  "sweep_id": "crv-labs-apoe-tiered-discovery-sweep-v1",
  "target_gene": "APOE", "cytogenetic_band": "19q13.32", "pleiotropy_entropy_bits": 2.3219,
  "zero_star_burnin_count": 3, "zero_star_empirical_reject_count": 2,
  "unpublished_1_to_3_star_calibration_count": 3, "published_4_to_5_star_discovery_count": 2,
  "exon4_window": { "window_id": "WIN-04-APOE-EXON4-CPG-G4", "gc_pct": 66.0986, "cpg_oe_ratio": 0.6145, "hurst_exponent": 0.7817, "g4hunter_motif_count": 56, "anomaly_z_score": 4.6399 }
}
```

---

[← Back to Home](Home) • [Architecture & Validation](Architecture-and-Validation)
