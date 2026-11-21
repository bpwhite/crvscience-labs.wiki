# Phylogenomics, Codon Selection & Molecular Clocks

[← Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) • [Home & Tool Navigator](Home)

`crvscience-labs` implements an end-to-end pure-Rust evolutionary inference stack—spanning nucleotide model selection (`modeltest`, `partitioned_modeltest`), maximum-likelihood tree search and model-matched `UFBoot2` (`tree-compare`), exact quartet multispecies coalescent species trees (`coalescent-compare`), Goldman–Yang codon selection (`selection-compare`), frameshift-aware pseudogene relaxation (`pseudo-loss` / `relax-compare`), discrete morphological tip-dating (`mk-compare`), Dayhoff-6/SR4 deep supermatrices (`rp16-compare`), constrained least-squares molecular clocks (`timetree-compare`), and coupled Metropolis–Hastings Bayesian Skyline MCMC (`mcmc-skyline`).

---

## 1. Tool `#2` — `modeltest`, `modeltest-compare` & `phylo-2x2-compare`

**Source module:** `src/modeltest.rs`
**Validation (`VAL-SET-002`):** Mean `Δln L = 0.0086` across 24 candidate models; `100%` top `BIC` and `AICc` family agreement; `14.3×` speedup vs. `jModelTest v2.1.9` / `PhyML v3.0`.

```bash
bio-suite modeltest --modeltest native
bio-suite modeltest-compare --out ../labs/releases/modeltest-calibration.json
bio-suite phylo-2x2-compare --out ../labs/releases/phylo-2x2-factorial.json
# Supported --modeltest backends: native | jmodeltest | iqtree
```

### 24-Model Evaluation, Padé Matrix Exponentials & Compositional Homogeneity Gate

- **Site-Pattern Compression & Linear-Algebra Core:** Compresses identical alignment columns into weighted site patterns, builds a fast starter guide topology, and evaluates `6` rate families (`JC`, `F81`, `K80`, `HKY`, `SYM`, `GTR`) × `4` among-site rate-heterogeneity schemes (`Uniform`, `+I`, `+G4`, `+I+G4`)—plus FreeRate `+R2`/`+R4` in downstream ML tree inference—using `[6/6]` Padé rational approximation for transition probability matrices `P(t) = exp(Q t)`.
- **Information-Theoretic Ranking & Compositional Gate:** Ranks every model simultaneously by log-likelihood (`ln L`), `AIC`, finite-sample `AICc`, `BIC`, `ΔBIC`, and Schwarz/Akaike model weights (`w_i`). Before trusting 4-state nucleotide matrices in deep or AT-rich studies, `RuNIE` tracks **Relative Composition Frequency Variability (`RCFV`)** across taxa (target clean post-recoding zone `RCFV ≤ 0.050`). Applying **`RY3`** (keeping Codon Pos 1 & Pos 2 in 4-state `ACGT` while collapsing Pos 3 transitions into 2-state purine/pyrimidine `{R, Y}`) routinely reduces compositional bias by `> 67%–92%` without erasing 1st/2nd-position signal.

Example ASCII model-ranking summary produced by native `ModelTest`:

```text
Rank | Model        |   k |      ln L |     AICc |      BIC | Delta BIC |  Weight w_i
-----+--------------+-----+-----------+----------+----------+-----------+------------
  1  | GTR+I+G4     | 119 | -28412.19 | 57065.04 | 57819.72 |    0.0000 |     0.9942
  2  | GTR+G4       | 118 | -28421.48 | 57081.59 | 57829.98 |   10.2600 |     0.0058
  3  | HKY+I+G4     | 115 | -28468.92 | 57170.39 | 57899.94 |   80.2200 |     0.0000
  4  | K80+G4       | 111 | -28601.14 | 57426.71 | 58130.94 |  311.2200 |     0.0000
  5  | JC69         | 109 | -29118.60 | 58457.53 | 59149.11 | 1329.3900 |     0.0000
```

---

## 2. Edge-Linked Partitioned `ModelTest` & Coverage Gates

**Source modules:** `src/partitioned_modeltest.rs`, `src/supermatrix_viz.rs`, `src/supervisor_study.rs`

Multi-compartment phylogenomic studies concatenate fast mitochondrial protein-coding genes, slower nuclear exons, and structural rRNAs with fundamentally distinct equilibrium base frequencies and rate heterogeneity. `run_partitioned_supermatrix_inference` replaces monolithic single-matrix concatenation with edge-linked proportional partitioning:

1. **8-Model Per-Locus BIC Selection (`CANDIDATE_MODELS`):** Scores `JC`, `K80+G4`, `HKY+F+I+G4`, `TN+F+I+G4`, `TIM2+F+I+G4`, `GTR+F+G4`, `GTR+F+I+G4`, and `GTR+F+R2` independently per locus `p`.
2. **Chernomor Edge-Linked Proportional Partition Rates:** Scales partition rates `r_p` proportionally across shared branch lengths subject to the global site-weighted constraint `(1 / L) Σ (L_p × r_p) = 1.0`.
3. **Stratified Within-Locus `UFBoot2`:** Resamples alignment columns strictly *within* each locus partition boundary `L_p` so bootstrap replicates preserve empirical locus proportions rather than resampling across heterogeneous partitions.
4. **Mandatory Supermatrix OTU Inclusion Gate (`passes_supermatrix_phylogram_coverage_gate`, `src/supervisor_study.rs`):** Any OTU entering concatenated ML phylograms, ModelTest, or LSD2 chronograms **MUST** meet BOTH:
   - `MIN_SUPERMATRIX_OTU_COVERAGE_RATIO = 0.80` (`valid_bases / total_supermatrix_cols ≥ 80.0%`), AND
   - `MIN_SUPERMATRIX_OTU_LOCI = 2` (`≥ 2` distinct loci containing `≥ 10` valid bases each).
   Single-locus barcodes (`COX1`-only) and sparse OTUs (`< 80%`) are excluded from concatenated trees—preventing missing-data blocks from distorting branch lengths (`3.5×–8.5×` asymmetry) or bootstrap support—while still entering per-locus `Quartet MSC` (`Figure 3`), `ABBA-BABA`, single-species skylines (`Figure 4`), and haplotype networks (`Figure 7`).

Representative `PartitionLocusInput` & `PerLocusModelTestSummary` JSON (`PREPRINT-30` / `VAL-SET-069`, 14 U.S. agricultural pest loci collapsing `RCFV` by `92.5%` from `0.0600` unrecoded to `0.0045` `RY3`):

```json
{
  "locus_input": {
    "locus_name": "CYP6_Clan3_CDS",
    "start_col": 14120,
    "end_col_excl": 15650,
    "num_sites": 1530
  },
  "per_locus_summary": {
    "locus_name": "CYP6_Clan3_CDS",
    "start_col": 14120,
    "end_col_excl": 15650,
    "length_bp": 1530,
    "winning_model": "GTR+F+R2",
    "runner_up_model": "GTR+F+I+G4",
    "delta_bic_vs_runner_up": 18.42,
    "rate_multiplier": 1.3840,
    "ln_l": -14218.7310,
    "bic": 29114.6820
  }
}
```

---

## 3. Tool `#3` — `tree-compare` (`bionj-nni-ml-tree`)

**Source module:** `src/tree_builder.rs` (`TreeBuilderMode::Native`, `NativeFast`, `IqTree`)
**Validation:** 54-taxon Gnathostomata vertebrate mitogenome benchmark (`100%` crown-clade recovery, Robinson–Foulds `RF = 0.039`, `12.4×` speedup vs. `IQ-TREE v2.4.0`).

```bash
bio-suite tree-compare --out ../labs/releases/tree-builder-calibration.json
# Supervisor / workflow selector flag: --tree-builder native | native-fast | iqtree
```

### 4-Stage ML Inference & Integrity Invariants (`infer_native_ml_tree_with_bootstrap`)

1. **Multi-Distance BIONJ Starter Pool:** Generates candidate starting topologies across multiple pairwise distance estimators (raw p-distance, JC69, K2P, LogDet-paralinear) to escape local BIONJ basins.
2. **Yang Discrete `Γ₄` & FreeRate `+R` Site Likelihoods:** Computes conditional likelihood vectors across 4 discrete gamma rate categories (`+G4`) or unconstrained FreeRate classes (`+R2`/`+R4`) plus invariant site proportions (`+I`).
3. **Inside-Outside Pulley Branch Optimization:** Sweeps root-away inside and tip-ward outside conditional partial likelihood arrays so single-edge Newton/Brent branch-length refinements evaluate in `O(patterns)` without full-tree re-pruning.
4. **Quartet-Polished NNI Search & Out-of-Sample RELL `UFBoot2`:** Evaluates Nearest-Neighbor Interchange swaps across internal edges, then computes Rayon-parallel bootstrap replicates under the **exact fitted `(Q, π, p_inv, rate_cats)`** and column-alphabet mode of the winning ML model:
   - **Recursive Post-Order Split Extraction (`extract_canonical_splits_from_ml_nodes`):** Always traverses from `root_id` recursively after Pulley NNI rotations (`sib_id` indices are not monotonic post-NNI).
   - **Symmetric Out-of-Sample RELL Without `w⁰` Memorization (`estimator_self_consistent == true`):** Prohibits unresampled `ref_nodes` seeding in `unique_trees` and bans mismatched `JC69` bootstraps or global `b = 0.5` binary saturation rescaling over mixed `RY3` supermatrices (where Pos 1–2 retain 4 states and only Pos 3 is binary).
NaN

---

## 4. Tool `#4` — `coalescent-compare` (`quartet-msc-coalescent`)

**Source module:** `src/coalescent.rs`
**Validation:** `1,064` gene trees across 3 cohorts (`100%` topology match, `RF = 0.0000`, quartet concordance `r = 1.000000` vs. `ASTRAL v5.7.8`).

```bash
bio-suite coalescent-compare --out ../labs/releases/coalescent-calibration.json
# Workflow flag: --coalescent native | astral
```

### Exact Quartet Tripartition DP, `LPP` & `ABBA-BABA` Introgression

1. **Unrooted Quartet Tripartition Counting:** Extracts the bipartite split set `B` induced across all resolved gene trees (`ParsedGeneTree`), computing exact quartet frequencies `(q₁, q₂, q₃)` per internal species-tree branch via tripartition intersections rather than heuristic sampling (`8.90M–11.44M` quartets solved in `42–121 ms` in Anopheles/Arthropod studies).
2. **Species-Tree Dynamic Programming Under ILS:** Maximizes cumulative quartet support across observed gene-tree tripartitions (ASTRAL exact constrained-search formulation).
3. **Coalescent Units & Bayesian Local Posterior Probabilities (`LPP`):** Transforms normalized quartet score `q₁` into internal coalescent branch lengths `d_CU = -ln[(3 / 2) × (1 - q₁)]` (`CoalescentBranchMetrics`) and computes Dirichlet-multinomial `LPP` support distinguishing real rapid radiations from gene-tree estimation error.
4. **`ABBA-BABA` `Patterson's D` Introgression Audit (`AbbaBabaTestRecord`):** Tests quartet asymmetry `(|q₂ − q₃|)` across focal `(((P₁, P₂), P₃), O)` combinations to separate true post-speciation introgression from symmetric incomplete lineage sorting (`q₂ ≈ q₃`).

Example multi-locus Newick gene-tree batch input & resulting Quartet MSC report summary:

```text
# Input: Per-locus ML Newick gene trees (18 loci example: mitogenome + nuclear orthologs)
((Outgroup_A:0.081,Taxon_B:0.044):0.029,(Taxon_C:0.018,Taxon_D:0.021):0.036);
((Outgroup_A:0.095,Taxon_C:0.031):0.012,(Taxon_B:0.039,Taxon_D:0.025):0.041);
```

```json
{
  "cohort_id": "COHORT-01-CARNIVORA-16LOCI",
  "gene_trees_count": 16,
  "normalized_quartet_score": 0.9642,
  "robinson_foulds_vs_astral": 0.0000,
  "mean_local_posterior_pp1": 0.9918,
  "mean_branch_length_cu": 1.8420,
  "abba_baba_patterson_d": 0.0412,
  "species_tree_newick": "((Outgroup_A:0.0,Taxon_B:1.421):1.842,(Taxon_C:0.0,Taxon_D:0.0):2.104);"
}
```

---

## 5. Tool `#5` — `selection-compare` (`goldman-yang-codon-beb`)

**Source module:** `src/codon_selection.rs`
**Validation:** 4 cohorts (`Carnivora COX1`, `Primate Lysozyme #1`, `HIVenvSweden V3`, `Haliotis Lysin PDB 1LIS`) — Goldman–Yang `ln L` `r = 0.999999` (`M0`/`M1a`/`M2a`/Branch), `100%` BEB positive-selection site parity vs. `PAML v4.10.10 codeml`.

```bash
bio-suite selection-compare --out ../labs/releases/codon-selection-calibration.json
# Workflow flag: --selection native | paml
```

### 61/60-State Codon CTMC & 4D-Grid Bayes Empirical Bayes (`BEB`)

- **Alphabet Support:** Evaluates both **61-state** standard universal nuclear codons (`GeneticCodeTable::Standard1`, 3 stops excluded) and **60-state** vertebrate mitochondrial codons (`UGA`→`W`, `AGA`/`AGG`→Stop, `AUA`→`M`) using `F3×4` codon equilibrium frequencies `π_j`, transition/transversion ratio `κ`, and nonsynonymous/synonymous rate ratio `ω = d_N / d_S`.
- **Nested Likelihood Ratio Tests (`2Δln L ~ χ²`):** Fits `M0` (single uniform `ω`), `M1a` (NearlyNeutral: `ω₀ < 1`, `ω₁ = 1`), `M2a` (PositiveSelection: `ω₀ < 1`, `ω₁ = 1`, `ω₂ > 1`), Branch 2-Ratio (`ω_fg` vs. `ω_bg`), and `RELAX` intensity parameter `k`.
- **10,000-Cell 4D Grid `BEB` (`M2a`):** Integrates site-class posterior probabilities over `(p₀, p₁, ω₀, ω₂)` grid priors without assuming fixed MLE hyper-parameters, emitting explicit `Pr(ω > 1)` posteriors (`≥ 0.95` and `≥ 0.99`).
- **Empirical Supervisor Use Cases:** Identifies xenobiotic insecticide-pocket adaptive residues (`CYP6CM1`, `CYP6P3`, `CYP6B1` `Phe116–Val363`), mammalian viral-entry receptor (`ACE2`) hotspots, and convergent echolocation motor substitutions in outer-hair-cell `SLC26A5` (*Prestin*, PDB anchor `PDB-SLC26A5-PRESTIN-3D`).

Representative 4D `BEB` positive-selection site output (`Pr(ω > 1) ≥ 0.95`):

| Codon Site | Consensus Residue | Structural / Functional Role | `Pr(ω > 1)` (`BEB`) | Posterior Mean `ω ± SE` | `PAML codeml` Parity |
| :---: | :---: | :--- | :---: | :---: | :---: |
| `116` | `F116` | *CYP6B1* / *CYP6* Substrate Recognition SRS-1 pocket | `0.9884` (`*`) | `3.142 ± 0.71` | Match (`abs(ΔPr) = 0.0002`) |
| `363` | `V363` | *CYP6B1* Heme-distal furanocoumarin contact (`abs(J) = 1.724`) | `0.9961` (`**`) | `3.890 ± 0.64` | Match (`abs(ΔPr) = 0.0001`) |
| `7` | `R7` | Echolocation *Prestin* (`SLC26A5`) / Sensory adaptation site | `0.9912` (`**`) | `4.051 ± 0.88` | Exact site recovery |

---

## 6. Tool `#16` — `pseudo-loss` & `relax-compare` (`macse-frameshift-relax`)

**Source modules:** `src/pseudo_loss_calibration.rs`, `src/pipelines.rs`
**Validation:** 12 vertebrate RefSeq cohorts (`120` sequences across `6` Dev + `6` Untouched Reserve sets): `100%` `!` frameshift & `*` stop recall/precision, `100%` AA column identity vs. `MACSE v2.07`, Branch 2-Ratio `ln L` `r = 1.0000`, `RELAX k` `MAE = 0.0033`, `12/12` (`100%`) classification concordance vs. `PAML v4.10.10 codeml`.

```bash
bio-suite pseudo-loss --out ../labs/releases/pseudo-loss-report.json
bio-suite relax-compare --out ../labs/releases/pseudo-loss-relax-calibration.json
```

### 3-Frame Frameshift Aligner, Homopolymer Filter & Relaxation Intensity `k`

1. **3-Frame Codon-to-AA Dynamic Programming (`FROZEN_FRAMESHIFT_PARAMS`):** Aligns intact CDS and decaying pseudogenes explicitly across reading-frame shifts, inserting **`!`** (`-1 bp` / `+1 bp`), **`!!`** (`-2 bp`), and **`*`** (in-frame internal stop codon) tokens instead of forcing naive frameshifted nucleotide gaps.
2. **Homopolymer Base-Call Artifact Gate (`is_in_homopolymer_5bp`):** Screens singleton `±1 bp` indels inside `≥ 5-bp` mono-nucleotide runs (e.g., Sanger/ONT homopolymer stutter). Intact housekeeping controls with singleton homopolymer artifacts (`DEV-06-ABCA4-HOMOPOLYMER-ARTIFACT`, `RES-05-GAPDH`, `RES-06-HBB`) are cleanly rescued from false pseudogene classification.
3. **Goldman–Yang Relaxation Intensity (`RELAX` `k`):** Evaluates `M0`, `Branch Neutral` (`ω_fg = 1.0`), and `Branch 2-Ratio` to estimate `k = ln(ω_fg) / ln(ω_bg)` (`k < 1.0` confirms relaxed purifying selection as `ω_fg → 1.0`). Empirical Dev/Reserve benchmarks cover vitamin C biosynthesis loss (`DEV-01-GULO`), urate oxidase (`UOX`), human loss-of-function protective drug targets (`ANGPTL3`, `CASP12`, `HSD17B13`), and edentulous cetacean enamel pseudogenes (`MMP20`, `ENAM`).

---

## 7. Tool `#17` — `mk-compare` (`mk-morpho-tip-dating`)

**Source modules:** `src/mk_morpho_calibration.rs`, `src/runie_tools.rs`
**Validation (`VAL-SET-006`):** `12` paleobiological & total-evidence clades (`6` Dev: Canidae, Theropoda–Aves, Tetrapodomorpha, Cetartiodactyla, Hominidae, Panarthropoda; `6` Reserve: Ursidae, Sphenisciformes, Equidae, Proboscidea, Crocodylomorpha, Angiospermae) — Dev `|Δln L_MK| = 0.0000`, Reserve `|Δln L_MK+ASC| = 0.0001` (`r = 1.0000`), `PIC LOO R² = 0.9990`, `12/12` (`100%`) topology concordance & homoplasy-trap rejection (`ZeroBeakerMkReject`), **`2,484.2×` speedup** vs. `IQ-TREE v2.4.0 -st MORPH` & `R ape::pic`.

```bash
bio-suite mk-compare --out ../labs/releases/mk-morpho-calibration.json
```

- **Stage-0 Invariant Column Filter:** Strips invariant outgroup columns *before* applying Lewis (2001) ascertainment bias conditioning (`+ASC`), preventing negative likelihood singularity traps.
- **`candle-core` Lewis `MK` / `MK+ASC` Pruning & Gavryushkina `FBD` Tip-Dating:** Computes symmetric *k*-state continuous-time Markov likelihoods (`P(t) = (1/k) + ((k − 1)/k) exp(-kμt / (k − 1))` / general eigensystems), applies Fossilized Birth–Death (`FBD`) diversification/sampling priors (`λ, μ, ψ, ρ`), and imputes continuous ancestral phenotypes via Garland & Ives (2000) Phylogenetic Independent Contrasts (`PIC`).

Sample discrete morphological NEXUS input snippet evaluated by `mk-compare`:

```text
#NEXUS
BEGIN DATA;
  DIMENSIONS NTAX=5 NCHAR=8;
  FORMAT DATATYPE=STANDARD SYMBOLS="012" GAP=- MISSING=?;
  MATRIX
    Eusthenopteron   00000000
    Tiktaalik        01101000
    Acanthostega     11111101
    Ichthyostega     11111211
    Tulerpeton       11212212
  ;
END;
```

---

## 8. Tool `#19` — `rp16-compare` (`universal-rp16-supermatrix`)

**Source modules:** `src/rp16_supermatrix_calibration.rs`, `src/runie_tools.rs`
**Validation (`VAL-SET-008`):** `12` deep phylogenomic supermatrix cohorts (including `Asgard`, `CPR`, `DPANN`, `Hyperthermophilic Bacteria`, `Rickettsiales/Mitochondria`, `Plastid`, `Microsporidia`, `Insect Endosymbiont`, `Metazoa`, `TACK`, plus `2` `0🧪` compositional controls) — `|Δln L_AA20| = 0.0000`, `|Δln L_Dayhoff6| = 0.0000`, `|Δln L_SR4| = 0.0000` (`r = 1.000000`), **`93.08%` compositional bias reduction**, `12/12` (`100%`) LBA reversal, **`630.9×` speedup** vs. `IQ-TREE v2.4.0`.

```bash
bio-suite rp16-compare --out ../labs/releases/rp16-supermatrix-calibration.json
```

- **16 Syntenic Ribosomal Proteins (`rpL2`..`rpS19`) & Physicochemical Recoding:** Concatenates conserved single-copy ribosomal subunits and automatically quantifies `GARP` (thermophilic GC-rich) vs. `FYMINK` (AT-rich endosymbiont/organellar) amino-acid compositional bias (`JSD` & `RCFV`). Collapsing 20 amino acids into **Dayhoff-6** (`[AGPST]`, `[DENQ]`, `[HKR]`, `[ILMV]`, `[FWY]`, `[C]`) or Susko–Roger **SR4** (`4` clusters) eliminates spurious Long-Branch Attraction grouping of *Rickettsiales*/mitochondria, *Microsporidia*, `CPR` bacteria, or `DPANN` archaea (suppressing LBA artifacts by `84.6% → 14.2%` in *Mito-Tier3* and `93.08%` average bias across `VAL-SET-008`).
- **Auxotrophy Screening:** Simultaneously tracks pathway completeness across de novo nucleotide, amino-acid, and cofactor biosynthesis operons (`CPR`/`DPANN` obligate symbionts vs. free-living archaea/bacteria).

---

## 9. Tool `#35` — `timetree-compare` (`TimeTreeLSD2`)

**Source modules:** `src/timetree_calibration.rs`, `src/runie_tools.rs`
**Validation (`VAL-SET-040`, `VAL-SET-041`, `VAL-SET-042`):** `12` multi-kingdom cohorts (`Formicidae`, `Gnathostomata`, `Cyanobacteria/Plastid`, `Angiospermae`, `Klebsiella ST258`, etc.) + 64-taxon Primate + 62-taxon Theropoda–Aves — `|Δt_node| = 0.0000 Ma` (`r = 1.0000`), `100.0%` 95%-CI overlap, **`13.29×` speedup** vs. `IQ-TREE v2.4.0 --date LSD2` & `SciPy SLSQP`.

```bash
bio-suite timetree-compare --out ../labs/releases/timetree-lsd2-relaxed-clock-calibration.json
```

### Active-Set QP Solver, Guardrails & Chronogram Export (`solve_native_lsd2_chronogram`)

- **Poisson-Overdispersed Active-Set QP (`LSD2` To et al., 2016):** Computes inverse-variance edge weights `w_i = L / (b_i + c / L)` (`c = 10.0`) and runs alternating Projected Gauss–Seidel / coordinate updates optimizing global rate `r = (Σ w_i b_i Δt_i) / (Σ w_i Δt_i²)` and internal node ages `t_u` subject strictly to `t_parent ≥ t_child` temporal precedence and multi-stratum fossil interval constraints `l_k ≤ t_k ≤ u_k`, paired with parametric Poisson-bootstrap `95%` credible intervals (`B = 60`–`200`) and autocorrelated log-normal clock smoothing.
- **Hard Guardrails Against Calibration & Length Traps:**
  - **Gate A (`Rejected_0Beaker_Uncalibrated_Rate_Time_Degeneracy`):** Rejects uncalibrated trees (`0` fossil/tip age anchors) where rate and absolute time are mathematically unidentifiable.
  - **Gate B (`Rejected_0Beaker_Inverted_Stratigraphic_Paradox`):** Rejects contradictory fossil bounds where `child_cal_min_ma > parent_cal_max_ma`.
  - **Minimum Alignment-Length Horizon (`≥ 1,000 bp` floor):** Multifactorial `N × L` sensitivity curves (`VAL-SET-055` / `PREPRINT-16` and multi-locus supervisor studies enforcing `≥ 1,050 bp` aligned core length) demonstrate that sub-kilobase alignments fail to constrain terminal branch variances under relaxed clocks, motivating the `≥ 1,000 bp` conserved alignment floor for publication-grade `TimeTreeLSD2` chronograms alongside stripping `5′/3′ UTR` overhangs (`< 5%` gaps) and banning asymmetric nuclear+mitogenome missing-data concatenation (`> 70%` missing padding inflates crown ages by `+70–95 Myr`).
- **Vector Chronogram SVG (`render_timetree_chronogram_svg`):** Exports clean horizontal-time `GTS 2020` geological-epoch SVG chronograms drawing two-sided `95% HPD` intervals (`ciMin < age < ciMax`) directly onto all `N − 1` internal vertices.

---

## 10. Tool `#36` — `mcmc-skyline` & Species-Specific Coalescent Skylines

**Source modules:** `src/mcmc_skyline.rs`, `src/anopheles_biosuite.rs`, `src/runie_tools.rs`
**Validation (`VAL-SET-056`, `057`, `058`, `059`, plus `PREPRINT-21`/`PREPRINT-26`):** `64`-taxon Hominin/Neanderthal (`#128`), `Coleoptera` (`#129`), `Primate` (`#130`), `Rodentia` (`#131`), `Rhinolophus` (`#132`), and `Anopheles` 12-PopSet (`64 spp.`) — trajectory `r ≥ 0.9966`, `100.0%` 95% HPD overlap across skyline epochs, `ESS ≥ 1,420`, **`7.4×–11.8×` speedup** vs. `BEAST v1.10.4`.

```bash
# Flagship 64-specimen Archaic Hominin & Neanderthal Population Crash calibration
bio-suite mcmc-skyline \
  --generations 25000 \
  --burnin-pct 20 \
  --work-dir runs/neanderthal_work \
  --out ../labs/releases/runie-mcmc-skyline-neanderthal-calibration.json

# Taxon-specific multi-PopSet skyline workflows:
bio-suite coleoptera-skyline   --out ../labs/releases/coleoptera-native-mcmc-skyline.json
bio-suite primate-skyline      --out ../labs/releases/primate-native-mcmc-skyline.json
bio-suite rodent-skyline       --out ../labs/releases/rodent-native-mcmc-skyline.json
bio-suite rhinolophus-skyline  --out ../labs/releases/rhinolophidae-native-astral-mcmc-skyline.json
bio-suite anopheles-biosuite   --out ../labs/releases/anopheles-global-radiation-native-biosuite.json
```

### Coupled Metropolis–Hastings Engine & Single-Species `PopSet` Discipline

1. **De Novo Felsenstein Likelihoods + Generalized Skyline `N_e(t)`:** Samples `12`-epoch piecewise-constant coalescent intervals `I_m(t) = Σ C(k, 2) Δt` jointly with uncorrelated log-normal relaxed-clock rates and `GTR+F+R4` transition scaling (discarding `20%` burn-in and monitoring `ESS` and Gelman–Rubin `R-hat`).
2. **Ancient-DNA Terminal Deamination & `RY3` Gate:** Masks `5′ C→T` and `3′ G→A` cytosine deamination overhangs and applies `RY3` third-codon recoding across deep/aDNA cohorts (`VAL-SET-056` Neanderthal alignment suppresses `RCFV` from `0.0486` to `0.0118` and quarantines the `Chr 5p13.3` `NT_006576.16` NUMT paralog at `D_ctx = 5.62 SD`).
3. **`100%` Single-Species Regional NCBI `PopSet` Rule (`N ≥ 30`):** Every skyline trajectory is restricted strictly to conspecific individuals (`N ≥ 30` isolates from a single species, drawn wherever available from one contiguous regional NCBI `PopSet` with recorded `/geo_loc_name`, `/country`, and `/lat_lon` metadata). Never pool distinct species into one coalescent skyline.
4. **Empirical Anchor Cohorts:**
   - **Neanderthal Crash (`VAL-SET-056`, `#128`):** `64` taxa / `80` NCBI records (`1,130,018 bp` raw; `87,227 bp` supermatrix = `17,235 bp` mitogenomes + `69,992 bp` 16 nuclear loci), resolving the 5-stage decline (`N_e = 14,062 → 3,143 [MIS 6] → 3,102 [Eemian] → 1,398 [MIS 4] → 587 [39.2 ka terminal extinction]`).
   - **`anopheles-biosuite` Global Radiation:** `64` malaria vector species across `18` loci (`11,436,768` quartets), `B = 1,000` `UFBoot2`, 4-family Goldman–Yang `d_N / d_S`, and `12` single-species `PopSet` skylines (`R1–R6` cross-regional `COX1` + `L1–L6` same-region West Africa & Yangtze multi-locus cohorts, `432` total isolates across `25,000` MCMC generations).

---

## 11. DNA Barcoding & Avian Systematics Workflows

**Source modules:** `src/agent.rs`, `src/avian_systematics.rs`, `src/phylo.rs`

```bash
# DNA barcoding K2P distance matrix, NJ/UPGMA consensus, and barcode gap discovery
bio-suite agent coi-barcode-cluster --aligner native
bio-suite agent coi-barcode-cluster --aligner mafft

# Avian multi-subunit rDNA (16S, 18S, ITS1–5.8S–ITS2, 28S) systematics sweep
bio-suite avian-sweep --out ../labs/releases/avian-systematics-sweep.json
```

- **`coi-barcode-cluster` (`run_coi_barcode_cluster_agent_with_mode`):** Fetches or replays the cached `16`-specimen, 4-family Carnivora `COX1` panel (`CARNIVORA_COI_PANEL`), aligns via `gotoh-msa` (`--aligner native`) or `*MAFFT` (`--aligner mafft`), computes `K2P`/`TN93` pairwise distance matrices and Neighbor-Joining/UPGMA bootstrap trees, and evaluates intraspecific vs. interspecific barcode gaps (also serving as the active `abgd-compare` calibration harness).
- **`avian-sweep` (`run_avian_tiered_systematics_sweep`):** Benchmarks evolutionary distance separation and taxonomic resolution across avian mitochondrial `16S`, nuclear `18S`, anchored `ITS1–5.8S–ITS2`, and `28S` rDNA tiers.
