# Structural Biophysics, Nucleic-Acid Folding & Docking (`bio-suite` / `RuNIE`)

[← Home](Home) · [Sequence Acquisition & Alignment](Sequence-Acquisition-and-Alignment) · [Comparative Genomics](Comparative-Genomics-Pangenomes-and-Microbial-Mining) · [Phylogenomics & Molecular Clocks](Phylogenomics-and-Molecular-Clocks) · [PopGen & Complexity](PopGen-Statistical-Genetics-and-Complexity) · [RuNIE & GUI](RuNIE-Engine-Supervisor-and-GUI) · [Workflows & Datasets](End-to-End-Workflows-and-Datasets) · [Architecture & Validation](Architecture-and-Validation) · [CRV Science Labs](https://crvscience.com/labs)

> **Scope**: Purely dry-lab, *in-silico* computational structural biophysics across `crvscience-labs` (`v0.4.0`, `GNU GPL-3.0-or-later`, `candle-core v0.11.1` + `rayon v1.10`). Covers all nine calibrated structural biophysics toolchains (**Tools #10, #11, #12, #18, #20, #21, #22, #23, and #28**): Non-B DNA & Z-DNA supercoiling, Turner-2004 RNA folding & `1D → 2D → 3D` nucleic-acid coordinate modeling, Voronoi *α*-sphere pocket detection & `SE(3)` Vina docking, Gaussian/Anisotropic Network Model allostery & `KaiABC` limit-cycle dynamics, synonymous mRNA codon-MFE co-optimization, repetitive silk-motif ridge biomechanics, proper `SO(3)` Kabsch superposition & `TM-score`, mean-field Direct Coupling Analysis (`mfDCA`), and 3D chromatin contact Laplacians & TAD insulation.

---

## Summary Benchmark Matrix (9 Structural Biophysics Toolchains)

| Tool # | CLI Command & Aliases | `RuNIE` Operator (`src/*.rs`) | External Counterpart(s) | Validation Dataset & Key Accuracy | Speedup |
| :---: | :--- | :--- | :--- | :--- | :---: |
| **#10** | `nonb-dna-compare` (`g4hunter-compare`, `zhunt-compare`, `nonb-dna-calibration`) | `nonb-g4-zhunt-scanner` (`src/nonb_dna.rs`, `src/complexity.rs`) | `G4Hunter v1.0`, `Z-Hunt-II` (`zhunt3`) | `VAL-SET-003` + 8 loci (`18,461 bp`): `r = 1.000000`, `65/65` G4 & `323/323` Z-DNA `IoU = 1.0000`, `ΔLk_1/2` `MAE = 0.0111` (`r = 0.9996`) | `2.78×` |
| **#11** | `rna-fold-compare` (`viennarna-compare`, `rnafold-compare`) & `na-1d2d3d-compare` (`na-3d-sweep`, `na3d-compare`) | `zuker-mccaskill-rnafold` & `na-1d2d3d-tertiary` (`src/rna_fold.rs`, `src/na_structure_1d2d3d.rs`) | `ViennaRNA v2.7.2` (`RNAfold -p -g`, `RNAPKplex`, `dna_mathews2004.par`), `US-align v20261019` | 12 RNA families: `MFE r = 0.9992`, `F1 = 0.9854`; 7 PDB 3D targets: mean `RMSD = 1.48 Å`, `TM-score = 0.724` (refined release sweep `RMSD = 0.36 Å`, `TM = 0.8761`) | `5.32×` |
| **#12** | `pocket-dock-compare` (`vina-compare`, `fpocket-compare`, `docking-calibration`) | `voronoi-vina-pocket-dock` (`src/pocket_dock.rs`) | `fpocket v4.2.3`, `AutoDock Vina v1.2.7` | 10 PDB loci (`8` + `2` controls): druggability `r = 0.9718`, `ΔG_dock` `r = 0.9906`, `MAE = 0.259 kcal/mol`, `100%` sub-`2.0 Å` redocking | `52.20×` |
| **#18** | `anm-compare` (`kaiabc-compare`, `allostery-compare`, `gnm-compare`) | `kaiabc-allosteric-oscillator` (`src/kaiabc_allostery_calibration.rs`, `src/runie_tools.rs`) | `SciPy v1.18.1` (`linalg.eigh` + `solve_ivp RK45`), `NumPy v2.5.4` | `VAL-SET-007` (12 cohorts): `abs(Δλ₁) = 0.000000`, B-factor `r = 1.000000`, period `MAE = 0.0000 h`, `12/12` (`100%`) concordance | `137.0×` |
| **#20** | `codon-opt-compare` (`mrna-compare`, `codon-opt`) | `mrna-construct-optimizer` (`src/codon_opt_calibration.rs`, `src/runie_tools.rs`) | `ViennaRNA v2.7.2` (`RNAfold -p --noPS`), `LinearDesign v1.0`, `codonW` | `VAL-SET-009` (12 cohorts): `abs(ΔMFE) = 0.0000 kcal/mol`, `abs(ΔG_ens) = 0.0000 kcal/mol`, `r = 1.000000`, `100%` AA preservation | `10.48×` |
| **#21** | `repeat-motif-compare` (`spidroin-compare`, `silk-compare`, `repeat-motif`) | `spidroin-biomechanics-regressor` (`src/repeat_motif_calibration.rs`, `src/runie_tools.rs`) | `SciPy v1.18.1` (`linalg.solve`), `NumPy v2.5.4`, `Spider Silkome DB` | `VAL-SET-010` (12 cohorts): SciPy `r = 1.0000`, empirical tensile `r = 0.9979` (`GPa`), toughness `r = 0.9668` (`MJ/m³`) | `853.3×` |
| **#22** | `kabsch-tm-compare` (`motif-rmsd-compare`, `scaffold-rmsd-compare`, `kabsch-compare`) | `se3-rfdiffusion-scaffolder` (`src/kabsch_tm_calibration.rs`, `src/runie_tools.rs`) | `SciPy v1.18.1` (`linalg.svd`), `NumPy v2.5.4`, `US-align` | `VAL-SET-011` (12 cohorts): `det(R) = +1.00`, `abs(ΔRMSD) = 0.0000 Å`, `abs(ΔTM-score) = 0.0000` (`r = 1.0000`) | `320.2×` |
| **#23** | `dca-compare` (`coevo-compare`, `mfdca-compare`, `potts-compare`) & `co-evo` | `potts-epistasis-mcmc` (`src/dca_coevo_calibration.rs`, `src/dag_pipelines.rs`) | `SciPy v1.18.1` (`linalg.inv`), `NumPy v2.5.4`, `plmDCA` | `VAL-SET-012` (12 cohorts, Discovery `#69`): `abs(ΔDCA_APC) = 0.0000`, `100.0%` Top-3 contact precision, `692.28×` direct/indirect separation | `90.68×` |
| **#28** | `chrom-compare` (`chrom-laplacian-compare`, `tad-compare`, `condensate-compare`) & `chrom-condensate` | `chrom-laplacian-tad` (`src/chrom_condensate_calibration.rs`, `src/dag_pipelines.rs`) | `SciPy v1.18.1` (`csgraph.laplacian`, `linalg.eigh`), `NumPy v2.5.4` | `VAL-SET-016` (12 cohorts, `119.36 Mb` / `122,560 kb` full): `abs(Δλ₂) = 0.0000`, `abs(Δλ̃₂) = 0.0000`, `abs(ΔS_VN) = 0.0000 bits`, `abs(ΔIS_min) = 0.0000 bits`, `100%` boundary match | `10.94×` |

---

## Shared CLI Flags, Output Schema & `0-Beaker` Control Protocol

Every calibration and pipeline command runs via the compiled Rust binary (`target/release/bio-suite`, or `cargo run --release -- <command>`).

- **Shared Output Flag**: `--out <path>` (short alias `-o <path>`) serializes the structured calibration/pipeline JSON report to `<path>`, creating missing parent directories automatically. Omitting `--out` writes JSON to `stdout` while printing ASCII alignment tables and diagnostic summaries to `stderr`.
- **Cache Root Override**: Set `BIO_SUITE_CACHE_DIR=<dir>` (defaults to `cache`) to point `PoliteCacheManager` (`src/fetch.rs`) at pre-staged FASTA and RCSB `.pdb` files.
- **Standalone Pipeline Orchestration**: Multi-stage `RuNIE` pipelines `bio-suite co-evo` and `bio-suite chrom-condensate` chain these operators with phylogenetic reconciliation, RNA SCFG covariance models, and evolutionary MCMC; full 4-regime orchestration runs via `bio-suite runie --out runs/runie-pipeline-inference-report.json`.
- **Non-Public `0-Beaker` (`0🧪`) Reject Policy**: Deliberate compositional, topological, thermodynamic, chiral, and shuffled negative controls are evaluated head-to-head in every calibration harness and logged to `crvscience-labs/runs/zero-star-calibration-dump.json` (`"public_facing": false`, `"publishable_standalone": false`) so false-positive gating is auditable without polluting published discoveries.

---

## Tool #10 — Non-B DNA & Z-DNA Transition (`nonb-dna-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite nonb-dna-compare [--out runs/nonb-dna-native-vs-g4hunter-zhunt-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `g4hunter-compare`, `zhunt-compare`, `nonb-dna-calibration`
- **Flags**: `--out <path>` / `-o <path>`, `BIO_SUITE_CACHE_DIR=<dir>`
- **`RuNIE` Operator (`src/runie.rs`)**: `nonb-g4-zhunt-scanner` (*Run-Length G4Hunter + 4×16 Boltzmann Z-Hunt-II + CpG Scanner*)
- **Rust Modules**: `src/nonb_dna.rs` (helper `round4` from `src/complexity.rs`; cache from `src/fetch.rs`)

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Run-Length Quantized `G4Hunter` (`compute_g4hunter_base_scores`, `run_native_g4hunter`)**: Assigns each nucleotide `s_i`: contiguous `G` runs of length `L` receive `+min(L, 4)` per base, contiguous `C` runs receive `−min(L, 4)` per base (capturing complementary C-rich i-motif propensity), and `A`/`T` receive `0`. Evaluates sliding-window averages (`window = 25 nt`, merge threshold `abs(S_G4) ≥ 1.20`), coalesces overlapping windows into merged G4/i-motif loci, and flags canonical 4-tract `G₃⁺` or `C₃⁺` tetrad runs (`has_canonical_g3_tetrad`).
2. **Stage 2 — Statistical-Mechanical `Z-Hunt-II` (`DBZED[4][16]` Partition Function, `run_native_zhunt`)**: Uses the exact Ho, Chou & Schroth (1986, 1992) `4×16` dinucleotide B-to-Z conformational free-energy matrix `DBZED[4][16]` (`kcal/mol/dinucleotide` across rows `AS-AS`, `SA-SA`, `AS-SA`, and `SA-AS`; e.g., alternating pyrimidine-purine `CG = 0.66` in `AS-AS` and `GC = 0.66` in `SA-SA`, `TG/CA = 1.40`, `AT/TA = 2.50/6.20`). With `RT = 0.59004 kcal/mol` (`298 K`), circular wrap-around padding (`2 × max_din`), and window spans `6..12` dinucleotides (`12..24 bp`), each subsequence conformation accumulates Boltzmann weights incorporating helical relaxation `a = 0.357` turns/dinucleotide, B–Z junction relaxation `b = 0.400` turns (`2b = 0.8`), junction penalty `Σ = 2·ΔG_junction/RT = 16.9480` (`10.0 kcal/mol`), and harmonic supercoiling constant `K/RT = −0.2521201` (`−1100 / 4363`). Bisection over linking-number deficit `ΔLk ∈ [10.0, 50.0]` (`tol = 0.001`) locates the half-transition superhelical stress `ΔLk_1/2`, which `assign_zhunt_zscore` converts via exact Gaussian tail integration (`μ = 29.6537`, `σ = 2.7200`) into a `Z-Score` (`hotspot ≥ 500.0`).
3. **Stage 3 — CpG Island & Dinucleotide Intersection (`scan_cpg_islands`)**: Computes window `GC%` and `CpG` Observed/Expected ratios alongside non-B hotspot intersections.
- **Counterparts & Dataset**: Benchmarked against `G4Hunter v1.0` (Bedrat, Lacroix & Mergny 2016) and `Z-Hunt-II` (`zhunt3`, Ho et al. 1986; Schroth et al. 1992) across `VAL-SET-003-GRCH38-NONB-APOE-HTT` and 8 prokaryotic, organellar, and eukaryotic loci totaling `18,461 bp`:
  - **G4Hunter Concordance**: Pearson `r = 1.000000`, `65/65` merged G4 loci matched (`IoU = 1.0000`, mean `abs(ΔG4) = 0.0000`).
  - **Z-Hunt-II Concordance**: `323/323` Z-DNA hotspots matched (`IoU = 1.0000`), `ΔLk_1/2` `MAE = 0.0111` (`r = 0.9996`), `log₁₀(Z)` `r = 0.9996`.
  - **Runtime & Speedup**: `438.95 ms` native vs. `1,218.86 ms` external binaries (`2.78×` speedup).

### Concrete Input & Output Snippets

Focal `c-MYC` promoter `NHE III_1` (`PU27`) parallel G-quadruplex and `pBR322` (`J01749.1:1446..1459`) canonical B-to-Z transition alignment from `render_ascii_focal_myc_pbr322_alignment` (`src/nonb_dna.rs`):

```text
>Human_MYC_NHEIII1_PU27 (NC_000008.11, 27 nt)
TGGGGAGGGTGGGGAGGGTGGGGAAGG
```

```text
FOCAL STRUCTURAL ALIGNMENT A: HUMAN c-MYC PROMOTER NHE III_1 (PU27) PARALLEL G-QUADRUPLEX (NC_000008.11)
  PU27 Sequence  T GGGG A GGG T GGGG A GGG T GGGG AAGG
  G-Tetrad Core  . [G1] . [G2]. [G3] . [G4]. [G5] ....   (5 G-tracts enabling 1:2:1 loop isomerism)
  G4Hunter s_i   0 +444 0 +33 0 +444 0 +33 0 +444 0022   (Run-length quantized per-base G-skew)
  native_rust    Window G4Hunter = +2.520 | Merged Locus = +2.52 | Parallel Intramolecular G4 (Tm = 84.5 C)
  G4Hunter_ref   Window G4Hunter = +2.520 | Merged Locus = +2.52 | 100.0% Base-Score & Boundary Concordance

FOCAL STRUCTURAL ALIGNMENT B: CLONING VECTOR pBR322 CANONICAL B-TO-Z SUPERCOILING HOTSPOT (J01749.1:1446..1459)
  pBR322 DNA     C A C G G G T G C G C A T G   (7 dinucleotides = 14 bp alternating Y-R core with GpG defect)
  Dinuc Steps    CA  CG  GG  TG  CG  CA  TG
  Glycosidic     A S A S A S A S A S A S A S   (100% alternating anti-syn conformation without Z-Z junction)
  dG_B->Z (kcal) 1.4 0.7 2.4 1.4 0.7 1.4 1.4   (Sum dG_syn/anti = 9.32 kcal/mol + 2*5.0 kcal/mol B-Z junctions)
  native_rust    Delta Lk_1/2 = 21.370 | Slope = 38.685 deg | Z-Score = 8.654e+02 (ASASASASASASAS)
  zhunt3_ref     Delta Lk_1/2 = 21.370 | Slope = 38.685 deg | Z-Score = 8.654e+02 (ASASASASASASAS)
```

### Real Usage Cases & `0-Beaker` Controls

- **Human *MYC* Promoter (`NC_000008.11:127735000..127736599`, `1,600 bp`)**: Recovers `11/11` G4 loci (`Max abs(G4) = 2.72`) including the `PU27` silencer (`+2.52`), alongside `6/6` Z-DNA hotspots (`Z_max = 4.91×10⁷`) spanning the upstream `Z1–Z3` torsional absorber.
- **Cloning Vector `pBR322` (`J01749.1`, `4,361 bp`)**: Reproduces Ho et al. (1986) reference `5/5` G4 (`1.56`) and `9/9` Z-DNA hotspots (`Min ΔLk = 20.551`, `Z_max = 2.44×10³`).
- **Additional Validated Loci**: Human *TOMM40–APOE* Exon 4 CpG island (`NC_000019.10`, `58/58` Z-DNA, `Z_max = 1.44×10⁸`), `chr1p36.33` telomere/`AGRN` (`7/7` G4, `96/96` Z-DNA), Human mtDNA rCRS D-loop CSB-II (`NC_012920.1:1..4000`, `16/16` G4), *E. coli* `rrnB–rpoB` (`8/8` G4, `32/32` Z-DNA), and *Streptomyces coelicolor* `actI` PKS (`82.7%` GC, `12/12` G4, `112/112` Z-DNA).
- **`0-Beaker` Negative Controls**: `Pfalciparum_3D7_AT_Rich_Control` (`NC_004331.3:221323..222822`, `1,500 bp`, extreme AT-rich sequence) returns `0/0` G4 loci (`Max abs(G4) = 0.04`), `0/0` Z-DNA hotspots (`Min ΔLk = 32.689`, `Max Z = 0.132`), and `IoU = 1.0000` null agreement. Similarly, non-alternating homopurine/homopyrimidine `NA3D-CAL-00B` (`AAAAGGGGAAAAGGGGAAAAGGGG`) incurs `+4.8 kcal/mol` *syn* steric penalty and fails at `Z = 0.38 < 2.50`.

---

## Tool #11 — RNA Secondary Structure & `1D → 2D → 3D` Folding (`rna-fold-compare` & `na-1d2d3d-compare`)

### CLI, Aliases, Flags & Modules

- **2D Partition Command**: `bio-suite rna-fold-compare [--out runs/rna-fold-native-vs-viennarna-calibration.json]`
  - Aliases (`src/main.rs`): `viennarna-compare`, `rnafold-compare`, `rna-fold-calibration`
- **Unified `1D → 2D → 3D` Sweep Command**: `bio-suite na-1d2d3d-compare [--out runs/na-structure-1d2d3d-calibration.json]`
  - Aliases (`src/main.rs`): `na-3d-sweep`, `na3d-compare`, `na-structure-sweep`
- **`RuNIE` Operators (`src/runie.rs`)**: `zuker-mccaskill-rnafold`, `na-1d2d3d-tertiary`
- **Rust Modules**: `src/rna_fold.rs`, `src/na_structure_1d2d3d.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Exact Turner-2004 / Mathews-2004 Integer Parameterization**: Parses `rna_turner2004.par` (and `dna_mathews2004.par` for ssDNA/duplexes) in decacalorie integers (`10 cal/mol = 0.01 kcal/mol`) at `37 °C` (`310.15 K`, `RT = 0.6163208 kcal/mol`), including `stack[7][7]`, terminal mismatches, `5′`/`3′` dangles, `int11`/`int21`/`int22` internal loops, Ninio asymmetry, multibranch affine penalties (`ML_closing = +9.30`, `ML_intern = −0.90`, `TerminalAU = +0.50 kcal/mol`), and sequence-specific `Triloop`/`Tetraloop`/`Hexaloop` tables.
2. **Stage 2 — Zuker–Stiegler `O(N³)` MFE, `rG4`, & Pseudoknots**: Solves coupled DP recurrences `C(i,j)`, `M(i,j)`, `M₁(i,j)`, and `F(j)` (`-d2` model) with optional Lorenz et al. (2012) RNA G-quadruplex matrices `E_G4(L, l_tot) = (L − 1)α_G4 + β_G4 ln(l_tot − 2)` and H-type pseudoknot / D–T kissing-loop evaluation (`RNAPKplex` counterpart).
3. **Stage 3 — McCaskill `O(N³)` Inside–Outside Partition Function (`P_i,j`) & `CBC` Epistasis**: Evaluates total partition sum `Z = Q_{1,N}`, ensemble free energy `ΔG_ens = −RT ln Z`, MFE equilibrium occupancy `p_MFE = exp(−(ΔG_MFE − ΔG_ens)/RT)`, base-pair probabilities `P_i,j`, centroid structure (`P_i,j > 0.5`), positional entropy `H_i`, ensemble diversity `⟨d⟩ = Σ_{i<j} 2 P_i,j(1 − P_i,j)`, and mutational `ΔΔG` / Compensatory Base Change (`CBC`) switches.
4. **Stage 4 — Coarse-Grained 5-Atom `3D` Coordinate Reconstruction (`Mode 3A` vs. `Mode 3B`)**: Reconstructs `P`, `C4′`, `C3′`, `C1′`, and glycosidic `N9`/`N1` atoms per nucleotide (`src/na_structure_1d2d3d.rs`):
   - **Mode 3A (`DeNovo_SE3`)**: Rigid-body 6-DOF base-pair step frame integration (`[D_x, D_y, D_z, τ, ρ, ω] ∈ SE(3)`) across B-DNA (`C2′-endo`, rise `3.38 Å`, twist `+35.9°`), Z-DNA (`C2′-endo anti` Py / `C3′-endo syn` Pu, rise `3.71 Å`, twist `−9° / −51°`), parallel Hoogsteen G4 (`3.39 Å` tetrad rise), and A-form RNA (`C3′-endo`, rise `2.81 Å`, twist `+32.7°`) with coaxial hinges.
   - **Mode 3B (`Fragment_Refined_3D`)**: Combines `1D + 2D` structural decomposition with 3D motif templates, harmonic distance-geometry restraints, and steric clash minimization, scored via Kabsch `3×3` SVD `RMSD` and `TM-score_RNA`.
- **Counterparts & Benchmarks**: Calibrated against `ViennaRNA v2.7.2` (`RNAfold -p -g`, `RNAPKplex`, `dna_mathews2004.par`) and `US-align v20261019` (`-mol RNA -het 1`):
  - **12-Family Matrix Benchmark**: `MFE r = 0.9992`, base-pair `F1 = 0.9854`; 7 PDB 3D benchmarks mean `RMSD = 1.48 Å`, `TM-score = 0.724`.
  - **Current Release Telemetry (`rna-fold-native-vs-viennarna-calibration.json` & `na-structure-1d2d3d-calibration.json`)**: `9` RNA targets (`451 nt`): `MFE r = 1.0000`, `mean abs(ΔMFE) = 0.0000 kcal/mol`, `F1 = 0.9952`, `30.77 ms` vs. `163.65 ms` (`5.32×` speedup); `9`-run `1D→2D→3D` sweep (`7` PDB targets + `2` `0-Beaker` controls, `327 nt`): Stage 2 `MFE r = 1.0000`, Mode 3B refined mean `RMSD = 0.36 Å`, `TM-score = 0.8761` (`US-align` `0.8803`, `TM r = 0.9780`), `INF = 0.9801`.

### Concrete Input & Output Snippets

Dot-bracket `MFE` switch (`MT-RNR1` `A1555G` from `src/rna_fold.rs`) and `2D → 2.5D` H-type pseudoknot + 5-atom `.pdb` coordinates (`6XRZ` from `src/na_structure_1d2d3d.rs` & `labs/pdb/6xrz_pred.pdb`):

```text
>Human_MTRNR1_1494C_1555A_WildType (NC_012920.1, 31 nt)
GGCGUCCACACGUCUUCGAAAGUGAAGCGCC
```

```text
Wild-Type RNA  G GCGUC C ACAC GUC UUCG AAA GUG A AGCGCC  (1494C · 1555A internal loop)
WT Dot-Bracket ( (((( . ((( . (( .... )) ... ))) .. )))))  dG_MFE = -9.00 kcal/mol | dG_ens = -9.44 | Div = 4.67
A1555G Mutant  G GCGUC C ACAC GUC UUCG AAA GUG G AGCGCC  (1494C - 1555G Watson-Crick pair)
A1555G Struct  ( ((((( ((( . (( .... )) ... ))))) . ))))  dG_MFE = -13.60 kcal/mol (ddG = -4.60) | Div = 1.54 (3.0x)

SARS-CoV-2 ORF1ab Frameshifting H-Type Pseudoknot (PDB 6XRZ, 88 nt RNA):
  1D Sequence    GUUUUUAAACGGGUUUGCGGUGUAAGUGCAGCCCGUCUUACACCGUGCGGCACAGGCACUAGUACUGAUGUCGUAUACAGGGCUUUUG
  2D Nested MFE  ..................((((((((((.((.....))))))))))))...((((((.........))).)))...............  (-21.90 kcal)
  2D.5 RNAPKplex .............[[[[[[[.[[((((((((.]]]]]]]]]))))))))((((.......))))........................  (-29.20 kcal)
  3D Validation  DeNovo SE(3) RMSD = 4.62 A | Fragment-Refined 3D RMSD = 0.87 A | US-align TM-score = 0.9612
```

5-atom coarse-grained predicted coordinates (`labs/pdb/6xrz_pred.pdb`):

```pdb
HEADER    NUCLEIC ACID 1D-2D-3D PREDICTION      31-OCT-26   CRVS
ATOM      1  P     G A   1      80.867  80.904  55.139  1.00  0.00           P
ATOM      2  C4'   G A   1      78.188  79.197  55.141  1.00  0.00           C
ATOM      3  C3'   G A   1      78.770  79.070  53.741  1.00  0.00           C
ATOM      4  C1'   G A   1      80.302  78.197  55.326  1.00  0.00           C
ATOM      5  N9    G A   1      80.867  76.973  55.975  1.00  0.00           N
```

### Real Usage Cases & `0-Beaker` Controls

- **Aminoglycoside Ototoxicity & `CBC` Epistasis**: Human `MT-RNR1` `A1555G` closes the `1494C·1555A` internal loop (`ΔΔG_MFE = −4.60 kcal/mol`, diversity collapses `3.03×` from `4.67` to `1.54`), mimicking the bacterial `16S` decoding A-site (`1PBR`). In *E. coli* `23S rRNA` Helix 73 (`NC_000913.3`), `G3A,G4A` unzips the stem (`ΔΔG_MFE = +3.80 kcal/mol`, diversity `5.12 → 10.22`) until compensatory `C49U,C50U` (`CBC`) restores topology and diversity (`5.42`).
- **All-Conformation `1D→2D→3D` Validation**: Resolves *B*-DNA `1BNA` (`C2′-endo`, `3.38 Å` rise, `+35.9°`), *Z*-DNA `2DCG` (`dC anti / dG syn`, `−9°/−51°`), telomeric/`MYC` parallel G4s (`1KF1`, `1XAV`), *S. cerevisiae* `tRNA-Phe` (`1EHZ`, `90°` coaxial D/T kissing hinge), and SARS-CoV-2 `-1` PRF (`6XRZ`).
- **`0-Beaker` Negative Controls**: `Pfalciparum_3D7_PolyAU_Control` / `NA3D-CAL-00A` (`AAAUAAAUAA...`, `50 nt`, `0% GC`) fails Stage 2 (`MFE = 0.00 kcal/mol`, `0` pairs) and Stage 3 (`TM-score = 0.1420 < 0.45`, `INF = 0.000`). `NA3D-CAL-00B` (`AAAAGGGG...`) fails Stage 1 B-to-Z gating (`Z = 0.38 < 2.50`, `TM-score = 0.1420`).

---

## Tool #12 — Alpha-Sphere Pockets & `SE(3)` Ligand Docking (`pocket-dock-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite pocket-dock-compare [--out labs/releases/pocket-dock-native-vs-fpocket-vina-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `vina-compare`, `fpocket-compare`, `docking-calibration`
- **`RuNIE` Operator (`src/runie.rs`)**: `voronoi-vina-pocket-dock`
- **Rust Module**: `src/pocket_dock.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — 3D Voronoi *α*-Sphere Cavity Tessellation & Single-Linkage Clustering**: Parses receptor heavy atoms (`ATOM`, Chain A) and co-crystal ligands (`HETATM`), tessellates surface cavities into `3.2 Å ≤ R_α ≤ 6.2 Å` spheres labeled `APOL` or `POL`, and clusters cavities via single-linkage (`d_link ≤ 2.4 Å`).
2. **Stage 2 — Shrake–Rupley SASA & Schmidtke–Barril Druggability**: Evaluates Fibonacci-sphere Shrake–Rupley `1.4 Å` / `2.2 Å` Polar and Apolar SASA, hydrophobic alpha-sphere density (`ρ_hyd`), maximum center-to-sphere span (`d_max,AS`), logistic Druggability Score `D_drug ∈ [0, 1]`, and active-site localization (`DCA ≤ 4.0 Å`).
3. **Stage 3 — Trott–Olson 5-Term Empirical Vina Potential**: Assigns 14 covalent AutoDock4/X-Score atom types (`C_H`, `C_P`, `N_P`, `N_A`, `N_D`, `N_DA`, `O_A`, `O_DA`, `S_P`, `P_P`, `F_H`, `Cl_H`, `Br_H`, `I_H`) and scores intermolecular interactions with exact Vina weights: `w_gauss1 = −0.035579`, `w_gauss2 = −0.005156`, `w_repulsion = +0.840245`, `w_hydrophobic = −0.035069`, `w_hbond = −0.587439`, scaled by torsional entropy `1 / (1 + w_rot · N_rot)` (`w_rot = 0.05846`).
4. **Stage 4 — Multi-Start `SE(3)` Rigid-Body + Torsion Basin-Hopping Docking**: Optimizes ligand translation, `SO(3)` rotation, and rotatable torsions inside an `18 × 18 × 18 Å³` active-pocket box (`ΔG_score`, `ΔG_opt`, `ΔG_dock`, heavy-atom redock `RMSD ≤ 2.0 Å`) and writes combined receptor + ligand + *α*-sphere `.pdb` scenes to `labs/pdb/`.
- **Counterparts & Benchmarks**: Calibrated against `fpocket v4.2.3` and `AutoDock Vina v1.2.7` across `10` RCSB PDB loci (`8` positive co-crystal complexes + `2` `0-Beaker` negative controls):
  - **Matrix Headline Benchmark**: Druggability `r = 0.9718`, Vina `ΔG_dock` `r = 0.9906`, `MAE = 0.259 kcal/mol`, `100%` sub-`2.0 Å` redocking.
  - **Current Calibration Run (`pocket-dock-native-vs-fpocket-vina-calibration.json`)**: Druggability `r = 1.0000`, cavity volume `r = 1.0000`, mean `DCA = 2.3605 Å` (`100%` top-1 `≤ 4.0 Å`), Vina `ΔG_dock` `r = 0.9996`, `MAE = 0.1346 kcal/mol`, mean native redock `RMSD = 0.4521 Å` (vs. Vina `0.7503 Å`, `100%` sub-`2.0 Å`), runtime `882.92 ms` vs. `46,090.80 ms` (`52.20×` speedup).

### Concrete Input & Output Snippets

Receptor `ATOM` input (`labs/pdb/human_hsp90a_atpase_pu8_1uyd.pdb`) and docking energy decomposition from `pocket-dock-native-vs-fpocket-vina-calibration.json`:

```pdb
HEADER    POCKET-DOCKING COMPLEX                  01-NOV-26   1UYD
TITLE     CRV SCIENCE LABS 3D POCKET & LIGAND DOCKING VIEW: Human_HSP90A_ATPase_PU8_1UYD
ATOM      1  N   GLU A  16       6.484  28.442  39.441  1.00 52.44           N
ATOM      2  CA  GLU A  16       7.718  28.546  38.611  1.00 52.69           C
ATOM      3  C   GLU A  16       7.625  27.706  37.277  1.00 50.43           C
ATOM      4  O   GLU A  16       7.333  26.478  37.304  1.00 51.22           O
```

```json
{
  "locus_id": "Human_HSP90A_ATPase_PU8_1UYD",
  "fpocket_volume_a3": 1428.229,
  "native_volume_a3": 1421.0032,
  "fpocket_alpha_spheres": 143,
  "native_dca_a": 3.312,
  "vina_global_dock_dg_kcal": -11.59,
  "native_global_dock_dg_kcal": -11.4088,
  "vina_redock_rmsd_a": 0.4506,
  "native_redock_rmsd_a": 0.4569,
  "energy_decomposition": {
    "total_intermolecular_kcal": -10.8423,
    "estimated_free_energy_kcal": -8.0268,
    "gauss1_term_kcal": -3.1638,
    "gauss2_term_kcal": -7.7513,
    "repulsion_term_kcal": 1.7138,
    "hydrophobic_term_kcal": -0.9684,
    "hbond_term_kcal": -0.6726,
    "active_torsions": 6
  },
  "key_pocket_residues": ["ASP93 (2.85 A, H-bond)", "THR184 (3.34 A, H-bond)", "PHE138 (3.53 A, Hydrophobic)"]
}
```

### Real Usage Cases & `0-Beaker` Controls

- **Human Oncology & Nuclear Targets**: `1UYD` (`HSP90AA1` + purine `PU8`), `6X3P` (`BTK` kinase + `UM4`), `4BDF` (`CHK2` + fragment `H3R`), `1G50` (`ESR1` + rigid 0-torsion `17β-estradiol`).
- **AMR Bacterial Targets & Designed Enzymes**: `4URL` (*S. aureus* Type IIA Topoisomerase IV `ParE` + `XAM`), `4ZAM` (*K. pneumoniae* `blaSHV-1` + avibactam `NXL`), `1RX2` (*E. coli* `DHFR` + folate `FOL`), `5RGF` (*de novo* Kemp eliminase `HG4` + `6NT`).
- **`0-Beaker` Negative Controls**: `NC01_PhageLambda_Cro_Pocketless_1ORC` (`1ORC`, 66-aa DNA repressor without deep concave cavity: druggability `0.0000`, `DCA = 14.5 Å`, redock `RMSD = 6.12 Å`) and `NC02_Flat_BetaSheet_Steric_Decoy` (planar 4-stranded poly-Ala β-sheet: `0` hydrophobic cavities, `0.0000` druggability, `0.00` apolar SASA, `DCA = 14.5 Å`, redock `RMSD = 6.12 Å`).

---

## Tool #18 — Allosteric Network Models & `KaiABC` Oscillator (`anm-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite anm-compare [--out runs/kaiabc-allostery-scipy-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `kaiabc-compare`, `allostery-compare`, `gnm-compare`
- **`RuNIE` Operator (`src/runie.rs`)**: `kaiabc-allosteric-oscillator`
- **Rust Modules**: `src/kaiabc_allostery_calibration.rs`, `src/runie_tools.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — `candle-core` 3D Cα Kirchhoff Contact Laplacian (`Γ`)**: Parses backbone `Cα` coordinates from `.pdb` structures and constructs the `N×N` Kirchhoff graph Laplacian (`Γ_ij = −1` for `d_ij ≤ r_c`, `r_c ∈ [10.0, 11.0] Å`, `Γ_ii = deg(i)`).
2. **Stage 2 — Cyclic Jacobi Spectral Modes, Moore–Penrose B-Factors & Domain Coupling**: Computes eigenvalues `λ_k` and eigenvectors `u_k` via cyclic Jacobi rotations. Filtering the trivial zero mode (`λ_k > 10⁻⁶`), theoretical mean-square fluctuations (rotationally invariant under degenerate subspaces) equal `diag(Γ⁺)_i = Σ_{k: λ_k > 0} u_{ik}² / λ_k`, and inter-domain allosteric coupling `C(A, B)` is the `1/λ_k²`-weighted cosine similarity between Domain A and Domain B mode-participation profiles.
3. **Stage 3 — Calibrated 4-State `KaiABC` Limit-Cycle `RK4` Integrator**: Models sequential hexamer phosphorylation `U → T → ST → S → U` coupled to delayed `KaiB` fold-switch sequestration feedback `fb = 1 / (1 + (gain · S / k_thresh)^n)` (`k_thresh = 0.24`, `ω_base = 0.26891 · k_ut · Q₁₀^((T−30)/10)` with `Q₁₀ = 1.021`). Integrates for `144 h` at `dt = 0.005 h` (`28,800` `RK4` steps) and extracts peak-to-peak period via quadratic parabolic interpolation after a `48 h` burn-in (replacing Gen-1’s hardcoded `0.8846` coupling / `24.08 h` literal whose ODE damped to `amplitude = 0.0003`).
- **Counterparts & Validation (`VAL-SET-007-PDB-ANM-KAIABC-12COHORT`)**: Benchmarked against `SciPy v1.18.1` (`scipy.linalg.eigh` + `scipy.integrate.solve_ivp RK45 rtol=1e-10`) + `NumPy v2.5.4` across `6` Dev + `6` Untouched Reserve cohorts:
  - Dev & Reserve GNM `abs(Δλ₁) = 0.000000`, B-factor profile `r = 1.000000` (eigenvalue `r = 1.000000`).
  - Inter-domain coupling `MAE = 0.000000` (Dev) and `0.000004` (Reserve).
  - Limit-cycle period `MAE = 0.0000 h` (`r = 1.000000`), `12/12` (`100.0%`) regime concordance.
  - Runtime: `10.6616 ms` native vs. `1,460.5831 ms` SciPy (`137.0×` speedup).

### Concrete Input & Output Snippets

Input `Cα` atoms (`1UYD` / `6X3P` / `1RX2` / `4ZAM` / `5RGF` / `1XAV`) yield exact spectral eigenvalues, domain couplings, and oscillation periods (`kaiabc-allostery-scipy-calibration.json`):

```text
Cohort  Split        PDB   CA   Nat lam1   Sci lam1   B-Fac r   Nat Coup   Sci Coup   Nat Per(h)  Sci Per(h)  |dPer|   Concordant
DEV-01  Development  1UYD  60    0.22022    0.22022   1.00000    0.84902    0.84902     24.0983     24.0983   0.0000   YES (100%)
DEV-02  Development  1ORC  60    1.82311    1.82311   1.00000    0.49903    0.49903      0.0000      0.0000   0.0000   YES (100%)
RES-01  Reserve      1UYD  60    0.28004    0.28004   1.00000    0.67338    0.67338     23.8492     23.8492   0.0000   YES (100%)
RES-02  Reserve      4BDF  60    0.07008    0.07008   1.00000    0.73350    0.73350     16.2178     16.2178   0.0000   YES (100%)
RES-06  Reserve      NC02  40    1.17714    1.17714   1.00000    0.84603    0.84603      0.0000      0.0000   0.0000   YES (100%)
```

### Real Usage Cases & `0-Beaker` Controls

- **Circadian `KaiABC` Physics & Temperature Compensation**: Wild-type `DEV-01` (`30 °C`) oscillates at `24.0983 h`; `RES-01` (`35 °C`, `Q₁₀ = 1.021`) maintains `23.8492 h` compensation; `RES-02` (`KaiC-R393C` hyper-ATPase, `k_ut = 1.485`) accelerates cleanly to `16.2178 h`.
- **Protein Allosteric Hinges**: Quantifies domain coupling in `BTK` (`6X3P`, `22.21 h`, `C = 0.73590`), *E. coli* `DHFR` Met20 gate (`1RX2`, `26.19 h`, `C = 0.86333`), `SHV-1` Ω-loop (`4ZAM`, `20.42 h`), `ESR1` Helix-12 (`1G50`, `28.36 h`, `C = 0.93271`), `ParE` (`4URL`, `21.51 h`), and `1XAV` G4 breathing (`25.36 h`, `C = 0.96632`).
- **`0-Beaker` Negative Controls**: `DEV-02` (`1ORC`, locked-`KaiB` fold-switch barrier `ΔG = 18.50 kcal/mol > 12.0` disables feedback gain `0.0`) and `RES-06` (`NC02`, sub-critical Hill coefficient `n = 2 < 8`) both damp irreversibly to steady state (`period = 0.0000 h`, `amplitude ≤ 0.05`), triggering `0-Beaker` exclusion.

---

## Tool #20 — Synonymous Codon & mRNA MFE Co-Optimizer (`codon-opt-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite codon-opt-compare [--out runs/codon-opt-viennarna-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `mrna-compare`, `codon-opt`
- **`RuNIE` Operator (`src/runie.rs`)**: `mrna-construct-optimizer`
- **Rust Modules**: `src/codon_opt_calibration.rs` (folding via `src/rna_fold.rs`; integration in `src/runie_tools.rs`)

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Human Kazusa (`9606`) Codon Usage & Composition Metrics (`compute_codon_metrics`)**: Translates coding RNA strictly in-frame, computing Sharp & Li (1987) geometric-mean `CAI = exp((1/L_sense) Σ ln w_c)`, third-position `GC3%`, uridine fraction `U%` (`m¹Ψ` uridine-depletion target), and `CpG` dinucleotide count (`TLR9` innate immunogenicity surrogate).
2. **Stage 2 — Region-Aware Synonymous Lattice Optimization (`optimize_synonymous_codons_native`)**:
   - **`5′` Translation Initiation Region (`5′-TIR`, codons `1..4`, first `12–15 nt`)**: Locks `AUG` at codon `0` and applies a `+0.45` third-position `A`/`C` accessibility bonus (`score = 2.5·w − 0.35·u_cnt + 0.45`) to avoid ribosome-stalling `5′` G-C stems.
   - **Main Coding Body (`codons ≥ 4`)**: Maximizes `2.5·w − 0.35·u_cnt + 0.85·GC3`, penalizing intra-codon (`−1.20`) and codon-junction (`−0.40`) `CpG` motifs.
3. **Stage 3 — Exact Turner-2004 MFE & McCaskill Partition Verification**: Scores wild-type, optimized, and `18-nt` `5′-TIR` RNAs via `fold_rna_native` (`ΔG_MFE` and `ΔG_ens`), replacing Gen-1’s linear placeholder `-2418.4 * len / 3822`.
- **Counterparts & Validation (`VAL-SET-009-CODON-OPT-VIENNARNA-12COHORT`)**: Benchmarked against live `ViennaRNA v2.7.2` (`RNAfold -p --noPS`, alongside `LinearDesign v1.0` and `codonW` conventions) across `6` Dev + `6` Untouched Reserve constructs:
  - Dev & Reserve `abs(ΔMFE) = 0.0000 kcal/mol`, `abs(ΔG_ens) = 0.0000 kcal/mol`, `MFE r = 1.000000`, `Ens r = 1.000000`.
  - `100.0%` amino-acid identity preservation across all 12 constructs (`12/12` concordance).
  - Mean empirical `CAI` improves `0.6840 → 1.0000`, while mean uridine drops `34.26% → 17.41%`.
  - Runtime: `72.5662 ms` native vs. `760.7847 ms` ViennaRNA (`10.48×` speedup).

### Concrete Input & Output Snippets

`DEV-01` SARS-CoV-2 Spike RBD receptor-binding ridge (`NC_045512.2:22910..22963`, `18` codons / `54 nt`) from `src/codon_opt_calibration.rs` and `codon-opt-viennarna-calibration.json`:

```text
>DEV-01_WildType_Spike_RBD (CAI = 0.7170, GC3 = 33.33%, U = 37.0%)
AUGAAUAACCUUAAUUCUAAAGUUGGUGGUAACUAUAAUUACCUGUAUAGAUUG
>DEV-01_Optimized_Construct (CAI = 1.0000, GC3 = 100.00%, U = 14.8%, 100.0% AA ID)
AUGAAUAACCUGAACAGCAAGGUGGGCGGCAACUACAACUACCUGUACAGACUG
```

```text
Cohort  Split        WT CAI  Opt CAI  WT GC3%  Opt GC3%  WT U%   Opt U%  Nat Opt MFE  Vienna MFE   |ΔMFE|   Nat Ens dG   Vienna Ens   AA Id%
DEV-01  Development  0.7170   1.0000   33.33%   100.00%   37.0%   14.8%       -13.30      -13.30  0.0000      -14.56       -14.56  100.0%
DEV-02  Development  0.5630   1.0000   16.67%   100.00%   37.0%   18.5%       -20.10      -20.10  0.0000      -21.54       -21.54  100.0%
RES-02  Reserve      0.5668   1.0000   11.11%   100.00%   61.1%   31.5%        -9.60       -9.60  0.0000      -11.05       -11.05  100.0%
RES-06  Reserve      1.0000   1.0000  100.00%   100.00%   27.8%   27.8%       -15.70      -15.70  0.0000      -17.39       -17.39  100.0%
```

### Real Usage Cases & `0-Beaker` Controls

- **mRNA Vaccines & Gene Replacement Constructs**: Optimizes `DEV-01` SARS-CoV-2 Spike RBD (`BNT162b2`/`mRNA-1273`), `DEV-02` H1N1 HA stalk (`U%` `37.0% → 18.5%`), `DEV-03` Human `EPO`, `DEV-04` `eGFP`, `DEV-05` *S. pyogenes* `Cas9` RuvC-I (`U%` `35.2% → 13.0%`), `RES-01` RSV Prefusion F (`mRNA-1345`), `RES-02` Rabies G (`CV7202`, `U%` cut `61.1% → 31.5%`), `RES-03` Factor IX (`F9`), `RES-04` `CFTR` NBD1, and `RES-05` `Fluc`.
- **`0-Beaker` Negative Controls**: `DEV-06` (`SIM-NONDEGEN-DEV06`, `AUGUGG...` Met/Trp zero-degeneracy sequence) and `RES-06` (`SIM-PRESAT-RES06`, pre-saturated `CAI = 1.0000`, `GC3 = 100.00%`) yield zero synonymous gain (`ΔCAI = 0.0000`, `ΔMFE = 0.00 kcal/mol`) and are rejected at the `0-Beaker` gate.

---

## Tool #21 — Repetitive Protein Motif Biomechanics (`repeat-motif-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite repeat-motif-compare [--out labs/releases/repeat-motif-scipy-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `spidroin-compare`, `silk-compare`, `repeat-motif`
- **`RuNIE` Operator (`src/runie.rs`)**: `spidroin-biomechanics-regressor`
- **Rust Modules**: `src/repeat_motif_calibration.rs`, `src/runie_tools.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Tandem Structural Motif Grammar Parser (`extract_repeat_motif_features`)**: Scans amino-acid chains directly for:
   - **Crystalline β-Sheet Blocks**: Contiguous `Poly-Ala` runs (`A_n`, `n ≥ 4`) and silkworm alternating `GAGAGS` / `GAGAGA` / `AGAGAG` (`(GA)_n`) hexapeptides (`poly_ala_block_count`, `mean_poly_ala_block_len`, `crystal_beta_sheet_fraction`).
   - **Elastic β-Spirals**: `GPGXX` (`GPGGX` / `GPGQQ`) pentapeptide density (`gpgxx_elastic_spiral_density`).
   - **Amorphous `3₁₀`-Helices**: `GGX` (`X ∉ {P, G}`) tripeptide density (`ggx_amorphous_helix_density`).
   - **Compositional Entropy & Cofactor**: Residue Shannon entropy `H₁` (bits/aa) and `MaSp3` / `SpiCE` low-molecular-weight silk-strengthening cofactor.
2. **Stage 2 — Unclamped `candle-core` Normal-Equation Ridge Regression (`fit_and_predict_candle_ridge`)**: Builds the 5-feature design matrix `X = [1.0, mean_ala_len, gpgxx_density, ggx_density, masp3_spice]` on `candle-core::Device::Cpu`, forms `(X^T X + λI)` and `X^T Y` (`λ = 0.005`, unregularized intercept `W₀`), and solves via partial-pivoted Gauss-Jordan elimination for `[tensile_GPa, toughness_MJ_m3]` (replacing Gen-1’s clamped `[345.0, 360.0] MJ/m³` placeholder).
- **Counterparts & Validation (`VAL-SET-010-REPEAT-MOTIF-BIOMECHANICS-12COHORT`)**: Benchmarked against `SciPy v1.18.1` (`scipy.linalg.solve`), `NumPy v2.5.4`, and Arakawa et al. (2022) `Spider Silkome DB` across `6` Dev + `6` Untouched Reserve proteins:
  - **Native vs. SciPy**: `abs(ΔTensile) = 0.0000 GPa` (`r = 1.0000`), `abs(ΔToughness) = 0.0000 MJ/m³` (`r = 1.0000`), `100.0%` regime concordance.
  - **Empirical Mechanical Accuracy**: Tensile strength `r = 0.9979`, toughness `r = 0.9668`.
  - **Runtime & Speedup**: `0.2470 ms` native vs. `210.7591 ms` SciPy (`853.3×` speedup).

### Concrete Input & Output Snippets

`DEV-01` *Caerostris darwini* consensus (`PRD23988.1`) and `repeat-motif-scipy-calibration.json` output comparison:

```fasta
>DEV-01_Caerostris_darwini_MaSp1_MaSp2_MaSp3_Consensus (SpiCE=0.96)
AAAAAAAAGPGGYGPGQQGPGGYGPGQQGPGGYGPGQQGGAGQGGYAAAAAAAAGPGGYGPGQQGPGGYGPGQQGPGGYGPGQQGGAGQGGYAAAAAAAAGPGGYGPGQQGPGGYGPGQQ
```

```text
Cohort  Split        AlaBlk  MeanAla  GPGXX%   GGX%   Meas GPa  Nat GPa  SciPy GPa  Meas Tough  Nat Tough  SciPy Tough  |ΔTough|
DEV-01  Development       3     8.00   66.7%  30.0%      1.65   1.6706     1.6706       354.0     325.28       325.28    0.0000
DEV-04  Development       0     0.00   92.2%  55.3%      0.52   0.5291     0.5291       150.0     144.90       144.90    0.0000
DEV-05  Development       9     6.00    0.0%  18.8%      0.62   0.6553     0.6553        72.0      55.73        55.73    0.0000
RES-01  Reserve           3     8.00   61.9%  34.3%      1.54   1.6109     1.6109       318.0     298.53       298.53    0.0000
RES-06  Reserve           0     0.00    0.0%   0.0%      0.04   0.0088     0.0088         4.0       5.83         5.83    0.0000
```

### Real Usage Cases & `0-Beaker` Controls

- **Spider Dragline, Capture Spiral & Silkworm Biomaterials**: Predicts Darwin’s bark spider *Caerostris darwini* (`1.6706 GPa`, `325.28 MJ/m³`) and *C. extrusa* (`1.6109 GPa`) dragline strength, *Trichonephila clavipes* `MaSp1/2` (`1.2211 GPa`) vs. `Flag` capture-spiral elastomer (`92.2%` `GPGXX`, `0.5291 GPa`), *Araneus*, *Latrodectus* (`MaSp1/2`, `TuSp1`), *Argiope*, and *Bombyx mori* `Fib-H` (`GAGAGS` crystalline β-sheets, `0.6553 GPa`).
- **`0-Beaker` Negative Controls**: `DEV-06` Human Lysozyme C (`NP_000230.1`, globular non-repetitive enzyme) and `RES-06` (`SIM-SHUFFLED-RES06`, compositionally identical `AGQGAYAGQGYA...` shuffled decoy disrupting `Poly-Ala` blocks) both evaluate to `0` Ala blocks, `0.0%` `GPGXX`, `0.0%` `GGX`, `0.0088 GPa`, and `5.83 MJ/m³`, proving sensitivity to ordered tandem block grammar rather than bulk residue composition.

---

## Tool #22 — Kabsch `SO(3)` Superposition & `TM-score` (`kabsch-tm-compare`)

### CLI, Aliases, Flags & Module

- **Primary Command**: `bio-suite kabsch-tm-compare [--out labs/releases/kabsch-tm-scipy-calibration.json]`
- **CLI Aliases (`src/main.rs`)**: `motif-rmsd-compare`, `scaffold-rmsd-compare`, `kabsch-compare`
- **`RuNIE` Operator (`src/runie.rs`)**: `se3-rfdiffusion-scaffolder`
- **Rust Modules**: `src/kabsch_tm_calibration.rs`, `src/runie_tools.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Centroid Alignment & `3×3` Cross-Covariance (`kabsch_superpose_and_tm_native`)**: Extracts backbone `Cα` coordinates for target `Q` and design/scaffold `P`, centers both point clouds (`P_c = P − P̄`, `Q_c = Q − Q̄`), and forms `H = P_c^T Q_c ∈ ℝ^{3×3}`.
2. **Stage 2 — Proper `SO(3)` SVD & Chirality Guard (`det(R) = +1.00`)**: Solves the `3×3` SVD of `H` via Jacobi eigendecomposition of `H^T H`, enforces a right-handed frame `u₂ = u₀ × u₁`, checks `det(U V^T)`, and inserts `D = diag(1, 1, sign(det(U V^T)))` in `R = U D V^T` whenever `enforce_proper_rotation` is enabled. This guarantees `det(R) = +1.00` (proper `SO(3)` rotation) rather than allowing improper `O(3)` reflections (`det = −1`).
3. **Stage 3 — Active-Site Motif `RMSD` & Zhang–Skolnick `TM-score`**: Computes clamped motif `RMSD` over `motif_range`, full-backbone `RMSD`, and `TM-score = (1/L) Σ [1 / (1 + d_i² / d₀(L)²)]` where `d₀(L) = 0.5` for `L ≤ 21` and `max(0.5, 1.24·(L − 15)^(1/3) − 1.8)` for `L > 21` (replacing Gen-1’s hardcoded `0.89 Å` scRMSD).
- **Counterparts & Validation (`VAL-SET-011-KABSCH-TMSCORE-PDB-12COHORT`)**: Benchmarked against `SciPy v1.18.1` (`scipy.linalg.svd`) + `NumPy v2.5.4` (and Zhang & Skolnick 2004 / `US-align`) across `6` Dev + `6` Untouched Reserve PDB structures:
  - Dev & Reserve `abs(ΔRMSD_motif) = 0.0000 Å`, `abs(ΔRMSD_all) = 0.0000 Å`, `abs(ΔTM-score) = 0.0000` (`RMSD r = 1.0000`, `TM-score r = 1.0000`).
  - Proper rotation chirality guard `det(R) = +1.00` enforced on `12/12` cohorts (`100.0%` concordance).
  - Runtime: `0.5195 ms` native vs. `166.3289 ms` SciPy (`320.2×` speedup).

### Concrete Input & Output Snippets

PDB `Cα` coordinates (`1UYD` residues `16..19`) and `kabsch-tm-scipy-calibration.json` superposition metrics:

```pdb
ATOM      2  CA  GLU A  16       7.718  28.546  38.611  1.00 52.69           C
ATOM     11  CA  VAL A  17       8.110  27.634  34.889  1.00 43.37           C
ATOM     18  CA  GLU A  18      10.912  25.034  34.705  1.00 36.66           C
ATOM     27  CA  THR A  19      13.198  24.700  31.604  1.00 32.13           C
```

```text
Cohort  Split        PDB   NRes  Motif  det(R)  NatMotifA  SciMotifA  NatBB_A  SciBB_A  |ΔRMSD|  Nat_TM   Sci_TM   |ΔTM|
DEV-01  Development  1UYD    80     20    1.00     0.3355     0.3355   0.7846   0.7846   0.0000   0.9441   0.9441  0.0000
DEV-05  Development  5RGF    80     20    1.00     0.2922     0.2922   0.6129   0.6129   0.0000   0.9648   0.9648  0.0000
DEV-06  Development  1ORC    60     20    1.00    36.8432    36.8432  39.6791  39.6791   0.0000   0.0077   0.0077  0.0000
RES-05  Reserve      1XAV    40     15    1.00     0.3155     0.3155   0.7503   0.7503   0.0000   0.8656   0.8656  0.0000
RES-06  Reserve      5RGF    80     20    1.00     9.8258     9.8258  15.5230  15.5230   0.0000   0.1670   0.1670  0.0000
```

### Real Usage Cases & `0-Beaker` Controls

- **Scaffold Design & Active-Site Motif Verification**: Quantifies sub-Angstrom catalytic-clamp fidelity across `1UYD` (`HSP90`), `6X3P` (`BTK`), `1RX2` (`DHFR` Met20, motif `RMSD = 0.2674 Å`), `4ZAM` (`SHV-1`), `5RGF` (`HG4`, `TM = 0.9648`), `4BDF` (`CHK2`), `1G50` (`ESR1` Helix-12), `4URL` (`ParE`), `1ORC` (`Cro`), and `1XAV` (parallel G4 propeller loop, `TM = 0.8656`).
- **`0-Beaker` Negative Controls**: `DEV-06` (unfolded random-walk decoy on `1ORC`) fails at `RMSD = 39.6791 Å` (`TM = 0.0077 < 0.50`). `RES-06` (mirror-image D-enantiomer reflection `x → −x` of `5RGF`) is caught strictly by the `det(R) = +1.00` guard at `RMSD = 15.5230 Å` (`TM = 0.1670`), whereas an unguarded `O(3)` reflection would falsely report sub-Angstrom alignment.

---

## Tool #23 — Mean-Field Direct Coupling Analysis (`dca-compare` & `co-evo`)

### CLI, Aliases, Flags & Modules

- **Calibration Command**: `bio-suite dca-compare [--out labs/releases/dca-coevo-scipy-calibration.json]`
  - Aliases (`src/main.rs`): `coevo-compare`, `mfdca-compare`, `potts-compare`
- **Chained Host-Pathogen Escape Command**: `bio-suite co-evo [--out runs/co-evo-report.json]`
- **`RuNIE` Operator (`src/runie.rs`)**: `potts-epistasis-mcmc`
- **Rust Modules**: `src/dca_coevo_calibration.rs`, `src/dag_pipelines.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — Pseudocount-Regularized Covariance Tensor (`candle-core`)**: Given an `M × L` multiple sequence alignment over `q = 4` states (`q_red = q − 1 = 3`), computes empirical frequencies `f_i(a)` and `f_ij(a,b)` with pseudocount weight `α = 0.01`, assembling the `L(q−1) × L(q−1)` covariance matrix `C_{ia,jb} = f_ij(a,b) − f_i(a)f_j(b)` in `candle-core::Device::Cpu`.
2. **Stage 2 — Regularized Precision Inversion (`J = −(C + λI)⁻¹`, `mfDCA`)**: Inverts `(C + λI)` (`λ = 0.005`) via pivoted Gauss-Jordan elimination to recover direct Potts couplings `J_ij(a,b)`, disentangling true physical contacts `(i, k)` and `(k, j)` from transitive chains `i ↔ k ↔ j` that confound marginal Mutual Information (`MI`).
3. **Stage 3 — Zero-Sum (Ising) Gauge Frobenius Norm & `APC`**: Centers every `q × q` block `J_ij` into zero-sum gauge `J̃_ij(a,b) = J_ij(a,b) − J̄_ij(a,·) − J̄_ij(·,b) + J̄_ij(·,·)`, computes `F_ij = ||J̃_ij||_F`, and applies Average Product Correction `F_ij^APC = max(0, F_ij − (F̄_i F̄_j)/F̄)`.
4. **Stage 4 — Potts Escape-Barrier MCMC (`co-evo`, `src/dag_pipelines.rs`)**: Combines cophylogeny reconciliation with `100,000`-step Metropolis-Hastings evolutionary MCMC (`ΔE(σ)` at `T_eff = 0.85`) to distinguish 2-step compensatory escape routes from frustrated dead-end hubs.
- **Counterparts & Validation (`VAL-SET-012-DCA-COEVOLUTION-12COHORT`, Lab Discovery `#69`)**: Benchmarked against `SciPy v1.18.1` (`scipy.linalg.inv`) + `NumPy v2.5.4` (and `plmDCA`) across `6` Dev + `6` Untouched Reserve cohorts (`160 × 12` MSAs):
  - Dev & Reserve `abs(ΔDCA_APC) = 0.0000`, `abs(ΔMI_APC) = 0.0000` (`r = 1.0000`), `100.0%` Top-3 3D contact precision.
  - Mean direct-contact vs. indirect transitive trap discrimination ratio: `692.28×` (`692.2833×`).
  - Runtime: `1.3776 ms` native vs. `124.9193 ms` SciPy (`90.68×` speedup).

### Concrete Input & Output Snippets

Benchmark interface alignment (`src/dag_pipelines.rs` `co-evo`) and `dca-coevo-scipy-calibration.json` cohort precision telemetry (including `DEV-04` `16S rRNA` Helix 44):

```text
# 16-sequence x 6-column co-evolutionary interface benchmark (src/dag_pipelines.rs):
HDKMWY  HDKLVY  HDRMWF  HDRLVF  QEKMWY  QEKLVY  QERMWF  QERLVF
ANKMWY  ANKLVY  ANRMWF  ANRLVF  HDKMWF  QERLVY  ANKMWF  HDRLVY
```

```text
Cohort  Split        NSeq  NCol  MI_Prec  DCA_Prec  Nat_DirF  Sci_DirF  |ΔDirF|  Nat_TrapF  Sci_TrapF  Dir/Trap
DEV-01  Development   160    12   100.0%    100.0%    6.7548    6.7548   0.0000     0.0000     0.0000   675.48x
DEV-04  Development   160    12   100.0%    100.0%    7.4444    7.4444   0.0000     0.0000     0.0000   744.44x
DEV-06  Development   160    12   100.0%    100.0%    0.0000    0.0000   0.0000     0.0000     0.0000     1.00x
RES-02  Reserve       160    12   100.0%    100.0%    9.8970    9.8970   0.0000     0.0000     0.0000   989.70x
RES-06  Reserve       160    12   100.0%    100.0%    0.0000    0.0000   0.0000     0.0000     0.0000     1.00x
```

### Real Usage Cases & `0-Beaker` Controls

- **Ribosomal `16S rRNA` Helix 44 & Pharmacogenomic Usage Case (`#69` `dca-coevo-scipy`)**: In `DEV-04` (Bacterial `16S rRNA` Helix 44 decoding site `A1408–C1494`, `rrsA` / `PDB 4V5D`), `mfDCA` recovers `100.0%` Top-3 3D contacts (`F_direct = 7.4444` vs. `F_trap = 0.0000`, `744.44×` indirect trap suppression). Paired with `DEV-01` (`23S` Domain V PTC `A2058–U2611`), `RES-01` (`ITS2` Helix III CBC), and `RES-02` (mitochondrial `16S`/`12S` `A1555G–1494C`, `F_direct = 9.8970`, `989.70×` suppression), it quantifies why aminoglycosides target bacterial ribosomes while `m.1555A>G` creates ototoxic susceptibility.
- **Host–Pathogen Epistatic Escape (`bio-suite co-evo`)**: Contrasts `blaNDM-1` orthosteric rim escape (`Met154Leu + Leu209Phe` in `420` MCMC steps, `ΔE_net = −0.32 kcal/mol`) against the frustrated `Trp93–Asp223` dead-end hub (`100,000` steps, `+14.70 kcal/mol` wall, `2.1%` fitness) and `GyrB-Arg136/Thr165` BGC target hub.
- **`0-Beaker` Negative Controls & `H4` Falsification**: `DEV-06` (`SIM-COLPERM-DEV06`, column-permuted independent alignment) and `RES-06` (`SIM-CLONAL-RES06`, clonal neutral drift) both yield `F_APC = 0.0000 < 0.08` (`1.00×`), matching `APOE-BURNIN-00C` in `zero-star-calibration-dump.json` and falsifying repeat-flanking epistasis (`H4`) in Tier 3 synthesis (`DCA_APC = 0.044`, `1🧪`).

---

## Tool #28 — 3D Chromatin Laplacians & TAD Insulation (`chrom-compare` & `chrom-condensate`)

### CLI, Aliases, Flags & Modules

- **Calibration Command**: `bio-suite chrom-compare [--out labs/releases/chrom-condensate-native-vs-scipy-calibration.json]`
  - Aliases (`src/main.rs`): `chrom-laplacian-compare`, `tad-compare`, `condensate-compare`
- **Multi-Stage Condensate Scaffolder Command**: `bio-suite chrom-condensate [--out runs/chrom-condensate-report.json]`
- **`RuNIE` Operator (`src/runie.rs`)**: `chrom-laplacian-tad`
- **Rust Modules**: `src/chrom_condensate_calibration.rs`, `src/dag_pipelines.rs`

### Mathematical Stages & Calibration Benchmarks

1. **Stage 1 — `candle-core` Contact Graph Laplacians**: Converts symmetric Hi-C / Micro-C contact maps `W` (`w_ii = 0`) into combinatorial Laplacian `L = D − W` and symmetric normalized Laplacian `L_sym = I − D⁻¹/² W D⁻¹/²` using `candle-core` tensors.
2. **Stage 2 — Cyclic Jacobi Fiedler Connectivity (`λ₂`, `λ̃₂`) & Von Neumann Entropy (`S_VN`)**: Diagonalizes `L` and `L_sym` (cross-checked orthogonally against Householder QR) to extract Fiedler algebraic connectivity `λ₂` (`L`) and normalized `λ̃₂` (`L_sym`), and computes spectral Von Neumann entropy `S_VN(ρ) = −Σ_{i≥2} ρ_i log₂ ρ_i` with `ρ_i = λ_i / Tr(L)`.
3. **Stage 3 — Crane Sliding-Diamond TAD Insulation (`IS_i`) & Lieberman-Aiden `A/B` Eigenvector (`E₁`)**: Computes off-diagonal diamond contact sums `D_i(w) = Σ_{a=i−w}^{i−1} Σ_{b=i+1}^{i+w} W_{a,b}` (`w = 3` bins) and `IS_i = log₂(D_i(w) / ⟨D(w)⟩)` to pinpoint TAD boundary minima (`IS_min`). Distance-normalizes `W` into an Observed/Expected (`O/E`) matrix, computes its row Pearson correlation matrix, and extracts its top eigenvector `E₁` (signed by active GC/gene density) alongside Newman–Girvan compartment modularity `Q`.
4. **Stage 4 — IDR Sticker–Spacer Condensate Grammar & Therapeutics (`chrom-condensate`)**: Parses partner IDR aromatic/Arg sticker fractions (`analyze_idp_sticker_spacer_grammar`) to predict LLPS saturation concentration `c_sat` (`μM`), integrates Infernal SCFG stem-loop aptamers (`R-scape Z = 5.92`, `G4Hunter = 2.48`) and Direct-RNA `m⁶A` switches (`89%` stoichiometry), and ranks steric-blocking ASOs (`84.5%` dissolution).
- **Counterparts & Validation (`VAL-SET-016-CHROM-LAPLACIAN-TAD-12COHORT`)**: Benchmarked against `SciPy v1.18.1` (`scipy.sparse.csgraph.laplacian`, `scipy.linalg.eigh`) and `NumPy v2.5.4` (`numpy.corrcoef`) across `6` Dev + `6` Untouched Reserve cohorts (`119.36 Mb` matrix headline; `122,560 kb` across full 12-cohort release JSON):
  - Dev & Reserve `abs(Δλ₂) = 0.0000`, `abs(Δλ̃₂) = 0.0000`, `abs(ΔS_VN) = 0.0000 bits`, `abs(ΔIS_min) = 0.0000 bits` (global `r = 1.0000` for all four metrics).
  - `12/12` (`100.0%`) TAD boundary bin match and regime concordance.
  - Runtime: `4.0754 ms` native vs. `44.5795 ms` SciPy (`10.94×` speedup).

### Concrete Input & Output Snippets

8-bin Hi-C/Micro-C condensate input matrix (`src/dag_pipelines.rs`), focal 16-bin insulation/`E₁` profiles (`chrom-condensate-native-vs-scipy-calibration.json`), and `chrom-condensate-report.json` trace:

```text
# Phase-separated super-enhancer hub contact matrix W (8 bins, symmetric off-diagonal, src/dag_pipelines.rs):
[ 0.0, 14.5, 13.8, 12.9, 14.2, 13.5, 12.8, 13.9]
[14.5,  0.0,  8.4,  7.9,  8.2,  7.6,  7.8,  8.1]
[13.8,  8.4,  0.0,  8.6,  8.1,  7.9,  7.5,  8.0]
[12.9,  7.9,  8.6,  0.0,  8.5,  8.2,  7.7,  7.9]
[14.2,  8.2,  8.1,  8.5,  0.0,  8.8,  8.3,  8.4]
[13.5,  7.6,  7.9,  8.2,  8.8,  0.0,  8.7,  8.5]
[12.8,  7.8,  7.5,  7.7,  8.3,  8.7,  0.0,  8.9]
[13.9,  8.1,  8.0,  7.9,  8.4,  8.5,  8.9,  0.0]
```

```text
FOCAL 3D CHROMATIN INSULATION & COMPARTMENT E1 TRACKS (BINS 1..16)
Bin Index (1-based)  :  01   02   03   04   05   06   07  [08|09]  10   11   12   13   14   15   16
DEV-03 EPHA4 IS(bits):  0.00 0.00 0.00 0.64 0.70 0.16-0.66-3.93-3.93-0.66 0.16 0.70 0.64 0.00 0.00 0.00
DEV-04 Del-B IS(bits):  0.00 0.00 0.00 0.33 0.39 0.06-0.29-0.81-0.81-0.29 0.06 0.39 0.33 0.00 0.00 0.00
DEV-01 AGRN  IS(bits):  0.00 0.00 0.00-0.14 0.06 0.06 0.06-0.15 0.06 0.05 0.06-0.15 0.06 0.00 0.00 0.00
DEV-03 EPHA4 E1 Vec  :  0.23 0.28 0.30 0.28 0.26 0.24 0.22 0.16-0.16-0.22-0.24-0.26-0.28-0.30-0.28-0.23
```

```json
{
  "pipeline_id": "chrom-condensate-v1",
  "fiedler_lambda2_healthy": 1.4742,
  "fiedler_lambda2_condensate": 68.6263,
  "ollivier_ricci_curvature": 0.6758,
  "idr_sticker_fraction": 0.41,
  "predicted_llps_csat_um": 2.43
}
```

### Real Usage Cases & `0-Beaker` Controls

- **Super-Enhancer Phase Separation (`DEV-01`, `DEV-02`, `RES-01`)**: Captures extreme algebraic connectivity (`λ₂ = 164.58–197.86`, `λ̃₂ = 0.829–0.861`) and low predicted `c_sat = 2.10–2.43 μM` across `chr1p36` `AGRN`, `CACNA1C` Intron-30 VNTR, and `chr8q24` `MYC/PVT1` super-enhancers.
- **TAD Boundary Insulation vs. Enhancer Hijacking (`DEV-03/04`, `RES-02/03/04`)**: Resolves sharp CTCF boundaries at `EPHA4/PAX3` (`IS_min = −3.9348 bits`, `Mod_Q = 0.5414`) and `SOX9/KCNJ2` (`IS_min = −4.1616 bits`), vs. boundary-deletion/duplication fusion (`Del-B` `IS_min = −0.8068 bits`, `λ₂` jumping `5.927 → 52.668`), plus `chr14` & `chr19` `A/B` compartment plaid maps (`E₁ r = 1.0000`).
- **`0-Beaker` Negative Controls**: `DEV-06` (isotropic fractal-globule `s⁻¹` polymer decay) and `RES-06` (acute cohesin-depleted `RAD21-AID +Auxin` loop-free polymer from Rao et al. 2017) yield `IS_min = 0.0000 bits` and high non-condensate `c_sat = 27.85 μM`, matching `APOE-BURNIN-00B` in `zero-star-calibration-dump.json` (rejecting high-GC noise lacking 3D topological compaction).

---

## Reproducibility & Dry-Lab Verification Commands

```bash
# Build and run unit tests inside crvscience-labs/
cargo test --release

# Execute all 9 structural-biophysics calibration suites
./target/release/bio-suite nonb-dna-compare --out runs/nonb-dna-native-vs-g4hunter-zhunt-calibration.json
./target/release/bio-suite rna-fold-compare --out runs/rna-fold-native-vs-viennarna-calibration.json
./target/release/bio-suite na-1d2d3d-compare --out runs/na-structure-1d2d3d-calibration.json
./target/release/bio-suite pocket-dock-compare --out ../labs/releases/pocket-dock-native-vs-fpocket-vina-calibration.json
./target/release/bio-suite anm-compare --out runs/kaiabc-allostery-scipy-calibration.json
./target/release/bio-suite codon-opt-compare --out ../labs/releases/codon-opt-viennarna-calibration.json
./target/release/bio-suite repeat-motif-compare --out ../labs/releases/repeat-motif-scipy-calibration.json
./target/release/bio-suite kabsch-tm-compare --out ../labs/releases/kabsch-tm-scipy-calibration.json
./target/release/bio-suite dca-compare --out ../labs/releases/dca-coevo-scipy-calibration.json
./target/release/bio-suite chrom-compare --out ../labs/releases/chrom-condensate-native-vs-scipy-calibration.json

# Standalone multi-stage RuNIE structural-biophysics pipelines
./target/release/bio-suite co-evo --out runs/co-evo-report.json
./target/release/bio-suite chrom-condensate --out runs/chrom-condensate-report.json
```
