# End-to-End Workflows, Recipes, Diagnostic Markers & Dataset Registry

[Home](Home) · [RuNIE Engine, Supervisor & GUI](RuNIE-Engine-Supervisor-and-GUI) · **End-to-End Workflows & Datasets** · [Architecture & Validation](Architecture-and-Validation)

> Copy-pasteable computational workflows, marker resolution decision rules, curated validation cohorts (`VAL-SET-001`–`VAL-SET-069`), and empirically verified preprints (`PREPRINT-01`–`PREPRINT-30`) for `crvscience-labs` (`bio-suite` v0.4.0 / `RuNIE` v2.0.2).

---

## 1. Six End-to-End Reproducible CLI Recipes

Run commands from inside `crvscience-labs/` after compiling with `cargo build --release --bins` (or invoke `./target/release/bio-suite`, `./target/release/bio-suite-supervisor`, `./target/release/runie-align-view`).

### Recipe 1: Query-Driven GenBank Acquisition → Partitioned Phylogenomics → Quartet MSC → Published-Clade Validation

`bio-suite seqnet-runie` replaces manual accession scraping with query-driven `bio-suite-seqnet` SQLite acquisition, non-destructive soft-quarantine QC, species-OTU assembly, per-locus `mafft-native` alignment, per-locus BIC `ModelTest` + ML gene trees, `RY3` recoded supermatrix ML inference, Quartet MSC (`run_native_quartet_coalescent`), and automated bipartition scoring against peer-reviewed clades.

#### Step 1 — Create a Custom `benchmark.json` (`CladeBenchmark` Schema)

Save `benchmarks/my_coleoptera_subset.json` (modeled directly on `benchmarks/coleoptera_backbone.json` and `src/seqnet_runie.rs`):

```json
{
  "benchmark_id": "coleoptera-custom-v1",
  "title": "Coleoptera 4-locus test vs. published clades",
  "taxon_group": "Coleoptera",
  "mitogenome_loci": false,
  "sources": [
    {
      "key": "McKenna2019",
      "citation": "McKenna, D. D., et al. (2019). PNAS, 116(49), 24729-24737.",
      "doi": "10.1073/pnas.1909655116",
      "pmcid": "PMC6900523"
    }
  ],
  "loci": ["SSU_18S", "LSU_28S", "COI", "rrnL_16S"],
  "sampling_families": {
    "Adephaga": ["Carabidae", "Dytiscidae"],
    "Polyphaga_Phytophaga": ["Chrysomelidae", "Cerambycidae", "Curculionidae"]
  },
  "species_per_family": {
    "Carabidae": 4,
    "Dytiscidae": 3,
    "Chrysomelidae": 4,
    "Cerambycidae": 4,
    "Curculionidae": 4
  },
  "scored_clades": [
    {
      "id": "polyphaga",
      "name": "Polyphaga (vs. Adephaga)",
      "families": ["Chrysomelidae", "Cerambycidae", "Curculionidae"]
    },
    {
      "id": "chrysomeloidea",
      "name": "Chrysomeloidea",
      "families": ["Chrysomelidae", "Cerambycidae"]
    }
  ]
}
```

#### Step 2 — Execute Online Acquisition & Offline Deterministic Replay

```bash
# Initial live Entrez acquisition + SQLite caching + 5-stage RuNIE validation
./target/release/bio-suite seqnet-runie \
  --benchmark benchmarks/my_coleoptera_subset.json \
  --db-path cache/seqnet_my_coleoptera.sqlite \
  --db-id CRV-COLEOPTERA-CUSTOM-DB01 \
  --run-dir runs/seqnet_runie_custom \
  --retmax 40 \
  --refill-directives 60 \
  --min-coverage 0.75 \
  --max-epochs 8

# Strictly offline deterministic replay from the populated SQLite cache
./target/release/bio-suite seqnet-runie \
  --benchmark benchmarks/my_coleoptera_subset.json \
  --db-path cache/seqnet_my_coleoptera.sqlite \
  --db-id CRV-COLEOPTERA-CUSTOM-DB01 \
  --run-dir runs/seqnet_runie_custom_replay \
  --offline
```

#### Expected Outputs & Interpretation
- **Files**: `runs/seqnet_runie_custom/seqnet_supermatrix.nex`, `alignments/<locus>.fasta`, `alignments/supermatrix.fasta`, `alignments/supermatrix_ry3.fasta`, `trees/<locus>.nwk`, `trees/supermatrix.nwk`, `trees/supermatrix_ry3.nwk`, `trees/msc_species_tree.nwk`, and `seqnet_runie_report.json`.
- **Interpretation**: Inspect `supermatrix_rcfv_4state` vs. `supermatrix_rcfv_ry3` (expect substantial compositional heterogeneity reduction under `RY3`), `msc_normalized_quartet_score`, and `validation_supermatrix` / `validation_supermatrix_ry3` / `validation_msc` (`scored_recovered / scored_testable` plus `best_jaccard`, `intruders`, and `missing` for any unresolved reference clade).

---

### Recipe 2: Autonomous Multi-Compartment Study + Alignment Inspection (`bio-suite-supervisor` & `runie-align-view`)

Execute the complete `PREPRINT-26` Isoptera (termite + wood-roach outgroups) multi-compartment study in 100% Native Rust (`biosuite-only`), inspect the run manifest, capture a focal alignment figure clip, and open the interactive desktop viewers.

```bash
# 1. Execute full autonomous 64-species / 16-locus + 12-PopSet skyline + selection + PDB run
./target/release/bio-suite-supervisor run \
  --preset isoptera-termites-26 \
  --design biosuite-only \
  --generations 25000

# 2. Inspect manifest summary, anomaly quarantine count & figure inventory
./target/release/bio-suite-supervisor inspect --run-id runie-native-isoptera-global-26

# 3. Headlessly clip a focal dual DNA+AA window from the aligned supermatrix / CYP450 CDS
./target/release/runie-align-view \
  --input runs/runie-native-isoptera-global-26/alignments/supp_s1_cyp6_p450_cds.fasta \
  --auto-focal \
  --window 60 \
  --mode dual \
  --color okabe-ito \
  --genetic-code 1 \
  --snapshot-svg runs/runie-native-isoptera-global-26/figures/cyp_focal_clip.svg \
  --snapshot-png runs/runie-native-isoptera-global-26/figures/cyp_focal_clip.png \
  --out runs/runie-native-isoptera-global-26/figures/cyp_focal_clip.json

# 4. Launch the 5-Tab Win32 Supervisor GUI (or standalone AlignView GUI)
./target/release/bio-suite-supervisor gui --run-id runie-native-isoptera-global-26
```

#### Expected Outputs & Interpretation
- **Files**: `runs/runie-native-isoptera-global-26/run-manifest.json`, `multi-compartment-report.json`, `alignments/supp_s1..s3`, locked figures in `figures/*.{svg,png,pdf}`, `manuscript/main.tex`, `manuscript/<run-id>-preprint.pdf`, and headless `cyp_focal_clip.{svg,png,json}`.
- **Interpretation**: Verify `escalation_status: "AutonomousResolved"`, check `rcfv_ry3_cleaned` vs. `rcfv_zero_beaker_raw`, confirm `ESS ≥ 200` and `R̂ ≈ 1.00` across the 12 skyline cohorts, and inspect the color-blind-safe Okabe–Ito focal clip for positively selected catalytic residues.

---

### Recipe 3: Fungal `ITS1–5.8S–ITS2` Subunit-Locked Alignment & Haplotype Clustering

Hypervariable fungal `ITS1` and `ITS2` spacers (145–318 bp variation) collapse under naive center-star alignment or when primer amplicons retain asymmetric `18S`/`28S` tails or reverse-complement orientations. `bio-suite mafft-native --strategy einsi` automatically locks the invariant ~158 bp `5.8S` rRNA cistron core and rescues inverted strands before model selection and haplotype MSN clustering.

#### Sample Input (`runs/fungal_its_raw.fasta`)

```fasta
>ASPERGILLUS_FUMIGATUS_01 Aspergillus fumigatus ITS1-5.8S-ITS2
TCCGTAGGTGAACCTGCGGAAGGATCATTACCGAGTGAGGGCCCTCTGGGTCCAACCTCCCACCCGTGTCTATCGTACCTTGTTGCTTCGGCGGGCCCGCCGTTTCGACGGCCGCCGGGGAGGCCTTGCGCCCCCGGGCCCGCGCCCGCCGAAGACCCCAACATGAACGCTGTTCTGAAAGTATGCAGTCTGAGTTGATTATCGTAATCAGTTAAAACTTTCAACAACGGATCTCTTGGTTCCGGCATCGATGAAGAACGCAGCGAAATGCGATAAGTAATGTGAATTGCAGAATTCAGTGAATCATCGAGTCTTTGAACGCACATTGCGCCCCCTGGTATTCCGGGGGGCATGCCTGTCCGAGCGTCATTGCTGCCCTCAAGCACGGCTTGTGTGTTGGGCCCCGTCCCCCTCTCCCGGGGGACGGGCCCGAAAGGCAGCGGCGGCACCGCGTCCGGTCCTCGAGCGTATGGGGCTTTGTCACCTGCTCTGTAGGCCCGGCCGGCGCCAGCCGACACCCAACTTTATTTTTCTAAGGTTGACCTCGGATCAGGTAGGGATACCCGCTGAACTTAAGCATATCAATAAGCGGAGGA
>ASPERGILLUS_FLAVUS_02_REVCOMP Aspergillus flavus antisense amplicon
TCCTCCGCTTATTGATATGCTTAAGTTCAGCGGGTATCCCTACCTGATCCGAGGTCAACCTTAGAAATAAAGTTGGGTGTCGCTGCTGGAGCGCCGGCCGGGCCTACAGAGCAGGTGAATTACCACCCCCATACTCGAGGACCGGACGCGGTGCCGCCGCTGCCTTTCGGGCCCGTCCTCCCGAGAAAGGCACGGGGGCCCAACACACAAGCCGTGCTTGAGGGGCAGCAATGACGCTCGGACAGGCATGCCCCCCGGAATACCAGGGGGCGCAATGTGCGTTCAAAGACTCGATGATTCACTGAATTCTGCAATTCACATTACTTATCGCATTTCGCTGCGTTCTTCATCGATGCCGGAACCAAGAGATCCGTTGTTGAAAGTTTTAACTGATTACGATACTCAACTCAGACTGCATACTTTACAGAACAGCGTTCATGTTGGGGTCTTCGGCGGGCGCGGGCCCGGGGGCGCAAGGCCTCCCCGGCGGCCGTCGAAACGGCGGGCCCGCCGAAGCAACAAGGTACAATAGACACGGGTGGGAGGTTGGACCCAGAGGGCCCTCACTCGGTAATGATCCTTCCGCAGGTTCACCTACGGA
```

#### CLI Execution

```bash
# 1. 6-Stage MAFFT-Mimetic E-INS-i with 5.8S subunit lock & --adjustdirection rescue
./target/release/bio-suite mafft-native \
  --input runs/fungal_its_raw.fasta \
  --strategy einsi \
  --maxiterate 16 \
  --out runs/fungal_its_einsi.fasta

# 2. 24-model Felsenstein pruning ModelTest (or run calibrated Dikarya ITS benchmark)
./target/release/bio-suite modeltest --aligner native --out runs/fungal_its_modeltest.json

# 3. Haplotype Minimum Spanning Network (MSN), H_d, pi, theta_W & Tajima D
./target/release/bio-suite haplo-cluster --out runs/fungal_its_haplo.json
```

#### Expected Outputs & Interpretation
- **Console / File Metrics**: `conserved_58s_anchor_count` confirms `5.8S` core locking across all sequences, `reverse_complemented_count` reports automatically inverted antisense strands (`ASPERGILLUS_FLAVUS_02_REVCOMP` rescued), `fft_phase_anchors_detected` + `local_hat3_residue_pairs` report Radix-2 FFT and Smith–Waterman transitive pairs, and `dvtditr` prints initial vs. final refined `WSP` scores.
- **Interpretation**: Compare the `BIC`-ranked model in `fungal_its_modeltest.json` and inspect `haplo_cluster` metrics (`H_d`, `π`, `θ_W`, Tajima `D`, MSN `intra-cluster-msn` vs. `inter-cluster-bridge` SNP steps). Anchoring on `5.8S` prevents `ITS1` poly-(AT) indels from bleeding into `5.8S` or `ITS2` Helix III CBC stems (`r = 0.9653–0.9707` vs. `MAFFT v7.526`).

---

### Recipe 4: Bacterial ESKAPE Resistome, HGT, Collinearity, Pangenome SV & BGC Triage

Combine chromosomal gene calling, hierarchical AMR/point-mutation detection (`2,253`-node `fam.tsv` hierarchy), tetranucleotide `D_KL` HGT island scanning, minimizer collinearity/SV breakpoints, `rGFA` pangenome superbubbles, and Pfam `GA`-gated biosynthetic gene cluster (`BGC`) detection.

```bash
# 1. Head-to-head ESKAPE AMR & tRNA-island HGT calibration vs. AMRFinderPlus v4.2.7
./target/release/bio-suite amr-compare --out runs/eskape_amr_compare.json

# 2. Sliding-window 256-tetranucleotide D_KL + 64-codon RSCU + attB/IS mobilome HGT scan
./target/release/bio-suite hgt-scan --out runs/eskape_hgt_scan.json

# 3. Whole-chromosome (w,k)-minimizer collinearity & SyRI-style SV breakpoints vs. Minimap2
./target/release/bio-suite synteny-compare --out runs/eskape_synteny.json

# 4. rGFA pangenome graph construction & Onodera-Sadakane-Shibuya superbubble decomposition
./target/release/bio-suite pangenome-compare --out runs/eskape_pangenome.json

# 5. Call NRPS/PKS/Terpene/RiPP/Siderophore BGCs directly on a target bacterial FASTA
./target/release/bio-suite bgc-detect cache/GCF_000014865.1_genome.fasta --out runs/bgc_detect.json
./target/release/bio-suite bgc-compare --out runs/bgc_gecco_compare.json
```

#### Expected Outputs & Interpretation
- **AMR & HGT (`amr-compare` / `hgt-scan`)**: 23-column `AmrElementCall` entries (`ALLELEP`, `EXACTP`, `POINTP`, `POINTN`, `POINT_DISRUPT`) augmented with `hgt_tetranuc_kl_bits`, `hgt_rscu_cosine_dist`, `mobile_context_class`, and `flanking_mobilome_signature` (`tRNA-attB`, `IS26`, `IncFII`/`IncX3`/`IncL/M`). Windows with `Z ≥ 2.50 SD` around `tRNA`/`IS` flanks distinguish horizontally acquired `blaKPC-2`/`blaNDM-1` islands from ameliorated core housekeeping DNA.
- **Synteny & Pangenomes (`synteny-compare` / `pangenome-compare`)**: `PafAlignmentRecord` chains (`tp:A:P` primary vs. `tp:A:S` secondary, `de:f:` divergence), `SyRI` structural variants (`SYN`, `INV`, `INS`/`GI`, `DEL`, `DUP`), and `rGFA` bubble metrics (`H_walk`, Ollivier–Ricci curvature `κ_u,v`, Panacus openness `γ`).
- **BGC Triage (`bgc-detect`)**: Emits `clusters`, `genome_bp`, and `genes_called`, enforcing multi-domain core architectures (`BGC_FAMILIES` + `BGC_FAMILIES_EXTRA`) and Pfam curated gathering (`GA`) cut-offs so housekeeping fatty-acid synthases do not produce false positives.

---

### Recipe 5: Human Genetic Target Triage (GWAS Colocalization & MR → 3D Cavity Docking & mRNA Design)

Chain statistical genetics target validation (log-space Wakefield `ABF` credible sets, Giambartolomei `coloc.abf`, Two-Sample `MR-Egger`, isoform `PSI`/`BAGEL2` CRISPR essentiality) into structural druggability (`fpocket`/Vina `SE(3)` docking) and `CAI × MFE` construct optimization.

```bash
# 1. Log-space Wakefield ABF 95% credible sets & 5-hypothesis eQTL/pQTL colocalization (VAL-SET-018)
./target/release/bio-suite finemap-compare --out runs/target_finemap_coloc.json

# 2. Two-Sample Mendelian Randomization: IVW, MR-Egger pleiotropy intercept & Weighted Median (VAL-SET-019)
./target/release/bio-suite mr-compare --out runs/target_mr_egger.json

# 3. Isoform dPSI / JSD & copy-number-corrected BAGEL2 CRISPR essentiality (VAL-SET-020)
./target/release/bio-suite splicing-crispr-compare --out runs/target_splicing_crispr.json

# 4. 3D Voronoi alpha-sphere druggability & SE(3) Trott-Olson Vina docking (VAL-SET-012 cohort)
./target/release/bio-suite pocket-dock-compare --out runs/target_pocket_dock.json

# 5. Synonymous codon-lattice CAI + Turner-2004 MFE + m1Psi construct optimization (VAL-SET-009)
./target/release/bio-suite codon-opt-compare --out runs/target_codon_opt.json

# 6. Inspect the 32-panel (630-gene) human disease & pharmacogenomic pleiotropy atlas
./target/release/bio-suite disease-atlas --out runs/disease_genes_atlas.json
```

#### Expected Outputs & Interpretation
- **Target Validation Gate**: Prioritize causal candidates with `PIP` concentrated in tight `CS_95` sets and `PP.H4 ≥ 0.90` while rejecting LD-confounded `PP.H3` traps (e.g., `17q21.31` `MAPT` vs. `KANSL1`, `PP.H3 = 0.9998`); require significant `IVW` slope with non-significant `MR-Egger` horizontal pleiotropy intercept `α` and CN-corrected `BAGEL2` `ln BF_gene > 0` (filtering amplicon `DSB` toxicity artifacts like `8q24.21` `PVT1`).
- **Structural & Construct Design**: Screen pockets with `DCA ≤ 4.0 Å`, high Schmidtke–Barril druggability `D_drug`, and sub-`2.0 Å` redocking `RMSD`; verify optimized mRNA constructs improve `CAI` and `MFE` stabilization (`ΔG_opt` vs. wildtype) while keeping the `5′` Kozak window (`-4..+37` nt) unpaired.

---

### Recipe 6: Ancient-DNA Tip-Dating & Single-Species Regional NCBI `PopSet` Generalized Skyline

Perform heterochronous ancient-DNA (`aDNA`) deamination masking, constrained least-squares molecular clock dating (`TimeTreeLSD2`), and piecewise-constant Bayesian Coalescent Skyline `N_e(t)` reconstruction (`runie-mcmc-skyline` vs. `*BEAST v1.10.4`).

#### Sample Input Requirements (Tip-Dated Heterochronous Cohort + Regional `PopSet`)

```fasta
>ALTAI_NEANDERTHAL_122KA | Homo neanderthalensis | age_ka=122.0 | geo_loc=Denisova_Cave_Altai
GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG...
>VINDIJA_3319_45KA | Homo neanderthalensis | age_ka=45.0 | geo_loc=Vindija_Croatia
TATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG...
```

#### CLI Execution

```bash
# 1. Tool #35: Active-set LSD2 relaxed molecular clock & 95% parametric bootstrap chronogram SVG
./target/release/bio-suite timetree-compare --out runs/timetree_lsd2_calibration.json

# 2. Tool #36: De novo 25,000-gen Felsenstein Bayesian Skyline MCMC (20% burn-in, RY3 + aDNA masking)
./target/release/bio-suite mcmc-skyline \
  --generations 25000 \
  --burnin-pct 20 \
  --out runs/runie_mcmc_skyline_25k.json

# Optional: Inspect ancient-DNA 5' C->T / 3' G->A masking directly in AlignView
./target/release/runie-align-view \
  --input runs/ancient_hominin_aligned.fasta \
  --mask-adna \
  --mode ry3 \
  --snapshot-svg runs/adna_ry3_masked.svg
```

#### Why `≥ 1,000 bp` Is Required for Clocks & `N ≥ 30` Regional Conspecific `PopSet`s for Skylines
- **Clock Alignment Floor (`≥ 1,000 bp`)**: In `src/timetree_calibration.rs`, `LSD2` weights branch-length residuals by inverse Poisson sampling variance `w_i = L / (b_i + c / L)`, where branch estimation noise scales as `std_b = sqrt((b_i + c / L) / L)`. Short single-gene barcodes (`< 658 bp` `COX1`) carry high Poisson variance and 3rd-codon transition saturation, distorting clock rates (`CV_rate`) and inflating or collapsing root ages; multi-locus cores or full mitogenomes (`≥ 1,000 bp`, `< 5%` gaps) stabilize branch lengths and two-sided 95% HPD intervals.
- **Skyline Cohort Requirement (`N ≥ 30` Single-Species Regional NCBI `PopSet`)**: Kingman coalescent skyline inference (`src/mcmc_skyline.rs`) assumes sequences are sampled from a **single panmictic, regionally interbreeding population** (`I_m(t) = Σ C(k, 2) · Δt`). Combining multiple species, genera, or globally scattered museum isolates violates panmixia via population structure (Wahlund effect), introducing spurious deep coalescent plateaus that mimic historical bottlenecks or crashes; `N ≥ 30` conspecific isolates from a contiguous regional NCBI `PopSet` (recording `/geo_loc_name`, `/country`, `/lat_lon`, `/isolation_source`) ensure sufficient coalescent event density across epochs (`ESS ≥ 200`, `R̂ ≈ 1.00`).

---

## 2. Genomic Marker Diagnostic Power & Taxonomic Resolution Matrix

Synthesized from `labs/releases/marker-diagnostic-power-matrix.json` and cross-kingdom `0★` failure-regime audits:

| Genomic Marker | Domain | Optimal Diagnostic Window | Anchor vs. Variable Signal Metrics | Saturation / Paralogy Failure Regime | Corrective Rescue Protocol |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`COX1` (`COI` 658 bp)** | Metazoa | Species, sibling complexes & genus (`16.4×–22.1×` gap) | Pos2 `0.000 bits` (`ω = 0.031`) vs. Pos3 `1.842 bits` | **1. Mini-barcodes (`< 200 bp`)**: lose `73%` of 3rd-codon sites (`gap = -0.014`, `38%` boot)<br>**2. `NUMT` paralogs**: neutral drift (`ω = 0.89`) mimics cryptic species<br>**3. Deep divergence (`> 85 Ma`)**: `AT3` saturation collapses nodes | Enforce `≥ 500–658 bp` or pair with `MT-RNR2` (`5.82×` gap); filter `NUMT`s via reading frame & `ω < 0.10`; apply `RY3` / `Dayhoff-6` for deep trees |
| **`16S rRNA` (`rrsA`–`rrsH`)** | Prokaryota | Phylum → Genus (`11.2×` gap; `99.4%` boot) | Stems `0.49 bits` vs. V1–V9 Loops `1.68 bits` | **1. Enteric sister collapse**: *E. coli* intragenomic `rrsA`–`rrsH` divergence (`0.0091`) exceeds inter-species distance to *Salmonella* (`0.0078`, `gap = -0.0013`, `61.5%` boot)<br>**2. ASV inflation**: 4 haplotypes in 1 *E. coli* (`H_d = 0.8952`) | Long-read full `rrnA`–`rrnH` phasing + single-copy `rpoB`/`gyrB` or whole-contig 4-mer `D_KL` (`7.4×`) |
| **`23S rRNA` (`Domain V PTC`)** | Prokaryota | Deep clades & macrolide/linezolid AMR profiling | Helices `0.52 bits` vs. Loops `1.75 bits` | **Uncompensated SNV overcalling**: isolated sub-clonal `A2058G`/`G2576T` calls ignore base-pair structural penalties (`ΔE = +6.4 to +14.7 kcal/mol`) | Verify Potts epistatic couplings (`‖J_2058,2611‖ = 2.642`) + multi-copy `23S` allele dosage |
| **Nuclear `18S rRNA` (`RN18S1`)** | Eukaryota | Supergroup, Kingdom & Phylum (`94.2%` CBCs) | Stems `0.38 bits` vs. Loops `1.41 bits` | **1. Congeneric yeast collapse**: *Candida*/*Saccharomyces* `gap = -0.0001` (`42%` boot)<br>**2. Vertebrate floor**: *Mus* vs. *Rattus* `99.89%` identical across `1,870 nt` (`d_K2P = 0.0011`, `gap = 0.0000`) | Lock `U3`–`U7` cores (`Q-INS-i`) strictly for phylum-level resolution; switch to `ITS` or `COX1`+`MT-RNR2` for species |
| **Nuclear `28S rRNA` (`RN28S1`)** | Eukaryota | Order/family macroevolution & chromatin | Core `0.44 bits` vs. Expansion Segments `1.82 bits` | **G4 polymerase stalling**: human `28S` ES reaches `66.8%–69.4%` GC and `109.66 G4s/kb`, causing dropout & mixed-subunit `18S`+`28S` stagger | Thermostable G4-resolving assembly + single homologous domain windowing (`e.g., D1–D2`); never mix subunits into one population alignment |
| **`ITS1–5.8S–ITS2`** | Fungi & Plants | Species & pathovars (`19.48×` gap, `98.4%` boot) | `5.8S` Core `0.34 bits` vs. `ITS1` `1.94 bits` | **Unanchored indel saturation**: `ITS1` (`145–318 bp`) without `5.8S` collapses above family (`48.6%` gaps, `Ti/Tv = 0.54`, `31%` boot); center-star Gotoh drifts across `18S`/`28S` overhangs (`r = 0.6069`) | `mafft-native --strategy einsi` locking invariant `158 bp` `5.8S` core + `Q-INS-i` `ITS2` Helix II/III CBC verification |
| **`MT-RNR2` (+ `MT-RNR1`)** | Metazoa | Organellar lineage check & dual-marker eDNA (`5.82×` coupled gap) | `0.00 G4s/kb` vs. `28S` `109.66 G4s/kb` | **Aminoglycoside ototoxicity mimicry**: human `MT-RNR1` (`12S`) `m.1555A>G` restores bacterial `1555G:1494C` pairing (`ΔΔG = -4.92 kcal/mol`) | Pair with full `COX1` for metazoan barcoding; screen `MT-RNR1` `m.1555A>G`/`m.1494C>T` in antibacterial off-target panels |
| **`rpoB` / `gyrB`** | Prokaryota | Species & intra-genus bacterial systematics | Single-copy coding purifying selection (`dN/dS << 0.1`) | **HGT & `AT` bias in deep clades**: single housekeeping gene fails across phyla or when codon `GC` shifts steeply | Pair single-copy `rpoB`/`gyrB` species calls with 10-gene tip concordance (`Super-BLAST`) or `RP16` for phylum/domain trees |
| **`RP16` (`Dayhoff-6` / `SR4`)** | Universal (2D/3D) | Phylum → Domain deep divergence (`> 500 Ma`) | `2,596` AA cols across `16` syntenic RPs (`99.4%–99.8%` boot) | **Compositional LBA**: unrecoded `AA-20` drags `GARP` thermophiles or `FYMINK` AT-rich symbionts/CPR together (`RCFV > 0.12`) | Recode `AA-20` to **Dayhoff-6 (`k = 6`)** or **SR4 (`k = 4`)** + `LG+C60+F+G4` (`rp16-compare`) |
| **Nuclear CDS Exons** | Eukaryota | Multi-locus species trees, `MSC`, `dN/dS` & `L_core` clocks | `< 5%` gaps when codon-locked via AA `MAFFT` | **UTR overhang & repeat bleed**: raw `5′/3′ UTR` overhangs (`> 30%–55%` gaps), `cTP` leaders (`RbcS`), `(GCN)_n` Poly-Ala (`HOXD13`), or coiled-coil `PF01576` repeats drive LBA & `+70–95 Myr` clock inflation | Extract longest sense ORF (`extract_longest_sense_orf`), align AA, back-translate (`< 5%` gaps), lock flanking SLiMs (`E-INS-i` / Dual-Track), quarantine periodic repeats |
| **AMR Plasmid Replicons** | Prokaryota | Strain & ICU outbreak cross-species transmission | Core `0.05 bits` vs. Island `1.49 bits` (`Z = +5.14 SD`) | **Chromosomal MLST blindness**: `blaKPC-2` / `blaNDM-1` cross species on `IS26` transposons while chromosomal `D_KL` stays `0.0255–0.0294 bits` | Incompatibility typing (`IncFII`/`IncX3`/`IncL/M`) + `IS26` junction & `tRNA`-boundary `D_KL` (`7.4×` separation) |

---

## 3. Curated Validation Cohorts (`VAL-SET-001`–`VAL-SET-069`) & Verified Preprints (`PREPRINT-01`–`PREPRINT-30`)

### 3.1 Validation Cohorts Overview (`Dev` vs. `Untouched Reserve`)

CRV Science Labs organizes empirical reference data across **69 Validation Set IDs** (`VAL-SET-001` through `VAL-SET-069`; note that `labs-index.json` `validationRegistry` indexes `68` structured records `001`–`065` + `067`–`069`, while `VAL-SET-066-NEMATODA-AGRICULTURAL-PESTS-544RECS` is allocated to `PREPRINT-27` / Discovery `#140`):

| Cohort Range | Primary Biological & Algorithmic Domains | Representative IDs & Structure |
| :--- | :--- | :--- |
| **`VAL-SET-001` – `VAL-SET-005`** | Foundational mitosystematics (`COX1`/`16S`), rRNA (`16S`/`18S`/`23S`/`ITS`), human `GRCh38` `Non-B`/`APOE`/`HTT`, ESKAPE `AMR`/`BGC`, and `MACSE`/`RELAX` pseudogenization | `VAL-SET-001-MITO-COX1-16S` through `VAL-SET-005-PSEUDO-LOSS-MACSE-RELAX` (Dev + Round-1/2 Reserve genomes + negative controls) |
| **`VAL-SET-006` – `VAL-SET-022`** | Core `RuNIE` tool calibrations (12 cohorts each: `6 Dev + 6 Reserve` with dedicated `0🧪` decoys) + `VAL-SET-014`/`015` PopGen `k`-core & repeat-indel sets | `VAL-SET-006` (`Mk+ASC`), `007` (`KaiABC`/`ANM`), `008` (`RP16`), `009` (`Codon-Opt`), `010` (`Spidroin`), `011` (`Kabsch`), `012` (`mfDCA`), `013`–`015` (`PopGen`/`MSN`/`k-core`), `016` (`Hi-C TAD`), `017` (`96-SBS`/`Chronos`), `018` (`ABF`/`coloc`), `019` (`MR-Egger`), `020` (`PSI`/`BAGEL2`), `021` (`LZ76`/`DFA`), `022` (`Super-BLAST`) |
| **`VAL-SET-023` – `VAL-SET-039`** | Deep-time Step-Up Tier 1–3 syntheses (`24–36` cohorts, `1.44–9.20 Mb`) + Dual-Track sub-domain partitioning & `B = 50–500` bootstrap audits | `023` (*Asgard*), `024` (*NCLDV*), `025` (Proto-Mitochondria), `026`–`028` (*Ctenophora* macrosynteny/myosin/Hox-Wnt), `029`–`031` (*Microsporidia*, *Ecdysozoa*, *Placozoa*), `032` (*Archaeplastida* plastid), `033` (*RAG*/*VLR*), `034`–`035` (*Titin* & Dual-Track IDR), `036`–`039` (Bioluminescence, Venoms, Basal Metazoa `B=500`, Deep-Node Misspecification) |
| **`VAL-SET-040` – `VAL-SET-069`** | `TimeTreeLSD2` (`040`), clade-wide relaxed-clock & `3-Way` multifactorial sweeps (`041`–`055`), Bayesian Skyline (`056`–`060`), and `544`-record multi-compartment `bio-suite-supervisor` studies (`061`–`069`) | `040` (`LSD2` 12-cohort), `041`–`053` (Primates, Theropoda–Aves, Human OOA, Basal Metazoa, Mammalia, Cambrian, Plastid, Tetrapoda, Synapsida, Hymenoptera, Lepidoptera, Coleoptera, Culicidae), `054`–`055` (*Pancrustacea* `3-Way` & `N×L`), `056` (Neanderthal Skyline), `057`–`060` (Coleoptera/Primate/Rodent/Rhinolophus), `061`–`069` (`Anopheles`, `Bemisia`, Snails, Nudibranchs, *Isoptera*, *Nematoda*, *Acanthochitonidae*, CN/AU Pests, U.S. Pests) |

### 3.2 Empirically Verified Preprints Index (`PREPRINT-01`–`PREPRINT-30`)

| ID | Preprint Reader URL | Companion Discovery URL | Master Concept DOI | Primary `VAL-SET` |
| :--- | :--- | :--- | :--- | :--- |
| `PREPRINT-01` | [`runie-automated-bioinformatics-preprint`](https://crvscience.com/labs/preprints/runie-automated-bioinformatics-preprint) | [`runie-automated-bioinformatics-preprint`](https://crvscience.com/labs/discoveries/runie-automated-bioinformatics-preprint) | [`10.5281/zenodo.23969275`](https://doi.org/10.5281/zenodo.23969275) | `VAL-SET-001`–`066` |
| `PREPRINT-02` | [`human-ooa-l3-mn-preprint`](https://crvscience.com/labs/preprints/human-ooa-l3-mn-preprint) | [`human-ooa-l3-mn-mitogenome`](https://crvscience.com/labs/discoveries/human-ooa-l3-mn-mitogenome) | [`10.5281/zenodo.23970546`](https://doi.org/10.5281/zenodo.23970546) | `VAL-SET-043` |
| `PREPRINT-03` | [`theropoda-crown-aves-preprint`](https://crvscience.com/labs/preprints/theropoda-crown-aves-preprint) | [`theropoda-crown-aves-timetree-kpg`](https://crvscience.com/labs/discoveries/theropoda-crown-aves-timetree-kpg) | [`10.5281/zenodo.23971260`](https://doi.org/10.5281/zenodo.23971260) | `VAL-SET-042` |
| `PREPRINT-04` | [`primate-evolution-timetree-preprint`](https://crvscience.com/labs/preprints/primate-evolution-timetree-preprint) | [`primate-evolution-timetree-chronogram`](https://crvscience.com/labs/discoveries/primate-evolution-timetree-chronogram) | [`10.5281/zenodo.23971921`](https://doi.org/10.5281/zenodo.23971921) | `VAL-SET-041` |
| `PREPRINT-05` | [`basal-metazoa-timetree-preprint`](https://crvscience.com/labs/preprints/basal-metazoa-timetree-preprint) | [`cteno-porifera-cnidaria-timetree`](https://crvscience.com/labs/discoveries/cteno-porifera-cnidaria-timetree) | [`10.5281/zenodo.23974572`](https://doi.org/10.5281/zenodo.23974572) | `VAL-SET-044` |
| `PREPRINT-06` | [`mammalia-kpg-supertree-preprint`](https://crvscience.com/labs/preprints/mammalia-kpg-supertree-preprint) | [`mammalia-kpg-supertree-chronogram`](https://crvscience.com/labs/discoveries/mammalia-kpg-supertree-chronogram) | [`10.5281/zenodo.23976160`](https://doi.org/10.5281/zenodo.23976160) | `VAL-SET-045` |
| `PREPRINT-07` | [`cambrian-explosion-bilaterian-preprint`](https://crvscience.com/labs/preprints/cambrian-explosion-bilaterian-preprint) | [`cambrian-explosion-bilaterian-tree`](https://crvscience.com/labs/discoveries/cambrian-explosion-bilaterian-tree) | [`10.5281/zenodo.23977970`](https://doi.org/10.5281/zenodo.23977970) | `VAL-SET-046` |
| `PREPRINT-08` | [`plastid-cyanobacteria-timetree-preprint`](https://crvscience.com/labs/preprints/plastid-cyanobacteria-timetree-preprint) | [`plastid-cyanobacteria-timetree`](https://crvscience.com/labs/discoveries/plastid-cyanobacteria-timetree) | [`10.5281/zenodo.23979910`](https://doi.org/10.5281/zenodo.23979910) | `VAL-SET-047` |
| `PREPRINT-09` | [`tetrapod-fin-limb-timetree-preprint`](https://crvscience.com/labs/preprints/tetrapod-fin-limb-timetree-preprint) | [`tetrapod-fin-limb-timetree`](https://crvscience.com/labs/discoveries/tetrapod-fin-limb-timetree) | [`10.5281/zenodo.23988727`](https://doi.org/10.5281/zenodo.23988727) | `VAL-SET-048` |
| `PREPRINT-10` | [`synapsida-mammaliaformes-timetree-preprint`](https://crvscience.com/labs/preprints/synapsida-mammaliaformes-timetree-preprint) | [`synapsida-mammaliaformes-timetree`](https://crvscience.com/labs/discoveries/synapsida-mammaliaformes-timetree) | [`10.5281/zenodo.23991261`](https://doi.org/10.5281/zenodo.23991261) | `VAL-SET-049` |
| `PREPRINT-11` | [`hymenoptera-radiation-eusociality-timetree-preprint`](https://crvscience.com/labs/preprints/hymenoptera-radiation-eusociality-timetree-preprint) | [`hymenoptera-radiation-eusociality-timetree`](https://crvscience.com/labs/discoveries/hymenoptera-radiation-eusociality-timetree) | [`10.5281/zenodo.23992890`](https://doi.org/10.5281/zenodo.23992890) | `VAL-SET-050` |
| `PREPRINT-12` | [`lepidoptera-ditrysia-timetree-cox1-gap-preprint`](https://crvscience.com/labs/preprints/lepidoptera-ditrysia-timetree-cox1-gap-preprint) | [`lepidoptera-ditrysia-timetree-cox1-gap`](https://crvscience.com/labs/discoveries/lepidoptera-ditrysia-timetree-cox1-gap) | [`10.5281/zenodo.23994485`](https://doi.org/10.5281/zenodo.23994485) | `VAL-SET-051` |
| `PREPRINT-13` | [`coleoptera-phylogenomics-pcwde-hgt-preprint`](https://crvscience.com/labs/preprints/coleoptera-phylogenomics-pcwde-hgt-preprint) | [`coleoptera-phylogenomics-pcwde-hgt`](https://crvscience.com/labs/discoveries/coleoptera-phylogenomics-pcwde-hgt) | [`10.5281/zenodo.24031323`](https://doi.org/10.5281/zenodo.24031323) | `VAL-SET-052` |
| `PREPRINT-14` | [`culicidae-phylogenomics-hematophagy-preprint`](https://crvscience.com/labs/preprints/culicidae-phylogenomics-hematophagy-preprint) | [`culicidae-phylogenomics-hematophagy-d7`](https://crvscience.com/labs/discoveries/culicidae-phylogenomics-hematophagy-d7) | [`10.5281/zenodo.24039858`](https://doi.org/10.5281/zenodo.24039858) | `VAL-SET-053` |
| `PREPRINT-15` | [`pancrustacea-hexapoda-3way-preprint`](https://crvscience.com/labs/preprints/pancrustacea-hexapoda-3way-preprint) | [`pancrustacea-hexapoda-3way-runie`](https://crvscience.com/labs/discoveries/pancrustacea-hexapoda-3way-runie) | [`10.5281/zenodo.24045575`](https://doi.org/10.5281/zenodo.24045575) | `VAL-SET-054` |
| `PREPRINT-16` | [`multifactorial-nxl-clock-curve-preprint`](https://crvscience.com/labs/preprints/multifactorial-nxl-clock-curve-preprint) | [`multifactorial-nxl-clock-curve-3way`](https://crvscience.com/labs/discoveries/multifactorial-nxl-clock-curve-3way) | [`10.5281/zenodo.24049860`](https://doi.org/10.5281/zenodo.24049860) | `VAL-SET-055` |
| `PREPRINT-17` | [`neanderthal-mcmc-skyline-preprint`](https://crvscience.com/labs/preprints/neanderthal-mcmc-skyline-preprint) | [`neanderthal-mcmc-skyline-crash`](https://crvscience.com/labs/discoveries/neanderthal-mcmc-skyline-crash) | [`10.5281/zenodo.24055714`](https://doi.org/10.5281/zenodo.24055714) | `VAL-SET-056` |
| `PREPRINT-18` | [`coleoptera-ecosystem-function-preprint`](https://crvscience.com/labs/preprints/coleoptera-ecosystem-function-preprint) | [`coleoptera-ecosystem-function-skyline`](https://crvscience.com/labs/discoveries/coleoptera-ecosystem-function-skyline) | [`10.5281/zenodo.24058171`](https://doi.org/10.5281/zenodo.24058171) | `VAL-SET-057` |
| `PREPRINT-19` | [`primate-africa-americas-radiation-preprint`](https://crvscience.com/labs/preprints/primate-africa-americas-radiation-preprint) | [`primate-africa-americas-radiation-skyline`](https://crvscience.com/labs/discoveries/primate-africa-americas-radiation-skyline) | [`10.5281/zenodo.24061361`](https://doi.org/10.5281/zenodo.24061361) | `VAL-SET-058` |
| `PREPRINT-20` | [`rodent-north-america-radiation-preprint`](https://crvscience.com/labs/preprints/rodent-north-america-radiation-preprint) | [`rodent-north-america-radiation-skyline`](https://crvscience.com/labs/discoveries/rodent-north-america-radiation-skyline) | [`10.5281/zenodo.24066499`](https://doi.org/10.5281/zenodo.24066499) | `VAL-SET-059` |
| `PREPRINT-21` | [`rhinolophidae-asia-radiation-preprint`](https://crvscience.com/labs/preprints/rhinolophidae-asia-radiation-preprint) | [`rhinolophidae-asia-radiation-astral-skyline`](https://crvscience.com/labs/discoveries/rhinolophidae-asia-radiation-astral-skyline) | [`10.5281/zenodo.24070498`](https://doi.org/10.5281/zenodo.24070498) | `VAL-SET-060` |
| `PREPRINT-22` | [`anopheles-global-radiation-preprint`](https://crvscience.com/labs/preprints/anopheles-global-radiation-preprint) | [`anopheles-global-radiation-native-biosuite`](https://crvscience.com/labs/discoveries/anopheles-global-radiation-native-biosuite) | [`10.5281/zenodo.24078829`](https://doi.org/10.5281/zenodo.24078829) | `VAL-SET-061` |
| `PREPRINT-23` | [`bemisia-global-radiation-preprint`](https://crvscience.com/labs/preprints/bemisia-global-radiation-preprint) | [`bemisia-whitefly-global-radiation`](https://crvscience.com/labs/discoveries/bemisia-whitefly-global-radiation) | [`10.5281/zenodo.24093136`](https://doi.org/10.5281/zenodo.24093136) | `VAL-SET-062` |
| `PREPRINT-24` | [`invasive-snails-au-nz-preprint`](https://crvscience.com/labs/preprints/invasive-snails-au-nz-preprint) | [`invasive-snails-au-nz-phylogenomics`](https://crvscience.com/labs/discoveries/invasive-snails-au-nz-phylogenomics) | [`10.5281/zenodo.24095711`](https://doi.org/10.5281/zenodo.24095711) | `VAL-SET-063` |
| `PREPRINT-25` | [`nudibranch-global-radiation-preprint`](https://crvscience.com/labs/preprints/nudibranch-global-radiation-preprint) | [`nudibranch-global-radiation-phylogenomics`](https://crvscience.com/labs/discoveries/nudibranch-global-radiation-phylogenomics) | [`10.5281/zenodo.24107446`](https://doi.org/10.5281/zenodo.24107446) | `VAL-SET-064` |
| `PREPRINT-26` | [`isoptera-global-radiation-preprint`](https://crvscience.com/labs/preprints/isoptera-global-radiation-preprint) | [`isoptera-global-radiation-phylogenomics`](https://crvscience.com/labs/discoveries/isoptera-global-radiation-phylogenomics) | [`10.5281/zenodo.24116968`](https://doi.org/10.5281/zenodo.24116968) | `VAL-SET-065` |
| `PREPRINT-27` | [`nematoda-agricultural-pests-preprint`](https://crvscience.com/labs/preprints/nematoda-agricultural-pests-preprint) | [`nematoda-agricultural-pests-phylogenomics`](https://crvscience.com/labs/discoveries/nematoda-agricultural-pests-phylogenomics) | [`10.5281/zenodo.24223794`](https://doi.org/10.5281/zenodo.24223794) | `VAL-SET-066` |
| `PREPRINT-28` | [`acanthochitonidae-phylogenomics-preprint`](https://crvscience.com/labs/preprints/acanthochitonidae-phylogenomics-preprint) | [`acanthochitonidae-phylogenomics`](https://crvscience.com/labs/discoveries/acanthochitonidae-phylogenomics) | [`10.5281/zenodo.24263607`](https://doi.org/10.5281/zenodo.24263607) | `VAL-SET-067` |
| `PREPRINT-29` | [`china-australia-arthropod-pests-preprint`](https://crvscience.com/labs/preprints/china-australia-arthropod-pests-preprint) | [`china-australia-arthropod-pests`](https://crvscience.com/labs/discoveries/china-australia-arthropod-pests) | [`10.5281/zenodo.24295798`](https://doi.org/10.5281/zenodo.24295798) | `VAL-SET-068` |
| `PREPRINT-30` | [`us-agricultural-arthropod-pests-preprint`](https://crvscience.com/labs/preprints/us-agricultural-arthropod-pests-preprint) | [`us-agricultural-arthropod-pests`](https://crvscience.com/labs/discoveries/us-agricultural-arthropod-pests) | [`10.5281/zenodo.24359245`](https://doi.org/10.5281/zenodo.24359245) | `VAL-SET-069` |
