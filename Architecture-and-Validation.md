# CRV Science Labs — Architecture, Modules & Validation

**Version**: `0.4.0`  
**Repository**: `crvscience-labs`

## Source Modules (`src/`)
- `src/agent.rs`
- `src/align_viewer.rs`
- `src/amr_hgt.rs`
- `src/anopheles_biosuite.rs`
- `src/asgard_tier_synthesis.rs`
- `src/avian_systematics.rs`
- `src/bgc_mine.rs`
- `src/bio_suite_gui.rs`
- `src/chrom_condensate_calibration.rs`
- `src/clonal_synth_calibration.rs`
- `src/coalescent.rs`
- `src/codon_opt_calibration.rs`
- `src/codon_selection.rs`
- `src/complexity.rs`
- `src/dag_pipelines.rs`
- `src/dca_coevo_calibration.rs`
- `src/disease_panels.rs`
- `src/fetch.rs`
- `src/figure_generator.rs`
- `src/finemap_coloc_calibration.rs`
- `src/gene_caller.rs`
- `src/genome_target.rs`
- `src/graphical_reports.rs`
- `src/haplotype.rs`
- `src/htt_repeat_expansion.rs`
- `src/kabsch_tm_calibration.rs`
- `src/kaiabc_allostery_calibration.rs`
- `src/kmer_complexity_calibration.rs`
- `src/lib.rs`
- `src/mafft_native.rs`
- `src/main.rs`
- `src/mcmc_skyline.rs`
- `src/mito_tier_synthesis.rs`
- `src/mk_morpho_calibration.rs`
- `src/modeltest.rs`
- `src/mr_twas_calibration.rs`
- `src/msa_calibration.rs`
- `src/na_structure_1d2d3d.rs`
- `src/ncldv_tier_synthesis.rs`
- `src/nonb_dna.rs`
- `src/orthology.rs`
- `src/pangenome.rs`
- `src/partitioned_modeltest.rs`
- `src/phylo.rs`
- `src/pipelines.rs`
- `src/pocket_dock.rs`
- `src/popgen_calibration.rs`
- `src/privacy.rs`
- `src/prng_util.rs`
- `src/profile_hmm.rs`
- `src/pseudo_loss_calibration.rs`
- `src/repeat_motif_calibration.rs`
- `src/rna_fold.rs`
- `src/rp16_supermatrix_calibration.rs`
- `src/runie.rs`
- `src/runie_tools.rs`
- `src/seqnet_runie.rs`
- `src/splicing_crispr_calibration.rs`
- `src/super_blast.rs`
- `src/super_blast_calibration.rs`
- `src/supermatrix_audit_util.rs`
- `src/supermatrix_viz.rs`
- `src/supervisor.rs`
- `src/supervisor_acanthochitonidae.rs`
- `src/supervisor_basal_metazoa.rs`
- `src/supervisor_basal_metazoa_figures.rs`
- `src/supervisor_basal_metazoa_manuscript.rs`
- `src/supervisor_china_aus_pests.rs`
- `src/supervisor_china_aus_pests_manuscript.rs`
- `src/supervisor_figures.rs`
- `src/supervisor_isoptera.rs`
- `src/supervisor_manuscript.rs`
- `src/supervisor_nematoda.rs`
- `src/supervisor_nudibranchs.rs`
- `src/supervisor_snails.rs`
- `src/supervisor_study.rs`
- `src/supervisor_us_ag_pests.rs`
- `src/supervisor_us_ag_pests_manuscript.rs`
- `src/sweep.rs`
- `src/synteny.rs`
- `src/timetree_calibration.rs`
- `src/tree_builder.rs`

## Test Suites (`tests/`)
- `tests/core_fidelity.rs`

## Preprints & Documentation
- Preprint PDF: `Preprints/acanthochitonidae-phylogenomics-preprint.pdf`
- Preprint PDF: `Preprints/anopheles-global-radiation-preprint.pdf`
- Preprint PDF: `Preprints/basal-metazoa-timetree-preprint.pdf`
- Preprint PDF: `Preprints/bemisia-global-radiation-preprint.pdf`
- Preprint PDF: `Preprints/cambrian-explosion-bilaterian-preprint.pdf`
- Preprint PDF: `Preprints/coleoptera-ecosystem-function-preprint.pdf`
- Preprint PDF: `Preprints/coleoptera-phylogenomics-pcwde-hgt-preprint.pdf`
- Preprint PDF: `Preprints/culicidae-phylogenomics-hematophagy-preprint.pdf`
- Preprint PDF: `Preprints/human-ooa-l3-mn-preprint.pdf`
- Preprint PDF: `Preprints/hymenoptera-radiation-eusociality-timetree-preprint.pdf`
- Preprint PDF: `Preprints/invasive-snails-au-nz-preprint.pdf`
- Preprint PDF: `Preprints/isoptera-global-radiation-preprint.pdf`
- Preprint PDF: `Preprints/lepidoptera-ditrysia-timetree-cox1-gap-preprint.pdf`
- Preprint PDF: `Preprints/mammalia-kpg-supertree-preprint.pdf`
- Preprint PDF: `Preprints/multifactorial-nxl-clock-curve-preprint.pdf`
- Preprint PDF: `Preprints/neanderthal-mcmc-skyline-preprint.pdf`
- Preprint PDF: `Preprints/nematoda-agricultural-pests-preprint.pdf`
- Preprint PDF: `Preprints/nudibranch-global-radiation-preprint.pdf`
- Preprint PDF: `Preprints/pancrustacea-hexapoda-3way-preprint.pdf`
- Preprint PDF: `Preprints/plastid-cyanobacteria-timetree-preprint.pdf`
- Preprint PDF: `Preprints/primate-africa-americas-radiation-preprint.pdf`
- Preprint PDF: `Preprints/primate-evolution-timetree-preprint.pdf`
- Preprint PDF: `Preprints/rhinolophidae-asia-radiation-preprint.pdf`
- Preprint PDF: `Preprints/rodent-north-america-radiation-preprint.pdf`
- Preprint PDF: `Preprints/runie-automated-bioinformatics-preprint.pdf`
- Preprint PDF: `Preprints/synapsida-mammaliaformes-timetree-preprint.pdf`
- Preprint PDF: `Preprints/tetrapod-fin-limb-timetree-preprint.pdf`
- Preprint PDF: `Preprints/theropoda-crown-aves-preprint.pdf`
- Doc: `docs/discoveries_and_critical_reports.md`
- Doc: `docs/runie_architecture_and_studies.md`
- Doc: `docs/supervisor_and_gui_guide.md`
- Doc: `docs/tool_benchmark_matrix.md`
- Doc: `docs/validation_and_calibration_process.md`

## Standard Build & Test
```bash
cargo test --release
```
