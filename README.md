# nf-index
 
nf-index is a set of Nextflow pipelines that build a consensus index of regulatory elements from per-sample calls, project every sample onto that index as element × sample matrices, normalize the signal and run follow-up analyses.
 
We have used it to build two kinds of index:
- **DNase I hypersensitive sites (DHSs)**, from [hotspot3](https://github.com/vierstralab/hotspot3) peak calls.
- **Consensus footprints**, from per-sample footprint calls.
 
The code and output files call an index element a "DHS" in both cases (`dhs_id`, `autosomal_dhs`, `masterlist_DHSs_*`), and so does this README.
 
The main steps are:
- **Build the index** (`build_masterlist.nf`): merge the per-sample peaks into consensus DHSs with the approach of [Meuleman et al., 2020](https://www.nature.com/articles/s41586-020-2559-3), and annotate them with GC content, GENCODE and RepeatMasker.
- **Generate matrices** (`generate_matrices.nf`): for each DHS and sample, extract read counts, peak presence, density, p-values and background.
- **Normalize** (`normalize_signal.nf`): lowess normalization, then the DESeq2 variance-stabilizing transformation (VST) and variance partition.
- **Core sets** (`core_sets.nf`, optional): find the DHSs consistently accessible within each group of samples.
- **Differential accessibility** (`differential_deseq.nf`, optional): DESeq2 tests between groups.
 
The per-sample inputs (filtered CRAM, peaks, normalized density, fit statistics, p-values) are the outputs of [nf-aligning](https://github.com/vierstralab/nf-aligning). Each step passes its results to the next as a zarr-backed [AnnData](https://anndata.readthedocs.io/) object:
 
```
per-sample peaks
  └─ build_masterlist.nf ──► index.anndata.zarr
       └─ generate_matrices.nf ──► index+matrices.anndata.zarr
            ├─ normalize_signal.nf ──► index+matrices+normalized.anndata.zarr
            └─ core_sets.nf ──► core_sets/
```
 
⚠️ With the `Altius` profile, failed tasks are ignored and the run continues, so a finished run can be incomplete. Check the results after each step, see [Check that a run is complete](#check-that-a-run-is-complete).
 
Coding agents: read [AGENTS.md](AGENTS.md) first.
 
## Table of contents
 
- [Installation](#installation)
  - [Prerequisites](#prerequisites)
  - [1. Clone the repository](#1-clone-the-repository)
  - [2. Create the conda environment](#2-create-the-conda-environment)
  - [3. Set the parameters](#3-set-the-parameters)
  - [4. Configure the compute environment](#4-configure-the-compute-environment)
- [Parameters](#parameters)
- [Usage](#usage)
  - [Samples file](#samples-file)
  - [Build the index](#build-the-index)
  - [Generate matrices](#generate-matrices)
  - [Normalize the signal](#normalize-the-signal)
  - [Normalize new samples with an existing model](#normalize-new-samples-with-an-existing-model)
  - [Core sets](#core-sets)
  - [Differential accessibility](#differential-accessibility)
  - [Run pipeline steps separately](#run-pipeline-steps-separately)
  - [Check that a run is complete](#check-that-a-run-is-complete)
- [Output files](#output-files)
  - [Main outputs](#main-outputs)
  - [AnnData contents](#anndata-contents)
  - [Core set files](#core-set-files)
- [Unmaintained code](#unmaintained-code)
- [Authors](#authors)
 
# Installation
 
## Prerequisites
- [Nextflow](https://www.nextflow.io/) (the conda environment includes 23.10.1)
- [conda or mamba](https://conda.io)
- A compute cluster or other Nextflow executor (see [4. Configure the compute environment](#4-configure-the-compute-environment)). Large indices (10,000+ samples) need nodes with hundreds of GB to about 2 TB of memory
 
## 1. Clone the repository
```bash
git clone https://github.com/vierstralab/nf-index.git
cd nf-index
```
 
## 2. Create the conda environment
 
```bash
mamba env create -n super-index -f environment.yml
```
 
Every process runs in this environment. Set `conda` in `params.config` to its path, for example `/home/<user>/miniconda3/envs/super-index`.
 
These command-line tools are not in `environment.yml` and must be installed into the same environment:
 
| Tool | Used by | Source |
|---|---|---|
| `hotspot3-pvals` | `generate_matrices.nf` | [hotspot3](https://github.com/vierstralab/hotspot3) |
| `normalize-matrix`, `qc-normalization` | `normalize_signal.nf` | TODO: add link |
 
`bin/index_scripts/writeRowsPerChunkForMatrices` is a prebuilt Linux x86-64 binary. If it doesn't run on your system, rebuild it:
 
```bash
cd bin/index_scripts
g++ -O3 -o writeRowsPerChunkForMatrices writeRowsPerChunkForMatrices.cpp
```
 
## 3. Set the parameters
 
Fill in the reference files in `params.config` (see [Parameters](#parameters)). `params.config` is a symlink to the human GRCh38 config, `params.human.config`; `params.mouse.config` is the mm10 version. To switch to mouse, run `ln -sf params.mouse.config params.config`. The paths in both point to the Altius cluster and need to be replaced with your own.
 
Any parameter can also be set on the command line with `--<parameter> <value>`.
 
## 4. Configure the compute environment
 
The pipeline doesn't depend on a specific cluster. `-profile Altius` in the examples below is the SLURM profile used at Altius. `new_cluster` and `old_cluster` only change the queues and are combined with it, e.g. `-profile Altius,new_cluster`.
 
To run elsewhere, add a profile for your own executor to `nextflow.config`. It should set the memory for each label the processes use, for example:
 
```groovy
profiles {
    slurm {
        process {
            executor = 'slurm'
            queue = 'your-queue-name'
            memory = { 5.GB * task.attempt }
            withLabel: bg_params { memory = { 10.GB * task.attempt } }
            withLabel: medmem { memory = { 50.GB * task.attempt } }
            withLabel: highmem { memory = { 450.GB * task.attempt } }
            withLabel: bigmem {
                cpus = 50
                memory = 1900.GB
            }
        }
        conda.enabled = true
    }
}
```
 
and run with `-profile slurm` in place of `-profile Altius`. The memory values are the ones used at Altius for large indices; smaller datasets need less. See the Nextflow docs on [executors](https://www.nextflow.io/docs/latest/executor.html) and [config profiles](https://www.nextflow.io/docs/latest/config.html#config-profiles).
 
# Parameters
 
Set in `params.config`; the paths there are examples from the human GRCh38 configuration.
 
| Parameter | Description |
|---|---|
| `conda` | Path to the conda environment used by every process |
| `outdir` | Output directory (default `output` in the launch directory) |
| `samples_file` | Tab-separated samples file (see [Samples file](#samples-file)) |
 
Used by `build_masterlist.nf`:
 
| Parameter | Description |
|---|---|
| `index_peaks_column` | Column of `samples_file` with the peaks used to build the index (default `peaks_file_0.001fdr`) |
| `chrom_sizes` | Chromosome sizes |
| `genome_fasta` | Reference genome FASTA. Also used by `generate_matrices.nf` to read CRAMs |
| `mappable_not_blacklist_file` | Mappable positions outside the blacklist (BED, gzipped), used for the GC content annotation |
| `gencode` | GENCODE annotation (GFF3, gzipped) |
| `repeats` | RepeatMasker annotation (`rmsk.txt.gz` from UCSC) |
| `index_dir` | Existing build to re-annotate, used only by `-entry annotateMasterlist` (default `outdir`) |
 
Used by `generate_matrices.nf`:
 
| Parameter | Description |
|---|---|
| `index_anndata` | Index from `build_masterlist.nf` (default `<outdir>/zarr/index.anndata.zarr`) |
| `matrix_peaks_column` | Column of `samples_file` with the peaks used for the `binary` layer (default `peaks_file_0.01fdr`) |
| `nuclear_chrom_sizes` | Nuclear chromosome sizes, passed to `hotspot3-pvals` |
 
Used by `normalize_signal.nf`:
 
| Parameter | Description |
|---|---|
| `matrices_anndata` | AnnData from `generate_matrices.nf` (default `<outdir>/zarr/index+matrices.anndata.zarr`). Also used by `core_sets.nf` |
| `normalization_layer` | Signal to normalize: `counts` (default) or `bg_corrected_agg_cutcounts` |
| `dhs_mask_name` | Boolean `var` column selecting the DHSs to normalize (default `autosomal_dhs`) |
| `vst_design_formula` | DESeq2 design formula for the VST |
| `variance_partition_formula` | Formula for variancePartition |
| `chunk_size` | Number of DHSs per variance partition job (default 5000) |
| `template_anndata` | Previously normalized AnnData, used only by the `existingModel*` entries |
 
Used by `core_sets.nf`:
 
| Parameter | Description |
|---|---|
| `grouping_column` | Sample metadata column that defines the groups. Required, no default |
| `core_set_correction_method` | How p-values are combined across samples: `cauchy` (default) or `stouffer` |
| `core_set_n_shuffles` | Number of sample orderings used for the saturation curves (default 1000) |
 
# Usage
 
Run the steps in order from the **same launch directory**, so that each one finds the output of the previous one. A typical full run:
 
```bash
nextflow run build_masterlist.nf -profile Altius -resume --samples_file samples.tsv
nextflow run generate_matrices.nf -profile Altius -resume --samples_file samples.tsv
nextflow run normalize_signal.nf -profile Altius -resume
nextflow run core_sets.nf -profile Altius -resume --grouping_column <column>
```
 
## Samples file
 
`samples.tsv` is tab-separated with a header row and one row per sample. The same file can be used for all steps. Paths in the last column are relative to the nf-aligning `outdir`; use absolute paths in the file.
 
| Column | Used by | Description | nf-aligning output |
|---|---|---|---|
| `sample_id` | all | Unique sample identifier. Must match column 4 of the sample's peak file | |
| `peaks_file_0.001fdr` | `build_masterlist.nf` | Peaks used to build the index | `<sample_id>/fdr0.001/<sample_id>.peaks.fdr0.001.bed.gz` |
| `peaks_file_0.01fdr` | `generate_matrices.nf` | Peaks used for the `binary` layer | `<sample_id>/fdr0.01/<sample_id>.peaks.fdr0.01.bed.gz` |
| `cram_file` | `generate_matrices.nf` | Filtered alignments (CRAM or BAM) | `<sample_id>/<sample_id>.filtered.cram` |
| `cram_index` | `generate_matrices.nf` | (Optional) Alignment index, defaults to `<cram_file>.crai` | `<sample_id>/<sample_id>.filtered.cram.crai` |
| `normalized_density_bw` | `generate_matrices.nf` | Normalized density | `<sample_id>/<sample_id>.normalized_density.bw` |
| `hotspot3_fit_stats_file` | `generate_matrices.nf` | Background fit statistics | `<sample_id>/<sample_id>.fit_stats.bed.gz` |
| `hotspot3_pvals_parquet` | `generate_matrices.nf` | Per-base p-values | `<sample_id>/<sample_id>.pvals.parquet` |
 
Add any sample metadata needed later as extra columns. `generate_matrices.nf` copies them to the AnnData `obs` table, where the next steps look for:
- the variables in `vst_design_formula` (by default `core_annotation`, `extended_annotation`) and `variance_partition_formula` (by default `nuclear_dup_rate`, `SPOT3_score`, `nuclear_reads`, `alignment_quality`);
- `nuclear_reads`, if `normalization_layer` is `bg_corrected_agg_cutcounts`;
- the `grouping_column` for core sets.
 
```tsv
sample_id	peaks_file_0.001fdr	peaks_file_0.01fdr	cram_file	normalized_density_bw	hotspot3_fit_stats_file	hotspot3_pvals_parquet
LIB001	/data/LIB001/fdr0.001/LIB001.peaks.fdr0.001.bed.gz	/data/LIB001/fdr0.01/LIB001.peaks.fdr0.01.bed.gz	/data/LIB001/LIB001.filtered.cram	/data/LIB001/LIB001.normalized_density.bw	/data/LIB001/LIB001.fit_stats.bed.gz	/data/LIB001/LIB001.pvals.parquet
```
 
Peak files used to build the index can be gzipped or plain BED. Their first 7 columns must be `chrom`, `start`, `end`, `sample_id`, `score`, `density_summit`, `wavelet_summit`, as in hotspot3 peak files. To index other elements, such as footprints, write them in the same layout.
 
## Build the index
 
```bash
nextflow run build_masterlist.nf -profile Altius -resume --samples_file samples.tsv
```
 
1. Concatenates and sorts all peaks, and splits the genome into independent chunks.
2. Builds the DHSs in each chunk and resolves overlaps between them, giving three sets: `all`, `nonovl_core` (cores don't overlap) and `nonovl_any` (no overlaps).
3. Merges the chunks into genome-wide masterlists.
4. Builds the binary DHS × sample matrix of which samples contributed a peak to each DHS.
5. Annotates the `all` masterlist and saves it with the binary matrix to `index.anndata.zarr`.
 
The index code in `bin/index_scripts/` is by Wouter Meuleman and Eric Rynes.
 
## Generate matrices
 
```bash
nextflow run generate_matrices.nf -profile Altius -resume --samples_file samples.tsv
```
 
Extracts one value per DHS from each sample and saves the matrices as AnnData layers:
 
| Layer | Content |
|---|---|
| `counts` | Reads overlapping the DHS (`featureCounts`, with `-p` for paired-end data) |
| `binary` | Whether the DHS overlaps a peak by at least 50% of either one |
| `density` | Maximum normalized density at the DHS summit |
| `neglog10_pvals` | -log10 p-value of the DHS, from `hotspot3-pvals` |
| `mean_bg_agg_cutcounts` | Mean background at the DHS summit, from the hotspot3 fit |
 
The samples don't have to be the ones the index was built from. To project new samples onto an existing index, list only the new samples in `samples_file` and pass the index with `--index_anndata`. The output then has no `X` matrix, and `obs` contains only the new samples. Don't list new samples together with all of the index samples: the number of samples won't match the index and the last step fails.
 
## Normalize the signal
 
```bash
nextflow run normalize_signal.nf -profile Altius -resume
```
 
For the DHSs selected by `dhs_mask_name`:
 
1. Runs lowess normalization on `normalization_layer`, with QC plots.
2. Applies the DESeq2 VST, using the lowess scale factors and `vst_design_formula`.
3. Runs variancePartition on the VST matrix with `variance_partition_formula`.
 
`bg_corrected_agg_cutcounts` is calculated from the `density` and `mean_bg_agg_cutcounts` layers and the `nuclear_reads` column.
 
## Normalize new samples with an existing model
 
Applies the normalization of a previous run to new samples, so that the two are comparable. First run `generate_matrices.nf` on the new samples with the same index as the previous run.
 
| Entry | Steps |
|---|---|
| `-entry existingModel` | Lowess with the existing parameters, then VST and variance partition |
| `-entry existingModelToScaleFactors` | Lowess with the existing parameters only |
 
```bash
nextflow run normalize_signal.nf -profile Altius -resume -entry existingModel \
  --template_anndata /path/to/index+matrices+normalized.anndata.zarr
```
 
⚠️ `existingModel` currently reuses only the lowess parameters. The VST dispersion function is re-estimated from the new samples.
 
## Core sets
 
```bash
nextflow run core_sets.nf -profile Altius -resume --grouping_column <column>
```
 
For each value of `grouping_column`, combines the p-values of the group's samples for each DHS. A DHS is in the core set if:
- its combined p-value, after Bonferroni correction, is at or below the threshold; and
- it has a peak in at least 1% of the group's samples.
 
Core sets are saved at thresholds 0.1, 0.05, 0.01, 0.001 and 0.0001. The file and folder names call the threshold `fdr`. The workflow also computes saturation curves: the number of DHSs found as samples are added in random order.
 
## Differential accessibility
 
| Entry | Input | Output in `<outdir>/` |
|---|---|---|
| `-entry diffDeseq` | `--dds`: DESeq2 dataset (`.RDS`); `--total_chunks`: number of jobs (default 500) | One results table per output of `bin/r_scripts/differential_deseq.R` |
| `-entry diffDeseqSpecies` | `--deseq_meta`: TSV with columns `prefix` and `dataset_anndata` | `deseq_results.all_cell_types.tsv` |
 
```bash
nextflow run differential_deseq.nf -profile Altius -resume -entry diffDeseq --dds dataset.RDS
```
 
Both entries use a conda environment with a hard-coded path (`r-jupyter`) in `differential_deseq.nf`. Change it to an environment with DESeq2 before running. Always set `--dds`, since its default is a project-specific file.
 
## Run pipeline steps separately
 
Re-annotate an existing index, for example with a new GENCODE version:
```bash
nextflow run build_masterlist.nf -profile Altius -entry annotateMasterlist --index_dir <outdir of the build>
```
This writes the annotated masterlist but doesn't update the AnnData.
 
Extract only the density matrix (needs `sample_id` and `normalized_density_bw`):
```bash
nextflow run generate_matrices.nf -profile Altius -entry extractDensityAtSummit --samples_file samples.tsv
```
 
Run only variance partition on a normalized matrix:
```bash
nextflow run variance_partition.nf -profile Altius \
  --norm_matrix <vst.npy> --samples_order <samples_order.txt> \
  --masterlist <masterlist.bed> --samples_meta <samples_meta.tsv>
```
 
## Check that a run is complete
 
The `Altius` profile retries tasks that run out of memory up to 3 times and ignores other failures. After each step:
 
1. Look for ignored tasks: `grep -iE "ignored|failed" .nextflow.log`
2. Check the number of samples and the layers in the output:
```python
from genome_tools.data.anndata import read_zarr_backed
 
adata = read_zarr_backed('output/zarr/index+matrices.anndata.zarr')
print(adata.shape, list(adata.layers))
```
 
If `build_masterlist.nf` finishes without creating `index.anndata.zarr`, check the `annotate_masterlist` task first: its failures are ignored, and the AnnData can't be created without it.
 
# Output files
 
## Main outputs
 
```
<outdir>/
│   # build_masterlist.nf
├── samples_order.txt                                   # sample order of the index matrices
├── masterlist_DHSs_all_chunks.Altius.annotated.bed     # annotated index
├── unfiltered_masterlists/
│   └── masterlist_DHSs_Altius_<set>*                   # masterlists: all, nonovl_core, nonovl_any (_chunkIDs.bed, .bed12, .bb)
├── raw_matrices/
│   ├── binary.index.raw.matrix.mtx.gz(.npy)            # peaks that contributed to each DHS
│   └── matrix.<layer>.npy                              # one matrix per layer (generate_matrices.nf)
├── zarr/
│   ├── index.anndata.zarr                              # index
│   └── index+matrices.anndata.zarr                     # index and matrices (generate_matrices.nf)
│
│   # normalize_signal.nf
├── index+matrices+normalized.anndata.zarr              # index, matrices and normalized signal
├── normalization/                                      # scale factors, log differences and VST matrix (.npy)
├── params/normalization/                               # lowess parameters and VST dispersion function
├── qc/                                                 # normalization and dispersion plots
├── deseq2/<dhs_mask_name>.deseq_dataset.RDS            # DESeq2 dataset
├── <dhs_mask_name>.vp_annotated.sorted.bed             # variance partition results
│
│   # core_sets.nf
└── core_sets/                                          # see Core set files
```
 
`.npy` matrices are DHS × sample.
 
## AnnData contents
 
In the AnnData objects, samples are rows (`obs`) and DHSs are columns (`var`).
 
| Slot | Content | Added by |
|---|---|---|
| `X` | Binary matrix of the peaks that contributed to each DHS | `build_masterlist.nf` |
| `obs` | Sample metadata and `n_peaks`, the number of DHSs the sample contributed to | `build_masterlist.nf`, `generate_matrices.nf` |
| `var` | DHS coordinates, summit, core, annotations and `autosomal_dhs` | `build_masterlist.nf` |
| `layers` | The matrices in [Generate matrices](#generate-matrices) | `generate_matrices.nf` |
| `layers['scale_factors.mean_normalized']`, `layers['vst']` | Lowess scale factors and VST signal; missing (`NaN`) for DHSs outside `dhs_mask_name` | `normalize_signal.nf` |
| `varm['variance_partition']` | Variance partition results | `normalize_signal.nf` |
| `uns` | Normalization parameters and the formulas used | `normalize_signal.nf` |
 
If a `samples_file` column is already in the index `obs`, `generate_matrices.nf` keeps the values from the index.
 
## Core set files
 
`core_sets/core_sets.meta.tsv` lists every core set with its group, threshold, size and file paths. Group names are replaced by a number in file names; `core_set_mapping.<grouping_column>.tsv` maps the numbers back.
 
Each `core_sets/<threshold>/` folder contains, for each group:
 
| File | Content |
|---|---|
| `<group>.fdr<threshold>.core_set.bed` | DHSs in the core set |
| `<group>.fdr<threshold>.core_set.npy` | The same, as a mask over all DHSs |
| `<group>.fdr<threshold>.saturation_curve.npy` | Number of DHSs found as samples are added, for each ordering |
| `<group>.fdr<threshold>.saturation_curve_core.npy` | The same, for core set DHSs only |
| `<group>.fdr<threshold>.step_added.npy` | Step at which each DHS was first found, for each ordering |
| `<group>.fdr<threshold>.mcv_by_step_stats.npy` | For the core DHSs added at each step, median and quartiles of the number of samples outside the group with a peak |
 
# Unmaintained code
 
`defunc/` and `bin/defunc/` (including NMF) are kept for reference only. `extract_data_with_offsets.nf` is experimental and can't be run directly.
 
# Authors
 
Developed by:
 
- Jeff Vierstra
- Sergey Abramov
 
Index construction code by Wouter Meuleman and Eric Rynes.
 
Altius Institute for Biomedical Sciences
 
