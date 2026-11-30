# Single-Cell RNA-seq Analysis of PBMCs (~10,000 Cells) Using Seurat

## Project Overview

This project implements an end-to-end single-cell RNA sequencing (scRNA-seq) analysis workflow using **R and Seurat** to characterize transcriptional heterogeneity within peripheral blood mononuclear cells (PBMCs).

Using a publicly available 10x Genomics dataset containing approximately 10,000 cells, the workflow performs quality control, normalization, highly variable gene selection, dimensionality reduction, graph-based clustering, differential gene expression analysis, and marker-based cell-type characterization.

The objective is to identify distinct immune cell populations and investigate their transcriptional signatures through computational analysis and visualization.

---

## Objectives

- Develop a reproducible scRNA-seq analysis pipeline using Seurat.
- Perform cell-level quality control and filtering.
- Identify highly variable genes for downstream analysis.
- Reduce dimensionality using principal component analysis (PCA).
- Construct a nearest-neighbor graph and identify transcriptionally distinct clusters.
- Visualize cell populations using Uniform Manifold Approximation and Projection (UMAP).
- Identify cluster-enriched marker genes.
- Characterize immune cell populations using canonical lineage-specific markers.
- Generate publication- and portfolio-ready visualizations and analysis outputs.

---

## Analytical Workflow

### 1. Data Import and Preprocessing

The dataset was imported from a 10x Genomics HDF5 file using `Read10X_h5()`.

Because the input file contains multimodal data, the **Gene Expression matrix** was extracted for downstream RNA-based analysis.

A Seurat object was created with initial cell and feature filtering.

**Key steps:**

- Import 10x Genomics HDF5 data
- Extract RNA gene expression counts
- Create Seurat object
- Remove genes detected in fewer than three cells
- Retain cells with at least 200 detected features at initial object creation

**Tools:** `Read10X_h5()`, `CreateSeuratObject()`

---

### 2. Quality Control (QC)

Cell-level quality control was performed to evaluate sequencing depth, transcript complexity, and mitochondrial gene expression.

Three primary QC metrics were examined:

| Metric | Description |
|---|---|
| `nFeature_RNA` | Number of unique genes detected per cell |
| `nCount_RNA` | Total RNA transcript counts per cell |
| `percent.mt` | Percentage of counts derived from mitochondrial genes |

Mitochondrial gene expression was calculated using the `PercentageFeatureSet()` function.

Cells were filtered using the following thresholds:

| Parameter | Threshold |
|---|---|
| Minimum detected genes | > 300 |
| Maximum detected genes | < 6,000 |
| Mitochondrial percentage | < 10% |

QC distributions and relationships between metrics were visualized using violin plots and scatter plots to assess cell quality and identify potential low-quality cells.

**Visualization methods:**

- Violin plots of QC metrics
- RNA counts versus mitochondrial percentage
- RNA counts versus detected genes

**Tools:** `PercentageFeatureSet()`, `VlnPlot()`, `FeatureScatter()`

---

### 3. Normalization and Highly Variable Gene Selection

Gene expression counts were normalized using Seurat's log-normalization approach to account for differences in sequencing depth between cells.

Highly variable genes were identified using the variance-stabilizing transformation (`vst`) method.

**Parameters:**

- Normalization method: LogNormalize
- Highly variable genes: 2,000
- Feature selection method: `vst`

Highly variable genes were used to prioritize informative features for downstream dimensionality reduction and clustering.

**Tools:** `NormalizeData()`, `FindVariableFeatures()`

---

### 4. Data Scaling and Dimensionality Reduction

Selected gene expression features were scaled and centered before principal component analysis.

PCA was performed to identify major axes of transcriptional variation across cells.

The number of informative principal components was evaluated using an elbow plot to guide downstream neighborhood construction and clustering.

**Methods:**

- Feature scaling
- Principal Component Analysis (PCA)
- PCA variance assessment

**Tools:** `ScaleData()`, `RunPCA()`, `ElbowPlot()`

---

### 5. Graph-Based Clustering

A shared nearest-neighbor graph was constructed using the selected principal components.

Cell clusters were identified using Seurat's graph-based clustering algorithm.

**Parameters:**

| Parameter | Value |
|---|---|
| Principal components | 1–20 |
| Clustering resolution | 0.5 |
| Clustering method | Graph-based clustering |

The clustering resolution controls the granularity of the resulting cell populations, with higher values generally producing a greater number of clusters.

**Tools:** `FindNeighbors()`, `FindClusters()`

---

### 6. UMAP Visualization

Uniform Manifold Approximation and Projection (UMAP) was used to visualize the high-dimensional transcriptional structure of the dataset in two dimensions.

The resulting embedding provides a visual representation of cell similarity and cluster organization.

Clusters were visualized with labels to facilitate downstream biological interpretation.

**Tools:** `RunUMAP()`, `DimPlot()`

---

### 7. Differential Gene Expression and Marker Identification

Cluster-specific marker genes were identified using Seurat's differential expression framework.

Marker analysis was performed to identify genes enriched within individual clusters relative to other cells.

**Parameters:**

| Parameter | Value |
|---|---|
| Positive markers only | TRUE |
| Minimum percentage of cells expressing gene | 0.25 |
| Minimum log-fold-change threshold | 0.25 |

The resulting marker genes were used to characterize transcriptional signatures and support biological annotation of clusters.

Top marker genes were selected for each cluster based on average log-fold change.

**Tools:** `FindAllMarkers()`, `dplyr`

---

### 8. Marker-Based Cell-Type Characterization

Immune cell populations were evaluated using established canonical marker genes associated with major PBMC lineages.

| Cell Population | Representative Markers |
|---|---|
| T cells | CD3D |
| CD4-associated T cells | IL7R |
| Cytotoxic T/NK populations | NKG7, GNLY |
| B cells | MS4A1, CD79A |
| Monocytes | LYZ, S100A8 |
| CD16+ monocytes | FCGR3A, MS4A7 |
| Dendritic cells | FCER1A, CST3 |
| Platelets | PPBP |

Marker expression was evaluated using feature plots and dot plots to assess the distribution of canonical genes across clusters.

Cell-type labels were assigned based on marker expression patterns and cluster-specific transcriptional signatures.

**Tools:** `FeaturePlot()`, `DotPlot()`, `RenameIdents()`

---

## Results and Visualizations

The workflow generates several visual outputs to assess data quality, transcriptional structure, and cluster identity.

### Quality Control

- Distribution of detected genes per cell
- Distribution of total RNA counts
- Mitochondrial gene expression
- Relationships between QC metrics

### Dimensionality Reduction

- PCA variance assessment
- UMAP visualization of identified clusters

### Cluster Characterization

- Cluster-specific marker gene analysis
- Marker gene heatmap
- Canonical immune marker expression
- Cell-type marker dot plot

### Key Figures

| Visualization | Purpose |
|---|---|
| QC Violin Plots | Evaluate cell quality and filtering criteria |
| QC Scatter Plots | Examine relationships between sequencing metrics |
| Elbow Plot | Evaluate informative principal components |
| UMAP | Visualize transcriptional clusters |
| Marker Heatmap | Compare cluster-specific gene expression signatures |
| Feature Plots | Examine spatial distribution of canonical markers |
| Dot Plot | Summarize marker expression across clusters |

---

## Identified Cell Populations

The analysis identified transcriptionally distinct clusters consistent with major immune cell populations found in peripheral blood.

Potential cluster identities included:

- CD14+ Monocytes
- CD16+ Monocytes
- CD4-associated T cells
- CD8-associated T cells
- Cytotoxic T-cell populations
- Natural Killer (NK) cells
- B cells
- Inflammatory monocyte populations
- Activated or heterogeneous T-cell populations
- Rare or unresolved populations

**Final cell-type assignments should be validated using cluster-specific marker expression, differential expression results, and biological context.**

---

## Technologies and Tools

### Programming

- R

### Single-Cell Analysis

- Seurat
- 10x Genomics HDF5 data format

### Data Manipulation

- dplyr

### Visualization

- Seurat visualization functions
- ggplot2-based plotting

### Analytical Methods

- Quality control
- Log-normalization
- Highly variable gene selection
- Principal Component Analysis (PCA)
- Graph-based clustering
- UMAP
- Differential gene expression
- Marker-based cell-type annotation

---

## Dataset

**Source:** 10x Genomics

**Dataset:** PBMCs from a healthy donor (~10,000 cells)

**Input format:** 10x Genomics HDF5 (`.h5`)

The dataset contains multimodal information. This project focuses on the **Gene Expression modality** for RNA-based single-cell analysis.

The original dataset is publicly available from the 10x Genomics dataset repository.

Raw data files are not included in this repository.

---

## Reproducibility

The analysis was performed using a sequential Seurat workflow with defined QC thresholds and analytical parameters.

The processed Seurat object and marker gene results can be saved for downstream analysis and reproducibility.

### Generated Outputs

- `pbmc10k_seurat.rds` — Processed Seurat object
- `pbmc10k_markers.csv` — Cluster-associated marker gene results
- QC plots
- PCA elbow plot
- UMAP cluster visualization
- Marker gene heatmap
- Feature plots
- Marker dot plot

---

## Repository Structure

```text
pbmc10k-singlecell-seurat/
│
├── README.md
├── analysis/
│   └── pbmc10k_seurat_analysis.R
│
├── results/
│   ├── figures/
│   │   ├── qc_violin_plots.png
│   │   ├── qc_scatter_plots.png
│   │   ├── elbow_plot.png
│   │   ├── umap_clusters.png
│   │   ├── marker_heatmap.png
│   │   └── marker_dotplot.png
│   │
│   └── tables/
│       └── pbmc10k_markers.csv
│
└── data/
    └── [raw data not included]
```

---

## Key Findings and Takeaways

This project demonstrates the application of computational methods to characterize cellular heterogeneity within single-cell transcriptomic datasets.

Key competencies demonstrated include:

- Processing 10x Genomics single-cell expression data
- Building and managing Seurat objects
- Implementing cell-level QC strategies
- Performing normalization and feature selection
- Applying PCA for dimensionality reduction
- Constructing nearest-neighbor graphs
- Performing graph-based clustering
- Visualizing cellular heterogeneity using UMAP
- Identifying cluster-specific marker genes
- Interpreting gene expression patterns using biological knowledge
- Generating reproducible analysis outputs

---

## Future Improvements

Potential extensions to this workflow include:

- Automated cell-type annotation using SingleR or CellTypist
- Cluster-specific differential expression analysis with adjusted p-values
- Integration with reference PBMC datasets
- Batch correction and dataset integration
- Cell-cycle scoring
- Doublet detection using DoubletFinder or scDblFinder
- Pathway enrichment analysis
- Gene set enrichment analysis
- Pseudobulk differential expression
- Functional interpretation of cluster-specific gene signatures
- Reproducible workflow implementation using Snakemake or Nextflow

---

## Author

**Adekunle Ajiboye**

Computational Biologist | Bioinformatics | Single-Cell RNA-seq | Multi-Omics | Machine Learning

GitHub: [Odunayo89](https://github.com/Odunayo89)
