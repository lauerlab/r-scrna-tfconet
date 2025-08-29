# TFCoNet: Transcription Factor Co-expression Network Analysis

R package for analyzing transcription factor co-expression networks in single-cell RNA-seq data using multiple scoring methods including VIPER-like, linear, and correlation-weighted approaches.

## Overview

TFCoNet analyzes co-expression relationships between transcription factors (TFs) and their target genes in single-cell RNA-seq data. Unlike traditional network analysis that assumes known TF-target relationships, this approach identifies co-expression patterns within gene programs and quantifies TF network activity across experimental conditions.

## Key Features

- **Five Scoring Methods**: Different computational approaches for calculating TF network activity
- **Flexible Data Input**: Works with single-cell or pseudobulk data  
- **Publication-Quality Plots**: Professional visualizations with customizable aesthetics
- **Comprehensive Output**: Correlation heatmaps, individual TF plots, and combined overviews
- **Customizable Parameters**: Adjust thresholds, methods, and visualization options

## Installation

```r
# Install required packages
install.packages(c("Seurat", "ggplot2", "reshape2", "scales"))

# Clone this repository
git clone https://github.com/lauerlab/r-scrna-tfconet.git
cd r-scrna-tfconet

# Load the functions
source("tf_conet.R")
```

## Quick Start

```r
# Load your data
seurat_obj <- readRDS("your_seurat_object.rds")

# Define gene programs
gene_programs <- list(
  "Stem_like" = c("SOX2", "NANOG", "POU5F1", "KLF4", "SATB1"),
  "Innate_like" = c("TLR4", "IL1B", "TNF", "BACH2", "IRF4")
)

# Define transcription factors
transcription_factors <- c("SATB1", "BACH2", "TBX21", "EOMES", "RUNX3", "GATA3")

# Run analysis with VIPER-like method
results <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  scoring_method = "viper_like",
  status_column = "treatment_group"
)

# Access results
print(results$networks)  # Network activity data
print(results$correlations)  # Correlation data
```

## Output Structure

Running TFCoNet creates the following outputs:

### Files and Directories
```
tf_conet_results/
├── correlations/                           # Correlation heatmaps
│   ├── correlation_Stem_like.png
│   └── correlation_Innate_like.png
├── individual_networks_viper_like/         # Individual TF plots  
│   ├── network_Stem_like_SATB1_viper_like.png
│   └── network_Innate_like_BACH2_viper_like.png
├── combined_networks_viper_like/           # Program overview plots
│   ├── combined_networks_Stem_like_viper_like.png
│   └── combined_networks_Innate_like_viper_like.png
├── tf_conet_results_viper_like.RData      # Complete results
└── analysis_summary.txt                   # Summary statistics
```

### R Objects
```r
# Access correlation results for each program
correlation_data <- results$correlations[["Stem_like"]]

# Access network activity for specific TF in program
network_activity <- results$networks[["Stem_like"]][["SATB1"]]

# View analysis parameters used
parameters <- results$parameters
```

## Scoring Methods

TFCoNet implements five different methods for calculating TF network activity. I recommend using the `viper_like` method as it standardizes expression values and provides the most robust results across different cell types.

### 1. VIPER-like (Recommended)
**Method**: `scoring_method = "viper_like"`

**How it works**: Based on the VIPER algorithm, this method first converts all gene expression values to z-scores (standardized across cells), then calculates a weighted sum of target gene z-scores multiplied by the TF's z-score. Weights are based on correlation strength when available.

**When to use**: This is the recommended method for most analyses because it standardizes expression values, making comparisons fair across genes with different expression ranges. The z-score transformation removes technical artifacts and focuses on relative expression changes.

### 2. Linear Mean
**Method**: `scoring_method = "linear_mean"`

**How it works**: Calculates TF_expression × (mean(upregulated_targets) - mean(downregulated_targets)). This is the most straightforward approach that directly multiplies TF expression by the difference in average target expression.

**When to use**: Good for initial exploratory analysis when you want simple, easily interpretable scores. Use when your data is well-normalized and you don't expect major outliers.

### 3. Linear Median  
**Method**: `scoring_method = "linear_median"`

**How it works**: Similar to linear mean but uses medians instead of means for target gene expression. This makes the calculation more robust to outliers in gene expression.

**When to use**: Choose this when your data contains outliers or when some target genes have highly variable expression. The median-based approach is more stable than mean-based calculations.

### 4. Weighted Correlation
**Method**: `scoring_method = "weighted_correlation"`

**How it works**: Each target gene's contribution to the network score is weighted by its correlation strength with the TF. Strongly correlated targets have more influence on the final score than weakly correlated ones.

**When to use**: Use when you want to emphasize the most reliable TF-target relationships. This method gives more weight to consistently co-expressed gene pairs.

### 5. Elastic Net
**Method**: `scoring_method = "elastic_net"`

**How it works**: Applies correlation thresholding similar to elastic net regression. Only correlations above 0.3 are used, effectively removing weak or spurious correlations from the analysis.

**When to use**: Choose this for a conservative analysis that focuses only on strong correlations. Good when you want to minimize false positives from noisy correlations.

## Method Comparison Strategy

I suggest running your analysis with 2-3 different methods (typically `viper_like` + `linear_median` + `weighted_correlation`) to ensure biological significance. Consistent results across methods indicate robust TF activity changes, while method-specific results may reflect technical artifacts or noise.

## Data Requirements

- **Seurat Object**: Single-cell RNA-seq data processed with Seurat
- **Gene Programs**: Named list where each element contains genes defining a biological program
- **Transcription Factors**: Vector of TF gene names to analyze
- **Metadata**: Column defining experimental conditions/cell states

## Workflow Overview

1. **Data Preparation**: Optionally creates pseudobulk samples from single-cell data using random splits
2. **Correlation Analysis**: Computes correlations between genes and TFs within each program  
3. **Network Scoring**: Calculates TF activity scores using the selected method
4. **Statistical Testing**: Tests for significant differences across conditions
5. **Visualization**: Generates correlation heatmaps and network activity plots

## Important Notes

- **Pseudobulk Analysis**: By default, the method converts single-cell to pseudobulk data for robust correlation analysis
- **Statistical Testing**: Uses Wilcoxon rank-sum tests with Benjamini-Hochberg correction
- **Customizable Thresholds**: Adjust p-value and correlation thresholds based on your data
- **Progress Monitoring**: Detailed progress messages help track analysis progress