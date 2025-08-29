# =============================================================================
# TFCoNet Example Usage
# =============================================================================
# Complete example demonstrating TF co-expression network analysis
# with single-cell RNA-seq data
# =============================================================================

# Load the TFCoNet functions
source("tf_conet.R")

# Load required libraries (install if needed)
# install.packages(c("Seurat", "ggplot2", "reshape2", "scales"))
library(Seurat)
library(ggplot2)
library(reshape2)
library(scales)

# =============================================================================
# EXAMPLE 1: BASIC ANALYSIS WITH PSEUDOBULK
# =============================================================================

# Load your Seurat object
# Replace with your actual file path
# seurat_obj <- readRDS("path/to/your/seurat_object.rds")

# For this example, we'll show how to load and prepare data
# In practice, replace this with your actual data loading:
# seurat_obj <- readRDS("chronic_pbmc_data.rds")

# Define transcription factors of interest
# Include all TFs you want to analyze - should be comprehensive list
transcription_factors <- c(
  # T cell TFs
  "TBX21", "EOMES", "GATA3", "RUNX3", "TCF7", "LEF1", "BACH2", "IRF4",
  # General immune TFs  
  "STAT1", "STAT3", "STAT4", "IRF1", "IRF8", "NFKB1", "RELA", "JUN", "FOS",
  # Stem/progenitor TFs
  "SOX2", "NANOG", "POU5F1", "KLF4", "SATB1", "MYC",
  # Other important TFs
  "ETS1", "FOXP3", "RORC", "BATF", "MAF", "BLIMP1"
)

# Define gene programs
# These could come from NMF analysis, pathway analysis, or literature
gene_programs <- list(
  # Example program 1: Stem-like characteristics
  "Stem_like" = c(
    "SOX2", "NANOG", "POU5F1", "KLF4", "SATB1", "MYC", "CCND1", 
    "CDKN1A", "TERT", "HMGA2", "LIN28A", "TCF7", "LEF1", "HOPX"
  ),
  
  # Example program 2: Innate immune activation
  "Innate_like" = c(
    "TLR4", "TLR2", "IL1B", "TNF", "IL6", "BACH2", "IRF4", "IRF1", 
    "STAT1", "NFKB1", "JUN", "FOS", "CXCL10", "CCL2", "IFIT1"
  ),
  
  # Example program 3: T cell exhaustion
  "Exhaustion_like" = c(
    "PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "TCF7", 
    "EOMES", "TBX21", "BATF", "IRF4", "NFATC1", "NFATC2"
  ),
  
  # Example program 4: Cytotoxic function  
  "Cytotoxic_like" = c(
    "PRF1", "GZMA", "GZMB", "GZMH", "GNLY", "IFNG", "TBX21", 
    "EOMES", "RUNX3", "STAT4", "ZEB2", "CX3CR1"
  )
)

# Run basic analysis with pseudobulk (recommended approach)
results_basic <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,                    # Your Seurat object
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  scoring_method = "viper_like",              # Recommended method
  status_column = "treatment_group",          # Your condition column
  use_pseudobulk = TRUE,                      # Create pseudobulk data
  grouping_column = "patient_id",             # Column to group cells
  min_cells_per_split = 15                    # Min cells per pseudobulk sample
)

# =============================================================================
# EXAMPLE 2: ANALYSIS WITHOUT PSEUDOBULK
# =============================================================================

# If your data is already aggregated or you want to work with single-cell data directly
results_no_pseudobulk <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  scoring_method = "viper_like",
  status_column = "cell_type",
  use_pseudobulk = FALSE                      # Use data as-is
)

# =============================================================================
# EXAMPLE 3: CUSTOMIZED ANALYSIS PARAMETERS
# =============================================================================

# Run analysis with custom thresholds and parameters
results_custom <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  scoring_method = "viper_like",
  n_top_genes = 75,                          # More genes per program
  n_top_tfs = 25,                           # More TFs per program
  status_column = "condition",
  correlation_method = "pearson",            # Use Pearson instead of Spearman
  pvalue_threshold = 0.01,                  # More stringent p-value
  correlation_threshold = 0.2,              # Higher correlation threshold
  output_dir = "custom_tfconet_analysis",
  verbose = TRUE                            # Show detailed progress
)

# =============================================================================
# EXAMPLE 4: COMPARING MULTIPLE METHODS
# =============================================================================

# Compare results across different scoring methods
# This helps ensure biological significance of findings

scoring_methods <- c("viper_like", "linear_mean", "weighted_correlation")
method_results <- list()

cat("Comparing multiple scoring methods...\n\n")

for (method in scoring_methods) {
  cat("Running analysis with", method, "method...\n")
  
  method_results[[method]] <- run_tf_conet_analysis(
    seurat_obj = seurat_obj,
    gene_programs = gene_programs[1:2],       # Focus on 2 programs for comparison
    transcription_factors = transcription_factors[1:10],
    scoring_method = method,
    n_top_genes = 50,
    n_top_tfs = 15,
    status_column = "condition",
    output_dir = paste0("tfconet_", method),
    create_plots = FALSE,                     # Skip plots for comparison
    verbose = FALSE                           # Reduce output for batch run
  )
}

# Compare significant findings across methods
cat("\nMethod comparison summary:\n")
for (method in scoring_methods) {
  # Count significant results
  total_sig <- 0
  for (program in names(method_results[[method]]$networks)) {
    for (tf in names(method_results[[method]]$networks[[program]])) {
      tf_data <- method_results[[method]]$networks[[program]][[tf]]
      total_sig <- total_sig + sum(tf_data$significant == "*", na.rm = TRUE)
    }
  }
  cat("- ", method, ": ", total_sig, " significant TF-condition pairs\n", sep = "")
}

# Find TFs significant across multiple methods
find_consistent_tfs <- function(method_results) {
  all_significant_tfs <- list()
  
  for (method in names(method_results)) {
    method_tfs <- c()
    for (program in names(method_results[[method]]$networks)) {
      for (tf in names(method_results[[method]]$networks[[program]])) {
        tf_data <- method_results[[method]]$networks[[program]][[tf]]
        if (any(tf_data$significant == "*")) {
          method_tfs <- c(method_tfs, paste(tf, program, sep = "_"))
        }
      }
    }
    all_significant_tfs[[method]] <- unique(method_tfs)
  }
  
  # Find intersection across methods
  if (length(all_significant_tfs) >= 2) {
    consistent_tfs <- Reduce(intersect, all_significant_tfs)
    cat("\nTFs significant across all methods:\n")
    if (length(consistent_tfs) > 0) {
      for (tf in consistent_tfs) {
        cat("- ", tf, "\n", sep = "")
      }
    } else {
      cat("- None\n")
    }
  }
  
  return(all_significant_tfs)
}

# Find consistent results
consistent_results <- find_consistent_tfs(method_results)

# =============================================================================
# EXAMPLE 5: WORKING WITH SPECIFIC DATA STRUCTURES
# =============================================================================

# Example for HIV/infection study data preparation
prepare_hiv_data <- function(seurat_obj) {
  
  cat("Preparing HIV study data...\n")
  
  # Subset to specific tissue and infection group
  seurat_subset <- subset(seurat_obj, 
                         subset = tissue == "pbmc" & 
                                 infection_status_group == "Chronic")
  
  # Create viral load categories
  seurat_subset$viral_load_log <- log10(seurat_subset$viral_load + 1)
  seurat_subset$vl_category <- ifelse(seurat_subset$viral_load_log > 6, 
                                     "High VL", "Low VL")
  
  # Define final status groups for analysis
  seurat_subset$analysis_group <- seurat_subset$vl_category
  seurat_subset$analysis_group[seurat_subset$infection_status == "Control"] <- "Control"
  
  cat("Analysis groups created:\n")
  print(table(seurat_subset$analysis_group))
  
  return(seurat_subset)
}

# Example for cancer study data preparation  
prepare_cancer_data <- function(seurat_obj) {
  
  cat("Preparing cancer study data...\n")
  
  # Subset to tumor tissue
  seurat_subset <- subset(seurat_obj, subset = sample_type == "tumor")
  
  # Define treatment response groups
  seurat_subset$response_group <- "Non-responder"
  seurat_subset$response_group[seurat_subset$treatment_response %in% c("CR", "PR")] <- "Responder"
  
  cat("Response groups created:\n")
  print(table(seurat_subset$response_group))
  
  return(seurat_subset)
}

# Use the prepared data
# hiv_data <- prepare_hiv_data(seurat_obj)
# cancer_data <- prepare_cancer_data(seurat_obj)

# =============================================================================
# EXAMPLE 6: GENE PROGRAM DEFINITION STRATEGIES
# =============================================================================

# Strategy 1: Load programs from cNMF/NMF results
load_cnmf_programs <- function(cnmf_file, n_top_genes = 100) {
  
  cat("Loading cNMF programs from:", cnmf_file, "\n")
  
  # Load cNMF results - adjust loading method based on your file format
  if (grepl("\\.csv$", cnmf_file)) {
    cnmf_scores <- read.csv(cnmf_file, row.names = 1)
  } else if (grepl("\\.rds$", cnmf_file)) {
    cnmf_scores <- readRDS(cnmf_file)
  } else {
    cnmf_scores <- read.table(cnmf_file, header = TRUE, row.names = 1)
  }
  
  # Extract top genes for each program
  programs <- list()
  for (program_col in colnames(cnmf_scores)) {
    # Sort genes by program score
    program_scores <- sort(cnmf_scores[[program_col]], decreasing = TRUE)
    top_genes <- names(program_scores)[1:min(n_top_genes, length(program_scores))]
    # Clean program name
    clean_name <- gsub("[^[:alnum:]]", "_", program_col)
    programs[[clean_name]] <- top_genes
  }
  
  cat("Loaded", length(programs), "programs with", n_top_genes, "genes each\n")
  return(programs)
}

# Strategy 2: Define programs from pathway databases
create_pathway_programs <- function() {
  
  programs <- list(
    "IFN_Response" = c(
      "IFIT1", "IFIT2", "IFIT3", "IFI44L", "IFI6", "ISG15", "MX1", "OAS1", 
      "STAT1", "STAT2", "IRF1", "IRF7", "IRF9", "IFIH1", "DDX58", "RSAD2"
    ),
    
    "Cell_Cycle" = c(
      "MKI67", "PCNA", "MCM2", "MCM7", "CCND1", "CCNE1", "CDK2", "CDK4",
      "E2F1", "MYC", "FOXM1", "AURKA", "AURKB", "TOP2A", "BIRC5", "CENPE"
    ),
    
    "Apoptosis" = c(
      "BAX", "BAK1", "BCL2", "BCL2L1", "CASP3", "CASP8", "CASP9", "CYCS",
      "TP53", "MDM2", "CDKN1A", "BBC3", "PMAIP1", "FAS", "FASLG"
    ),
    
    "Inflammatory_Response" = c(
      "IL1B", "IL6", "TNF", "NFKB1", "RELA", "JUN", "FOS", "CXCL10",
      "CCL2", "CCL5", "ICAM1", "VCAM1", "TLR4", "MYD88", "IRAK1"
    )
  )
  
  return(programs)
}

# Example usage:
# cnmf_programs <- load_cnmf_programs("cnmf_gene_scores.csv", n_top_genes = 80)
# pathway_programs <- create_pathway_programs()

# =============================================================================
# EXAMPLE 7: COMPREHENSIVE ANALYSIS WITH MULTIPLE METHODS
# =============================================================================

# Run comprehensive analysis using VIPER-like method (recommended)
cat("Running comprehensive TFCoNet analysis...\n\n")

results_comprehensive <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  scoring_method = "viper_like",              # Recommended method
  n_top_genes = 60,                          # Moderate number for good coverage
  n_top_tfs = 25,                           # Focus on top TFs
  status_column = "condition",               # Your experimental conditions
  assay_name = "RNA",                        # Use RNA assay
  output_dir = "comprehensive_tfconet",
  create_plots = TRUE,                       # Generate all plots
  use_pseudobulk = TRUE,                     # Use pseudobulk approach
  grouping_column = "patient_timepoint",     # Group by patient and timepoint
  min_cells_per_split = 20,                 # Larger pseudobulk samples
  correlation_method = "spearman",           # Spearman correlation
  pvalue_threshold = 0.05,                  # Standard p-value threshold
  correlation_threshold = 0.15,             # Moderate correlation threshold
  verbose = TRUE                            # Show detailed progress
)

cat("\n=============================================================================\n")
cat("COMPREHENSIVE ANALYSIS RESULTS\n")
cat("=============================================================================\n")

# Display key findings
top_findings <- extract_top_tf_results(results_comprehensive, n_top = 15)
if (!is.null(top_findings)) {
  cat("Top 15 significant TF-condition pairs:\n")
  print(top_findings[, c("tf", "program", "status", "log2fc", "pvalue")])
}

# =============================================================================
# EXAMPLE 8: VALIDATION WITH MULTIPLE METHODS
# =============================================================================

# Run validation analysis with multiple methods to confirm findings
cat("\n\nValidation: Running analysis with multiple methods...\n")

validation_methods <- c("viper_like", "linear_median", "weighted_correlation")
validation_results <- list()

for (method in validation_methods) {
  cat("\nValidation with", method, "method:\n")
  
  validation_results[[method]] <- run_tf_conet_analysis(
    seurat_obj = seurat_obj,
    gene_programs = gene_programs[1:2],       # Focus on top 2 programs
    transcription_factors = transcription_factors[1:12],
    scoring_method = method,
    n_top_genes = 40,
    n_top_tfs = 15,
    status_column = "condition",
    output_dir = paste0("validation_", method),
    create_plots = FALSE,                     # Skip plots for validation
    verbose = FALSE,                          # Reduce output
    correlation_threshold = 0.2               # Slightly higher threshold
  )
}

# Compare validation results
cat("\nValidation Results Summary:\n")
cat("Method comparison (significant TF-condition pairs):\n")

validation_summary <- data.frame()
for (method in validation_methods) {
  total_sig <- 0
  total_tfs <- 0
  
  for (program in names(validation_results[[method]]$networks)) {
    for (tf in names(validation_results[[method]]$networks[[program]])) {
      tf_data <- validation_results[[method]]$networks[[program]][[tf]]
      total_sig <- total_sig + sum(tf_data$significant == "*", na.rm = TRUE)
      total_tfs <- total_tfs + 1
    }
  }
  
  method_summary <- data.frame(
    Method = method,
    Total_TFs = total_tfs,
    Significant_Pairs = total_sig,
    Percent_Significant = round(100 * total_sig / max(total_tfs, 1), 1)
  )
  
  validation_summary <- rbind(validation_summary, method_summary)
}

print(validation_summary)

# =============================================================================
# EXAMPLE 9: DETAILED RESULTS EXPLORATION
# =============================================================================

cat("\n=============================================================================\n")
cat("DETAILED RESULTS EXPLORATION\n") 
cat("=============================================================================\n")

# Explore correlation results for a specific program
if ("Stem_like" %in% names(results_comprehensive$correlations)) {
  
  stem_correlations <- results_comprehensive$correlations[["Stem_like"]]
  
  cat("\nStem_like Program - Correlation Analysis:\n")
  cat("Total correlations computed:", nrow(stem_correlations), "\n")
  cat("Significant correlations:", sum(stem_correlations$stars != ""), "\n")
  
  # Show top positive correlations
  positive_cors <- stem_correlations[stem_correlations$value > 0 & stem_correlations$stars != "", ]
  if (nrow(positive_cors) > 0) {
    positive_cors <- positive_cors[order(positive_cors$value, decreasing = TRUE), ]
    cat("\nTop 5 positive correlations:\n")
    print(head(positive_cors[, c("Var1", "Var2", "value", "pvalue", "stars")], 5))
  }
  
  # Show top negative correlations  
  negative_cors <- stem_correlations[stem_correlations$value < 0 & stem_correlations$stars != "", ]
  if (nrow(negative_cors) > 0) {
    negative_cors <- negative_cors[order(negative_cors$value), ]
    cat("\nTop 5 negative correlations:\n")
    print(head(negative_cors[, c("Var1", "Var2", "value", "pvalue", "stars")], 5))
  }
}

# Explore network activity for a specific TF
if ("Stem_like" %in% names(results_comprehensive$networks)) {
  
  stem_networks <- names(results_comprehensive$networks[["Stem_like"]])
  if (length(stem_networks) > 0) {
    
    example_tf <- stem_networks[1]  # Take first available TF
    tf_activity <- results_comprehensive$networks[["Stem_like"]][[example_tf]]
    
    cat("\n", example_tf, " Network Activity in Stem_like Program:\n", sep = "")
    print(tf_activity)
    
    # Check for significant activity
    significant_conditions <- tf_activity[tf_activity$significant == "*", ]
    if (nrow(significant_conditions) > 0) {
      cat("\nSignificant conditions for", example_tf, ":\n")
      for (i in 1:nrow(significant_conditions)) {
        condition_data <- significant_conditions[i, ]
        cat("- ", condition_data$status, ": log2FC = ", round(condition_data$log2fc, 3),
            ", p-value = ", format(condition_data$pvalue, digits = 3), "\n", sep = "")
      }
    }
  }
}

# =============================================================================
# EXAMPLE 10: CUSTOM VISUALIZATION
# =============================================================================

# Create custom plots using the results
if (length(results_comprehensive$networks) > 0) {
  
  cat("\nCreating custom visualizations...\n")
  
  # Example: Focus on a specific TF across all programs
  tf_of_interest <- "SATB1"  # Replace with your TF of interest
  
  tf_summary_data <- data.frame()
  
  for (program in names(results_comprehensive$networks)) {
    if (tf_of_interest %in% names(results_comprehensive$networks[[program]])) {
      
      tf_results <- results_comprehensive$networks[[program]][[tf_of_interest]]
      tf_results$program <- program
      tf_summary_data <- rbind(tf_summary_data, tf_results)
    }
  }
  
  if (nrow(tf_summary_data) > 0) {
    # Create custom summary plot
    custom_plot <- ggplot(tf_summary_data, aes(x = program, y = status, 
                                               size = abs(log2fc), color = significant)) +
      geom_point(alpha = 0.8) +
      scale_color_manual(values = c("*" = "#E31A1C", "" = "#CCCCCC"),
                         name = "Significant") +
      scale_size_continuous(range = c(2, 8), name = "Effect Size") +
      labs(
        title = paste0(tf_of_interest, " Activity Across Programs"),
        subtitle = "Network activity in different gene programs",
        x = "Gene Program",
        y = "Experimental Condition"
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 14, face = "bold")
      )
    
    print(custom_plot)
    
    # Save custom plot
    ggsave("custom_tf_summary.png", custom_plot, width = 10, height = 6, dpi = 300)
    cat("Custom plot saved: custom_tf_summary.png\n")
  }
}

# =============================================================================
# EXAMPLE 11: QUALITY CONTROL AND DIAGNOSTICS
# =============================================================================

# Function to assess data quality before running TFCoNet
check_tfconet_compatibility <- function(seurat_obj, gene_programs, transcription_factors,
                                        status_column = "seurat_clusters") {
  
  cat("=============================================================================\n")
  cat("TFCoNet Data Quality Assessment\n")
  cat("=============================================================================\n")
  
  # Check basic object properties
  cat("Seurat Object Properties:\n")
  cat("- Cells:", ncol(seurat_obj), "\n")
  cat("- Genes:", nrow(seurat_obj), "\n")
  cat("- Active assay:", DefaultAssay(seurat_obj), "\n")
  cat("- Available assays:", paste(names(seurat_obj@assays), collapse = ", "), "\n")
  
  # Check status column
  if (status_column %in% colnames(seurat_obj@meta.data)) {
    status_counts <- table(seurat_obj@meta.data[[status_column]])
    cat("\nStatus Column '", status_column, "':\n", sep = "")
    for (status in names(status_counts)) {
      cat("- ", status, ": ", status_counts[status], " cells\n", sep = "")
    }
  } else {
    cat("\nWARNING: Status column '", status_column, "' not found in metadata!\n", sep = "")
    cat("Available metadata columns:", paste(colnames(seurat_obj@meta.data), collapse = ", "), "\n")
  }
  
  # Check TF availability
  tfs_available <- intersect(transcription_factors, rownames(seurat_obj))
  cat("\nTranscription Factors:\n")
  cat("- Total TFs provided:", length(transcription_factors), "\n")
  cat("- TFs found in data:", length(tfs_available), "\n")
  cat("- Coverage:", round(100 * length(tfs_available) / length(transcription_factors), 1), "%\n")
  
  if (length(transcription_factors) - length(tfs_available) > 0) {
    missing_tfs <- setdiff(transcription_factors, rownames(seurat_obj))
    cat("- Missing TFs (first 10):", paste(head(missing_tfs, 10), collapse = ", "), "\n")
  }
  
  # Check gene program coverage
  cat("\nGene Program Coverage:\n")
  program_stats <- data.frame()
  
  for (program_name in names(gene_programs)) {
    program_genes <- gene_programs[[program_name]]
    genes_available <- intersect(program_genes, rownames(seurat_obj))
    coverage_pct <- round(100 * length(genes_available) / length(program_genes), 1)
    
    cat("- ", program_name, ": ", length(genes_available), "/", length(program_genes), 
        " genes (", coverage_pct, "%)\n", sep = "")
    
    # Check TF representation in program
    program_tfs <- intersect(program_genes, tfs_available)
    cat("  TFs in program: ", length(program_tfs), 
        " (", paste(head(program_tfs, 5), collapse = ", "), ")\n", sep = "")
    
    program_stats <- rbind(program_stats, data.frame(
      Program = program_name,
      Total_Genes = length(program_genes),
      Available_Genes = length(genes_available),
      Coverage_Percent = coverage_pct,
      TFs_in_Program = length(program_tfs)
    ))
  }
  
  cat("\nRECOMMENDATIONS:\n")
  
  # Data quality recommendations
  low_coverage_programs <- program_stats$Program[program_stats$Coverage_Percent < 70]
  if (length(low_coverage_programs) > 0) {
    cat("- Consider reviewing programs with low gene coverage:", paste(low_coverage_programs, collapse = ", "), "\n")
  }
  
  few_tf_programs <- program_stats$Program[program_stats$TFs_in_Program < 3]
  if (length(few_tf_programs) > 0) {
    cat("- Programs with few TFs may have limited network analysis:", paste(few_tf_programs, collapse = ", "), "\n")
  }
  
  if (length(tfs_available) < 10) {
    cat("- Consider expanding your transcription factor list for better coverage\n")
  }
  
  # Sample size recommendations
  total_cells <- ncol(seurat_obj)
  if (status_column %in% colnames(seurat_obj@meta.data)) {
    min_group_size <- min(table(seurat_obj@meta.data[[status_column]]))
    if (min_group_size < 100) {
      cat("- Smallest group has", min_group_size, "cells - consider using smaller min_cells_per_split\n")
    }
  }
  
  cat("\nData appears ready for TFCoNet analysis!\n")
  
  return(list(
    tfs_available = tfs_available,
    program_stats = program_stats,
    recommendations = c(low_coverage_programs, few_tf_programs)
  ))
}

# Run quality check (uncomment when you have real data)
# quality_check <- check_tfconet_compatibility(seurat_obj, gene_programs, 
#                                             transcription_factors, "condition")

# =============================================================================
# EXAMPLE 12: ADVANCED CUSTOMIZATION
# =============================================================================

# Example with full customization options
results_advanced <- run_tf_conet_analysis(
  seurat_obj = seurat_obj,
  gene_programs = gene_programs,
  transcription_factors = transcription_factors,
  
  # Scoring parameters
  scoring_method = "viper_like",
  correlation_method = "pearson",            # Try Pearson correlation
  pvalue_threshold = 0.01,                  # More stringent threshold
  correlation_threshold = 0.25,             # Higher correlation requirement
  
  # Gene selection
  n_top_genes = 80,                         # More genes per program
  n_top_tfs = 30,                          # More TFs per program
  
  # Data handling
  status_column = "condition",
  assay_name = "RNA",
  use_pseudobulk = TRUE,
  grouping_column = "patient_sample",
  min_cells_per_split = 25,                 # Larger pseudobulk samples
  
  # Output options
  output_dir = "advanced_tfconet",
  create_plots = TRUE,
  verbose = TRUE
)

# =============================================================================
# EXAMPLE 13: EXPORTING AND SHARING RESULTS
# =============================================================================

# Export results to CSV files for sharing or further analysis
export_tfconet_results <- function(tfconet_results, output_prefix = "tfconet_export") {
  
  cat("Exporting TFCoNet results...\n")
  
  # Export correlation results
  all_correlations <- data.frame()
  for (program in names(tfconet_results$correlations)) {
    cor_data <- tfconet_results$correlations[[program]]
    cor_data$program <- program
    all_correlations <- rbind(all_correlations, cor_data)
  }
  
  if (nrow(all_correlations) > 0) {
    cor_file <- paste0(output_prefix, "_correlations.csv")
    write.csv(all_correlations, cor_file, row.names = FALSE)
    cat("- Correlations exported to:", cor_file, "\n")
  }
  
  # Export network activity results
  all_networks <- data.frame()
  for (program in names(tfconet_results$networks)) {
    for (tf in names(tfconet_results$networks[[program]])) {
      tf_data <- tfconet_results$networks[[program]][[tf]]
      tf_data$program <- program
      tf_data$tf <- tf
      all_networks <- rbind(all_networks, tf_data)
    }
  }
  
  if (nrow(all_networks) > 0) {
    network_file <- paste0(output_prefix, "_network_activity.csv")
    write.csv(all_networks, network_file, row.names = FALSE)
    cat("- Network activity exported to:", network_file, "\n")
  }
  
  # Export summary of top results
  top_results <- extract_top_tf_results(tfconet_results, n_top = 50)
  if (!is.null(top_results)) {
    top_file <- paste0(output_prefix, "_top_results.csv")
    write.csv(top_results, top_file, row.names = FALSE)
    cat("- Top results exported to:", top_file, "\n")
  }
  
  # Export analysis parameters
  params_df <- data.frame(
    Parameter = names(tfconet_results$parameters),
    Value = sapply(tfconet_results$parameters, as.character)
  )
  params_file <- paste0(output_prefix, "_parameters.csv")
  write.csv(params_df, params_file, row.names = FALSE)
  cat("- Parameters exported to:", params_file, "\n")
  
  cat("Export complete!\n")
}

# Export comprehensive results
export_tfconet_results(results_comprehensive, "comprehensive_analysis")

# =============================================================================
# EXAMPLE 14: INTERPRETATION GUIDELINES
# =============================================================================

cat("\n=============================================================================\n")
cat("RESULT INTERPRETATION GUIDELINES\n")
cat("=============================================================================\n")

interpret_tfconet_results <- function(tfconet_results, program_name, tf_name) {
  
  # Check if the specified TF and program exist in results
  if (!program_name %in% names(tfconet_results$networks)) {
    cat("Program", program_name, "not found in results.\n")
    return(NULL)
  }
  
  if (!tf_name %in% names(tfconet_results$networks[[program_name]])) {
    cat("TF", tf_name, "not found in program", program_name, ".\n")
    return(NULL)
  }
  
  # Get the results
  tf_results <- tfconet_results$networks[[program_name]][[tf_name]]
  
  cat("Interpreting results for", tf_name, "in", program_name, "program:\n\n")
  
  # Interpretation for each condition
  for (i in 1:nrow(tf_results)) {
    condition_data <- tf_results[i, ]
    
    cat("Condition:", condition_data$status, "\n")
    cat("- Network activity score:", round(condition_data$mean_score, 3), "\n")
    cat("- Log2 fold change:", round(condition_data$log2fc, 3), "\n")
    cat("- P-value:", format(condition_data$pvalue, digits = 3), "\n")
    cat("- Significant:", ifelse(condition_data$significant == "*", "Yes", "No"), "\n")
    
    # Biological interpretation
    if (condition_data$significant == "*") {
      if (condition_data$log2fc > 0) {
        cat("- Interpretation: TF network is UP-REGULATED in this condition\n")
        cat("  The", tf_name, "co-expression network shows increased activity,\n")
        cat("  suggesting enhanced transcriptional program coordination.\n")
      } else {
        cat("- Interpretation: TF network is DOWN-REGULATED in this condition\n")
        cat("  The", tf_name, "co-expression network shows decreased activity,\n")
        cat("  suggesting reduced transcriptional program coordination.\n")
      }
    } else {
      cat("- Interpretation: No significant change in TF network activity\n")
    }
    cat("\n")
  }
  
  return(tf_results)
}

# Example interpretation (uncomment when you have real results)
# interpret_tfconet_results(results_comprehensive, "Stem_like", "SATB1")

# =============================================================================
# EXAMPLE 15: SESSION INFO AND REPRODUCIBILITY
# =============================================================================

cat("\n=============================================================================\n")
cat("SESSION INFO FOR REPRODUCIBILITY\n")
cat("=============================================================================\n")

# Print session info
session_info <- sessionInfo()
print(session_info)

# Save session info to results directory
session_file <- file.path("comprehensive_tfconet", "session_info.txt")
writeLines(capture.output(sessionInfo()), session_file)
cat("Session info saved to:", session_file, "\n")

# Create reproducibility script
reproducibility_script <- c(
  "# TFCoNet Reproducibility Script",
  paste("# Generated on:", Sys.Date()),
  "",
  "# Load TFCoNet",
  "source('tf_conet.R')",
  "",
  "# Load your data",
  "# seurat_obj <- readRDS('your_data.rds')",
  "",
  "# Define programs and TFs", 
  "# gene_programs <- list(...)",
  "# transcription_factors <- c(...)",
  "",
  "# Run analysis with same parameters",
  paste0("# results <- run_tf_conet_analysis("),
  paste0("#   seurat_obj = seurat_obj,"),
  paste0("#   gene_programs = gene_programs,"),
  paste0("#   transcription_factors = transcription_factors,"),
  paste0("#   scoring_method = '", results_comprehensive$method, "',"),
  paste0("#   correlation_method = '", results_comprehensive$parameters$correlation_method, "',"),
  paste0("#   pvalue_threshold = ", results_comprehensive$parameters$pvalue_threshold, ","),
  paste0("#   correlation_threshold = ", results_comprehensive$parameters$correlation_threshold),
  paste0("# )")
)

repro_file <- file.path("comprehensive_tfconet", "reproducibility_script.R")
writeLines(reproducibility_script, repro_file)
cat("Reproducibility script saved to:", repro_file, "\n")

cat("\n=============================================================================\n")
cat("TFCoNet Example Analysis Complete!\n")
cat("=============================================================================\n")
cat("\nNext steps:\n")
cat("1. Check the 'comprehensive_tfconet' directory for all outputs\n")
cat("2. Review correlation heatmaps in the 'correlations' subfolder\n") 
cat("3. Examine individual TF plots in the 'individual_networks_viper_like' subfolder\n")
cat("4. View program overviews in the 'combined_networks_viper_like' subfolder\n")
cat("5. Load 'tf_conet_results_viper_like.RData' for further analysis\n")
cat("6. Review 'analysis_summary.txt' for key findings\n\n")

cat("For questions about interpreting results, see the README.md file.\n")
cat("Consider running multiple methods for validation of key findings!\n")