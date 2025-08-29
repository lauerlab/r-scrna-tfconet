# =============================================================================
# TFCoNet: Transcription Factor Co-expression Network Analysis
# =============================================================================
# R functions for analyzing transcription factor co-expression networks in 
# single-cell RNA-seq data using multiple scoring methodologies.
#
# Required libraries: Seurat, ggplot2, reshape2, scales
# Author: [Your Name]
# Version: 1.0
# =============================================================================

# Load required libraries
library(Seurat)
library(ggplot2)
library(reshape2)
library(scales)

# =============================================================================
# 1. COLOR SCHEMES AND VISUALIZATION SETTINGS
# =============================================================================

# Define publication-quality color schemes
get_default_colors <- function() {
  list(
    network = list(
      dark_blue = "#1F4E79",
      blue = "#4F81BD", 
      red = "#C5504B",
      dark_red = "#953734"
    ),
    correlation = list(
      negative = "#4F81BD",
      neutral = "white",
      positive = "#C5504B"
    )
  )
}

# =============================================================================
# 2. UTILITY FUNCTIONS
# =============================================================================

#' Split metadata into random portions with minimum cell requirements
#' 
#' This function creates random splits of cells within each group to enable
#' pseudobulk analysis while maintaining biological replicates.
#' 
#' @param seurat_obj Seurat object
#' @param metadata_col Column name in metadata to split by
#' @param min_cells Minimum cells required per split group
#' @param new_metadata_col Name for new metadata column containing splits
#' @param verbose Whether to print progress messages
#' @return Modified Seurat object with new split column
split_metadata_into_portions <- function(seurat_obj, metadata_col, min_cells = 10, 
                                         new_metadata_col = "random_splits",
                                         verbose = TRUE) {
  
  if (verbose) cat("Creating random splits from column:", metadata_col, "\n")
  
  # Get unique values in the metadata column
  unique_values <- unique(seurat_obj@meta.data[[metadata_col]])
  
  # Initialize the new metadata column
  seurat_obj@meta.data[[new_metadata_col]] <- NA
  
  total_splits_created <- 0
  
  # Process each unique value
  for (value in unique_values) {
    # Get cells with this value
    cells_with_value <- which(seurat_obj@meta.data[[metadata_col]] == value)
    n_cells <- length(cells_with_value)
    
    if (n_cells < min_cells) {
      if (verbose) cat("  Warning: Group", value, "has only", n_cells, "cells (< minimum", min_cells, "). Skipping.\n")
      next
    }
    
    # Calculate number of groups
    n_groups <- floor(n_cells / min_cells)
    
    # Randomly shuffle the cells
    shuffled_cells <- sample(cells_with_value)
    
    # Assign cells to groups
    for (i in 1:n_groups) {
      if (i < n_groups) {
        # For all groups except the last, take exactly min_cells
        group_cells <- shuffled_cells[((i-1) * min_cells + 1):(i * min_cells)]
      } else {
        # For the last group, take all remaining cells
        group_cells <- shuffled_cells[((i-1) * min_cells + 1):length(shuffled_cells)]
      }
      
      # Create unique group identifier
      group_id <- paste0(value, "_split_", i)
      seurat_obj@meta.data[group_cells, new_metadata_col] <- group_id
      total_splits_created <- total_splits_created + 1
    }
    
    if (verbose) cat("  ", value, ": created", n_groups, "splits from", n_cells, "cells\n")
  }
  
  if (verbose) cat("Total splits created:", total_splits_created, "\n")
  
  return(seurat_obj)
}

# =============================================================================
# 3. CORRELATION ANALYSIS FUNCTIONS
# =============================================================================

#' Create correlation heatmap between genes and transcription factors
#' 
#' Generates a publication-quality heatmap showing correlations between
#' top genes and transcription factors with significance testing.
#' 
#' @param cor_melted Melted correlation data frame with columns: Var1, Var2, value, stars
#' @param program_name Name of the gene program being analyzed
#' @param output_dir Directory to save plot (optional)
#' @param color_scheme Custom color scheme (optional)
#' @param plot_width Width of saved plot in inches
#' @param plot_height Height of saved plot in inches
#' @return ggplot object
plot_correlation_heatmap <- function(cor_melted, program_name, output_dir = NULL, 
                                     color_scheme = NULL, plot_width = 12, plot_height = 10) {
  
  if (is.null(color_scheme)) {
    color_scheme <- get_default_colors()$correlation
  }
  
  p <- ggplot(cor_melted, aes(x = Var2, y = Var1, fill = value)) +
    geom_tile(color = "white", size = 0.5) +
    scale_fill_gradient2(
      low = color_scheme$negative, 
      mid = color_scheme$neutral, 
      high = color_scheme$positive,
      limits = c(-1, 1),
      oob = scales::squish,
      name = "Correlation",
      guide = guide_colorbar(
        barwidth = 0.7,
        barheight = 10,
        title.position = "top",
        title.hjust = 0.5,
        label.theme = element_text(size = 9, color = "#333333")
      )
    ) +
    geom_text(aes(label = stars), size = 2.5, color = "black", fontface = "plain") +
    theme_minimal(base_size = 11, base_family = "Arial") +
    theme(
      # Panel and plot background
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      
      # Axes
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, 
                                 size = 9, color = "#333333", 
                                 margin = margin(t = 2)),
      axis.text.y = element_text(size = 9, color = "#333333", 
                                 margin = margin(r = 2)),
      axis.title.x = element_text(size = 11, color = "#333333", 
                                  face = "plain", margin = margin(t = 10)),
      axis.title.y = element_text(size = 11, color = "#333333", 
                                  face = "plain", margin = margin(r = 10)),
      axis.ticks = element_line(color = "#CCCCCC", size = 0.3),
      axis.line = element_line(color = "#CCCCCC", size = 0.3),
      
      # Title and subtitle
      plot.title = element_text(size = 14, face = "bold", color = "#1A1A1A", 
                                hjust = 0, margin = margin(b = 5)),
      plot.subtitle = element_text(size = 11, color = "#666666", 
                                   hjust = 0, margin = margin(b = 15)),
      
      # Legend
      legend.position = "right",
      legend.title = element_text(size = 10, face = "plain", color = "#333333"),
      legend.text = element_text(size = 9, color = "#333333"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      legend.margin = margin(l = 10),
      
      # Margins
      plot.margin = margin(20, 20, 20, 20)
    ) +
    labs(
      x = "Transcription Factors", 
      y = "Top Genes", 
      title = paste0(program_name, " • Gene-TF Correlations")
    )
  
  # Save plot if output directory specified
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    
    safe_name <- gsub("[^[:alnum:]]", "_", program_name)
    filename <- file.path(output_dir, paste0("correlation_", safe_name, ".png"))
    ggsave(filename, p, width = plot_width, height = plot_height, device = "png", dpi = 300, bg = "white")
    cat("    Saved correlation plot:", filename, "\n")
  }
  
  return(p)
}

# =============================================================================
# 4. NETWORK SCORING FUNCTIONS
# =============================================================================

#' Calculate network activity scores using multiple scoring methods
#' 
#' This function implements several methods for calculating TF network activity.
#' Each method has different computational properties and biological interpretations.
#' 
#' @param seurat_obj Seurat object containing expression data
#' @param tf_name Name of the transcription factor
#' @param up_targets Vector of upregulated target genes
#' @param down_targets Vector of downregulated target genes
#' @param correlations Correlation data frame (required for some methods)
#' @param status_column Column name in metadata for grouping
#' @param assay Assay name to use (default: "RNA")
#' @param slot Data slot to use (default: "data")
#' @param scoring_method Method for calculating scores
#' @param verbose Whether to print progress messages
#' @return Data frame with network scores and statistics
calculate_network_score <- function(seurat_obj, tf_name, up_targets, down_targets, 
                                    correlations = NULL,
                                    status_column = "seurat_clusters", 
                                    assay = "RNA", slot = "data",
                                    scoring_method = "viper_like",
                                    verbose = TRUE) {
  
  # Input validation
  if (!tf_name %in% rownames(seurat_obj)) {
    stop("TF '", tf_name, "' not found in the Seurat object")
  }
  if (!status_column %in% colnames(seurat_obj@meta.data)) {
    stop("Status column '", status_column, "' not found in metadata")
  }
  
  # Get expression matrix
  expr_matrix <- GetAssayData(seurat_obj, assay = assay, slot = slot)
  
  # Get TF expression
  tf_expr <- as.numeric(expr_matrix[tf_name, ])
  
  # Filter targets that exist in the data
  up_targets <- intersect(up_targets, rownames(expr_matrix))
  down_targets <- intersect(down_targets, rownames(expr_matrix))
  
  if (length(c(up_targets, down_targets)) == 0) {
    if (verbose) warning("No target genes found in the Seurat object for TF: ", tf_name)
    return(NULL)
  }
  
  if (verbose) {
    cat("    Calculating", scoring_method, "scores for", tf_name, 
        "- Up targets:", length(up_targets), ", Down targets:", length(down_targets), "\n")
  }
  
  # Calculate network scores based on selected method
  if (scoring_method == "linear_mean") {
    # Method 1: Simple linear combination using means
    # Score = TF_expression * (mean(up_targets) - mean(down_targets))
    
    up_expr <- if (length(up_targets) > 0) {
      if (length(up_targets) == 1) {
        as.numeric(expr_matrix[up_targets, ])
      } else {
        colMeans(expr_matrix[up_targets, , drop = FALSE])
      }
    } else {
      rep(0, ncol(expr_matrix))
    }
    
    down_expr <- if (length(down_targets) > 0) {
      if (length(down_targets) == 1) {
        as.numeric(expr_matrix[down_targets, ])
      } else {
        colMeans(expr_matrix[down_targets, , drop = FALSE])
      }
    } else {
      rep(0, ncol(expr_matrix))
    }
    
    network_scores <- tf_expr * (up_expr - down_expr)
    
  } else if (scoring_method == "linear_median") {
    # Method 2: Robust version using medians instead of means
    # More resistant to outliers in gene expression
    
    up_expr <- if (length(up_targets) > 0) {
      if (length(up_targets) == 1) {
        as.numeric(expr_matrix[up_targets, ])
      } else {
        apply(expr_matrix[up_targets, , drop = FALSE], 2, median)
      }
    } else {
      rep(0, ncol(expr_matrix))
    }
    
    down_expr <- if (length(down_targets) > 0) {
      if (length(down_targets) == 1) {
        as.numeric(expr_matrix[down_targets, ])
      } else {
        apply(expr_matrix[down_targets, , drop = FALSE], 2, median)
      }
    } else {
      rep(0, ncol(expr_matrix))
    }
    
    network_scores <- tf_expr * (up_expr - down_expr)
    
  } else if (scoring_method == "weighted_correlation") {
    # Method 3: Weight target genes by their correlation strength with TF
    # Gives more weight to targets that correlate strongly with TF
    
    if (is.null(correlations)) {
      stop("Correlations must be provided for weighted_correlation method")
    }
    
    network_scores <- rep(0, ncol(expr_matrix))
    
    # Process up-regulated targets
    for (target in up_targets) {
      if (target %in% rownames(expr_matrix)) {
        # Get correlation value
        cor_val <- correlations[correlations$Var1 == target & correlations$Var2 == tf_name, "value"]
        if (length(cor_val) > 0 && !is.na(cor_val[1])) {
          target_expr <- as.numeric(expr_matrix[target, ])
          network_scores <- network_scores + (cor_val[1] * target_expr)
        }
      }
    }
    
    # Process down-regulated targets (subtract because they are negatively regulated)
    for (target in down_targets) {
      if (target %in% rownames(expr_matrix)) {
        cor_val <- correlations[correlations$Var1 == target & correlations$Var2 == tf_name, "value"]
        if (length(cor_val) > 0 && !is.na(cor_val[1])) {
          target_expr <- as.numeric(expr_matrix[target, ])
          network_scores <- network_scores - (abs(cor_val[1]) * target_expr)
        }
      }
    }
    
    network_scores <- tf_expr * network_scores
    
  } else if (scoring_method == "viper_like") {
    # Method 4: VIPER-like approach using z-scored expression
    # Optimized version for faster computation
    
    # Calculate z-scores for all genes (standardize across cells)
    # Only z-score the genes we need for faster computation
    genes_needed <- unique(c(tf_name, up_targets, down_targets))
    genes_present <- intersect(genes_needed, rownames(expr_matrix))
    
    if (verbose) cat("      Z-scoring", length(genes_present), "genes for VIPER calculation\n")
    
    expr_subset <- expr_matrix[genes_present, , drop = FALSE]
    expr_z <- t(scale(t(expr_subset)))
    
    # Get TF z-score
    tf_z <- as.numeric(expr_z[tf_name, ])
    
    # Vectorized calculation for faster computation
    network_scores <- rep(0, ncol(expr_z))
    
    # Process targets with vectorized operations where possible
    all_targets <- c(up_targets, down_targets)
    targets_present <- intersect(all_targets, rownames(expr_z))
    
    for (target in targets_present) {
      # Determine weight and direction
      if (!is.null(correlations)) {
        cor_val <- correlations[correlations$Var1 == target & correlations$Var2 == tf_name, "value"]
        if (length(cor_val) > 0 && !is.na(cor_val[1])) {
          weight <- abs(cor_val[1])
          direction <- sign(cor_val[1])
        } else {
          weight <- 1
          direction <- ifelse(target %in% up_targets, 1, -1)
        }
      } else {
        weight <- 1
        direction <- ifelse(target %in% up_targets, 1, -1)
      }
      
      target_z <- as.numeric(expr_z[target, ])
      network_scores <- network_scores + (weight * direction * target_z)
    }
    
    # Final multiplication by TF z-score
    network_scores <- tf_z * network_scores
    
  } else if (scoring_method == "elastic_net") {
    # Method 5: Elastic net-like approach with correlation thresholding
    # Only uses correlations above a threshold
    
    if (is.null(correlations)) {
      stop("Correlations must be provided for elastic_net method")
    }
    
    network_scores <- rep(0, ncol(expr_matrix))
    
    # Get all targets and their correlations
    all_targets <- c(up_targets, down_targets)
    
    for (target in all_targets) {
      if (target %in% rownames(expr_matrix)) {
        cor_val <- correlations[correlations$Var1 == target & correlations$Var2 == tf_name, "value"]
        if (length(cor_val) > 0 && !is.na(cor_val[1])) {
          # Use correlation as coefficient, with L1 penalty-like thresholding
          beta <- cor_val[1] * (abs(cor_val[1]) > 0.3)  # Threshold at 0.3
          target_expr <- as.numeric(expr_matrix[target, ])
          network_scores <- network_scores + (beta * target_expr)
        }
      }
    }
    
    network_scores <- tf_expr * network_scores
    
  } else {
    stop("Unknown scoring method: ", scoring_method)
  }
  
  # Create data frame with scores and status
  scores_df <- data.frame(
    score = network_scores,
    status = seurat_obj@meta.data[[status_column]],
    stringsAsFactors = FALSE
  )
  
  # Remove rows with missing status
  scores_df <- scores_df[!is.na(scores_df$status), ]
  
  # Calculate statistics for each status group
  unique_status <- unique(scores_df$status)
  results <- lapply(unique_status, function(status) {
    # Get scores for this status vs others
    status_scores <- scores_df$score[scores_df$status == status]
    other_scores <- scores_df$score[scores_df$status != status]
    
    # Calculate mean scores
    mean_status <- mean(status_scores, na.rm = TRUE)
    mean_other <- mean(other_scores, na.rm = TRUE)
    
    # Calculate log2 fold change
    if (mean_status == 0 && mean_other == 0) {
      log2fc <- 0
    } else {
      log2fc <- log2((abs(mean_status) + 1e-10) / (abs(mean_other) + 1e-10))
      # Preserve sign based on which mean is higher
      if (mean_status < mean_other) log2fc <- -log2fc
    }
    
    # Statistical test (Wilcoxon rank-sum test)
    pvalue <- tryCatch({
      if (length(status_scores) > 1 && length(other_scores) > 1) {
        wilcox_test <- wilcox.test(status_scores, other_scores)
        wilcox_test$p.value
      } else {
        NA
      }
    }, error = function(e) {
      NA
    })
    
    data.frame(
      tf = tf_name,
      status = status,
      mean_score = mean_status,
      log2fc = log2fc,
      pvalue = pvalue,
      stringsAsFactors = FALSE
    )
  })
  
  # Combine results and adjust p-values for multiple testing
  results_df <- do.call(rbind, results)
  results_df$padj <- p.adjust(results_df$pvalue, method = "BH")
  results_df$significant <- ifelse(!is.na(results_df$pvalue) & 
                                   results_df$pvalue < 0.05 & 
                                   abs(results_df$log2fc) > 0.5, "*", "")
  
  # Handle any remaining NaN or Inf values
  results_df$log2fc[is.nan(results_df$log2fc) | is.infinite(results_df$log2fc)] <- 0
  results_df$mean_score[is.nan(results_df$mean_score)] <- 0
  
  return(results_df)
}

# =============================================================================
# 5. VISUALIZATION FUNCTIONS
# =============================================================================

#' Visualize individual TF network activity across conditions
#' 
#' Creates a dot plot showing network activity for a single TF across
#' different experimental conditions or cell states.
#' 
#' @param network_results Results from calculate_network_score
#' @param tf_name Name of transcription factor
#' @param program_name Name of gene program
#' @param method_name Scoring method used
#' @param output_dir Directory to save plot (optional)
#' @param plot_width Width of saved plot in inches
#' @param plot_height Height of saved plot in inches
#' @return ggplot object
plot_network_activity <- function(network_results, tf_name, program_name, 
                                  method_name, output_dir = NULL,
                                  plot_width = 8, plot_height = 6) {
  
  # Create factor ordering for better visualization
  if ("status" %in% colnames(network_results)) {
    status_levels <- unique(network_results$status)
    network_results$status <- factor(network_results$status, levels = rev(status_levels))
  }
  
  # Normalize log2fc to [-1, 1] range for consistent visualization
  max_abs_log2fc <- max(abs(network_results$log2fc), na.rm = TRUE)
  if (max_abs_log2fc > 0) {
    network_results$normalized_log2fc <- network_results$log2fc / max_abs_log2fc
  } else {
    network_results$normalized_log2fc <- network_results$log2fc
  }
  
  # Create color mapping: only significant results get color
  network_results$color_category <- "non_significant"
  network_results$color_category[network_results$significant == "*" & 
                                 network_results$normalized_log2fc > 0] <- "up"
  network_results$color_category[network_results$significant == "*" & 
                                 network_results$normalized_log2fc < 0] <- "down"
  
  # Create dot plot
  p <- ggplot(network_results, aes(x = 1, y = status)) +
    theme_minimal(base_size = 11, base_family = "Arial") +
    geom_point(aes(size = abs(normalized_log2fc), color = color_category), 
               alpha = 0.85, stroke = 0) +
    scale_color_manual(
      values = c(
        "up" = "#E31A1C",
        "down" = "#1F78B4",
        "non_significant" = "#E0E0E0"
      ),
      name = "Network Activity",
      labels = c(
        "up" = "Up-regulated",
        "down" = "Down-regulated",
        "non_significant" = "Non-significant"
      ),
      guide = guide_legend(
        override.aes = list(size = 4, alpha = 1),
        title.position = "top",
        title.hjust = 0
      )
    ) +
    scale_size_continuous(
      range = c(2, 12), 
      name = "Effect Size",
      guide = guide_legend(
        override.aes = list(alpha = 1, color = "#333333"),
        title.position = "top",
        title.hjust = 0
      )
    ) +
    scale_x_continuous(breaks = 1, labels = "", expand = expansion(mult = 0.2)) +
    labs(
      title = paste0(tf_name, " Network Activity"),
      subtitle = paste0(program_name, " program • ", method_name, " method"),
      x = NULL,
      y = "Experimental Condition"
    ) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "#F5F5F5", size = 0.25),
      axis.line.x = element_blank(),
      axis.line.y = element_line(color = "#CCCCCC", size = 0.3),
      axis.ticks = element_blank(),
      axis.text.y = element_text(size = 10, color = "#333333"),
      axis.text.x = element_blank(),
      plot.title = element_text(size = 14, face = "bold", color = "#1A1A1A"),
      plot.subtitle = element_text(size = 11, color = "#666666"),
      legend.position = "right"
    )
  
  # Save plot if requested
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    
    safe_program <- gsub("[^[:alnum:]]", "_", program_name)
    safe_tf <- gsub("[^[:alnum:]]", "_", tf_name)
    safe_method <- gsub("[^[:alnum:]]", "_", method_name)
    filename <- file.path(output_dir, paste0("network_", safe_program, "_", safe_tf, "_", safe_method, ".png"))
    
    plot_height_adj <- max(plot_height, length(unique(network_results$status)) * 0.6)
    ggsave(filename, p, width = plot_width, height = plot_height_adj, 
           dpi = 300, device = "png", bg = "white")
    cat("      Saved individual network plot:", filename, "\n")
  }
  
  return(p)
}

#' Create combined network visualization for multiple TFs
#' 
#' Shows network activity for all TFs in a program as a matrix plot.
#' 
#' @param all_network_results List of network results for multiple TFs
#' @param program_name Name of gene program
#' @param method_name Scoring method used
#' @param output_dir Directory to save plot (optional)
#' @param plot_width Width of saved plot in inches
#' @param plot_height Height of saved plot in inches
#' @return ggplot object
plot_combined_networks <- function(all_network_results, program_name, 
                                   method_name, output_dir = NULL,
                                   plot_width = 12, plot_height = 4) {
  
  # Combine all network results for this program
  combined_data <- data.frame()
  
  for (tf_name in names(all_network_results)) {
    tf_data <- all_network_results[[tf_name]]
    if (!is.null(tf_data)) {
      tf_data$tf <- tf_name
      combined_data <- rbind(combined_data, tf_data)
    }
  }
  
  if (nrow(combined_data) == 0) {
    cat("    No network data to plot for program", program_name, "\n")
    return(NULL)
  }
  
  # Create factor ordering
  if ("status" %in% colnames(combined_data)) {
    status_levels <- unique(combined_data$status)
    combined_data$status <- factor(combined_data$status, levels = rev(status_levels))
  }
  
  tf_order <- unique(combined_data$tf)
  combined_data$tf <- factor(combined_data$tf, levels = tf_order)
  
  # Normalize log2fc to [-1, 1] range for consistent coloring
  max_abs_log2fc <- max(abs(combined_data$log2fc), na.rm = TRUE)
  if (max_abs_log2fc > 0) {
    combined_data$normalized_log2fc <- combined_data$log2fc / max_abs_log2fc
  } else {
    combined_data$normalized_log2fc <- combined_data$log2fc
  }
  
  # Create color mapping
  combined_data$color_category <- "non_significant"
  combined_data$color_category[combined_data$significant == "*" & 
                               combined_data$normalized_log2fc > 0] <- "up"
  combined_data$color_category[combined_data$significant == "*" & 
                               combined_data$normalized_log2fc < 0] <- "down"
  
  # Create the combined plot
  p <- ggplot(combined_data, aes(x = tf, y = status)) +
    theme_minimal(base_size = 11, base_family = "Arial") +
    geom_point(aes(size = abs(normalized_log2fc), color = color_category), 
               alpha = 0.85, stroke = 0) +
    scale_color_manual(
      values = c(
        "up" = "#E31A1C",
        "down" = "#1F78B4",
        "non_significant" = "#E0E0E0"
      ),
      name = "Network Activity",
      labels = c(
        "up" = "Up-regulated",
        "down" = "Down-regulated", 
        "non_significant" = "Non-significant"
      ),
      guide = guide_legend(
        override.aes = list(size = 4, alpha = 1),
        title.position = "top",
        title.hjust = 0
      )
    ) +
    scale_size_continuous(
      range = c(1, 10), 
      name = "Effect Size",
      guide = guide_legend(
        override.aes = list(alpha = 1, color = "#333333"),
        title.position = "top",
        title.hjust = 0
      )
    ) +
    scale_x_discrete(expand = expansion(mult = 0.05)) +
    scale_y_discrete(expand = expansion(mult = 0.03)) +
    labs(
      title = paste0(program_name, ": TF Co-expression Networks"),
      subtitle = paste0("Network activity analysis using ", method_name, " method"),
      x = "Transcription Factors",
      y = "Experimental Condition"
    ) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_line(color = "#F5F5F5", size = 0.25),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "#CCCCCC", size = 0.3),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      plot.title = element_text(size = 16, face = "bold", color = "#1A1A1A"),
      plot.subtitle = element_text(size = 12, color = "#666666"),
      legend.position = "right"
    )
  
  # Save plot if requested
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    
    safe_program <- gsub("[^[:alnum:]]", "_", program_name)
    safe_method <- gsub("[^[:alnum:]]", "_", method_name)
    filename <- file.path(output_dir, paste0("combined_networks_", safe_program, "_", safe_method, ".png"))
    
    ggsave(filename, p, width = plot_width, height = plot_height, dpi = 300, device = "png", bg = "white")
    cat("    Saved combined network plot:", filename, "\n")
  }
  
  return(p)
}

# =============================================================================
# 6. MAIN ANALYSIS PIPELINE
# =============================================================================

#' Run complete TF co-expression network analysis
#' 
#' This is the main function that orchestrates the entire analysis workflow.
#' 
#' OUTPUTS CREATED:
#' - Correlation heatmaps: PNG files in correlations/ subdirectory
#' - Individual TF plots: PNG files in individual_networks_[method]/ subdirectory  
#' - Combined overview plots: PNG files in combined_networks_[method]/ subdirectory
#' - RData file: tf_conet_results_[method].RData with all results
#' - Analysis summary: analysis_summary.txt with statistics
#' 
#' RESULTS ACCESS:
#' - results$correlations: List with correlation data for each program
#' - results$networks: List with network activity data for each program and TF
#' - results$method: Scoring method used
#' - results$parameters: Analysis parameters used
#' 
#' @param seurat_obj Seurat object (should be pseudobulk or averaged data)
#' @param gene_programs Named list where each element contains genes for a program
#' @param transcription_factors Vector of transcription factor gene names
#' @param scoring_method Method for network scoring (default: "viper_like")
#' @param n_top_genes Number of top genes to use per program
#' @param n_top_tfs Number of top TFs to use per program
#' @param status_column Metadata column for experimental conditions
#' @param assay_name Seurat assay to use
#' @param output_dir Directory for saving results and plots
#' @param create_plots Whether to create and save plots
#' @param use_pseudobulk Whether to create pseudobulk data (if FALSE, uses data as-is)
#' @param grouping_column Column for pseudobulk grouping (if use_pseudobulk=TRUE)
#' @param min_cells_per_split Minimum cells per pseudobulk sample
#' @param correlation_method Method for correlation analysis ("spearman" or "pearson")
#' @param pvalue_threshold P-value threshold for significance
#' @param correlation_threshold Correlation coefficient threshold for significance
#' @param color_scheme Custom color scheme (optional)
#' @param verbose Whether to print detailed progress messages
#' @return List containing all analysis results
run_tf_conet_analysis <- function(seurat_obj, 
                                  gene_programs, 
                                  transcription_factors,
                                  scoring_method = "viper_like",
                                  n_top_genes = 100,
                                  n_top_tfs = 50,
                                  status_column = "seurat_clusters",
                                  assay_name = "RNA",
                                  output_dir = "tf_conet_results",
                                  create_plots = TRUE,
                                  use_pseudobulk = TRUE,
                                  grouping_column = "orig.ident",
                                  min_cells_per_split = 10,
                                  correlation_method = "spearman",
                                  pvalue_threshold = 0.05,
                                  correlation_threshold = 0.1,
                                  color_scheme = NULL,
                                  verbose = TRUE) {
  
  # Validate inputs
  valid_methods <- c("linear_mean", "linear_median", "weighted_correlation", 
                     "viper_like", "elastic_net")
  if (!scoring_method %in% valid_methods) {
    stop("scoring_method must be one of: ", paste(valid_methods, collapse = ", "))
  }
  
  valid_cor_methods <- c("spearman", "pearson")
  if (!correlation_method %in% valid_cor_methods) {
    stop("correlation_method must be one of: ", paste(valid_cor_methods, collapse = ", "))
  }
  
  if (is.null(color_scheme)) {
    color_scheme <- get_default_colors()
  }
  
  if (verbose) {
    cat("=============================================================================\n")
    cat("TFCoNet: Transcription Factor Co-expression Network Analysis\n")
    cat("=============================================================================\n")
    cat("Analysis Parameters:\n")
    cat("- Scoring method:", scoring_method, "\n")
    cat("- Correlation method:", correlation_method, "\n")
    cat("- P-value threshold:", pvalue_threshold, "\n")
    cat("- Correlation threshold:", correlation_threshold, "\n")
    cat("- Top genes per program:", n_top_genes, "\n")
    cat("- Top TFs per program:", n_top_tfs, "\n")
    cat("- Status column:", status_column, "\n")
    cat("- Use pseudobulk:", use_pseudobulk, "\n")
    if (use_pseudobulk) {
      cat("- Grouping column:", grouping_column, "\n")
      cat("- Min cells per split:", min_cells_per_split, "\n")
    }
    cat("- Programs to analyze:", length(gene_programs), "\n")
    cat("- Output directory:", output_dir, "\n\n")
  }
  
  # Data preparation
  if (use_pseudobulk) {
    if (verbose) cat("Step 1: Preparing pseudobulk data...\n")
    analysis_obj <- prepare_seurat_for_tfconet(
      seurat_obj = seurat_obj,
      grouping_column = grouping_column,
      min_cells_per_split = min_cells_per_split,
      status_column = status_column,
      assay_name = assay_name,
      verbose = verbose
    )
  } else {
    if (verbose) cat("Step 1: Using data as-is (no pseudobulk)...\n")
    analysis_obj <- seurat_obj
    analysis_obj@active.assay <- assay_name
  }
  
  # Get TFs present in the data
  tfs_in_obj <- intersect(rownames(analysis_obj), transcription_factors)
  if (verbose) {
    cat("Step 2: Validating transcription factors...\n")
    cat("  TFs found in data:", length(tfs_in_obj), "out of", length(transcription_factors), "\n")
    if (length(tfs_in_obj) < length(transcription_factors)) {
      missing_tfs <- setdiff(transcription_factors, tfs_in_obj)
      cat("  Missing TFs:", paste(head(missing_tfs, 5), collapse = ", "), 
          ifelse(length(missing_tfs) > 5, "...", ""), "\n")
    }
    cat("\n")
  }
  
  # Create output directories
  if (create_plots) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    correlation_dir <- file.path(output_dir, "correlations")
    network_dir <- file.path(output_dir, paste0("individual_networks_", scoring_method))
    combined_dir <- file.path(output_dir, paste0("combined_networks_", scoring_method))
    
    dir.create(correlation_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(network_dir, showWarnings = FALSE, recursive = TRUE)
    dir.create(combined_dir, showWarnings = FALSE, recursive = TRUE)
  }
  
  # Initialize results storage
  all_correlation_results <- list()
  all_network_results <- list()
  
  # Process each gene program
  program_count <- 0
  for (program_name in names(gene_programs)) {
    
    program_count <- program_count + 1
    if (verbose) {
      cat("\n", strrep("=", 60), "\n")
      cat("Step", program_count + 2, ": Processing program", program_count, "of", length(gene_programs), ":", program_name, "\n")
      cat(strrep("=", 60), "\n")
    }
    
    # Get top genes and TFs for this program
    program_genes <- gene_programs[[program_name]]
    top_genes <- program_genes[1:min(n_top_genes, length(program_genes))]
    top_tfs <- intersect(program_genes[1:min(n_top_tfs, length(program_genes))], tfs_in_obj)
    
    if (verbose) {
      cat("  Program genes available:", length(intersect(program_genes, rownames(analysis_obj))), 
          "out of", length(program_genes), "\n")
      cat("  Top genes selected:", length(top_genes), "\n")
      cat("  Top TFs selected:", length(top_tfs), "\n")
    }
    
    if (length(top_tfs) == 0) {
      if (verbose) cat("  No TFs found for program", program_name, ". Skipping.\n")
      next
    }
    
    # Create expression matrix for correlation analysis
    genes_for_correlation <- unique(c(top_genes, top_tfs))
    genes_for_correlation <- intersect(genes_for_correlation, rownames(analysis_obj))
    
    if (length(genes_for_correlation) < 2) {
      if (verbose) cat("  Insufficient genes for correlation analysis in program", program_name, ". Skipping.\n")
      next
    }
    
    # Get expression matrix
    expr_matrix <- as.matrix(GetAssayData(analysis_obj, assay = assay_name, slot = "data"))
    expr_subset <- expr_matrix[genes_for_correlation, ]
    
    if (verbose) cat("  Expression matrix dimensions:", dim(expr_subset), "\n")
    
    # =========================================================================
    # CORRELATION ANALYSIS
    # =========================================================================
    
    if (verbose) cat("  Computing correlations using", correlation_method, "method...\n")
    
    # Initialize correlation and p-value matrices
    cor_matrix <- matrix(NA, nrow = length(top_genes), ncol = length(top_tfs))
    pval_matrix <- matrix(NA, nrow = length(top_genes), ncol = length(top_tfs))
    rownames(cor_matrix) <- top_genes
    colnames(cor_matrix) <- top_tfs
    rownames(pval_matrix) <- top_genes
    colnames(pval_matrix) <- top_tfs
    
    # Compute correlations between genes and TFs
    for (i in seq_along(top_tfs)) {
      tf <- top_tfs[i]
      if (verbose && i %% 10 == 0) cat("    Processing TF", i, "of", length(top_tfs), "\n")
      
      if (!tf %in% rownames(expr_subset)) next
      
      for (gene in top_genes) {
        if (!gene %in% rownames(expr_subset)) next
        
        # Correlation test (user-specified method)
        test_result <- tryCatch({
          cor.test(as.numeric(expr_subset[tf, ]), 
                   as.numeric(expr_subset[gene, ]),
                   method = correlation_method)
        }, error = function(e) {
          list(estimate = NA, p.value = NA)
        })
        
        cor_matrix[gene, tf] <- test_result$estimate
        pval_matrix[gene, tf] <- test_result$p.value
      }
    }
    
    # Clean and prepare correlation data
    cor_df <- as.data.frame(cor_matrix)
    pval_df <- as.data.frame(pval_matrix)
    
    # Remove rows/columns with all NAs
    valid_genes <- rownames(cor_df)[!apply(is.na(cor_df), 1, all)]
    valid_tfs <- colnames(cor_df)[!apply(is.na(cor_df), 2, all)]
    
    cor_df_clean <- cor_df[valid_genes, valid_tfs, drop = FALSE]
    pval_df_clean <- pval_df[valid_genes, valid_tfs, drop = FALSE]
    
    if (nrow(cor_df_clean) == 0 || ncol(cor_df_clean) == 0) {
      if (verbose) cat("  No valid correlations found for program", program_name, ". Skipping.\n")
      next
    }
    
    # Melt for visualization
    cor_melted <- melt(as.matrix(cor_df_clean))
    pval_melted <- melt(as.matrix(pval_df_clean))
    cor_melted$pvalue <- pval_melted$value
    
    # Add significance stars based on user thresholds
    cor_melted$stars <- ""
    cor_melted$stars[cor_melted$pvalue <= pvalue_threshold & abs(cor_melted$value) > correlation_threshold] <- "*"
    cor_melted$stars[cor_melted$pvalue <= (pvalue_threshold/10) & abs(cor_melted$value) > correlation_threshold] <- "**"
    cor_melted$stars[cor_melted$pvalue <= (pvalue_threshold/100) & abs(cor_melted$value) > correlation_threshold] <- "***"
    
    if (verbose) {
      cat("  Correlation significance summary:\n")
      sig_table <- table(cor_melted$stars)
      for (sig_level in names(sig_table)) {
        if (sig_level == "") {
          cat("    Non-significant:", sig_table[sig_level], "\n")
        } else {
          cat("   ", sig_level, ":", sig_table[sig_level], "\n")
        }
      }
    }
    
    # Store correlation results
    all_correlation_results[[program_name]] <- cor_melted
    
    # Create correlation heatmap
    if (create_plots) {
      if (verbose) cat("  Creating correlation heatmap...\n")
      p_corr <- plot_correlation_heatmap(cor_melted, program_name, 
                                         correlation_dir, color_scheme$correlation)
    }
    
    # =========================================================================
    # NETWORK ACTIVITY ANALYSIS
    # =========================================================================
    
    if (verbose) cat("  Calculating network activity using", scoring_method, "method...\n")
    
    # Get significant correlations only
    cor_melted_sig <- subset(cor_melted, stars != "" & !is.na(value))
    
    if (nrow(cor_melted_sig) == 0) {
      if (verbose) cat("  No significant correlations found for program", program_name, ". Skipping network analysis.\n")
      next
    }
    
    # Process each TF to build co-expression networks
    program_network_results <- list()
    tf_count <- 0
    
    for (tf in unique(cor_melted_sig$Var2)) {
      tf_count <- tf_count + 1
      if (verbose) cat("    Processing TF", tf_count, "of", length(unique(cor_melted_sig$Var2)), ":", tf, "\n")
      
      # Get significantly correlated genes for this TF
      tf_correlations <- subset(cor_melted_sig, Var2 == tf)
      
      # Separate positive and negative correlations
      # Positive correlations suggest co-activation
      # Negative correlations suggest co-repression
      up_targets <- as.character(tf_correlations$Var1[tf_correlations$value > 0])
      down_targets <- as.character(tf_correlations$Var1[tf_correlations$value < 0])
      
      if (verbose) {
        cat("      Co-activated targets:", length(up_targets), "\n")
        cat("      Co-repressed targets:", length(down_targets), "\n")
      }
      
      if (length(up_targets) + length(down_targets) == 0) {
        if (verbose) cat("      No targets found for TF", tf, ". Skipping.\n")
        next
      }
      
      # Calculate network activity scores
      tryCatch({
        # Prepare correlations data if needed by the scoring method
        correlations_for_scoring <- NULL
        if (scoring_method %in% c("weighted_correlation", "viper_like", "elastic_net")) {
          correlations_for_scoring <- cor_melted
        }
        
        network_scores <- calculate_network_score(
          seurat_obj = analysis_obj,
          tf_name = tf,
          up_targets = up_targets,
          down_targets = down_targets,
          correlations = correlations_for_scoring,
          status_column = status_column,
          assay = assay_name,
          slot = "data",
          scoring_method = scoring_method,
          verbose = verbose
        )
        
        if (!is.null(network_scores)) {
          network_scores$program <- program_name
          program_network_results[[tf]] <- network_scores
          
          # Create individual network visualization
          if (create_plots) {
            if (verbose) cat("      Creating individual network plot...\n")
            p_network <- plot_network_activity(network_scores, tf, program_name, 
                                               scoring_method, network_dir)
          }
          
          if (verbose) cat("      Network scores calculated successfully for", tf, "\n")
        }
        
      }, error = function(e) {
        if (verbose) cat("      Error calculating network scores for", tf, ":", e$message, "\n")
      })
    }
    
    # Store results and create combined visualization
    if (length(program_network_results) > 0) {
      all_network_results[[program_name]] <- program_network_results
      if (verbose) cat("  Network analysis completed for", length(program_network_results), "TFs in", program_name, "\n")
      
      # Create combined network plot for this program
      if (create_plots) {
        if (verbose) cat("  Creating combined network overview plot...\n")
        p_combined <- plot_combined_networks(program_network_results, program_name, 
                                             scoring_method, combined_dir)
      }
    }
  }
  
  # ==========================================================================
  # SUMMARY AND SAVE RESULTS
  # ==========================================================================
  
  if (verbose) {
    cat("\n", strrep("=", 60), "\n")
    cat("ANALYSIS COMPLETE\n")
    cat(strrep("=", 60), "\n")
    
    cat("Scoring method used:", scoring_method, "\n")
    cat("Programs with correlations:", length(all_correlation_results), "\n")
    cat("Programs with network activity:", length(all_network_results), "\n")
  }
  
  # Save all results as RData
  if (length(all_correlation_results) > 0 || length(all_network_results) > 0) {
    results_file <- file.path(output_dir, paste0("tf_conet_results_", scoring_method, ".RData"))
    save(all_correlation_results, all_network_results, file = results_file)
    if (verbose) cat("Results saved to:", results_file, "\n")
  }
  
  # Print detailed summary
  total_networks <- 0
  total_significant_conditions <- 0
  
  if (verbose && length(all_network_results) > 0) {
    for (program_name in names(all_network_results)) {
      cat("\nProgram:", program_name, "\n")
      program_networks <- length(all_network_results[[program_name]])
      cat("  TF networks analyzed:", program_networks, "\n")
      total_networks <- total_networks + program_networks
      
      # Count significant conditions across all TFs in this program
      program_sig_conditions <- 0
      for (tf in names(all_network_results[[program_name]])) {
        tf_scores <- all_network_results[[program_name]][[tf]]
        tf_sig <- sum(tf_scores$significant == "*", na.rm = TRUE)
        program_sig_conditions <- program_sig_conditions + tf_sig
        if (tf_sig > 0) {
          cat("    ", tf, "- Significant conditions:", tf_sig, "\n")
        }
      }
      total_significant_conditions <- total_significant_conditions + program_sig_conditions
    }
    
    cat("\nOVERALL SUMMARY:\n")
    cat("Total TF networks analyzed:", total_networks, "\n")
    cat("Total significant condition-TF pairs:", total_significant_conditions, "\n")
  }
  
  # Print output organization
  if (verbose && create_plots) {
    cat("\nOUTPUT LOCATIONS:\n")
    cat("- Correlation heatmaps: '", file.path(output_dir, "correlations/"), "'\n", sep = "")
    cat("- Individual TF network plots: '", file.path(output_dir, paste0("individual_networks_", scoring_method, "/")), "'\n", sep = "")
    cat("- Combined network overview plots: '", file.path(output_dir, paste0("combined_networks_", scoring_method, "/")), "'\n", sep = "")
    cat("- Analysis results (RData): '", file.path(output_dir, paste0("tf_conet_results_", scoring_method, ".RData")), "'\n", sep = "")
    
    cat("\nACCESSING RESULTS:\n")
    cat("- results$correlations: Correlation data for each program\n")
    cat("- results$networks: Network activity data for each program and TF\n") 
    cat("- results$method: Scoring method used\n")
    cat("- results$parameters: Analysis parameters\n")
  }
  
  if (verbose) cat("\nTFCoNet analysis pipeline completed successfully!\n")
  
  return(list(
    correlations = all_correlation_results,
    networks = all_network_results,
    method = scoring_method,
    parameters = list(
      n_top_genes = n_top_genes,
      n_top_tfs = n_top_tfs,
      status_column = status_column,
      assay_name = assay_name,
      correlation_method = correlation_method,
      pvalue_threshold = pvalue_threshold,
      correlation_threshold = correlation_threshold,
      use_pseudobulk = use_pseudobulk,
      grouping_column = ifelse(use_pseudobulk, grouping_column, NA),
      min_cells_per_split = ifelse(use_pseudobulk, min_cells_per_split, NA)
    )
  ))
}

# =============================================================================
# 7. CONVENIENCE FUNCTIONS
# =============================================================================

#' Prepare Seurat object for TFCoNet analysis
#' 
#' Helper function to subset and prepare Seurat object for network analysis.
#' Creates pseudobulk data from single-cell data using random splits.
#' 
#' @param seurat_obj Original Seurat object
#' @param subset_criteria Subsetting criteria (e.g., tissue == "pbmc")
#' @param grouping_column Column to create random splits from
#' @param min_cells_per_split Minimum cells per pseudobulk sample
#' @param status_column Column defining experimental conditions
#' @param assay_name Active assay to use
#' @param verbose Whether to print progress messages
#' @return Prepared pseudobulk Seurat object
prepare_seurat_for_tfconet <- function(seurat_obj, subset_criteria = NULL, 
                                       grouping_column = "orig.ident",
                                       min_cells_per_split = 10,
                                       status_column = "seurat_clusters",
                                       assay_name = "RNA",
                                       verbose = TRUE) {
  
  if (verbose) cat("  Preparing Seurat object for TFCoNet analysis...\n")
  
  # Apply subsetting if specified
  if (!is.null(subset_criteria)) {
    # Note: subset_criteria should be a logical vector or expression
    seurat_obj <- subset(seurat_obj, subset = subset_criteria)
    if (verbose) cat("    Applied subsetting. Cells remaining:", ncol(seurat_obj), "\n")
  }
  
  # Create random splits for pseudobulk analysis
  seurat_obj <- split_metadata_into_portions(
    seurat_obj,
    metadata_col = grouping_column,
    min_cells = min_cells_per_split,
    new_metadata_col = "random_splits",
    verbose = verbose
  )
  
  # Set active assay and normalize if needed
  seurat_obj@active.assay <- assay_name
  if (!"data" %in% names(seurat_obj@assays[[assay_name]]@layers)) {
    if (verbose) cat("    Normalizing data...\n")
    seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
  }
  
  # Create pseudobulk data using random splits
  if (verbose) cat("    Creating pseudobulk data...\n")
  pseudobulk_obj <- AverageExpression(seurat_obj, slot = "count", 
                                      group.by = "random_splits", 
                                      return.seurat = TRUE, verbose = FALSE)
  pseudobulk_obj <- NormalizeData(pseudobulk_obj, verbose = FALSE)
  pseudobulk_obj$random_splits <- colnames(pseudobulk_obj)
  
  # Transfer status information to pseudobulk
  pseudobulk_obj@meta.data[[status_column]] <- ""
  for (split_id in unique(pseudobulk_obj$random_splits)) {
    # Find the most common status in this split
    cells_in_split <- which(seurat_obj$random_splits == split_id)
    if (length(cells_in_split) > 0) {
      status_values <- seurat_obj@meta.data[cells_in_split, status_column]
      most_common_status <- names(sort(table(status_values), decreasing = TRUE))[1]
      pseudobulk_obj@meta.data[pseudobulk_obj$random_splits == split_id, status_column] <- most_common_status
    }
  }
  
  if (verbose) {
    cat("    Pseudobulk object created with", ncol(pseudobulk_obj), "samples\n")
    cat("    Status distribution:\n")
    status_dist <- table(pseudobulk_obj@meta.data[[status_column]])
    for (status in names(status_dist)) {
      cat("      ", status, ":", status_dist[status], "\n")
    }
  }
  
  return(pseudobulk_obj)
}

#' Extract top results from TFCoNet analysis
#' 
#' Convenience function to extract the most significant TF-condition pairs
#' from analysis results.
#' 
#' @param tfconet_results Results from run_tf_conet_analysis
#' @param n_top Number of top results to extract
#' @param min_effect_size Minimum absolute log2FC to include
#' @return Data frame with top significant results
extract_top_tf_results <- function(tfconet_results, n_top = 20, min_effect_size = 0.5) {
  
  if (length(tfconet_results$networks) == 0) {
    cat("No network results found in the analysis.\n")
    return(NULL)
  }
  
  # Combine all network results
  all_results <- data.frame()
  
  for (program in names(tfconet_results$networks)) {
    for (tf in names(tfconet_results$networks[[program]])) {
      tf_data <- tfconet_results$networks[[program]][[tf]]
      tf_data$program <- program
      tf_data$tf <- tf
      all_results <- rbind(all_results, tf_data)
    }
  }
  
  # Filter for significant results with sufficient effect size
  significant_results <- subset(all_results, 
                                significant == "*" & 
                                abs(log2fc) >= min_effect_size)
  
  if (nrow(significant_results) == 0) {
    cat("No significant results found with effect size >=", min_effect_size, "\n")
    cat("Returning all results.\n")
    return(all_results)
  }
  
  # Sort by absolute log2 fold change
  significant_results <- significant_results[order(abs(significant_results$log2fc), 
                                                   decreasing = TRUE), ]
  
  # Return top results
  top_results <- head(significant_results, n_top)
  
  return(top_results)
}

# =============================================================================
# 8. SUMMARY AND EXPORT FUNCTIONS
# =============================================================================

#' Generate summary report of TFCoNet analysis
#' 
#' Creates a comprehensive text summary of the analysis results including 
#' statistics and top findings.
#' 
#' @param tfconet_results Results from run_tf_conet_analysis
#' @param output_file File path to save summary (optional)
#' @param n_top_results Number of top results to include in summary
#' @return Character vector containing summary text
generate_analysis_summary <- function(tfconet_results, output_file = NULL, 
                                       n_top_results = 10) {
  
  summary_lines <- c()
  
  summary_lines <- c(summary_lines, "=============================================================================")
  summary_lines <- c(summary_lines, "TFCoNet Analysis Summary")
  summary_lines <- c(summary_lines, "=============================================================================")
  summary_lines <- c(summary_lines, paste("Analysis method:", tfconet_results$method))
  summary_lines <- c(summary_lines, paste("Date:", Sys.Date()))
  summary_lines <- c(summary_lines, "")
  
  # Parameters
  params <- tfconet_results$parameters
  summary_lines <- c(summary_lines, "ANALYSIS PARAMETERS:")
  summary_lines <- c(summary_lines, paste("- Scoring method:", tfconet_results$method))
  summary_lines <- c(summary_lines, paste("- Correlation method:", params$correlation_method))
  summary_lines <- c(summary_lines, paste("- P-value threshold:", params$pvalue_threshold))
  summary_lines <- c(summary_lines, paste("- Correlation threshold:", params$correlation_threshold))
  summary_lines <- c(summary_lines, paste("- Top genes per program:", params$n_top_genes))
  summary_lines <- c(summary_lines, paste("- Top TFs per program:", params$n_top_tfs))
  summary_lines <- c(summary_lines, paste("- Status column:", params$status_column))
  summary_lines <- c(summary_lines, paste("- Assay used:", params$assay_name))
  summary_lines <- c(summary_lines, paste("- Used pseudobulk:", params$use_pseudobulk))
  if (!is.na(params$grouping_column)) {
    summary_lines <- c(summary_lines, paste("- Grouping column:", params$grouping_column))
    summary_lines <- c(summary_lines, paste("- Min cells per split:", params$min_cells_per_split))
  }
  summary_lines <- c(summary_lines, "")
  
  # Overall statistics
  n_programs <- length(tfconet_results$correlations)
  n_network_programs <- length(tfconet_results$networks)
  
  total_tfs <- 0
  total_significant <- 0
  
  for (program in names(tfconet_results$networks)) {
    total_tfs <- total_tfs + length(tfconet_results$networks[[program]])
    for (tf in names(tfconet_results$networks[[program]])) {
      tf_results <- tfconet_results$networks[[program]][[tf]]
      total_significant <- total_significant + sum(tf_results$significant == "*", na.rm = TRUE)
    }
  }
  
  summary_lines <- c(summary_lines, "OVERALL STATISTICS:")
  summary_lines <- c(summary_lines, paste("- Programs analyzed:", n_programs))
  summary_lines <- c(summary_lines, paste("- Programs with networks:", n_network_programs))
  summary_lines <- c(summary_lines, paste("- Total TF networks:", total_tfs))
  summary_lines <- c(summary_lines, paste("- Total significant TF-condition pairs:", total_significant))
  summary_lines <- c(summary_lines, "")
  
  # Top results
  top_results <- extract_top_tf_results(tfconet_results, n_top_results)
  if (!is.null(top_results) && nrow(top_results) > 0) {
    summary_lines <- c(summary_lines, paste0("TOP ", n_top_results, " SIGNIFICANT TF-CONDITION PAIRS:"))
    for (i in 1:min(n_top_results, nrow(top_results))) {
      result <- top_results[i, ]
      summary_lines <- c(summary_lines, paste0(i, ". ", result$tf, " in ", result$program, 
                                                " (", result$status, "): log2FC = ", 
                                                round(result$log2fc, 3), 
                                                ", p = ", format(result$pvalue, digits = 3)))
    }
  }
  
  summary_lines <- c(summary_lines, "")
  summary_lines <- c(summary_lines, "=============================================================================")
  
  # Save to file if requested
  if (!is.null(output_file)) {
    writeLines(summary_lines, output_file)
    cat("Summary saved to:", output_file, "\n")
  }
  
  return(summary_lines)
}