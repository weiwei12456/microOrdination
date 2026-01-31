#' Plot Ordination Results
#'
#' @description
#' Create publication-quality plots for ordination results
#'
#' @param ord_result Result object from run_ordination()
#' @param metadata Data frame with sample metadata
#' @param color_by Column name in metadata for coloring points
#' @param shape_by Column name in metadata for point shapes
#' @param ellipse Logical, whether to draw confidence ellipses (default: TRUE)
#' @param ellipse_level Confidence level for ellipses (default: 0.95)
#' @param title Plot title
#' @param point_size Size of points (default: 4)
#' @param point_alpha Transparency of points (default: 0.7)
#' @param palette Color palette (default: "Set1")
#' @param label_samples Logical, whether to label samples (default: FALSE)
#' @param dims Dimensions to plot (default: c(1, 2))
#'
#' @return A ggplot2 object
#' @export
#'
#' @examples
#' # Generate example data
#' set.seed(123)
#' otu_data <- matrix(rpois(200, 10), nrow = 20, ncol = 10)
#' rownames(otu_data) <- paste0("Sample", 1:20)
#' metadata <- data.frame(
#'   Sample = rownames(otu_data),
#'   Group = rep(c("A", "B"), each = 10)
#' )
#' 
#' # Run ordination
#' result <- run_ordination(otu_data, method = "pca")
#' 
#' # Plot
#' p <- plot_ordination(result, metadata, color_by = "Group")
plot_ordination <- function(ord_result,
                           metadata = NULL,
                           color_by = NULL,
                           shape_by = NULL,
                           ellipse = TRUE,
                           ellipse_level = 0.95,
                           title = NULL,
                           point_size = 4,
                           point_alpha = 0.7,
                           palette = "Set1",
                           label_samples = FALSE,
                           dims = c(1, 2)) {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting")
  }
  
  # Extract scores
  scores <- ord_result$scores
  
  # Ensure we have the requested dimensions
  if (ncol(scores) < max(dims)) {
    stop("Requested dimensions not available in ordination result")
  }
  
  # Select dimensions
  plot_data <- scores[, dims, drop = FALSE]
  plot_data$Sample <- rownames(plot_data)
  
  # Merge with metadata if provided
  if (!is.null(metadata)) {
    if (!"Sample" %in% colnames(metadata)) {
      metadata$Sample <- rownames(metadata)
    }
    plot_data <- merge(plot_data, metadata, by = "Sample", all.x = TRUE)
  }
  
  # Get axis labels
  axis_labels <- get_axis_labels(ord_result, dims)
  
  # Create base plot
  p <- ggplot2::ggplot(plot_data, 
                       ggplot2::aes(x = .data[[colnames(plot_data)[2]]], 
                                   y = .data[[colnames(plot_data)[3]]]))
  
  # Add ellipses if requested and color_by is specified
  if (ellipse && !is.null(color_by) && color_by %in% colnames(plot_data)) {
    p <- p + ggplot2::stat_ellipse(
      ggplot2::aes(color = .data[[color_by]]),
      type = "t",
      level = ellipse_level,
      linetype = 2,
      show.legend = FALSE
    )
  }
  
  # Add points
  if (!is.null(color_by) && !is.null(shape_by)) {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(color = .data[[color_by]], shape = .data[[shape_by]]),
      size = point_size,
      alpha = point_alpha
    )
  } else if (!is.null(color_by)) {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(color = .data[[color_by]]),
      size = point_size,
      alpha = point_alpha
    )
  } else if (!is.null(shape_by)) {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(shape = .data[[shape_by]]),
      size = point_size,
      alpha = point_alpha
    )
  } else {
    p <- p + ggplot2::geom_point(size = point_size, alpha = point_alpha)
  }
  
  # Add sample labels if requested
  if (label_samples) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggplot2::geom_text(ggplot2::aes(label = Sample), 
                                  size = 3, vjust = -0.5)
    } else {
      p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 3)
    }
  }
  
  # Add theme and labels
  p <- p + 
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "right",
      text = ggplot2::element_text(size = 12)
    ) +
    ggplot2::labs(
      x = axis_labels[1],
      y = axis_labels[2],
      title = if (is.null(title)) get_plot_title(ord_result) else title
    )
  
  # Add color scale
  if (!is.null(color_by) && color_by %in% colnames(plot_data)) {
    p <- p + ggplot2::scale_color_brewer(palette = palette)
  }
  
  return(p)
}


#' Get axis labels for ordination plot
#' @keywords internal
get_axis_labels <- function(ord_result, dims) {
  method <- ord_result$method
  
  # Get axis names
  axis_names <- colnames(ord_result$scores)[dims]
  
  # Add variance if available
  if (!is.null(ord_result$variance)) {
    var_explained <- ord_result$variance[dims]
    labels <- paste0(axis_names, " (", round(var_explained, 2), "%)")
  } else if (!is.null(ord_result$stress)) {
    # For NMDS, show stress
    labels <- axis_names
  } else {
    labels <- axis_names
  }
  
  return(labels)
}


#' Get plot title
#' @keywords internal
get_plot_title <- function(ord_result) {
  method_names <- c(
    pca = "Principal Component Analysis (PCA)",
    pcoa = "Principal Coordinates Analysis (PCoA)",
    nmds = "Non-metric Multidimensional Scaling (NMDS)",
    tsne = "t-SNE",
    umap = "UMAP",
    ca = "Correspondence Analysis (CA)",
    dca = "Detrended Correspondence Analysis (DCA)",
    cca = "Canonical Correspondence Analysis (CCA)",
    rda = "Redundancy Analysis (RDA)",
    dbrda = "Distance-based RDA (db-RDA)",
    mds = "Classical Multidimensional Scaling (MDS)",
    lda = "Linear Discriminant Analysis (LDA)",
    plsda = "Partial Least Squares DA (PLS-DA)",
    kpca = "Kernel PCA",
    ica = "Independent Component Analysis (ICA)"
  )
  
  title <- method_names[ord_result$method]
  
  # Add distance info for distance-based methods
  if (!is.null(ord_result$distance)) {
    title <- paste0(title, " (", ord_result$distance, " distance)")
  }
  
  # Add stress for NMDS
  if (!is.null(ord_result$stress)) {
    title <- paste0(title, " - Stress: ", round(ord_result$stress, 3))
  }
  
  return(title)
}


#' Create Scree Plot
#'
#' @description
#' Create a scree plot showing variance explained by each axis
#'
#' @param ord_result Result object from run_ordination()
#' @param n_axes Number of axes to display (default: 10)
#'
#' @return A ggplot2 object
#' @export
plot_scree <- function(ord_result, n_axes = 10) {
  if (is.null(ord_result$variance)) {
    stop("Variance information not available for this ordination method")
  }
  
  variance <- ord_result$variance[1:min(n_axes, length(ord_result$variance))]
  
  scree_data <- data.frame(
    Axis = factor(paste0("Axis", 1:length(variance)), 
                 levels = paste0("Axis", 1:length(variance))),
    Variance = variance
  )
  
  p <- ggplot2::ggplot(scree_data, ggplot2::aes(x = Axis, y = Variance)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
    ggplot2::geom_line(ggplot2::aes(group = 1), color = "red", size = 1) +
    ggplot2::geom_point(color = "red", size = 3) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = paste(toupper(ord_result$method), "Scree Plot"),
      x = "Axis",
      y = "Variance Explained (%)"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  
  return(p)
}


#' Create Multiple Ordination Plots
#'
#' @description
#' Compare multiple ordination methods side by side
#'
#' @param data Microbiome data matrix
#' @param methods Vector of ordination methods to compare
#' @param metadata Sample metadata
#' @param color_by Column for coloring
#' @param distance Distance metric for distance-based methods
#' @param ncol Number of columns in the plot grid
#'
#' @return A combined plot
#' @export
plot_multiple_ordinations <- function(data,
                                     methods = c("pca", "pcoa", "nmds"),
                                     metadata = NULL,
                                     color_by = NULL,
                                     distance = "bray",
                                     ncol = 2) {
  
  if (!requireNamespace("gridExtra", quietly = TRUE)) {
    stop("Package 'gridExtra' is required for multiple plots")
  }
  
  # Run ordinations
  plots <- lapply(methods, function(method) {
    ord_result <- run_ordination(data, method = method, distance = distance)
    plot_ordination(ord_result, metadata = metadata, 
                   color_by = color_by, ellipse = TRUE)
  })
  
  # Combine plots
  combined <- gridExtra::grid.arrange(grobs = plots, ncol = ncol)
  
  return(combined)
}


#' Plot Ordination with Vectors
#'
#' @description
#' Plot ordination with environmental variable vectors (for constrained ordination)
#'
#' @param ord_result Result from constrained ordination (CCA, RDA, db-RDA)
#' @param metadata Sample metadata
#' @param color_by Column for coloring
#' @param arrow_scale Scaling factor for arrows (default: 1)
#'
#' @return A ggplot2 object
#' @export
plot_ordination_vectors <- function(ord_result,
                                   metadata = NULL,
                                   color_by = NULL,
                                   arrow_scale = 1) {
  
  if (!ord_result$method %in% c("cca", "rda", "dbrda")) {
    stop("This function is only for constrained ordination methods (CCA, RDA, db-RDA)")
  }
  
  # Get site scores
  p <- plot_ordination(ord_result, metadata = metadata, color_by = color_by)
  
  # Extract biplot scores for environmental variables
  if (ord_result$method == "cca") {
    biplot_scores <- vegan::scores(ord_result$result, display = "bp", choices = 1:2)
  } else if (ord_result$method %in% c("rda", "dbrda")) {
    biplot_scores <- vegan::scores(ord_result$result, display = "bp", choices = 1:2)
  }
  
  if (!is.null(biplot_scores)) {
    biplot_df <- as.data.frame(biplot_scores * arrow_scale)
    biplot_df$var <- rownames(biplot_df)
    
    # Add arrows
    p <- p + 
      ggplot2::geom_segment(
        data = biplot_df,
        ggplot2::aes(x = 0, y = 0, 
                    xend = .data[[colnames(biplot_df)[1]]], 
                    yend = .data[[colnames(biplot_df)[2]]]),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm")),
        color = "blue",
        size = 1
      ) +
      ggplot2::geom_text(
        data = biplot_df,
        ggplot2::aes(x = .data[[colnames(biplot_df)[1]]], 
                    y = .data[[colnames(biplot_df)[2]]], 
                    label = var),
        color = "blue",
        size = 4,
        fontface = "bold"
      )
  }
  
  return(p)
}


#' Save Ordination Plot
#'
#' @description
#' Save ordination plot to file
#'
#' @param plot ggplot2 object
#' @param filename Output filename
#' @param width Plot width in inches (default: 10)
#' @param height Plot height in inches (default: 7)
#' @param dpi Resolution (default: 300)
#'
#' @export
save_plot <- function(plot, filename, width = 10, height = 7, dpi = 300) {
  ggplot2::ggsave(filename, plot, width = width, height = height, dpi = dpi)
  message(paste("Plot saved to:", filename))
}
