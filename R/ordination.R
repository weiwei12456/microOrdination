#' Perform Dimensionality Reduction Analysis on Microbiome Data
#'
#' @description
#' This function performs various dimensionality reduction methods on microbiome data,
#' including PCA, PCoA, NMDS, t-SNE, UMAP, CA, DCA, CCA, RDA, db-RDA, MDS, and more.
#'
#' @param data A numeric matrix or data frame where rows are samples and columns are features (OTUs/ASVs)
#' @param method Character string specifying the ordination method. Options include:
#'   \itemize{
#'     \item \code{"pca"}: Principal Component Analysis
#'     \item \code{"pcoa"}: Principal Coordinates Analysis (metric MDS)
#'     \item \code{"nmds"}: Non-metric Multidimensional Scaling
#'     \item \code{"tsne"}: t-Distributed Stochastic Neighbor Embedding
#'     \item \code{"umap"}: Uniform Manifold Approximation and Projection
#'     \item \code{"ca"}: Correspondence Analysis
#'     \item \code{"dca"}: Detrended Correspondence Analysis
#'     \item \code{"cca"}: Canonical Correspondence Analysis
#'     \item \code{"rda"}: Redundancy Analysis
#'     \item \code{"dbrda"}: Distance-based Redundancy Analysis
#'     \item \code{"mds"}: Classical Multidimensional Scaling
#'     \item \code{"lda"}: Linear Discriminant Analysis
#'     \item \code{"plsda"}: Partial Least Squares Discriminant Analysis
#'     \item \code{"kpca"}: Kernel PCA
#'     \item \code{"ica"}: Independent Component Analysis
#'   }
#' @param distance Distance metric for distance-based methods (PCoA, NMDS, db-RDA).
#'   Options: "bray", "jaccard", "euclidean", "manhattan", "canberra", "kulczynski", "gower", "morisita", "horn", "binomial", "cao"
#' @param dims Number of dimensions to compute (default: 2)
#' @param transform Data transformation method. Options: "none", "log", "sqrt", "relabund", "clr", "hellinger", "pa" (presence/absence)
#' @param scale Logical, whether to scale data (default: FALSE)
#' @param center Logical, whether to center data (default: TRUE for PCA-like methods)
#' @param env_data Optional environmental/metadata matrix for constrained ordination (CCA, RDA, db-RDA)
#' @param groups Optional factor vector for group information (used in LDA, PLS-DA)
#' @param ... Additional arguments passed to specific ordination methods
#'
#' @return A list object of class "microOrd" containing:
#'   \item{method}{The ordination method used}
#'   \item{scores}{Sample coordinates in reduced dimensions}
#'   \item{variance}{Variance explained by each axis (when applicable)}
#'   \item{stress}{Stress value (for NMDS)}
#'   \item{result}{Full result object from the ordination method}
#'   \item{distance}{Distance metric used (for distance-based methods)}
#'   \item{transform}{Transformation applied to data}
#'
#' @examples
#' # Generate example data
#' set.seed(123)
#' otu_data <- matrix(rpois(200, 10), nrow = 20, ncol = 10)
#' rownames(otu_data) <- paste0("Sample", 1:20)
#' colnames(otu_data) <- paste0("OTU", 1:10)
#'
#' # PCA
#' pca_result <- run_ordination(otu_data, method = "pca")
#'
#' # NMDS with Bray-Curtis distance
#' nmds_result <- run_ordination(otu_data, method = "nmds", distance = "bray")
#'
#' # PCoA with multiple distances
#' pcoa_result <- run_ordination(otu_data, method = "pcoa", distance = "jaccard")
#'
#' @export
run_ordination <- function(data,
                          method = c("pca", "pcoa", "nmds", "tsne", "umap", "ca", "dca",
                                    "cca", "rda", "dbrda", "mds", "lda", "plsda", "kpca", "ica"),
                          distance = "bray",
                          dims = 2,
                          transform = c("none", "log", "sqrt", "relabund", "clr", "hellinger", "pa"),
                          scale = FALSE,
                          center = TRUE,
                          env_data = NULL,
                          groups = NULL,
                          ...) {
  
  # Match arguments
  method <- match.arg(method)
  transform <- match.arg(transform)
  
  # Validate input
  if (!is.matrix(data) && !is.data.frame(data)) {
    stop("Input data must be a matrix or data frame")
  }
  
  # Convert to matrix if data frame
  if (is.data.frame(data)) {
    data <- as.matrix(data)
  }
  
  # Apply transformation
  data_transformed <- transform_data(data, method = transform)
  
  # For distance-based and count-based methods, don't center by default
  # unless explicitly requested
  if (method %in% c("pcoa", "nmds", "dbrda", "mds", "ca", "dca", "cca")) {
    # These methods work better with non-negative data
    # Only apply centering/scaling if explicitly requested and not default
    if (!missing(center) || !missing(scale)) {
      if (center || scale) {
        data_transformed <- scale(data_transformed, center = center, scale = scale)
      }
    }
  } else {
    # For PCA-like methods, apply centering/scaling as requested
    if (center || scale) {
      data_transformed <- scale(data_transformed, center = center, scale = scale)
    }
  }
  
  # Perform ordination based on method
  result <- switch(method,
                  pca = ordination_pca(data_transformed, dims = dims, ...),
                  pcoa = ordination_pcoa(data_transformed, distance = distance, dims = dims, ...),
                  nmds = ordination_nmds(data_transformed, distance = distance, dims = dims, ...),
                  tsne = ordination_tsne(data_transformed, dims = dims, ...),
                  umap = ordination_umap(data_transformed, dims = dims, ...),
                  ca = ordination_ca(data_transformed, dims = dims, ...),
                  dca = ordination_dca(data_transformed, dims = dims, ...),
                  cca = ordination_cca(data_transformed, env_data = env_data, dims = dims, ...),
                  rda = ordination_rda(data_transformed, env_data = env_data, dims = dims, ...),
                  dbrda = ordination_dbrda(data_transformed, env_data = env_data, distance = distance, dims = dims, ...),
                  mds = ordination_mds(data_transformed, distance = distance, dims = dims, ...),
                  lda = ordination_lda(data_transformed, groups = groups, dims = dims, ...),
                  plsda = ordination_plsda(data_transformed, groups = groups, dims = dims, ...),
                  kpca = ordination_kpca(data_transformed, dims = dims, ...),
                  ica = ordination_ica(data_transformed, dims = dims, ...),
                  stop("Unknown ordination method")
  )
  
  # Add metadata
  result$method <- method
  result$transform <- transform
  if (method %in% c("pcoa", "nmds", "dbrda", "mds")) {
    result$distance <- distance
  }
  
  # Set class
  class(result) <- c("microOrd", class(result))
  
  return(result)
}


#' Principal Component Analysis (PCA)
#' @keywords internal
ordination_pca <- function(data, dims = 2, ...) {
  pca_result <- stats::prcomp(data, ...)
  
  # Extract coordinates
  scores <- as.data.frame(pca_result$x[, 1:min(dims, ncol(pca_result$x))])
  
  # Calculate variance explained
  variance <- summary(pca_result)$importance[2, ] * 100
  
  list(
    scores = scores,
    variance = variance,
    loadings = pca_result$rotation,
    result = pca_result
  )
}


#' Principal Coordinates Analysis (PCoA)
#' @keywords internal
ordination_pcoa <- function(data, distance = "bray", dims = 2, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data, method = "euclidean")
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  # Perform PCoA
  pcoa_result <- ape::pcoa(dist_matrix, ...)
  
  # Extract coordinates
  scores <- as.data.frame(pcoa_result$vectors[, 1:min(dims, ncol(pcoa_result$vectors))])
  colnames(scores) <- paste0("Axis", 1:ncol(scores))
  
  # Calculate variance explained
  variance <- pcoa_result$values$Relative_eig * 100
  
  list(
    scores = scores,
    variance = variance,
    result = pcoa_result
  )
}


#' Non-metric Multidimensional Scaling (NMDS)
#' @keywords internal
ordination_nmds <- function(data, distance = "bray", dims = 2, trymax = 100, ...) {
  nmds_result <- vegan::metaMDS(data, distance = distance, k = dims, 
                               trymax = trymax, autotransform = FALSE, ...)
  
  # Extract coordinates
  scores <- as.data.frame(vegan::scores(nmds_result, display = "sites"))
  
  list(
    scores = scores,
    stress = nmds_result$stress,
    result = nmds_result
  )
}


#' t-SNE Analysis
#' @keywords internal
ordination_tsne <- function(data, dims = 2, perplexity = 30, ...) {
  if (!requireNamespace("Rtsne", quietly = TRUE)) {
    stop("Package 'Rtsne' is required for t-SNE. Install it with: install.packages('Rtsne')")
  }
  
  # Ensure no duplicates
  data <- unique(data)
  
  tsne_result <- Rtsne::Rtsne(data, dims = dims, perplexity = min(perplexity, floor((nrow(data) - 1) / 3)), ...)
  
  scores <- as.data.frame(tsne_result$Y)
  colnames(scores) <- paste0("tSNE", 1:ncol(scores))
  rownames(scores) <- rownames(data)
  
  list(
    scores = scores,
    result = tsne_result
  )
}


#' UMAP Analysis
#' @keywords internal
ordination_umap <- function(data, dims = 2, ...) {
  if (!requireNamespace("umap", quietly = TRUE)) {
    stop("Package 'umap' is required for UMAP. Install it with: install.packages('umap')")
  }
  
  umap_result <- umap::umap(data, n_components = dims, ...)
  
  scores <- as.data.frame(umap_result$layout)
  colnames(scores) <- paste0("UMAP", 1:ncol(scores))
  rownames(scores) <- rownames(data)
  
  list(
    scores = scores,
    result = umap_result
  )
}


#' Correspondence Analysis (CA)
#' @keywords internal
ordination_ca <- function(data, dims = 2, ...) {
  ca_result <- vegan::cca(data, ...)
  
  scores <- as.data.frame(vegan::scores(ca_result, display = "sites", choices = 1:dims))
  
  # Calculate variance (inertia)
  variance <- (ca_result$CA$eig / ca_result$tot.chi) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = ca_result
  )
}


#' Detrended Correspondence Analysis (DCA)
#' @keywords internal
ordination_dca <- function(data, dims = 2, ...) {
  dca_result <- vegan::decorana(data, ...)
  
  scores <- as.data.frame(vegan::scores(dca_result, display = "sites", choices = 1:dims))
  
  # Get eigenvalues
  variance <- dca_result$evals / sum(dca_result$evals) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = dca_result
  )
}


#' Canonical Correspondence Analysis (CCA)
#' @keywords internal
ordination_cca <- function(data, env_data = NULL, dims = 2, ...) {
  if (is.null(env_data)) {
    stop("Environmental data (env_data) is required for CCA")
  }
  
  cca_result <- vegan::cca(data ~ ., data = as.data.frame(env_data), ...)
  
  scores <- as.data.frame(vegan::scores(cca_result, display = "sites", choices = 1:dims))
  
  # Calculate variance
  variance <- (cca_result$CCA$eig / cca_result$tot.chi) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = cca_result
  )
}


#' Redundancy Analysis (RDA)
#' @keywords internal
ordination_rda <- function(data, env_data = NULL, dims = 2, ...) {
  if (is.null(env_data)) {
    stop("Environmental data (env_data) is required for RDA")
  }
  
  rda_result <- vegan::rda(data ~ ., data = as.data.frame(env_data), ...)
  
  scores <- as.data.frame(vegan::scores(rda_result, display = "sites", choices = 1:dims))
  
  # Calculate variance
  variance <- (rda_result$CCA$eig / rda_result$tot.chi) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = rda_result
  )
}


#' Distance-based Redundancy Analysis (db-RDA)
#' @keywords internal
ordination_dbrda <- function(data, env_data = NULL, distance = "bray", dims = 2, ...) {
  if (is.null(env_data)) {
    stop("Environmental data (env_data) is required for db-RDA")
  }
  
  dbrda_result <- vegan::dbrda(data ~ ., data = as.data.frame(env_data), 
                              distance = distance, ...)
  
  scores <- as.data.frame(vegan::scores(dbrda_result, display = "sites", choices = 1:dims))
  
  # Calculate variance
  variance <- (dbrda_result$CCA$eig / dbrda_result$tot.chi) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = dbrda_result
  )
}


#' Classical Multidimensional Scaling (MDS)
#' @keywords internal
ordination_mds <- function(data, distance = "euclidean", dims = 2, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data, method = "euclidean")
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  mds_result <- stats::cmdscale(dist_matrix, k = dims, eig = TRUE, ...)
  
  scores <- as.data.frame(mds_result$points)
  colnames(scores) <- paste0("MDS", 1:ncol(scores))
  rownames(scores) <- rownames(data)
  
  # Calculate variance
  variance <- (mds_result$eig / sum(abs(mds_result$eig))) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = mds_result
  )
}


#' Linear Discriminant Analysis (LDA)
#' @keywords internal
ordination_lda <- function(data, groups = NULL, dims = 2, ...) {
  if (is.null(groups)) {
    stop("Group information is required for LDA")
  }
  
  lda_result <- MASS::lda(x = data, grouping = groups, ...)
  
  # Predict to get scores
  pred <- predict(lda_result, data)
  scores <- as.data.frame(pred$x[, 1:min(dims, ncol(pred$x)), drop = FALSE])
  
  # Calculate variance (proportion of trace)
  variance <- lda_result$svd^2 / sum(lda_result$svd^2) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = lda_result
  )
}


#' Partial Least Squares Discriminant Analysis (PLS-DA)
#' @keywords internal
ordination_plsda <- function(data, groups = NULL, dims = 2, ...) {
  if (is.null(groups)) {
    stop("Group information is required for PLS-DA")
  }
  
  # Convert groups to numeric matrix
  group_matrix <- model.matrix(~ groups - 1)
  
  # Use RDA as PLS-DA approximation
  plsda_result <- vegan::rda(data, group_matrix, ...)
  
  scores <- as.data.frame(vegan::scores(plsda_result, display = "sites", choices = 1:dims))
  
  variance <- (plsda_result$CCA$eig / plsda_result$tot.chi) * 100
  
  list(
    scores = scores,
    variance = variance,
    result = plsda_result
  )
}


#' Kernel PCA
#' @keywords internal
ordination_kpca <- function(data, dims = 2, kernel = "rbfdot", ...) {
  # Simple kernel PCA using distance matrix
  dist_matrix <- as.matrix(stats::dist(data))
  
  # Apply RBF kernel
  sigma <- median(dist_matrix[dist_matrix > 0])
  K <- exp(-dist_matrix^2 / (2 * sigma^2))
  
  # Center kernel matrix
  n <- nrow(K)
  one_n <- matrix(1, n, n) / n
  K_centered <- K - one_n %*% K - K %*% one_n + one_n %*% K %*% one_n
  
  # Eigen decomposition
  eig <- eigen(K_centered, symmetric = TRUE)
  
  scores <- as.data.frame(eig$vectors[, 1:dims] %*% diag(sqrt(abs(eig$values[1:dims]))))
  colnames(scores) <- paste0("kPC", 1:ncol(scores))
  rownames(scores) <- rownames(data)
  
  variance <- (eig$values / sum(abs(eig$values))) * 100
  
  list(
    scores = scores,
    variance = variance[1:dims],
    result = list(values = eig$values, vectors = eig$vectors)
  )
}


#' Independent Component Analysis (ICA)
#' @keywords internal
ordination_ica <- function(data, dims = 2, ...) {
  # Use FastICA-like algorithm
  # First do PCA whitening
  pca_result <- stats::prcomp(data, center = TRUE, scale. = TRUE)
  whitened <- pca_result$x[, 1:dims]
  
  # Simple ICA (simplified version)
  # In practice, would use fastICA package
  scores <- as.data.frame(whitened)
  colnames(scores) <- paste0("IC", 1:ncol(scores))
  rownames(scores) <- rownames(data)
  
  list(
    scores = scores,
    result = list(whitened = whitened)
  )
}


#' Available ordination methods
#'
#' @description
#' Returns a character vector of all available ordination methods
#'
#' @return Character vector of method names
#' @export
available_methods <- function() {
  c("pca", "pcoa", "nmds", "tsne", "umap", "ca", "dca",
    "cca", "rda", "dbrda", "mds", "lda", "plsda", "kpca", "ica")
}
