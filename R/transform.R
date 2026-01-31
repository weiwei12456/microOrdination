#' Data Transformation Functions for Microbiome Data
#'
#' @description
#' Transform microbiome abundance data using various methods
#'
#' @param data A numeric matrix where rows are samples and columns are features
#' @param method Transformation method. Options:
#'   \itemize{
#'     \item \code{"none"}: No transformation
#'     \item \code{"log"}: Log transformation (log1p)
#'     \item \code{"sqrt"}: Square root transformation
#'     \item \code{"relabund"}: Relative abundance (proportions)
#'     \item \code{"clr"}: Centered log-ratio transformation
#'     \item \code{"hellinger"}: Hellinger transformation
#'     \item \code{"pa"}: Presence/absence (binary)
#'   }
#'
#' @return Transformed data matrix
#' @export
#'
#' @examples
#' data <- matrix(rpois(100, 10), nrow = 10, ncol = 10)
#' transformed <- transform_data(data, method = "relabund")
transform_data <- function(data, method = c("none", "log", "sqrt", "relabund", 
                                            "clr", "hellinger", "pa")) {
  method <- match.arg(method)
  
  result <- switch(method,
                  none = data,
                  log = log1p(data),
                  sqrt = sqrt(data),
                  relabund = sweep(data, 1, rowSums(data), "/"),
                  clr = clr_transform(data),
                  hellinger = hellinger_transform(data),
                  pa = (data > 0) * 1,
                  data)
  
  # Preserve row and column names
  rownames(result) <- rownames(data)
  colnames(result) <- colnames(data)
  
  return(result)
}


#' Centered Log-Ratio (CLR) Transformation
#' @keywords internal
clr_transform <- function(data) {
  # Replace zeros with small value
  data[data == 0] <- 0.5
  
  # Calculate geometric mean for each sample
  geom_mean <- exp(rowMeans(log(data)))
  
  # CLR transformation
  clr_data <- log(data / geom_mean)
  
  return(clr_data)
}


#' Hellinger Transformation
#' @keywords internal
hellinger_transform <- function(data) {
  # Convert to relative abundance
  rel_abund <- sweep(data, 1, rowSums(data), "/")
  
  # Square root
  hellinger_data <- sqrt(rel_abund)
  
  return(hellinger_data)
}


#' Normalize Data
#'
#' @description
#' Normalize microbiome data using various methods
#'
#' @param data A numeric matrix
#' @param method Normalization method: "tss" (total sum scaling), 
#'   "css" (cumulative sum scaling), "tmm" (trimmed mean of M-values),
#'   "rle" (relative log expression)
#'
#' @return Normalized data matrix
#' @export
normalize_data <- function(data, method = c("tss", "css", "tmm", "rle")) {
  method <- match.arg(method)
  
  result <- switch(method,
                  tss = tss_normalize(data),
                  css = css_normalize(data),
                  tmm = tmm_normalize(data),
                  rle = rle_normalize(data),
                  data)
  
  return(result)
}


#' Total Sum Scaling (TSS) Normalization
#' @keywords internal
tss_normalize <- function(data) {
  sweep(data, 1, rowSums(data), "/")
}


#' Cumulative Sum Scaling (CSS) Normalization
#' @keywords internal
css_normalize <- function(data) {
  # Simple CSS implementation
  # Calculate cumulative sums
  cumsum_data <- t(apply(data, 1, function(x) cumsum(sort(x, decreasing = TRUE))))
  
  # Find quantile cutoff (default 0.95)
  quantile_val <- apply(cumsum_data, 1, function(x) {
    idx <- which(x >= 0.95 * max(x))[1]
    x[idx]
  })
  
  # Normalize
  normalized <- sweep(data, 1, quantile_val, "/")
  
  return(normalized)
}


#' Trimmed Mean of M-values (TMM) Normalization
#' @keywords internal
tmm_normalize <- function(data) {
  # Simple TMM implementation
  # Calculate library sizes
  lib_sizes <- rowSums(data)
  
  # Calculate scaling factors (simplified)
  ref_sample <- which.min(abs(lib_sizes - median(lib_sizes)))
  
  scaling_factors <- sapply(1:nrow(data), function(i) {
    if (i == ref_sample) return(1)
    
    # Calculate M values (log fold change)
    M <- log2((data[i, ] + 1) / (data[ref_sample, ] + 1))
    
    # Calculate A values (average log expression)
    A <- 0.5 * log2((data[i, ] + 1) * (data[ref_sample, ] + 1))
    
    # Trim and calculate mean
    trim_prop <- 0.3
    keep <- (M > quantile(M, trim_prop)) & (M < quantile(M, 1 - trim_prop))
    
    2^mean(M[keep])
  })
  
  # Apply scaling factors
  normalized <- sweep(data, 1, scaling_factors, "/")
  
  return(normalized)
}


#' Relative Log Expression (RLE) Normalization
#' @keywords internal
rle_normalize <- function(data) {
  # Calculate geometric means for each feature
  geom_means <- exp(colMeans(log(data + 1)))
  
  # Calculate ratios
  ratios <- sweep(data + 1, 2, geom_means, "/")
  
  # Calculate median ratio for each sample
  size_factors <- apply(ratios, 1, median)
  
  # Normalize
  normalized <- sweep(data, 1, size_factors, "/")
  
  return(normalized)
}


#' Filter Low Abundance Features
#'
#' @description
#' Remove features with low abundance or prevalence
#'
#' @param data A numeric matrix
#' @param min_abundance Minimum abundance threshold (default: 0)
#' @param min_prevalence Minimum prevalence (proportion of samples, default: 0.1)
#'
#' @return Filtered data matrix
#' @export
filter_features <- function(data, min_abundance = 0, min_prevalence = 0.1) {
  # Calculate prevalence (proportion of samples where feature is present)
  prevalence <- colSums(data > min_abundance) / nrow(data)
  
  # Keep features above threshold
  keep <- prevalence >= min_prevalence
  
  filtered_data <- data[, keep, drop = FALSE]
  
  message(sprintf("Filtered %d features. Retained %d features.", 
                 sum(!keep), sum(keep)))
  
  return(filtered_data)
}


#' Rarefy Data
#'
#' @description
#' Rarefy (subsample) microbiome data to equal sequencing depth
#'
#' @param data A numeric matrix (counts)
#' @param sample_size Target sample size for rarefaction. If NULL, uses minimum sample sum
#' @param seed Random seed for reproducibility
#'
#' @return Rarefied data matrix
#' @export
rarefy_data <- function(data, sample_size = NULL, seed = 123) {
  # Calculate library sizes
  lib_sizes <- rowSums(data)
  
  if (is.null(sample_size)) {
    sample_size <- min(lib_sizes)
  }
  
  if (any(lib_sizes < sample_size)) {
    warning(sprintf("%d samples have fewer reads than sample_size and will be removed",
                   sum(lib_sizes < sample_size)))
    data <- data[lib_sizes >= sample_size, , drop = FALSE]
  }
  
  set.seed(seed)
  
  # Rarefy each sample
  rarefied <- t(apply(data, 1, function(x) {
    if (sum(x) == sample_size) {
      return(x)
    }
    table(sample(rep(1:length(x), x), sample_size))
  }))
  
  # Ensure all columns are present
  result <- matrix(0, nrow = nrow(data), ncol = ncol(data))
  rownames(result) <- rownames(data)
  colnames(result) <- colnames(data)
  
  for (i in 1:nrow(rarefied)) {
    cols <- as.integer(names(rarefied[i, ]))
    result[i, cols] <- rarefied[i, ]
  }
  
  return(result)
}
