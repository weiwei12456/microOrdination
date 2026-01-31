#' Statistical Tests for Microbiome Community Differences
#'
#' @description
#' Perform statistical tests to assess differences between groups
#'
#' @param data Microbiome data matrix
#' @param groups Factor or character vector indicating group membership
#' @param method Test method: "permanova", "anosim", "mrpp", "betadisper", "mantel"
#' @param distance Distance metric (default: "bray")
#' @param permutations Number of permutations (default: 999)
#' @param ... Additional arguments passed to the test function
#'
#' @return Test result object
#' @export
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rpois(200, 10), nrow = 20, ncol = 10)
#' groups <- rep(c("A", "B"), each = 10)
#' result <- test_community_differences(data, groups, method = "permanova")
test_community_differences <- function(data,
                                      groups,
                                      method = c("permanova", "anosim", "mrpp", 
                                               "betadisper", "mantel"),
                                      distance = "bray",
                                      permutations = 999,
                                      ...) {
  
  method <- match.arg(method)
  
  result <- switch(method,
                  permanova = test_permanova(data, groups, distance, permutations, ...),
                  anosim = test_anosim(data, groups, distance, permutations, ...),
                  mrpp = test_mrpp(data, groups, distance, permutations, ...),
                  betadisper = test_betadisper(data, groups, distance, ...),
                  mantel = test_mantel(data, groups, distance, permutations, ...),
                  stop("Unknown test method"))
  
  return(result)
}


#' PERMANOVA Test
#' @keywords internal
test_permanova <- function(data, groups, distance, permutations, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data)
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  # Create metadata data frame
  metadata <- data.frame(Group = groups)
  
  # Run PERMANOVA
  result <- vegan::adonis2(dist_matrix ~ Group, data = metadata, 
                          permutations = permutations, ...)
  
  # Extract key statistics
  output <- list(
    method = "PERMANOVA",
    statistic = result$F[1],
    p_value = result$`Pr(>F)`[1],
    R2 = result$R2[1],
    distance = distance,
    permutations = permutations,
    full_result = result
  )
  
  class(output) <- c("microStat", class(output))
  return(output)
}


#' ANOSIM Test
#' @keywords internal
test_anosim <- function(data, groups, distance, permutations, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data)
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  # Run ANOSIM
  result <- vegan::anosim(dist_matrix, groups, permutations = permutations, ...)
  
  output <- list(
    method = "ANOSIM",
    statistic = result$statistic,
    p_value = result$signif,
    distance = distance,
    permutations = permutations,
    full_result = result
  )
  
  class(output) <- c("microStat", class(output))
  return(output)
}


#' MRPP Test (Multi-Response Permutation Procedure)
#' @keywords internal
test_mrpp <- function(data, groups, distance, permutations, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data)
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  # Run MRPP
  result <- vegan::mrpp(dist_matrix, groups, permutations = permutations, ...)
  
  output <- list(
    method = "MRPP",
    statistic = result$delta,
    p_value = result$Pvalue,
    A = result$A,
    distance = distance,
    permutations = permutations,
    full_result = result
  )
  
  class(output) <- c("microStat", class(output))
  return(output)
}


#' Beta Dispersion Test
#' @keywords internal
test_betadisper <- function(data, groups, distance, ...) {
  # Calculate distance matrix
  if (distance == "euclidean") {
    dist_matrix <- stats::dist(data)
  } else {
    dist_matrix <- vegan::vegdist(data, method = distance)
  }
  
  # Run betadisper
  bd <- vegan::betadisper(dist_matrix, groups, ...)
  
  # Perform permutation test
  result <- vegan::permutest(bd, permutations = 999)
  
  output <- list(
    method = "Beta Dispersion",
    statistic = result$statistic,
    p_value = result$tab$`Pr(>F)`[1],
    distance = distance,
    dispersions = bd$group.distances,
    full_result = list(betadisper = bd, permutest = result)
  )
  
  class(output) <- c("microStat", class(output))
  return(output)
}


#' Mantel Test
#' @keywords internal
test_mantel <- function(data, env_data, distance, permutations, ...) {
  if (is.null(env_data)) {
    stop("Environmental data required for Mantel test")
  }
  
  # Calculate distance matrices
  if (distance == "euclidean") {
    dist_matrix1 <- stats::dist(data)
    dist_matrix2 <- stats::dist(env_data)
  } else {
    dist_matrix1 <- vegan::vegdist(data, method = distance)
    dist_matrix2 <- vegan::vegdist(env_data, method = distance)
  }
  
  # Run Mantel test
  result <- vegan::mantel(dist_matrix1, dist_matrix2, 
                         permutations = permutations, ...)
  
  output <- list(
    method = "Mantel Test",
    statistic = result$statistic,
    p_value = result$signif,
    distance = distance,
    permutations = permutations,
    full_result = result
  )
  
  class(output) <- c("microStat", class(output))
  return(output)
}


#' Print Method for microStat Objects
#' @export
print.microStat <- function(x, ...) {
  cat("\n", x$method, "\n")
  cat(rep("=", nchar(x$method) + 2), "\n", sep = "")
  
  if (!is.null(x$distance)) {
    cat("Distance metric:", x$distance, "\n")
  }
  
  if (!is.null(x$permutations)) {
    cat("Permutations:", x$permutations, "\n")
  }
  
  cat("\nTest statistic:", round(x$statistic, 4), "\n")
  cat("P-value:", format.pval(x$p_value, digits = 4), "\n")
  
  if (!is.null(x$R2)) {
    cat("R-squared:", round(x$R2, 4), "\n")
  }
  
  if (!is.null(x$A)) {
    cat("A statistic:", round(x$A, 4), "\n")
  }
  
  cat("\n")
  invisible(x)
}


#' Pairwise Comparisons Between Groups
#'
#' @description
#' Perform pairwise statistical comparisons between groups
#'
#' @param data Microbiome data matrix
#' @param groups Factor or character vector indicating group membership
#' @param method Test method (default: "permanova")
#' @param distance Distance metric (default: "bray")
#' @param p_adjust_method P-value adjustment method (default: "fdr")
#'
#' @return Data frame with pairwise comparison results
#' @export
pairwise_tests <- function(data,
                          groups,
                          method = "permanova",
                          distance = "bray",
                          p_adjust_method = "fdr") {
  
  # Get unique groups
  unique_groups <- unique(groups)
  n_groups <- length(unique_groups)
  
  if (n_groups < 2) {
    stop("Need at least 2 groups for pairwise comparison")
  }
  
  # Generate all pairwise combinations
  pairs <- combn(unique_groups, 2, simplify = FALSE)
  
  # Perform tests
  results <- lapply(pairs, function(pair) {
    # Subset data
    idx <- groups %in% pair
    subset_data <- data[idx, , drop = FALSE]
    subset_groups <- groups[idx]
    
    # Perform test
    test_result <- test_community_differences(
      subset_data, subset_groups, 
      method = method, 
      distance = distance
    )
    
    data.frame(
      Group1 = pair[1],
      Group2 = pair[2],
      Statistic = test_result$statistic,
      P_value = test_result$p_value
    )
  })
  
  # Combine results
  result_df <- do.call(rbind, results)
  
  # Adjust p-values
  result_df$P_adjusted <- stats::p.adjust(result_df$P_value, method = p_adjust_method)
  
  return(result_df)
}


#' Calculate Alpha Diversity Indices
#'
#' @description
#' Calculate various alpha diversity metrics
#'
#' @param data Microbiome data matrix (rows = samples, columns = features)
#' @param indices Vector of diversity indices to calculate.
#'   Options: "shannon", "simpson", "invsimpson", "chao1", "ace", "richness"
#'
#' @return Data frame with diversity indices
#' @export
calculate_alpha_diversity <- function(data, 
                                     indices = c("shannon", "simpson", "richness")) {
  
  results <- data.frame(Sample = rownames(data))
  
  for (index in indices) {
    if (index == "shannon") {
      results$Shannon <- vegan::diversity(data, index = "shannon")
    } else if (index == "simpson") {
      results$Simpson <- vegan::diversity(data, index = "simpson")
    } else if (index == "invsimpson") {
      results$InvSimpson <- vegan::diversity(data, index = "invsimpson")
    } else if (index == "richness") {
      results$Richness <- rowSums(data > 0)
    } else if (index == "chao1") {
      results$Chao1 <- apply(data, 1, function(x) {
        vegan::estimateR(x)["S.chao1"]
      })
    } else if (index == "ace") {
      results$ACE <- apply(data, 1, function(x) {
        vegan::estimateR(x)["S.ACE"]
      })
    }
  }
  
  return(results)
}


#' Test Alpha Diversity Differences
#'
#' @description
#' Test for significant differences in alpha diversity between groups
#'
#' @param diversity_df Data frame from calculate_alpha_diversity()
#' @param groups Factor or character vector indicating group membership
#' @param method Test method: "kruskal" (Kruskal-Wallis), "anova", "wilcox" (Wilcoxon)
#'
#' @return List of test results for each diversity index
#' @export
test_alpha_diversity <- function(diversity_df,
                                groups,
                                method = c("kruskal", "anova", "wilcox")) {
  
  method <- match.arg(method)
  
  # Get diversity columns (exclude Sample column)
  diversity_cols <- setdiff(names(diversity_df), "Sample")
  
  results <- lapply(diversity_cols, function(col) {
    values <- diversity_df[[col]]
    
    if (method == "kruskal") {
      test_result <- stats::kruskal.test(values ~ groups)
      data.frame(
        Index = col,
        Method = "Kruskal-Wallis",
        Statistic = test_result$statistic,
        P_value = test_result$p.value
      )
    } else if (method == "anova") {
      test_result <- stats::aov(values ~ groups)
      summary_result <- summary(test_result)
      data.frame(
        Index = col,
        Method = "ANOVA",
        Statistic = summary_result[[1]]$`F value`[1],
        P_value = summary_result[[1]]$`Pr(>F)`[1]
      )
    } else if (method == "wilcox") {
      if (length(unique(groups)) != 2) {
        stop("Wilcoxon test requires exactly 2 groups")
      }
      test_result <- stats::wilcox.test(values ~ groups)
      data.frame(
        Index = col,
        Method = "Wilcoxon",
        Statistic = test_result$statistic,
        P_value = test_result$p.value
      )
    }
  })
  
  result_df <- do.call(rbind, results)
  return(result_df)
}


#' Indicator Species Analysis
#'
#' @description
#' Identify indicator species for each group using indicator value method
#'
#' @param data Microbiome data matrix
#' @param groups Factor or character vector indicating group membership
#' @param p_threshold P-value threshold for significance (default: 0.05)
#'
#' @return Data frame with indicator species results
#' @export
indicator_species <- function(data, groups, p_threshold = 0.05) {
  # Simple indicator value analysis
  # Calculate mean abundance per group
  unique_groups <- unique(groups)
  n_groups <- length(unique_groups)
  
  if (n_groups < 2) {
    stop("Need at least 2 groups for indicator species analysis")
  }
  
  # Calculate indicator values for each feature
  indicator_results <- lapply(1:ncol(data), function(i) {
    feature <- data[, i]
    
    # Calculate mean abundance and frequency in each group
    group_stats <- sapply(unique_groups, function(g) {
      idx <- groups == g
      mean_abund <- mean(feature[idx])
      freq <- sum(feature[idx] > 0) / sum(idx)
      c(mean_abund = mean_abund, freq = freq)
    })
    
    # Find best indicator group (highest mean * frequency)
    indicator_values <- group_stats[1, ] * group_stats[2, ]
    best_group_idx <- which.max(indicator_values)
    best_group <- unique_groups[best_group_idx]
    best_value <- indicator_values[best_group_idx]
    
    # Simple permutation test (100 permutations)
    set.seed(123)
    perm_values <- replicate(100, {
      perm_groups <- sample(groups)
      perm_stats <- sapply(unique_groups, function(g) {
        idx <- perm_groups == g
        mean_abund <- mean(feature[idx])
        freq <- sum(feature[idx] > 0) / sum(idx)
        mean_abund * freq
      })
      max(perm_stats)
    })
    
    p_value <- sum(perm_values >= best_value) / 100
    
    data.frame(
      Feature = colnames(data)[i],
      Group = as.character(best_group),
      Stat = best_value,
      P_value = p_value,
      stringsAsFactors = FALSE
    )
  })
  
  result <- do.call(rbind, indicator_results)
  
  # Filter by p-value
  sig_result <- result[result$P_value < p_threshold, ]
  
  if (nrow(sig_result) == 0) {
    message("No significant indicator species found at p < ", p_threshold)
    return(NULL)
  }
  
  sig_result <- sig_result[order(sig_result$P_value), ]
  rownames(sig_result) <- NULL
  
  return(sig_result)
}
