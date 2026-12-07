# ============================================================
# POWERSCAN B7
# THE TIRAMISU HYPOTHESIS
#
# Multi-term fingerprint distinguishability
# Compare 1, 3, 5 and 7 terms
# ============================================================

B7_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

n <- 20000

powers <- seq(-10, 10, by = 1)

term_counts <- c(1, 3, 5, 7)

q <- length(powers)

svd_tolerance <- 1e-10

# Include neighbouring powers beyond scan boundaries.
# Central scan remains -10 to 10.

extended_powers <- seq(
  min(powers)-3,
  max(powers)+3,
  by = 1
)

# Deterministic predictor quantiles

u <- (seq_len(n)-0.5)/n


# ============================================================
# 2. EXACT GENERATING LIBRARY
# ============================================================

templates <- rbind(
  
  data.frame(
    family = "Power",
    parameter = c(-3, -2, -1, 1, 2, 3),
    phase = 0
  ),
  
  data.frame(
    family = "Exponential",
    parameter = c(-1, -0.5, 0.5, 1),
    phase = 0
  ),
  
  data.frame(
    family = "Logarithmic",
    parameter = c(0, 1, 2),
    phase = 0
  ),
  
  data.frame(
    family = "Sinusoidal",
    expand.grid(
      parameter = c(1, 2, 3),
      phase = c(0, pi/2)
    )
  )
)

templates$id <- seq_len(nrow(templates))

m <- nrow(templates)

templates$label <- vapply(
  
  seq_len(m),
  
  function(i) {
    
    s <- templates[i, ]
    
    switch(
      
      s$family,
      
      Power = sprintf(
        "x^(%g)", s$parameter
      ),
      
      Exponential = sprintf(
        "exp(%g*x)", s$parameter
      ),
      
      Logarithmic = sprintf(
        "log(x+%g)", s$parameter
      ),
      
      Sinusoidal = sprintf(
        "sin(%g*x+%.3f)",
        s$parameter,
        s$phase
      )
    )
  },
  
  character(1)
)

print(templates)


evaluate_function <- function(x, id) {
  
  s <- templates[id, ]
  
  a <- s$parameter
  
  switch(
    
    s$family,
    
    Power = x^a,
    
    Exponential = exp(a*x),
    
    Logarithmic = log(x+a),
    
    Sinusoidal = sin(a*x+s$phase)
  )
}


power_transform <- function(x, p) {
  
  if (p == 0) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}


# ============================================================
# 3. PREDICTOR DISTRIBUTIONS
#
# Identical to B6.
# ============================================================

truncated_normal <- function(u, mu, sigma) {
  
  lower <- pnorm(0, mu, sigma)
  
  upper <- pnorm(1, mu, sigma)
  
  qnorm(
    lower+u*(upper-lower),
    mu,
    sigma
  )
}


truncated_exponential <- function(u, rate) {
  
  -log1p(
    -u*(1-exp(-rate))
  )/rate
}


distribution_library <- list(
  
  Uniform = u,
  
  Beta_1 = qbeta(u, 2, 2),
  
  Beta_2 = qbeta(u, 3.5, 1.5),
  
  Beta_3 = qbeta(u, 5, 1),
  
  Normal_1 = truncated_normal(
    u, 0.4, 0.12
  ),
  
  Normal_2 = truncated_normal(
    u, 0.5, 0.17
  ),
  
  Normal_3 = truncated_normal(
    u, 0.6, 0.22
  ),
  
  Exponential_1 = truncated_exponential(
    u, 1.5
  ),
  
  Exponential_2 = truncated_exponential(
    u, 2.75
  ),
  
  Exponential_3 = truncated_exponential(
    u, 4
  )
)

distribution_groups <- c(
  
  Uniform = "Uniform",
  
  Beta_1 = "Beta",
  Beta_2 = "Beta",
  Beta_3 = "Beta",
  
  Normal_1 = "Truncated_Normal",
  Normal_2 = "Truncated_Normal",
  Normal_3 = "Truncated_Normal",
  
  Exponential_1 = "Truncated_Exponential",
  Exponential_2 = "Truncated_Exponential",
  Exponential_3 = "Truncated_Exponential"
)

distribution_library <- lapply(
  
  distribution_library,
  
  function(z) 0.5+5.5*z
)

environment_names <- names(distribution_library)


# ============================================================
# 4. NORMALISATION
# ============================================================

normalise_columns <- function(M) {
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  spread <- sqrt(colSums(M^2))
  
  stopifnot(all(spread > 1e-12))
  
  sweep(M, 2, spread, "/")
}


normalise_profiles <- function(P) {
  
  maxima <- apply(P, 1, max)
  
  maxima[maxima <= 1e-12] <- 1
  
  sweep(P, 1, maxima, "/")
}


# ============================================================
# 5. MULTI-TERM POWERSCAN
#
# For each central power p:
#
#   1 term:  p
#   3 terms: p-1,...,p+1
#   5 terms: p-2,...,p+2
#   7 terms: p-3,...,p+3
#
# SVD provides a stable orthonormal basis.
#
# All 19 responses are evaluated simultaneously.
# ============================================================

extract_multiterm <- function(x) {
  
  # All necessary power transformations
  
  Z <- vapply(
    
    extended_powers,
    
    function(p) power_transform(x, p),
    
    numeric(length(x))
  )
  
  Z <- normalise_columns(Z)
  
  
  # All exact generating functions
  
  F <- vapply(
    
    templates$id,
    
    function(id) evaluate_function(x, id),
    
    numeric(length(x))
  )
  
  F <- normalise_columns(F)
  
  function_similarity <- abs(
    crossprod(F)
  )
  
  output <- list()
  
  
  for (terms in term_counts) {
    
    half_width <- (terms-1)/2
    
    P <- matrix(
      0, m, q
    )
    
    effective_rank <- numeric(q)
    
    condition_number <- numeric(q)
    
    
    for (j in seq_along(powers)) {
      
      p <- powers[j]
      
      local_powers <- seq(
        
        p-half_width,
        
        p+half_width,
        
        by = 1
      )
      
      indices <- match(
        local_powers,
        extended_powers
      )
      
      B <- Z[, indices, drop = FALSE]
      
      
      # ------------------------------------------------------
      # Stable projection using SVD
      # ------------------------------------------------------
      
      decomposition <- svd(
        
        B,
        
        nu = ncol(B),
        
        nv = 0
      )
      
      keep <- decomposition$d >
        
        svd_tolerance*max(decomposition$d)
      
      U <- decomposition$u[
        , keep, drop = FALSE
      ]
      
      effective_rank[j] <- sum(keep)
      
      condition_number[j] <-
        
        max(decomposition$d) /
        min(decomposition$d)
      
      
      # ------------------------------------------------------
      # Exact explained variance in orthonormal basis
      #
      # F columns have unit total sum of squares.
      #
      # R2 = ||U'F||^2
      # ------------------------------------------------------
      
      projected <- crossprod(U, F)
      
      P[, j] <- colSums(
        projected^2
      )
    }
    
    
    P <- pmin(
      pmax(P, 0),
      1
    )
    
    rownames(P) <- templates$label
    
    colnames(P) <- powers
    
    
    output[[as.character(terms)]] <- list(
      
      Raw = P,
      
      Shape = normalise_profiles(P),
      
      effective_rank = effective_rank,
      
      condition_number = condition_number,
      
      maximum_R2 = apply(P, 1, max),
      
      minimum_R2 = apply(P, 1, min),
      
      mean_R2 = rowMeans(P),
      
      profile_sd = apply(P, 1, sd),
      
      function_similarity = function_similarity
    )
  }
  
  
  # ----------------------------------------------------------
  # Numerical check against ordinary correlations
  # ----------------------------------------------------------
  
  single_indices <- match(
    powers,
    extended_powers
  )
  
  reference <- crossprod(
    F,
    Z[, single_indices, drop = FALSE]
  )^2
  
  stopifnot(
    
    max(abs(
      reference-output[["1"]]$Raw
    )) < 1e-8
  )
  
  
  # ----------------------------------------------------------
  # Nested regression check
  #
  # Adding terms should never substantially reduce R2.
  # ----------------------------------------------------------
  
  for (j in 2:length(term_counts)) {
    
    previous <- output[[
      as.character(term_counts[j-1])
    ]]$Raw
    
    current <- output[[
      as.character(term_counts[j])
    ]]$Raw
    
    stopifnot(
      min(current-previous) > -1e-7
    )
  }
  
  output
}


# ============================================================
# 6. GENERATE ALL FINGERPRINTS
# ============================================================

B7_profiles <- list()

B7_extraction_times <- numeric()

for (env in environment_names) {
  
  start <- proc.time()[["elapsed"]]
  
  B7_profiles[[env]] <- extract_multiterm(
    distribution_library[[env]]
  )
  
  B7_extraction_times[env] <-
    
    proc.time()[["elapsed"]]-start
  
  cat(
    
    "Completed:", env,
    
    "| Seconds:",
    
    round(B7_extraction_times[env], 3),
    
    "\n"
  )
}


# ============================================================
# 7. PROFILE DISTANCE
#
# Same RMSE distance as B6.
# ============================================================

profile_distance <- function(A, B = A) {
  
  vapply(
    
    seq_len(nrow(B)),
    
    function(j) {
      
      sqrt(
        
        rowMeans(
          
          sweep(A, 2, B[j, ], "-")^2
        )
      )
    },
    
    numeric(nrow(A))
  )
}


different_family <- outer(
  
  templates$family,
  
  templates$family,
  
  FUN = "!="
)


get_nearest_rival <- function(P) {
  
  D <- profile_distance(P)
  
  D[!different_family] <- Inf
  
  rival_id <- apply(D, 1, which.min)
  
  list(
    
    id = rival_id,
    
    distance = D[
      cbind(seq_len(m), rival_id)
    ]
  )
}


nearest_prototype <- function(reference, query) {
  
  D <- profile_distance(
    query,
    reference
  )
  
  apply(D, 1, which.min)
}


# ============================================================
# 8. CROSS-FAMILY FINGERPRINT SEPARATION
#
# Under uniform predictor distribution.
# ============================================================

closest_results <- list()

rival_results <- list()

counter <- 0

for (terms in term_counts) {
  
  obj <- B7_profiles$Uniform[[
    as.character(terms)
  ]]
  
  for (representation in c("Raw", "Shape")) {
    
    P <- obj[[representation]]
    
    D <- profile_distance(P)
    
    indices <- which(
      
      upper.tri(D) & different_family,
      
      arr.ind = TRUE
    )
    
    counter <- counter+1
    
    closest_results[[counter]] <- data.frame(
      
      terms = terms,
      
      representation = representation,
      
      function1 =
        templates$label[indices[, 1]],
      
      function2 =
        templates$label[indices[, 2]],
      
      distance = D[indices],
      
      original_function_correlation =
        obj$function_similarity[indices]
    )
    
    
    rival <- get_nearest_rival(P)
    
    rival_results[[counter]] <- data.frame(
      
      terms = terms,
      
      representation = representation,
      
      id = templates$id,
      
      function_name = templates$label,
      
      family = templates$family,
      
      nearest_wrong_family =
        templates$label[rival$id],
      
      distance = rival$distance
    )
  }
}

B7_closest_table <- do.call(
  rbind, closest_results
)

B7_rival_table <- do.call(
  rbind, rival_results
)


# ============================================================
# 9. DISTRIBUTION DRIFT
#
# Same function, different predictor distributions.
# ============================================================

drift_results <- list()

counter <- 0

for (terms in term_counts) {
  
  key <- as.character(terms)
  
  for (representation in c("Raw", "Shape")) {
    
    for (source in environment_names) {
      
      P1 <- B7_profiles[[source]][[
        key
      ]][[representation]]
      
      rival <- get_nearest_rival(P1)
      
      
      for (
        target in setdiff(
          environment_names,
          source
        )
      ) {
        
        P2 <- B7_profiles[[target]][[
          key
        ]][[representation]]
        
        drift <- sqrt(
          rowMeans((P1-P2)^2)
        )
        
        counter <- counter+1
        
        drift_results[[counter]] <- data.frame(
          
          terms = terms,
          
          representation = representation,
          
          id = templates$id,
          
          function_name = templates$label,
          
          family = templates$family,
          
          source = source,
          
          target = target,
          
          distribution_drift = drift,
          
          nearest_rival = rival$distance,
          
          drift_exceeds_separation =
            
            drift > rival$distance
        )
      }
    }
  }
}

B7_drift_df <- do.call(
  rbind, drift_results
)


# ============================================================
# 10. DISTRIBUTION SENSITIVITY BY FAMILY
# ============================================================

B7_family_drift <- aggregate(
  
  cbind(
    
    distribution_drift,
    
    nearest_rival,
    
    drift_exceeds_separation
    
  ) ~ terms + representation + family,
  
  data = B7_drift_df,
  
  FUN = mean
)

B7_family_drift$drift_exceeds_separation <-
  
  100*B7_family_drift$drift_exceeds_separation


# ============================================================
# 11. UNIFORM REFERENCE TRANSFER
# ============================================================

transfer_results <- list()

counter <- 0

for (terms in term_counts) {
  
  key <- as.character(terms)
  
  for (representation in c("Raw", "Shape")) {
    
    reference <- B7_profiles$Uniform[[
      key
    ]][[representation]]
    
    
    for (target in environment_names) {
      
      query <- B7_profiles[[target]][[
        key
      ]][[representation]]
      
      pred_id <- nearest_prototype(
        reference, query
      )
      
      counter <- counter+1
      
      transfer_results[[counter]] <- data.frame(
        
        terms = terms,
        
        representation = representation,
        
        distribution = target,
        
        family_accuracy =
          
          100*mean(
            
            templates$family[pred_id] ==
              templates$family
          ),
        
        exact_function_accuracy =
          
          100*mean(
            pred_id == templates$id
          )
      )
    }
  }
}

B7_transfer_table <- do.call(
  rbind, transfer_results
)


# ============================================================
# 12. LEAVE-ONE-DISTRIBUTION-FAMILY-OUT
#
# Same classification procedure as B6.
# ============================================================

LODO_predictions <- list()

counter <- 0

for (terms in term_counts) {
  
  key <- as.character(terms)
  
  for (representation in c("Raw", "Shape")) {
    
    for (held_out in unique(distribution_groups)) {
      
      reference_env <- names(
        distribution_groups
      )[
        distribution_groups != held_out
      ]
      
      test_env <- names(
        distribution_groups
      )[
        distribution_groups == held_out
      ]
      
      
      reference <- do.call(
        
        rbind,
        
        lapply(
          
          reference_env,
          
          function(env) {
            
            B7_profiles[[env]][[
              key
            ]][[representation]]
          }
        )
      )
      
      
      query <- do.call(
        
        rbind,
        
        lapply(
          
          test_env,
          
          function(env) {
            
            B7_profiles[[env]][[
              key
            ]][[representation]]
          }
        )
      )
      
      reference_ids <- rep(
        
        templates$id,
        
        times = length(reference_env)
      )
      
      true_ids <- rep(
        
        templates$id,
        
        times = length(test_env)
      )
      
      nearest <- nearest_prototype(
        reference, query
      )
      
      pred_ids <- reference_ids[nearest]
      
      counter <- counter+1
      
      
      LODO_predictions[[counter]] <- data.frame(
        
        terms = terms,
        
        representation = representation,
        
        held_out = held_out,
        
        distribution = rep(
          test_env, each = m
        ),
        
        true_id = true_ids,
        
        predicted_id = pred_ids,
        
        actual_family =
          templates$family[true_ids],
        
        predicted_family =
          templates$family[pred_ids],
        
        correct_family =
          
          templates$family[true_ids] ==
          templates$family[pred_ids],
        
        correct_function =
          true_ids == pred_ids
      )
    }
  }
}

B7_LODO_predictions <- do.call(
  rbind, LODO_predictions
)


B7_LODO_table <- aggregate(
  
  cbind(
    
    correct_family,
    
    correct_function
    
  ) ~ terms + representation + held_out,
  
  data = B7_LODO_predictions,
  
  FUN = function(x) 100*mean(x)
)

B7_LODO_overall <- aggregate(
  
  cbind(
    
    correct_family,
    
    correct_function
    
  ) ~ terms + representation,
  
  data = B7_LODO_predictions,
  
  FUN = function(x) 100*mean(x)
)


# ============================================================
# 13. CLASSIFICATION BY FUNCTIONAL FAMILY
# ============================================================

B7_family_accuracy <- aggregate(
  
  cbind(
    
    correct_family,
    
    correct_function
    
  ) ~ terms + representation + actual_family,
  
  data = B7_LODO_predictions,
  
  FUN = function(x) 100*mean(x)
)


# ============================================================
# 14. OVERFITTING / FINGERPRINT FLATTENING
#
# Check whether multi-term regressions make all
# fingerprints approach a constant vector of ones.
# ============================================================

fit_results <- list()

counter <- 0

for (env in environment_names) {
  
  for (terms in term_counts) {
    
    obj <- B7_profiles[[env]][[
      as.character(terms)
    ]]
    
    counter <- counter+1
    
    fit_results[[counter]] <- data.frame(
      
      terms = terms,
      
      distribution = env,
      
      id = templates$id,
      
      function_name = templates$label,
      
      family = templates$family,
      
      maximum_R2 = obj$maximum_R2,
      
      minimum_R2 = obj$minimum_R2,
      
      mean_R2 = obj$mean_R2,
      
      profile_range =
        
        obj$maximum_R2-
        obj$minimum_R2,
      
      profile_sd = obj$profile_sd,
      
      proportion_R2_above_099 =
        
        rowMeans(obj$Raw >= 0.99)
    )
  }
}

B7_fit_df <- do.call(
  rbind, fit_results
)


B7_fit_table <- aggregate(
  
  cbind(
    
    maximum_R2,
    
    minimum_R2,
    
    mean_R2,
    
    profile_range,
    
    profile_sd,
    
    proportion_R2_above_099
    
  ) ~ terms + family,
  
  data = B7_fit_df,
  
  FUN = mean
)


# ============================================================
# 15. NUMERICAL RANK DIAGNOSTICS
#
# Neighbouring powers can be highly collinear.
# ============================================================

rank_results <- list()

counter <- 0

for (env in environment_names) {
  
  for (terms in term_counts) {
    
    obj <- B7_profiles[[env]][[
      as.character(terms)
    ]]
    
    counter <- counter+1
    
    rank_results[[counter]] <- data.frame(
      
      terms = terms,
      
      distribution = env,
      
      power = powers,
      
      rank = obj$effective_rank,
      
      condition_number =
        obj$condition_number,
      
      rank_deficient =
        obj$effective_rank < terms
    )
  }
}

B7_rank_df <- do.call(
  rbind, rank_results
)

B7_rank_table <- do.call(
  
  rbind,
  
  lapply(
    
    term_counts,
    
    function(terms) {
      
      d <- B7_rank_df[
        B7_rank_df$terms == terms,
      ]
      
      data.frame(
        
        terms = terms,
        
        minimum_rank = min(d$rank),
        
        mean_rank = mean(d$rank),
        
        median_condition_number =
          median(d$condition_number),
        
        maximum_condition_number =
          max(d$condition_number),
        
        rank_deficient_pct =
          
          100*mean(d$rank_deficient)
      )
    }
  )
)


# ============================================================
# 16. MAIN DIAGNOSTIC SUMMARY
# ============================================================

summary_results <- list()

counter <- 0

for (terms in term_counts) {
  
  for (representation in c("Raw", "Shape")) {
    
    rivals <- subset(
      
      B7_rival_table,
      
      B7_rival_table$terms == terms &
        
        B7_rival_table$representation ==
        representation
    )
    
    drift <- B7_drift_df[
      
      B7_drift_df$terms == terms &
        
        B7_drift_df$representation ==
        representation,
      
    ]
    
    classification <- B7_LODO_overall[
      
      B7_LODO_overall$terms == terms &
        
        B7_LODO_overall$representation ==
        representation,
      
    ]
    
    transfer <- B7_transfer_table[
      
      B7_transfer_table$terms == terms &
        
        B7_transfer_table$representation ==
        representation &
        
        B7_transfer_table$distribution !=
        "Uniform",
      
    ]
    
    fits <- B7_fit_df[
      B7_fit_df$terms == terms,
    ]
    
    counter <- counter+1
    
    summary_results[[counter]] <- data.frame(
      
      terms = terms,
      
      representation = representation,
      
      features = q,
      
      min_cross_family_distance =
        min(rivals$distance),
      
      median_cross_family_distance =
        median(rivals$distance),
      
      median_distribution_drift =
        median(drift$distribution_drift),
      
      drift_exceeds_separation_pct =
        
        100*mean(
          drift$drift_exceeds_separation
        ),
      
      uniform_transfer_accuracy =
        mean(transfer$family_accuracy),
      
      LODO_family_accuracy =
        classification$correct_family,
      
      LODO_exact_accuracy =
        classification$correct_function,
      
      mean_maximum_R2 =
        mean(fits$maximum_R2),
      
      mean_profile_range =
        mean(fits$profile_range),
      
      mean_profile_sd =
        mean(fits$profile_sd)
    )
  }
}

B7_summary <- do.call(
  rbind, summary_results
)


# ============================================================
# 17. ACCURACY COMPARISON AGAINST SINGLE-TERM
# ============================================================

B7_accuracy_gain <- B7_LODO_overall

B7_accuracy_gain$gain_vs_single_term <- NA_real_

for (i in seq_len(nrow(B7_accuracy_gain))) {
  
  representation <-
    B7_accuracy_gain$representation[i]
  
  reference <- B7_LODO_overall$correct_family[
    
    B7_LODO_overall$terms == 1 &
      
      B7_LODO_overall$representation ==
      representation
  ]
  
  B7_accuracy_gain$gain_vs_single_term[i] <-
    
    B7_accuracy_gain$correct_family[i]-
    reference
}


# ============================================================
# 18. CLOSEST CROSS-FAMILY PAIRS BY TERM COUNT
# ============================================================

B7_top_pairs <- do.call(
  
  rbind,
  
  lapply(
    
    term_counts,
    
    function(terms) {
      
      d <- B7_closest_table[
        
        B7_closest_table$terms == terms &
          
          B7_closest_table$representation ==
          "Shape",
        
      ]
      
      d <- d[order(d$distance), ]
      
      head(d, 5)
    }
  )
)


# ============================================================
# 19. CONFUSION MATRICES
# ============================================================

for (terms in term_counts) {
  
  for (representation in c("Raw", "Shape")) {
    
    d <- B7_LODO_predictions[
      
      B7_LODO_predictions$terms == terms &
        
        B7_LODO_predictions$representation ==
        representation,
      
    ]
    
    cat(
      
      "\nCONFUSION MATRIX:",
      
      terms, "terms |",
      
      representation,
      
      "\n"
    )
    
    print(
      
      table(
        
        Actual = d$actual_family,
        
        Predicted = d$predicted_family
      )
    )
  }
}


# ============================================================
# 20. PRINT MAIN RESULTS
# ============================================================

cat("\n========================================\n")
cat("B7 MAIN DIAGNOSTIC SUMMARY\n")
cat("========================================\n")

print(
  
  B7_summary,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("CLASSIFICATION ACCURACY AND GAIN\n")
cat("========================================\n")

print(
  
  B7_accuracy_gain,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("FAMILY-SPECIFIC CLASSIFICATION\n")
cat("========================================\n")

print(
  
  B7_family_accuracy,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("CLOSEST CROSS-FAMILY FINGERPRINTS\n")
cat("========================================\n")

print(
  
  B7_top_pairs,
  
  row.names = FALSE,
  
  digits = 6
)


cat("\n========================================\n")
cat("DISTRIBUTION SENSITIVITY\n")
cat("========================================\n")

print(
  
  B7_family_drift,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("FINGERPRINT FLATTENING DIAGNOSTICS\n")
cat("========================================\n")

print(
  
  B7_fit_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("NUMERICAL RANK DIAGNOSTICS\n")
cat("========================================\n")

print(
  
  B7_rank_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 21. COMPUTATIONAL IMPLICATIONS FOR INTERACTIONS
#
# Number of tensor-product terms if applied to B2.
# ============================================================

B7_interaction_cost <- data.frame(
  
  terms_per_predictor = term_counts,
  
  product_terms_per_regression =
    term_counts^2,
  
  surface_features =
    rep(q^2, length(term_counts)),
  
  total_product_term_occurrences =
    q^2*term_counts^2
)

cat("\nMULTIVARIATE COMPUTATIONAL IMPLICATIONS\n")

print(
  B7_interaction_cost,
  row.names = FALSE
)


# ============================================================
# 22. FINISH
# ============================================================

cat("\n========================================\n")
cat("POWERSCAN B7 COMPLETED\n")
cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-B7_start)




print(B7_summary, row.names = FALSE)

print(B7_accuracy_gain, row.names = FALSE)

print(B7_family_accuracy, row.names = FALSE)

print(B7_top_pairs, row.names = FALSE)

print(B7_fit_table, row.names = FALSE)

print(B7_rank_table, row.names = FALSE)