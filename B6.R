# ============================================================
# POWERSCAN B6
# IDEAL FINGERPRINT DISTINGUISHABILITY
# ============================================================

B6_start <- Sys.time()

n <- 20000

powers <- seq(-10, 10, by = 1)

q <- length(powers)

# Deterministic quantiles eliminate random sampling variation

u <- (seq_len(n)-0.5)/n


# ============================================================
# 1. EXACT GENERATING LIBRARY FROM B5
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
      
      Power = sprintf("x^(%g)", s$parameter),
      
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


# ============================================================
# 2. FUNCTION EVALUATION
# ============================================================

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
# 3. PREDICTOR DISTRIBUTION LIBRARY
#
# Same support and parameter ranges as B5.
# Ten deterministic distribution configurations.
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


# Transform all distributions to [0.5, 6]

distribution_library <- lapply(
  
  distribution_library,
  
  function(z) 0.5+5.5*z
)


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
# 5. EXTRACT IDEAL FINGERPRINTS
#
# Each row: one generating function.
# Each column: one power transformation.
# ============================================================

extract_fingerprints <- function(x) {
  
  Z <- vapply(
    
    powers,
    
    function(p) power_transform(x, p),
    
    numeric(length(x))
  )
  
  
  F <- vapply(
    
    templates$id,
    
    function(id) evaluate_function(x, id),
    
    numeric(length(x))
  )
  
  
  Z <- normalise_columns(Z)
  
  F <- normalise_columns(F)
  
  
  # Signed correlation profiles
  
  R <- crossprod(F, Z)
  
  R <- pmin(pmax(R, -1), 1)
  
  
  # Original R2 profiles
  
  P <- R^2
  
  
  # B5 directional shape representation
  
  P_shape <- normalise_profiles(P)
  
  
  # Similarity of original generating functions
  # Independent of PowerScan representation.
  
  function_similarity <- abs(
    crossprod(F)
  )
  
  
  rownames(P) <- templates$label
  
  rownames(P_shape) <- templates$label
  
  colnames(P) <- powers
  
  colnames(P_shape) <- powers
  
  
  list(
    
    Raw = P,
    
    Shape = P_shape,
    
    Signed = R,
    
    function_similarity = function_similarity,
    
    maximum_R2 = apply(P, 1, max)
  )
}


B6_profiles <- lapply(
  
  distribution_library,
  
  extract_fingerprints
)


# ============================================================
# 6. FINGERPRINT DISTANCE
#
# Root mean squared Euclidean distance.
#
# Division by sqrt(q) gives a more interpretable scale.
# ============================================================

profile_distance <- function(A, B = A) {
  
  vapply(
    
    seq_len(nrow(B)),
    
    function(j) {
      
      sqrt(
        
        rowMeans(
          
          sweep(
            A, 2, B[j, ], "-"
          )^2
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


# ============================================================
# 7. IDEAL UNIFORM-DISTRIBUTION DISTANCE MATRIX
# ============================================================

uniform <- B6_profiles$Uniform

B6_distance_matrix <- profile_distance(
  uniform$Shape
)

rownames(B6_distance_matrix) <- templates$label

colnames(B6_distance_matrix) <- templates$label


# ============================================================
# 8. CLOSEST CROSS-FAMILY FUNCTION PAIRS
#
# Find pairs belonging to different families
# whose fingerprints are nevertheless very similar.
# ============================================================

pair_indices <- which(
  
  upper.tri(B6_distance_matrix) &
    different_family,
  
  arr.ind = TRUE
)

B6_closest_pairs <- data.frame(
  
  function1 =
    templates$label[pair_indices[, 1]],
  
  function2 =
    templates$label[pair_indices[, 2]],
  
  family1 =
    templates$family[pair_indices[, 1]],
  
  family2 =
    templates$family[pair_indices[, 2]],
  
  shape_distance =
    B6_distance_matrix[pair_indices],
  
  original_function_correlation =
    uniform$function_similarity[pair_indices]
)


B6_closest_pairs <- B6_closest_pairs[
  
  order(B6_closest_pairs$shape_distance),
  
]

rownames(B6_closest_pairs) <- NULL

cat("\nCLOSEST CROSS-FAMILY FINGERPRINTS\n\n")

print(
  
  head(B6_closest_pairs, 20),
  
  row.names = FALSE,
  
  digits = 6
)


# ============================================================
# 9. NEAREST WRONG-FAMILY COMPETITOR
#
# For each of the 19 functions, identify its most
# similar fingerprint belonging to another family.
# ============================================================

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


rival <- get_nearest_rival(
  uniform$Shape
)


B6_rival_table <- data.frame(
  
  function_name = templates$label,
  
  family = templates$family,
  
  nearest_wrong_family =
    templates$label[rival$id],
  
  shape_distance =
    rival$distance,
  
  original_function_correlation =
    
    uniform$function_similarity[
      
      cbind(seq_len(m), rival$id)
    ],
  
  maximum_power_R2 = uniform$maximum_R2
)

B6_rival_table <- B6_rival_table[
  
  order(B6_rival_table$shape_distance),
  
]

cat("\nNEAREST WRONG-FAMILY COMPETITOR\n\n")

print(
  
  B6_rival_table,
  
  row.names = FALSE,
  
  digits = 6
)


# ============================================================
# 10. EFFECT OF CHANGING PREDICTOR DISTRIBUTION
#
# Compare:
#
# A. Same function under different distributions
# B. Different family under the same distribution
# ============================================================

environment_names <- names(B6_profiles)

drift_results <- list()

counter <- 0


for (source in environment_names) {
  
  source_P <- B6_profiles[[source]]$Shape
  
  source_rival <- get_nearest_rival(source_P)
  
  
  for (target in setdiff(environment_names, source)) {
    
    target_P <- B6_profiles[[target]]$Shape
    
    
    same_function_drift <- sqrt(
      
      rowMeans(
        (source_P-target_P)^2
      )
    )
    
    
    counter <- counter+1
    
    drift_results[[counter]] <- data.frame(
      
      id = templates$id,
      
      function_name = templates$label,
      
      family = templates$family,
      
      source_distribution = source,
      
      target_distribution = target,
      
      distribution_drift =
        same_function_drift,
      
      nearest_wrong_family_distance =
        source_rival$distance,
      
      drift_exceeds_family_separation =
        
        same_function_drift >
        source_rival$distance
    )
  }
}

B6_drift_df <- do.call(
  rbind,
  drift_results
)


# ============================================================
# 11. DISTRIBUTION SENSITIVITY BY FUNCTION
# ============================================================

B6_drift_table <- do.call(
  
  rbind,
  
  lapply(
    
    templates$id,
    
    function(id) {
      
      d <- B6_drift_df[
        B6_drift_df$id == id,
      ]
      
      median_drift <- median(
        d$distribution_drift
      )
      
      median_separation <- median(
        d$nearest_wrong_family_distance
      )
      
      data.frame(
        
        function_name = templates$label[id],
        
        family = templates$family[id],
        
        median_distribution_drift =
          median_drift,
        
        median_cross_family_separation =
          median_separation,
        
        drift_separation_ratio =
          
          median_drift/
          max(median_separation, 1e-12),
        
        drift_exceeds_separation_pct =
          
          100*mean(
            d$drift_exceeds_family_separation
          )
      )
    }
  )
)

B6_drift_table <- B6_drift_table[
  
  order(-B6_drift_table$drift_separation_ratio),
  
]

cat("\nDISTRIBUTION SENSITIVITY BY FUNCTION\n\n")

print(
  
  B6_drift_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 12. DISTRIBUTION SENSITIVITY BY FAMILY
# ============================================================

B6_family_drift <- aggregate(
  
  cbind(
    
    distribution_drift,
    
    nearest_wrong_family_distance,
    
    drift_exceeds_family_separation
    
  ) ~ family,
  
  data = B6_drift_df,
  
  FUN = mean
)

B6_family_drift$drift_exceeds_family_separation <-
  
  100*B6_family_drift$drift_exceeds_family_separation

cat("\nDISTRIBUTION SENSITIVITY BY FAMILY\n\n")

print(
  
  B6_family_drift,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 13. UNIFORM-TRAINED NEAREST PROTOTYPE CLASSIFIER
#
# Exact ideal fingerprints under Uniform serve
# as the reference library.
#
# Test under all other predictor distributions.
#
# Compare raw R2 and normalised R2.
# ============================================================

nearest_prototype <- function(
    reference,
    query
) {
  
  D <- profile_distance(
    query,
    reference
  )
  
  apply(D, 1, which.min)
}


B6_transfer_results <- list()

counter <- 0


for (representation in c("Raw", "Shape")) {
  
  reference <- uniform[[representation]]
  
  
  for (target in environment_names) {
    
    query <- B6_profiles[[target]][[
      representation
    ]]
    
    pred_id <- nearest_prototype(
      reference,
      query
    )
    
    counter <- counter+1
    
    B6_transfer_results[[counter]] <- data.frame(
      
      representation = representation,
      
      target_distribution = target,
      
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


B6_transfer_table <- do.call(
  
  rbind,
  
  B6_transfer_results
)

cat("\nUNIFORM REFERENCE: DISTRIBUTION TRANSFER\n\n")

print(
  
  B6_transfer_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 14. LEAVE-ONE-DISTRIBUTION-FAMILY-OUT TEST
#
# Reference fingerprints are generated using
# every distribution family EXCEPT the test family.
#
# No test distribution appears in the reference bank.
# ============================================================

B6_LODO_results <- list()

B6_LODO_predictions <- list()

counter <- 0


for (representation in c("Raw", "Shape")) {
  
  for (held_out in unique(distribution_groups)) {
    
    reference_env <- names(distribution_groups)[
      
      distribution_groups != held_out
    ]
    
    test_env <- names(distribution_groups)[
      
      distribution_groups == held_out
    ]
    
    
    reference <- do.call(
      
      rbind,
      
      lapply(
        
        reference_env,
        
        function(env) {
          
          B6_profiles[[env]][[representation]]
        }
      )
    )
    
    
    reference_ids <- rep(
      
      templates$id,
      
      times = length(reference_env)
    )
    
    
    query <- do.call(
      
      rbind,
      
      lapply(
        
        test_env,
        
        function(env) {
          
          B6_profiles[[env]][[representation]]
        }
      )
    )
    
    
    true_ids <- rep(
      
      templates$id,
      
      times = length(test_env)
    )
    
    
    nearest <- nearest_prototype(
      reference,
      query
    )
    
    pred_ids <- reference_ids[nearest]
    
    counter <- counter+1
    
    
    B6_LODO_results[[counter]] <- data.frame(
      
      representation = representation,
      
      held_out_distribution = held_out,
      
      test_fingerprints = length(true_ids),
      
      family_accuracy =
        
        100*mean(
          
          templates$family[pred_ids] ==
            templates$family[true_ids]
        ),
      
      exact_function_accuracy =
        
        100*mean(
          pred_ids == true_ids
        )
    )
    
    
    B6_LODO_predictions[[counter]] <- data.frame(
      
      representation = representation,
      
      distribution = rep(
        test_env,
        each = m
      ),
      
      actual_function =
        templates$label[true_ids],
      
      predicted_function =
        templates$label[pred_ids],
      
      actual_family =
        templates$family[true_ids],
      
      predicted_family =
        templates$family[pred_ids]
    )
  }
}


B6_LODO_table <- do.call(
  
  rbind,
  
  B6_LODO_results
)

B6_LODO_predictions <- do.call(
  
  rbind,
  
  B6_LODO_predictions
)

cat("\nLEAVE-ONE-DISTRIBUTION-FAMILY-OUT RESULTS\n\n")

print(
  
  B6_LODO_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 15. CONFUSION MATRICES
# ============================================================

for (representation in c("Raw", "Shape")) {
  
  d <- B6_LODO_predictions[
    
    B6_LODO_predictions$representation ==
      representation,
    
  ]
  
  cat(
    
    "\nCONFUSION MATRIX:",
    
    representation,
    
    "\n\n"
  )
  
  print(
    
    table(
      
      Actual = d$actual_family,
      
      Predicted = d$predicted_family
    )
  )
}


# ============================================================
# 16. OVERALL DIAGNOSTIC SUMMARY
# ============================================================

B6_summary <- data.frame(
  
  metric = c(
    
    "Minimum cross-family shape distance",
    
    "Median nearest wrong-family distance",
    
    "Median same-function distribution drift",
    
    "Distribution drift exceeds nearest rival (%)",
    
    "Raw LODO family accuracy (%)",
    
    "Shape LODO family accuracy (%)"
  ),
  
  value = c(
    
    min(B6_closest_pairs$shape_distance),
    
    median(rival$distance),
    
    median(B6_drift_df$distribution_drift),
    
    100*mean(
      B6_drift_df$drift_exceeds_family_separation
    ),
    
    100*mean(
      
      with(
        
        subset(
          B6_LODO_predictions,
          representation == "Raw"
        ),
        
        actual_family == predicted_family
      )
    ),
    
    100*mean(
      
      with(
        
        subset(
          B6_LODO_predictions,
          representation == "Shape"
        ),
        
        actual_family == predicted_family
      )
    )
  )
)

cat("\n====================================\n")
cat("B6 DIAGNOSTIC SUMMARY\n")
cat("====================================\n\n")

print(
  
  B6_summary,
  
  row.names = FALSE,
  
  digits = 6
)

cat("\nTotal execution time:\n")

print(Sys.time()-B6_start)








print(B6_summary, row.names = FALSE)

print(head(B6_closest_pairs, 15), row.names = FALSE)

print(B6_rival_table, row.names = FALSE)

print(B6_drift_table, row.names = FALSE)

print(B6_family_drift, row.names = FALSE)

print(B6_transfer_table, row.names = FALSE)

print(B6_LODO_table, row.names = FALSE)
