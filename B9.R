# ============================================================
# POWERSCAN B9
# WEIGHTED AND STANDARDISED FINGERPRINTS
#
# Run directly AFTER B8.
# No new simulations or regression evaluations.
# ============================================================

B9_start <- Sys.time()

library(RANN)
library(matrixStats)


# ============================================================
# 1. CHECK EXISTING ENVIRONMENT
# ============================================================

B9_required <- c(
  "B8_train",
  "B8_val",
  "B8_test",
  "B8_models",
  "B8_accuracy_table",
  "knn_vote"
)

stopifnot(
  
  all(vapply(
    B9_required,
    exists,
    logical(1)
  ))
)

B9_keys <- c("1", "3", "5", "7")

B9_q <- 21L

B9_ks <- c(1, 3, 5, 7, 9, 15, 25)

B9_train_yes <-
  B8_train$metadata$interaction == "Yes"

B9_val_yes <-
  B8_val$metadata$interaction == "Yes"

B9_test_yes <-
  B8_test$metadata$interaction == "Yes"

B9_test_no <- !B9_test_yes

B9_actual <- B8_test$metadata

cat("\nB9 EXISTING DATA VERIFIED\n")

cat(
  "Positive training:",
  sum(B9_train_yes), "\n"
)

cat(
  "Positive validation:",
  sum(B9_val_yes), "\n"
)

cat(
  "Positive testing:",
  sum(B9_test_yes), "\n"
)


# ============================================================
# 2. FIX MAIN EFFECTS AND INTERACTION DETECTION
#
# Use:
#   1-term main effects
#   3-term interaction detection
#
# Identical across ALL B9 classifiers.
# ============================================================

B9_pred_f <- B8_test$PS[["1"]]$pred_f

B9_pred_g <- B8_test$PS[["1"]]$pred_g

B9_detection <-
  
  B8_models[["PowerScan 3-term"]]$interaction

B9_threshold <-
  
  B8_models[["PowerScan 3-term"]]$threshold


# ============================================================
# 3. BASIC PROFILE OPERATIONS
# ============================================================

B9_normalise <- function(X) {
  
  maxima <- matrixStats::rowMaxs(X)
  
  maxima[maxima <= 1e-12] <- 1
  
  sweep(X, 1, maxima, "/")
}


B9_get_shape <- function(pool, key, axis) {
  
  pool$PS[[key]][[axis]]
}


B9_get_raw <- function(pool, key, axis) {
  
  # B8 stores each directional profile divided
  # by the maximum of its full interaction surface.
  #
  # Multiplying by magnitude reconstructs raw
  # directional maximum incremental R2.
  
  sweep(
    
    pool$PS[[key]][[axis]],
    
    1,
    
    pool$PS[[key]]$magnitude,
    
    "*"
  )
}


# ============================================================
# 4. WEIGHTING SCHEMES
#
# P = P1 + a(P3-P1) + b(P5-P3) + c(P7-P5)
#
# Equivalent convex combination:
#
# P = (1-a)P1 + (a-b)P3 + (b-c)P5 + cP7
#
# Require:
# 1 >= a >= b >= c >= 0
# ============================================================

B9_weight_schemes <- list(
  
  Two_Term_Blend = c(
    0.50, 0, 0
  ),
  
  Gentle = c(
    0.75, 0.50, 0.25
  ),
  
  Geometric = c(
    0.50, 0.25, 0.125
  ),
  
  Strong_Central = c(
    0.35, 0.15, 0.05
  )
)


B9_convert_weights <- function(w) {
  
  stopifnot(
    
    length(w) == 3,
    
    all(w >= 0),
    
    all(w <= 1),
    
    all(diff(w) <= 0)
  )
  
  c(
    
    1-w[1],
    
    w[1]-w[2],
    
    w[2]-w[3],
    
    w[3]
  )
}


B9_weight_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B9_weight_schemes),
    
    function(name) {
      
      w <- B9_convert_weights(
        B9_weight_schemes[[name]]
      )
      
      data.frame(
        
        scheme = name,
        
        weight_1 = w[1],
        
        weight_3 = w[2],
        
        weight_5 = w[3],
        
        weight_7 = w[4]
      )
    }
  )
)

cat("\nSURFACE WEIGHTING SCHEMES\n\n")

print(
  B9_weight_table,
  row.names = FALSE
)


# ============================================================
# 5. WEIGHTED INTERACTION SURFACES
#
# Combine FULL 441-dimensional surfaces first.
#
# Then extract directional maximum profiles.
#
# Important:
# max(A+B) is not generally max(A)+max(B).
# Therefore we must combine the actual surfaces.
#
# Batch processing reduces memory usage.
# ============================================================

B9_blend_surface <- function(
    pool,
    weights,
    batch_size = 512L
) {
  
  N <- nrow(pool$metadata)
  
  coefficients <- B9_convert_weights(
    weights
  )
  
  D1 <- matrix(0, N, B9_q)
  
  D2 <- matrix(0, N, B9_q)
  
  magnitude <- numeric(N)
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  for (ids in batches) {
    
    P <- matrix(
      0,
      length(ids),
      B9_q^2
    )
    
    for (j in seq_along(B9_keys)) {
      
      if (coefficients[j] == 0) next
      
      P <- P+
        
        coefficients[j] *
        
        pool$PS[[B9_keys[j]]]$R2[
          ids, , drop = FALSE
        ]
    }
    
    for (j in seq_along(ids)) {
      
      i <- ids[j]
      
      surface <- matrix(
        
        P[j, ],
        
        nrow = B9_q,
        
        ncol = B9_q
      )
      
      D1[i, ] <-
        
        matrixStats::rowMaxs(surface)
      
      D2[i, ] <-
        
        matrixStats::colMaxs(surface)
      
      magnitude[i] <- max(surface)
    }
  }
  
  list(
    
    D1 = B9_normalise(D1),
    
    D2 = B9_normalise(D2),
    
    Raw_D1 = D1,
    
    Raw_D2 = D2,
    
    magnitude = magnitude
  )
}


# ============================================================
# 6. CONSTRUCT WEIGHTED FEATURE BANKS
# ============================================================

B9_blended <- list()

B9_blend_times <- numeric()

for (name in names(B9_weight_schemes)) {
  
  cat(
    "\nConstructing weighted surfaces:",
    name, "\n"
  )
  
  start <- proc.time()[["elapsed"]]
  
  w <- B9_weight_schemes[[name]]
  
  B9_blended[[name]] <- list(
    
    train = B9_blend_surface(
      B8_train, w
    ),
    
    val = B9_blend_surface(
      B8_val, w
    ),
    
    test = B9_blend_surface(
      B8_test, w
    )
  )
  
  B9_blend_times[name] <-
    
    proc.time()[["elapsed"]]-start
}


# ============================================================
# 7. EXPERIMENTAL CONFIGURATIONS
#
# Preprocessing options:
#
# Raw:
#   original feature values
#
# Column:
#   individual feature standardisation
#
# Block:
#   individual feature standardisation,
#   followed by equal total block weighting
#
# For weighted blocks, the desired contribution
# to squared Euclidean distance is specified
# explicitly.
# ============================================================

B9_specs <- list()


# Original single-resolution controls

for (key in B9_keys) {
  
  B9_specs[[paste0("Original ", key, "-term")]] <-
    
    list(
      
      kind = "Shape",
      
      keys = key,
      
      modes = c("Raw", "Column"),
      
      weights = 1
    )
}


# Weighted full-surface representations

for (name in names(B9_weight_schemes)) {
  
  B9_specs[[paste0("Surface ", name)]] <-
    
    list(
      
      kind = "Blend",
      
      blend = name,
      
      modes = c("Raw", "Column"),
      
      weights = 1
    )
}


# Raw concatenation of 1-term and 3-term shapes

B9_specs[["Multi 1+3"]] <- list(
  
  kind = "Shape",
  
  keys = c("1", "3"),
  
  modes = "Raw",
  
  weights = c(1, 1)
)


# Original all-resolution representation

B9_specs[["Multi 1+3+5+7"]] <- list(
  
  kind = "Shape",
  
  keys = B9_keys,
  
  modes = c("Raw", "Column"),
  
  weights = rep(1, 4)
)


# Standardised 1+3 fingerprint blocks

B9_specs[["Standardised 1+3"]] <- list(
  
  kind = "Shape",
  
  keys = c("1", "3"),
  
  modes = "Block",
  
  weights = c(1, 1)
)


# Equal weight after standardisation

B9_specs[["Standardised all"]] <- list(
  
  kind = "Shape",
  
  keys = B9_keys,
  
  modes = "Block",
  
  weights = rep(1, 4)
)


# Greater importance for lower term counts

B9_specs[["Weighted standardised all"]] <- list(
  
  kind = "Shape",
  
  keys = B9_keys,
  
  modes = "Block",
  
  weights = c(
    1, 0.75, 0.50, 0.25
  )
)


# Stronger central-power preference

B9_specs[["Strong weighted standardised all"]] <-
  
  list(
    
    kind = "Shape",
    
    keys = B9_keys,
    
    modes = "Block",
    
    weights = c(
      1, 0.5, 0.25, 0.125
    )
  )


# Two-resolution weighted classifier

B9_specs[["Weighted standardised 1+3"]] <- list(
  
  kind = "Shape",
  
  keys = c("1", "3"),
  
  modes = "Block",
  
  weights = c(1, 0.5)
)


# Between-resolution differences
#
# Retain original 1-term fingerprint
# plus three successive differences.

B9_specs[["Shape differences"]] <- list(
  
  kind = "ShapeDifference",
  
  modes = "Block",
  
  weights = rep(1, 4)
)


B9_specs[["Raw differences"]] <- list(
  
  kind = "RawDifference",
  
  modes = "Block",
  
  weights = rep(1, 4)
)


# Preserve interaction magnitude alongside shape

B9_specs[["Raw + Shape + Magnitude 1-term"]] <-
  
  list(
    
    kind = "RawShapeMagnitude",
    
    keys = "1",
    
    modes = "Block",
    
    weights = c(1, 1, 0.25)
  )


B9_specs[["Raw + Shape + Magnitude 3-term"]] <-
  
  list(
    
    kind = "RawShapeMagnitude",
    
    keys = "3",
    
    modes = "Block",
    
    weights = c(1, 1, 0.25)
  )


# ============================================================
# 8. FEATURE BLOCK CONSTRUCTION
# ============================================================

B9_get_blocks <- function(
    pool,
    split_name,
    axis,
    spec
) {
  
  if (spec$kind == "Shape") {
    
    return(
      
      lapply(
        
        spec$keys,
        
        function(key) {
          
          B9_get_shape(
            pool, key, axis
          )
        }
      )
    )
  }
  
  
  if (spec$kind == "Blend") {
    
    return(
      
      list(
        
        B9_blended[[spec$blend]][[
          split_name
        ]][[axis]]
      )
    )
  }
  
  
  if (spec$kind == "ShapeDifference") {
    
    P <- lapply(
      
      B9_keys,
      
      function(key) {
        
        B9_get_shape(
          pool, key, axis
        )
      }
    )
    
    return(list(
      
      P[[1]],
      
      P[[2]]-P[[1]],
      
      P[[3]]-P[[2]],
      
      P[[4]]-P[[3]]
    ))
  }
  
  
  if (spec$kind == "RawDifference") {
    
    P <- lapply(
      
      B9_keys,
      
      function(key) {
        
        B9_get_raw(
          pool, key, axis
        )
      }
    )
    
    return(list(
      
      P[[1]],
      
      P[[2]]-P[[1]],
      
      P[[3]]-P[[2]],
      
      P[[4]]-P[[3]]
    ))
  }
  
  
  if (spec$kind == "RawShapeMagnitude") {
    
    key <- spec$keys[1]
    
    return(list(
      
      B9_get_raw(
        pool, key, axis
      ),
      
      B9_get_shape(
        pool, key, axis
      ),
      
      matrix(
        
        pool$PS[[key]]$magnitude,
        
        ncol = 1
      )
    ))
  }
  
  stop("Unknown feature representation")
}


# ============================================================
# 9. SUBSET FEATURE BLOCKS
# ============================================================

B9_subset_blocks <- function(blocks, selected) {
  
  lapply(
    
    blocks,
    
    function(X) {
      
      X[selected, , drop = FALSE]
    }
  )
}


# ============================================================
# 10. TRAINING-ONLY STANDARDISATION
#
# For block b:
#
# Z_b = (X_b - mean_b) / sd_b
#
# Then:
#
# Z_b_weighted = Z_b * sqrt(w_b / d_b)
#
# where d_b is the number of features.
#
# This gives each standardised block an explicit
# contribution to squared Euclidean distance.
#
# No second standardisation after weighting.
# ============================================================

B9_fit_preprocessing <- function(
    blocks,
    mode,
    weights
) {
  
  stopifnot(
    
    length(blocks) == length(weights),
    
    all(weights > 0)
  )
  
  lapply(
    
    seq_along(blocks),
    
    function(j) {
      
      X <- blocks[[j]]
      
      d <- ncol(X)
      
      if (mode == "Raw") {
        
        centre <- rep(0, d)
        
        spread <- rep(1, d)
        
        multiplier <- sqrt(weights[j])
        
      } else {
        
        centre <- colMeans(X)
        
        spread <- apply(X, 2, sd)
        
        spread[
          
          !is.finite(spread) |
            
            spread < 1e-12
          
        ] <- 1
        
        if (mode == "Block") {
          
          multiplier <-
            
            sqrt(weights[j]/d)
          
        } else {
          
          multiplier <- sqrt(weights[j])
        }
      }
      
      list(
        
        centre = centre,
        
        spread = spread,
        
        multiplier = multiplier
      )
    }
  )
}


B9_apply_preprocessing <- function(
    blocks,
    parameters
) {
  
  stopifnot(
    
    length(blocks) ==
      length(parameters)
  )
  
  transformed <- lapply(
    
    seq_along(blocks),
    
    function(j) {
      
      X <- blocks[[j]]
      
      p <- parameters[[j]]
      
      X <- sweep(
        X, 2, p$centre, "-"
      )
      
      X <- sweep(
        X, 2, p$spread, "/"
      )
      
      X*p$multiplier
    }
  )
  
  result <- do.call(
    cbind, transformed
  )
  
  stopifnot(
    all(is.finite(result))
  )
  
  result
}


# ============================================================
# 11. EXACT KNN VALIDATION TUNING
#
# Preprocessing fitted using TRAINING only.
#
# K and preprocessing selected on VALIDATION only.
#
# Avoid the previous fit_knn() function because
# automatic feature scaling after weighting
# could undo our intended weighting scheme.
# ============================================================

B9_fit_factor <- function(
    train_blocks,
    train_labels,
    val_blocks,
    val_labels,
    test_blocks,
    spec
) {
  
  best_accuracy <- -Inf
  
  best <- NULL
  
  for (mode in spec$modes) {
    
    parameters <- B9_fit_preprocessing(
      
      train_blocks,
      
      mode,
      
      spec$weights
    )
    
    A <- B9_apply_preprocessing(
      
      train_blocks,
      
      parameters
    )
    
    V <- B9_apply_preprocessing(
      
      val_blocks,
      
      parameters
    )
    
    
    nn <- RANN::nn2(
      
      data = A,
      
      query = V,
      
      k = max(B9_ks),
      
      eps = 0
    )
    
    predictions <- knn_vote(
      
      nn$nn.idx,
      
      train_labels,
      
      B9_ks
    )
    
    accuracies <- colMeans(
      
      predictions == val_labels
    )
    
    j <- which.max(accuracies)
    
    if (accuracies[j] > best_accuracy) {
      
      best_accuracy <- accuracies[j]
      
      best <- list(
        
        mode = mode,
        
        k = B9_ks[j],
        
        preprocessing = parameters,
        
        validation_accuracy =
          accuracies[j],
        
        validation_prediction =
          
          predictions[, j],
        
        features = ncol(A)
      )
    }
  }
  
  
  # Final test prediction using selected settings
  
  A <- B9_apply_preprocessing(
    
    train_blocks,
    
    best$preprocessing
  )
  
  T <- B9_apply_preprocessing(
    
    test_blocks,
    
    best$preprocessing
  )
  
  nn <- RANN::nn2(
    
    data = A,
    
    query = T,
    
    k = best$k,
    
    eps = 0
  )
  
  best$prediction <- as.character(
    
    knn_vote(
      
      nn$nn.idx,
      
      train_labels,
      
      best$k
    )
  )
  
  stopifnot(
    
    length(best$prediction) ==
      nrow(T)
  )
  
  best
}


# ============================================================
# 12. TRAIN EACH INTERACTION-FACTOR CLASSIFIER
# ============================================================

B9_run_axis <- function(axis, spec) {
  
  A <- B9_get_blocks(
    
    B8_train,
    
    "train",
    
    axis,
    
    spec
  )
  
  V <- B9_get_blocks(
    
    B8_val,
    
    "val",
    
    axis,
    
    spec
  )
  
  T <- B9_get_blocks(
    
    B8_test,
    
    "test",
    
    axis,
    
    spec
  )
  
  A <- B9_subset_blocks(
    A, B9_train_yes
  )
  
  V <- B9_subset_blocks(
    V, B9_val_yes
  )
  
  label_name <- if (axis == "D1") {
    
    "h"
    
  } else {
    
    "k"
  }
  
  B9_fit_factor(
    
    train_blocks = A,
    
    train_labels =
      
      B8_train$metadata[[label_name]][
        B9_train_yes
      ],
    
    val_blocks = V,
    
    val_labels =
      
      B8_val$metadata[[label_name]][
        B9_val_yes
      ],
    
    test_blocks = T,
    
    spec = spec
  )
}


# ============================================================
# 13. RUN ALL COMPETITORS
# ============================================================

B9_models <- list()

B9_classification_times <- numeric()

for (name in names(B9_specs)) {
  
  cat(
    "\nClassifying:", name, "\n"
  )
  
  start <- proc.time()[["elapsed"]]
  
  spec <- B9_specs[[name]]
  
  model1 <- B9_run_axis(
    "D1", spec
  )
  
  model2 <- B9_run_axis(
    "D2", spec
  )
  
  validation_pair <- paste(
    
    model1$validation_prediction,
    
    model2$validation_prediction,
    
    sep = "*"
  )
  
  test_pair <- paste(
    
    model1$prediction,
    
    model2$prediction,
    
    sep = "*"
  )
  
  validation_pair_accuracy <- mean(
    
    validation_pair ==
      
      B8_val$metadata$interaction_pair[
        B9_val_yes
      ]
  )
  
  B9_models[[name]] <- list(
    
    pred_f = B9_pred_f,
    
    pred_g = B9_pred_g,
    
    interaction = B9_detection,
    
    pred_h = model1$prediction,
    
    pred_k = model2$prediction,
    
    pair = test_pair,
    
    validation_pair_accuracy =
      validation_pair_accuracy,
    
    model1 = model1,
    
    model2 = model2
  )
  
  B9_classification_times[name] <-
    
    proc.time()[["elapsed"]]-start
  
  cat(
    
    "Validation pair accuracy:",
    
    round(
      100*validation_pair_accuracy,
      2
    ),
    
    "% | K1:", model1$k,
    
    "| K2:", model2$k,
    
    "| Seconds:",
    
    round(
      B9_classification_times[name],
      3
    ),
    
    "\n"
  )
  
  invisible(gc())
}


# ============================================================
# 14. EVALUATION
#
# Main X1, main X2 and detection held constant.
#
# Interaction factor accuracies:
# evaluated on genuine positive interactions.
# ============================================================

B9_evaluate <- function(name, model) {
  
  predicted_type <- ifelse(
    
    model$interaction == "Yes",
    
    model$pair,
    
    "None"
  )
  
  correct_f <-
    
    model$pred_f == B9_actual$f
  
  correct_g <-
    
    model$pred_g == B9_actual$g
  
  correct_I <-
    
    model$interaction ==
    B9_actual$interaction
  
  correct_h <-
    
    model$pred_h == B9_actual$h
  
  correct_k <-
    
    model$pred_k == B9_actual$k
  
  correct_pair <-
    
    model$pair ==
    B9_actual$interaction_pair
  
  correct_type <-
    
    predicted_type ==
    B9_actual$interaction_pair
  
  data.frame(
    
    method = name,
    
    features_per_factor =
      model$model1$features,
    
    validation_pair_accuracy =
      100*model$validation_pair_accuracy,
    
    X1_accuracy =
      100*mean(correct_f),
    
    X2_accuracy =
      100*mean(correct_g),
    
    interaction_accuracy =
      100*mean(correct_I),
    
    interaction_X1_accuracy =
      100*mean(correct_h[B9_test_yes]),
    
    interaction_X2_accuracy =
      100*mean(correct_k[B9_test_yes]),
    
    interaction_pair_ungated =
      100*mean(correct_pair[B9_test_yes]),
    
    interaction_pair_gated =
      100*mean(correct_type[B9_test_yes]),
    
    interaction_type_including_None =
      100*mean(correct_type),
    
    complete_structure =
      
      100*mean(
        
        correct_f &
          
          correct_g &
          
          correct_type
      ),
    
    K1 = model$model1$k,
    
    K2 = model$model2$k,
    
    preprocessing1 = model$model1$mode,
    
    preprocessing2 = model$model2$mode,
    
    classification_seconds =
      
      unname(
        B9_classification_times[name]
      )
  )
}


B9_accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B9_models),
    
    function(name) {
      
      B9_evaluate(
        name,
        B9_models[[name]]
      )
    }
  )
)

rownames(B9_accuracy_table) <- NULL


# ============================================================
# 15. VALIDATION-SELECTED WINNER
#
# Do not select the final representation using
# its test accuracy.
# ============================================================

B9_best_index <- which.max(
  
  B9_accuracy_table$validation_pair_accuracy
)

B9_best_name <-
  
  B9_accuracy_table$method[B9_best_index]

B9_accuracy_table$selected_on_validation <-
  
  B9_accuracy_table$method == B9_best_name


# ============================================================
# 16. BENCHMARK SUMMARY
# ============================================================

B9_compact_table <- B9_accuracy_table[, c(
  
  "method",
  
  "validation_pair_accuracy",
  
  "X1_accuracy",
  
  "X2_accuracy",
  
  "interaction_accuracy",
  
  "interaction_X1_accuracy",
  
  "interaction_X2_accuracy",
  
  "interaction_pair_ungated",
  
  "complete_structure"
)]


B9_reference_accuracy <-
  
  B9_accuracy_table$interaction_pair_ungated[
    
    B9_accuracy_table$method ==
      "Original 3-term"
  ]


B9_compact_table$gain_vs_3term <-
  
  B9_compact_table$interaction_pair_ungated-
  
  B9_reference_accuracy


# Sort by validation performance

B9_compact_table <- B9_compact_table[
  
  order(
    
    -B9_compact_table$validation_pair_accuracy
  ),
  
]

rownames(B9_compact_table) <- NULL


# ============================================================
# 17. ORIGINAL B8 DIRECT BENCHMARKS
#
# Direct methods retain their original detectors.
# Their complete structure scores are therefore
# original B8 pipeline scores.
# ============================================================

B9_direct_reference <- B8_accuracy_table[
  
  B8_accuracy_table$method %in%
    c("Direct Max", "Direct KNN"),
  
  c(
    
    "method",
    
    "X1_accuracy",
    
    "X2_accuracy",
    
    "interaction_accuracy",
    
    "interaction_X1_accuracy",
    
    "interaction_X2_accuracy",
    
    "interaction_pair_ungated",
    
    "complete_structure"
  )
]


# ============================================================
# 18. FAMILY-SPECIFIC INTERACTION ACCURACY
# ============================================================

B9_type_table <- data.frame(
  
  interaction_pair = sort(unique(
    
    B9_actual$interaction_pair[
      B9_test_yes
    ]
  ))
)

for (name in names(B9_models)) {
  
  correct <-
    
    B9_models[[name]]$pair ==
    
    B9_actual$interaction_pair
  
  B9_type_table[[name]] <- vapply(
    
    B9_type_table$interaction_pair,
    
    function(pair) {
      
      selected <-
        
        B9_test_yes &
        
        B9_actual$interaction_pair == pair
      
      100*mean(correct[selected])
    },
    
    numeric(1)
  )
}


# ============================================================
# 19. SINUSOIDAL VS NON-SINUSOIDAL
#
# Investigate whether improvements are concentrated
# in the same relationships as B8.
# ============================================================

B9_has_sinusoidal <-
  
  B9_test_yes & (
    
    B9_actual$h == "Sinusoidal" |
      
      B9_actual$k == "Sinusoidal"
  )

B9_no_sinusoidal <-
  
  B9_test_yes & !B9_has_sinusoidal


B9_group_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B9_models),
    
    function(name) {
      
      correct <-
        
        B9_models[[name]]$pair ==
        
        B9_actual$interaction_pair
      
      data.frame(
        
        method = name,
        
        contains_sinusoidal =
          
          100*mean(
            
            correct[B9_has_sinusoidal]
          ),
        
        no_sinusoidal =
          
          100*mean(
            
            correct[B9_no_sinusoidal]
          )
      )
    }
  )
)


# ============================================================
# 20. FACTOR-SPECIFIC FAMILY ACCURACIES
# ============================================================

B9_family_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B9_models),
    
    function(name) {
      
      model <- B9_models[[name]]
      
      do.call(
        
        rbind,
        
        lapply(
          
          sort(unique(
            
            B9_actual$h[B9_test_yes]
          )),
          
          function(family) {
            
            selected_h <-
              
              B9_test_yes &
              
              B9_actual$h == family
            
            selected_k <-
              
              B9_test_yes &
              
              B9_actual$k == family
            
            data.frame(
              
              method = name,
              
              family = family,
              
              interaction_X1 =
                
                100*mean(
                  
                  model$pred_h[selected_h] ==
                    
                    B9_actual$h[selected_h]
                ),
              
              interaction_X2 =
                
                100*mean(
                  
                  model$pred_k[selected_k] ==
                    
                    B9_actual$k[selected_k]
                )
            )
          }
        )
      )
    }
  )
)


# ============================================================
# 21. PAIRED COMPARISONS AGAINST 3-TERM
#
# Exploratory because B8 test results have
# already been examined.
# ============================================================

B9_reference <-
  
  B9_models[["Original 3-term"]]

B9_reference_correct <-
  
  B9_reference$pair[B9_test_yes] ==
  
  B9_actual$interaction_pair[B9_test_yes]


B9_paired_table <- do.call(
  
  rbind,
  
  lapply(
    
    setdiff(
      
      names(B9_models),
      
      "Original 3-term"
    ),
    
    function(name) {
      
      candidate_correct <-
        
        B9_models[[name]]$pair[B9_test_yes] ==
        
        B9_actual$interaction_pair[B9_test_yes]
      
      wins <- sum(
        
        candidate_correct &
          
          !B9_reference_correct
      )
      
      losses <- sum(
        
        !candidate_correct &
          
          B9_reference_correct
      )
      
      p <- if (wins+losses == 0) {
        
        1
        
      } else {
        
        binom.test(
          
          wins,
          
          wins+losses,
          
          p = 0.5
        )$p.value
      }
      
      data.frame(
        
        method = name,
        
        gain_pp =
          
          100*(
            
            mean(candidate_correct)-
              
              mean(B9_reference_correct)
          ),
        
        wins = wins,
        
        losses = losses,
        
        p_value = p
      )
    }
  )
)

B9_paired_table$p_adjusted <- p.adjust(
  
  B9_paired_table$p_value,
  
  method = "holm"
)


# ============================================================
# 22. NUMERICAL DIAGNOSTIC
#
# How often do higher-resolution surfaces
# have LOWER R2 than lower-resolution surfaces?
#
# With a common baseline and genuinely nested
# regressions, this should not happen.
#
# B8 uses different estimated baselines.
# ============================================================

B9_nesting_table <- do.call(
  
  rbind,
  
  lapply(
    
    2:length(B9_keys),
    
    function(j) {
      
      lower <- B8_test$PS[[
        
        B9_keys[j-1]
        
      ]]$R2
      
      upper <- B8_test$PS[[
        
        B9_keys[j]
        
      ]]$R2
      
      difference <- upper-lower
      
      data.frame(
        
        comparison = paste0(
          
          B9_keys[j],
          
          "-term minus ",
          
          B9_keys[j-1],
          
          "-term"
        ),
        
        negative_cells_pct =
          
          100*mean(difference < -1e-8),
        
        minimum_difference =
          min(difference),
        
        mean_difference =
          mean(difference),
        
        maximum_difference =
          max(difference)
      )
    }
  )
)


# ============================================================
# 23. TIMING
# ============================================================

B9_timing_table <- rbind(
  
  data.frame(
    
    method = names(B9_blend_times),
    
    stage = "Weighted surface construction",
    
    seconds = as.numeric(B9_blend_times)
  ),
  
  data.frame(
    
    method = names(B9_classification_times),
    
    stage = "KNN tuning and prediction",
    
    seconds = as.numeric(
      
      B9_classification_times
    )
  )
)


# ============================================================
# 24. SAVE REUSABLE VALIDATION-SELECTED CLASSIFIER
#
# KNN needs its reference feature matrix for
# future prediction.
#
# Save the actual transformed training library,
# labels, preprocessing and selected K.
#
# Not merely the test predictions.
# ============================================================

B9_make_deployment_model <- function(
    axis,
    fitted_model,
    spec
) {
  
  blocks <- B9_get_blocks(
    
    B8_train,
    
    "train",
    
    axis,
    
    spec
  )
  
  blocks <- B9_subset_blocks(
    
    blocks,
    
    B9_train_yes
  )
  
  X <- B9_apply_preprocessing(
    
    blocks,
    
    fitted_model$preprocessing
  )
  
  label_name <- if (axis == "D1") {
    
    "h"
    
  } else {
    
    "k"
  }
  
  list(
    
    reference_features = X,
    
    reference_labels =
      
      B8_train$metadata[[label_name]][
        B9_train_yes
      ],
    
    k = fitted_model$k,
    
    mode = fitted_model$mode,
    
    preprocessing =
      fitted_model$preprocessing
  )
}


B9_best_model <- B9_models[[B9_best_name]]

B9_best_spec <- B9_specs[[B9_best_name]]


B9_deployment <- list(
  
  method = B9_best_name,
  
  specification = B9_best_spec,
  
  weight_schemes = B9_weight_schemes,
  
  powers = seq(-10, 10, by = 1),
  
  term_counts = c(1, 3, 5, 7),
  
  interaction_model_X1 =
    
    B9_make_deployment_model(
      
      "D1",
      
      B9_best_model$model1,
      
      B9_best_spec
    ),
  
  interaction_model_X2 =
    
    B9_make_deployment_model(
      
      "D2",
      
      B9_best_model$model2,
      
      B9_best_spec
    ),
  
  detection_terms = 3,
  
  detection_threshold = B9_threshold,
  
  main_prediction_terms = 1
)


# Preserve original B8 main-effect classifiers
# if they are still available.

if (exists("main_models1")) {
  
  B9_deployment$main_models1 <- main_models1
}

if (exists("main_models2")) {
  
  B9_deployment$main_models2 <- main_models2
}


saveRDS(
  
  B9_deployment,
  
  file = "PowerScan_B9_deployment.rds",
  
  compress = FALSE
)


# Save experimental findings separately.
# Do not duplicate the entire B8 surface library.

saveRDS(
  
  list(
    
    accuracy = B9_accuracy_table,
    
    compact = B9_compact_table,
    
    direct_reference = B9_direct_reference,
    
    interaction_types = B9_type_table,
    
    groups = B9_group_table,
    
    family_accuracy = B9_family_table,
    
    paired = B9_paired_table,
    
    nesting = B9_nesting_table,
    
    timing = B9_timing_table,
    
    models = B9_models,
    
    specifications = B9_specs,
    
    selected_method = B9_best_name
  ),
  
  file = "PowerScan_B9_results.rds"
)


# ============================================================
# 25. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("B9 MAIN ACCURACY RESULTS\n")
cat("========================================\n\n")

print(
  
  B9_compact_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\nORIGINAL B8 DIRECT BENCHMARKS\n\n")

print(
  
  B9_direct_reference,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("VALIDATION-SELECTED WINNER\n")
cat("========================================\n\n")

cat("Selected:", B9_best_name, "\n\n")

print(
  
  B9_accuracy_table[B9_best_index, ],
  
  row.names = FALSE,
  
  digits = 5
)


cat("\nSINUSOIDAL VS NON-SINUSOIDAL\n\n")

print(
  
  B9_group_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\nPAIRED COMPARISON AGAINST 3-TERM\n\n")

print(
  
  B9_paired_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\nBETWEEN-RESOLUTION NESTING DIAGNOSTIC\n\n")

print(
  
  B9_nesting_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\nCOMPUTATIONAL BENCHMARK\n\n")

print(
  
  B9_timing_table,
  
  row.names = FALSE,
  
  digits = 5
)


cat("\n========================================\n")
cat("POWERSCAN B9 COMPLETED\n")
cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-B9_start)



print(B9_compact_table, row.names = FALSE)

print(B9_best_name)

print(B9_group_table, row.names = FALSE)

print(B9_paired_table, row.names = FALSE)

print(B9_nesting_table, row.names = FALSE)

print(Sys.time()-B9_start)