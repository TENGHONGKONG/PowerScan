# ============================================================
# POWERSCAN PHASE A3
# CONTINUOUS FUNCTIONAL SPACE COVERAGE
#
# Objective:
# Determine whether increasing training diversity improves
# generalisation to independently sampled functional parameters.
#
# Completely standalone.
# ============================================================

library(glmnet)
library(RANN)


# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2027

sample_sizes <- c(500, 5000)

training_sizes <- c(100, 500, 1000)

# Extended experiment:
# training_sizes <- c(100, 500, 1000, 5000, 10000)

validation_reps <- 150

test_reps <- 250

noise_levels <- c(0, 0.5)

x_range <- c(0.5, 6)

power_grid <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)

scaling_options <- c(FALSE, TRUE)

run_full_direct_lr <- TRUE

max_train <- max(training_sizes)

experiment_start <- Sys.time()


# ============================================================
# 2. FUNCTIONAL FAMILIES
# ============================================================

families <- c(
  "F0_None",
  "F1_Power",
  "F2_Logarithmic",
  "F3_Exponential",
  "F4_Trigonometric",
  "F5_Saturation",
  "F6_Sigmoid",
  "F7_Localised",
  "F8_Threshold"
)

n_families <- length(families)

non_null_families <- families[-1]

spec <- function(family, fn, ...) {
  
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}


# ============================================================
# 3. FUNCTION LIBRARY
#
# The parameter vectors define the original direct-fitting
# grids and the bounds of continuous parameter sampling.
# ============================================================

function_library <- list(
  
  # ----------------------------------------------------------
  # POWER AND POLYNOMIAL
  # ----------------------------------------------------------
  
  positive_power = spec(
    "F1_Power",
    function(x, p) x^p,
    p = c(0.25, 0.5, 1, 1.5, 2, 3, 4)
  ),
  
  negative_power = spec(
    "F1_Power",
    function(x, p) x^(-p),
    p = c(0.5, 1, 1.5, 2, 3)
  ),
  
  shifted_quadratic = spec(
    "F1_Power",
    function(x, c) (x - c)^2,
    c = c(1, 2, 3, 4, 5)
  ),
  
  mixed_polynomial = spec(
    "F1_Power",
    function(x, a) {
      z <- x / 6
      z + a * z^3
    },
    a = c(0.5, 1, 2, 4, 6)
  ),
  
  
  # ----------------------------------------------------------
  # LOGARITHMIC
  # ----------------------------------------------------------
  
  logarithmic = spec(
    "F2_Logarithmic",
    function(x, c) log(x + c),
    c = c(0, 0.25, 0.75, 1.5, 3)
  ),
  
  
  # ----------------------------------------------------------
  # EXPONENTIAL
  # ----------------------------------------------------------
  
  exponential_growth = spec(
    "F3_Exponential",
    function(x, k) exp(k * x),
    k = c(0.1, 0.3, 0.5, 1, 1.5, 2)
  ),
  
  exponential_decay = spec(
    "F3_Exponential",
    function(x, k) exp(-k * x),
    k = c(0.1, 0.3, 0.5, 1, 1.5, 2)
  ),
  
  
  # ----------------------------------------------------------
  # TRIGONOMETRIC
  # ----------------------------------------------------------
  
  periodic = spec(
    "F4_Trigonometric",
    function(x, k, phi) sin(k * x + phi),
    k = c(0.5, 1, 1.5, 2.5, 3.5, 4.5),
    phi = c(0, pi/4, pi/2, 3*pi/4)
  ),
  
  
  # ----------------------------------------------------------
  # SATURATION
  # ----------------------------------------------------------
  
  saturation = spec(
    "F5_Saturation",
    function(x, p, c) {
      x^p / (x^p + c^p)
    },
    p = c(0.4, 0.6, 0.8, 1),
    c = c(0.5, 1.5, 2.5, 4, 6)
  ),
  
  
  # ----------------------------------------------------------
  # SIGMOID
  # ----------------------------------------------------------
  
  sigmoid = spec(
    "F6_Sigmoid",
    function(x, k, c) {
      plogis(k * (x - c))
    },
    k = c(1, 2, 3.5, 5),
    c = c(1.25, 2.5, 3.75, 5)
  ),
  
  
  # ----------------------------------------------------------
  # LOCALISED
  # ----------------------------------------------------------
  
  gaussian_peak = spec(
    "F7_Localised",
    function(x, c, s) {
      exp(-(x - c)^2 / (2 * s^2))
    },
    c = c(1.25, 2.5, 3.75, 5),
    s = c(0.25, 0.5, 1, 1.5)
  ),
  
  
  # ----------------------------------------------------------
  # THRESHOLD
  # ----------------------------------------------------------
  
  hinge = spec(
    "F8_Threshold",
    function(x, c) pmax(0, x - c),
    c = c(1.5, 2, 3, 4, 4.75)
  ),
  
  discontinuity = spec(
    "F8_Threshold",
    function(x, c) as.numeric(x > c),
    c = c(1.5, 2, 3, 4, 4.75)
  )
)


# ============================================================
# 4. ORGANISE FUNCTIONAL FAMILIES
# ============================================================

family_specs <- split(
  
  names(function_library),
  
  vapply(
    function_library,
    function(s) s$family,
    character(1)
  )
)


# ============================================================
# 5. CONTINUOUS PARAMETER SAMPLING
#
# Unlike A2, parameters are not sampled from a discrete grid.
# Every dataset receives continuously randomised parameters.
# ============================================================

generate_signal <- function(x, family) {
  
  # Null class: pure independent noise.
  #
  # This class remains random even in the noiseless experiment,
  # because a constant response has undefined ordinary R2.
  
  if (family == "F0_None") {
    
    return(
      sample(
        c(-1, 1),
        length(x),
        replace = TRUE
      )
    )
  }
  
  
  # Choose a subtype within the family
  
  candidates <- family_specs[[family]]
  
  chosen <- candidates[
    sample.int(length(candidates), 1)
  ]
  
  s <- function_library[[chosen]]
  
  
  # Continuously sample every parameter
  
  parameters <- lapply(
    
    s$parameters,
    
    function(values) {
      
      runif(
        1,
        min(values),
        max(values)
      )
    }
  )
  
  
  # Periodic phase covers the complete cycle
  
  if (chosen == "periodic") {
    
    parameters$phi <- runif(
      1, 0, 2 * pi
    )
  }
  
  
  # Evaluate the true function
  
  mu <- do.call(
    s$fn,
    c(
      list(x = x),
      parameters
    )
  )
  
  
  # Standardise signal
  
  signal_sd <- sd(mu)
  
  if (
    !is.finite(signal_sd) ||
    signal_sd < 1e-12
  ) {
    
    stop(
      paste(
        "Degenerate signal:",
        chosen
      )
    )
  }
  
  mu <- (mu - mean(mu)) / signal_sd
  
  return(mu)
}


# ============================================================
# 6. BUILD DIRECT-FITTING PARAMETER LIBRARY
#
# Preserve the dense grid-search baseline from A2.
# ============================================================

dense_grid <- function(values) {
  
  values <- sort(unique(values))
  
  lower <- head(values, -1)
  
  upper <- tail(values, -1)
  
  sort(unique(c(
    
    values,
    
    lower + (upper - lower) / 3,
    
    lower + 2 * (upper - lower) / 3
  )))
}


direct_templates <- list()

counter <- 0

for (name in names(function_library)) {
  
  s <- function_library[[name]]
  
  grids <- lapply(
    s$parameters,
    dense_grid
  )
  
  
  # For R2, phases differing by pi are equivalent.
  #
  # Spread the same number of phase templates evenly over
  # [0, pi) to cover the entire distinct periodic space.
  
  if (name == "periodic") {
    
    m <- length(grids$phi)
    
    grids$phi <- seq(
      0,
      pi,
      length.out = m + 1
    )[seq_len(m)]
  }
  
  parameter_grid <- do.call(
    
    expand.grid,
    
    c(
      grids,
      list(
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
      )
    )
  )
  
  for (j in seq_len(nrow(parameter_grid))) {
    
    counter <- counter + 1
    
    direct_templates[[counter]] <- list(
      
      name = name,
      
      family = s$family,
      
      fn = s$fn,
      
      parameters = as.list(
        parameter_grid[j, , drop = FALSE]
      )
    )
  }
}


template_families <- vapply(
  direct_templates,
  function(t) t$family,
  character(1)
)

family_cols <- lapply(
  
  non_null_families,
  
  function(family) {
    
    which(
      template_families == family
    )
  }
)

names(family_cols) <- non_null_families

n_direct <- length(direct_templates)

cat("\nDIRECT TEMPLATES:", n_direct, "\n")

cat("POWERSCAN FEATURES:", length(power_grid), "\n")

cat("\nTemplates by family:\n")

print(table(template_families))


# ============================================================
# 7. FAST MATRIX NORMALISATION
#
# Centre columns and normalise their Euclidean norms.
# Cross-products then equal Pearson correlations.
# ============================================================

normalise_columns <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M,
    2,
    colMeans(M),
    "-"
  )
  
  norms <- sqrt(colSums(M^2))
  
  invalid <- norms < 1e-12
  
  norms[invalid] <- 1
  
  M <- sweep(
    M,
    2,
    norms,
    "/"
  )
  
  if (any(invalid)) {
    
    M[, invalid] <- 0
  }
  
  M
}


# ============================================================
# 8. POWERSCAN ENGINE
#
# One term, step 1, R2 only.
# ============================================================

power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
    
    return(log(x))
  }
  
  expm1(p * log(x)) / p
}


powerscan <- function(x, Y_normalised) {
  
  Z <- vapply(
    
    power_grid,
    
    function(p) {
      
      power_transform(x, p)
    },
    
    numeric(length(x))
  )
  
  Z <- normalise_columns(Z)
  
  R2 <- crossprod(
    Y_normalised,
    Z
  )^2
  
  pmin(R2, 1)
}


# ============================================================
# 9. DIRECT FITTING ENGINE
# ============================================================

direct_fitting <- function(x, Y_normalised) {
  
  F <- vapply(
    
    direct_templates,
    
    function(t) {
      
      do.call(
        t$fn,
        c(
          list(x = x),
          t$parameters
        )
      )
    },
    
    numeric(length(x))
  )
  
  F <- normalise_columns(F)
  
  R2 <- crossprod(
    Y_normalised,
    F
  )^2
  
  pmin(R2, 1)
}


# ============================================================
# 10. DIRECT FAMILY SCORES
#
# One maximum R2 per family.
# ============================================================

get_family_scores <- function(R2) {
  
  result <- vapply(
    
    family_cols,
    
    function(cols) {
      
      apply(
        R2[, cols, drop = FALSE],
        1,
        max
      )
    },
    
    numeric(nrow(R2))
  )
  
  colnames(result) <- non_null_families
  
  result
}


# ============================================================
# 11. GENERATE COMPLETE FEATURE POOLS
#
# For each X sample, generate all nine functional families.
#
# The noisy and noiseless versions share the same underlying
# functions and predictor observations.
#
# Raw observations are discarded after feature extraction.
# ============================================================

generate_feature_pool <- function(n) {
  
  split_sizes <- c(
    
    train = max_train,
    
    validation = validation_reps,
    
    test = test_reps
  )
  
  total_reps <- sum(split_sizes)
  
  total_rows <- total_reps * n_families
  
  n_noise <- length(noise_levels)
  
  
  # ----------------------------------------------------------
  # Metadata
  # ----------------------------------------------------------
  
  labels <- rep(
    families,
    times = total_reps
  )
  
  groups <- rep(
    seq_len(total_reps),
    each = n_families
  )
  
  split_group <- rep(
    names(split_sizes),
    times = split_sizes
  )
  
  split <- rep(
    split_group,
    each = n_families
  )
  
  
  # ----------------------------------------------------------
  # Allocate feature arrays
  #
  # Dimensions:
  # dataset x feature x noise condition
  # ----------------------------------------------------------
  
  P <- array(
    
    NA_real_,
    
    dim = c(
      total_rows,
      length(power_grid),
      n_noise
    )
  )
  
  D8 <- array(
    
    NA_real_,
    
    dim = c(
      total_rows,
      length(non_null_families),
      n_noise
    )
  )
  
  D619 <- NULL
  
  if (run_full_direct_lr) {
    
    D619 <- array(
      
      NA_real_,
      
      dim = c(
        total_rows,
        n_direct,
        n_noise
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # Timings
  # ----------------------------------------------------------
  
  power_time <- 0
  
  direct_time <- 0
  
  group_counter <- 0
  
  
  # Independent random seeds for each data split.
  #
  # Increasing max_train will not change validation or test
  # datasets.
  
  split_seeds <- c(
    
    train = seed + n * 10 + 1,
    
    validation = seed + n * 10 + 2,
    
    test = seed + n * 10 + 3
  )
  
  
  # ----------------------------------------------------------
  # Generate datasets
  # ----------------------------------------------------------
  
  for (split_name in names(split_sizes)) {
    
    set.seed(split_seeds[[split_name]])
    
    reps <- split_sizes[[split_name]]
    
    cat(
      "\nGenerating", split_name,
      "| n =", n,
      "| Repetitions =", reps,
      "\n"
    )
    
    for (r in seq_len(reps)) {
      
      group_counter <- group_counter + 1
      
      
      # Random predictor observations
      
      x <- runif(
        n,
        x_range[1],
        x_range[2]
      )
      
      
      # Generate the underlying functions
      
      MU <- vapply(
        
        families,
        
        function(family) {
          
          generate_signal(
            x,
            family
          )
        },
        
        numeric(n)
      )
      
      
      # Constant-magnitude independent noise
      
      E <- matrix(
        
        sample(
          c(-1, 1),
          n * n_families,
          replace = TRUE
        ),
        
        nrow = n,
        
        ncol = n_families
      )
      
      
      # The null class already consists of pure noise.
      
      E[, 1] <- 0
      
      
      # ------------------------------------------------------
      # Combine response matrices for all noise conditions.
      #
      # This lets us calculate transformation matrices only
      # once for the noisy and noiseless experiments.
      # ------------------------------------------------------
      
      Y_list <- lapply(
        
        noise_levels,
        
        function(noise) {
          
          MU + noise * E
        }
      )
      
      Y_all <- do.call(
        cbind,
        Y_list
      )
      
      stopifnot(
        all(is.finite(Y_all)),
        all(apply(Y_all, 2, sd) > 1e-12)
      )
      
      Y_normalised <- normalise_columns(
        Y_all
      )
      
      
      # ------------------------------------------------------
      # PowerScan
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      P_all <- powerscan(
        x,
        Y_normalised
      )
      
      power_time <- power_time +
        proc.time()[3] - start
      
      
      # ------------------------------------------------------
      # Direct fitting
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      D_all <- direct_fitting(
        x,
        Y_normalised
      )
      
      D_family <- get_family_scores(
        D_all
      )
      
      direct_time <- direct_time +
        proc.time()[3] - start
      
      
      # ------------------------------------------------------
      # Store features
      # ------------------------------------------------------
      
      dataset_rows <- (
        (group_counter - 1) * n_families + 1
      ):(
        group_counter * n_families
      )
      
      for (j in seq_along(noise_levels)) {
        
        response_rows <- (
          (j - 1) * n_families + 1
        ):(
          j * n_families
        )
        
        P[dataset_rows, , j] <-
          P_all[response_rows, , drop = FALSE]
        
        D8[dataset_rows, , j] <-
          D_family[response_rows, , drop = FALSE]
        
        if (run_full_direct_lr) {
          
          D619[dataset_rows, , j] <-
            D_all[response_rows, , drop = FALSE]
        }
      }
      
      
      # ------------------------------------------------------
      # Progress
      # ------------------------------------------------------
      
      if (
        r %% 100 == 0 ||
        r == reps
      ) {
        
        cat(
          split_name,
          "| n =", n,
          "|", r, "/", reps,
          "\n"
        )
      }
    }
  }
  
  
  # ----------------------------------------------------------
  # Sanity checks
  # ----------------------------------------------------------
  
  stopifnot(
    all(is.finite(P)),
    all(is.finite(D8))
  )
  
  if (run_full_direct_lr) {
    
    stopifnot(
      all(is.finite(D619))
    )
  }
  
  list(
    
    labels = labels,
    
    groups = groups,
    
    split = split,
    
    power = P,
    
    direct_family = D8,
    
    direct_full = D619,
    
    power_time = power_time,
    
    direct_time = direct_time
  )
}


# ============================================================
# 12. SCALING USING TRAINING DATA ONLY
# ============================================================

scale_features <- function(
    X_train,
    X_new
) {
  
  centre <- colMeans(X_train)
  
  spread <- apply(X_train, 2, sd)
  
  spread[spread < 1e-12] <- 1
  
  sweep(
    sweep(X_new, 2, centre, "-"),
    2,
    spread,
    "/"
  )
}


# ============================================================
# 13. FAST KNN VOTING
#
# Search for max(K) neighbours only once.
# Reuse those neighbours for all smaller K values.
# ============================================================

knn_vote <- function(
    neighbour_indices,
    y_train,
    ks
) {
  
  neighbour_indices <- as.matrix(
    neighbour_indices
  )
  
  ks <- sort(unique(ks))
  
  n_query <- nrow(neighbour_indices)
  
  train_ids <- match(
    y_train,
    families
  )
  
  votes <- matrix(
    
    0L,
    
    nrow = n_query,
    
    ncol = n_families
  )
  
  predictions <- matrix(
    
    NA_character_,
    
    nrow = n_query,
    
    ncol = length(ks)
  )
  
  colnames(predictions) <- as.character(ks)
  
  query_rows <- seq_len(n_query)
  
  for (j in seq_len(max(ks))) {
    
    neighbour_classes <- train_ids[
      neighbour_indices[, j]
    ]
    
    positions <- cbind(
      query_rows,
      neighbour_classes
    )
    
    votes[positions] <-
      votes[positions] + 1L
    
    if (j %in% ks) {
      
      predictions[, as.character(j)] <-
        families[
          max.col(
            votes,
            ties.method = "first"
          )
        ]
    }
  }
  
  predictions
}


# ============================================================
# 14. TUNED KNN CLASSIFIER
#
# Select K and scaling on the independent validation set.
# Evaluate the selected configuration on the test set.
# ============================================================

run_tuned_knn <- function(
    X_train,
    y_train,
    X_val,
    y_val,
    X_test
) {
  
  best_accuracy <- -Inf
  
  best_k <- NA_integer_
  
  best_scaled <- FALSE
  
  valid_ks <- k_values[
    k_values <= nrow(X_train)
  ]
  
  
  # ----------------------------------------------------------
  # Validation
  # ----------------------------------------------------------
  
  for (scaled in scaling_options) {
    
    if (scaled) {
      
      train <- scale_features(
        X_train,
        X_train
      )
      
      validation <- scale_features(
        X_train,
        X_val
      )
      
    } else {
      
      train <- X_train
      
      validation <- X_val
    }
    
    
    # Exact nearest-neighbour search
    
    nn <- RANN::nn2(
      
      data = train,
      
      query = validation,
      
      k = max(valid_ks),
      
      eps = 0
    )
    
    
    # Evaluate every candidate K
    
    pred <- knn_vote(
      nn$nn.idx,
      y_train,
      valid_ks
    )
    
    accuracy <- colMeans(
      pred == y_val
    )
    
    best_index <- which.max(accuracy)
    
    if (accuracy[best_index] > best_accuracy) {
      
      best_accuracy <- accuracy[best_index]
      
      best_k <- valid_ks[best_index]
      
      best_scaled <- scaled
    }
  }
  
  
  # ----------------------------------------------------------
  # Final testing
  # ----------------------------------------------------------
  
  if (best_scaled) {
    
    train <- scale_features(
      X_train,
      X_train
    )
    
    test <- scale_features(
      X_train,
      X_test
    )
    
  } else {
    
    train <- X_train
    
    test <- X_test
  }
  
  nn_test <- RANN::nn2(
    
    data = train,
    
    query = test,
    
    k = best_k,
    
    eps = 0
  )
  
  predicted <- knn_vote(
    
    nn_test$nn.idx,
    
    y_train,
    
    best_k
  )
  
  list(
    
    prediction = as.character(predicted),
    
    validation_accuracy = best_accuracy,
    
    k = best_k,
    
    scaled = best_scaled,
    
    lambda = NA_real_
  )
}


# ============================================================
# 15. RIDGE MULTINOMIAL LOGISTIC REGRESSION
#
# Fit the regularisation path once.
# Select lambda using independent validation accuracy.
# ============================================================

run_logistic <- function(
    X_train,
    y_train,
    X_val,
    y_val,
    X_test
) {
  
  fit <- glmnet(
    
    x = as.matrix(X_train),
    
    y = factor(
      y_train,
      levels = families
    ),
    
    family = "multinomial",
    
    alpha = 0,
    
    standardize = TRUE,
    
    nlambda = 40,
    
    maxit = 100000
  )
  
  
  # Predict all validation observations across lambda values
  
  val_predictions <- predict(
    
    fit,
    
    newx = as.matrix(X_val),
    
    type = "class"
  )
  
  val_predictions <- matrix(
    
    as.character(val_predictions),
    
    nrow = nrow(X_val)
  )
  
  val_accuracy <- colMeans(
    val_predictions == y_val
  )
  
  best_index <- which.max(
    val_accuracy
  )
  
  best_lambda <- fit$lambda[
    best_index
  ]
  
  
  # Final test prediction
  
  predicted <- predict(
    
    fit,
    
    newx = as.matrix(X_test),
    
    s = best_lambda,
    
    type = "class"
  )
  
  list(
    
    prediction = as.character(predicted),
    
    validation_accuracy = val_accuracy[best_index],
    
    k = NA_integer_,
    
    scaled = TRUE,
    
    lambda = best_lambda
  )
}


# ============================================================
# 16. DIRECT MAXIMUM R2 CLASSIFIER
#
# Choose the family with the largest R2.
# Calibrate the null-class threshold on validation data.
# ============================================================

run_direct_max <- function(
    X_val,
    y_val,
    X_test
) {
  
  val_best <- non_null_families[
    max.col(
      X_val,
      ties.method = "first"
    )
  ]
  
  val_max <- apply(
    X_val,
    1,
    max
  )
  
  thresholds <- sort(unique(c(
    
    0,
    
    val_max,
    
    1
  )))
  
  val_accuracy <- vapply(
    
    thresholds,
    
    function(threshold) {
      
      predicted <- ifelse(
        
        val_max <= threshold,
        
        "F0_None",
        
        val_best
      )
      
      mean(predicted == y_val)
    },
    
    numeric(1)
  )
  
  best_index <- which.max(
    val_accuracy
  )
  
  threshold <- thresholds[
    best_index
  ]
  
  test_best <- non_null_families[
    max.col(
      X_test,
      ties.method = "first"
    )
  ]
  
  test_max <- apply(
    X_test,
    1,
    max
  )
  
  predicted <- ifelse(
    
    test_max <= threshold,
    
    "F0_None",
    
    test_best
  )
  
  list(
    
    prediction = predicted,
    
    validation_accuracy = val_accuracy[best_index],
    
    k = NA_integer_,
    
    scaled = NA,
    
    lambda = NA_real_
  )
}


# ============================================================
# 17. EVALUATION METRICS
# ============================================================

macro_f1 <- function(actual, predicted) {
  
  cm <- table(
    
    factor(
      actual,
      levels = families
    ),
    
    factor(
      predicted,
      levels = families
    )
  )
  
  precision <- diag(cm) /
    pmax(colSums(cm), 1)
  
  recall <- diag(cm) /
    pmax(rowSums(cm), 1)
  
  f1 <- 2 * precision * recall /
    pmax(precision + recall, 1e-12)
  
  mean(f1)
}


# ============================================================
# 18. RESULTS STORAGE
# ============================================================

results <- list()

predictions <- list()

timings <- list()

counter <- 0


record_result <- function(
    n,
    noise,
    training_size,
    method,
    feature_count,
    actual,
    fit,
    elapsed
) {
  
  counter <<- counter + 1
  
  accuracy <- mean(
    actual == fit$prediction
  )
  
  results[[counter]] <<- data.frame(
    
    n = n,
    
    noise = noise,
    
    training_per_family = training_size,
    
    total_training = training_size * n_families,
    
    method = method,
    
    features = feature_count,
    
    validation_accuracy = fit$validation_accuracy,
    
    accuracy = accuracy,
    
    macro_F1 = macro_f1(
      actual,
      fit$prediction
    ),
    
    k = fit$k,
    
    scaled = fit$scaled,
    
    lambda = fit$lambda,
    
    seconds = elapsed
  )
  
  predictions[[counter]] <<- data.frame(
    
    n = n,
    
    noise = noise,
    
    training_per_family = training_size,
    
    method = method,
    
    actual = actual,
    
    predicted = fit$prediction
  )
  
  cat(
    
    sprintf("%-20s", method),
    
    "| Val:",
    
    sprintf(
      "%6.2f%%",
      100 * fit$validation_accuracy
    ),
    
    "| Test:",
    
    sprintf(
      "%6.2f%%",
      100 * accuracy
    ),
    
    "| Seconds:",
    
    round(elapsed, 3),
    
    "\n"
  )
  
  if (!is.na(fit$k)) {
    
    cat(
      "  Selected K =", fit$k,
      "| Scaled =", fit$scaled,
      "\n"
    )
  }
}


# ============================================================
# 19. RUN COMPLETE EXPERIMENT
# ============================================================

for (n in sample_sizes) {
  
  cat("\n========================================\n")
  cat("GENERATING FEATURE POOL: n =", n, "\n")
  cat("========================================\n")
  
  pool_start <- Sys.time()
  
  dat <- generate_feature_pool(n)
  
  cat("\nFeature pool generated.\n")
  
  print(Sys.time() - pool_start)
  
  
  # ----------------------------------------------------------
  # Fixed validation and test sets
  # ----------------------------------------------------------
  
  val_idx <- which(
    dat$split == "validation"
  )
  
  test_idx <- which(
    dat$split == "test"
  )
  
  y_val <- dat$labels[val_idx]
  
  y_test <- dat$labels[test_idx]
  
  
  # ----------------------------------------------------------
  # Record extraction times
  # ----------------------------------------------------------
  
  timings[[as.character(n)]] <- data.frame(
    
    n = n,
    
    datasets_per_noise = length(dat$labels),
    
    noise_conditions = length(noise_levels),
    
    PowerScan_seconds = dat$power_time,
    
    Direct_seconds = dat$direct_time,
    
    speed_ratio = dat$direct_time /
      max(dat$power_time, 1e-10)
  )
  
  
  # ----------------------------------------------------------
  # Iterate through noise conditions
  # ----------------------------------------------------------
  
  for (noise_index in seq_along(noise_levels)) {
    
    noise <- noise_levels[noise_index]
    
    
    # Extract matrices for current noise condition
    
    P <- dat$power[, , noise_index]
    
    D8 <- dat$direct_family[, , noise_index]
    
    D619 <- NULL
    
    if (run_full_direct_lr) {
      
      D619 <- dat$direct_full[, , noise_index]
    }
    
    
    # --------------------------------------------------------
    # Direct maximum R2 requires no training library.
    #
    # Its validation-calibrated threshold remains identical
    # across all training sizes.
    # --------------------------------------------------------
    
    start <- proc.time()[3]
    
    direct_max_fit <- run_direct_max(
      
      X_val = D8[val_idx, , drop = FALSE],
      
      y_val = y_val,
      
      X_test = D8[test_idx, , drop = FALSE]
    )
    
    direct_max_time <- proc.time()[3] - start
    
    
    # --------------------------------------------------------
    # Learning curve
    # --------------------------------------------------------
    
    for (training_size in training_sizes) {
      
      cat("\n========================================\n")
      
      cat(
        "n =", n,
        "| Noise =", noise,
        "| Training per family =", training_size,
        "\n"
      )
      
      cat("========================================\n")
      
      
      # Nested training subset
      
      train_idx <- which(
        
        dat$split == "train" &
          
          dat$groups <= training_size
      )
      
      y_train <- dat$labels[train_idx]
      
      stopifnot(
        
        length(train_idx) ==
          training_size * n_families
      )
      
      
      # ------------------------------------------------------
      # METHOD 1: POWERSCAN + KNN
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      fit <- run_tuned_knn(
        
        X_train = P[train_idx, , drop = FALSE],
        
        y_train = y_train,
        
        X_val = P[val_idx, , drop = FALSE],
        
        y_val = y_val,
        
        X_test = P[test_idx, , drop = FALSE]
      )
      
      record_result(
        
        n,
        noise,
        training_size,
        
        "PS_KNN",
        
        ncol(P),
        
        y_test,
        
        fit,
        
        proc.time()[3] - start
      )
      
      
      # ------------------------------------------------------
      # METHOD 2: POWERSCAN + LOGISTIC REGRESSION
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      fit <- run_logistic(
        
        X_train = P[train_idx, , drop = FALSE],
        
        y_train = y_train,
        
        X_val = P[val_idx, , drop = FALSE],
        
        y_val = y_val,
        
        X_test = P[test_idx, , drop = FALSE]
      )
      
      record_result(
        
        n,
        noise,
        training_size,
        
        "PS_LR",
        
        ncol(P),
        
        y_test,
        
        fit,
        
        proc.time()[3] - start
      )
      
      
      # ------------------------------------------------------
      # METHOD 3: DIRECT FAMILY SCORES + KNN
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      fit <- run_tuned_knn(
        
        X_train = D8[train_idx, , drop = FALSE],
        
        y_train = y_train,
        
        X_val = D8[val_idx, , drop = FALSE],
        
        y_val = y_val,
        
        X_test = D8[test_idx, , drop = FALSE]
      )
      
      record_result(
        
        n,
        noise,
        training_size,
        
        "Direct8_KNN",
        
        ncol(D8),
        
        y_test,
        
        fit,
        
        proc.time()[3] - start
      )
      
      
      # ------------------------------------------------------
      # METHOD 4: DIRECT FAMILY SCORES + LOGISTIC
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      fit <- run_logistic(
        
        X_train = D8[train_idx, , drop = FALSE],
        
        y_train = y_train,
        
        X_val = D8[val_idx, , drop = FALSE],
        
        y_val = y_val,
        
        X_test = D8[test_idx, , drop = FALSE]
      )
      
      record_result(
        
        n,
        noise,
        training_size,
        
        "Direct8_LR",
        
        ncol(D8),
        
        y_test,
        
        fit,
        
        proc.time()[3] - start
      )
      
      
      # ------------------------------------------------------
      # METHOD 5: FULL DIRECT LIBRARY + LOGISTIC
      # ------------------------------------------------------
      
      if (run_full_direct_lr) {
        
        start <- proc.time()[3]
        
        fit <- run_logistic(
          
          X_train = D619[train_idx, , drop = FALSE],
          
          y_train = y_train,
          
          X_val = D619[val_idx, , drop = FALSE],
          
          y_val = y_val,
          
          X_test = D619[test_idx, , drop = FALSE]
        )
        
        record_result(
          
          n,
          noise,
          training_size,
          
          "Direct619_LR",
          
          ncol(D619),
          
          y_test,
          
          fit,
          
          proc.time()[3] - start
        )
      }
      
      
      # ------------------------------------------------------
      # METHOD 6: DIRECT MAXIMUM R2
      # ------------------------------------------------------
      
      record_result(
        
        n,
        noise,
        training_size,
        
        "Direct_Max",
        
        ncol(D8),
        
        y_test,
        
        direct_max_fit,
        
        direct_max_time
      )
    }
  }
  
  
  # Release memory before the next sample size
  
  rm(dat, P, D8, D619)
  
  invisible(gc())
}


# ============================================================
# 20. COMBINE RESULTS
# ============================================================

results_df <- do.call(
  rbind,
  results
)

predictions_df <- do.call(
  rbind,
  predictions
)

timing_df <- do.call(
  rbind,
  timings
)

rownames(results_df) <- NULL

rownames(predictions_df) <- NULL

rownames(timing_df) <- NULL


# ============================================================
# 21. MAIN LEARNING CURVE TABLE
# ============================================================

learning_curve <- reshape(
  
  results_df[, c(
    
    "n",
    
    "noise",
    
    "training_per_family",
    
    "method",
    
    "accuracy"
  )],
  
  idvar = c(
    
    "n",
    
    "noise",
    
    "training_per_family"
  ),
  
  timevar = "method",
  
  direction = "wide"
)

accuracy_columns <- grep(
  
  "^accuracy\\.",
  
  names(learning_curve),
  
  value = TRUE
)

learning_curve[accuracy_columns] <-
  lapply(
    
    learning_curve[accuracy_columns],
    
    function(x) {
      
      round(100 * x, 2)
    }
  )

names(learning_curve) <- sub(
  
  "^accuracy\\.",
  
  "",
  
  names(learning_curve)
)

learning_curve <- learning_curve[
  
  order(
    
    learning_curve$n,
    
    learning_curve$noise,
    
    learning_curve$training_per_family
  ),
  
]


cat("\n========================================\n")

cat("MAIN LEARNING CURVE - ACCURACY (%)\n")

cat("========================================\n\n")

print(
  
  learning_curve,
  
  row.names = FALSE
)


# ============================================================
# 22. POWERSCAN VS DIRECT FITTING
# ============================================================

ps_comparison <- learning_curve

ps_comparison$PS_Best <- pmax(
  
  ps_comparison$PS_KNN,
  
  ps_comparison$PS_LR
)

ps_comparison$Direct_Advantage <- round(
  
  ps_comparison$Direct_Max -
    
    ps_comparison$PS_Best,
  
  2
)

cat("\n========================================\n")

cat("POWERSCAN VS DIRECT MAXIMUM R2\n")

cat("========================================\n\n")

print(
  
  ps_comparison[, c(
    
    "n",
    
    "noise",
    
    "training_per_family",
    
    "PS_KNN",
    
    "PS_LR",
    
    "Direct_Max",
    
    "Direct_Advantage"
  )],
  
  row.names = FALSE
)


# ============================================================
# 23. MEASURE LEARNING CURVE IMPROVEMENT
#
# Compare the largest training set against the smallest.
# ============================================================

small <- results_df[
  
  results_df$training_per_family ==
    min(training_sizes),
  
  c("n", "noise", "method", "accuracy")
]

large <- results_df[
  
  results_df$training_per_family ==
    max(training_sizes),
  
  c("n", "noise", "method", "accuracy")
]

learning_gain <- merge(
  
  small,
  
  large,
  
  by = c(
    "n",
    "noise",
    "method"
  ),
  
  suffixes = c(
    "_small",
    "_large"
  )
)

learning_gain$gain_pp <- round(
  
  100 * (
    
    learning_gain$accuracy_large -
      
      learning_gain$accuracy_small
  ),
  
  2
)

learning_gain$accuracy_small <- round(
  
  100 * learning_gain$accuracy_small,
  
  2
)

learning_gain$accuracy_large <- round(
  
  100 * learning_gain$accuracy_large,
  
  2
)

learning_gain <- learning_gain[
  
  order(
    
    learning_gain$n,
    
    learning_gain$noise,
    
    -learning_gain$gain_pp
  ),
  
]

cat("\n========================================\n")

cat("IMPROVEMENT FROM MORE TRAINING DATA\n")

cat("========================================\n\n")

print(
  
  learning_gain,
  
  row.names = FALSE
)


# ============================================================
# 24. NOISE SENSITIVITY
#
# Compare noiseless and noisy data at maximum training size.
# ============================================================

largest_results <- results_df[
  
  results_df$training_per_family ==
    max(training_sizes),
  
]

noise_comparison <- reshape(
  
  largest_results[, c(
    
    "n",
    
    "noise",
    
    "method",
    
    "accuracy"
  )],
  
  idvar = c("n", "method"),
  
  timevar = "noise",
  
  direction = "wide"
)

noise_columns <- grep(
  
  "^accuracy\\.",
  
  names(noise_comparison),
  
  value = TRUE
)

noise_comparison[noise_columns] <-
  lapply(
    
    noise_comparison[noise_columns],
    
    function(x) {
      
      round(100 * x, 2)
    }
  )

cat("\n========================================\n")

cat("NOISE SENSITIVITY AT MAX TRAINING SIZE\n")

cat("========================================\n\n")

print(
  
  noise_comparison,
  
  row.names = FALSE
)


# ============================================================
# 25. SELECTED KNN CONFIGURATIONS
# ============================================================

knn_configs <- results_df[
  
  grepl("KNN", results_df$method),
  
  c(
    
    "n",
    
    "noise",
    
    "training_per_family",
    
    "method",
    
    "k",
    
    "scaled",
    
    "validation_accuracy",
    
    "accuracy"
  )
]

knn_configs$validation_accuracy <- round(
  
  100 * knn_configs$validation_accuracy,
  
  2
)

knn_configs$accuracy <- round(
  
  100 * knn_configs$accuracy,
  
  2
)

cat("\n========================================\n")

cat("SELECTED KNN CONFIGURATIONS\n")

cat("========================================\n\n")

print(
  
  knn_configs,
  
  row.names = FALSE
)


# ============================================================
# 26. ACCURACY BY FUNCTIONAL FAMILY
#
# Largest training size only.
# ============================================================

class_predictions <- predictions_df[
  
  predictions_df$training_per_family ==
    max(training_sizes),
  
]

class_predictions$correct <- as.numeric(
  
  class_predictions$actual ==
    class_predictions$predicted
)

class_results <- aggregate(
  
  correct ~ n + noise + method + actual,
  
  data = class_predictions,
  
  FUN = mean
)

class_results$correct <- round(
  
  100 * class_results$correct,
  
  2
)

class_table <- reshape(
  
  class_results,
  
  idvar = c("n", "noise", "method"),
  
  timevar = "actual",
  
  direction = "wide"
)

names(class_table) <- sub(
  
  "^correct\\.",
  
  "",
  
  names(class_table)
)

cat("\n========================================\n")

cat("ACCURACY BY FUNCTIONAL FAMILY (%)\n")

cat("========================================\n\n")

print(
  
  class_table,
  
  row.names = FALSE
)


# ============================================================
# 27. CONFUSION MATRICES
# ============================================================

show_confusion <- function(
    
  method_name = "PS_KNN",
  
  sample_size = max(sample_sizes),
  
  noise_level = 0,
  
  training_size = max(training_sizes)
  
) {
  
  dat <- predictions_df[
    
    predictions_df$method == method_name &
      
      predictions_df$n == sample_size &
      
      predictions_df$noise == noise_level &
      
      predictions_df$training_per_family ==
      training_size,
    
  ]
  
  table(
    
    Actual = factor(
      
      dat$actual,
      
      levels = families
    ),
    
    Predicted = factor(
      
      dat$predicted,
      
      levels = families
    )
  )
}


cat("\n========================================\n")

cat("POWERSCAN KNN: NOISELESS CONFUSION\n")

cat("========================================\n\n")

print(
  
  show_confusion(
    
    method_name = "PS_KNN",
    
    noise_level = 0
  )
)


cat("\n========================================\n")

cat("POWERSCAN KNN: NOISY CONFUSION\n")

cat("========================================\n\n")

print(
  
  show_confusion(
    
    method_name = "PS_KNN",
    
    noise_level = 0.5
  )
)


# ============================================================
# 28. COMPUTATIONAL COST
# ============================================================

cat("\n========================================\n")

cat("FEATURE EXTRACTION COST\n")

cat("========================================\n\n")

print(
  
  timing_df,
  
  row.names = FALSE
)

cat(
  
  "\nTotal PowerScan extraction time:",
  
  round(
    sum(timing_df$PowerScan_seconds),
    3
  ),
  
  "seconds\n"
)

cat(
  
  "Total direct extraction time:",
  
  round(
    sum(timing_df$Direct_seconds),
    3
  ),
  
  "seconds\n"
)

cat(
  
  "Overall feature extraction speed advantage:",
  
  round(
    
    sum(timing_df$Direct_seconds) /
      
      sum(timing_df$PowerScan_seconds),
    
    2
  ),
  
  "times\n"
)


# ============================================================
# 29. FINISH
# ============================================================

cat("\n========================================\n")

cat("PHASE A3 COMPLETED\n")

cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time() - experiment_start)




print(learning_curve, row.names = FALSE)

print(learning_gain, row.names = FALSE)

print(noise_comparison, row.names = FALSE)

print(class_table, row.names = FALSE)

print(timing_df, row.names = FALSE)