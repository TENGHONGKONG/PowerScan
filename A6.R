# ============================================================
# POWERSCAN A6
# STATISTICAL MEASUREMENT BENCHMARK
# ============================================================

library(RANN)

# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2029

sample_sizes <- c(500, 5000)

noise_levels <- c(0, 0.5)

train_reps <- 1000
validation_reps <- 150
test_reps <- 250

x_range <- c(0.5, 6)

power_grid <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)

randomise_direction <- TRUE

experiment_start <- Sys.time()

families <- c(
  "None",
  "Power",
  "Logarithmic",
  "Exponential",
  "Trigonometric",
  "Saturation",
  "Sigmoid",
  "Localised",
  "Threshold"
)

metrics <- c(
  "R2",
  "Signed_r",
  "MAE",
  "Abs_Skewness",
  "Kurtosis",
  "Max_Residual"
)

n_power <- length(power_grid)


# ============================================================
# 2. BENCHMARK CONFIGURATIONS
# ============================================================

configurations <- list(
  
  R2 = "R2",
  
  Signed_r = "Signed_r",
  
  MAE = "MAE",
  
  Abs_Skewness = "Abs_Skewness",
  
  Kurtosis = "Kurtosis",
  
  Max_Residual = "Max_Residual",
  
  R2_MAE = c(
    "R2",
    "MAE"
  ),
  
  R2_ResidualShape = c(
    "R2",
    "Abs_Skewness",
    "Kurtosis"
  ),
  
  All_Unsigned = c(
    "R2",
    "MAE",
    "Abs_Skewness",
    "Kurtosis",
    "Max_Residual"
  )
)


# ============================================================
# 3. CANONICAL FUNCTION LIBRARY
# ============================================================

spec <- function(family, fn, ...) {
  
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}

library_known <- list(
  
  positive_power = spec(
    "Power",
    function(x, p) x^p,
    p = c(0.25, 4)
  ),
  
  negative_power = spec(
    "Power",
    function(x, p) x^(-p),
    p = c(0.5, 3)
  ),
  
  shifted_quadratic = spec(
    "Power",
    function(x, c) (x-c)^2,
    c = c(1, 5)
  ),
  
  mixed_polynomial = spec(
    "Power",
    function(x, a) x/6+a*(x/6)^3,
    a = c(0.5, 6)
  ),
  
  logarithmic = spec(
    "Logarithmic",
    function(x, c) log(x+c),
    c = c(0, 3)
  ),
  
  exponential_growth = spec(
    "Exponential",
    function(x, k) exp(k*x),
    k = c(0.1, 2)
  ),
  
  exponential_decay = spec(
    "Exponential",
    function(x, k) exp(-k*x),
    k = c(0.1, 2)
  ),
  
  periodic = spec(
    "Trigonometric",
    function(x, k, phi) sin(k*x+phi),
    k = c(0.5, 4.5),
    phi = c(0, 2*pi)
  ),
  
  saturation = spec(
    "Saturation",
    function(x, p, c) {
      x^p/(x^p+c^p)
    },
    p = c(0.4, 1),
    c = c(0.5, 6)
  ),
  
  sigmoid = spec(
    "Sigmoid",
    function(x, k, c) {
      plogis(k*(x-c))
    },
    k = c(1, 5),
    c = c(1.25, 5)
  ),
  
  gaussian_peak = spec(
    "Localised",
    function(x, c, s) {
      exp(-(x-c)^2/(2*s^2))
    },
    c = c(1.25, 5),
    s = c(0.25, 1.5)
  ),
  
  hinge = spec(
    "Threshold",
    function(x, c) pmax(0, x-c),
    c = c(1.5, 4.75)
  ),
  
  discontinuity = spec(
    "Threshold",
    function(x, c) as.numeric(x>c),
    c = c(1.5, 4.75)
  )
)

family_specs <- split(
  names(library_known),
  vapply(
    library_known,
    function(s) s$family,
    character(1)
  )
)


# ============================================================
# 4. UNSEEN FUNCTION LIBRARY
#
# Never used for training or validation.
# ============================================================

library_unseen <- list(
  
  Shifted_fractional_power = spec(
    "Power",
    function(x, p, c) (x+c)^p,
    p = c(0.3, 3.5),
    c = c(0.25, 2)
  ),
  
  Generalised_log = spec(
    "Logarithmic",
    function(x, p) log1p(x^p),
    p = c(0.5, 2)
  ),
  
  Warped_exponential = spec(
    "Exponential",
    function(x, k, p) exp(k*x^p),
    k = c(0.1, 0.8),
    p = c(0.5, 2)
  ),
  
  Damped_sine = spec(
    "Trigonometric",
    function(x, a, k, phi) {
      exp(-a*x)*sin(k*x+phi)
    },
    a = c(0.1, 0.8),
    k = c(0.5, 4.5),
    phi = c(0, 2*pi)
  ),
  
  Chirp = spec(
    "Trigonometric",
    function(x, k, phi) sin(k*x^2+phi),
    k = c(0.1, 1),
    phi = c(0, 2*pi)
  ),
  
  Arctangent = spec(
    "Saturation",
    function(x, k) atan(k*x),
    k = c(0.25, 2)
  ),
  
  Gompertz = spec(
    "Sigmoid",
    function(x, k, c) {
      exp(-exp(-k*(x-c)))
    },
    k = c(1, 5),
    c = c(1.25, 5)
  ),
  
  Lorentzian = spec(
    "Localised",
    function(x, k, c) {
      1/(1+k*(x-c)^2)
    },
    k = c(0.5, 8),
    c = c(1.25, 5)
  ),
  
  Smooth_hinge = spec(
    "Threshold",
    function(x, k, c) {
      log1p(exp(k*(x-c)))/k
    },
    k = c(1, 8),
    c = c(1.5, 4.75)
  )
)


# ============================================================
# 5. CONTINUOUS SIGNAL GENERATION
# ============================================================

draw_function <- function(x, s) {
  
  parameters <- lapply(
    s$parameters,
    function(v) runif(1, min(v), max(v))
  )
  
  mu <- do.call(
    s$fn,
    c(list(x = x), parameters)
  )
  
  spread <- sd(mu)
  
  stopifnot(
    all(is.finite(mu)),
    is.finite(spread),
    spread > 1e-12
  )
  
  (mu-mean(mu))/spread
}


generate_known <- function(x, family) {
  
  if (family == "None") {
    return(sample(c(-1, 1), length(x), TRUE))
  }
  
  candidates <- family_specs[[family]]
  
  chosen <- candidates[
    sample.int(length(candidates), 1)
  ]
  
  draw_function(
    x,
    library_known[[chosen]]
  )
}


# ============================================================
# 6. STANDARDISATION
#
# Centre each column and give it unit population variance.
# ============================================================

normalise_rms <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  spread <- sqrt(colMeans(M^2))
  
  stopifnot(
    all(is.finite(spread)),
    all(spread > 1e-12)
  )
  
  sweep(M, 2, spread, "/")
}


# ============================================================
# 7. POWERSCAN TRANSFORMATION MATRIX
# ============================================================

power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}


get_power_matrix <- function(x) {
  
  Z <- vapply(
    
    power_grid,
    
    function(p) {
      power_transform(x, p)
    },
    
    numeric(length(x))
  )
  
  normalise_rms(Z)
}


# ============================================================
# 8. FAST MULTI-METRIC POWERSCAN ENGINE
#
# Because X transformations and Y are standardised:
#
# beta_1 = Pearson correlation
#
# fitted = r * Z
#
# residual = Y - fitted
#
# No explicit lm() calls are necessary.
# ============================================================

extract_profiles <- function(Y, Z) {
  
  Y <- normalise_rms(Y)
  
  n <- nrow(Y)
  
  m <- ncol(Y)
  
  q <- ncol(Z)
  
  output <- array(
    
    NA_real_,
    
    dim = c(
      m,
      q,
      length(metrics)
    ),
    
    dimnames = list(
      NULL,
      NULL,
      metrics
    )
  )
  
  
  # Calculate all correlations at once
  
  R <- crossprod(Y, Z)/n
  
  R <- pmin(pmax(R, -1), 1)
  
  output[, , "R2"] <- R^2
  
  output[, , "Signed_r"] <- R
  
  
  # Calculate residual-based features
  
  for (i in seq_len(m)) {
    
    r <- R[i, ]
    
    fitted <- sweep(
      Z, 2, r, "*"
    )
    
    residuals <- matrix(
      Y[, i],
      nrow = n,
      ncol = q
    ) - fitted
    
    
    # Remove tiny floating-point centring errors
    
    residuals <- sweep(
      residuals,
      2,
      colMeans(residuals),
      "-"
    )
    
    abs_residuals <- abs(residuals)
    
    
    # ------------------------------------------
    # 1. NORMALISED MAE
    #
    # Y already has unit population SD.
    # ------------------------------------------
    
    output[i, , "MAE"] <-
      colMeans(abs_residuals)
    
    
    # ------------------------------------------
    # 2. MAXIMUM ABSOLUTE RESIDUAL
    # ------------------------------------------
    
    output[i, , "Max_Residual"] <-
      apply(abs_residuals, 2, max)
    
    
    # ------------------------------------------
    # 3. RESIDUAL DISTRIBUTION SHAPE
    # ------------------------------------------
    
    residual_variance <-
      colMeans(residuals^2)
    
    valid <- residual_variance > 1e-12
    
    skewness <- numeric(q)
    
    kurtosis <- numeric(q)
    
    
    # Perfectly fitted models have no meaningful
    # residual skewness or kurtosis.
    #
    # We assign zero to these degenerate cases.
    
    if (any(valid)) {
      
      U <- sweep(
        
        residuals[, valid, drop = FALSE],
        
        2,
        
        sqrt(residual_variance[valid]),
        
        "/"
      )
      
      skewness[valid] <-
        abs(colMeans(U^3))
      
      kurtosis[valid] <-
        colMeans(U^4)-3
    }
    
    output[i, , "Abs_Skewness"] <-
      skewness
    
    output[i, , "Kurtosis"] <-
      kurtosis
  }
  
  output
}


# ============================================================
# 9. GENERATE FEATURE POOL
#
# The SAME datasets are used for every measurement.
# Only extracted profiles are stored.
# ============================================================

generate_pool <- function(
    n,
    reps,
    kind,
    rng_seed
) {
  
  if (kind == "known") {
    
    cases <- families
    
    labels <- families
    
  } else {
    
    cases <- names(library_unseen)
    
    labels <- vapply(
      library_unseen,
      function(s) s$family,
      character(1)
    )
  }
  
  m <- length(cases)
  
  # Independent direction randomisation
  
  set.seed(rng_seed + 1000000)
  
  direction <- matrix(
    1,
    nrow = reps,
    ncol = m
  )
  
  if (randomise_direction) {
    
    direction[] <- sample(
      c(-1, 1),
      reps*m,
      replace = TRUE
    )
  }
  
  
  # Generate data independently of the
  # direction-randomisation procedure
  
  set.seed(rng_seed)
  
  features <- array(
    
    NA_real_,
    
    dim = c(
      reps*m,
      n_power,
      length(metrics),
      length(noise_levels)
    ),
    
    dimnames = list(
      NULL,
      NULL,
      metrics,
      NULL
    )
  )
  
  extraction_time <- 0
  
  
  for (r in seq_len(reps)) {
    
    x <- runif(
      n,
      x_range[1],
      x_range[2]
    )
    
    
    if (kind == "known") {
      
      MU <- vapply(
        
        families,
        
        function(family) {
          generate_known(x, family)
        },
        
        numeric(n)
      )
      
    } else {
      
      MU <- vapply(
        
        library_unseen,
        
        function(s) {
          draw_function(x, s)
        },
        
        numeric(n)
      )
    }
    
    
    # Same Rademacher noise model as A3-A5
    
    E <- matrix(
      
      sample(
        c(-1, 1),
        n*m,
        replace = TRUE
      ),
      
      nrow = n,
      
      ncol = m
    )
    
    if (kind == "known") {
      
      # Null class remains pure independent noise
      
      E[, 1] <- 0
    }
    
    
    # Reflect the entire relationship when required
    
    MU <- sweep(
      MU, 2, direction[r, ], "*"
    )
    
    E <- sweep(
      E, 2, direction[r, ], "*"
    )
    
    
    rows <- ((r-1)*m+1):(r*m)
    
    start <- proc.time()[3]
    
    
    # Compute transformations once
    
    Z <- get_power_matrix(x)
    
    
    for (j in seq_along(noise_levels)) {
      
      sigma <- noise_levels[j]
      
      Y <- MU+sigma*E
      
      block <- extract_profiles(Y, Z)
      
      features[rows, , , j] <- block
      
      
      # Numerical verification against ordinary R2
      
      if (r == 1 && j == 1) {
        
        reference <- cor(Y, Z)^2
        
        stopifnot(
          
          max(abs(
            reference-block[, , "R2"]
          )) < 1e-8
        )
      }
    }
    
    
    extraction_time <- extraction_time +
      proc.time()[3]-start
    
    
    if (r %% 100 == 0 || r == reps) {
      
      cat(
        
        kind,
        
        "| n =", n,
        
        "|", r, "/", reps,
        
        "| Extraction seconds:",
        round(extraction_time, 1),
        
        "\n"
      )
    }
  }
  
  stopifnot(
    all(is.finite(features))
  )
  
  list(
    
    features = features,
    
    labels = rep(labels, reps),
    
    cases = rep(cases, reps),
    
    extraction_time = extraction_time
  )
}


# ============================================================
# 10. BUILD A SELECTED FINGERPRINT
# ============================================================

get_feature_matrix <- function(
    pool,
    selected_metrics,
    noise_index
) {
  
  matrices <- lapply(
    
    selected_metrics,
    
    function(metric) {
      
      pool$features[
        , , metric, noise_index
      ]
    }
  )
  
  do.call(cbind, matrices)
}


# ============================================================
# 11. KNN VOTING
# ============================================================

knn_vote <- function(
    indices,
    y_train,
    ks
) {
  
  indices <- as.matrix(indices)
  
  ks <- sort(unique(ks))
  
  class_ids <- match(
    y_train,
    families
  )
  
  votes <- matrix(
    
    0L,
    
    nrow(indices),
    
    length(families)
  )
  
  predictions <- matrix(
    
    NA_character_,
    
    nrow(indices),
    
    length(ks),
    
    dimnames = list(
      NULL,
      as.character(ks)
    )
  )
  
  for (j in seq_len(max(ks))) {
    
    positions <- cbind(
      
      seq_len(nrow(indices)),
      
      class_ids[indices[, j]]
    )
    
    votes[positions] <-
      votes[positions]+1L
    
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
# 12. VALIDATION-TUNED KNN
# ============================================================

train_knn <- function(
    X_train,
    y_train,
    X_val,
    y_val
) {
  
  centre <- colMeans(X_train)
  
  spread <- apply(X_train, 2, sd)
  
  spread[spread < 1e-12] <- 1
  
  valid_ks <- k_values[
    k_values <= nrow(X_train)
  ]
  
  standardise <- function(X) {
    
    sweep(
      sweep(X, 2, centre, "-"),
      2, spread, "/"
    )
  }
  
  best_accuracy <- -Inf
  
  best_k <- NA_integer_
  
  best_scaled <- FALSE
  
  
  for (scaled in c(FALSE, TRUE)) {
    
    A <- if (scaled) {
      standardise(X_train)
    } else {
      X_train
    }
    
    B <- if (scaled) {
      standardise(X_val)
    } else {
      X_val
    }
    
    
    nn <- RANN::nn2(
      
      A,
      
      B,
      
      k = max(valid_ks),
      
      eps = 0
    )
    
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
  
  
  X_final <- if (best_scaled) {
    
    standardise(X_train)
    
  } else {
    
    X_train
  }
  
  
  list(
    
    X_train = X_final,
    
    y_train = y_train,
    
    centre = centre,
    
    spread = spread,
    
    k = best_k,
    
    scaled = best_scaled,
    
    validation_accuracy = best_accuracy
  )
}


predict_knn <- function(model, X_test) {
  
  if (model$scaled) {
    
    X_test <- sweep(
      
      sweep(
        X_test, 2, model$centre, "-"
      ),
      
      2,
      
      model$spread,
      
      "/"
    )
  }
  
  nn <- RANN::nn2(
    
    model$X_train,
    
    X_test,
    
    k = model$k,
    
    eps = 0
  )
  
  as.character(
    
    knn_vote(
      
      nn$nn.idx,
      
      model$y_train,
      
      model$k
    )
  )
}


# ============================================================
# 13. MATCHED-FAMILY MACRO ACCURACY
#
# Ordinary and unseen test libraries have different
# family compositions.
#
# Exclude None and weight all eight non-null
# families equally for the generalisation comparison.
# ============================================================

macro_accuracy <- function(
    actual,
    predicted
) {
  
  keep <- actual != "None"
  
  family_accuracy <- tapply(
    
    actual[keep] == predicted[keep],
    
    actual[keep],
    
    mean
  )
  
  mean(family_accuracy)
}


# ============================================================
# 14. MAIN EXPERIMENT
# ============================================================

results <- list()

predictions <- list()

timings <- list()

counter <- 0


for (n in sample_sizes) {
  
  cat("\n====================================\n")
  cat("SAMPLE SIZE:", n, "\n")
  cat("====================================\n")
  
  
  train <- generate_pool(
    
    n,
    train_reps,
    "known",
    seed+n*10+1
  )
  
  validation <- generate_pool(
    
    n,
    validation_reps,
    "known",
    seed+n*10+2
  )
  
  control <- generate_pool(
    
    n,
    test_reps,
    "known",
    seed+n*10+3
  )
  
  unseen <- generate_pool(
    
    n,
    test_reps,
    "unseen",
    seed+n*10+4
  )
  
  
  timings[[as.character(n)]] <- data.frame(
    
    n = n,
    
    train_seconds = train$extraction_time,
    
    validation_seconds =
      validation$extraction_time,
    
    control_seconds = control$extraction_time,
    
    unseen_seconds = unseen$extraction_time
  )
  
  
  for (j in seq_along(noise_levels)) {
    
    noise <- noise_levels[j]
    
    cat("\n------------------------------------\n")
    cat("n =", n, "| Noise =", noise, "\n")
    cat("------------------------------------\n")
    
    
    for (method in names(configurations)) {
      
      start <- proc.time()[3]
      
      selected <- configurations[[method]]
      
      
      # Build each fingerprint
      
      X_train <- get_feature_matrix(
        train, selected, j
      )
      
      X_val <- get_feature_matrix(
        validation, selected, j
      )
      
      X_control <- get_feature_matrix(
        control, selected, j
      )
      
      X_unseen <- get_feature_matrix(
        unseen, selected, j
      )
      
      
      # Train and tune using known functions only
      
      model <- train_knn(
        
        X_train,
        
        train$labels,
        
        X_val,
        
        validation$labels
      )
      
      
      # Evaluate the same frozen classifier
      # on both test libraries
      
      pred_control <- predict_knn(
        model, X_control
      )
      
      pred_unseen <- predict_knn(
        model, X_unseen
      )
      
      
      control_accuracy <- 100*mean(
        pred_control == control$labels
      )
      
      unseen_accuracy <- 100*mean(
        pred_unseen == unseen$labels
      )
      
      
      # Fair family-weighted comparison
      
      control_macro <- 100*macro_accuracy(
        control$labels,
        pred_control
      )
      
      unseen_macro <- 100*macro_accuracy(
        unseen$labels,
        pred_unseen
      )
      
      
      counter <- counter+1
      
      
      results[[counter]] <- data.frame(
        
        n = n,
        
        noise = noise,
        
        method = method,
        
        features = ncol(X_train),
        
        k = model$k,
        
        scaled = model$scaled,
        
        validation_accuracy =
          100*model$validation_accuracy,
        
        control_accuracy = control_accuracy,
        
        unseen_accuracy = unseen_accuracy,
        
        control_macro = control_macro,
        
        unseen_macro = unseen_macro,
        
        generalisation_loss =
          control_macro-unseen_macro,
        
        classification_seconds =
          proc.time()[3]-start
      )
      
      
      predictions[[counter]] <- rbind(
        
        data.frame(
          
          n = n,
          
          noise = noise,
          
          method = method,
          
          test_type = "Control",
          
          function_name = control$cases,
          
          actual = control$labels,
          
          predicted = pred_control
        ),
        
        data.frame(
          
          n = n,
          
          noise = noise,
          
          method = method,
          
          test_type = "Unseen",
          
          function_name = unseen$cases,
          
          actual = unseen$labels,
          
          predicted = pred_unseen
        )
      )
      
      
      cat(
        
        sprintf("%-20s", method),
        
        "| Features:", ncol(X_train),
        
        "| Control:",
        sprintf("%6.2f%%", control_accuracy),
        
        "| Unseen:",
        sprintf("%6.2f%%", unseen_accuracy),
        
        "| K =", model$k,
        
        "| Scaled =", model$scaled,
        
        "\n"
      )
    }
  }
  
  
  rm(
    train,
    validation,
    control,
    unseen,
    X_train,
    X_val,
    X_control,
    X_unseen,
    model
  )
  
  invisible(gc())
}


# ============================================================
# 15. COMBINE RESULTS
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
# 16. MAIN BENCHMARK TABLE
# ============================================================

benchmark_table <- results_df[, c(
  
  "n",
  
  "noise",
  
  "method",
  
  "features",
  
  "validation_accuracy",
  
  "control_accuracy",
  
  "unseen_accuracy",
  
  "control_macro",
  
  "unseen_macro",
  
  "generalisation_loss"
)]

benchmark_table <- benchmark_table[
  
  order(
    
    benchmark_table$n,
    
    benchmark_table$noise,
    
    -benchmark_table$control_accuracy
  ),
  
]

cat("\n====================================\n")
cat("STATISTICAL MEASUREMENT BENCHMARK\n")
cat("====================================\n\n")

print(
  benchmark_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 17. IMPROVEMENT OVER ORIGINAL R2 POWERSCAN
# ============================================================

baseline <- results_df[
  
  results_df$method == "R2",
  
  c(
    "n",
    "noise",
    "control_accuracy",
    "unseen_accuracy",
    "unseen_macro"
  )
]

names(baseline)[3:5] <- c(
  
  "baseline_control",
  
  "baseline_unseen",
  
  "baseline_unseen_macro"
)

comparison <- merge(
  
  results_df,
  
  baseline,
  
  by = c("n", "noise")
)

comparison$control_gain <-
  
  comparison$control_accuracy -
  
  comparison$baseline_control

comparison$unseen_gain <-
  
  comparison$unseen_accuracy -
  
  comparison$baseline_unseen

comparison$unseen_macro_gain <-
  
  comparison$unseen_macro -
  
  comparison$baseline_unseen_macro


gain_table <- comparison[, c(
  
  "n",
  
  "noise",
  
  "method",
  
  "features",
  
  "control_gain",
  
  "unseen_gain",
  
  "unseen_macro_gain"
)]

cat("\n====================================\n")
cat("IMPROVEMENT OVER R2 (PERCENTAGE POINTS)\n")
cat("====================================\n\n")

print(
  gain_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 18. OVERALL PERFORMANCE
# ============================================================

overall_table <- aggregate(
  
  cbind(
    
    validation_accuracy,
    
    control_accuracy,
    
    unseen_accuracy,
    
    control_macro,
    
    unseen_macro,
    
    generalisation_loss,
    
    classification_seconds
    
  ) ~ method + features,
  
  data = results_df,
  
  FUN = mean
)

overall_table <- overall_table[
  
  order(
    -overall_table$validation_accuracy
  ),
  
]

cat("\n====================================\n")
cat("OVERALL MEASUREMENT PERFORMANCE\n")
cat("====================================\n\n")

print(
  
  overall_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 19. INDIVIDUAL FUNCTION PERFORMANCE
# ============================================================

predictions_df$correct <-
  
  predictions_df$actual ==
  
  predictions_df$predicted


function_results <- aggregate(
  
  correct ~ n + noise + test_type +
    function_name + actual + method,
  
  data = predictions_df,
  
  FUN = mean
)

function_results$correct <-
  
  100*function_results$correct


unseen_function_table <- reshape(
  
  function_results[
    function_results$test_type == "Unseen",
  ],
  
  idvar = c(
    "n",
    "noise",
    "test_type",
    "function_name",
    "actual"
  ),
  
  timevar = "method",
  
  direction = "wide"
)

names(unseen_function_table) <- sub(
  
  "^correct\\.",
  
  "",
  
  names(unseen_function_table)
)

cat("\n====================================\n")
cat("ACCURACY BY UNSEEN FUNCTION\n")
cat("====================================\n\n")

print(
  
  unseen_function_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 20. NOISE RESISTANCE
# ============================================================

noise_table <- reshape(
  
  results_df[, c(
    
    "n",
    
    "method",
    
    "noise",
    
    "control_accuracy"
    
  )],
  
  idvar = c("n", "method"),
  
  timevar = "noise",
  
  direction = "wide"
)

noise_table$accuracy_loss <-
  
  noise_table[["control_accuracy.0"]] -
  
  noise_table[["control_accuracy.0.5"]]

cat("\n====================================\n")
cat("NOISE RESISTANCE\n")
cat("====================================\n\n")

print(
  
  noise_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 21. COMPUTATIONAL COST
# ============================================================

cat("\n====================================\n")
cat("SHARED FEATURE EXTRACTION COST\n")
cat("====================================\n\n")

print(
  timing_df,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 22. FINISH
# ============================================================

cat("\n====================================\n")
cat("POWERSCAN A6 COMPLETED\n")
cat("====================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-experiment_start)




print(overall_table, row.names = FALSE)
print(gain_table, row.names = FALSE)
print(noise_table, row.names = FALSE)