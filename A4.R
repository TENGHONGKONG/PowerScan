# ============================================================
# POWERSCAN A4 - NOISE RESISTANCE
# ============================================================

library(RANN)
library(ggplot2)


# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2027

sample_sizes <- c(500, 5000)

noise_levels <- round(seq(0, 3, by = 0.2), 1)

train_reps <- 1000
validation_reps <- 150
test_reps <- 250

x_range <- c(0.5, 6)

power_grid <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)

scaling_options <- c(FALSE, TRUE)

save_plots <- TRUE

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
# 3. FUNCTION LIBRARY - IDENTICAL TO A3
# ============================================================

function_library <- list(
  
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
  
  logarithmic = spec(
    "F2_Logarithmic",
    function(x, c) log(x + c),
    c = c(0, 0.25, 0.75, 1.5, 3)
  ),
  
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
  
  periodic = spec(
    "F4_Trigonometric",
    function(x, k, phi) sin(k * x + phi),
    k = c(0.5, 1, 1.5, 2.5, 3.5, 4.5),
    phi = c(0, pi/4, pi/2, 3*pi/4)
  ),
  
  saturation = spec(
    "F5_Saturation",
    function(x, p, c) {
      x^p / (x^p + c^p)
    },
    p = c(0.4, 0.6, 0.8, 1),
    c = c(0.5, 1.5, 2.5, 4, 6)
  ),
  
  sigmoid = spec(
    "F6_Sigmoid",
    function(x, k, c) {
      plogis(k * (x - c))
    },
    k = c(1, 2, 3.5, 5),
    c = c(1.25, 2.5, 3.75, 5)
  ),
  
  gaussian_peak = spec(
    "F7_Localised",
    function(x, c, s) {
      exp(-(x - c)^2 / (2 * s^2))
    },
    c = c(1.25, 2.5, 3.75, 5),
    s = c(0.25, 0.5, 1, 1.5)
  ),
  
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


family_specs <- split(
  names(function_library),
  vapply(
    function_library,
    function(s) s$family,
    character(1)
  )
)


# ============================================================
# 4. CONTINUOUS SIGNAL GENERATION
# ============================================================

generate_signal <- function(x, family) {
  
  if (family == "F0_None") {
    return(
      sample(
        c(-1, 1),
        length(x),
        replace = TRUE
      )
    )
  }
  
  candidates <- family_specs[[family]]
  
  chosen <- candidates[
    sample.int(length(candidates), 1)
  ]
  
  s <- function_library[[chosen]]
  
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
  
  if (chosen == "periodic") {
    parameters$phi <- runif(1, 0, 2*pi)
  }
  
  mu <- do.call(
    s$fn,
    c(list(x = x), parameters)
  )
  
  signal_sd <- sd(mu)
  
  if (
    !is.finite(signal_sd) ||
    signal_sd < 1e-12
  ) {
    stop("Degenerate generated signal.")
  }
  
  # Standardise signal before adding noise
  
  (mu - mean(mu)) / signal_sd
}


# ============================================================
# 5. DIRECT-FITTING TEMPLATE LIBRARY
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
  
  # Same periodic phase adjustment as A3
  
  if (name == "periodic") {
    
    m <- length(grids$phi)
    
    grids$phi <- seq(
      0,
      pi,
      length.out = m + 1
    )[seq_len(m)]
  }
  
  grid <- do.call(
    expand.grid,
    c(
      grids,
      list(
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
      )
    )
  )
  
  for (j in seq_len(nrow(grid))) {
    
    counter <- counter + 1
    
    direct_templates[[counter]] <- list(
      family = s$family,
      fn = s$fn,
      parameters = as.list(
        grid[j, , drop = FALSE]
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
    which(template_families == family)
  }
)

names(family_cols) <- non_null_families

n_direct <- length(direct_templates)

cat("Direct templates:", n_direct, "\n")
cat("PowerScan features:", length(power_grid), "\n")
cat("Noise conditions:", length(noise_levels), "\n")


# ============================================================
# 6. MATRIX UTILITIES
# ============================================================

centre_columns <- function(M) {
  
  sweep(
    as.matrix(M),
    2,
    colMeans(M),
    "-"
  )
}


normalise_columns <- function(M) {
  
  M <- centre_columns(M)
  
  norms <- sqrt(colSums(M^2))
  
  invalid <- norms < 1e-12
  
  norms[invalid] <- 1
  
  M <- sweep(M, 2, norms, "/")
  
  if (any(invalid)) {
    M[, invalid] <- 0
  }
  
  M
}


# ============================================================
# 7. POWERSCAN TRANSFORMATIONS
# ============================================================

power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
    return(log(x))
  }
  
  expm1(p * log(x)) / p
}


get_power_matrix <- function(x) {
  
  Z <- vapply(
    
    power_grid,
    
    function(p) {
      power_transform(x, p)
    },
    
    numeric(length(x))
  )
  
  normalise_columns(Z)
}


# ============================================================
# 8. DIRECT TRANSFORMATIONS
# ============================================================

get_direct_matrix <- function(x) {
  
  F <- vapply(
    
    direct_templates,
    
    function(t) {
      
      do.call(
        t$fn,
        c(list(x = x), t$parameters)
      )
    },
    
    numeric(length(x))
  )
  
  normalise_columns(F)
}


# ============================================================
# 9. FAST MULTI-NOISE R2 CALCULATION
#
# Y = MU + sigma * E
#
# Calculate the cross-products with MU and E only once.
# Reconstruct the exact R2 for every noise level.
# ============================================================

get_noise_components <- function(MU, E) {
  
  MU <- centre_columns(MU)
  
  E <- centre_columns(E)
  
  list(
    MU = MU,
    E = E,
    
    ss_mu = colSums(MU^2),
    
    ss_e = colSums(E^2),
    
    cross_mu_e = colSums(MU * E)
  )
}


get_projection_components <- function(
    components,
    Z
) {
  
  list(
    
    signal = crossprod(
      components$MU,
      Z
    ),
    
    noise = crossprod(
      components$E,
      Z
    )
  )
}


reconstruct_R2 <- function(
    components,
    projections,
    sigma
) {
  
  numerator <-
    projections$signal +
    sigma * projections$noise
  
  denominator <- sqrt(
    
    pmax(
      
      components$ss_mu +
        
        2 * sigma *
        components$cross_mu_e +
        
        sigma^2 *
        components$ss_e,
      
      0
    )
  )
  
  denominator[denominator < 1e-12] <- Inf
  
  R2 <- sweep(
    numerator,
    1,
    denominator,
    "/"
  )^2
  
  pmin(R2, 1)
}


# ============================================================
# 10. DIRECT FAMILY SCORES
# ============================================================

get_family_scores <- function(R2) {
  
  scores <- vapply(
    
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
  
  colnames(scores) <- non_null_families
  
  scores
}


# ============================================================
# 11. GENERATE COMPLETE FEATURE POOL
#
# Identical underlying functions, observations and noise
# realisations across all 16 noise levels.
#
# Only 21 PowerScan features and 8 Direct features are stored.
# ============================================================

generate_feature_pool <- function(n) {
  
  split_sizes <- c(
    train = train_reps,
    validation = validation_reps,
    test = test_reps
  )
  
  total_reps <- sum(split_sizes)
  
  total_rows <- total_reps * n_families
  
  labels <- rep(
    families,
    times = total_reps
  )
  
  split <- rep(
    rep(
      names(split_sizes),
      times = split_sizes
    ),
    each = n_families
  )
  
  
  # Feature arrays
  
  P <- array(
    NA_real_,
    dim = c(
      total_rows,
      length(power_grid),
      length(noise_levels)
    )
  )
  
  D8 <- array(
    NA_real_,
    dim = c(
      total_rows,
      length(non_null_families),
      length(noise_levels)
    )
  )
  
  
  # Preserve A3 seed structure
  
  split_seeds <- c(
    train = seed + n * 10 + 1,
    validation = seed + n * 10 + 2,
    test = seed + n * 10 + 3
  )
  
  group_counter <- 0
  
  power_time <- 0
  
  direct_time <- 0
  
  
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
      
      x <- runif(
        n,
        x_range[1],
        x_range[2]
      )
      
      
      # Generate all nine families
      
      MU <- vapply(
        
        families,
        
        function(family) {
          generate_signal(x, family)
        },
        
        numeric(n)
      )
      
      
      # Same random +/- noise as A3
      
      E <- matrix(
        
        sample(
          c(-1, 1),
          n * n_families,
          replace = TRUE
        ),
        
        nrow = n,
        
        ncol = n_families
      )
      
      # Null class already consists of pure noise
      
      E[, 1] <- 0
      
      
      # Shared signal/noise quantities
      
      components <- get_noise_components(
        MU,
        E
      )
      
      rows <- (
        (group_counter - 1) * n_families + 1
      ):(
        group_counter * n_families
      )
      
      
      # ------------------------------------------------------
      # POWERSCAN
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      Z <- get_power_matrix(x)
      
      power_projections <-
        get_projection_components(
          components,
          Z
        )
      
      for (j in seq_along(noise_levels)) {
        
        P[rows, , j] <- reconstruct_R2(
          
          components,
          
          power_projections,
          
          noise_levels[j]
        )
      }
      
      power_time <- power_time +
        proc.time()[3] - start
      
      
      # ------------------------------------------------------
      # DIRECT FITTING
      # ------------------------------------------------------
      
      start <- proc.time()[3]
      
      F <- get_direct_matrix(x)
      
      direct_projections <-
        get_projection_components(
          components,
          F
        )
      
      for (j in seq_along(noise_levels)) {
        
        direct_R2 <- reconstruct_R2(
          
          components,
          
          direct_projections,
          
          noise_levels[j]
        )
        
        D8[rows, , j] <- get_family_scores(
          direct_R2
        )
      }
      
      direct_time <- direct_time +
        proc.time()[3] - start
      
      
      # ------------------------------------------------------
      # VERIFY FAST FORMULA AGAINST ORDINARY CORRELATION
      # ------------------------------------------------------
      
      if (group_counter == 1) {
        
        sigma <- max(noise_levels)
        
        Y <- MU + sigma * E
        
        reference_P <- crossprod(
          normalise_columns(Y),
          Z
        )^2
        
        reference_D <- get_family_scores(
          crossprod(
            normalise_columns(Y),
            F
          )^2
        )
        
        stopifnot(
          
          max(abs(
            reference_P -
              P[rows, , length(noise_levels)]
          )) < 1e-8,
          
          max(abs(
            reference_D -
              D8[rows, , length(noise_levels)]
          )) < 1e-8
        )
        
        cat("Fast R2 reconstruction verified.\n")
      }
      
      
      if (r %% 100 == 0 || r == reps) {
        
        cat(
          split_name,
          "| n =", n,
          "|", r, "/", reps,
          "\n"
        )
      }
    }
  }
  
  stopifnot(
    all(is.finite(P)),
    all(is.finite(D8))
  )
  
  list(
    labels = labels,
    split = split,
    
    power = P,
    
    direct = D8,
    
    power_time = power_time,
    
    direct_time = direct_time
  )
}


# ============================================================
# 12. TRAINING-ONLY STANDARDISATION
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
# 13. KNN VOTING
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
# 14. TUNED KNN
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
  
  
  # Validation-stage model selection
  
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
    
    nn <- RANN::nn2(
      
      data = train,
      
      query = validation,
      
      k = max(k_values),
      
      eps = 0
    )
    
    pred <- knn_vote(
      nn$nn.idx,
      y_train,
      k_values
    )
    
    accuracy <- colMeans(
      pred == y_val
    )
    
    best_index <- which.max(accuracy)
    
    if (accuracy[best_index] > best_accuracy) {
      
      best_accuracy <- accuracy[best_index]
      
      best_k <- k_values[best_index]
      
      best_scaled <- scaled
    }
  }
  
  
  # Final held-out test
  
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
    scaled = best_scaled
  )
}


# ============================================================
# 15. DIRECT MAXIMUM R2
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
  
  
  # Calibrate null-class threshold using validation only
  
  thresholds <- sort(unique(c(
    0,
    val_max,
    1
  )))
  
  validation_accuracy <- vapply(
    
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
    validation_accuracy
  )
  
  threshold <- thresholds[
    best_index
  ]
  
  
  # Held-out test
  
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
    validation_accuracy =
      validation_accuracy[best_index],
    k = NA_integer_,
    scaled = NA
  )
}


# ============================================================
# 16. RESULTS STORAGE
# ============================================================

results <- list()

predictions <- list()

timings <- list()

result_counter <- 0


record_result <- function(
    n,
    noise,
    method,
    fit,
    actual
) {
  
  result_counter <<- result_counter + 1
  
  accuracy <- 100 * mean(
    actual == fit$prediction
  )
  
  results[[result_counter]] <<- data.frame(
    
    n = n,
    
    noise = noise,
    
    method = method,
    
    accuracy = accuracy,
    
    validation_accuracy =
      100 * fit$validation_accuracy,
    
    k = fit$k,
    
    scaled = fit$scaled
  )
  
  predictions[[result_counter]] <<- data.frame(
    
    n = n,
    
    noise = noise,
    
    method = method,
    
    test_id = seq_along(actual),
    
    actual = actual,
    
    predicted = fit$prediction
  )
  
  cat(
    sprintf("%-16s", method),
    "| Accuracy:",
    sprintf("%6.2f%%", accuracy),
    "| K:", fit$k,
    "| Scaled:", fit$scaled,
    "\n"
  )
}


# ============================================================
# 17. RUN COMPLETE EXPERIMENT
# ============================================================

for (n in sample_sizes) {
  
  cat("\n========================================\n")
  cat("GENERATING FEATURE POOL: n =", n, "\n")
  cat("========================================\n")
  
  dat <- generate_feature_pool(n)
  
  train_idx <- which(
    dat$split == "train"
  )
  
  val_idx <- which(
    dat$split == "validation"
  )
  
  test_idx <- which(
    dat$split == "test"
  )
  
  y_train <- dat$labels[train_idx]
  
  y_val <- dat$labels[val_idx]
  
  y_test <- dat$labels[test_idx]
  
  
  timings[[as.character(n)]] <- data.frame(
    
    n = n,
    
    PowerScan_seconds = dat$power_time,
    
    Direct_seconds = dat$direct_time,
    
    speed_ratio = dat$direct_time /
      max(dat$power_time, 1e-10)
  )
  
  
  for (j in seq_along(noise_levels)) {
    
    noise <- noise_levels[j]
    
    P <- dat$power[, , j]
    
    D8 <- dat$direct[, , j]
    
    cat("\n========================================\n")
    cat("n =", n, "| Noise =", noise, "\n")
    cat("========================================\n")
    
    
    # --------------------------------------------------------
    # METHOD 1: POWERSCAN KNN
    # --------------------------------------------------------
    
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
      "PowerScan KNN",
      fit,
      y_test
    )
    
    
    # --------------------------------------------------------
    # METHOD 2: DIRECT8 KNN
    # --------------------------------------------------------
    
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
      "Direct8 KNN",
      fit,
      y_test
    )
    
    
    # --------------------------------------------------------
    # METHOD 3: DIRECT MAXIMUM R2
    # --------------------------------------------------------
    
    fit <- run_direct_max(
      
      X_val = D8[val_idx, , drop = FALSE],
      
      y_val = y_val,
      
      X_test = D8[test_idx, , drop = FALSE]
    )
    
    record_result(
      n,
      noise,
      "Direct Max",
      fit,
      y_test
    )
  }
  
  rm(dat, P, D8, fit)
  
  invisible(gc())
}


# ============================================================
# 18. COMBINE RESULTS
# ============================================================

noise_results <- do.call(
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

rownames(noise_results) <- NULL
rownames(predictions_df) <- NULL
rownames(timing_df) <- NULL


# ============================================================
# 19. ACCURACY LOSS RELATIVE TO ZERO NOISE
# ============================================================

baseline <- noise_results[
  noise_results$noise == 0,
  c("n", "method", "accuracy")
]

names(baseline)[3] <- "baseline_accuracy"

noise_results <- merge(
  
  noise_results,
  
  baseline,
  
  by = c("n", "method"),
  
  sort = FALSE
)

noise_results$accuracy_loss <-
  
  noise_results$baseline_accuracy -
  
  noise_results$accuracy


# ============================================================
# 20. MAIN ACCURACY TABLE
# ============================================================

noise_table <- reshape(
  
  noise_results[, c(
    "n",
    "noise",
    "method",
    "accuracy"
  )],
  
  idvar = c("n", "noise"),
  
  timevar = "method",
  
  direction = "wide"
)

names(noise_table) <- sub(
  "^accuracy\\.",
  "",
  names(noise_table)
)

noise_table <- noise_table[
  order(noise_table$n, noise_table$noise),
]

noise_table$PS_advantage_over_Direct8 <-
  
  noise_table[["PowerScan KNN"]] -
  
  noise_table[["Direct8 KNN"]]

noise_table$PS_advantage_over_Max <-
  
  noise_table[["PowerScan KNN"]] -
  
  noise_table[["Direct Max"]]


cat("\n========================================\n")
cat("NOISE RESISTANCE: ACCURACY (%)\n")
cat("========================================\n\n")

print(
  noise_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 21. AVERAGE ACCURACY ACROSS ALL NOISE LEVELS
# ============================================================

average_results <- aggregate(
  
  cbind(accuracy, accuracy_loss) ~ n + method,
  
  data = noise_results,
  
  FUN = mean
)

average_results <- average_results[
  order(
    average_results$n,
    -average_results$accuracy
  ),
]

cat("\nAVERAGE PERFORMANCE ACROSS NOISE LEVELS\n\n")

print(
  average_results,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 22. ACCURACY LOSS AT MAXIMUM NOISE
# ============================================================

max_noise_results <- noise_results[
  
  noise_results$noise == max(noise_levels),
  
  c(
    "n",
    "method",
    "baseline_accuracy",
    "accuracy",
    "accuracy_loss"
  )
]

cat("\nACCURACY LOSS AT NOISE = 3\n\n")

print(
  max_noise_results,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 23. FEATURE EXTRACTION COST
# ============================================================

cat("\nFEATURE EXTRACTION TIME\n\n")

print(
  timing_df,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 24. FINAL PLOTS
#
# Separate plot for each sample size.
# X-axis: noise
# Y-axis: classification accuracy
# Three lines per plot.
# ============================================================

noise_results$method <- factor(
  
  noise_results$method,
  
  levels = c(
    "PowerScan KNN",
    "Direct8 KNN",
    "Direct Max"
  )
)

plots <- list()

for (n_value in sample_sizes) {
  
  plot_data <- noise_results[
    noise_results$n == n_value,
  ]
  
  plot_data <- plot_data[
    order(plot_data$noise),
  ]
  
  p <- ggplot(
    
    plot_data,
    
    aes(
      x = noise,
      y = accuracy,
      colour = method,
      linetype = method,
      shape = method
    )
    
  ) +
    
    geom_line(linewidth = 1.2) +
    
    geom_point(size = 2.5) +
    
    # Random guessing baseline: 1/9
    
    geom_hline(
      yintercept = 100 / n_families,
      linetype = "dotted",
      colour = "grey60"
    ) +
    
    scale_x_continuous(
      breaks = noise_levels
    ) +
    
    scale_y_continuous(
      breaks = seq(0, 100, by = 10),
      limits = c(0, 100)
    ) +
    
    scale_colour_manual(
      values = c(
        "PowerScan KNN" = "#0072B2",
        "Direct8 KNN" = "#D55E00",
        "Direct Max" = "#009E73"
      )
    ) +
    
    labs(
      
      title = paste0(
        "Noise Resistance (n = ",
        n_value,
        ")"
      ),
      
      subtitle = paste(
        "1,000 training datasets per family",
        "| 9 functional families"
      ),
      
      x = "Noise level (sigma)",
      
      y = "Classification accuracy (%)",
      
      colour = "Method",
      
      linetype = "Method",
      
      shape = "Method",
      
      caption = paste(
        "Dotted horizontal line:",
        "random guessing accuracy (11.11%)"
      )
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      
      legend.position = "bottom",
      
      plot.title = element_text(
        face = "bold"
      ),
      
      panel.grid.minor = element_blank()
    )
  
  plots[[as.character(n_value)]] <- p
  
  print(p)
  
  if (save_plots) {
    
    ggsave(
      
      filename = paste0(
        "Noise_Resistance_n",
        n_value,
        ".png"
      ),
      
      plot = p,
      
      width = 11,
      
      height = 6.5,
      
      dpi = 300
    )
  }
}


# ============================================================
# 25. FINISH
# ============================================================

cat("\n========================================\n")
cat("POWERSCAN A4 COMPLETED\n")
cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time() - experiment_start)
