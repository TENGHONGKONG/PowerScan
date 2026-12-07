# ============================================================
# POWERSCAN - PHASE A2
# Functional Family Recognition
# Generalisation to Unseen Shape Parameters
# ============================================================

library(glmnet)


# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2027

sample_sizes <- c(50, 200, 500, 1000, 5000)

train_reps <- 100

test_reps <- 50

noise_level <- 0.5

x_range <- c(0.5, 6)

power_range <- seq(-10, 10, by = 1)

cv_folds <- 5

# Give direct fitting a denser parameter search grid

dense_direct <- TRUE

# Include logistic regression using every direct R2 value

run_full_direct <- TRUE

save_results <- FALSE

output_dir <- "powerscan_A2"

stopifnot(
  noise_level > 0,
  train_reps >= cv_folds
)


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

non_null_families <- families[-1]

# Helper function for defining mathematical structures

spec <- function(family, fn, ...) {
  
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}


# ============================================================
# 3. PARAMETERISED FUNCTION LIBRARY
# ============================================================

function_library <- list(
  
  # ----------------------------------------------------------
  # F1: POWER AND POLYNOMIAL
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
  # F2: LOGARITHMIC
  # ----------------------------------------------------------
  
  logarithmic = spec(
    "F2_Logarithmic",
    function(x, c) log(x + c),
    c = c(0, 0.25, 0.75, 1.5, 3)
  ),
  
  
  # ----------------------------------------------------------
  # F3: EXPONENTIAL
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
  # F4: TRIGONOMETRIC
  # ----------------------------------------------------------
  
  periodic = spec(
    "F4_Trigonometric",
    function(x, k, phi) sin(k * x + phi),
    k = c(0.5, 1, 1.5, 2.5, 3.5, 4.5),
    phi = c(0, pi/4, pi/2, 3*pi/4)
  ),
  
  
  # ----------------------------------------------------------
  # F5: SATURATION
  # Hill / Michaelis-Menten type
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
  # F6: SIGMOID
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
  # F7: LOCALISED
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
  # F8: THRESHOLD / PIECEWISE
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
# 4. TRAINING AND TESTING PARAMETER GRIDS
# ============================================================

# Training uses the original parameter values.

# Testing uses the midpoint between adjacent
# training parameter values.

# Direct fitting can additionally search the
# one-third and two-thirds positions.

make_values <- function(values, mode) {
  
  values <- sort(unique(values))
  
  lower <- head(values, -1)
  
  upper <- tail(values, -1)
  
  if (mode == "train") {
    return(values)
  }
  
  if (mode == "test") {
    return((lower + upper) / 2)
  }
  
  if (mode == "direct") {
    
    if (!dense_direct) {
      return(values)
    }
    
    return(sort(unique(c(
      values,
      lower + (upper - lower) / 3,
      lower + 2 * (upper - lower) / 3
    ))))
  }
  
  stop("Unknown parameter mode.")
}


make_parameter_grid <- function(s, mode) {
  
  grids <- lapply(
    s$parameters,
    make_values,
    mode = mode
  )
  
  do.call(
    expand.grid,
    c(
      grids,
      list(
        KEEP.OUT.ATTRS = FALSE,
        stringsAsFactors = FALSE
      )
    )
  )
}


train_grids <- lapply(
  function_library,
  make_parameter_grid,
  mode = "train"
)

test_grids <- lapply(
  function_library,
  make_parameter_grid,
  mode = "test"
)

direct_grids <- lapply(
  function_library,
  make_parameter_grid,
  mode = "direct"
)


# Display parameter-grid sizes

parameter_summary <- data.frame(
  structure = names(function_library),
  
  family = vapply(
    function_library,
    function(s) s$family,
    character(1)
  ),
  
  train_parameters = vapply(
    train_grids,
    nrow,
    integer(1)
  ),
  
  test_parameters = vapply(
    test_grids,
    nrow,
    integer(1)
  ),
  
  direct_parameters = vapply(
    direct_grids,
    nrow,
    integer(1)
  )
)

cat("\nPARAMETER LIBRARY\n\n")

print(parameter_summary, row.names = FALSE)


# ============================================================
# 5. ORGANISE FUNCTIONS BY FAMILY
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
# 6. GENERATE ONE FUNCTIONAL RELATIONSHIP
# ============================================================

generate_signal <- function(x, family, mode) {
  
  if (family == "F0_None") {
    return(rep(0, length(x)))
  }
  
  # Randomly choose a structure within the family
  
  candidates <- family_specs[[family]]
  
  chosen <- candidates[
    sample.int(length(candidates), 1)
  ]
  
  s <- function_library[[chosen]]
  
  grid <- if (mode == "train") {
    train_grids[[chosen]]
  } else {
    test_grids[[chosen]]
  }
  
  # Randomly choose one parameter combination
  
  row_id <- sample.int(nrow(grid), 1)
  
  parameters <- as.list(
    grid[row_id, , drop = FALSE]
  )
  
  mu <- do.call(
    s$fn,
    c(list(x = x), parameters)
  )
  
  return(mu)
}


# ============================================================
# 7. ADD CONSTANT-MAGNITUDE NOISE
# ============================================================

generate_response <- function(
    x,
    family,
    mode
) {
  
  mu <- generate_signal(
    x,
    family,
    mode
  )
  
  signal_sd <- sd(mu)
  
  # Standardise the underlying signal so that
  # every family receives comparable noise strength.
  
  if (signal_sd > 1e-12) {
    
    mu <- (mu - mean(mu)) / signal_sd
    
  } else {
    
    mu <- rep(0, length(x))
    
  }
  
  # Same constant-magnitude noise as previous experiment
  
  epsilon <- noise_level * sample(
    c(-1, 1),
    length(x),
    replace = TRUE
  )
  
  y <- mu + epsilon
  
  return(y)
}


# ============================================================
# 8. POWER TRANSFORMATION
# ============================================================

power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
    return(log(x))
  }
  
  expm1(p * log(x)) / p
}


# ============================================================
# 9. FAST MATRIX NORMALISATION
# ============================================================

# Centre each column and give it unit Euclidean norm.
#
# Cross-products between normalised columns
# are equivalent to Pearson correlations.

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
# 10. POWERSCAN ENGINE
# ============================================================

# Single term only.
#
# R2 = cor(Y, transformed X)^2
#
# No need to perform individual lm() calls.

powerscan <- function(x, Y_normalised) {
  
  Z <- vapply(
    power_range,
    function(p) power_transform(x, p),
    numeric(length(x))
  )
  
  Z <- normalise_columns(Z)
  
  R2 <- crossprod(
    Y_normalised,
    Z
  )^2
  
  R2 <- pmin(R2, 1)
  
  colnames(R2) <- sprintf(
    "Power_%+.2f",
    power_range
  )
  
  R2
}


# ============================================================
# 11. BUILD DIRECT-FITTING TEMPLATE LIBRARY
# ============================================================

direct_templates <- list()

counter <- 0

for (name in names(function_library)) {
  
  s <- function_library[[name]]
  
  grid <- direct_grids[[name]]
  
  for (j in seq_len(nrow(grid))) {
    
    counter <- counter + 1
    
    direct_templates[[counter]] <- list(
      
      name = name,
      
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

template_names <- sprintf(
  "Direct_%04d",
  seq_along(direct_templates)
)

cat(
  "\nDirect fitting templates:",
  length(direct_templates),
  "\n"
)

cat(
  "PowerScan features:",
  length(power_range),
  "\n"
)


# ============================================================
# 12. DIRECT FUNCTION FITTING
# ============================================================

direct_fitting <- function(x, Y_normalised) {
  
  # Evaluate every candidate function at observed X.
  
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
  
  # Identical to fitting separate regressions:
  # Y ~ candidate_function(X)
  
  R2 <- crossprod(
    Y_normalised,
    F
  )^2
  
  R2 <- pmin(R2, 1)
  
  colnames(R2) <- template_names
  
  return(R2)
}


# ============================================================
# 13. EXTRACT MAXIMUM R2 FROM EACH FAMILY
# ============================================================

get_family_scores <- function(direct_R2) {
  
  result <- vapply(
    
    non_null_families,
    
    function(family) {
      
      cols <- which(
        template_families == family
      )
      
      apply(
        direct_R2[, cols, drop = FALSE],
        1,
        max
      )
      
    },
    
    numeric(nrow(direct_R2))
  )
  
  colnames(result) <- non_null_families
  
  return(result)
}


# ============================================================
# 14. GENERATE COMPLETE DATA FOR ONE SAMPLE SIZE
# ============================================================

generate_experiment <- function(n) {
  
  set.seed(seed + n)
  
  total_reps <- train_reps + test_reps
  
  total_rows <- total_reps * length(families)
  
  # Classification labels
  
  labels <- rep(
    families,
    times = total_reps
  )
  
  # Every repetition shares the same X across families.
  # This group is kept together during CV.
  
  groups <- rep(
    seq_len(total_reps),
    each = length(families)
  )
  
  mode <- ifelse(
    groups <= train_reps,
    "train",
    "test"
  )
  
  
  # ----------------------------------------------------------
  # Allocate memory
  # ----------------------------------------------------------
  
  power_features <- matrix(
    NA_real_,
    nrow = total_rows,
    ncol = length(power_range)
  )
  
  direct_features <- matrix(
    NA_real_,
    nrow = total_rows,
    ncol = length(direct_templates)
  )
  
  power_time <- 0
  
  direct_time <- 0
  
  
  # ----------------------------------------------------------
  # Generate independent datasets
  # ----------------------------------------------------------
  
  for (rep_id in seq_len(total_reps)) {
    
    current_mode <- if (rep_id <= train_reps) {
      "train"
    } else {
      "test"
    }
    
    x <- runif(
      n,
      x_range[1],
      x_range[2]
    )
    
    # Generate one response for each functional family
    
    Y <- vapply(
      
      families,
      
      function(family) {
        
        generate_response(
          x = x,
          family = family,
          mode = current_mode
        )
        
      },
      
      numeric(n)
    )
    
    stopifnot(all(is.finite(Y)))
    
    if (any(apply(Y, 2, sd) < 1e-12)) {
      stop("Constant observed response detected.")
    }
    
    Y_normalised <- normalise_columns(Y)
    
    rows <- (
      (rep_id - 1) * length(families) + 1
    ):(
      rep_id * length(families)
    )
    
    
    # --------------------------------------------------------
    # PowerScan features
    # --------------------------------------------------------
    
    start <- proc.time()[3]
    
    power_features[rows, ] <- powerscan(
      x,
      Y_normalised
    )
    
    power_time <- power_time +
      proc.time()[3] - start
    
    
    # --------------------------------------------------------
    # Direct fitting features
    # --------------------------------------------------------
    
    start <- proc.time()[3]
    
    direct_features[rows, ] <- direct_fitting(
      x,
      Y_normalised
    )
    
    direct_time <- direct_time +
      proc.time()[3] - start
    
    
    # --------------------------------------------------------
    # Progress
    # --------------------------------------------------------
    
    if (
      rep_id %% 25 == 0 ||
      rep_id == total_reps
    ) {
      
      cat(
        "n =", n,
        "| Generated:", rep_id,
        "/", total_reps,
        "|", current_mode,
        "\n"
      )
    }
  }
  
  colnames(power_features) <- sprintf(
    "Power_%+.2f",
    power_range
  )
  
  colnames(direct_features) <- template_names
  
  stopifnot(
    all(is.finite(power_features)),
    all(is.finite(direct_features))
  )
  
  # Maximum R2 for each functional family
  
  start <- proc.time()[3]
  
  direct_family_scores <- get_family_scores(
    direct_features
  )
  
  family_summary_time <- proc.time()[3] - start
  
  list(
    labels = labels,
    groups = groups,
    mode = mode,
    
    power_features = power_features,
    
    direct_features = direct_features,
    
    direct_family_scores = direct_family_scores,
    
    power_time = power_time,
    
    direct_time = direct_time,
    
    family_summary_time = family_summary_time
  )
}


# ============================================================
# 15. EVALUATION METRICS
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
# 16. MULTINOMIAL LOGISTIC REGRESSION
# ============================================================

logistic_classifier <- function(
    X_train,
    y_train,
    X_test,
    fold_id
) {
  
  # Ridge regularisation.
  #
  # alpha = 0
  #
  # Lambda is selected using training data only.
  
  fit <- cv.glmnet(
    
    x = as.matrix(X_train),
    
    y = factor(
      y_train,
      levels = families
    ),
    
    family = "multinomial",
    
    alpha = 0,
    
    foldid = fold_id,
    
    standardize = TRUE,
    
    type.measure = "deviance",
    
    nlambda = 40
  )
  
  predicted <- predict(
    
    fit,
    
    newx = as.matrix(X_test),
    
    s = "lambda.min",
    
    type = "class"
  )
  
  list(
    prediction = as.character(predicted),
    lambda = fit$lambda.min
  )
}


# ============================================================
# 17. DIRECT MAXIMUM R2 CLASSIFIER
# ============================================================

direct_classifier <- function(
    X_train,
    y_train,
    X_test
) {
  
  # Identify best-fitting family.
  
  train_best <- colnames(X_train)[
    max.col(
      X_train,
      ties.method = "first"
    )
  ]
  
  train_max <- apply(
    X_train,
    1,
    max
  )
  
  # A1/F0: No relationship.
  #
  # Learn a rejection threshold using training data.
  #
  # Below this threshold, classify as no relationship.
  
  thresholds <- sort(unique(c(
    0,
    train_max,
    1
  )))
  
  threshold_accuracy <- vapply(
    
    thresholds,
    
    function(threshold) {
      
      predicted <- ifelse(
        train_max <= threshold,
        "F0_None",
        train_best
      )
      
      mean(predicted == y_train)
      
    },
    
    numeric(1)
  )
  
  threshold <- thresholds[
    which.max(threshold_accuracy)
  ]
  
  test_best <- colnames(X_test)[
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
    threshold = threshold
  )
}


# ============================================================
# 18. RESULTS STORAGE
# ============================================================

results <- list()

predictions <- list()

timing_results <- list()

counter <- 0


record_result <- function(
    n,
    method,
    feature_count,
    actual,
    predicted,
    elapsed,
    lambda = NA_real_
) {
  
  counter <<- counter + 1
  
  accuracy <- mean(
    actual == predicted
  )
  
  results[[counter]] <<- data.frame(
    
    n = n,
    
    method = method,
    
    features = feature_count,
    
    accuracy = accuracy,
    
    macro_F1 = macro_f1(
      actual,
      predicted
    ),
    
    classifier_seconds = elapsed,
    
    lambda = lambda
  )
  
  predictions[[counter]] <<- data.frame(
    
    n = n,
    
    method = method,
    
    actual = actual,
    
    predicted = predicted
  )
  
  cat(
    method,
    "| Features:", feature_count,
    "| Accuracy:",
    sprintf("%.2f%%", 100 * accuracy),
    "\n"
  )
}


# ============================================================
# 19. RUN COMPLETE EXPERIMENT
# ============================================================

experiment_start <- Sys.time()

for (n in sample_sizes) {
  
  cat("\n==========================================\n")
  cat("SAMPLE SIZE:", n, "\n")
  cat("==========================================\n")
  
  
  # ----------------------------------------------------------
  # Generate data
  # ----------------------------------------------------------
  
  dat <- generate_experiment(n)
  
  train_idx <- which(
    dat$mode == "train"
  )
  
  test_idx <- which(
    dat$mode == "test"
  )
  
  y_train <- dat$labels[train_idx]
  
  y_test <- dat$labels[test_idx]
  
  cat(
    "\nTraining examples:",
    length(train_idx),
    "\n"
  )
  
  cat(
    "Testing examples:",
    length(test_idx),
    "\n\n"
  )
  
  
  # ----------------------------------------------------------
  # Shared grouped CV folds
  # ----------------------------------------------------------
  
  set.seed(seed + 10000 + n)
  
  fold_by_group <- sample(
    rep(
      seq_len(cv_folds),
      length.out = train_reps
    )
  )
  
  fold_id <- fold_by_group[
    dat$groups[train_idx]
  ]
  
  
  # ----------------------------------------------------------
  # METHOD 1: POWERSCAN + LOGISTIC REGRESSION
  # ----------------------------------------------------------
  
  start <- proc.time()[3]
  
  fit <- logistic_classifier(
    
    X_train = dat$power_features[
      train_idx, , drop = FALSE
    ],
    
    y_train = y_train,
    
    X_test = dat$power_features[
      test_idx, , drop = FALSE
    ],
    
    fold_id = fold_id
  )
  
  record_result(
    
    n = n,
    
    method = "PowerScan + LR",
    
    feature_count = ncol(
      dat$power_features
    ),
    
    actual = y_test,
    
    predicted = fit$prediction,
    
    elapsed = proc.time()[3] - start,
    
    lambda = fit$lambda
  )
  
  
  # ----------------------------------------------------------
  # METHOD 2: DIRECT FAMILY SCORES + LOGISTIC REGRESSION
  # ----------------------------------------------------------
  
  start <- proc.time()[3]
  
  fit <- logistic_classifier(
    
    X_train = dat$direct_family_scores[
      train_idx, , drop = FALSE
    ],
    
    y_train = y_train,
    
    X_test = dat$direct_family_scores[
      test_idx, , drop = FALSE
    ],
    
    fold_id = fold_id
  )
  
  record_result(
    
    n = n,
    
    method = "Direct family scores + LR",
    
    feature_count = ncol(
      dat$direct_family_scores
    ),
    
    actual = y_test,
    
    predicted = fit$prediction,
    
    elapsed = proc.time()[3] - start,
    
    lambda = fit$lambda
  )
  
  
  # ----------------------------------------------------------
  # METHOD 3: FULL DIRECT LIBRARY + LOGISTIC REGRESSION
  # ----------------------------------------------------------
  
  if (run_full_direct) {
    
    start <- proc.time()[3]
    
    fit <- logistic_classifier(
      
      X_train = dat$direct_features[
        train_idx, , drop = FALSE
      ],
      
      y_train = y_train,
      
      X_test = dat$direct_features[
        test_idx, , drop = FALSE
      ],
      
      fold_id = fold_id
    )
    
    record_result(
      
      n = n,
      
      method = "Direct full library + LR",
      
      feature_count = ncol(
        dat$direct_features
      ),
      
      actual = y_test,
      
      predicted = fit$prediction,
      
      elapsed = proc.time()[3] - start,
      
      lambda = fit$lambda
    )
  }
  
  
  # ----------------------------------------------------------
  # METHOD 4: DIRECT MAXIMUM R2
  # ----------------------------------------------------------
  
  start <- proc.time()[3]
  
  fit <- direct_classifier(
    
    X_train = dat$direct_family_scores[
      train_idx, , drop = FALSE
    ],
    
    y_train = y_train,
    
    X_test = dat$direct_family_scores[
      test_idx, , drop = FALSE
    ]
  )
  
  record_result(
    
    n = n,
    
    method = "Direct maximum R2",
    
    feature_count = ncol(
      dat$direct_family_scores
    ),
    
    actual = y_test,
    
    predicted = fit$prediction,
    
    elapsed = proc.time()[3] - start
  )
  
  
  # ----------------------------------------------------------
  # Feature extraction timings
  # ----------------------------------------------------------
  
  timing_results[[as.character(n)]] <- data.frame(
    
    n = n,
    
    datasets = length(dat$labels),
    
    PowerScan_seconds = dat$power_time,
    
    Direct_seconds = dat$direct_time,
    
    Family_summary_seconds =
      dat$family_summary_time,
    
    Direct_over_PowerScan =
      dat$direct_time /
      max(dat$power_time, 1e-10)
  )
  
  cat(
    "\nPowerScan extraction:",
    round(dat$power_time, 3),
    "seconds\n"
  )
  
  cat(
    "Direct extraction:",
    round(dat$direct_time, 3),
    "seconds\n"
  )
  
  # Release memory before next sample size
  
  rm(dat, fit)
  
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
  timing_results
)

rownames(results_df) <- NULL

rownames(predictions_df) <- NULL

rownames(timing_df) <- NULL


# ============================================================
# 21. OVERALL ACCURACY RANKING
# ============================================================

summary_results <- aggregate(
  
  cbind(
    accuracy,
    macro_F1,
    classifier_seconds
  ) ~ method + features,
  
  data = results_df,
  
  FUN = mean
)

summary_results$accuracy <- round(
  100 * summary_results$accuracy,
  2
)

summary_results$macro_F1 <- round(
  100 * summary_results$macro_F1,
  2
)

summary_results$classifier_seconds <- round(
  summary_results$classifier_seconds,
  3
)

summary_results <- summary_results[
  order(-summary_results$accuracy),
]

cat("\n==========================================\n")
cat("OVERALL RANKING\n")
cat("==========================================\n\n")

print(
  summary_results,
  row.names = FALSE
)


# ============================================================
# 22. ACCURACY BY SAMPLE SIZE
# ============================================================

accuracy_table <- reshape(
  
  results_df[
    , c("method", "n", "accuracy")
  ],
  
  idvar = "method",
  
  timevar = "n",
  
  direction = "wide"
)

accuracy_cols <- grep(
  "^accuracy\\.",
  names(accuracy_table),
  value = TRUE
)

accuracy_table[accuracy_cols] <- lapply(
  
  accuracy_table[accuracy_cols],
  
  function(x) round(100 * x, 2)
)

accuracy_table$Mean <- round(
  
  rowMeans(
    accuracy_table[accuracy_cols]
  ),
  
  2
)

accuracy_table <- accuracy_table[
  order(-accuracy_table$Mean),
]

cat("\n==========================================\n")
cat("ACCURACY BY SAMPLE SIZE (%)\n")
cat("==========================================\n\n")

print(
  accuracy_table,
  row.names = FALSE
)


# ============================================================
# 23. ACCURACY BY FUNCTIONAL FAMILY
# ============================================================

predictions_df$correct <- as.numeric(
  predictions_df$actual ==
    predictions_df$predicted
)

class_results <- aggregate(
  
  correct ~ method + actual,
  
  data = predictions_df,
  
  FUN = mean
)

class_results$correct <- round(
  100 * class_results$correct,
  2
)

class_table <- reshape(
  
  class_results,
  
  idvar = "method",
  
  timevar = "actual",
  
  direction = "wide"
)

cat("\n==========================================\n")
cat("ACCURACY BY FUNCTIONAL FAMILY (%)\n")
cat("==========================================\n\n")

print(
  class_table,
  row.names = FALSE
)


# ============================================================
# 24. COMPARISON BY COMPUTATIONAL COST
# ============================================================

cat("\n==========================================\n")
cat("FEATURE EXTRACTION COST\n")
cat("==========================================\n\n")

print(
  timing_df,
  row.names = FALSE,
  digits = 4
)

cat(
  "\nTotal PowerScan extraction time:",
  round(sum(timing_df$PowerScan_seconds), 3),
  "seconds\n"
)

cat(
  "Total direct extraction time:",
  round(sum(timing_df$Direct_seconds), 3),
  "seconds\n"
)


# ============================================================
# 25. CONFUSION MATRIX
# ============================================================

show_confusion <- function(
    method_name = "PowerScan + LR",
    sample_size = 500
) {
  
  dat <- predictions_df[
    predictions_df$method == method_name &
      predictions_df$n == sample_size,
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

cat("\nPOWERSCAN CONFUSION MATRIX: n = 500\n\n")

print(
  show_confusion(
    "PowerScan + LR",
    500
  )
)

cat("\nDIRECT FAMILY SCORES CONFUSION MATRIX: n = 500\n\n")

print(
  show_confusion(
    "Direct family scores + LR",
    500
  )
)


# ============================================================
# 26. OPTIONAL OUTPUT
# ============================================================

if (save_results) {
  
  dir.create(
    output_dir,
    showWarnings = FALSE,
    recursive = TRUE
  )
  
  write.csv(
    results_df,
    file.path(output_dir, "results.csv"),
    row.names = FALSE
  )
  
  write.csv(
    summary_results,
    file.path(output_dir, "summary.csv"),
    row.names = FALSE
  )
  
  write.csv(
    predictions_df,
    file.path(output_dir, "predictions.csv"),
    row.names = FALSE
  )
  
  write.csv(
    timing_df,
    file.path(output_dir, "timing.csv"),
    row.names = FALSE
  )
  
  write.csv(
    parameter_summary,
    file.path(output_dir, "parameter_library.csv"),
    row.names = FALSE
  )
}


# ============================================================
# 27. FINISH
# ============================================================

cat("\n==========================================\n")
cat("EXPERIMENT COMPLETED\n")
cat("==========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time() - experiment_start)
















library(class)

# ============================================================
# 1. CONFIGURATION
# ============================================================

k_values <- c(1, 3, 5, 7, 9, 15, 25)

scaling_options <- c(FALSE, TRUE)

knn_results <- list()

knn_predictions <- list()

counter <- 0

start_time <- Sys.time()


# ============================================================
# 2. KNN CLASSIFIER
# ============================================================

run_knn <- function(
    X_train,
    y_train,
    X_test,
    k = 9,
    scaled = FALSE
) {
  
  if (scaled) {
    
    centre <- colMeans(X_train)
    
    spread <- apply(X_train, 2, sd)
    
    spread[spread < 1e-12] <- 1
    
    X_train <- sweep(X_train, 2, centre, "-")
    X_train <- sweep(X_train, 2, spread, "/")
    
    X_test <- sweep(X_test, 2, centre, "-")
    X_test <- sweep(X_test, 2, spread, "/")
  }
  
  set.seed(seed)
  
  as.character(
    class::knn(
      train = X_train,
      test = X_test,
      cl = factor(y_train, levels = families),
      k = k
    )
  )
}


# ============================================================
# 3. SELECT K USING TRAINING DATA ONLY
# ============================================================

tune_knn <- function(X, y, fold_id) {
  
  configs <- expand.grid(
    k = k_values,
    scaled = scaling_options
  )
  
  configs$cv_accuracy <- NA_real_
  
  for (j in seq_len(nrow(configs))) {
    
    cv_predictions <- character(length(y))
    
    for (fold in sort(unique(fold_id))) {
      
      validation <- which(fold_id == fold)
      
      training <- which(fold_id != fold)
      
      cv_predictions[validation] <- run_knn(
        X_train = X[training, , drop = FALSE],
        y_train = y[training],
        X_test = X[validation, , drop = FALSE],
        k = configs$k[j],
        scaled = configs$scaled[j]
      )
    }
    
    configs$cv_accuracy[j] <- mean(
      cv_predictions == y
    )
  }
  
  configs[
    which.max(configs$cv_accuracy),
    ,
    drop = FALSE
  ]
}


# ============================================================
# 4. GENERATE DATA AND TEST KNN
# ============================================================

for (n in sample_sizes) {
  
  cat("\n====================================\n")
  cat("SAMPLE SIZE:", n, "\n")
  cat("====================================\n")
  
  # Reconstruct identical previous datasets
  
  dat <- generate_experiment(n)
  
  train_idx <- which(dat$mode == "train")
  
  test_idx <- which(dat$mode == "test")
  
  y_train <- dat$labels[train_idx]
  
  y_test <- dat$labels[test_idx]
  
  
  # Same grouped CV folds as logistic regression
  
  set.seed(seed + 10000 + n)
  
  fold_by_group <- sample(
    rep(
      seq_len(cv_folds),
      length.out = train_reps
    )
  )
  
  fold_id <- fold_by_group[
    dat$groups[train_idx]
  ]
  
  
  # ----------------------------------------------------------
  # REPRESENTATIONS
  # ----------------------------------------------------------
  
  representations <- list(
    
    "PowerScan" =
      dat$power_features,
    
    "Direct family scores" =
      dat$direct_family_scores,
    
    "Direct full library" =
      dat$direct_features
  )
  
  
  # ----------------------------------------------------------
  # TEST EACH REPRESENTATION
  # ----------------------------------------------------------
  
  for (representation in names(representations)) {
    
    X <- representations[[representation]]
    
    X_train <- X[train_idx, , drop = FALSE]
    
    X_test <- X[test_idx, , drop = FALSE]
    
    
    # Select K and scaling using grouped CV
    
    best <- tune_knn(
      X_train,
      y_train,
      fold_id
    )
    
    
    # Three classifier configurations
    
    configs <- data.frame(
      
      classifier = c(
        "KNN-9 unscaled",
        "KNN-9 scaled",
        "KNN tuned"
      ),
      
      k = c(
        9,
        9,
        best$k
      ),
      
      scaled = c(
        FALSE,
        TRUE,
        best$scaled
      )
    )
    
    
    # --------------------------------------------------------
    # EVALUATE ON HELD-OUT TEST DATA
    # --------------------------------------------------------
    
    for (j in seq_len(nrow(configs))) {
      
      start <- proc.time()[3]
      
      predicted <- run_knn(
        
        X_train = X_train,
        
        y_train = y_train,
        
        X_test = X_test,
        
        k = configs$k[j],
        
        scaled = configs$scaled[j]
      )
      
      elapsed <- proc.time()[3] - start
      
      accuracy <- mean(predicted == y_test)
      
      counter <- counter + 1
      
      knn_results[[counter]] <- data.frame(
        
        n = n,
        
        representation = representation,
        
        classifier = configs$classifier[j],
        
        features = ncol(X),
        
        k = configs$k[j],
        
        scaled = configs$scaled[j],
        
        accuracy = accuracy,
        
        macro_F1 = macro_f1(
          y_test,
          predicted
        ),
        
        seconds = elapsed
      )
      
      knn_predictions[[counter]] <- data.frame(
        
        n = n,
        
        representation = representation,
        
        classifier = configs$classifier[j],
        
        actual = y_test,
        
        predicted = predicted
      )
      
      cat(
        representation,
        "|", configs$classifier[j],
        "| K =", configs$k[j],
        "| Scaled =", configs$scaled[j],
        "| Accuracy:",
        sprintf("%.2f%%", 100 * accuracy),
        "\n"
      )
    }
  }
  
  rm(dat)
  
  invisible(gc())
}


# ============================================================
# 5. COMBINE KNN RESULTS
# ============================================================

knn_results_df <- do.call(
  rbind,
  knn_results
)

knn_predictions_df <- do.call(
  rbind,
  knn_predictions
)

rownames(knn_results_df) <- NULL


# ============================================================
# 6. OVERALL KNN RANKING
# ============================================================

knn_summary <- aggregate(
  
  cbind(accuracy, macro_F1, seconds) ~
    representation + classifier + features,
  
  data = knn_results_df,
  
  FUN = mean
)

knn_summary$accuracy <- round(
  100 * knn_summary$accuracy,
  2
)

knn_summary$macro_F1 <- round(
  100 * knn_summary$macro_F1,
  2
)

knn_summary <- knn_summary[
  order(-knn_summary$accuracy),
]

cat("\nOVERALL KNN RANKING\n\n")

print(
  knn_summary,
  row.names = FALSE
)


# ============================================================
# 7. COMPARE WITH PREVIOUS LOGISTIC REGRESSION
# ============================================================

comparison <- rbind(
  
  data.frame(
    method = summary_results$method,
    features = summary_results$features,
    accuracy = summary_results$accuracy
  ),
  
  data.frame(
    method = paste(
      knn_summary$representation,
      knn_summary$classifier,
      sep = " + "
    ),
    features = knn_summary$features,
    accuracy = knn_summary$accuracy
  )
)

comparison <- comparison[
  order(-comparison$accuracy),
]

cat("\nFINAL BENCHMARK COMPARISON\n\n")

print(
  comparison,
  row.names = FALSE
)


# ============================================================
# 8. ACCURACY BY SAMPLE SIZE
# ============================================================

knn_results_df$method <- paste(
  knn_results_df$representation,
  knn_results_df$classifier,
  sep = " + "
)

knn_accuracy_table <- reshape(
  
  knn_results_df[
    , c("method", "n", "accuracy")
  ],
  
  idvar = "method",
  
  timevar = "n",
  
  direction = "wide"
)

accuracy_cols <- grep(
  "^accuracy\\.",
  names(knn_accuracy_table),
  value = TRUE
)

knn_accuracy_table[accuracy_cols] <-
  lapply(
    knn_accuracy_table[accuracy_cols],
    function(x) round(100 * x, 2)
  )

knn_accuracy_table$Mean <- round(
  rowMeans(
    knn_accuracy_table[accuracy_cols]
  ),
  2
)

knn_accuracy_table <- knn_accuracy_table[
  order(-knn_accuracy_table$Mean),
]

cat("\nACCURACY BY SAMPLE SIZE (%)\n\n")

print(
  knn_accuracy_table,
  row.names = FALSE
)


# ============================================================
# 9. BEST K VALUES FOR POWERSCAN
# ============================================================

cat("\nSELECTED POWERSCAN CONFIGURATIONS\n\n")

print(
  
  knn_results_df[
    knn_results_df$representation == "PowerScan" &
      knn_results_df$classifier == "KNN tuned",
    c("n", "k", "scaled", "accuracy")
  ],
  
  row.names = FALSE
)


# ============================================================
# 10. POWERSCAN ACCURACY BY FUNCTIONAL FAMILY
# ============================================================

ps <- knn_predictions_df[
  knn_predictions_df$representation == "PowerScan" &
    knn_predictions_df$classifier == "KNN tuned",
]

ps$correct <- as.numeric(
  ps$actual == ps$predicted
)

ps_class_accuracy <- aggregate(
  correct ~ actual,
  data = ps,
  FUN = mean
)

ps_class_accuracy$accuracy <- round(
  100 * ps_class_accuracy$correct,
  2
)

cat("\nPOWERSCAN KNN ACCURACY BY FAMILY\n\n")

print(
  ps_class_accuracy[, c("actual", "accuracy")],
  row.names = FALSE
)


# ============================================================
# 11. FINISH
# ============================================================

cat("\nTotal execution time:\n")

print(Sys.time() - start_time)

print(comparison)
print(knn_accuracy_table)
