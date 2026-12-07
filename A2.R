# ============================================================
# POWERSCAN A2 - KNN VS LOGISTIC REGRESSION
# Standalone experiment
# ============================================================

library(class)
library(glmnet)

# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2027

sample_sizes <- c(50, 200, 500, 1000, 5000)

train_reps <- 100
test_reps <- 50

noise_level <- 1
x_range <- c(0.5, 6)

power_range <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)
scaling_options <- c(FALSE, TRUE)

cv_folds <- 5

dense_direct <- TRUE

run_full_direct_knn <- TRUE
run_full_direct_lr <- FALSE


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

spec <- function(family, fn, ...) {
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}

function_library <- list(
  
  # POWER
  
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
  
  # LOGARITHMIC
  
  logarithmic = spec(
    "F2_Logarithmic",
    function(x, c) log(x + c),
    c = c(0, 0.25, 0.75, 1.5, 3)
  ),
  
  # EXPONENTIAL
  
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
  
  # TRIGONOMETRIC
  
  periodic = spec(
    "F4_Trigonometric",
    function(x, k, phi) sin(k * x + phi),
    k = c(0.5, 1, 1.5, 2.5, 3.5, 4.5),
    phi = c(0, pi/4, pi/2, 3*pi/4)
  ),
  
  # SATURATION
  
  saturation = spec(
    "F5_Saturation",
    function(x, p, c) {
      x^p / (x^p + c^p)
    },
    p = c(0.4, 0.6, 0.8, 1),
    c = c(0.5, 1.5, 2.5, 4, 6)
  ),
  
  # SIGMOID
  
  sigmoid = spec(
    "F6_Sigmoid",
    function(x, k, c) plogis(k * (x - c)),
    k = c(1, 2, 3.5, 5),
    c = c(1.25, 2.5, 3.75, 5)
  ),
  
  # LOCALISED
  
  gaussian_peak = spec(
    "F7_Localised",
    function(x, c, s) {
      exp(-(x - c)^2 / (2 * s^2))
    },
    c = c(1.25, 2.5, 3.75, 5),
    s = c(0.25, 0.5, 1, 1.5)
  ),
  
  # THRESHOLD
  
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
# 3. PARAMETER GRIDS
# ============================================================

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
  
  stop("Invalid parameter mode")
}

make_grid <- function(s, mode) {
  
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
  make_grid,
  mode = "train"
)

test_grids <- lapply(
  function_library,
  make_grid,
  mode = "test"
)

direct_grids <- lapply(
  function_library,
  make_grid,
  mode = "direct"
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
# 4. GENERATE SIGNAL AND NOISE
# ============================================================

generate_signal <- function(x, family, mode) {
  
  if (family == "F0_None") {
    return(rep(0, length(x)))
  }
  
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
  
  row_id <- sample.int(nrow(grid), 1)
  
  parameters <- as.list(
    grid[row_id, , drop = FALSE]
  )
  
  do.call(
    s$fn,
    c(list(x = x), parameters)
  )
}

generate_response <- function(x, family, mode) {
  
  mu <- generate_signal(x, family, mode)
  
  signal_sd <- sd(mu)
  
  if (signal_sd > 1e-12) {
    
    mu <- (mu - mean(mu)) / signal_sd
    
  } else {
    
    mu <- rep(0, length(x))
  }
  
  # Constant-magnitude noise
  
  epsilon <- noise_level * sample(
    c(-1, 1),
    length(x),
    replace = TRUE
  )
  
  mu + epsilon
}


# ============================================================
# 5. MATRIX NORMALISATION
# ============================================================

normalise_columns <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(M, 2, colMeans(M), "-")
  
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
# 6. POWERSCAN: ONE TERM, STEP 1, R2 ONLY
# ============================================================

power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
    return(log(x))
  }
  
  expm1(p * log(x)) / p
}

powerscan <- function(x, Y_normalised) {
  
  Z <- vapply(
    power_range,
    function(p) power_transform(x, p),
    numeric(length(x))
  )
  
  Z <- normalise_columns(Z)
  
  R2 <- crossprod(Y_normalised, Z)^2
  
  pmin(R2, 1)
}


# ============================================================
# 7. DIRECT FUNCTION LIBRARY
# ============================================================

direct_templates <- list()

counter <- 0

for (name in names(function_library)) {
  
  s <- function_library[[name]]
  
  grid <- direct_grids[[name]]
  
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

cat(
  "Number of direct templates:",
  length(direct_templates),
  "\n"
)

cat(
  "PowerScan features:",
  length(power_range),
  "\n"
)


# ============================================================
# 8. DIRECT FITTING
# ============================================================

direct_fitting <- function(x, Y_normalised) {
  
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
  
  F <- normalise_columns(F)
  
  R2 <- crossprod(Y_normalised, F)^2
  
  pmin(R2, 1)
}


get_family_scores <- function(R2) {
  
  result <- vapply(
    
    families[-1],
    
    function(family) {
      
      cols <- which(
        template_families == family
      )
      
      apply(
        R2[, cols, drop = FALSE],
        1,
        max
      )
    },
    
    numeric(nrow(R2))
  )
  
  colnames(result) <- families[-1]
  
  result
}


# ============================================================
# 9. GENERATE TRAINING AND TEST DATA
# ============================================================

generate_experiment <- function(n) {
  
  set.seed(seed + n)
  
  total_reps <- train_reps + test_reps
  
  total_rows <- total_reps * length(families)
  
  labels <- rep(
    families,
    times = total_reps
  )
  
  groups <- rep(
    seq_len(total_reps),
    each = length(families)
  )
  
  mode <- ifelse(
    groups <= train_reps,
    "train",
    "test"
  )
  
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
  
  for (rep_id in seq_len(total_reps)) {
    
    current_mode <- if (rep_id <= train_reps) {
      "train"
    } else {
      "test"
    }
    
    x <- runif(n, x_range[1], x_range[2])
    
    Y <- vapply(
      
      families,
      
      function(family) {
        generate_response(
          x,
          family,
          current_mode
        )
      },
      
      numeric(n)
    )
    
    stopifnot(
      all(is.finite(Y)),
      all(apply(Y, 2, sd) > 1e-12)
    )
    
    Y_normalised <- normalise_columns(Y)
    
    rows <- (
      (rep_id - 1) * length(families) + 1
    ):(
      rep_id * length(families)
    )
    
    start <- proc.time()[3]
    
    power_features[rows, ] <- powerscan(
      x,
      Y_normalised
    )
    
    power_time <- power_time +
      proc.time()[3] - start
    
    start <- proc.time()[3]
    
    direct_features[rows, ] <- direct_fitting(
      x,
      Y_normalised
    )
    
    direct_time <- direct_time +
      proc.time()[3] - start
    
    if (rep_id %% 25 == 0) {
      
      cat(
        "n =", n,
        "| Generated:", rep_id,
        "/", total_reps,
        "\n"
      )
    }
  }
  
  stopifnot(
    all(is.finite(power_features)),
    all(is.finite(direct_features))
  )
  
  list(
    labels = labels,
    groups = groups,
    mode = mode,
    
    power = power_features,
    
    direct_full = direct_features,
    
    direct_family = get_family_scores(
      direct_features
    ),
    
    power_time = power_time,
    direct_time = direct_time
  )
}


# ============================================================
# 10. KNN CLASSIFIER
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
# 11. KNN CROSS-VALIDATION
# ============================================================

tune_knn <- function(X, y, fold_id) {
  
  configs <- expand.grid(
    k = k_values,
    scaled = scaling_options
  )
  
  configs$cv_accuracy <- NA_real_
  
  for (j in seq_len(nrow(configs))) {
    
    predicted <- character(length(y))
    
    for (fold in sort(unique(fold_id))) {
      
      validation <- which(fold_id == fold)
      
      training <- which(fold_id != fold)
      
      predicted[validation] <- run_knn(
        
        X_train = X[
          training, , drop = FALSE
        ],
        
        y_train = y[training],
        
        X_test = X[
          validation, , drop = FALSE
        ],
        
        k = configs$k[j],
        
        scaled = configs$scaled[j]
      )
    }
    
    configs$cv_accuracy[j] <- mean(
      predicted == y
    )
  }
  
  configs[
    which.max(configs$cv_accuracy),
    ,
    drop = FALSE
  ]
}


# ============================================================
# 12. LOGISTIC REGRESSION
# ============================================================

run_lr <- function(
    X_train,
    y_train,
    X_test,
    fold_id
) {
  
  fit <- cv.glmnet(
    x = X_train,
    
    y = factor(y_train, levels = families),
    
    family = "multinomial",
    
    alpha = 0,
    
    foldid = fold_id,
    
    standardize = TRUE,
    
    type.measure = "deviance",
    
    nlambda = 40
  )
  
  as.character(
    predict(
      fit,
      newx = X_test,
      s = "lambda.min",
      type = "class"
    )
  )
}


# ============================================================
# 13. DIRECT MAXIMUM R2 CLASSIFIER
# ============================================================

direct_max_classifier <- function(
    X_train,
    y_train,
    X_test
) {
  
  train_best <- colnames(X_train)[
    max.col(X_train, ties.method = "first")
  ]
  
  train_max <- apply(X_train, 1, max)
  
  thresholds <- sort(unique(c(
    0, train_max, 1
  )))
  
  accuracy <- vapply(
    
    thresholds,
    
    function(t) {
      
      predicted <- ifelse(
        train_max <= t,
        "F0_None",
        train_best
      )
      
      mean(predicted == y_train)
    },
    
    numeric(1)
  )
  
  threshold <- thresholds[
    which.max(accuracy)
  ]
  
  test_best <- colnames(X_test)[
    max.col(X_test, ties.method = "first")
  ]
  
  test_max <- apply(X_test, 1, max)
  
  ifelse(
    test_max <= threshold,
    "F0_None",
    test_best
  )
}


# ============================================================
# 14. EVALUATION METRICS
# ============================================================

macro_f1 <- function(actual, predicted) {
  
  cm <- table(
    factor(actual, levels = families),
    factor(predicted, levels = families)
  )
  
  precision <- diag(cm) /
    pmax(colSums(cm), 1)
  
  recall <- diag(cm) /
    pmax(rowSums(cm), 1)
  
  mean(
    2 * precision * recall /
      pmax(precision + recall, 1e-12)
  )
}


# ============================================================
# 15. RESULTS STORAGE
# ============================================================

results <- list()
predictions <- list()
timings <- list()

counter <- 0

record_result <- function(
    n,
    method,
    features,
    actual,
    predicted,
    k = NA_integer_,
    scaled = NA,
    cv_accuracy = NA_real_
) {
  
  counter <<- counter + 1
  
  accuracy <- mean(actual == predicted)
  
  results[[counter]] <<- data.frame(
    n = n,
    method = method,
    features = features,
    k = k,
    scaled = scaled,
    cv_accuracy = cv_accuracy,
    accuracy = accuracy,
    macro_F1 = macro_f1(actual, predicted)
  )
  
  predictions[[counter]] <<- data.frame(
    n = n,
    method = method,
    actual = actual,
    predicted = predicted
  )
  
  cat(
    method,
    "| Accuracy:",
    sprintf("%.2f%%", 100 * accuracy),
    "\n"
  )
}


# ============================================================
# 16. RUN EXPERIMENT
# ============================================================

experiment_start <- Sys.time()

for (n in sample_sizes) {
  
  cat("\n====================================\n")
  cat("SAMPLE SIZE:", n, "\n")
  cat("====================================\n")
  
  dat <- generate_experiment(n)
  
  train_idx <- which(dat$mode == "train")
  test_idx <- which(dat$mode == "test")
  
  y_train <- dat$labels[train_idx]
  y_test <- dat$labels[test_idx]
  
  # Same grouped CV folds as previous experiment
  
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
  
  cat("Training examples:", length(train_idx), "\n")
  cat("Testing examples:", length(test_idx), "\n\n")
  
  
  # ----------------------------------------------------------
  # REPRESENTATIONS
  # ----------------------------------------------------------
  
  representations <- list(
    
    "PowerScan" =
      dat$power,
    
    "Direct family scores" =
      dat$direct_family
  )
  
  if (run_full_direct_knn || run_full_direct_lr) {
    
    representations[["Direct full library"]] <-
      dat$direct_full
  }
  
  
  # ----------------------------------------------------------
  # CLASSIFIERS
  # ----------------------------------------------------------
  
  for (name in names(representations)) {
    
    X <- representations[[name]]
    
    X_train <- X[train_idx, , drop = FALSE]
    X_test <- X[test_idx, , drop = FALSE]
    
    
    # --------------------------------------------------------
    # LOGISTIC REGRESSION
    # --------------------------------------------------------
    
    if (
      name != "Direct full library" ||
      run_full_direct_lr
    ) {
      
      pred <- run_lr(
        X_train,
        y_train,
        X_test,
        fold_id
      )
      
      record_result(
        n,
        paste(name, "+ LR"),
        ncol(X),
        y_test,
        pred
      )
    }
    
    
    # --------------------------------------------------------
    # KNN
    # --------------------------------------------------------
    
    if (
      name != "Direct full library" ||
      run_full_direct_knn
    ) {
      
      # Fixed KNN-9 without scaling
      
      pred <- run_knn(
        X_train,
        y_train,
        X_test,
        k = 9,
        scaled = FALSE
      )
      
      record_result(
        n,
        paste(name, "+ KNN-9 unscaled"),
        ncol(X),
        y_test,
        pred,
        k = 9,
        scaled = FALSE
      )
      
      
      # Fixed KNN-9 with scaling
      
      pred <- run_knn(
        X_train,
        y_train,
        X_test,
        k = 9,
        scaled = TRUE
      )
      
      record_result(
        n,
        paste(name, "+ KNN-9 scaled"),
        ncol(X),
        y_test,
        pred,
        k = 9,
        scaled = TRUE
      )
      
      
      # KNN selected through cross-validation
      
      best <- tune_knn(
        X_train,
        y_train,
        fold_id
      )
      
      pred <- run_knn(
        X_train,
        y_train,
        X_test,
        k = best$k,
        scaled = best$scaled
      )
      
      record_result(
        n,
        paste(name, "+ KNN tuned"),
        ncol(X),
        y_test,
        pred,
        k = best$k,
        scaled = best$scaled,
        cv_accuracy = best$cv_accuracy
      )
      
      cat(
        "  Selected K:", best$k,
        "| Scaled:", best$scaled,
        "| CV accuracy:",
        round(100 * best$cv_accuracy, 2),
        "%\n"
      )
    }
  }
  
  
  # ----------------------------------------------------------
  # DIRECT MAXIMUM R2
  # ----------------------------------------------------------
  
  pred <- direct_max_classifier(
    
    X_train = dat$direct_family[
      train_idx, , drop = FALSE
    ],
    
    y_train = y_train,
    
    X_test = dat$direct_family[
      test_idx, , drop = FALSE
    ]
  )
  
  record_result(
    n,
    "Direct maximum R2",
    ncol(dat$direct_family),
    y_test,
    pred
  )
  
  
  # ----------------------------------------------------------
  # COMPUTATIONAL COST
  # ----------------------------------------------------------
  
  timings[[as.character(n)]] <- data.frame(
    n = n,
    PowerScan_seconds = dat$power_time,
    Direct_seconds = dat$direct_time,
    
    speed_ratio = dat$direct_time /
      max(dat$power_time, 1e-10)
  )
  
  rm(dat, representations, X, X_train, X_test)
  
  invisible(gc())
}


# ============================================================
# 17. OVERALL RESULTS
# ============================================================

results_df <- do.call(rbind, results)

predictions_df <- do.call(rbind, predictions)

timing_df <- do.call(rbind, timings)

summary_results <- aggregate(
  cbind(accuracy, macro_F1) ~ method + features,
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

summary_results <- summary_results[
  order(-summary_results$accuracy),
]

cat("\n====================================\n")
cat("OVERALL RANKING (%)\n")
cat("====================================\n\n")

print(summary_results, row.names = FALSE)


# ============================================================
# 18. ACCURACY BY SAMPLE SIZE
# ============================================================

accuracy_table <- reshape(
  
  results_df[, c("method", "n", "accuracy")],
  
  idvar = "method",
  
  timevar = "n",
  
  direction = "wide"
)

accuracy_cols <- grep(
  "^accuracy\\.",
  names(accuracy_table),
  value = TRUE
)

accuracy_table$Mean <- rowMeans(
  accuracy_table[accuracy_cols]
)

accuracy_table[c(accuracy_cols, "Mean")] <-
  lapply(
    accuracy_table[c(accuracy_cols, "Mean")],
    function(x) round(100 * x, 2)
  )

accuracy_table <- accuracy_table[
  order(-accuracy_table$Mean),
]

cat("\n====================================\n")
cat("ACCURACY BY SAMPLE SIZE (%)\n")
cat("====================================\n\n")

print(accuracy_table, row.names = FALSE)


# ============================================================
# 19. ACCURACY BY FUNCTIONAL FAMILY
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

cat("\n====================================\n")
cat("ACCURACY BY FUNCTIONAL FAMILY (%)\n")
cat("====================================\n\n")

print(class_table, row.names = FALSE)


# ============================================================
# 20. SELECTED KNN CONFIGURATIONS
# ============================================================

cat("\nSELECTED KNN CONFIGURATIONS\n\n")

print(
  
  results_df[
    grepl("KNN tuned", results_df$method),
    c(
      "n",
      "method",
      "k",
      "scaled",
      "cv_accuracy",
      "accuracy"
    )
  ],
  
  row.names = FALSE
)


# ============================================================
# 21. POWERSCAN: KNN VS LOGISTIC REGRESSION
# ============================================================

ps <- results_df[
  results_df$method %in% c(
    "PowerScan + LR",
    "PowerScan + KNN tuned"
  ),
  c("n", "method", "accuracy")
]

ps_comparison <- reshape(
  ps,
  idvar = "n",
  timevar = "method",
  direction = "wide"
)

ps_comparison$improvement_pp <- round(
  
  100 * (
    ps_comparison[["accuracy.PowerScan + KNN tuned"]] -
      ps_comparison[["accuracy.PowerScan + LR"]]
  ),
  
  2
)

cat("\nPOWERSCAN: KNN IMPROVEMENT OVER LR\n\n")

print(ps_comparison, row.names = FALSE)


# ============================================================
# 22. COMPUTATIONAL COST
# ============================================================

cat("\nFEATURE EXTRACTION TIME\n\n")

print(timing_df, row.names = FALSE)

cat(
  "\nTotal PowerScan extraction time:",
  sum(timing_df$PowerScan_seconds),
  "seconds\n"
)

cat(
  "Total direct extraction time:",
  sum(timing_df$Direct_seconds),
  "seconds\n"
)


# ============================================================
# 23. CONFUSION MATRIX
# ============================================================

show_confusion <- function(
    method_name = "PowerScan + KNN tuned",
    sample_size = 5000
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

cat("\nPOWERSCAN KNN CONFUSION MATRIX: n = 5000\n\n")

print(show_confusion())


# ============================================================
# 24. FINISH
# ============================================================

cat("\n====================================\n")
cat("EXPERIMENT COMPLETED\n")
cat("====================================\n")

print(Sys.time() - experiment_start)