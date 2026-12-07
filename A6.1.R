# ============================================================
# POWERSCAN A6.1
# ACCURACY AND COMPUTATIONAL COST BENCHMARK
# ============================================================

library(RANN)

# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2030

n <- 1000

noise <- 0.5

train_reps <- 1000
validation_reps <- 150
test_reps <- 250

x_range <- c(0.5, 6)

power_grid <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)

# Increase to 3 for more reliable timing measurements
benchmark_repeats <- 1L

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

non_null <- families[-1]

methods <- c(
  "PS_R2",
  "PS_MAE",
  "PS_Kurtosis",
  "PS_All_Unsigned",
  "Direct8_KNN"
)

experiment_start <- Sys.time()


# ============================================================
# 2. FUNCTION LIBRARY
# ============================================================

spec <- function(family, fn, ...) {
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}

function_library <- list(
  
  positive_power = spec(
    "Power",
    function(x, p) x^p,
    p = c(0.25, 0.5, 1, 1.5, 2, 3, 4)
  ),
  
  negative_power = spec(
    "Power",
    function(x, p) x^(-p),
    p = c(0.5, 1, 1.5, 2, 3)
  ),
  
  shifted_quadratic = spec(
    "Power",
    function(x, c) (x-c)^2,
    c = c(1, 2, 3, 4, 5)
  ),
  
  mixed_polynomial = spec(
    "Power",
    function(x, a) x/6+a*(x/6)^3,
    a = c(0.5, 1, 2, 4, 6)
  ),
  
  logarithmic = spec(
    "Logarithmic",
    function(x, c) log(x+c),
    c = c(0, 0.25, 0.75, 1.5, 3)
  ),
  
  exponential_growth = spec(
    "Exponential",
    function(x, k) exp(k*x),
    k = c(0.1, 0.3, 0.5, 1, 1.5, 2)
  ),
  
  exponential_decay = spec(
    "Exponential",
    function(x, k) exp(-k*x),
    k = c(0.1, 0.3, 0.5, 1, 1.5, 2)
  ),
  
  periodic = spec(
    "Trigonometric",
    function(x, k, phi) sin(k*x+phi),
    k = c(0.5, 1, 1.5, 2.5, 3.5, 4.5),
    phi = c(0, pi/4, pi/2, 3*pi/4)
  ),
  
  saturation = spec(
    "Saturation",
    function(x, p, c) x^p/(x^p+c^p),
    p = c(0.4, 0.6, 0.8, 1),
    c = c(0.5, 1.5, 2.5, 4, 6)
  ),
  
  sigmoid = spec(
    "Sigmoid",
    function(x, k, c) plogis(k*(x-c)),
    k = c(1, 2, 3.5, 5),
    c = c(1.25, 2.5, 3.75, 5)
  ),
  
  gaussian_peak = spec(
    "Localised",
    function(x, c, s) {
      exp(-(x-c)^2/(2*s^2))
    },
    c = c(1.25, 2.5, 3.75, 5),
    s = c(0.25, 0.5, 1, 1.5)
  ),
  
  hinge = spec(
    "Threshold",
    function(x, c) pmax(0, x-c),
    c = c(1.5, 2, 3, 4, 4.75)
  ),
  
  discontinuity = spec(
    "Threshold",
    function(x, c) as.numeric(x>c),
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
# 3. CONTINUOUS SIGNAL GENERATION
# ============================================================

generate_signal <- function(x, family) {
  
  if (family == "None") {
    return(sample(c(-1, 1), length(x), TRUE))
  }
  
  chosen <- sample(
    family_specs[[family]],
    1
  )
  
  s <- function_library[[chosen]]
  
  parameters <- lapply(
    s$parameters,
    function(v) runif(1, min(v), max(v))
  )
  
  if (chosen == "periodic") {
    parameters$phi <- runif(1, 0, 2*pi)
  }
  
  mu <- do.call(
    s$fn,
    c(list(x = x), parameters)
  )
  
  stopifnot(
    all(is.finite(mu)),
    sd(mu) > 1e-12
  )
  
  (mu-mean(mu))/sd(mu)
}


# ============================================================
# 4. BUILD DIRECT-FITTING LIBRARY
# ============================================================

dense_grid <- function(v) {
  
  v <- sort(unique(v))
  
  a <- head(v, -1)
  b <- tail(v, -1)
  
  sort(unique(c(
    v,
    a+(b-a)/3,
    a+2*(b-a)/3
  )))
}

templates <- list()

for (nm in names(function_library)) {
  
  s <- function_library[[nm]]
  
  grids <- lapply(s$parameters, dense_grid)
  
  if (nm == "periodic") {
    
    m <- length(grids$phi)
    
    grids$phi <- seq(
      0, pi,
      length.out = m+1
    )[seq_len(m)]
  }
  
  grid <- do.call(
    expand.grid,
    c(
      grids,
      list(KEEP.OUT.ATTRS = FALSE)
    )
  )
  
  for (j in seq_len(nrow(grid))) {
    
    templates[[length(templates)+1]] <- list(
      family = s$family,
      fn = s$fn,
      parameters = as.list(
        grid[j, , drop = FALSE]
      )
    )
  }
}

template_families <- vapply(
  templates,
  function(t) t$family,
  character(1)
)

family_cols <- lapply(
  non_null,
  function(f) which(template_families == f)
)

names(family_cols) <- non_null

cat("Direct templates:", length(templates), "\n")


# ============================================================
# 5. GENERATE IDENTICAL RAW DATA FOR ALL METHODS
#
# Data generation is excluded from benchmark timing.
# All nine responses within each group share X.
# ============================================================

generate_group <- function() {
  
  x <- runif(n, x_range[1], x_range[2])
  
  MU <- vapply(
    families,
    function(f) generate_signal(x, f),
    numeric(n)
  )
  
  E <- matrix(
    sample(c(-1, 1), n*length(families), TRUE),
    nrow = n
  )
  
  E[, 1] <- 0
  
  Y <- MU+noise*E
  
  # Random vertical reflection, as in A6
  
  direction <- sample(
    c(-1, 1),
    length(families),
    TRUE
  )
  
  Y <- sweep(Y, 2, direction, "*")
  
  list(
    x = x,
    Y = Y
  )
}


split_sizes <- c(
  train = train_reps,
  validation = validation_reps,
  test = test_reps
)

raw_data <- list()

cat("\nGenerating shared raw datasets...\n")

for (i in seq_along(split_sizes)) {
  
  set.seed(seed+n*10+i)
  
  raw_data[[names(split_sizes)[i]]] <- lapply(
    seq_len(split_sizes[i]),
    function(j) generate_group()
  )
}

all_groups <- c(
  raw_data$train,
  raw_data$validation,
  raw_data$test
)

rm(raw_data)

labels <- rep(
  families,
  times = length(all_groups)
)

split <- rep(
  rep(
    names(split_sizes),
    times = split_sizes
  ),
  each = length(families)
)

train_idx <- which(split == "train")
val_idx <- which(split == "validation")
test_idx <- which(split == "test")

y_train <- labels[train_idx]
y_val <- labels[val_idx]
y_test <- labels[test_idx]

cat("Total datasets:", length(labels), "\n")

cat(
  "Total response observations:",
  length(labels)*n,
  "\n"
)

cat(
  "Raw data memory:",
  round(
    as.numeric(object.size(all_groups))/1024^2,
    2
  ),
  "MiB\n"
)


# ============================================================
# 6. STANDARDISATION
# ============================================================

normalise <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  spread <- sqrt(colMeans(M^2))
  
  invalid <- spread < 1e-12
  
  spread[invalid] <- 1
  
  M <- sweep(M, 2, spread, "/")
  
  if (any(invalid)) {
    M[, invalid] <- 0
  }
  
  M
}


# ============================================================
# 7. POWERSCAN TRANSFORMATIONS
# ============================================================

power_transform <- function(x, p) {
  
  if (p == 0) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}

get_power_matrix <- function(x) {
  
  normalise(
    
    vapply(
      
      power_grid,
      
      function(p) power_transform(x, p),
      
      numeric(length(x))
    )
  )
}


# ============================================================
# 8. POWERSCAN FEATURE EXTRACTION
#
# Each method calculates ONLY its required measurements.
# All Unsigned reuses the same residual matrix internally.
# ============================================================

extract_powerscan <- function(x, Y, method) {
  
  Z <- get_power_matrix(x)
  
  Y <- normalise(Y)
  
  n_obs <- nrow(Y)
  
  m <- ncol(Y)
  
  q <- ncol(Z)
  
  R <- crossprod(Y, Z)/n_obs
  
  R <- pmin(pmax(R, -1), 1)
  
  R2 <- R^2
  
  
  # R2 requires no explicit residual calculation
  
  if (method == "PS_R2") {
    return(R2)
  }
  
  
  need_mae <- method %in% c(
    "PS_MAE",
    "PS_All_Unsigned"
  )
  
  need_kurtosis <- method %in% c(
    "PS_Kurtosis",
    "PS_All_Unsigned"
  )
  
  need_all <- method == "PS_All_Unsigned"
  
  
  if (need_mae) {
    MAE <- matrix(0, m, q)
  }
  
  if (need_kurtosis) {
    KURT <- matrix(0, m, q)
  }
  
  if (need_all) {
    SKEW <- matrix(0, m, q)
    MAX_RES <- matrix(0, m, q)
  }
  
  
  for (i in seq_len(m)) {
    
    fitted <- sweep(
      Z, 2, R[i, ], "*"
    )
    
    residuals <- matrix(
      Y[, i],
      nrow = n_obs,
      ncol = q
    )-fitted
    
    residuals <- sweep(
      residuals,
      2,
      colMeans(residuals),
      "-"
    )
    
    
    if (need_mae || need_all) {
      
      abs_res <- abs(residuals)
      
      MAE[i, ] <- colMeans(abs_res)
    }
    
    
    if (need_all) {
      
      MAX_RES[i, ] <- apply(
        abs_res, 2, max
      )
    }
    
    
    if (need_kurtosis) {
      
      variance <- colMeans(residuals^2)
      
      valid <- variance > 1e-12
      
      if (any(valid)) {
        
        U <- sweep(
          residuals[, valid, drop = FALSE],
          2,
          sqrt(variance[valid]),
          "/"
        )
        
        KURT[i, valid] <-
          colMeans(U^4)-3
        
        if (need_all) {
          
          SKEW[i, valid] <-
            abs(colMeans(U^3))
        }
      }
    }
  }
  
  
  if (method == "PS_MAE") {
    return(MAE)
  }
  
  if (method == "PS_Kurtosis") {
    return(KURT)
  }
  
  if (need_all) {
    
    return(
      cbind(
        R2,
        MAE,
        SKEW,
        KURT,
        MAX_RES
      )
    )
  }
  
  stop("Unknown method.")
}


# ============================================================
# 9. EXHAUSTIVE DIRECT-FITTING ENGINE
#
# Optimised matrix implementation, not repeated lm() calls.
# 619 candidate functions -> 8 maximum R2 values.
# ============================================================

extract_direct8 <- function(x, Y) {
  
  F <- vapply(
    
    templates,
    
    function(t) {
      
      do.call(
        t$fn,
        c(list(x = x), t$parameters)
      )
    },
    
    numeric(length(x))
  )
  
  F <- normalise(F)
  
  Y <- normalise(Y)
  
  R2 <- (
    crossprod(Y, F)/nrow(Y)
  )^2
  
  R2 <- pmin(R2, 1)
  
  D8 <- vapply(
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
  
  D8
}


# ============================================================
# 10. EXTRACT ONE COMPLETE FEATURE POOL
# ============================================================

extract_pool <- function(groups, method) {
  
  output <- lapply(
    
    groups,
    
    function(group) {
      
      if (method == "Direct8_KNN") {
        
        extract_direct8(
          group$x,
          group$Y
        )
        
      } else {
        
        extract_powerscan(
          group$x,
          group$Y,
          method
        )
      }
    }
  )
  
  do.call(rbind, output)
}


# ============================================================
# 11. KNN VOTING
# ============================================================

knn_vote <- function(indices, y_train, ks) {
  
  indices <- as.matrix(indices)
  
  ks <- sort(unique(ks))
  
  ids <- match(y_train, families)
  
  votes <- matrix(
    0L,
    nrow(indices),
    length(families)
  )
  
  predictions <- matrix(
    NA_character_,
    nrow(indices),
    length(ks)
  )
  
  colnames(predictions) <- as.character(ks)
  
  for (j in seq_len(max(ks))) {
    
    positions <- cbind(
      seq_len(nrow(indices)),
      ids[indices[, j]]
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
      
      k = max(k_values),
      
      eps = 0
    )
    
    pred <- knn_vote(
      nn$nn.idx,
      y_train,
      k_values
    )
    
    accuracy <- colMeans(pred == y_val)
    
    j <- which.max(accuracy)
    
    if (accuracy[j] > best_accuracy) {
      
      best_accuracy <- accuracy[j]
      
      best_k <- k_values[j]
      
      best_scaled <- scaled
    }
  }
  
  list(
    
    X_train = if (best_scaled) {
      standardise(X_train)
    } else {
      X_train
    },
    
    y_train = y_train,
    
    centre = centre,
    
    spread = spread,
    
    k = best_k,
    
    scaled = best_scaled,
    
    validation_accuracy = best_accuracy
  )
}


# ============================================================
# 13. PREDICTION
# ============================================================

predict_knn <- function(model, X_test) {
  
  if (model$scaled) {
    
    X_test <- sweep(
      sweep(
        X_test,
        2,
        model$centre,
        "-"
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
# 14. NUMERICAL SANITY CHECKS AND WARM-UP
# ============================================================

group <- all_groups[[1]]

P_R2 <- extract_powerscan(
  group$x, group$Y, "PS_R2"
)

P_MAE <- extract_powerscan(
  group$x, group$Y, "PS_MAE"
)

P_KURT <- extract_powerscan(
  group$x, group$Y, "PS_Kurtosis"
)

P_ALL <- extract_powerscan(
  group$x, group$Y, "PS_All_Unsigned"
)

q <- length(power_grid)

stopifnot(
  
  max(abs(
    P_R2-P_ALL[, seq_len(q)]
  )) < 1e-10,
  
  max(abs(
    P_MAE-P_ALL[, q+seq_len(q)]
  )) < 1e-10,
  
  max(abs(
    P_KURT-P_ALL[, 3*q+seq_len(q)]
  )) < 1e-10
)

reference <- cor(
  group$Y,
  get_power_matrix(group$x)
)^2

stopifnot(
  max(abs(reference-P_R2)) < 1e-8
)

invisible(
  extract_direct8(group$x, group$Y)
)

# Warm up nearest-neighbour search

invisible(
  RANN::nn2(
    P_R2,
    P_R2,
    k = 1,
    eps = 0
  )
)

cat("\nNumerical checks passed.\n")


# ============================================================
# 15. INDEPENDENT SPEED BENCHMARK
# ============================================================

results <- list()

for (method in methods) {
  
  cat("\n====================================\n")
  cat("BENCHMARKING:", method, "\n")
  cat("====================================\n")
  
  extraction_times <- numeric(benchmark_repeats)
  
  training_times <- numeric(benchmark_repeats)
  
  prediction_times <- numeric(benchmark_repeats)
  
  
  for (r in seq_len(benchmark_repeats)) {
    
    invisible(gc())
    
    
    # --------------------------------------------------------
    # FEATURE EXTRACTION
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    X <- extract_pool(
      all_groups,
      method
    )
    
    extraction_times[r] <-
      proc.time()[["elapsed"]]-start
    
    stopifnot(
      all(is.finite(X)),
      nrow(X) == length(labels)
    )
    
    
    # --------------------------------------------------------
    # TRAINING AND VALIDATION
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    model <- train_knn(
      
      X[train_idx, , drop = FALSE],
      
      y_train,
      
      X[val_idx, , drop = FALSE],
      
      y_val
    )
    
    training_times[r] <-
      proc.time()[["elapsed"]]-start
    
    
    # --------------------------------------------------------
    # TEST PREDICTION
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    predicted <- predict_knn(
      
      model,
      
      X[test_idx, , drop = FALSE]
    )
    
    prediction_times[r] <-
      proc.time()[["elapsed"]]-start
    
    
    accuracy <- 100*mean(
      predicted == y_test
    )
    
    feature_count <- ncol(X)
    
    feature_memory <-
      as.numeric(object.size(X))/1024^2
    
    cat(
      "Repeat:", r,
      "| Accuracy:", round(accuracy, 2),
      "| Extraction:", round(extraction_times[r], 3),
      "seconds\n"
    )
    
    rm(X)
    
    invisible(gc())
  }
  
  
  total_times <-
    extraction_times+
    training_times+
    prediction_times
  
  results[[method]] <- data.frame(
    
    method = method,
    
    features = feature_count,
    
    transformations = if (
      method == "Direct8_KNN"
    ) {
      length(templates)
    } else {
      length(power_grid)
    },
    
    accuracy = accuracy,
    
    validation_accuracy =
      100*model$validation_accuracy,
    
    k = model$k,
    
    scaled = model$scaled,
    
    extraction_seconds =
      median(extraction_times),
    
    training_seconds =
      median(training_times),
    
    prediction_seconds =
      median(prediction_times),
    
    total_seconds =
      median(total_times),
    
    feature_memory_MiB =
      feature_memory
  )
}


# ============================================================
# 16. COMBINE RESULTS
# ============================================================

benchmark <- do.call(
  rbind,
  results
)

rownames(benchmark) <- NULL

direct <- benchmark[
  benchmark$method == "Direct8_KNN",
]

original <- benchmark[
  benchmark$method == "PS_R2",
]


# Relative speed against exhaustive fitting

benchmark$extraction_speedup <-
  
  direct$extraction_seconds /
  
  pmax(
    benchmark$extraction_seconds,
    1e-10
  )

benchmark$total_speedup <-
  
  direct$total_seconds /
  
  pmax(
    benchmark$total_seconds,
    1e-10
  )


# Accuracy difference against exhaustive fitting

benchmark$accuracy_vs_direct <-
  
  benchmark$accuracy-direct$accuracy


# Additional feature extraction cost relative to R2

benchmark$cost_vs_R2 <-
  
  benchmark$extraction_seconds /
  
  pmax(
    original$extraction_seconds,
    1e-10
  )


# Extraction throughput

benchmark$datasets_per_second <-
  
  length(labels) /
  
  pmax(
    benchmark$extraction_seconds,
    1e-10
  )


# ============================================================
# 17. ACCURACY TABLE
# ============================================================

accuracy_table <- benchmark[, c(
  
  "method",
  
  "transformations",
  
  "features",
  
  "accuracy",
  
  "accuracy_vs_direct",
  
  "k",
  
  "scaled"
)]

accuracy_table <- accuracy_table[
  order(-accuracy_table$accuracy),
]

cat("\n====================================\n")
cat("CLASSIFICATION ACCURACY\n")
cat("====================================\n\n")

print(
  accuracy_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 18. COMPUTATIONAL COST TABLE
# ============================================================

speed_table <- benchmark[, c(
  
  "method",
  
  "extraction_seconds",
  
  "training_seconds",
  
  "prediction_seconds",
  
  "total_seconds",
  
  "extraction_speedup",
  
  "total_speedup"
)]

speed_table <- speed_table[
  order(speed_table$total_seconds),
]

cat("\n====================================\n")
cat("COMPUTATIONAL COST\n")
cat("====================================\n\n")

print(
  speed_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 19. FEATURE EXTRACTION EFFICIENCY
# ============================================================

efficiency_table <- benchmark[, c(
  
  "method",
  
  "features",
  
  "cost_vs_R2",
  
  "datasets_per_second",
  
  "feature_memory_MiB"
)]

cat("\n====================================\n")
cat("FEATURE EXTRACTION EFFICIENCY\n")
cat("====================================\n\n")

print(
  efficiency_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 20. FINAL COMPARISON
# ============================================================

all_unsigned <- benchmark[
  benchmark$method == "PS_All_Unsigned",
]

cat("\n====================================\n")
cat("ALL UNSIGNED VS EXHAUSTIVE DIRECT8\n")
cat("====================================\n")

cat(
  "\nAccuracy difference:",
  round(all_unsigned$accuracy_vs_direct, 3),
  "percentage points\n"
)

cat(
  "Feature extraction speedup:",
  round(all_unsigned$extraction_speedup, 3),
  "times\n"
)

cat(
  "Total speedup:",
  round(all_unsigned$total_speedup, 3),
  "times\n"
)

cat(
  "Feature extraction cost relative to original R2:",
  round(all_unsigned$cost_vs_R2, 3),
  "times\n"
)

cat(
  "\nTotal experiment time:\n"
)

print(Sys.time()-experiment_start)


print(accuracy_table, row.names = FALSE)
print(speed_table, row.names = FALSE)
print(efficiency_table, row.names = FALSE)



print(accuracy_table, row.names = FALSE)