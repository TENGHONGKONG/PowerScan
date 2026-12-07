library(class)
library(dplyr)
library(tidyr)

# ============================================================
# 1. CONFIGURATION
# ============================================================

sample_sizes <- c(50, 200, 500, 1000, 5000)

scenario_ids <- paste0("A", 1:13)

repetitions <- 100

noise_level <- 0.5

x_range <- c(0.5, 6)

data_seed <- 2027

split_seed <- 123

test_fraction <- 0.2

k <- 9

steps <- c(1, 0.5)

power_grid <- seq(-10, 10, by = 0.5)

# Relative weight of residual diagnostic features

residual_weight <- 1


# ============================================================
# 2. LOAD EXISTING DATA
# ============================================================

df <- read.csv(
  "powerscan_output/powerscan_all.csv"
)

feature_map <- read.csv(
  "powerscan_output/feature_map.csv"
)

get_features <- function(step) {
  
  selected <- feature_map[
    feature_map$terms == 1 &
      abs(
        feature_map$power / step -
          round(feature_map$power / step)
      ) < 1e-8,
  ]
  
  selected <- selected[order(selected$power), ]
  
  selected$feature
}


# ============================================================
# 3. TRUE FUNCTION LIBRARY
# ============================================================

true_functions <- list(
  A1  = function(x) rep(0, length(x)),
  A2  = function(x) x,
  A3  = function(x) x^2,
  A4  = function(x) sqrt(x),
  A5  = function(x) x^(-1),
  A6  = function(x) log(x),
  A7  = function(x) exp(x),
  A8  = function(x) sin(x),
  A9  = function(x) x + x^3,
  A10 = function(x) 1 - exp(-x),
  A11 = function(x) (x - 2)^2,
  A12 = function(x) pmax(0, x - 2),
  A13 = function(x) x + 3 * (x > 2)
)


# ============================================================
# 4. POWER TRANSFORMATION
# ============================================================

power_transform <- function(x, i) {
  
  if (abs(i) < 1e-10) {
    return(log(x))
  }
  
  expm1(i * log(x)) / i
}


# ============================================================
# 5. SAFE CORRELATION
# ============================================================

safe_cor <- function(a, b) {
  
  if (sd(a) < 1e-12 || sd(b) < 1e-12) {
    return(0)
  }
  
  cor(a, b)
}


# ============================================================
# 6. RESIDUAL DIAGNOSTICS
# ============================================================

get_residual_features <- function(x, y, Z, r) {
  
  # Select best single-power transformation
  
  best <- which.max(r^2)
  
  # Standardise response
  
  y_std <- as.numeric(scale(y))
  
  z <- Z[, best]
  
  # Residuals from standardised OLS regression
  
  e <- y_std - r[best] * z
  
  # Perfect fit: no residual structure
  
  if (sd(e) < 1e-10) {
    return(rep(0, 6))
  }
  
  # Sort by predictor
  
  idx <- order(x)
  
  x_sorted <- x[idx]
  
  e_sorted <- e[idx]
  
  n <- length(x)
  
  # Divide sorted observations into four regions
  
  bins <- cut(
    seq_len(n),
    breaks = 4,
    labels = FALSE
  )
  
  # Regional residual patterns
  
  regional_means <- vapply(
    1:4,
    function(j) {
      mean(e_sorted[bins == j])
    },
    numeric(1)
  )
  
  # Remaining heteroscedasticity
  
  hetero <- safe_cor(
    abs(e_sorted),
    x_sorted
  )
  
  # Remaining local structure
  
  adjacent <- safe_cor(
    e_sorted[-n],
    e_sorted[-1]
  )
  
  result <- c(
    regional_means,
    hetero,
    adjacent
  )
  
  names(result) <- c(
    "Residual_Q1",
    "Residual_Q2",
    "Residual_Q3",
    "Residual_Q4",
    "Residual_Hetero",
    "Residual_Adjacent"
  )
  
  result
}


# ============================================================
# 7. INITIALISE FEATURE STORAGE
# ============================================================

signed_matrix <- matrix(
  NA_real_,
  nrow = nrow(df),
  ncol = length(power_grid)
)

residual_matrices <- lapply(
  steps,
  function(step) {
    matrix(
      NA_real_,
      nrow = nrow(df),
      ncol = 6
    )
  }
)

names(residual_matrices) <- as.character(steps)

grid_indices <- lapply(
  steps,
  function(step) {
    
    which(
      abs(
        power_grid / step -
          round(power_grid / step)
      ) < 1e-8
    )
    
  }
)

names(grid_indices) <- as.character(steps)

saved_features <- get_features(0.5)

stopifnot(
  length(saved_features) == length(power_grid)
)


# ============================================================
# 8. RECONSTRUCT DATA AND EXTRACT NEW FEATURES
# ============================================================

set.seed(data_seed)

start_time <- Sys.time()

max_reconstruction_error <- 0

for (n in sample_sizes) {
  
  cat("Extracting features | n =", n, "\n")
  
  for (rep_id in seq_len(repetitions)) {
    
    # Same predictor generation as original script
    
    x <- runif(
      n,
      x_range[1],
      x_range[2]
    )
    
    # Generate all power transformations once
    
    Z <- vapply(
      power_grid,
      function(p) power_transform(x, p),
      numeric(n)
    )
    
    Z <- scale(Z)
    
    # Generate responses in original order
    
    for (scenario in scenario_ids) {
      
      mu <- true_functions[[scenario]](x)
      
      signal_sd <- sd(mu)
      
      if (signal_sd < 1e-12) {
        signal_sd <- 1
      }
      
      sigma <- noise_level * signal_sd
      
      epsilon <- sigma * sample(
        c(-1, 1),
        n,
        replace = TRUE
      )
      
      y <- mu + epsilon
      
      dataset_id <- paste0(
        scenario,
        "_n", n,
        "_rep", rep_id
      )
      
      row_id <- match(
        dataset_id,
        df$dataset_id
      )
      
      stopifnot(!is.na(row_id))
      
      # Signed correlation profile
      
      r <- as.numeric(cor(y, Z))
      
      signed_matrix[row_id, ] <- r
      
      # Verify against original saved R2
      
      saved_R2 <- as.numeric(
        unlist(df[row_id, saved_features])
      )
      
      error <- max(abs(r^2 - saved_R2))
      
      max_reconstruction_error <- max(
        max_reconstruction_error,
        error
      )
      
      if (!is.finite(error) || error > 1e-7) {
        
        stop(
          paste(
            "Reconstruction failed:",
            dataset_id
          )
        )
        
      }
      
      # Residual diagnostics for each resolution
      
      for (step in steps) {
        
        key <- as.character(step)
        
        idx <- grid_indices[[key]]
        
        residual_matrices[[key]][row_id, ] <-
          get_residual_features(
            x = x,
            y = y,
            Z = Z[, idx, drop = FALSE],
            r = r[idx]
          )
        
      }
    }
  }
}

stopifnot(all(is.finite(signed_matrix)))

stopifnot(
  all(vapply(
    residual_matrices,
    function(m) all(is.finite(m)),
    logical(1)
  ))
)

cat(
  "\nMaximum reconstruction error:",
  max_reconstruction_error,
  "\n"
)

cat("Feature extraction completed.\n")

print(Sys.time() - start_time)


# ============================================================
# 9. MACRO F1
# ============================================================

macro_f1 <- function(actual, predicted) {
  
  cm <- table(
    factor(actual, levels = scenario_ids),
    factor(predicted, levels = scenario_ids)
  )
  
  precision <- diag(cm) / pmax(colSums(cm), 1)
  
  recall <- diag(cm) / pmax(rowSums(cm), 1)
  
  f1 <- 2 * precision * recall /
    pmax(precision + recall, 1e-12)
  
  mean(f1)
}


# ============================================================
# 10. RUN KNN-9 EXPERIMENTS
# ============================================================

results <- list()

predictions <- list()

counter <- 0

for (n in sample_sizes) {
  
  cat("\n====================================\n")
  cat("Sample size:", n, "\n")
  cat("====================================\n")
  
  rows <- which(df$n == n)
  
  dat <- df[rows, ]
  
  # Same grouped split as previous experiments
  
  set.seed(split_seed)
  
  groups <- unique(dat$group_id)
  
  test_groups <- sample(
    groups,
    round(length(groups) * test_fraction)
  )
  
  train_idx <- which(
    !dat$group_id %in% test_groups
  )
  
  test_idx <- which(
    dat$group_id %in% test_groups
  )
  
  y_train <- dat$scenario[train_idx]
  
  y_test <- dat$scenario[test_idx]
  
  for (step in steps) {
    
    key <- as.character(step)
    
    idx <- grid_indices[[key]]
    
    R2 <- as.matrix(
      dat[, get_features(step), drop = FALSE]
    )
    
    signed <- signed_matrix[
      rows, idx, drop = FALSE
    ]
    
    residuals <- residual_matrices[[key]][
      rows, , drop = FALSE
    ]
    
    representations <- list(
      
      "Ordinary R2" = R2,
      
      "Signed correlation" = signed,
      
      "Signed + Residuals" = cbind(
        signed,
        residual_weight * residuals
      )
    )
    
    for (method in names(representations)) {
      
      X <- representations[[method]]
      
      X_train <- X[train_idx, , drop = FALSE]
      
      X_test <- X[test_idx, , drop = FALSE]
      
      set.seed(split_seed)
      
      start <- proc.time()[3]
      
      pred <- as.character(
        knn(
          train = X_train,
          test = X_test,
          cl = factor(
            y_train,
            levels = scenario_ids
          ),
          k = k
        )
      )
      
      elapsed <- proc.time()[3] - start
      
      counter <- counter + 1
      
      results[[counter]] <- data.frame(
        n = n,
        method = method,
        step = step,
        features = ncol(X),
        accuracy = mean(pred == y_test),
        macro_F1 = macro_f1(y_test, pred),
        seconds = elapsed
      )
      
      predictions[[counter]] <- data.frame(
        n = n,
        method = method,
        step = step,
        dataset_id = dat$dataset_id[test_idx],
        actual = y_test,
        predicted = pred
      )
      
      cat(
        method,
        "| Step:", step,
        "| Accuracy:",
        sprintf(
          "%.2f%%",
          100 * mean(pred == y_test)
        ),
        "\n"
      )
    }
  }
}


# ============================================================
# 11. OVERALL RANKING
# ============================================================

results_df <- bind_rows(results)

predictions_df <- bind_rows(predictions)

summary_results <- results_df |>
  group_by(method, step, features) |>
  summarise(
    accuracy = round(mean(accuracy) * 100, 2),
    macro_F1 = round(mean(macro_F1) * 100, 2),
    mean_seconds = mean(seconds),
    .groups = "drop"
  ) |>
  arrange(desc(accuracy))

cat("\nOVERALL RANKING\n\n")

print(
  summary_results,
  n = Inf,
  width = Inf
)


# ============================================================
# 12. ACCURACY BY SAMPLE SIZE
# ============================================================

accuracy_table <- results_df |>
  select(method, step, n, accuracy) |>
  mutate(accuracy = 100 * accuracy) |>
  pivot_wider(
    names_from = n,
    values_from = accuracy,
    names_prefix = "n_"
  ) |>
  mutate(
    Mean = rowMeans(across(starts_with("n_")))
  ) |>
  mutate(
    across(where(is.numeric), ~ round(.x, 2))
  ) |>
  arrange(desc(Mean))

cat("\nACCURACY BY SAMPLE SIZE (%)\n\n")

print(
  accuracy_table,
  n = Inf,
  width = Inf
)


# ============================================================
# 13. ACCURACY BY FUNCTIONAL CATEGORY
# ============================================================

class_results <- predictions_df |>
  group_by(method, step, actual) |>
  summarise(
    accuracy = 100 * mean(actual == predicted),
    .groups = "drop"
  ) |>
  mutate(
    actual = factor(
      actual,
      levels = scenario_ids
    )
  ) |>
  pivot_wider(
    names_from = actual,
    values_from = accuracy,
    names_sort = TRUE
  ) |>
  mutate(
    across(where(is.numeric), ~ round(.x, 2))
  )

cat("\nACCURACY BY FUNCTIONAL CATEGORY (%)\n\n")

print(
  class_results,
  n = Inf,
  width = Inf
)


# ============================================================
# 14. COMPARE AGAINST PREVIOUS BENCHMARKS
# ============================================================

benchmarks <- data.frame(
  method = c(
    "Direct function fitting",
    "Direct R2 + Logistic regression",
    "Previous PowerScan KNN-9"
  ),
  accuracy = c(
    95.77,
    94.85,
    92.80
  )
)

comparison <- bind_rows(
  
  benchmarks,
  
  summary_results |>
    transmute(
      method = paste(method, "| Step", step),
      accuracy = accuracy
    )
  
) |>
  arrange(desc(accuracy))

cat("\nFINAL BENCHMARK COMPARISON\n\n")

print(comparison, row.names = FALSE)

cat("\nExperiment completed.\n")
