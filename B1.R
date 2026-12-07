# ============================================================
# POWERSCAN B1
# MULTIPLE PREDICTORS AND INTERACTION CLASSIFICATION
# ============================================================

library(RANN)

experiment_start <- Sys.time()


# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2031

n <- 1000

noise <- 0.5

power_grid <- seq(-10, 10, by = 1)

train_reps <- 100
validation_reps <- 30
test_reps <- 50

k_values <- c(1, 3, 5, 7, 9, 15, 25)

families <- c(
  "Power",
  "Exponential",
  "Logarithmic",
  "Sinusoidal"
)

distributions <- c(
  "Uniform",
  "Beta",
  "Truncated_Normal",
  "Truncated_Exponential"
)

x_range <- c(0.5, 6)

q <- length(power_grid)

n_features <- 2*q + 3*q^2


# ============================================================
# 2. GENERATING SCENARIOS
# ============================================================

scenarios <- expand.grid(
  
  family_x1 = families,
  
  family_x2 = families,
  
  interaction = c("No", "Yes"),
  
  KEEP.OUT.ATTRS = FALSE,
  
  stringsAsFactors = FALSE
)

scenarios$pair <- paste(
  scenarios$family_x1,
  scenarios$family_x2,
  sep = "*"
)

scenarios$interaction_type <- ifelse(
  
  scenarios$interaction == "Yes",
  
  scenarios$pair,
  
  "None"
)

cat("\nNumber of scenarios:", nrow(scenarios), "\n")

cat("PowerScan features:", n_features, "\n")

print(scenarios)


# ============================================================
# 3. PREDICTOR DISTRIBUTIONS
#
# All distributions have the same positive support.
# X1 and X2 are independently generated.
# ============================================================

generate_x <- function(n, distribution) {
  
  if (distribution == "Uniform") {
    
    u <- runif(n)
    
  } else if (distribution == "Beta") {
    
    a <- runif(1, 2, 5)
    b <- runif(1, 1, 2)
    
    u <- rbeta(n, a, b)
    
  } else if (distribution == "Truncated_Normal") {
    
    mu <- runif(1, 0.4, 0.6)
    
    sigma <- runif(1, 0.12, 0.22)
    
    lower <- pnorm(0, mu, sigma)
    
    upper <- pnorm(1, mu, sigma)
    
    u <- qnorm(
      runif(n, lower, upper),
      mu,
      sigma
    )
    
  } else if (
    distribution == "Truncated_Exponential"
  ) {
    
    rate <- runif(1, 1.5, 4)
    
    u <- -log1p(
      -runif(n)*(1-exp(-rate))
    )/rate
    
  } else {
    
    stop("Unknown distribution.")
  }
  
  x_range[1] +
    diff(x_range)*u
}


# ============================================================
# 4. GENERATING FUNCTION LIBRARY
#
# Parameters are continuously sampled.
# ============================================================

generate_function <- function(x, family) {
  
  if (family == "Power") {
    
    exponent <- sample(c(-1, 1), 1) *
      runif(1, 0.3, 4)
    
    mu <- x^exponent
    
  } else if (family == "Exponential") {
    
    rate <- sample(c(-1, 1), 1) *
      runif(1, 0.2, 1.5)
    
    mu <- exp(rate*x)
    
  } else if (family == "Logarithmic") {
    
    shift <- runif(1, 0, 3)
    
    mu <- log(x+shift)
    
  } else if (family == "Sinusoidal") {
    
    frequency <- runif(1, 0.5, 4.5)
    
    phase <- runif(1, 0, 2*pi)
    
    mu <- sin(frequency*x+phase)
    
  } else {
    
    stop("Unknown functional family.")
  }
  
  stopifnot(
    all(is.finite(mu)),
    sd(mu) > 1e-12
  )
  
  # Standardise the underlying function
  
  (mu-mean(mu))/sd(mu)
}


# ============================================================
# 5. GENERATE ONE DATASET
# ============================================================

generate_dataset <- function(scenario) {
  
  distribution_x1 <- sample(distributions, 1)
  
  distribution_x2 <- sample(distributions, 1)
  
  
  # Independent predictors
  
  x1 <- generate_x(n, distribution_x1)
  
  x2 <- generate_x(n, distribution_x2)
  
  
  # Generate underlying functional structures
  
  f <- generate_function(
    x1,
    scenario$family_x1
  )
  
  g <- generate_function(
    x2,
    scenario$family_x2
  )
  
  
  # Main-effect coefficients
  
  beta1 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  beta2 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  
  # Interaction coefficient
  
  beta3 <- if (
    scenario$interaction == "Yes"
  ) {
    
    sample(c(-1, 1), 1) *
      runif(1, 0.7, 1.3)
    
  } else {
    
    0
  }
  
  
  # Interaction component
  
  interaction_term <- f*g
  
  interaction_term <-
    (interaction_term-mean(interaction_term)) /
    sd(interaction_term)
  
  
  # True underlying model
  
  mu <- beta1*f +
    beta2*g +
    beta3*interaction_term
  
  
  # Standardise the complete signal before adding noise
  
  mu <- (mu-mean(mu))/sd(mu)
  
  
  # Independent Rademacher noise
  
  epsilon <- sample(
    c(-1, 1),
    n,
    replace = TRUE
  )
  
  y <- mu + noise*epsilon
  
  
  list(
    
    x1 = x1,
    
    x2 = x2,
    
    y = y,
    
    family_x1 = scenario$family_x1,
    
    family_x2 = scenario$family_x2,
    
    pair = scenario$pair,
    
    interaction = scenario$interaction,
    
    interaction_type =
      scenario$interaction_type,
    
    distribution_x1 = distribution_x1,
    
    distribution_x2 = distribution_x2,
    
    beta1 = beta1,
    
    beta2 = beta2,
    
    beta3 = beta3
  )
}


# ============================================================
# 6. MATRIX NORMALISATION
# ============================================================

normalise <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M,
    2,
    colMeans(M),
    "-"
  )
  
  spread <- sqrt(colMeans(M^2))
  
  stopifnot(
    all(is.finite(spread)),
    all(spread > 1e-12)
  )
  
  sweep(
    M,
    2,
    spread,
    "/"
  )
}


# ============================================================
# 7. POWERSCAN TRANSFORMATION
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
  
  normalise(Z)
}


# ============================================================
# 8. FULL INTERACTION POWERSCAN ENGINE
#
# Evaluate all 441 additive models.
# Evaluate all 441 interaction models.
#
# Use matrix cross-products and partial regression.
# No individual lm() calls are required.
# ============================================================

extract_powerscan <- function(
    x1,
    x2,
    y,
    check = FALSE
) {
  
  A <- get_power_matrix(x1)
  
  B <- get_power_matrix(x2)
  
  y <- as.numeric(normalise(y))
  
  n_obs <- length(y)
  
  m <- ncol(A)
  
  
  # ----------------------------------------------------------
  # MARGINAL CORRELATIONS
  # ----------------------------------------------------------
  
  r1 <- as.numeric(
    crossprod(A, y)/n_obs
  )
  
  r2 <- as.numeric(
    crossprod(B, y)/n_obs
  )
  
  marginal1 <- pmin(r1^2, 1)
  
  marginal2 <- pmin(r2^2, 1)
  
  
  # ----------------------------------------------------------
  # CORRELATION BETWEEN TRANSFORMED PREDICTORS
  # ----------------------------------------------------------
  
  C <- crossprod(A, B)/n_obs
  
  R1 <- matrix(
    r1,
    nrow = m,
    ncol = m
  )
  
  R2 <- matrix(
    r2,
    nrow = m,
    ncol = m,
    byrow = TRUE
  )
  
  
  # Determinant of the two-predictor correlation matrix
  
  determinant <- 1-C^2
  
  determinant <- pmax(
    determinant,
    1e-12
  )
  
  
  # ----------------------------------------------------------
  # ADDITIVE MODEL COEFFICIENTS
  # ----------------------------------------------------------
  
  BETA1 <- (R1-C*R2)/determinant
  
  BETA2 <- (R2-C*R1)/determinant
  
  
  # Additive R2 surface
  
  additive_R2 <-
    R1*BETA1 + R2*BETA2
  
  additive_R2 <- pmin(
    pmax(additive_R2, 0),
    1
  )
  
  
  # ----------------------------------------------------------
  # PRODUCT TERM MOMENTS
  #
  # For every combination:
  #
  # W = A_p * B_q
  #
  # Calculate all required moments simultaneously.
  # ----------------------------------------------------------
  
  A2 <- A^2
  
  B2 <- B^2
  
  
  # Mean of product term
  
  mean_W <- C
  
  
  # Variance of centred product term
  
  var_W <-
    
    crossprod(A2, B2)/n_obs -
    
    mean_W^2
  
  
  # Cov(A, W)
  
  cov_AW <- crossprod(
    A2,
    B
  )/n_obs
  
  
  # Cov(B, W)
  
  cov_BW <- crossprod(
    A,
    B2
  )/n_obs
  
  
  # Cov(Y, W)
  
  cov_YW <- crossprod(
    
    A,
    
    B*y
    
  )/n_obs
  
  
  # ----------------------------------------------------------
  # REMOVE MAIN EFFECTS FROM PRODUCT TERM
  # ----------------------------------------------------------
  
  residual_cov_YW <-
    
    cov_YW -
    
    BETA1*cov_AW -
    
    BETA2*cov_BW
  
  
  explained_W <-
    
    (
      
      cov_AW^2 +
        
        cov_BW^2 -
        
        2*C*cov_AW*cov_BW
      
    )/determinant
  
  
  residual_var_W <-
    
    var_W-explained_W
  
  
  # ----------------------------------------------------------
  # INCREMENTAL INTERACTION R2
  # ----------------------------------------------------------
  
  delta_R2 <- matrix(
    0,
    nrow = m,
    ncol = m
  )
  
  valid <- residual_var_W > 1e-12
  
  delta_R2[valid] <-
    
    residual_cov_YW[valid]^2 /
    
    residual_var_W[valid]
  
  
  delta_R2 <- pmin(
    
    pmax(delta_R2, 0),
    
    1-additive_R2
  )
  
  
  # ----------------------------------------------------------
  # COMPLETE INTERACTION MODEL R2
  # ----------------------------------------------------------
  
  interaction_R2 <-
    
    additive_R2 + delta_R2
  
  
  # ----------------------------------------------------------
  # VERIFY AGAINST ORDINARY LEAST SQUARES
  # ----------------------------------------------------------
  
  if (check) {
    
    test_indices <- rbind(
      
      c(1, 1),
      
      c(5, 17),
      
      c(11, 11),
      
      c(m, m)
    )
    
    for (r in seq_len(nrow(test_indices))) {
      
      i <- test_indices[r, 1]
      
      j <- test_indices[r, 2]
      
      a <- A[, i]
      
      b <- B[, j]
      
      
      additive_fit <- lm.fit(
        
        cbind(1, a, b),
        
        y
      )
      
      
      interaction_fit <- lm.fit(
        
        cbind(1, a, b, a*b),
        
        y
      )
      
      
      reference_A <-
        
        1-sum(additive_fit$residuals^2) /
        
        sum(y^2)
      
      
      reference_I <-
        
        1-sum(interaction_fit$residuals^2) /
        
        sum(y^2)
      
      
      stopifnot(
        
        abs(
          additive_R2[i, j]-reference_A
        ) < 1e-8,
        
        abs(
          interaction_R2[i, j]-reference_I
        ) < 1e-8
      )
    }
  }
  
  
  # ----------------------------------------------------------
  # COMPLETE FINGERPRINT
  # ----------------------------------------------------------
  
  fingerprint <- c(
    
    marginal1,
    
    marginal2,
    
    as.vector(additive_R2),
    
    as.vector(interaction_R2),
    
    as.vector(delta_R2)
  )
  
  stopifnot(
    
    length(fingerprint) == n_features,
    
    all(is.finite(fingerprint))
  )
  
  fingerprint
}


# ============================================================
# 9. PREDICTOR DISTRIBUTION FINGERPRINT
#
# Separate X-only features for identifying the actual
# probability distributions of X1 and X2.
#
# These are NOT included in the structural PowerScan
# classifier.
# ============================================================

distribution_features <- function(x) {
  
  u <- (x-mean(x))/sd(x)
  
  c(
    
    mean(x),
    
    sd(x),
    
    mean(u^3),
    
    mean(u^4)-3,
    
    as.numeric(
      
      quantile(
        
        x,
        
        probs = seq(0.05, 0.95, by = 0.05),
        
        names = FALSE
      )
    )
  )
}


# ============================================================
# 10. GENERATE COMPLETE FEATURE POOL
# ============================================================

generate_pool <- function(
    reps,
    rng_seed,
    split_name
) {
  
  set.seed(rng_seed)
  
  total <- reps*nrow(scenarios)
  
  X <- matrix(
    
    NA_real_,
    
    nrow = total,
    
    ncol = n_features
  )
  
  D1 <- matrix(
    NA_real_,
    total,
    23
  )
  
  D2 <- matrix(
    NA_real_,
    total,
    23
  )
  
  
  metadata <- vector(
    "list",
    total
  )
  
  counter <- 0
  
  start <- proc.time()[["elapsed"]]
  
  
  for (r in seq_len(reps)) {
    
    for (j in seq_len(nrow(scenarios))) {
      
      counter <- counter+1
      
      dat <- generate_dataset(
        scenarios[j, ]
      )
      
      
      # Structural fingerprint
      
      X[counter, ] <- extract_powerscan(
        
        dat$x1,
        
        dat$x2,
        
        dat$y,
        
        check = counter == 1
      )
      
      
      # Separate predictor distribution fingerprints
      
      D1[counter, ] <-
        distribution_features(dat$x1)
      
      D2[counter, ] <-
        distribution_features(dat$x2)
      
      
      metadata[[counter]] <- data.frame(
        
        family_x1 = dat$family_x1,
        
        family_x2 = dat$family_x2,
        
        pair = dat$pair,
        
        interaction = dat$interaction,
        
        interaction_type = dat$interaction_type,
        
        distribution_x1 = dat$distribution_x1,
        
        distribution_x2 = dat$distribution_x2,
        
        beta1 = dat$beta1,
        
        beta2 = dat$beta2,
        
        beta3 = dat$beta3
      )
    }
    
    
    if (r %% 10 == 0 || r == reps) {
      
      cat(
        
        split_name,
        
        "| Repetition:", r, "/", reps,
        
        "| Datasets:", counter, "/", total,
        
        "| Seconds:",
        
        round(
          proc.time()[["elapsed"]]-start,
          2
        ),
        
        "\n"
      )
    }
  }
  
  elapsed <- proc.time()[["elapsed"]]-start
  
  stopifnot(
    all(is.finite(X)),
    all(is.finite(D1)),
    all(is.finite(D2))
  )
  
  list(
    
    X = X,
    
    D1 = D1,
    
    D2 = D2,
    
    metadata = do.call(rbind, metadata),
    
    extraction_seconds = elapsed
  )
}


# ============================================================
# 11. KNN VOTING
# ============================================================

knn_vote <- function(
    neighbour_indices,
    labels,
    ks
) {
  
  neighbour_indices <- as.matrix(
    neighbour_indices
  )
  
  classes <- sort(unique(labels))
  
  ids <- match(
    labels,
    classes
  )
  
  ks <- sort(unique(ks))
  
  votes <- matrix(
    
    0L,
    
    nrow(neighbour_indices),
    
    length(classes)
  )
  
  predictions <- matrix(
    
    NA_character_,
    
    nrow(neighbour_indices),
    
    length(ks),
    
    dimnames = list(
      
      NULL,
      
      as.character(ks)
    )
  )
  
  
  for (j in seq_len(max(ks))) {
    
    positions <- cbind(
      
      seq_len(nrow(neighbour_indices)),
      
      ids[neighbour_indices[, j]]
    )
    
    votes[positions] <-
      
      votes[positions]+1L
    
    
    if (j %in% ks) {
      
      predictions[, as.character(j)] <-
        
        classes[
          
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

fit_predict_knn <- function(
    
  X_train,
  
  y_train,
  
  X_val,
  
  y_val,
  
  X_test
) {
  
  centre <- colMeans(X_train)
  
  spread <- apply(
    X_train,
    2,
    sd
  )
  
  spread[spread < 1e-12] <- 1
  
  standardise <- function(X) {
    
    sweep(
      
      sweep(
        X,
        2,
        centre,
        "-"
      ),
      
      2,
      
      spread,
      
      "/"
    )
  }
  
  best_accuracy <- -Inf
  
  best_k <- NA_integer_
  
  best_scaled <- FALSE
  
  valid_ks <- k_values[
    k_values <= nrow(X_train)
  ]
  
  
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
      
      data = A,
      
      query = B,
      
      k = max(valid_ks),
      
      eps = 0
    )
    
    
    predicted <- knn_vote(
      
      nn$nn.idx,
      
      y_train,
      
      valid_ks
    )
    
    
    accuracy <- colMeans(
      predicted == y_val
    )
    
    j <- which.max(accuracy)
    
    
    if (accuracy[j] > best_accuracy) {
      
      best_accuracy <- accuracy[j]
      
      best_k <- valid_ks[j]
      
      best_scaled <- scaled
    }
  }
  
  
  # Final test predictions
  
  A <- if (best_scaled) {
    
    standardise(X_train)
    
  } else {
    
    X_train
  }
  
  
  B <- if (best_scaled) {
    
    standardise(X_test)
    
  } else {
    
    X_test
  }
  
  
  nn <- RANN::nn2(
    
    data = A,
    
    query = B,
    
    k = best_k,
    
    eps = 0
  )
  
  
  predicted <- as.character(
    
    knn_vote(
      
      nn$nn.idx,
      
      y_train,
      
      best_k
    )
  )
  
  
  list(
    
    prediction = predicted,
    
    validation_accuracy = best_accuracy,
    
    k = best_k,
    
    scaled = best_scaled
  )
}


# ============================================================
# 13. GENERATE ALL DATASETS
# ============================================================

cat("\n====================================\n")
cat("GENERATING TRAINING DATA\n")
cat("====================================\n")

train <- generate_pool(
  
  train_reps,
  
  seed+1,
  
  "Train"
)


cat("\n====================================\n")
cat("GENERATING VALIDATION DATA\n")
cat("====================================\n")

validation <- generate_pool(
  
  validation_reps,
  
  seed+2,
  
  "Validation"
)


cat("\n====================================\n")
cat("GENERATING TEST DATA\n")
cat("====================================\n")

test <- generate_pool(
  
  test_reps,
  
  seed+3,
  
  "Test"
)


# ============================================================
# 14. TASK 1: DOES AN INTERACTION EXIST?
# ============================================================

cat("\nTraining interaction detector...\n")

interaction_model <- fit_predict_knn(
  
  train$X,
  
  train$metadata$interaction,
  
  validation$X,
  
  validation$metadata$interaction,
  
  test$X
)


pred_interaction <-
  interaction_model$prediction


# ============================================================
# 15. TASK 2: IDENTIFY THE FUNCTIONAL PAIR
#
# 16 ordered classes:
#
# Power*Power
# Power*Exponential
# ...
# Sinusoidal*Sinusoidal
#
# Training includes both interaction and additive data.
# ============================================================

cat("\nTraining functional-pair classifier...\n")

pair_model <- fit_predict_knn(
  
  train$X,
  
  train$metadata$pair,
  
  validation$X,
  
  validation$metadata$pair,
  
  test$X
)

pred_pair <- pair_model$prediction


# ============================================================
# 16. TASK 3: IDENTIFY EACH FUNCTIONAL FAMILY
# ============================================================

split_pairs <- strsplit(
  
  pred_pair,
  
  "*",
  
  fixed = TRUE
)

pred_family_x1 <- vapply(
  
  split_pairs,
  
  function(z) z[1],
  
  character(1)
)

pred_family_x2 <- vapply(
  
  split_pairs,
  
  function(z) z[2],
  
  character(1)
)


# ============================================================
# 17. TASK 4: IDENTIFY THE INTERACTION TYPE
#
# Combine interaction presence and functional pair.
# ============================================================

pred_interaction_type <- ifelse(
  
  pred_interaction == "Yes",
  
  pred_pair,
  
  "None"
)


# ============================================================
# 18. TASK 5: IDENTIFY PREDICTOR DISTRIBUTIONS
#
# Separate classifier using X-only features.
# ============================================================

cat("\nTraining predictor-distribution classifier...\n")

distribution_model <- fit_predict_knn(
  
  rbind(
    train$D1,
    train$D2
  ),
  
  c(
    
    train$metadata$distribution_x1,
    
    train$metadata$distribution_x2
  ),
  
  rbind(
    validation$D1,
    validation$D2
  ),
  
  c(
    
    validation$metadata$distribution_x1,
    
    validation$metadata$distribution_x2
  ),
  
  rbind(
    test$D1,
    test$D2
  )
)


n_test <- nrow(test$X)


pred_distribution_x1 <-
  
  distribution_model$prediction[
    seq_len(n_test)
  ]


pred_distribution_x2 <-
  
  distribution_model$prediction[
    n_test+seq_len(n_test)
  ]


# ============================================================
# 19. COMBINE ALL PREDICTIONS
# ============================================================

results <- test$metadata

results$pred_interaction <-
  pred_interaction

results$pred_pair <-
  pred_pair

results$pred_family_x1 <-
  pred_family_x1

results$pred_family_x2 <-
  pred_family_x2

results$pred_interaction_type <-
  pred_interaction_type

results$pred_distribution_x1 <-
  pred_distribution_x1

results$pred_distribution_x2 <-
  pred_distribution_x2


# ============================================================
# 20. ACCURACY CALCULATION
# ============================================================

accuracy <- function(actual, predicted) {
  
  100*mean(actual == predicted)
}

has_interaction <- results$interaction == "Yes"

no_interaction <- results$interaction == "No"


accuracy_table <- data.frame(
  
  task = c(
    
    "Interaction detection",
    
    "Functional family X1",
    
    "Functional family X2",
    
    "Both functional families",
    
    "Interaction type including None",
    
    "Interaction type given true interaction",
    
    "Functional pair given true interaction (ungated)",
    
    "Distribution X1",
    
    "Distribution X2",
    
    "Both distributions",
    
    "Complete structural prediction",
    
    "Everything correct"
  ),
  
  
  accuracy = c(
    
    accuracy(
      results$interaction,
      results$pred_interaction
    ),
    
    accuracy(
      results$family_x1,
      results$pred_family_x1
    ),
    
    accuracy(
      results$family_x2,
      results$pred_family_x2
    ),
    
    accuracy(
      results$pair,
      results$pred_pair
    ),
    
    accuracy(
      results$interaction_type,
      results$pred_interaction_type
    ),
    
    accuracy(
      
      results$interaction_type[
        has_interaction
      ],
      
      results$pred_interaction_type[
        has_interaction
      ]
    ),
    
    accuracy(
      
      results$pair[has_interaction],
      
      results$pred_pair[has_interaction]
    ),
    
    accuracy(
      results$distribution_x1,
      results$pred_distribution_x1
    ),
    
    accuracy(
      results$distribution_x2,
      results$pred_distribution_x2
    ),
    
    100*mean(
      
      results$distribution_x1 ==
        results$pred_distribution_x1 &
        
        results$distribution_x2 ==
        results$pred_distribution_x2
    ),
    
    100*mean(
      
      results$pair ==
        results$pred_pair &
        
        results$interaction ==
        results$pred_interaction
    ),
    
    100*mean(
      
      results$pair ==
        results$pred_pair &
        
        results$interaction ==
        results$pred_interaction &
        
        results$distribution_x1 ==
        results$pred_distribution_x1 &
        
        results$distribution_x2 ==
        results$pred_distribution_x2
    )
  )
)


cat("\n====================================\n")
cat("MAIN CLASSIFICATION RESULTS (%)\n")
cat("====================================\n\n")

print(
  accuracy_table,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# 21. INTERACTION DETECTION PERFORMANCE
# ============================================================

interaction_detection <- data.frame(
  
  sensitivity = 100*mean(
    
    results$pred_interaction[
      has_interaction
    ] == "Yes"
  ),
  
  specificity = 100*mean(
    
    results$pred_interaction[
      no_interaction
    ] == "No"
  ),
  
  false_positive_rate = 100*mean(
    
    results$pred_interaction[
      no_interaction
    ] == "Yes"
  ),
  
  false_negative_rate = 100*mean(
    
    results$pred_interaction[
      has_interaction
    ] == "No"
  )
)


cat("\nINTERACTION DETECTION PERFORMANCE\n\n")

print(
  interaction_detection,
  row.names = FALSE
)


# ============================================================
# 22. CONFUSION MATRICES
# ============================================================

cat("\nINTERACTION PRESENCE\n\n")

print(
  
  table(
    
    Actual = results$interaction,
    
    Predicted = results$pred_interaction
  )
)


cat("\nFUNCTIONAL FAMILY X1\n\n")

print(
  
  table(
    
    Actual = results$family_x1,
    
    Predicted = results$pred_family_x1
  )
)


cat("\nFUNCTIONAL FAMILY X2\n\n")

print(
  
  table(
    
    Actual = results$family_x2,
    
    Predicted = results$pred_family_x2
  )
)


cat("\nINTERACTION TYPE\n\n")

print(
  
  table(
    
    Actual = results$interaction_type,
    
    Predicted = results$pred_interaction_type
  )
)


cat("\nDISTRIBUTION X1\n\n")

print(
  
  table(
    
    Actual = results$distribution_x1,
    
    Predicted = results$pred_distribution_x1
  )
)


cat("\nDISTRIBUTION X2\n\n")

print(
  
  table(
    
    Actual = results$distribution_x2,
    
    Predicted = results$pred_distribution_x2
  )
)


# ============================================================
# 23. PERFORMANCE BY GENERATING SCENARIO
# ============================================================

results$correct_interaction <- as.numeric(
  
  results$interaction ==
    results$pred_interaction
)

results$correct_pair <- as.numeric(
  
  results$pair ==
    results$pred_pair
)

results$correct_type <- as.numeric(
  
  results$interaction_type ==
    results$pred_interaction_type
)

results$correct_structure <- as.numeric(
  
  results$correct_pair == 1 &
    
    results$correct_interaction == 1
)


scenario_table <- aggregate(
  
  cbind(
    
    correct_interaction,
    
    correct_pair,
    
    correct_type,
    
    correct_structure
    
  ) ~ family_x1 + family_x2 + interaction,
  
  data = results,
  
  FUN = function(x) {
    100*mean(x)
  }
)

cat("\n====================================\n")
cat("ACCURACY BY GENERATING SCENARIO\n")
cat("====================================\n\n")

print(
  
  scenario_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 24. INTERACTION TYPE ACCURACY
#
# Only datasets with genuine interactions.
# ============================================================

interaction_type_table <- aggregate(
  
  cbind(
    
    correct_interaction,
    
    correct_pair,
    
    correct_type
    
  ) ~ interaction_type,
  
  data = results[has_interaction, ],
  
  FUN = function(x) {
    100*mean(x)
  }
)

cat("\n====================================\n")
cat("ACCURACY BY INTERACTION TYPE\n")
cat("====================================\n\n")

print(
  
  interaction_type_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 25. MAXIMUM INCREMENTAL R2
#
# Examine whether the interaction surface itself
# separates interaction and non-interaction models.
# ============================================================

delta_columns <- (
  
  2*q+2*q^2+1
  
):n_features


results$max_delta_R2 <- apply(
  
  test$X[, delta_columns, drop = FALSE],
  
  1,
  
  max
)


delta_summary <- aggregate(
  
  max_delta_R2 ~ interaction,
  
  data = results,
  
  FUN = function(x) {
    
    c(
      
      mean = mean(x),
      
      median = median(x),
      
      sd = sd(x),
      
      q05 = as.numeric(quantile(x, 0.05)),
      
      q95 = as.numeric(quantile(x, 0.95))
    )
  }
)

cat("\nMAXIMUM INCREMENTAL R2 BY TRUE INTERACTION\n\n")

print(
  delta_summary,
  row.names = FALSE
)


# ============================================================
# 26. SELECTED KNN CONFIGURATIONS
# ============================================================

model_table <- data.frame(
  
  task = c(
    
    "Interaction detection",
    
    "Functional pair",
    
    "Predictor distribution"
  ),
  
  k = c(
    
    interaction_model$k,
    
    pair_model$k,
    
    distribution_model$k
  ),
  
  scaled = c(
    
    interaction_model$scaled,
    
    pair_model$scaled,
    
    distribution_model$scaled
  ),
  
  validation_accuracy = 100*c(
    
    interaction_model$validation_accuracy,
    
    pair_model$validation_accuracy,
    
    distribution_model$validation_accuracy
  )
)

cat("\nSELECTED KNN CONFIGURATIONS\n\n")

print(
  model_table,
  row.names = FALSE
)


# ============================================================
# 27. COMPUTATIONAL COST
# ============================================================

timing_table <- data.frame(
  
  split = c(
    
    "Training",
    
    "Validation",
    
    "Testing"
  ),
  
  datasets = c(
    
    nrow(train$X),
    
    nrow(validation$X),
    
    nrow(test$X)
  ),
  
  extraction_seconds = c(
    
    train$extraction_seconds,
    
    validation$extraction_seconds,
    
    test$extraction_seconds
  )
)

timing_table$datasets_per_second <-
  
  timing_table$datasets /
  
  timing_table$extraction_seconds


cat("\n====================================\n")
cat("COMPUTATIONAL COST\n")
cat("====================================\n\n")

print(
  
  timing_table,
  
  row.names = FALSE,
  
  digits = 4
)


cat(
  
  "\nTotal structural feature memory (MiB):",
  
  round(
    
    (
      
      as.numeric(object.size(train$X)) +
        
        as.numeric(object.size(validation$X)) +
        
        as.numeric(object.size(test$X))
      
    )/1024^2,
    
    2
  ),
  
  "\n"
)


# ============================================================
# 28. EXAMPLE PREDICTIONS
# ============================================================

example_predictions <- results[, c(
  
  "family_x1",
  
  "pred_family_x1",
  
  "family_x2",
  
  "pred_family_x2",
  
  "interaction",
  
  "pred_interaction",
  
  "interaction_type",
  
  "pred_interaction_type",
  
  "distribution_x1",
  
  "pred_distribution_x1",
  
  "distribution_x2",
  
  "pred_distribution_x2"
)]

cat("\nEXAMPLE PREDICTIONS\n\n")

print(
  
  head(example_predictions, 20),
  
  row.names = FALSE
)


# ============================================================
# 29. FINISH
# ============================================================

cat("\n====================================\n")
cat("POWERSCAN B1 COMPLETED\n")
cat("====================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-experiment_start)
