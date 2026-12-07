# ============================================================
# POWERSCAN B2 - REVISED
# FIXED MAIN EFFECTS + INDEPENDENT INTERACTION SCANNING
#
# Main effect families: PowerScan
# Main effect parameters: Exhaustive search
#
# Interaction competitors:
#   1. Direct Max
#   2. Direct KNN
#   3. R2 KNN
#   4. Kurtosis KNN
#   5. Unsigned KNN
# ============================================================

library(matrixStats)

experiment_start <- Sys.time()


# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2033

n <- 1000
noise <- 0.5

power_grid <- seq(-10, 10, by = 1)
parameter_step <- 0.1

q <- length(power_grid)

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

k_values <- c(1, 3, 5, 7, 9, 15, 25)

x_range <- c(0.5, 6)

pair_names <- as.vector(
  outer(families, families, paste, sep = "*")
)

# Per positive scenario
train_reps <- 4
validation_reps <- 1
test_reps <- 2

# Negative scenarios receive 16 times as many repetitions
# to balance interaction presence.


# ============================================================
# 2. DISCRETE GENERATING LIBRARY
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

family_cols <- lapply(
  families,
  function(f) which(templates$family == f)
)

names(family_cols) <- families


evaluate_template <- function(x, id) {
  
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


# ============================================================
# 3. INDEPENDENT STRUCTURAL SCENARIOS
#
# f and g: main effect families
# h and k: interaction families
#
# NO requirement that f = h or g = k.
# ============================================================

positive_scenarios <- expand.grid(
  
  f = families,
  g = families,
  h = families,
  k = families,
  
  stringsAsFactors = FALSE
)

positive_scenarios$interaction <- "Yes"


negative_scenarios <- expand.grid(
  
  f = families,
  g = families,
  
  stringsAsFactors = FALSE
)

negative_scenarios$h <- "None"
negative_scenarios$k <- "None"
negative_scenarios$interaction <- "No"

scenarios <- rbind(
  positive_scenarios,
  negative_scenarios
)

scenarios$scenario_id <- seq_len(nrow(scenarios))

cat("Positive scenarios:", nrow(positive_scenarios), "\n")
cat("Negative scenarios:", nrow(negative_scenarios), "\n")


# ============================================================
# 4. TRAINING PARAMETER PLAN
# ============================================================

sample_id <- function(family, size) {
  
  if (family == "None") {
    return(rep(0L, size))
  }
  
  sample(
    family_cols[[family]],
    size,
    replace = TRUE
  )
}


make_train_plan <- function(reps, rng_seed) {
  
  set.seed(rng_seed)
  
  output <- vector("list", nrow(scenarios))
  
  for (i in seq_len(nrow(scenarios))) {
    
    s <- scenarios[i, ]
    
    m <- if (s$interaction == "Yes") {
      reps
    } else {
      16*reps
    }
    
    d <- s[rep(1, m), , drop = FALSE]
    
    d$id_f <- sample_id(s$f, m)
    d$id_g <- sample_id(s$g, m)
    d$id_h <- sample_id(s$h, m)
    d$id_k <- sample_id(s$k, m)
    
    output[[i]] <- d
  }
  
  plan <- do.call(rbind, output)
  
  plan <- plan[sample.int(nrow(plan)), ]
  
  rownames(plan) <- NULL
  
  plan
}


# ============================================================
# 5. MATCHED VALIDATION AND TEST PARAMETER PLANS
#
# Sample exact parameter combinations from training.
# Generate NEW observations later.
# ============================================================

make_matched_plan <- function(
    reference,
    reps,
    rng_seed
) {
  
  set.seed(rng_seed)
  
  output <- vector("list", nrow(scenarios))
  
  for (i in seq_len(nrow(scenarios))) {
    
    s <- scenarios[i, ]
    
    available <- which(
      reference$scenario_id == s$scenario_id
    )
    
    m <- if (s$interaction == "Yes") {
      reps
    } else {
      16*reps
    }
    
    selected <- available[
      sample.int(
        length(available),
        m,
        replace = TRUE
      )
    ]
    
    output[[i]] <- reference[selected, ]
  }
  
  plan <- do.call(rbind, output)
  
  plan <- plan[sample.int(nrow(plan)), ]
  
  rownames(plan) <- NULL
  
  plan
}


train_plan <- make_train_plan(
  train_reps, seed+1
)

val_plan <- make_matched_plan(
  train_plan, validation_reps, seed+2
)

test_plan <- make_matched_plan(
  train_plan, test_reps, seed+3
)


parameter_key <- function(d) {
  
  paste(
    d$id_f,
    d$id_g,
    d$id_h,
    d$id_k,
    d$interaction,
    sep = "_"
  )
}


stopifnot(
  
  all(
    parameter_key(val_plan) %in%
      parameter_key(train_plan)
  ),
  
  all(
    parameter_key(test_plan) %in%
      parameter_key(train_plan)
  )
)

cat("\nExact generating parameter coverage verified.\n")

cat("Training datasets:", nrow(train_plan), "\n")
cat("Validation datasets:", nrow(val_plan), "\n")
cat("Testing datasets:", nrow(test_plan), "\n")


# ============================================================
# 6. PREDICTOR DISTRIBUTIONS
# ============================================================

generate_x <- function(n, distribution) {
  
  if (distribution == "Uniform") {
    
    u <- runif(n)
    
  } else if (distribution == "Beta") {
    
    u <- rbeta(
      n,
      runif(1, 2, 5),
      runif(1, 1, 2)
    )
    
  } else if (
    distribution == "Truncated_Normal"
  ) {
    
    mu <- runif(1, 0.4, 0.6)
    sigma <- runif(1, 0.12, 0.22)
    
    u <- qnorm(
      runif(
        n,
        pnorm(0, mu, sigma),
        pnorm(1, mu, sigma)
      ),
      mu,
      sigma
    )
    
  } else {
    
    rate <- runif(1, 1.5, 4)
    
    u <- -log1p(
      -runif(n)*(1-exp(-rate))
    )/rate
  }
  
  x_range[1]+diff(x_range)*u
}


standardise_signal <- function(x) {
  
  stopifnot(
    all(is.finite(x)),
    sd(x) > 1e-12
  )
  
  (x-mean(x))/sd(x)
}


# ============================================================
# 7. GENERATE ONE DATASET
#
# f(X1) + g(X2) + h(X1)*k(X2)
#
# All four functions independently selected.
# ============================================================

generate_dataset <- function(s) {
  
  d1 <- sample(distributions, 1)
  d2 <- sample(distributions, 1)
  
  x1 <- generate_x(n, d1)
  x2 <- generate_x(n, d2)
  
  f <- standardise_signal(
    evaluate_template(x1, s$id_f)
  )
  
  g <- standardise_signal(
    evaluate_template(x2, s$id_g)
  )
  
  beta1 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  beta2 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  if (s$interaction == "Yes") {
    
    h <- standardise_signal(
      evaluate_template(x1, s$id_h)
    )
    
    k <- standardise_signal(
      evaluate_template(x2, s$id_k)
    )
    
    interaction_term <- standardise_signal(h*k)
    
    beta3 <- sample(c(-1, 1), 1) *
      runif(1, 0.7, 1.3)
    
  } else {
    
    interaction_term <- rep(0, n)
    beta3 <- 0
  }
  
  mu <- standardise_signal(
    beta1*f+
      beta2*g+
      beta3*interaction_term
  )
  
  y <- mu+noise*sample(
    c(-1, 1),
    n,
    replace = TRUE
  )
  
  list(
    
    x1 = x1,
    x2 = x2,
    y = y,
    
    distribution_x1 = d1,
    distribution_x2 = d2
  )
}


generate_raw_pool <- function(plan, rng_seed) {
  
  set.seed(rng_seed)
  
  lapply(
    seq_len(nrow(plan)),
    function(i) generate_dataset(plan[i, ])
  )
}


# ============================================================
# 8. NORMALISATION
# ============================================================

normalise <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  s <- sqrt(colMeans(M^2))
  
  stopifnot(
    all(is.finite(s)),
    all(s > 1e-12)
  )
  
  sweep(M, 2, s, "/")
}


power_transform <- function(x, p) {
  
  if (abs(p) < 1e-10) {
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


get_direct_matrix <- function(x) {
  
  normalise(
    
    vapply(
      
      templates$id,
      
      function(id) evaluate_template(x, id),
      
      numeric(length(x))
    )
  )
}


# ============================================================
# 9. RESIDUALISATION ENGINE
#
# Q is an orthonormal basis of the fixed baseline.
# ============================================================

residualise <- function(M, Q) {
  
  M-Q %*% crossprod(Q, M)
}


intercept_basis <- function(n) {
  
  matrix(
    1/sqrt(n),
    nrow = n,
    ncol = 1
  )
}


get_basis <- function(...) {
  
  X <- cbind(...)
  
  fit <- qr(X)
  
  stopifnot(fit$rank == ncol(X))
  
  qr.Q(fit)
}


# ============================================================
# 10. CONDITIONAL UNIVARIATE POWERSCAN
#
# For X1: condition on intercept only.
#
# For X2: condition on the estimated X1 main effect.
# ============================================================

main_power_profile <- function(x, y, Q) {
  
  Z <- get_power_matrix(x)
  
  Zr <- residualise(Z, Q)
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
  numerator <- as.numeric(
    crossprod(Zr, yr)
  )^2
  
  denominator <- colSums(Zr^2)
  
  result <- numeric(ncol(Zr))
  
  valid <- denominator > 1e-12
  
  result[valid] <-
    
    numerator[valid] /
    
    denominator[valid] /
    
    sum(y^2)
  
  pmin(pmax(result, 0), 1)
}


# ============================================================
# 11. EXHAUSTIVE MAIN EFFECT PARAMETER ESTIMATION
#
# Family is supplied by PowerScan.
#
# Search only WITHIN that predicted family.
#
# For sinusoidal functions, scan frequency by 0.1
# and estimate the optimal phase analytically.
# ============================================================

fit_main_effect <- function(x, y, Q, family) {
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
  
  # ----------------------------------------------------------
  # SINUSOIDAL FAMILY
  # ----------------------------------------------------------
  
  if (family == "Sinusoidal") {
    
    frequencies <- seq(
      0.5, 4.5,
      by = parameter_step
    )
    
    S <- sin(outer(x, frequencies))
    
    C <- cos(outer(x, frequencies))
    
    Sr <- residualise(S, Q)
    Cr <- residualise(C, Q)
    
    ss <- colSums(Sr^2)
    cc <- colSums(Cr^2)
    sc <- colSums(Sr*Cr)
    
    sy <- as.numeric(crossprod(Sr, yr))
    cy <- as.numeric(crossprod(Cr, yr))
    
    det <- ss*cc-sc^2
    
    valid <- det > 1e-12
    
    bs <- numeric(length(frequencies))
    bc <- numeric(length(frequencies))
    
    bs[valid] <-
      
      (
        cc[valid]*sy[valid]-
          sc[valid]*cy[valid]
      )/det[valid]
    
    bc[valid] <-
      
      (
        ss[valid]*cy[valid]-
          sc[valid]*sy[valid]
      )/det[valid]
    
    score <- rep(-Inf, length(frequencies))
    
    score[valid] <-
      
      bs[valid]*sy[valid]+
      bc[valid]*cy[valid]
    
    j <- which.max(score)
    
    frequency <- frequencies[j]
    
    phase <- atan2(bc[j], bs[j])
    
    term <- sin(
      frequency*x+phase
    )
    
    return(list(
      
      family = family,
      
      parameter = frequency,
      
      phase = phase,
      
      term = standardise_signal(term)
    ))
  }
  
  
  # ----------------------------------------------------------
  # POWER, EXPONENTIAL AND LOGARITHMIC FAMILIES
  # ----------------------------------------------------------
  
  if (family == "Power") {
    
    parameters <- seq(
      -4, 4,
      by = parameter_step
    )
    
    parameters <- parameters[
      abs(parameters) > 1e-8
    ]
    
    Z <- exp(
      outer(log(x), parameters)
    )
    
  } else if (family == "Exponential") {
    
    parameters <- seq(
      -1.5, 1.5,
      by = parameter_step
    )
    
    parameters <- parameters[
      abs(parameters) > 1e-8
    ]
    
    Z <- exp(
      outer(x, parameters)
    )
    
  } else if (family == "Logarithmic") {
    
    parameters <- seq(
      0, 3,
      by = parameter_step
    )
    
    Z <- log(
      outer(x, parameters, "+")
    )
    
  } else {
    
    stop("Unknown family.")
  }
  
  
  Z <- normalise(Z)
  
  Zr <- residualise(Z, Q)
  
  numerator <- as.numeric(
    crossprod(Zr, yr)
  )^2
  
  denominator <- colSums(Zr^2)
  
  score <- rep(-Inf, ncol(Z))
  
  valid <- denominator > 1e-12
  
  score[valid] <-
    
    numerator[valid]/
    denominator[valid]
  
  j <- which.max(score)
  
  list(
    
    family = family,
    
    parameter = parameters[j],
    
    phase = NA_real_,
    
    term = as.numeric(Z[, j])
  )
}


# ============================================================
# 12. EXACT MATRIX-BASED KNN
#
# Handles K = 1 correctly.
# ============================================================

get_neighbours <- function(A, B, k) {
  
  k <- min(k, nrow(A))
  
  distances <- -2*tcrossprod(B, A)
  
  distances <- sweep(
    distances, 1,
    rowSums(B^2), "+"
  )
  
  distances <- sweep(
    distances, 2,
    rowSums(A^2), "+"
  )
  
  distances <- pmax(distances, 0)
  
  indices <- vapply(
    
    seq_len(nrow(B)),
    
    function(i) {
      
      order(
        distances[i, ]
      )[seq_len(k)]
    },
    
    integer(k)
  )
  
  indices <- t(
    matrix(
      indices,
      nrow = k,
      ncol = nrow(B)
    )
  )
  
  stopifnot(
    nrow(indices) == nrow(B),
    ncol(indices) == k
  )
  
  indices
}


knn_vote <- function(indices, labels, ks) {
  
  classes <- sort(unique(labels))
  
  ids <- match(labels, classes)
  
  votes <- matrix(
    0L,
    nrow(indices),
    length(classes)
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
      
      ids[indices[, j]]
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
# 13. VALIDATION-TUNED KNN
# ============================================================

fit_knn <- function(A, labels, V, val_labels) {
  
  centre <- colMeans(A)
  
  spread <- apply(A, 2, sd)
  
  spread[spread < 1e-12] <- 1
  
  scale_features <- function(X) {
    
    sweep(
      sweep(X, 2, centre, "-"),
      2, spread, "/"
    )
  }
  
  ks <- k_values[
    k_values <= nrow(A)
  ]
  
  best_accuracy <- -Inf
  best_k <- NA_integer_
  best_scaled <- FALSE
  
  for (scaled in c(FALSE, TRUE)) {
    
    X <- if (scaled) {
      scale_features(A)
    } else {
      A
    }
    
    Xv <- if (scaled) {
      scale_features(V)
    } else {
      V
    }
    
    indices <- get_neighbours(
      X, Xv, max(ks)
    )
    
    prediction <- knn_vote(
      indices, labels, ks
    )
    
    accuracy <- colMeans(
      prediction == val_labels
    )
    
    j <- which.max(accuracy)
    
    if (accuracy[j] > best_accuracy) {
      
      best_accuracy <- accuracy[j]
      best_k <- ks[j]
      best_scaled <- scaled
    }
  }
  
  list(
    
    X = if (best_scaled) {
      scale_features(A)
    } else {
      A
    },
    
    labels = labels,
    
    centre = centre,
    
    spread = spread,
    
    k = best_k,
    
    scaled = best_scaled,
    
    validation_accuracy = best_accuracy
  )
}


predict_knn <- function(model, X) {
  
  if (model$scaled) {
    
    X <- sweep(
      sweep(X, 2, model$centre, "-"),
      2, model$spread, "/"
    )
  }
  
  indices <- get_neighbours(
    model$X,
    X,
    model$k
  )
  
  prediction <- as.character(
    
    knn_vote(
      indices,
      model$labels,
      model$k
    )
  )
  
  stopifnot(
    length(prediction) == nrow(X)
  )
  
  prediction
}


# ============================================================
# 14. MAIN EFFECT CLASSIFIER CALIBRATION
#
# Independent calibration pools:
#
# Bank 1: learn X1 family recognition.
# Bank 2: learn X2 conditional family recognition.
#
# Neither bank shares raw observations with the
# structural training, validation or test pools.
# ============================================================

calibration_start <- proc.time()[["elapsed"]]

cat("\nCALIBRATING MAIN EFFECT X1\n")

main_bank1 <- generate_raw_pool(
  train_plan,
  seed+101
)


get_main1_profiles <- function(raw) {
  
  t(vapply(
    
    raw,
    
    function(d) {
      
      y <- as.numeric(normalise(d$y))
      
      main_power_profile(
        
        d$x1,
        
        y,
        
        intercept_basis(length(y))
      )
    },
    
    numeric(q)
  ))
}


P1 <- get_main1_profiles(main_bank1)

set.seed(seed+102)

cal1_train <- sample.int(
  
  nrow(P1),
  
  floor(0.8*nrow(P1))
)

cal1_val <- setdiff(
  seq_len(nrow(P1)),
  cal1_train
)

main_model1 <- fit_knn(
  
  P1[cal1_train, , drop = FALSE],
  
  train_plan$f[cal1_train],
  
  P1[cal1_val, , drop = FALSE],
  
  train_plan$f[cal1_val]
)

cat(
  "Main X1 validation accuracy:",
  100*main_model1$validation_accuracy,
  "%\n"
)

rm(main_bank1, P1)

invisible(gc())


# ============================================================
# 15. FIT X1 BEFORE SCANNING X2
# ============================================================

fit_first_main <- function(raw) {
  
  P1 <- get_main1_profiles(raw)
  
  pred1 <- predict_knn(
    main_model1,
    P1
  )
  
  stage1 <- lapply(
    
    seq_along(raw),
    
    function(i) {
      
      d <- raw[[i]]
      
      y <- as.numeric(
        normalise(d$y)
      )
      
      Q0 <- intercept_basis(length(y))
      
      fit1 <- fit_main_effect(
        
        d$x1,
        
        y,
        
        Q0,
        
        pred1[i]
      )
      
      Q1 <- get_basis(
        rep(1, length(y)),
        fit1$term
      )
      
      P2 <- main_power_profile(
        
        d$x2,
        
        y,
        
        Q1
      )
      
      list(
        
        y = y,
        
        fit1 = fit1,
        
        Q1 = Q1,
        
        profile2 = P2
      )
    }
  )
  
  list(
    
    stage1 = stage1,
    
    P2 = t(vapply(
      
      stage1,
      
      function(s) s$profile2,
      
      numeric(q)
    )),
    
    pred1 = pred1
  )
}


# ============================================================
# 16. CALIBRATE CONDITIONAL X2 FAMILY CLASSIFIER
# ============================================================

cat("\nCALIBRATING MAIN EFFECT X2\n")

main_bank2 <- generate_raw_pool(
  train_plan,
  seed+103
)

stage2_calibration <- fit_first_main(
  main_bank2
)

P2 <- stage2_calibration$P2

set.seed(seed+104)

cal2_train <- sample.int(
  
  nrow(P2),
  
  floor(0.8*nrow(P2))
)

cal2_val <- setdiff(
  seq_len(nrow(P2)),
  cal2_train
)

main_model2 <- fit_knn(
  
  P2[cal2_train, , drop = FALSE],
  
  train_plan$g[cal2_train],
  
  P2[cal2_val, , drop = FALSE],
  
  train_plan$g[cal2_val]
)

cat(
  "Main X2 validation accuracy:",
  100*main_model2$validation_accuracy,
  "%\n"
)


# Verify individual generating parameter coverage
# in the main-family classifier training banks.

stopifnot(
  
  all(
    test_plan$id_f %in%
      train_plan$id_f[cal1_train]
  ),
  
  all(
    test_plan$id_g %in%
      train_plan$id_g[cal2_train]
  )
)

rm(
  main_bank2,
  stage2_calibration,
  P2
)

invisible(gc())

calibration_seconds <-
  
  proc.time()[["elapsed"]]-
  calibration_start


# ============================================================
# 17. ESTIMATE AND FIX BOTH MAIN EFFECTS
# ============================================================

fit_main_baselines <- function(raw) {
  
  first <- fit_first_main(raw)
  
  pred2 <- predict_knn(
    main_model2,
    first$P2
  )
  
  lapply(
    
    seq_along(raw),
    
    function(i) {
      
      d <- raw[[i]]
      
      s <- first$stage1[[i]]
      
      fit2 <- fit_main_effect(
        
        d$x2,
        
        s$y,
        
        s$Q1,
        
        pred2[i]
      )
      
      
      # FIXED ADDITIVE MODEL
      
      Q <- get_basis(
        
        rep(1, length(s$y)),
        
        s$fit1$term,
        
        fit2$term
      )
      
      
      # Residuals after BOTH fitted main effects
      
      e <- as.numeric(
        residualise(s$y, Q)
      )
      
      list(
        
        y = s$y,
        
        Q = Q,
        
        e = e,
        
        fit1 = s$fit1,
        
        fit2 = fit2,
        
        baseline_R2 =
          
          1-sum(e^2)/sum(s$y^2)
      )
    }
  )
}


# ============================================================
# 18. CONDITIONAL INTERACTION SCAN
#
# FIXED:
#   intercept + fitted f(X1) + fitted g(X2)
#
# VARY:
#   A_p * B_q
#
# Computes incremental R2 using the
# Frisch-Waugh-Lovell theorem.
#
# No change of main effect transformations.
# ============================================================

interaction_scan <- function(A, B, baseline) {
  
  Q <- baseline$Q
  
  e <- baseline$e
  
  y <- baseline$y
  
  
  # Product term inner product with baseline residuals
  
  numerator <- crossprod(
    A,
    B*e
  )
  
  
  # Original product-term sum of squares
  
  denominator <- crossprod(
    A^2,
    B^2
  )
  
  
  # Remove projection onto the SAME additive baseline
  # for every interaction candidate.
  
  for (j in seq_len(ncol(Q))) {
    
    projection <- crossprod(
      
      A,
      
      B*Q[, j]
    )
    
    denominator <-
      
      denominator-projection^2
  }
  
  
  valid <- denominator > 1e-10
  
  delta <- matrix(
    0,
    ncol(A),
    ncol(B)
  )
  
  gamma <- delta
  
  delta[valid] <-
    
    numerator[valid]^2 /
    
    denominator[valid] /
    
    sum(y^2)
  
  gamma[valid] <-
    
    numerator[valid] /
    
    denominator[valid]
  
  delta <- pmin(
    
    pmax(delta, 0),
    
    sum(e^2)/sum(y^2)
  )
  
  list(
    
    delta = delta,
    
    gamma = gamma
  )
}


# ============================================================
# 19. RESIDUAL MEASUREMENTS
# ============================================================

residual_statistics <- function(E) {
  
  E <- sweep(
    E, 2, colMeans(E), "-"
  )
  
  E2 <- E*E
  
  variance <- colMeans(E2)
  
  valid <- variance > 1e-12
  
  skew <- numeric(ncol(E))
  
  kurt <- numeric(ncol(E))
  
  third <- colMeans(E2*E)
  
  fourth <- colMeans(E2*E2)
  
  skew[valid] <-
    
    abs(third[valid])/
    
    variance[valid]^1.5
  
  kurt[valid] <-
    
    fourth[valid]/
    
    variance[valid]^2-3
  
  absolute <- abs(E)
  
  cbind(
    
    MAE = colMeans(absolute),
    
    Skewness = skew,
    
    Kurtosis = kurt,
    
    MaxResidual = matrixStats::colMaxs(absolute)
  )
}


# ============================================================
# 20. INTERACTION RESIDUAL PROFILES
#
# Only 441 regressions.
#
# No marginal or additive residual profiles included.
# ============================================================

interaction_residual_profiles <- function(
    A, B, baseline, scan
) {
  
  m <- ncol(A)
  
  output <- matrix(
    NA_real_,
    m*m,
    4
  )
  
  colnames(output) <- c(
    
    "MAE",
    
    "Skewness",
    
    "Kurtosis",
    
    "MaxResidual"
  )
  
  for (i in seq_len(m)) {
    
    
    # Interaction candidates for one fixed p
    
    W <- sweep(
      B, 1, A[, i], "*"
    )
    
    
    # Remove the SAME fixed baseline from each W
    
    Wr <- residualise(
      W,
      baseline$Q
    )
    
    
    # Full interaction model residuals
    
    E <- baseline$e-
      
      sweep(
        Wr,
        2,
        scan$gamma[i, ],
        "*"
      )
    
    
    # Column-major ordering identical to R2 surface
    
    index <- i+(seq_len(m)-1)*m
    
    output[index, ] <-
      residual_statistics(E)
  }
  
  stopifnot(all(is.finite(output)))
  
  output
}


# ============================================================
# 21. NUMERICAL VERIFICATION
#
# Verify the fixed-baseline scan against ordinary OLS.
# ============================================================

verify_interaction_scan <- function(
    A, B, baseline, scan, profiles = NULL
) {
  
  m <- ncol(A)
  
  indices <- rbind(
    
    c(1, 1),
    
    c(ceiling(m/2), ceiling(m/2)),
    
    c(m, m),
    
    c(1, m)
  )
  
  for (r in seq_len(nrow(indices))) {
    
    i <- indices[r, 1]
    
    j <- indices[r, 2]
    
    w <- A[, i]*B[, j]
    
    fit <- lm.fit(
      
      cbind(
        baseline$Q,
        w
      ),
      
      baseline$y
    )
    
    reference_delta <-
      
      (
        
        sum(baseline$e^2)-
          
          sum(fit$residuals^2)
        
      )/sum(baseline$y^2)
    
    stopifnot(
      
      abs(
        reference_delta-scan$delta[i, j]
      ) < 1e-7
    )
    
    if (!is.null(profiles)) {
      
      index <- i+(j-1)*m
      
      reference_stats <- residual_statistics(
        
        matrix(
          fit$residuals,
          ncol = 1
        )
      )
      
      stopifnot(
        
        max(abs(
          
          reference_stats[1, ]-
            
            profiles[index, ]
          
        )) < 1e-6
      )
    }
  }
  
  invisible(TRUE)
}


# ============================================================
# 22. DIRECT EXHAUSTIVE INTERACTION FITTING
#
# Same fixed main effects.
#
# Exhaustively fit all 19*19 interaction templates.
# Compress into 16 family-pair maximum scores.
# ============================================================

direct_pair_scores <- function(M) {
  
  result <- matrix(
    
    NA_real_,
    
    length(families),
    
    length(families)
  )
  
  for (i in seq_along(families)) {
    
    for (j in seq_along(families)) {
      
      result[i, j] <- max(
        
        M[
          
          family_cols[[i]],
          
          family_cols[[j]],
          
          drop = FALSE
        ]
      )
    }
  }
  
  as.vector(result)
}


# ============================================================
# 23. SEPARATE PREDICTOR DISTRIBUTION FEATURES
# ============================================================

distribution_features <- function(x) {
  
  z <- (x-mean(x))/sd(x)
  
  c(
    
    mean(x),
    
    sd(x),
    
    mean(z^3),
    
    mean(z^4)-3,
    
    as.numeric(
      
      quantile(
        
        x,
        
        probs = seq(0.05, 0.95, 0.05),
        
        names = FALSE
      )
    )
  )
}


# ============================================================
# 24. GENERATE COMPLETE FEATURE POOL
# ============================================================

generate_feature_pool <- function(
    plan,
    rng_seed,
    split_name
) {
  
  raw <- generate_raw_pool(
    plan,
    rng_seed
  )
  
  N <- length(raw)
  
  start <- proc.time()[["elapsed"]]
  
  baselines <- fit_main_baselines(raw)
  
  baseline_seconds <-
    
    proc.time()[["elapsed"]]-start
  
  cat(
    
    split_name,
    
    ": fixed main effects fitted in",
    
    round(baseline_seconds, 2),
    
    "seconds\n"
  )
  
  
  P_R2 <- matrix(NA_real_, N, q^2)
  
  P_Kurt <- matrix(NA_real_, N, q^2)
  
  P_Unsigned <- matrix(
    NA_real_,
    N,
    5*q^2
  )
  
  D <- matrix(NA_real_, N, 16)
  
  DX1 <- matrix(NA_real_, N, 23)
  
  DX2 <- matrix(NA_real_, N, 23)
  
  
  metadata <- plan
  
  metadata$pred_f <- NA_character_
  
  metadata$pred_g <- NA_character_
  
  metadata$parameter_f <- NA_real_
  
  metadata$parameter_g <- NA_real_
  
  metadata$baseline_R2 <- NA_real_
  
  metadata$distribution_x1 <- NA_character_
  
  metadata$distribution_x2 <- NA_character_
  
  
  timings <- c(
    
    Baseline = baseline_seconds,
    
    R2 = 0,
    
    Residuals = 0,
    
    Direct = 0
  )
  
  start_pool <- proc.time()[["elapsed"]]
  
  
  for (i in seq_len(N)) {
    
    d <- raw[[i]]
    
    base <- baselines[[i]]
    
    
    # --------------------------------------------------------
    # POWERSCAN R2
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    A <- get_power_matrix(d$x1)
    
    B <- get_power_matrix(d$x2)
    
    S <- interaction_scan(
      A, B, base
    )
    
    P_R2[i, ] <- as.vector(S$delta)
    
    timings["R2"] <-
      
      timings["R2"]+
      
      proc.time()[["elapsed"]]-start
    
    
    # --------------------------------------------------------
    # KURTOSIS AND ALL UNSIGNED
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    profiles <- interaction_residual_profiles(
      
      A,
      
      B,
      
      base,
      
      S
    )
    
    P_Kurt[i, ] <- profiles[, "Kurtosis"]
    
    P_Unsigned[i, ] <- c(
      
      P_R2[i, ],
      
      as.vector(profiles)
    )
    
    timings["Residuals"] <-
      
      timings["Residuals"]+
      
      proc.time()[["elapsed"]]-start
    
    
    # --------------------------------------------------------
    # DIRECT EXHAUSTION
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    DA <- get_direct_matrix(d$x1)
    
    DB <- get_direct_matrix(d$x2)
    
    DS <- interaction_scan(
      DA, DB, base
    )
    
    D[i, ] <- direct_pair_scores(
      DS$delta
    )
    
    timings["Direct"] <-
      
      timings["Direct"]+
      
      proc.time()[["elapsed"]]-start
    
    
    # --------------------------------------------------------
    # VERIFY BOTH SCANNERS
    # --------------------------------------------------------
    
    if (i == 1) {
      
      verify_interaction_scan(
        A, B, base, S, profiles
      )
      
      verify_interaction_scan(
        DA, DB, base, DS
      )
      
      cat(
        split_name,
        ": numerical verification passed.\n"
      )
    }
    
    
    # --------------------------------------------------------
    # RECORD MAIN EFFECT RESULTS
    # --------------------------------------------------------
    
    metadata$pred_f[i] <- base$fit1$family
    
    metadata$pred_g[i] <- base$fit2$family
    
    metadata$parameter_f[i] <- base$fit1$parameter
    
    metadata$parameter_g[i] <- base$fit2$parameter
    
    metadata$baseline_R2[i] <- base$baseline_R2
    
    
    # Separate X distribution classification
    
    DX1[i, ] <- distribution_features(d$x1)
    
    DX2[i, ] <- distribution_features(d$x2)
    
    metadata$distribution_x1[i] <-
      
      d$distribution_x1
    
    metadata$distribution_x2[i] <-
      
      d$distribution_x2
    
    
    if (i %% 100 == 0 || i == N) {
      
      cat(
        
        split_name,
        
        "|", i, "/", N,
        
        "| Seconds:",
        
        round(
          proc.time()[["elapsed"]]-start_pool,
          2
        ),
        
        "\n"
      )
    }
  }
  
  stopifnot(
    
    all(is.finite(P_R2)),
    
    all(is.finite(P_Kurt)),
    
    all(is.finite(P_Unsigned)),
    
    all(is.finite(D))
  )
  
  metadata$interaction_pair <- ifelse(
    
    metadata$interaction == "Yes",
    
    paste(
      metadata$h,
      metadata$k,
      sep = "*"
    ),
    
    "None"
  )
  
  list(
    
    R2 = P_R2,
    
    Kurtosis = P_Kurt,
    
    Unsigned = P_Unsigned,
    
    Direct = D,
    
    DX1 = DX1,
    
    DX2 = DX2,
    
    metadata = metadata,
    
    timings = timings
  )
}


# ============================================================
# 25. RUN FEATURE EXTRACTION
# ============================================================

cat("\nGENERATING STRUCTURAL TRAINING POOL\n")

train <- generate_feature_pool(
  
  train_plan,
  
  seed+201,
  
  "Train"
)

cat("\nGENERATING STRUCTURAL VALIDATION POOL\n")

validation <- generate_feature_pool(
  
  val_plan,
  
  seed+202,
  
  "Validation"
)

cat("\nGENERATING STRUCTURAL TEST POOL\n")

test <- generate_feature_pool(
  
  test_plan,
  
  seed+203,
  
  "Test"
)


# ============================================================
# 26. DIRECT MAX
#
# Interaction detection:
#   max incremental R2 > calibrated threshold
#
# Interaction classification:
#   family pair with maximum incremental R2
# ============================================================

run_direct_max <- function(validation, test) {
  
  val_gain <- matrixStats::rowMaxs(
    validation$Direct
  )
  
  test_gain <- matrixStats::rowMaxs(
    test$Direct
  )
  
  thresholds <- sort(unique(c(
    -1,
    val_gain,
    1
  )))
  
  acc <- vapply(
    
    thresholds,
    
    function(t) {
      
      mean(
        
        ifelse(
          val_gain > t,
          "Yes",
          "No"
        ) == validation$metadata$interaction
      )
    },
    
    numeric(1)
  )
  
  threshold <- thresholds[which.max(acc)]
  
  pred_I <- ifelse(
    test_gain > threshold,
    "Yes",
    "No"
  )
  
  pred_pair <- pair_names[
    
    max.col(
      test$Direct,
      ties.method = "first"
    )
  ]
  
  list(
    
    interaction = pred_I,
    
    pair = pred_pair,
    
    threshold = threshold
  )
}


# ============================================================
# 27. INTERACTION KNN
#
# Model 1: interaction presence.
#
# Model 2: interaction functional pair, trained ONLY
# on datasets with genuine interactions.
#
# Main effect labels are not supplied to these models.
# ============================================================

run_interaction_knn <- function(feature) {
  
  A <- train[[feature]]
  
  V <- validation[[feature]]
  
  T <- test[[feature]]
  
  
  # Interaction detection
  
  detector <- fit_knn(
    
    A,
    
    train$metadata$interaction,
    
    V,
    
    validation$metadata$interaction
  )
  
  pred_I <- predict_knn(
    detector,
    T
  )
  
  
  # Interaction type recognition
  
  train_yes <- train$metadata$interaction == "Yes"
  
  val_yes <- validation$metadata$interaction == "Yes"
  
  pair_classifier <- fit_knn(
    
    A[train_yes, , drop = FALSE],
    
    train$metadata$interaction_pair[train_yes],
    
    V[val_yes, , drop = FALSE],
    
    validation$metadata$interaction_pair[val_yes]
  )
  
  pred_pair <- predict_knn(
    pair_classifier,
    T
  )
  
  list(
    
    interaction = pred_I,
    
    pair = pred_pair,
    
    detector_k = detector$k,
    
    detector_scaled = detector$scaled,
    
    pair_k = pair_classifier$k,
    
    pair_scaled = pair_classifier$scaled
  )
}


# ============================================================
# 28. FIVE COMPETITORS
# ============================================================

models <- list()

classification_times <- numeric()


cat("\nRUNNING DIRECT MAX\n")

start <- proc.time()[["elapsed"]]

models[["Direct Max"]] <-
  run_direct_max(validation, test)

classification_times["Direct Max"] <-
  
  proc.time()[["elapsed"]]-start


methods <- c(
  
  "Direct KNN" = "Direct",
  
  "R2 KNN" = "R2",
  
  "Kurtosis KNN" = "Kurtosis",
  
  "Unsigned KNN" = "Unsigned"
)


for (method in names(methods)) {
  
  cat("\nRUNNING", method, "\n")
  
  start <- proc.time()[["elapsed"]]
  
  models[[method]] <-
    
    run_interaction_knn(
      methods[[method]]
    )
  
  classification_times[method] <-
    
    proc.time()[["elapsed"]]-start
}


# ============================================================
# 29. MAIN EFFECT CLASSIFICATION RESULTS
#
# Identical baseline for every interaction competitor.
# ============================================================

actual <- test$metadata

accuracy <- function(a, b) {
  100*mean(a == b)
}

main_correct <-
  
  actual$f == actual$pred_f &
  
  actual$g == actual$pred_g


main_effect_table <- data.frame(
  
  task = c(
    
    "Main family X1",
    
    "Main family X2",
    
    "Both main families",
    
    "Both main families: interaction present",
    
    "Both main families: no interaction"
  ),
  
  accuracy = c(
    
    accuracy(actual$f, actual$pred_f),
    
    accuracy(actual$g, actual$pred_g),
    
    100*mean(main_correct),
    
    100*mean(
      main_correct[actual$interaction == "Yes"]
    ),
    
    100*mean(
      main_correct[actual$interaction == "No"]
    )
  )
)

cat("\nMAIN EFFECT CLASSIFICATION (%)\n")

print(
  main_effect_table,
  row.names = FALSE
)


# ============================================================
# 30. MAIN EFFECT PARAMETER ESTIMATION
#
# Parameter error conditional on correct family.
# Sinusoidal parameter refers to frequency, not phase.
# ============================================================

parameter_results <- rbind(
  
  data.frame(
    
    predictor = "X1",
    
    family = actual$f,
    
    correct_family =
      actual$f == actual$pred_f,
    
    true_parameter =
      templates$parameter[actual$id_f],
    
    estimated_parameter =
      actual$parameter_f
  ),
  
  data.frame(
    
    predictor = "X2",
    
    family = actual$g,
    
    correct_family =
      actual$g == actual$pred_g,
    
    true_parameter =
      templates$parameter[actual$id_g],
    
    estimated_parameter =
      actual$parameter_g
  )
)

parameter_results$absolute_error <- abs(
  
  parameter_results$true_parameter-
    
    parameter_results$estimated_parameter
)

parameter_table <- aggregate(
  
  absolute_error ~ predictor+family,
  
  data = parameter_results[
    parameter_results$correct_family,
  ],
  
  FUN = mean
)

cat("\nMAIN PARAMETER MAE GIVEN CORRECT FAMILY\n")

print(
  parameter_table,
  row.names = FALSE
)


# ============================================================
# 31. INTERACTION CLASSIFICATION EVALUATION
# ============================================================

evaluate_model <- function(method, model) {
  
  pred_I <- model$interaction
  
  pred_pair <- model$pair
  
  stopifnot(
    
    length(pred_I) == nrow(actual),
    
    length(pred_pair) == nrow(actual)
  )
  
  pred_type <- ifelse(
    
    pred_I == "Yes",
    
    pred_pair,
    
    "None"
  )
  
  yes <- actual$interaction == "Yes"
  
  no <- !yes
  
  correct_I <-
    
    pred_I == actual$interaction
  
  correct_type <-
    
    pred_type == actual$interaction_pair
  
  correct_pair <-
    
    pred_pair == actual$interaction_pair
  
  pair_parts <- strsplit(
    pred_pair,
    "*",
    fixed = TRUE
  )
  
  pred_h <- vapply(
    pair_parts,
    function(z) z[1],
    character(1)
  )
  
  pred_k <- vapply(
    pair_parts,
    function(z) z[2],
    character(1)
  )
  
  
  # Complete model requires correct main families
  # AND correct interaction presence and type.
  
  correct_complete <-
    
    main_correct &
    
    correct_type
  
  
  summary <- data.frame(
    
    method = method,
    
    interaction_detection =
      100*mean(correct_I),
    
    sensitivity =
      100*mean(pred_I[yes] == "Yes"),
    
    specificity =
      100*mean(pred_I[no] == "No"),
    
    interaction_X1_family =
      accuracy(actual$h[yes], pred_h[yes]),
    
    interaction_X2_family =
      accuracy(actual$k[yes], pred_k[yes]),
    
    interaction_pair_ungated =
      100*mean(correct_pair[yes]),
    
    interaction_pair_gated =
      100*mean(correct_type[yes]),
    
    interaction_type_including_None =
      100*mean(correct_type),
    
    complete_structure =
      100*mean(correct_complete)
  )
  
  details <- data.frame(
    
    method = method,
    
    actual,
    
    pred_interaction = pred_I,
    
    pred_pair = pred_pair,
    
    pred_type = pred_type,
    
    correct_I = correct_I,
    
    correct_type = correct_type,
    
    correct_pair = correct_pair,
    
    correct_complete = correct_complete
  )
  
  list(
    summary = summary,
    details = details
  )
}


evaluation <- lapply(
  
  names(models),
  
  function(method) {
    
    evaluate_model(
      method,
      models[[method]]
    )
  }
)

accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    evaluation,
    function(s) s$summary
  )
)

predictions_df <- do.call(
  
  rbind,
  
  lapply(
    evaluation,
    function(s) s$details
  )
)

rownames(accuracy_table) <- NULL

cat("\n========================================\n")
cat("INTERACTION CLASSIFICATION RESULTS (%)\n")
cat("========================================\n")

print(
  
  accuracy_table,
  
  row.names = FALSE,
  
  digits = 4
)


# ============================================================
# 32. PERFORMANCE BY TRUE INTERACTION TYPE
# ============================================================

positive_results <- predictions_df[
  
  predictions_df$interaction == "Yes",
  
]

type_results <- aggregate(
  
  correct_type ~ interaction_pair+method,
  
  data = positive_results,
  
  FUN = function(x) 100*mean(x)
)

interaction_type_table <- reshape(
  
  type_results,
  
  idvar = "interaction_pair",
  
  timevar = "method",
  
  direction = "wide"
)

names(interaction_type_table) <- sub(
  
  "^correct_type\\.",
  
  "",
  
  names(interaction_type_table)
)

cat("\nACCURACY BY INTERACTION TYPE (%)\n")

print(
  
  interaction_type_table,
  
  row.names = FALSE
)


# ============================================================
# 33. DIAGNOSTIC:
# DOES MAIN EFFECT MISCLASSIFICATION DAMAGE
# INTERACTION RECOGNITION?
# ============================================================

predictions_df$main_correct <-
  
  predictions_df$f == predictions_df$pred_f &
  
  predictions_df$g == predictions_df$pred_g


conditional_table <- aggregate(
  
  cbind(
    correct_I,
    correct_type
  ) ~ method+main_correct,
  
  data = predictions_df,
  
  FUN = function(x) 100*mean(x)
)

cat("\nINTERACTION ACCURACY CONDITIONAL ON MAIN EFFECTS\n")

print(
  conditional_table,
  row.names = FALSE
)


# ============================================================
# 34. MAXIMUM CONDITIONAL INCREMENTAL R2
# ============================================================

delta_df <- data.frame(
  
  interaction = actual$interaction,
  
  main_correct = main_correct,
  
  max_delta_R2 = matrixStats::rowMaxs(
    test$R2
  ),
  
  baseline_R2 = actual$baseline_R2
)

delta_summary <- aggregate(
  
  max_delta_R2 ~ interaction+main_correct,
  
  data = delta_df,
  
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

cat("\nINCREMENTAL R2 DIAGNOSTIC\n")

print(
  delta_summary,
  row.names = FALSE
)


# ============================================================
# 35. SHARED PREDICTOR DISTRIBUTION CLASSIFIER
# ============================================================

dist_model <- fit_knn(
  
  rbind(train$DX1, train$DX2),
  
  c(
    
    train$metadata$distribution_x1,
    
    train$metadata$distribution_x2
  ),
  
  rbind(validation$DX1, validation$DX2),
  
  c(
    
    validation$metadata$distribution_x1,
    
    validation$metadata$distribution_x2
  )
)

dist_pred <- predict_knn(
  
  dist_model,
  
  rbind(test$DX1, test$DX2)
)

N_test <- nrow(actual)

pred_D1 <- dist_pred[seq_len(N_test)]

pred_D2 <- dist_pred[N_test+seq_len(N_test)]

distribution_table <- data.frame(
  
  task = c(
    "Distribution X1",
    "Distribution X2",
    "Both distributions"
  ),
  
  accuracy = c(
    
    accuracy(
      actual$distribution_x1,
      pred_D1
    ),
    
    accuracy(
      actual$distribution_x2,
      pred_D2
    ),
    
    100*mean(
      
      actual$distribution_x1 == pred_D1 &
        
        actual$distribution_x2 == pred_D2
    )
  )
)

cat("\nPREDICTOR DISTRIBUTION CLASSIFICATION\n")

print(
  distribution_table,
  row.names = FALSE
)


# ============================================================
# 36. COMPUTATIONAL COST
# ============================================================

extraction_times <-
  
  train$timings+
  
  validation$timings+
  
  test$timings


speed_table <- data.frame(
  
  method = names(models),
  
  features = c(
    
    16,
    
    16,
    
    q^2,
    
    q^2,
    
    5*q^2
  ),
  
  extraction_seconds = c(
    
    extraction_times["Direct"],
    
    extraction_times["Direct"],
    
    extraction_times["R2"],
    
    NA_real_,
    
    extraction_times["R2"]+
      extraction_times["Residuals"]
  ),
  
  classification_seconds = as.numeric(
    
    classification_times[names(models)]
  )
)

speed_table$interaction_total_seconds <-
  
  speed_table$extraction_seconds+
  
  speed_table$classification_seconds


speed_table$pipeline_seconds <-
  
  speed_table$interaction_total_seconds+
  
  extraction_times["Baseline"]+
  
  calibration_seconds


cat("\nCOMPUTATIONAL COST\n")

print(
  
  speed_table,
  
  row.names = FALSE,
  
  digits = 5
)

cat(
  
  "\nShared main-classifier calibration seconds:",
  
  calibration_seconds,
  
  "\n"
)

cat(
  
  "Shared main-effect fitting seconds:",
  
  extraction_times["Baseline"],
  
  "\n"
)

cat(
  
  "Kurtosis-only extraction was not independently timed.\n"
)


# ============================================================
# 37. EXAMPLE PREDICTIONS
# ============================================================

examples <- predictions_df[
  
  predictions_df$method == "Unsigned KNN",
  
  c(
    
    "f",
    
    "pred_f",
    
    "g",
    
    "pred_g",
    
    "interaction_pair",
    
    "pred_type",
    
    "baseline_R2"
  )
]

cat("\nEXAMPLE STRUCTURAL PREDICTIONS\n")

print(
  
  head(examples, 20),
  
  row.names = FALSE
)


# ============================================================
# 38. FINISH
# ============================================================

cat("\n========================================\n")
cat("REVISED POWERSCAN B2 COMPLETED\n")
cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-experiment_start)




print(main_effect_table, row.names = FALSE)

print(parameter_table, row.names = FALSE)

print(accuracy_table, row.names = FALSE)

print(interaction_type_table, row.names = FALSE)

print(conditional_table, row.names = FALSE)

print(delta_summary, row.names = FALSE)

print(speed_table, row.names = FALSE)













































































# ============================================================
# POWERSCAN B3
# SEPARATING INTERACTION MAGNITUDE FROM SURFACE SHAPE
#
# Uses existing revised B2 feature matrices.
# No data regeneration.
# No additional regression fitting.
# ============================================================

B3_start <- Sys.time()


# ============================================================
# 1. EXTRACT EXISTING DATA
# ============================================================

A <- train$R2
V <- validation$R2
T <- test$R2

train_meta <- train$metadata
val_meta <- validation$metadata
test_meta <- test$metadata

stopifnot(
  ncol(A) == 441,
  ncol(V) == 441,
  ncol(T) == 441
)

train_yes <- train_meta$interaction == "Yes"
val_yes <- val_meta$interaction == "Yes"
test_yes <- test_meta$interaction == "Yes"

test_no <- !test_yes


# ============================================================
# 2. MAXIMUM INCREMENTAL R2
# ============================================================

max_train <- matrixStats::rowMaxs(A)
max_val <- matrixStats::rowMaxs(V)
max_test <- matrixStats::rowMaxs(T)


# ============================================================
# 3. OPTIMISE INTERACTION DETECTION THRESHOLD
#
# Validation data only.
# ============================================================

values <- sort(unique(c(
  0,
  max_val,
  1
)))

thresholds <- c(
  -1,
  (head(values, -1) + tail(values, -1))/2,
  1
)

threshold_accuracy <- vapply(
  
  thresholds,
  
  function(t) {
    
    prediction <- max_val > t
    
    mean(prediction == val_yes)
  },
  
  numeric(1)
)

best_index <- which.max(threshold_accuracy)

best_threshold <- thresholds[best_index]

pred_max <- ifelse(
  
  max_test > best_threshold,
  
  "Yes",
  
  "No"
)

cat("\nOPTIMAL INTERACTION THRESHOLD\n")

cat(
  "Threshold:",
  best_threshold,
  "\n"
)

cat(
  "Validation accuracy:",
  100*threshold_accuracy[best_index],
  "%\n"
)


# ============================================================
# 4. INTERACTION DETECTION COMPARISON
# ============================================================

pred_original <- models[["R2 KNN"]]$interaction

detection_predictions <- list(
  
  "Direct Max" =
    models[["Direct Max"]]$interaction,
  
  "Direct KNN" =
    models[["Direct KNN"]]$interaction,
  
  "R2 KNN" =
    pred_original,
  
  "Maximum R2 threshold" =
    pred_max,
  
  "Kurtosis KNN" =
    models[["Kurtosis KNN"]]$interaction,
  
  "Unsigned KNN" =
    models[["Unsigned KNN"]]$interaction
)

detection_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(detection_predictions),
    
    function(method) {
      
      p <- detection_predictions[[method]]
      
      data.frame(
        
        method = method,
        
        accuracy = 100*mean(
          p == test_meta$interaction
        ),
        
        sensitivity = 100*mean(
          p[test_yes] == "Yes"
        ),
        
        specificity = 100*mean(
          p[test_no] == "No"
        ),
        
        false_positives = sum(
          p[test_no] == "Yes"
        ),
        
        false_negatives = sum(
          p[test_yes] == "No"
        )
      )
    }
  )
)

cat("\nINTERACTION DETECTION COMPARISON\n\n")

print(
  detection_table,
  row.names = FALSE
)


# ============================================================
# 5. NORMALISE EACH INTERACTION SURFACE
#
# Divide every feature by the maximum of its own
# dataset's interaction surface.
#
# Preserve shape, remove overall magnitude.
# ============================================================

normalise_surface <- function(X) {
  
  maxima <- matrixStats::rowMaxs(X)
  
  maxima[maxima <= 1e-12] <- 1
  
  sweep(
    X,
    1,
    maxima,
    "/"
  )
}

A_shape <- normalise_surface(A)
V_shape <- normalise_surface(V)
T_shape <- normalise_surface(T)

stopifnot(
  
  all(is.finite(A_shape)),
  
  all(is.finite(V_shape)),
  
  all(is.finite(T_shape))
)


# ============================================================
# 6. TRAIN NORMALISED SURFACE CLASSIFIER
#
# Train ONLY on genuine interactions.
# Tune K and scaling using positive validation data.
# ============================================================

cat("\nTRAINING NORMALISED SURFACE CLASSIFIER\n")

shape_model <- fit_knn(
  
  A_shape[train_yes, , drop = FALSE],
  
  train_meta$interaction_pair[train_yes],
  
  V_shape[val_yes, , drop = FALSE],
  
  val_meta$interaction_pair[val_yes]
)

pred_shape_pair <- predict_knn(
  shape_model,
  T_shape
)

pred_raw_pair <- models[["R2 KNN"]]$pair

cat(
  "Selected K:",
  shape_model$k,
  "\n"
)

cat(
  "Feature scaling:",
  shape_model$scaled,
  "\n"
)

cat(
  "Validation accuracy:",
  100*shape_model$validation_accuracy,
  "%\n"
)


# ============================================================
# 7. FOUR EXPERIMENTAL CONFIGURATIONS
# ============================================================

B3_models <- list(
  
  "Direct Max" = list(
    
    interaction = models[["Direct Max"]]$interaction,
    
    pair = models[["Direct Max"]]$pair
  ),
  
  "Direct KNN" = list(
    
    interaction = models[["Direct KNN"]]$interaction,
    
    pair = models[["Direct KNN"]]$pair
  ),
  
  "B2 Original" = list(
    
    interaction = pred_original,
    
    pair = pred_raw_pair
  ),
  
  "B3 Magnitude" = list(
    
    interaction = pred_max,
    
    pair = pred_raw_pair
  ),
  
  "B3 Shape" = list(
    
    interaction = pred_original,
    
    pair = pred_shape_pair
  ),
  
  "B3 Combined" = list(
    
    interaction = pred_max,
    
    pair = pred_shape_pair
  )
)


# ============================================================
# 8. EVALUATE ALL CONFIGURATIONS
# ============================================================

B3_evaluate <- function(method, model) {
  
  pred_I <- model$interaction
  
  pred_pair <- model$pair
  
  pred_type <- ifelse(
    
    pred_I == "Yes",
    
    pred_pair,
    
    "None"
  )
  
  true_pair <- test_meta$interaction_pair
  
  parts <- strsplit(
    pred_pair,
    "*",
    fixed = TRUE
  )
  
  pred_h <- vapply(
    
    parts,
    
    function(z) z[1],
    
    character(1)
  )
  
  pred_k <- vapply(
    
    parts,
    
    function(z) z[2],
    
    character(1)
  )
  
  main_correct <-
    
    test_meta$f == test_meta$pred_f &
    
    test_meta$g == test_meta$pred_g
  
  correct_detection <-
    
    pred_I == test_meta$interaction
  
  correct_pair <-
    
    pred_pair == true_pair
  
  correct_type <-
    
    pred_type == true_pair
  
  
  summary <- data.frame(
    
    method = method,
    
    interaction_detection =
      100*mean(correct_detection),
    
    sensitivity =
      100*mean(pred_I[test_yes] == "Yes"),
    
    specificity =
      100*mean(pred_I[test_no] == "No"),
    
    interaction_X1_family =
      100*mean(pred_h[test_yes] ==
                 test_meta$h[test_yes]),
    
    interaction_X2_family =
      100*mean(pred_k[test_yes] ==
                 test_meta$k[test_yes]),
    
    pair_ungated =
      100*mean(correct_pair[test_yes]),
    
    pair_gated =
      100*mean(correct_type[test_yes]),
    
    type_including_None =
      100*mean(correct_type),
    
    complete_structure =
      100*mean(main_correct & correct_type)
  )
  
  details <- data.frame(
    
    method = method,
    
    interaction = test_meta$interaction,
    
    true_pair = true_pair,
    
    pred_interaction = pred_I,
    
    pred_pair = pred_pair,
    
    pred_type = pred_type,
    
    correct_detection = correct_detection,
    
    correct_pair = correct_pair,
    
    correct_type = correct_type
  )
  
  list(
    
    summary = summary,
    
    details = details
  )
}


B3_results <- lapply(
  
  names(B3_models),
  
  function(method) {
    
    B3_evaluate(
      
      method,
      
      B3_models[[method]]
    )
  }
)

B3_accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    B3_results,
    function(z) z$summary
  )
)

B3_predictions <- do.call(
  
  rbind,
  
  lapply(
    B3_results,
    function(z) z$details
  )
)

cat("\n========================================\n")
cat("B3 MAIN ACCURACY RESULTS\n")
cat("========================================\n\n")

print(
  
  B3_accuracy_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 9. PERFORMANCE BY INTERACTION TYPE
# ============================================================

positive_results <- B3_predictions[
  
  B3_predictions$interaction == "Yes",
  
]

type_results <- aggregate(
  
  correct_type ~ true_pair + method,
  
  data = positive_results,
  
  FUN = function(x) 100*mean(x)
)

B3_type_table <- reshape(
  
  type_results,
  
  idvar = "true_pair",
  
  timevar = "method",
  
  direction = "wide"
)

names(B3_type_table) <- sub(
  
  "^correct_type\\.",
  
  "",
  
  names(B3_type_table)
)

cat("\nACCURACY BY INTERACTION TYPE\n\n")

print(
  B3_type_table,
  row.names = FALSE
)


# ============================================================
# 10. PAIRED COMPARISONS
#
# Does threshold detection improve on R2 KNN?
# Does normalisation improve family recognition?
# ============================================================

paired_comparison <- function(a, b, comparison) {
  
  stopifnot(length(a) == length(b))
  
  wins <- sum(a & !b)
  
  losses <- sum(!a & b)
  
  p_value <- if (wins+losses == 0) {
    
    1
    
  } else {
    
    binom.test(
      
      wins,
      
      wins+losses,
      
      p = 0.5
      
    )$p.value
  }
  
  data.frame(
    
    comparison = comparison,
    
    accuracy_gain_pp =
      100*(mean(a)-mean(b)),
    
    wins = wins,
    
    losses = losses,
    
    p_value = p_value
  )
}


B3_paired_table <- rbind(
  
  paired_comparison(
    
    pred_max == test_meta$interaction,
    
    pred_original == test_meta$interaction,
    
    "Maximum R2 vs R2 KNN detection"
  ),
  
  paired_comparison(
    
    pred_shape_pair[test_yes] ==
      test_meta$interaction_pair[test_yes],
    
    pred_raw_pair[test_yes] ==
      test_meta$interaction_pair[test_yes],
    
    "Normalised vs raw family classification"
  ),
  
  paired_comparison(
    
    ifelse(
      pred_max == "Yes",
      pred_shape_pair,
      "None"
    ) == test_meta$interaction_pair,
    
    ifelse(
      pred_original == "Yes",
      pred_raw_pair,
      "None"
    ) == test_meta$interaction_pair,
    
    "B3 Combined vs B2 Original"
  )
)

B3_paired_table$p_adjusted <- p.adjust(
  
  B3_paired_table$p_value,
  
  method = "holm"
)

cat("\nPAIRED COMPARISONS\n\n")

print(
  B3_paired_table,
  row.names = FALSE
)


# ============================================================
# 11. DIAGNOSTIC PLOTS
# ============================================================

old_par <- par(no.readonly = TRUE)

par(mfrow = c(1, 2))


# Maximum incremental R2 distributions

boxplot(
  
  log10(max_test + 1e-12) ~
    test_meta$interaction,
  
  xlab = "True interaction",
  
  ylab = "log10(Maximum incremental R2)",
  
  main = "Interaction separation",
  
  col = c("lightblue", "orange")
)

if (best_threshold > 0) {
  
  abline(
    
    h = log10(best_threshold),
    
    col = "red",
    
    lty = 2,
    
    lwd = 2
  )
}


# Validation threshold optimisation

positive_thresholds <- thresholds > 0 &
  thresholds < 1

plot(
  
  thresholds[positive_thresholds],
  
  100*threshold_accuracy[positive_thresholds],
  
  type = "l",
  
  log = "x",
  
  lwd = 2,
  
  xlab = "Interaction threshold",
  
  ylab = "Validation accuracy (%)",
  
  main = "Threshold optimisation"
)

if (best_threshold > 0) {
  
  abline(
    
    v = best_threshold,
    
    col = "red",
    
    lty = 2,
    
    lwd = 2
  )
}

par(old_par)


# ============================================================
# 12. FINISH
# ============================================================

cat("\n========================================\n")
cat("POWERSCAN B3 COMPLETED\n")
cat("========================================\n")

print(Sys.time()-B3_start)


print(detection_table, row.names = FALSE)
print(B3_accuracy_table, row.names = FALSE)
print(B3_type_table, row.names = FALSE)
print(B3_paired_table, row.names = FALSE)































# ============================================================
# POWERSCAN B4
# DIRECTIONAL INTERACTION FINGERPRINTS
#
# Requires revised B2 and B3 objects.
# No new data generation or regression fitting.
# ============================================================

B4_start <- Sys.time()

q <- 21

stopifnot(
  ncol(train$R2) == q^2,
  ncol(validation$R2) == q^2,
  ncol(test$R2) == q^2
)

tr_yes <- train$metadata$interaction == "Yes"
va_yes <- validation$metadata$interaction == "Yes"
te_yes <- test$metadata$interaction == "Yes"

# Fixed interaction detector from B3

fixed_detector <- B3_models[["B3 Combined"]]$interaction

stopifnot(
  length(fixed_detector) == nrow(test$R2)
)


# ============================================================
# 1. ROW NORMALISATION
# ============================================================

B4_normalise <- function(X) {
  
  maxima <- matrixStats::rowMaxs(X)
  
  maxima[maxima <= 1e-12] <- 1
  
  sweep(X, 1, maxima, "/")
}


# ============================================================
# 2. EXTRACT DIRECTIONAL AND SVD PROFILES
#
# B2 stores the interaction surface in column-major order.
#
# Rows: powers of X1
# Columns: powers of X2
# ============================================================

extract_directional <- function(X) {
  
  N <- nrow(X)
  
  D1 <- matrix(0, N, q)
  D2 <- matrix(0, N, q)
  
  S1 <- matrix(0, N, q)
  S2 <- matrix(0, N, q)
  
  rank1_energy <- numeric(N)
  
  for (i in seq_len(N)) {
    
    P <- matrix(
      X[i, ],
      nrow = q,
      ncol = q
    )
    
    # --------------------------------------------------------
    # Maximum directional profiles
    # --------------------------------------------------------
    
    D1[i, ] <- matrixStats::rowMaxs(P)
    
    D2[i, ] <- matrixStats::colMaxs(P)
    
    
    # --------------------------------------------------------
    # Leading singular vectors
    # --------------------------------------------------------
    
    if (max(P) > 1e-12) {
      
      decomposition <- svd(
        P,
        nu = 1,
        nv = 1
      )
      
      # Remove arbitrary SVD sign ambiguity.
      # The original interaction surface is nonnegative.
      
      S1[i, ] <- abs(decomposition$u[, 1])
      
      S2[i, ] <- abs(decomposition$v[, 1])
      
      
      # Proportion of squared matrix energy
      # explained by the leading rank-one component.
      
      rank1_energy[i] <-
        
        decomposition$d[1]^2 /
        
        sum(decomposition$d^2)
    }
  }
  
  
  # Normalise the two directions INDEPENDENTLY
  
  D1_norm <- B4_normalise(D1)
  
  D2_norm <- B4_normalise(D2)
  
  S1_norm <- B4_normalise(S1)
  
  S2_norm <- B4_normalise(S2)
  
  
  list(
    
    Raw = X,
    
    Normalised = B4_normalise(X),
    
    Directional = cbind(D1, D2),
    
    Directional_Normalised =
      cbind(D1_norm, D2_norm),
    
    D1 = D1_norm,
    
    D2 = D2_norm,
    
    S1 = S1_norm,
    
    S2 = S2_norm,
    
    rank1_energy = rank1_energy
  )
}


cat("\nEXTRACTING DIRECTIONAL PROFILES\n")

B4_train <- extract_directional(train$R2)

B4_val <- extract_directional(validation$R2)

B4_test <- extract_directional(test$R2)


# ============================================================
# 3. JOINT CLASSIFICATION
#
# One KNN classifier, 16 possible interaction pairs.
# Train and validate only on genuine interactions.
# ============================================================

B4_joint_classifier <- function(feature) {
  
  model <- fit_knn(
    
    B4_train[[feature]][tr_yes, , drop = FALSE],
    
    train$metadata$interaction_pair[tr_yes],
    
    B4_val[[feature]][va_yes, , drop = FALSE],
    
    validation$metadata$interaction_pair[va_yes]
  )
  
  predictions <- predict_knn(
    model,
    B4_test[[feature]]
  )
  
  list(
    
    pair = predictions,
    
    k = model$k,
    
    scaled = model$scaled,
    
    validation_accuracy =
      100*model$validation_accuracy
  )
}


# ============================================================
# 4. INDEPENDENT CLASSIFICATION
#
# Two separate four-class KNN classifiers.
#
# X1 classifier sees ONLY its own directional profile.
# X2 classifier sees ONLY its own directional profile.
# ============================================================

B4_separate_classifier <- function(feature1, feature2) {
  
  model1 <- fit_knn(
    
    B4_train[[feature1]][tr_yes, , drop = FALSE],
    
    train$metadata$h[tr_yes],
    
    B4_val[[feature1]][va_yes, , drop = FALSE],
    
    validation$metadata$h[va_yes]
  )
  
  model2 <- fit_knn(
    
    B4_train[[feature2]][tr_yes, , drop = FALSE],
    
    train$metadata$k[tr_yes],
    
    B4_val[[feature2]][va_yes, , drop = FALSE],
    
    validation$metadata$k[va_yes]
  )
  
  pred1 <- predict_knn(
    model1,
    B4_test[[feature1]]
  )
  
  pred2 <- predict_knn(
    model2,
    B4_test[[feature2]]
  )
  
  list(
    
    pair = paste(
      pred1,
      pred2,
      sep = "*"
    ),
    
    pred1 = pred1,
    
    pred2 = pred2,
    
    k1 = model1$k,
    
    k2 = model2$k,
    
    scaled1 = model1$scaled,
    
    scaled2 = model2$scaled,
    
    validation_accuracy1 =
      100*model1$validation_accuracy,
    
    validation_accuracy2 =
      100*model2$validation_accuracy
  )
}


# ============================================================
# 5. RUN ALL SIX CONFIGURATIONS
# ============================================================

B4_models <- list()

joint_methods <- c(
  
  "Raw Surface" = "Raw",
  
  "Normalised Surface" = "Normalised",
  
  "Directional Joint" = "Directional",
  
  "Normalised Directional Joint" =
    "Directional_Normalised"
)

B4_times <- numeric()


for (method in names(joint_methods)) {
  
  cat("\nRunning:", method, "\n")
  
  start <- proc.time()[["elapsed"]]
  
  B4_models[[method]] <-
    
    B4_joint_classifier(
      joint_methods[[method]]
    )
  
  B4_times[method] <-
    
    proc.time()[["elapsed"]]-start
}


cat("\nRunning: Separate Directional\n")

start <- proc.time()[["elapsed"]]

B4_models[["Separate Directional"]] <-
  
  B4_separate_classifier("D1", "D2")

B4_times["Separate Directional"] <-
  
  proc.time()[["elapsed"]]-start


cat("\nRunning: Separate SVD\n")

start <- proc.time()[["elapsed"]]

B4_models[["Separate SVD"]] <-
  
  B4_separate_classifier("S1", "S2")

B4_times["Separate SVD"] <-
  
  proc.time()[["elapsed"]]-start


# Give every PowerScan method the SAME detector

for (method in names(B4_models)) {
  
  B4_models[[method]]$interaction <-
    fixed_detector
}


# Add original direct-fitting competitors

B4_models[["Direct Max"]] <- list(
  
  pair = models[["Direct Max"]]$pair,
  
  interaction =
    models[["Direct Max"]]$interaction
)

B4_models[["Direct KNN"]] <- list(
  
  pair = models[["Direct KNN"]]$pair,
  
  interaction =
    models[["Direct KNN"]]$interaction
)


# ============================================================
# 6. EVALUATION
# ============================================================

B4_evaluate <- function(method, model) {
  
  actual <- test$metadata
  
  pred_pair <- model$pair
  
  pred_I <- model$interaction
  
  stopifnot(
    
    length(pred_pair) == nrow(actual),
    
    length(pred_I) == nrow(actual)
  )
  
  parts <- strsplit(
    pred_pair,
    "*",
    fixed = TRUE
  )
  
  pred1 <- vapply(
    parts,
    function(z) z[1],
    character(1)
  )
  
  pred2 <- vapply(
    parts,
    function(z) z[2],
    character(1)
  )
  
  pred_type <- ifelse(
    
    pred_I == "Yes",
    
    pred_pair,
    
    "None"
  )
  
  correct1 <- pred1 == actual$h
  
  correct2 <- pred2 == actual$k
  
  correct_pair <-
    
    pred_pair == actual$interaction_pair
  
  correct_type <-
    
    pred_type == actual$interaction_pair
  
  correct_I <-
    
    pred_I == actual$interaction
  
  main_correct <-
    
    actual$f == actual$pred_f &
    
    actual$g == actual$pred_g
  
  summary <- data.frame(
    
    method = method,
    
    detection =
      100*mean(correct_I),
    
    interaction_X1 =
      100*mean(correct1[te_yes]),
    
    interaction_X2 =
      100*mean(correct2[te_yes]),
    
    pair_ungated =
      100*mean(correct_pair[te_yes]),
    
    pair_gated =
      100*mean(correct_type[te_yes]),
    
    type_including_None =
      100*mean(correct_type),
    
    complete_structure =
      100*mean(main_correct & correct_type)
  )
  
  details <- data.frame(
    
    method = method,
    
    true_pair = actual$interaction_pair,
    
    true_interaction = actual$interaction,
    
    correct1 = correct1,
    
    correct2 = correct2,
    
    correct_pair = correct_pair,
    
    correct_type = correct_type
  )
  
  list(
    summary = summary,
    details = details
  )
}


B4_results <- lapply(
  
  names(B4_models),
  
  function(method) {
    
    B4_evaluate(
      method,
      B4_models[[method]]
    )
  }
)


B4_accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    B4_results,
    function(z) z$summary
  )
)

B4_predictions <- do.call(
  
  rbind,
  
  lapply(
    B4_results,
    function(z) z$details
  )
)


feature_counts <- c(
  
  "Raw Surface" = 441,
  
  "Normalised Surface" = 441,
  
  "Directional Joint" = 42,
  
  "Normalised Directional Joint" = 42,
  
  "Separate Directional" = 42,
  
  "Separate SVD" = 42,
  
  "Direct Max" = 16,
  
  "Direct KNN" = 16
)

B4_accuracy_table$features <-
  
  as.numeric(
    
    feature_counts[B4_accuracy_table$method]
  )


cat("\n====================================\n")
cat("B4 ACCURACY RESULTS (%)\n")
cat("====================================\n\n")

print(
  
  B4_accuracy_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 7. RANK-ONE DIAGNOSTICS
#
# How much of the interaction surface can be
# reconstructed by its first singular component?
# ============================================================

rank_df <- data.frame(
  
  interaction = test$metadata$interaction,
  
  main_correct =
    
    test$metadata$f == test$metadata$pred_f &
    
    test$metadata$g == test$metadata$pred_g,
  
  rank1_energy = B4_test$rank1_energy
)

B4_rank_table <- aggregate(
  
  rank1_energy ~ interaction + main_correct,
  
  data = rank_df,
  
  FUN = function(x) {
    
    c(
      
      mean = mean(x),
      
      median = median(x),
      
      q05 = as.numeric(quantile(x, 0.05)),
      
      q95 = as.numeric(quantile(x, 0.95)),
      
      proportion_above_95 =
        mean(x >= 0.95)
    )
  }
)

cat("\nRANK-ONE ENERGY DIAGNOSTICS\n\n")

print(
  
  B4_rank_table,
  
  row.names = FALSE
)


# ============================================================
# 8. RANK-ONE ENERGY BY INTERACTION FAMILY
# ============================================================

B4_rank_by_type <- aggregate(
  
  rank1_energy ~ interaction_pair,
  
  data = data.frame(
    
    interaction_pair =
      test$metadata$interaction_pair[te_yes],
    
    rank1_energy =
      B4_test$rank1_energy[te_yes]
  ),
  
  FUN = mean
)

B4_rank_by_type <- B4_rank_by_type[
  
  order(-B4_rank_by_type$rank1_energy),
  
]

cat("\nRANK-ONE ENERGY BY INTERACTION TYPE\n\n")

print(
  
  B4_rank_by_type,
  
  row.names = FALSE
)


# ============================================================
# 9. ACCURACY BY INTERACTION TYPE
# ============================================================

B4_positive <- B4_predictions[
  
  B4_predictions$true_interaction == "Yes",
  
]

type_results <- aggregate(
  
  correct_pair ~ true_pair + method,
  
  data = B4_positive,
  
  FUN = function(x) 100*mean(x)
)

B4_type_table <- reshape(
  
  type_results,
  
  idvar = "true_pair",
  
  timevar = "method",
  
  direction = "wide"
)

names(B4_type_table) <- sub(
  
  "^correct_pair\\.",
  
  "",
  
  names(B4_type_table)
)

cat("\nUNGATED ACCURACY BY INTERACTION TYPE (%)\n\n")

print(
  
  B4_type_table,
  
  row.names = FALSE
)


# ============================================================
# 10. PAIRED COMPARISONS
#
# Compare compressed representations against the
# normalised 441-feature surface.
#
# Only genuine interactions, without detection errors.
# ============================================================

reference <- B4_models[["Normalised Surface"]]$pair

reference_correct <-
  
  reference[te_yes] ==
  
  test$metadata$interaction_pair[te_yes]

paired_methods <- c(
  
  "Raw Surface",
  
  "Directional Joint",
  
  "Normalised Directional Joint",
  
  "Separate Directional",
  
  "Separate SVD"
)

B4_paired_table <- do.call(
  
  rbind,
  
  lapply(
    
    paired_methods,
    
    function(method) {
      
      candidate_correct <-
        
        B4_models[[method]]$pair[te_yes] ==
        
        test$metadata$interaction_pair[te_yes]
      
      wins <- sum(
        candidate_correct & !reference_correct
      )
      
      losses <- sum(
        !candidate_correct & reference_correct
      )
      
      p_value <- if (wins+losses == 0) {
        
        1
        
      } else {
        
        binom.test(
          
          wins,
          
          wins+losses,
          
          p = 0.5
          
        )$p.value
      }
      
      data.frame(
        
        method = method,
        
        accuracy_gain_pp =
          
          100*(
            
            mean(candidate_correct)-
              
              mean(reference_correct)
          ),
        
        wins = wins,
        
        losses = losses,
        
        p_value = p_value
      )
    }
  )
)

B4_paired_table$p_adjusted <- p.adjust(
  
  B4_paired_table$p_value,
  
  method = "holm"
)

cat("\nPAIRED COMPARISONS VS NORMALISED SURFACE\n\n")

print(
  
  B4_paired_table,
  
  row.names = FALSE
)


# ============================================================
# 11. KNN CLASSIFICATION TIMES
# ============================================================

B4_speed_table <- data.frame(
  
  method = names(B4_times),
  
  features = as.numeric(
    
    feature_counts[names(B4_times)]
  ),
  
  classification_seconds =
    
    as.numeric(B4_times)
)

cat("\nKNN CLASSIFICATION TIMES\n\n")

print(
  
  B4_speed_table,
  
  row.names = FALSE
)


# ============================================================
# 12. VISUALISE EXAMPLE INTERACTION SURFACES
#
# Compare the original surface and its rank-one
# approximation for one genuine interaction.
# ============================================================

positive_indices <- which(te_yes)

# Select a representative surface:
# closest to median positive rank-one energy.

median_energy <- median(
  
  B4_test$rank1_energy[te_yes]
)

example_index <- positive_indices[
  
  which.min(
    
    abs(
      
      B4_test$rank1_energy[te_yes]-
        
        median_energy
    )
  )
]

P <- matrix(
  
  test$R2[example_index, ],
  
  nrow = q,
  
  ncol = q
)

decomposition <- svd(P, nu = 1, nv = 1)

P_rank1 <-
  
  decomposition$d[1] *
  
  outer(
    
    decomposition$u[, 1],
    
    decomposition$v[, 1]
  )

powers <- seq(-10, 10, by = 1)

common_range <- range(P, P_rank1)

old_par <- par(no.readonly = TRUE)

par(mfrow = c(2, 2))


image(
  
  powers,
  
  powers,
  
  P,
  
  zlim = common_range,
  
  xlab = "Power X1",
  
  ylab = "Power X2",
  
  main = "Original interaction surface"
)


image(
  
  powers,
  
  powers,
  
  P_rank1,
  
  zlim = common_range,
  
  xlab = "Power X1",
  
  ylab = "Power X2",
  
  main = "Rank-one approximation"
)


plot(
  
  powers,
  
  B4_test$D1[example_index, ],
  
  type = "l",
  
  lwd = 2,
  
  ylim = c(0, 1),
  
  xlab = "Power",
  
  ylab = "Normalised profile",
  
  main = "X1 directional fingerprint"
)

lines(
  
  powers,
  
  B4_test$S1[example_index, ],
  
  col = "red",
  
  lwd = 2,
  
  lty = 2
)

legend(
  
  "topright",
  
  legend = c("Maximum", "SVD"),
  
  col = c("black", "red"),
  
  lty = c(1, 2),
  
  bty = "n"
)


plot(
  
  powers,
  
  B4_test$D2[example_index, ],
  
  type = "l",
  
  lwd = 2,
  
  ylim = c(0, 1),
  
  xlab = "Power",
  
  ylab = "Normalised profile",
  
  main = "X2 directional fingerprint"
)

lines(
  
  powers,
  
  B4_test$S2[example_index, ],
  
  col = "red",
  
  lwd = 2,
  
  lty = 2
)

legend(
  
  "topright",
  
  legend = c("Maximum", "SVD"),
  
  col = c("black", "red"),
  
  lty = c(1, 2),
  
  bty = "n"
)

par(old_par)

cat(
  
  "\nExample true interaction:",
  
  test$metadata$interaction_pair[example_index],
  
  "\n"
)

cat(
  
  "Rank-one energy:",
  
  B4_test$rank1_energy[example_index],
  
  "\n"
)


# ============================================================
# 13. FINISH
# ============================================================

cat("\n====================================\n")
cat("POWERSCAN B4 COMPLETED\n")
cat("====================================\n")

print(Sys.time()-B4_start)



print(B4_accuracy_table, row.names = FALSE)

print(B4_rank_table, row.names = FALSE)

print(B4_rank_by_type, row.names = FALSE)

print(B4_type_table, row.names = FALSE)

print(B4_paired_table, row.names = FALSE)

print(B4_speed_table, row.names = FALSE)














# ============================================================
# POWERSCAN B5
# EXPANDED TRAINING LIBRARY
# 1000 DATASETS PER EXACT CANDIDATE FUNCTION
# ============================================================

library(RANN)
library(matrixStats)

B5_start <- Sys.time()

B5_seed <- 2035

target_per_function <- 1000L

m <- nrow(templates)

stopifnot(m == 19, n == 1000)

target_N <- target_per_function*m

q <- length(power_grid)

batch_size <- 128L


# ============================================================
# 1. REUSE EXISTING POSITIVE TRAINING DATA
# ============================================================

old_positive <- which(
  train$metadata$interaction == "Yes"
)

id_cols <- c("id_f", "id_g", "id_h", "id_k")

old_plan <- train$metadata[
  old_positive,
  id_cols,
  drop = FALSE
]

old_N <- nrow(old_plan)

new_N <- target_N-old_N

stopifnot(new_N > 0)

cat("\nExisting training datasets:", old_N, "\n")
cat("Additional training datasets:", new_N, "\n")
cat("Final training datasets:", target_N, "\n")


# ============================================================
# 2. EXACTLY BALANCE ALL FOUR FUNCTIONAL POSITIONS
#
# Each of the 19 candidate functions appears exactly
# 1000 times in every position: f, g, h, k.
# ============================================================

set.seed(B5_seed)

fill_position <- function(old_ids) {
  
  existing <- tabulate(
    old_ids,
    nbins = m
  )
  
  remaining <- target_per_function-existing
  
  stopifnot(all(remaining >= 0))
  
  ids <- rep(
    seq_len(m),
    times = remaining
  )
  
  ids[sample.int(length(ids))]
}


new_plan <- data.frame(
  
  id_f = fill_position(old_plan$id_f),
  
  id_g = fill_position(old_plan$id_g),
  
  id_h = fill_position(old_plan$id_h),
  
  id_k = fill_position(old_plan$id_k),
  
  interaction = "Yes"
)


add_labels <- function(plan) {
  
  plan$f <- templates$family[plan$id_f]
  
  plan$g <- templates$family[plan$id_g]
  
  plan$h <- templates$family[plan$id_h]
  
  plan$k <- templates$family[plan$id_k]
  
  plan$interaction_pair <- paste(
    plan$h,
    plan$k,
    sep = "*"
  )
  
  plan
}

new_plan <- add_labels(new_plan)

full_plan <- rbind(
  
  old_plan,
  
  new_plan[, id_cols]
)


# ============================================================
# 3. VERIFY EXACT TRAINING BALANCE
# ============================================================

coverage_table <- data.frame(
  
  id = templates$id,
  
  family = templates$family,
  
  parameter = templates$parameter,
  
  phase = templates$phase,
  
  main_X1 = tabulate(full_plan$id_f, m),
  
  main_X2 = tabulate(full_plan$id_g, m),
  
  interaction_X1 = tabulate(full_plan$id_h, m),
  
  interaction_X2 = tabulate(full_plan$id_k, m)
)

stopifnot(
  
  all(
    coverage_table[, 5:8] ==
      target_per_function
  )
)

cat("\nEXACT FUNCTION COVERAGE\n")

print(
  coverage_table,
  row.names = FALSE
)


# Check all 361 exact interaction parameter pairs

pair_coverage <- table(
  
  factor(full_plan$id_h, levels = seq_len(m)),
  
  factor(full_plan$id_k, levels = seq_len(m))
)

stopifnot(all(pair_coverage > 0))

cat("\nExact interaction parameter pairs:",
    
    sum(pair_coverage > 0), "\n")

cat("Minimum repetitions per pair:",
    
    min(pair_coverage), "\n")

cat("Maximum repetitions per pair:",
    
    max(pair_coverage), "\n")

cat("Mean repetitions per pair:",
    
    mean(pair_coverage), "\n")


# ============================================================
# 4. FRESH VALIDATION AND TEST PLANS
#
# Draw generating parameters from the original
# training plan.
#
# Thus BOTH small and expanded training libraries
# contain every exact tested parameter combination.
#
# Raw observations are generated independently.
# ============================================================

B5_val_plan <- make_matched_plan(
  
  train_plan,
  
  reps = 2,
  
  rng_seed = B5_seed+1
)

B5_test_plan <- make_matched_plan(
  
  train_plan,
  
  reps = 4,
  
  rng_seed = B5_seed+2
)


stopifnot(
  
  all(
    parameter_key(B5_val_plan) %in%
      parameter_key(train_plan)
  ),
  
  all(
    parameter_key(B5_test_plan) %in%
      parameter_key(train_plan)
  )
)


B5_val_plan$interaction_pair <- ifelse(
  
  B5_val_plan$interaction == "Yes",
  
  paste(
    B5_val_plan$h,
    B5_val_plan$k,
    sep = "*"
  ),
  
  "None"
)

B5_test_plan$interaction_pair <- ifelse(
  
  B5_test_plan$interaction == "Yes",
  
  paste(
    B5_test_plan$h,
    B5_test_plan$k,
    sep = "*"
  ),
  
  "None"
)

cat("\nFresh validation datasets:",
    
    nrow(B5_val_plan), "\n")

cat("Fresh test datasets:",
    
    nrow(B5_test_plan), "\n")


# ============================================================
# 5. DIRECTIONAL FINGERPRINT EXTRACTION
#
# Retain only:
# D1: 21 directional maximum features
# D2: 21 directional maximum features
# S1: 21 leading left singular-vector features
# S2: 21 leading right singular-vector features
# ============================================================

B5_normalise_vector <- function(x) {
  
  maximum <- max(abs(x))
  
  if (maximum <= 1e-12) {
    return(rep(0, length(x)))
  }
  
  x/maximum
}


B5_extract_profiles <- function(P) {
  
  D1 <- B5_normalise_vector(
    
    matrixStats::rowMaxs(P)
  )
  
  D2 <- B5_normalise_vector(
    
    matrixStats::colMaxs(P)
  )
  
  if (max(P) > 1e-12) {
    
    decomposition <- svd(
      P,
      nu = 1,
      nv = 1
    )
    
    S1 <- B5_normalise_vector(
      abs(decomposition$u[, 1])
    )
    
    S2 <- B5_normalise_vector(
      abs(decomposition$v[, 1])
    )
    
  } else {
    
    S1 <- S2 <- rep(0, q)
  }
  
  list(
    
    D1 = D1,
    
    D2 = D2,
    
    S1 = S1,
    
    S2 = S2,
    
    magnitude = max(P)
  )
}


# ============================================================
# 6. MEMORY-EFFICIENT FEATURE GENERATION
#
# Generate raw data in batches.
# Fit and fix main effects.
# Scan 441 interaction candidates.
# Extract directional profiles.
# Discard raw observations and full surfaces.
#
# NO residual statistic calculation.
# ============================================================

B5_generate_features <- function(
    plan,
    rng_seed,
    split_name
) {
  
  set.seed(rng_seed)
  
  N <- nrow(plan)
  
  D1 <- matrix(0, N, q)
  D2 <- matrix(0, N, q)
  
  S1 <- matrix(0, N, q)
  S2 <- matrix(0, N, q)
  
  Direct <- matrix(0, N, 16)
  
  magnitude <- numeric(N)
  
  main1 <- character(N)
  main2 <- character(N)
  
  start <- proc.time()[["elapsed"]]
  
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  
  for (b in seq_along(batches)) {
    
    ids <- batches[[b]]
    
    
    # Generate only one small batch of raw data
    
    raw <- lapply(
      
      ids,
      
      function(i) {
        
        generate_dataset(plan[i, ])
      }
    )
    
    
    # Existing fixed-main-effect pipeline
    
    baselines <- fit_main_baselines(raw)
    
    
    for (j in seq_along(ids)) {
      
      i <- ids[j]
      
      d <- raw[[j]]
      
      base <- baselines[[j]]
      
      
      # ------------------------------------------------------
      # POWERSCAN
      # ------------------------------------------------------
      
      A <- get_power_matrix(d$x1)
      
      B <- get_power_matrix(d$x2)
      
      scan <- interaction_scan(
        A, B, base
      )
      
      P <- scan$delta
      
      profiles <- B5_extract_profiles(P)
      
      D1[i, ] <- profiles$D1
      
      D2[i, ] <- profiles$D2
      
      S1[i, ] <- profiles$S1
      
      S2[i, ] <- profiles$S2
      
      magnitude[i] <- profiles$magnitude
      
      
      # ------------------------------------------------------
      # EXACT DIRECT EXHAUSTION
      # ------------------------------------------------------
      
      DA <- get_direct_matrix(d$x1)
      
      DB <- get_direct_matrix(d$x2)
      
      DS <- interaction_scan(
        DA, DB, base
      )
      
      Direct[i, ] <- direct_pair_scores(
        DS$delta
      )
      
      
      # Record predicted main families
      
      main1[i] <- base$fit1$family
      
      main2[i] <- base$fit2$family
    }
    
    
    # Release raw data immediately
    
    rm(raw, baselines)
    
    if (b %% 5 == 0 || b == length(batches)) {
      
      cat(
        
        split_name,
        
        "|", max(ids), "/", N,
        
        "| Elapsed seconds:",
        
        round(
          proc.time()[["elapsed"]]-start,
          1
        ),
        
        "\n"
      )
    }
  }
  
  
  stopifnot(
    
    all(is.finite(D1)),
    
    all(is.finite(D2)),
    
    all(is.finite(S1)),
    
    all(is.finite(S2)),
    
    all(is.finite(Direct))
  )
  
  
  list(
    
    D1 = D1,
    
    D2 = D2,
    
    S1 = S1,
    
    S2 = S2,
    
    Direct = Direct,
    
    magnitude = magnitude,
    
    main1 = main1,
    
    main2 = main2,
    
    metadata = plan,
    
    seconds =
      proc.time()[["elapsed"]]-start
  )
}


# ============================================================
# 7. GENERATE ADDITIONAL TRAINING DATA
# ============================================================

cat("\nGENERATING ADDITIONAL TRAINING DATA\n")

B5_new <- B5_generate_features(
  
  new_plan,
  
  B5_seed+101,
  
  "Additional training"
)


# ============================================================
# 8. MERGE OLD AND NEW TRAINING FEATURES
# ============================================================

B5_small_train <- list(
  
  D1 = B4_train$D1[old_positive, , drop = FALSE],
  
  D2 = B4_train$D2[old_positive, , drop = FALSE],
  
  S1 = B4_train$S1[old_positive, , drop = FALSE],
  
  S2 = B4_train$S2[old_positive, , drop = FALSE],
  
  Direct = train$Direct[old_positive, , drop = FALSE],
  
  h = train$metadata$h[old_positive],
  
  k = train$metadata$k[old_positive],
  
  pair = train$metadata$interaction_pair[old_positive]
)


B5_large_train <- list(
  
  D1 = rbind(
    B5_small_train$D1,
    B5_new$D1
  ),
  
  D2 = rbind(
    B5_small_train$D2,
    B5_new$D2
  ),
  
  S1 = rbind(
    B5_small_train$S1,
    B5_new$S1
  ),
  
  S2 = rbind(
    B5_small_train$S2,
    B5_new$S2
  ),
  
  Direct = rbind(
    B5_small_train$Direct,
    B5_new$Direct
  ),
  
  h = c(
    B5_small_train$h,
    new_plan$h
  ),
  
  k = c(
    B5_small_train$k,
    new_plan$k
  ),
  
  pair = c(
    B5_small_train$pair,
    new_plan$interaction_pair
  )
)

stopifnot(
  
  nrow(B5_large_train$D1) == target_N,
  
  nrow(B5_large_train$S1) == target_N,
  
  length(B5_large_train$pair) == target_N
)

rm(B5_new)

invisible(gc())


# ============================================================
# 9. GENERATE FRESH VALIDATION AND TEST DATA
# ============================================================

cat("\nGENERATING FRESH VALIDATION DATA\n")

B5_val <- B5_generate_features(
  
  B5_val_plan,
  
  B5_seed+102,
  
  "Validation"
)

cat("\nGENERATING FRESH TEST DATA\n")

B5_test <- B5_generate_features(
  
  B5_test_plan,
  
  B5_seed+103,
  
  "Testing"
)

B5_va_yes <- B5_val$metadata$interaction == "Yes"

B5_te_yes <- B5_test$metadata$interaction == "Yes"

B5_actual <- B5_test$metadata


# ============================================================
# 10. FAST EXACT KNN
#
# RANN instead of constructing huge distance matrices.
#
# eps = 0 means exact nearest-neighbour search.
# ============================================================

B5_fit_predict <- function(
    
  A,
  
  labels,
  
  V,
  
  val_labels,
  
  T
) {
  
  centre <- colMeans(A)
  
  spread <- apply(A, 2, sd)
  
  spread[spread < 1e-12] <- 1
  
  scale_X <- function(X) {
    
    sweep(
      sweep(X, 2, centre, "-"),
      2, spread, "/"
    )
  }
  
  ks <- k_values[k_values <= nrow(A)]
  
  best_accuracy <- -Inf
  
  best_k <- NA_integer_
  
  best_scaled <- FALSE
  
  
  for (scaled in c(FALSE, TRUE)) {
    
    X_train <- if (scaled) {
      scale_X(A)
    } else {
      A
    }
    
    X_val <- if (scaled) {
      scale_X(V)
    } else {
      V
    }
    
    nn <- RANN::nn2(
      
      data = X_train,
      
      query = X_val,
      
      k = max(ks),
      
      eps = 0
    )
    
    pred <- knn_vote(
      
      nn$nn.idx,
      
      labels,
      
      ks
    )
    
    acc <- colMeans(pred == val_labels)
    
    j <- which.max(acc)
    
    if (acc[j] > best_accuracy) {
      
      best_accuracy <- acc[j]
      
      best_k <- ks[j]
      
      best_scaled <- scaled
    }
  }
  
  
  X_train <- if (best_scaled) {
    scale_X(A)
  } else {
    A
  }
  
  X_test <- if (best_scaled) {
    scale_X(T)
  } else {
    T
  }
  
  nn <- RANN::nn2(
    
    data = X_train,
    
    query = X_test,
    
    k = best_k,
    
    eps = 0
  )
  
  prediction <- as.character(
    
    knn_vote(
      
      nn$nn.idx,
      
      labels,
      
      best_k
    )
  )
  
  stopifnot(length(prediction) == nrow(T))
  
  list(
    
    prediction = prediction,
    
    k = best_k,
    
    scaled = best_scaled,
    
    validation_accuracy =
      100*best_accuracy
  )
}


# ============================================================
# 11. SEPARATE INTERACTION FAMILY CLASSIFICATION
# ============================================================

B5_classify_separate <- function(
    training,
    feature1,
    feature2
) {
  
  model1 <- B5_fit_predict(
    
    training[[feature1]],
    
    training$h,
    
    B5_val[[feature1]][B5_va_yes, , drop = FALSE],
    
    B5_val$metadata$h[B5_va_yes],
    
    B5_test[[feature1]]
  )
  
  
  model2 <- B5_fit_predict(
    
    training[[feature2]],
    
    training$k,
    
    B5_val[[feature2]][B5_va_yes, , drop = FALSE],
    
    B5_val$metadata$k[B5_va_yes],
    
    B5_test[[feature2]]
  )
  
  
  list(
    
    pair = paste(
      
      model1$prediction,
      
      model2$prediction,
      
      sep = "*"
    ),
    
    model1 = model1,
    
    model2 = model2
  )
}


# ============================================================
# 12. INTERACTION DETECTION
#
# Same threshold detector for every PowerScan model.
# Direct methods have their own threshold calibrated
# from the direct-fitting scores.
# ============================================================

B5_threshold_detector <- function(
    val_score,
    test_score
) {
  
  thresholds <- sort(unique(c(
    -Inf,
    val_score,
    Inf
  )))
  
  accuracy <- vapply(
    
    thresholds,
    
    function(t) {
      
      mean(
        (val_score > t) == B5_va_yes
      )
    },
    
    numeric(1)
  )
  
  threshold <- thresholds[
    which.max(accuracy)
  ]
  
  list(
    
    threshold = threshold,
    
    prediction = ifelse(
      
      test_score > threshold,
      
      "Yes",
      
      "No"
    )
  )
}


PS_detector <- B5_threshold_detector(
  
  B5_val$magnitude,
  
  B5_test$magnitude
)

Direct_detector <- B5_threshold_detector(
  
  matrixStats::rowMaxs(B5_val$Direct),
  
  matrixStats::rowMaxs(B5_test$Direct)
)


# ============================================================
# 13. RUN ALL COMPETITORS
# ============================================================

B5_models <- list()

B5_times <- numeric()


configurations <- list(
  
  "Directional 1024" = list(
    
    training = B5_small_train,
    
    f1 = "D1",
    
    f2 = "D2"
  ),
  
  "SVD 1024" = list(
    
    training = B5_small_train,
    
    f1 = "S1",
    
    f2 = "S2"
  ),
  
  "Directional 19000" = list(
    
    training = B5_large_train,
    
    f1 = "D1",
    
    f2 = "D2"
  ),
  
  "SVD 19000" = list(
    
    training = B5_large_train,
    
    f1 = "S1",
    
    f2 = "S2"
  )
)


for (method in names(configurations)) {
  
  cat("\nCLASSIFYING:", method, "\n")
  
  config <- configurations[[method]]
  
  start <- proc.time()[["elapsed"]]
  
  B5_models[[method]] <-
    
    B5_classify_separate(
      
      config$training,
      
      config$f1,
      
      config$f2
    )
  
  B5_models[[method]]$interaction <-
    
    PS_detector$prediction
  
  B5_times[method] <-
    
    proc.time()[["elapsed"]]-start
}


# Direct KNN with expanded training library

cat("\nCLASSIFYING: DIRECT KNN 19000\n")

start <- proc.time()[["elapsed"]]

direct_knn <- B5_fit_predict(
  
  B5_large_train$Direct,
  
  B5_large_train$pair,
  
  B5_val$Direct[B5_va_yes, , drop = FALSE],
  
  B5_val$metadata$interaction_pair[B5_va_yes],
  
  B5_test$Direct
)

B5_models[["Direct KNN 19000"]] <- list(
  
  pair = direct_knn$prediction,
  
  interaction = Direct_detector$prediction
)

B5_times["Direct KNN 19000"] <-
  
  proc.time()[["elapsed"]]-start


# Direct Max

start <- proc.time()[["elapsed"]]

B5_models[["Direct Max"]] <- list(
  
  pair = pair_names[
    
    max.col(
      B5_test$Direct,
      ties.method = "first"
    )
  ],
  
  interaction = Direct_detector$prediction
)

B5_times["Direct Max"] <-
  
  proc.time()[["elapsed"]]-start


# ============================================================
# 14. EVALUATE ALL METHODS
# ============================================================

B5_evaluate <- function(method, model) {
  
  pair <- model$pair
  
  interaction <- model$interaction
  
  parts <- strsplit(
    pair,
    "*",
    fixed = TRUE
  )
  
  pred_h <- vapply(
    parts,
    function(z) z[1],
    character(1)
  )
  
  pred_k <- vapply(
    parts,
    function(z) z[2],
    character(1)
  )
  
  pred_type <- ifelse(
    
    interaction == "Yes",
    
    pair,
    
    "None"
  )
  
  correct_pair <-
    
    pair == B5_actual$interaction_pair
  
  correct_type <-
    
    pred_type == B5_actual$interaction_pair
  
  main_correct <-
    
    B5_test$main1 == B5_actual$f &
    
    B5_test$main2 == B5_actual$g
  
  
  data.frame(
    
    method = method,
    
    interaction_detection = 100*mean(
      
      interaction == B5_actual$interaction
    ),
    
    interaction_X1 = 100*mean(
      
      pred_h[B5_te_yes] ==
        B5_actual$h[B5_te_yes]
    ),
    
    interaction_X2 = 100*mean(
      
      pred_k[B5_te_yes] ==
        B5_actual$k[B5_te_yes]
    ),
    
    pair_ungated = 100*mean(
      
      correct_pair[B5_te_yes]
    ),
    
    pair_gated = 100*mean(
      
      correct_type[B5_te_yes]
    ),
    
    type_including_None =
      100*mean(correct_type),
    
    complete_structure = 100*mean(
      
      main_correct & correct_type
    )
  )
}


B5_accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B5_models),
    
    function(method) {
      
      B5_evaluate(
        
        method,
        
        B5_models[[method]]
      )
    }
  )
)

rownames(B5_accuracy_table) <- NULL

cat("\n====================================\n")
cat("B5 MAIN ACCURACY RESULTS (%)\n")
cat("====================================\n\n")

print(
  
  B5_accuracy_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 15. TRAINING SIZE IMPROVEMENT
# ============================================================

B5_training_gain <- function(
    small,
    large
) {
  
  reference <- B5_models[[small]]$pair[B5_te_yes] ==
    
    B5_actual$interaction_pair[B5_te_yes]
  
  candidate <- B5_models[[large]]$pair[B5_te_yes] ==
    
    B5_actual$interaction_pair[B5_te_yes]
  
  wins <- sum(candidate & !reference)
  
  losses <- sum(!candidate & reference)
  
  p_value <- if (wins+losses == 0) {
    
    1
    
  } else {
    
    binom.test(
      
      wins,
      
      wins+losses,
      
      p = 0.5
    )$p.value
  }
  
  data.frame(
    
    method = large,
    
    old_accuracy = 100*mean(reference),
    
    new_accuracy = 100*mean(candidate),
    
    gain_pp = 100*(
      
      mean(candidate)-mean(reference)
    ),
    
    wins = wins,
    
    losses = losses,
    
    p_value = p_value
  )
}


B5_gain_table <- rbind(
  
  B5_training_gain(
    
    "Directional 1024",
    
    "Directional 19000"
  ),
  
  B5_training_gain(
    
    "SVD 1024",
    
    "SVD 19000"
  )
)

B5_gain_table$p_adjusted <- p.adjust(
  
  B5_gain_table$p_value,
  
  method = "holm"
)

cat("\nTRAINING SIZE IMPROVEMENT\n")

print(
  
  B5_gain_table,
  
  row.names = FALSE
)


# ============================================================
# 16. ACCURACY BY INTERACTION TYPE
# ============================================================

B5_type_table <- data.frame(
  
  interaction_pair = sort(unique(
    
    B5_actual$interaction_pair[B5_te_yes]
  ))
)


for (method in names(B5_models)) {
  
  correct <- B5_models[[method]]$pair ==
    
    B5_actual$interaction_pair
  
  B5_type_table[[method]] <- vapply(
    
    B5_type_table$interaction_pair,
    
    function(pair) {
      
      100*mean(
        
        correct[
          B5_actual$interaction_pair == pair
        ]
      )
    },
    
    numeric(1)
  )
}

cat("\nACCURACY BY INTERACTION TYPE (%)\n")

print(
  
  B5_type_table,
  
  row.names = FALSE
)


# ============================================================
# 17. INDIVIDUAL FUNCTION ACCURACY
#
# Determine which exact candidate functions remain
# difficult even after training expansion.
# ============================================================

B5_candidate_table <- templates

for (method in c(
  
  "Directional 1024",
  
  "Directional 19000",
  
  "SVD 1024",
  
  "SVD 19000"
)) {
  
  pairs <- strsplit(
    
    B5_models[[method]]$pair,
    
    "*",
    
    fixed = TRUE
  )
  
  pred_h <- vapply(
    
    pairs,
    function(z) z[1],
    character(1)
  )
  
  pred_k <- vapply(
    
    pairs,
    function(z) z[2],
    character(1)
  )
  
  
  B5_candidate_table[[paste0(method, "_X1")]] <-
    
    vapply(
      
      templates$id,
      
      function(id) {
        
        selected <- B5_te_yes &
          
          B5_actual$id_h == id
        
        if (!any(selected)) {
          return(NA_real_)
        }
        
        100*mean(
          
          pred_h[selected] ==
            B5_actual$h[selected]
        )
      },
      
      numeric(1)
    )
  
  
  B5_candidate_table[[paste0(method, "_X2")]] <-
    
    vapply(
      
      templates$id,
      
      function(id) {
        
        selected <- B5_te_yes &
          
          B5_actual$id_k == id
        
        if (!any(selected)) {
          return(NA_real_)
        }
        
        100*mean(
          
          pred_k[selected] ==
            B5_actual$k[selected]
        )
      },
      
      numeric(1)
    )
}

cat("\nACCURACY BY EXACT GENERATING FUNCTION\n")

print(
  
  B5_candidate_table,
  
  row.names = FALSE
)


# ============================================================
# 18. CLASSIFICATION TIMINGS
#
# Excludes shared feature extraction.
# ============================================================

B5_speed_table <- data.frame(
  
  method = names(B5_times),
  
  classification_seconds =
    as.numeric(B5_times)
)

cat("\nCLASSIFICATION COST\n")

print(
  
  B5_speed_table,
  
  row.names = FALSE
)


# ============================================================
# 19. FINAL SUMMARY
# ============================================================

cat("\n====================================\n")
cat("POWERSCAN B5 COMPLETED\n")
cat("====================================\n")

cat("\nOld positive training size:", old_N, "\n")

cat("Expanded positive training size:", target_N, "\n")

cat("Training expansion factor:", target_N/old_N, "\n")

cat("Observations per dataset:", n, "\n")

cat("Total positive training observations:",
    
    target_N*n, "\n")

cat("\nTotal execution time:\n")

print(Sys.time()-B5_start)



print(B5_accuracy_table, row.names = FALSE)

print(B5_gain_table, row.names = FALSE)

print(B5_type_table, row.names = FALSE)

print(B5_candidate_table, row.names = FALSE)

print(B5_speed_table, row.names = FALSE)