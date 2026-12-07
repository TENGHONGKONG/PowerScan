# ============================================================
# POWERSCAN B8
# LARGE-SAMPLE MULTI-TERM INTERACTION BENCHMARK
#
# Exact tensor-product interaction regressions
# Compare 1, 3, 5 and 7 neighbouring power terms
#
# Main effects independently estimated and fixed
# before scanning each interaction surface.
# ============================================================

library(RANN)
library(matrixStats)

B8_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2038

n <- 1000
noise <- 0.5

per_candidate <- 1000L

negative_per_candidate <- 100L

validation_positive <- 512L
test_positive <- 1024L

batch_size <- 64L

powers <- seq(-10, 10, by = 1)

term_counts <- c(1L, 3L, 5L, 7L)

extended_powers <- seq(-13, 13, by = 1)

parameter_step <- 0.1

k_values <- c(1, 3, 5, 7, 9, 15, 25)

q <- length(powers)

keys <- as.character(term_counts)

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

pair_names <- as.vector(
  outer(families, families, paste, sep = "*")
)


# ============================================================
# 2. EXACT GENERATING LIBRARY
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

m <- nrow(templates)

stopifnot(m == 19)

family_cols <- lapply(
  families,
  function(f) which(templates$family == f)
)

names(family_cols) <- families


evaluate_function <- function(x, id) {
  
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
# 3. BALANCED GENERATING PLANS
# ============================================================

balanced_ids <- function(repetitions) {
  
  sample(
    rep(seq_len(m), each = repetitions)
  )
}


add_labels <- function(plan) {
  
  plan$f <- templates$family[plan$id_f]
  plan$g <- templates$family[plan$id_g]
  
  plan$h <- "None"
  plan$k <- "None"
  
  yes <- plan$interaction == "Yes"
  
  plan$h[yes] <- templates$family[
    plan$id_h[yes]
  ]
  
  plan$k[yes] <- templates$family[
    plan$id_k[yes]
  ]
  
  plan$main_pair <- paste(
    plan$f, plan$g, sep = "*"
  )
  
  plan$interaction_pair <- ifelse(
    
    yes,
    
    paste(plan$h, plan$k, sep = "*"),
    
    "None"
  )
  
  plan
}


set.seed(seed)

positive_plan <- data.frame(
  
  id_f = balanced_ids(per_candidate),
  
  id_g = balanced_ids(per_candidate),
  
  id_h = balanced_ids(per_candidate),
  
  id_k = balanced_ids(per_candidate),
  
  interaction = "Yes"
)

negative_plan <- data.frame(
  
  id_f = balanced_ids(negative_per_candidate),
  
  id_g = balanced_ids(negative_per_candidate),
  
  id_h = 0L,
  
  id_k = 0L,
  
  interaction = "No"
)


# Exact candidate coverage

for (column in c("id_f", "id_g", "id_h", "id_k")) {
  
  stopifnot(
    
    all(
      tabulate(positive_plan[[column]], m) ==
        per_candidate
    )
  )
}


train_plan <- add_labels(
  rbind(positive_plan, negative_plan)
)

train_plan <- train_plan[
  sample.int(nrow(train_plan)),
]

rownames(train_plan) <- NULL


# ============================================================
# 4. MATCHED VALIDATION AND TEST PLANS
#
# Every tested exact generating parameter combination
# already exists in training.
#
# Equal test representation across 16 interaction pairs.
# Equal positive and negative dataset counts.
# ============================================================

make_eval_plan <- function(
    reference,
    positive_N,
    rng_seed
) {
  
  set.seed(rng_seed)
  
  stopifnot(positive_N %% 16 == 0)
  
  reps <- positive_N/16
  
  result <- list()
  
  counter <- 0
  
  for (pair in pair_names) {
    
    available_yes <- which(
      
      reference$interaction == "Yes" &
        
        reference$interaction_pair == pair
    )
    
    available_no <- which(
      
      reference$interaction == "No" &
        
        reference$main_pair == pair
    )
    
    stopifnot(
      length(available_yes) > 0,
      length(available_no) > 0
    )
    
    counter <- counter+1
    
    result[[counter]] <- reference[
      
      available_yes[
        sample.int(
          length(available_yes),
          reps,
          replace = TRUE
        )
      ],
      
    ]
    
    counter <- counter+1
    
    result[[counter]] <- reference[
      
      available_no[
        sample.int(
          length(available_no),
          reps,
          replace = TRUE
        )
      ],
      
    ]
  }
  
  output <- do.call(rbind, result)
  
  output <- output[
    sample.int(nrow(output)),
  ]
  
  rownames(output) <- NULL
  
  output
}


val_plan <- make_eval_plan(
  train_plan,
  validation_positive,
  seed+1
)

test_plan <- make_eval_plan(
  train_plan,
  test_positive,
  seed+2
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

cat("\nExact parameter coverage verified.\n")

cat("Positive training:", nrow(positive_plan), "\n")

cat("Negative training:", nrow(negative_plan), "\n")

cat("Validation:", nrow(val_plan), "\n")

cat("Testing:", nrow(test_plan), "\n")


# ============================================================
# 5. DATA GENERATION
# ============================================================

standardise <- function(x) {
  
  s <- sd(x)
  
  stopifnot(is.finite(s), s > 1e-12)
  
  (x-mean(x))/s
}


generate_x <- function(distribution) {
  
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
  
  0.5+5.5*u
}


generate_dataset <- function(s) {
  
  d1 <- sample(distributions, 1)
  
  d2 <- sample(distributions, 1)
  
  x1 <- generate_x(d1)
  
  x2 <- generate_x(d2)
  
  f <- standardise(
    evaluate_function(x1, s$id_f)
  )
  
  g <- standardise(
    evaluate_function(x2, s$id_g)
  )
  
  b1 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  b2 <- sample(c(-1, 1), 1) *
    runif(1, 0.7, 1.3)
  
  if (s$interaction == "Yes") {
    
    h <- standardise(
      evaluate_function(x1, s$id_h)
    )
    
    k <- standardise(
      evaluate_function(x2, s$id_k)
    )
    
    interaction_term <- standardise(h*k)
    
    b3 <- sample(c(-1, 1), 1) *
      runif(1, 0.7, 1.3)
    
  } else {
    
    interaction_term <- rep(0, n)
    
    b3 <- 0
  }
  
  mu <- standardise(
    
    b1*f+b2*g+b3*interaction_term
  )
  
  y <- mu+noise*sample(
    
    c(-1, 1),
    
    n,
    
    replace = TRUE
  )
  
  list(
    
    x1 = x1,
    
    x2 = x2,
    
    y = standardise(y),
    
    distribution_x1 = d1,
    
    distribution_x2 = d2
  )
}


# ============================================================
# 6. POWER TRANSFORMATIONS
# ============================================================

power_transform <- function(x, p) {
  
  if (p == 0) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}


normalise_columns <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  s <- sqrt(colMeans(M^2))
  
  stopifnot(all(s > 1e-12))
  
  sweep(M, 2, s, "/")
}


# ============================================================
# 7. NESTED LOCAL POWER BASES
#
# Order:
# p, p-1, p+1, p-2, p+2, p-3, p+3
#
# The first 1, 3, 5 or 7 orthogonal columns span
# the corresponding local power transformations.
# ============================================================

get_local_bases <- function(x) {
  
  Z <- vapply(
    
    extended_powers,
    
    function(p) power_transform(x, p),
    
    numeric(length(x))
  )
  
  Z <- normalise_columns(Z)
  
  offsets <- c(
    0, -1, 1, -2, 2, -3, 3
  )
  
  lapply(
    
    powers,
    
    function(p) {
      
      indices <- match(
        p+offsets,
        extended_powers
      )
      
      B <- Z[, indices, drop = FALSE]
      
      decomposition <- qr(
        B,
        tol = 1e-12
      )
      
      stopifnot(
        
        decomposition$rank == 7,
        
        identical(
          decomposition$pivot,
          seq_len(7)
        )
      )
      
      qr.Q(decomposition)*sqrt(nrow(B))
    }
  )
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
  
  decomposition <- qr(
    X,
    tol = 1e-10
  )
  
  stopifnot(
    decomposition$rank == ncol(X)
  )
  
  qr.Q(decomposition)
}


residualise <- function(X, Q) {
  
  X-Q %*% crossprod(Q, X)
}


# ============================================================
# 8. MAIN-EFFECT MULTI-TERM FINGERPRINT
#
# Q defines the conditioning baseline.
# ============================================================

main_profile <- function(
    bases,
    y,
    Q,
    terms
) {
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
  SST <- sum(y^2)
  
  vapply(
    
    bases,
    
    function(B) {
      
      Z <- residualise(
        
        B[, seq_len(terms), drop = FALSE],
        
        Q
      )
      
      decomposition <- qr(
        Z,
        tol = 1e-10
      )
      
      if (decomposition$rank == 0) {
        return(0)
      }
      
      U <- qr.Q(decomposition)[
        
        ,
        
        seq_len(decomposition$rank),
        
        drop = FALSE
      ]
      
      value <- sum(
        crossprod(U, yr)^2
      )/SST
      
      min(max(value, 0), 1)
    },
    
    numeric(1)
  )
}


# ============================================================
# 9. ALL MAIN PROFILES WITH SHARED NESTED QR
#
# More efficient when all term counts use the same Q.
# ============================================================

all_main_profiles <- function(bases, y, Q) {
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
  SST <- sum(y^2)
  
  output <- matrix(
    0,
    nrow = length(term_counts),
    ncol = q
  )
  
  for (j in seq_len(q)) {
    
    Z <- residualise(
      bases[[j]], Q
    )
    
    decomposition <- qr(
      Z,
      tol = 1e-10
    )
    
    if (
      
      decomposition$rank == 7 &&
      
      identical(
        decomposition$pivot,
        seq_len(7)
      )
      
    ) {
      
      U <- qr.Q(decomposition)
      
      explained <- cumsum(
        
        as.numeric(
          crossprod(U, yr)
        )^2
      )
      
      output[, j] <-
        
        explained[term_counts]/SST
      
    } else {
      
      # Stable fallback for unusual datasets
      
      for (t in seq_along(term_counts)) {
        
        Zt <- Z[
          
          ,
          
          seq_len(term_counts[t]),
          
          drop = FALSE
        ]
        
        fit <- qr(
          Zt,
          tol = 1e-10
        )
        
        U <- qr.Q(fit)[
          
          ,
          
          seq_len(fit$rank),
          
          drop = FALSE
        ]
        
        output[t, j] <-
          
          sum(crossprod(U, yr)^2)/SST
      }
    }
  }
  
  pmin(pmax(output, 0), 1)
}


# ============================================================
# 10. MAIN-EFFECT PARAMETER EXHAUSTION
#
# Search within the family identified by PowerScan.
# ============================================================

fit_main_effect <- function(
    x, y, Q, family
) {
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
  
  # Sinusoidal frequency search
  # Phase estimated analytically.
  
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
    
    bs <- bc <- numeric(length(frequencies))
    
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
    
    phase <- atan2(
      bc[j], bs[j]
    )
    
    term <- sin(
      frequencies[j]*x+phase
    )
    
    return(list(
      
      family = family,
      
      parameter = frequencies[j],
      
      phase = phase,
      
      term = standardise(term)
    ))
  }
  
  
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
    
  } else {
    
    parameters <- seq(
      0, 3,
      by = parameter_step
    )
    
    Z <- log(
      outer(x, parameters, "+")
    )
  }
  
  Z <- normalise_columns(Z)
  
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
# 11. EXACT KNN WITH VALIDATION TUNING
#
# Handles K=1 correctly.
# ============================================================

knn_vote <- function(indices, labels, ks) {
  
  indices <- as.matrix(indices)
  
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


fit_knn <- function(A, labels, V, val_labels) {
  
  centre <- colMeans(A)
  
  spread <- apply(A, 2, sd)
  
  spread[spread < 1e-12] <- 1
  
  scale_X <- function(X) {
    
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
      scale_X(A)
    } else {
      A
    }
    
    Xv <- if (scaled) {
      scale_X(V)
    } else {
      V
    }
    
    nn <- RANN::nn2(
      
      X,
      
      Xv,
      
      k = max(ks),
      
      eps = 0
    )
    
    predictions <- knn_vote(
      nn$nn.idx,
      labels,
      ks
    )
    
    acc <- colMeans(
      predictions == val_labels
    )
    
    j <- which.max(acc)
    
    if (acc[j] > best_accuracy) {
      
      best_accuracy <- acc[j]
      
      best_k <- ks[j]
      
      best_scaled <- scaled
    }
  }
  
  list(
    
    X = if (best_scaled) {
      scale_X(A)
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
  
  nn <- RANN::nn2(
    
    model$X,
    
    X,
    
    k = model$k,
    
    eps = 0
  )
  
  prediction <- as.character(
    
    knn_vote(
      
      nn$nn.idx,
      
      model$labels,
      
      model$k
    )
  )
  
  stopifnot(
    length(prediction) == nrow(X)
  )
  
  prediction
}


empty_profiles <- function(N) {
  
  setNames(
    
    lapply(
      
      term_counts,
      
      function(k) matrix(0, N, q)
    ),
    
    keys
  )
}


# ============================================================
# 12. MAIN X1 CALIBRATION BANK
#
# Raw observations separate from structural training.
# ============================================================

generate_main1_bank <- function(
    plan, rng_seed, name
) {
  
  set.seed(rng_seed)
  
  N <- nrow(plan)
  
  output <- empty_profiles(N)
  
  Q0 <- intercept_basis(n)
  
  start <- proc.time()[["elapsed"]]
  
  for (i in seq_len(N)) {
    
    d <- generate_dataset(plan[i, ])
    
    B <- get_local_bases(d$x1)
    
    P <- all_main_profiles(
      B, d$y, Q0
    )
    
    for (t in seq_along(keys)) {
      
      output[[keys[t]]][i, ] <- P[t, ]
    }
    
    if (i %% 1000 == 0 || i == N) {
      
      cat(
        
        name,
        
        i, "/", N,
        
        "| Seconds:",
        
        round(
          proc.time()[["elapsed"]]-start,
          1
        ),
        
        "\n"
      )
    }
  }
  
  output
}


calibration_start <- proc.time()[["elapsed"]]

cat("\nCALIBRATING MAIN X1 CLASSIFIERS\n")

M1_train <- generate_main1_bank(
  
  train_plan,
  
  seed+101,
  
  "Main X1 training"
)

M1_val <- generate_main1_bank(
  
  val_plan,
  
  seed+102,
  
  "Main X1 validation"
)

main_models1 <- list()

for (key in keys) {
  
  main_models1[[key]] <- fit_knn(
    
    M1_train[[key]],
    
    train_plan$f,
    
    M1_val[[key]],
    
    val_plan$f
  )
}

rm(M1_train, M1_val)

invisible(gc())


# ============================================================
# 13. PREPARE RAW BATCH AND LOCAL BASES
# ============================================================

prepare_batch <- function(plan) {
  
  lapply(
    
    seq_len(nrow(plan)),
    
    function(i) {
      
      d <- generate_dataset(plan[i, ])
      
      d$A <- get_local_bases(d$x1)
      
      d$B <- get_local_bases(d$x2)
      
      d
    }
  )
}


# ============================================================
# 14. PREDICT AND FIT MAIN X1
#
# Each term configuration receives its own classifier.
# ============================================================

first_main_batch <- function(raw) {
  
  N <- length(raw)
  
  Q0 <- intercept_basis(n)
  
  features <- empty_profiles(N)
  
  for (i in seq_len(N)) {
    
    d <- raw[[i]]
    
    P <- all_main_profiles(
      d$A, d$y, Q0
    )
    
    for (t in seq_along(keys)) {
      
      features[[keys[t]]][i, ] <- P[t, ]
    }
  }
  
  result <- list()
  
  for (key in keys) {
    
    predicted <- predict_knn(
      
      main_models1[[key]],
      
      features[[key]]
    )
    
    result[[key]] <- lapply(
      
      seq_len(N),
      
      function(i) {
        
        d <- raw[[i]]
        
        fit <- fit_main_effect(
          
          d$x1,
          
          d$y,
          
          Q0,
          
          predicted[i]
        )
        
        Q1 <- get_basis(
          rep(1, n),
          fit$term
        )
        
        P2 <- main_profile(
          
          d$B,
          
          d$y,
          
          Q1,
          
          as.integer(key)
        )
        
        list(
          
          fit1 = fit,
          
          Q1 = Q1,
          
          profile2 = P2
        )
      }
    )
  }
  
  result
}


# ============================================================
# 15. CONDITIONAL MAIN X2 CALIBRATION
#
# Independent raw observations from X1 calibration.
# ============================================================

generate_main2_bank <- function(
    plan, rng_seed, name
) {
  
  set.seed(rng_seed)
  
  N <- nrow(plan)
  
  output <- empty_profiles(N)
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  start <- proc.time()[["elapsed"]]
  
  for (b in seq_along(batches)) {
    
    ids <- batches[[b]]
    
    raw <- prepare_batch(
      plan[ids, , drop = FALSE]
    )
    
    first <- first_main_batch(raw)
    
    for (key in keys) {
      
      output[[key]][ids, ] <- t(
        
        vapply(
          
          first[[key]],
          
          function(s) s$profile2,
          
          numeric(q)
        )
      )
    }
    
    rm(raw, first)
    
    if (
      b %% 10 == 0 ||
      b == length(batches)
    ) {
      
      cat(
        
        name,
        
        max(ids), "/", N,
        
        "| Seconds:",
        
        round(
          proc.time()[["elapsed"]]-start,
          1
        ),
        
        "\n"
      )
    }
  }
  
  output
}


cat("\nCALIBRATING MAIN X2 CLASSIFIERS\n")

M2_train <- generate_main2_bank(
  
  train_plan,
  
  seed+103,
  
  "Main X2 training"
)

M2_val <- generate_main2_bank(
  
  val_plan,
  
  seed+104,
  
  "Main X2 validation"
)

main_models2 <- list()

for (key in keys) {
  
  main_models2[[key]] <- fit_knn(
    
    M2_train[[key]],
    
    train_plan$g,
    
    M2_val[[key]],
    
    val_plan$g
  )
}

rm(M2_train, M2_val)

invisible(gc())

calibration_seconds <-
  
  proc.time()[["elapsed"]]-
  calibration_start


# ============================================================
# 16. FIX BOTH MAIN EFFECTS
#
# Each term configuration gets its own baseline.
# Baseline transformations never change during scanning.
# ============================================================

fit_baseline_batch <- function(raw) {
  
  N <- length(raw)
  
  first <- first_main_batch(raw)
  
  result <- list()
  
  for (key in keys) {
    
    P2 <- t(
      
      vapply(
        
        first[[key]],
        
        function(s) s$profile2,
        
        numeric(q)
      )
    )
    
    pred2 <- predict_knn(
      
      main_models2[[key]],
      
      P2
    )
    
    result[[key]] <- lapply(
      
      seq_len(N),
      
      function(i) {
        
        d <- raw[[i]]
        
        s <- first[[key]][[i]]
        
        fit2 <- fit_main_effect(
          
          d$x2,
          
          d$y,
          
          s$Q1,
          
          pred2[i]
        )
        
        Q <- get_basis(
          
          rep(1, n),
          
          s$fit1$term,
          
          fit2$term
        )
        
        e <- as.numeric(
          residualise(d$y, Q)
        )
        
        list(
          
          Q = Q,
          
          e = e,
          
          fit1 = s$fit1,
          
          fit2 = fit2,
          
          SST = sum(d$y^2),
          
          baseline_R2 =
            
            1-sum(e^2)/sum(d$y^2)
        )
      }
    )
  }
  
  result
}


# ============================================================
# 17. NESTED TENSOR-PRODUCT COLUMN ORDER
#
# First 1 column  = 1*1
# First 9 columns = 3*3
# First 25 columns = 5*5
# First 49 columns = 7*7
# ============================================================

tensor_indices <- expand.grid(
  
  a = seq_len(7),
  
  b = seq_len(7)
)

tensor_indices <- tensor_indices[
  
  order(
    
    pmax(
      tensor_indices$a,
      tensor_indices$b
    ),
    
    tensor_indices$a,
    
    tensor_indices$b
  ),
  
]

rownames(tensor_indices) <- NULL

for (terms in term_counts) {
  
  stopifnot(
    
    max(
      tensor_indices$a[
        seq_len(terms^2)
      ]
    ) == terms,
    
    max(
      tensor_indices$b[
        seq_len(terms^2)
      ]
    ) == terms
  )
}


# ============================================================
# 18. EXACT CONDITIONAL R2 FROM CROSS-PRODUCTS
#
# W: interaction design matrix
# G: crossprod(W)
#
# Remove fixed baseline using FWL.
# Cholesky solves the smaller regression system.
#
# QR fallback handles ill-conditioned systems.
# ============================================================

conditional_R2 <- function(W, G, baseline) {
  
  Wr <- residualise(W, baseline$Q)
  
  e <- baseline$e
  
  fit <- lm.fit(
    Wr,
    e,
    tol = 1e-10
  )
  
  explained <- sum(e^2) -
    sum(fit$residuals^2)
  
  min(
    max(explained / baseline$SST, 0),
    sum(e^2) / baseline$SST
  )
}


# ============================================================
# 19. FULL MULTI-TERM INTERACTION SCAN
#
# Exact 441 grid cells.
#
# For each cell, construct the 49-column design once.
# Reuse its Gram matrix for all smaller term counts.
#
# Each term count has its OWN fixed main-effect baseline.
# ============================================================

scan_all_terms <- function(
    A, B, baselines,
    verify = FALSE
) {
  
  surfaces <- setNames(
    
    lapply(
      
      keys,
      
      function(key) matrix(0, q, q)
    ),
    
    keys
  )
  
  for (i in seq_len(q)) {
    
    # Local X1 basis, repeated in nested tensor order
    
    AA <- A[[i]][
      
      ,
      
      tensor_indices$a,
      
      drop = FALSE
    ]
    
    for (j in seq_len(q)) {
      
      BB <- B[[j]][
        
        ,
        
        tensor_indices$b,
        
        drop = FALSE
      ]
      
      # All 49 products
      
      W <- AA*BB
      
      # Compute largest Gram matrix once
      
      G <- matrix(0, 49, 49)
      
      
      for (key in keys) {
        
        columns <- seq_len(
          as.integer(key)^2
        )
        
        value <- conditional_R2(
          
          W[, columns, drop = FALSE],
          
          G[columns, columns, drop = FALSE],
          
          baselines[[key]]
        )
        
        surfaces[[key]][i, j] <- value
        
        
        # Numerical verification against ordinary OLS
        
        if (
          
          verify &&
          
          i == 11 &&
          
          j == 11
          
        ) {
          
          base <- baselines[[key]]
          
          fit <- lm.fit(
            
            cbind(
              
              base$Q,
              
              W[, columns, drop = FALSE]
            ),
            
            base$e,
            
            tol = 1e-10
          )
          
          reference <-
            
            (
              
              sum(base$e^2)-
                
                sum(fit$residuals^2)
              
            )/base$SST
          
          stopifnot(
            
            abs(reference-value) < 1e-6
          )
        }
      }
    }
  }
  
  surfaces
}


# ============================================================
# 20. DIRECT EXHAUSTIVE INTERACTION SCAN
#
# 19*19 exact generating candidate functions.
# Against the one-term main-effect baseline.
# ============================================================

get_direct_matrix <- function(x) {
  
  normalise_columns(
    
    vapply(
      
      templates$id,
      
      function(id) evaluate_function(x, id),
      
      numeric(length(x))
    )
  )
}


direct_scan <- function(A, B, baseline) {
  
  e <- baseline$e
  
  Q <- baseline$Q
  
  numerator <- crossprod(
    A, B*e
  )
  
  denominator <- crossprod(
    A^2, B^2
  )
  
  for (j in seq_len(ncol(Q))) {
    
    projection <- crossprod(
      
      A,
      
      B*Q[, j]
    )
    
    denominator <-
      
      denominator-projection^2
  }
  
  result <- matrix(0, m, m)
  
  valid <- denominator > 1e-10
  
  result[valid] <-
    
    numerator[valid]^2/
    
    denominator[valid]/
    
    baseline$SST
  
  pmin(
    
    pmax(result, 0),
    
    sum(e^2)/baseline$SST
  )
}


direct_family_scores <- function(P) {
  
  output <- matrix(0, 4, 4)
  
  for (i in seq_len(4)) {
    
    for (j in seq_len(4)) {
      
      output[i, j] <- max(
        
        P[
          
          family_cols[[i]],
          
          family_cols[[j]],
          
          drop = FALSE
        ]
      )
    }
  }
  
  as.vector(output)
}


# ============================================================
# 21. DIRECTIONAL INTERACTION FINGERPRINTS
#
# Store original 441 values.
# Use separately normalised maximum profiles for KNN.
# ============================================================

normalise_vector <- function(x) {
  
  maximum <- max(x)
  
  if (maximum <= 1e-12) {
    return(rep(0, length(x)))
  }
  
  x/maximum
}


directional_profiles <- function(P) {
  
  list(
    
    D1 = normalise_vector(
      matrixStats::rowMaxs(P)
    ),
    
    D2 = normalise_vector(
      matrixStats::colMaxs(P)
    ),
    
    magnitude = max(P)
  )
}


# ============================================================
# 22. GENERATE COMPLETE STRUCTURAL FEATURE POOL
#
# Batch processing limits memory usage.
# All four term counts use identical raw observations.
# ============================================================

generate_structural_pool <- function(
    plan, rng_seed, name
) {
  
  set.seed(rng_seed)
  
  N <- nrow(plan)
  
  output <- setNames(
    
    lapply(
      
      keys,
      
      function(key) {
        
        list(
          
          R2 = matrix(0, N, q^2),
          
          D1 = matrix(0, N, q),
          
          D2 = matrix(0, N, q),
          
          magnitude = numeric(N),
          
          pred_f = character(N),
          
          pred_g = character(N),
          
          baseline_R2 = numeric(N)
        )
      }
    ),
    
    keys
  )
  
  Direct_R2 <- matrix(0, N, m^2)
  
  Direct <- matrix(0, N, 16)
  
  timings <- c(
    
    Preparation = 0,
    
    MainEffects = 0,
    
    SharedTensorScan = 0,
    
    DirectScan = 0
  )
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  start_pool <- proc.time()[["elapsed"]]
  
  
  for (b in seq_along(batches)) {
    
    ids <- batches[[b]]
    
    
    # Generate observations and local bases
    
    start <- proc.time()[["elapsed"]]
    
    raw <- prepare_batch(
      plan[ids, , drop = FALSE]
    )
    
    timings["Preparation"] <-
      
      timings["Preparation"]+
      
      proc.time()[["elapsed"]]-start
    
    
    # Estimate four fixed main-effect baselines
    
    start <- proc.time()[["elapsed"]]
    
    baselines <- fit_baseline_batch(raw)
    
    timings["MainEffects"] <-
      
      timings["MainEffects"]+
      
      proc.time()[["elapsed"]]-start
    
    
    for (j in seq_along(ids)) {
      
      i <- ids[j]
      
      d <- raw[[j]]
      
      base <- lapply(
        
        baselines,
        
        function(s) s[[j]]
      )
      
      
      # ------------------------------------------------------
      # FULL TENSOR SCAN
      # ------------------------------------------------------
      
      start <- proc.time()[["elapsed"]]
      
      surfaces <- scan_all_terms(
        
        d$A,
        
        d$B,
        
        base,
        
        verify = i == 1
      )
      
      for (key in keys) {
        
        P <- surfaces[[key]]
        
        profile <- directional_profiles(P)
        
        # Retain EVERY original R2 value
        
        output[[key]]$R2[i, ] <-
          as.vector(P)
        
        output[[key]]$D1[i, ] <-
          profile$D1
        
        output[[key]]$D2[i, ] <-
          profile$D2
        
        output[[key]]$magnitude[i] <-
          profile$magnitude
        
        output[[key]]$pred_f[i] <-
          base[[key]]$fit1$family
        
        output[[key]]$pred_g[i] <-
          base[[key]]$fit2$family
        
        output[[key]]$baseline_R2[i] <-
          base[[key]]$baseline_R2
      }
      
      timings["SharedTensorScan"] <-
        
        timings["SharedTensorScan"]+
        
        proc.time()[["elapsed"]]-start
      
      
      # ------------------------------------------------------
      # DIRECT EXHAUSTION
      # ------------------------------------------------------
      
      start <- proc.time()[["elapsed"]]
      
      DA <- get_direct_matrix(d$x1)
      
      DB <- get_direct_matrix(d$x2)
      
      DP <- direct_scan(
        
        DA,
        
        DB,
        
        base[["1"]]
      )
      
      Direct_R2[i, ] <- as.vector(DP)
      
      Direct[i, ] <- direct_family_scores(DP)
      
      timings["DirectScan"] <-
        
        timings["DirectScan"]+
        
        proc.time()[["elapsed"]]-start
    }
    
    rm(raw, baselines)
    
    cat(
      
      name,
      
      "|", max(ids), "/", N,
      
      "| Seconds:",
      
      round(
        proc.time()[["elapsed"]]-start_pool,
        1
      ),
      
      "\n"
    )
  }
  
  
  for (key in keys) {
    
    stopifnot(
      
      all(is.finite(output[[key]]$R2)),
      
      all(is.finite(output[[key]]$D1)),
      
      all(is.finite(output[[key]]$D2))
    )
  }
  
  list(
    
    PS = output,
    
    Direct = Direct,
    
    Direct_R2 = Direct_R2,
    
    metadata = plan,
    
    timings = timings
  )
}


# ============================================================
# 23. RUN STRUCTURAL SIMULATION
# ============================================================

cat("\n========================================\n")

cat("GENERATING STRUCTURAL TRAINING DATA\n")

cat("========================================\n")

B8_train <- generate_structural_pool(
  
  train_plan,
  
  seed+201,
  
  "Training"
)


cat("\nGENERATING STRUCTURAL VALIDATION DATA\n")

B8_val <- generate_structural_pool(
  
  val_plan,
  
  seed+202,
  
  "Validation"
)


cat("\nGENERATING STRUCTURAL TEST DATA\n")

B8_test <- generate_structural_pool(
  
  test_plan,
  
  seed+203,
  
  "Testing"
)


# ============================================================
# 24. VALIDATION-CALIBRATED INTERACTION DETECTOR
# ============================================================

train_yes <- B8_train$metadata$interaction == "Yes"

val_yes <- B8_val$metadata$interaction == "Yes"

test_yes <- B8_test$metadata$interaction == "Yes"

test_no <- !test_yes


fit_detector <- function(val_score, test_score) {
  
  values <- sort(unique(val_score))
  
  thresholds <- c(
    
    -Inf,
    
    values,
    
    Inf
  )
  
  accuracy <- vapply(
    
    thresholds,
    
    function(t) {
      
      mean(
        (val_score > t) == val_yes
      )
    },
    
    numeric(1)
  )
  
  best <- which.max(accuracy)
  
  threshold <- thresholds[best]
  
  list(
    
    threshold = threshold,
    
    validation_accuracy =
      100*accuracy[best],
    
    prediction = ifelse(
      
      test_score > threshold,
      
      "Yes",
      
      "No"
    )
  )
}


# ============================================================
# 25. SEPARATE INTERACTION FACTOR CLASSIFIERS
#
# Train on genuine interactions only.
# ============================================================

classify_factors <- function(A, V, T) {
  
  model_h <- fit_knn(
    
    A$D1[train_yes, , drop = FALSE],
    
    B8_train$metadata$h[train_yes],
    
    V$D1[val_yes, , drop = FALSE],
    
    B8_val$metadata$h[val_yes]
  )
  
  model_k <- fit_knn(
    
    A$D2[train_yes, , drop = FALSE],
    
    B8_train$metadata$k[train_yes],
    
    V$D2[val_yes, , drop = FALSE],
    
    B8_val$metadata$k[val_yes]
  )
  
  pred_h <- predict_knn(
    model_h, T$D1
  )
  
  pred_k <- predict_knn(
    model_k, T$D2
  )
  
  list(
    
    pred_h = pred_h,
    
    pred_k = pred_k,
    
    pair = paste(
      pred_h, pred_k, sep = "*"
    ),
    
    k1 = model_h$k,
    
    k2 = model_k$k,
    
    scaled1 = model_h$scaled,
    
    scaled2 = model_k$scaled
  )
}


# ============================================================
# 26. FOUR POWERSCAN COMPETITORS
# ============================================================

B8_models <- list()

classification_times <- numeric()

for (key in keys) {
  
  name <- paste0(
    "PowerScan ", key, "-term"
  )
  
  cat("\nCLASSIFYING:", name, "\n")
  
  start <- proc.time()[["elapsed"]]
  
  A <- B8_train$PS[[key]]
  
  V <- B8_val$PS[[key]]
  
  T <- B8_test$PS[[key]]
  
  detector <- fit_detector(
    
    V$magnitude,
    
    T$magnitude
  )
  
  classifier <- classify_factors(A, V, T)
  
  B8_models[[name]] <- list(
    
    pred_f = T$pred_f,
    
    pred_g = T$pred_g,
    
    interaction = detector$prediction,
    
    pred_h = classifier$pred_h,
    
    pred_k = classifier$pred_k,
    
    pair = classifier$pair,
    
    threshold = detector$threshold
  )
  
  classification_times[name] <-
    
    proc.time()[["elapsed"]]-start
}


# ============================================================
# 27. MULTI-RESOLUTION COMPETITOR
#
# Concatenate all four directional profiles.
# 84 features for each interaction-factor classifier.
#
# Uses the one-term main-effect predictions.
# Detection uses validation-selected term count.
# ============================================================

combine_profiles <- function(pool) {
  
  list(
    
    D1 = do.call(
      
      cbind,
      
      lapply(
        pool$PS,
        function(s) s$D1
      )
    ),
    
    D2 = do.call(
      
      cbind,
      
      lapply(
        pool$PS,
        function(s) s$D2
      )
    )
  )
}


cat("\nCLASSIFYING: MULTI-RESOLUTION\n")

start <- proc.time()[["elapsed"]]

combined <- classify_factors(
  
  combine_profiles(B8_train),
  
  combine_profiles(B8_val),
  
  combine_profiles(B8_test)
)


detectors <- lapply(
  
  keys,
  
  function(key) {
    
    fit_detector(
      
      B8_val$PS[[key]]$magnitude,
      
      B8_test$PS[[key]]$magnitude
    )
  }
)

detector_accuracies <- vapply(
  
  detectors,
  
  function(s) s$validation_accuracy,
  
  numeric(1)
)

best_detector <- which.max(
  detector_accuracies
)

B8_models[["Multi-resolution"]] <- list(
  
  pred_f = B8_test$PS[["1"]]$pred_f,
  
  pred_g = B8_test$PS[["1"]]$pred_g,
  
  interaction =
    detectors[[best_detector]]$prediction,
  
  pred_h = combined$pred_h,
  
  pred_k = combined$pred_k,
  
  pair = combined$pair,
  
  threshold =
    detectors[[best_detector]]$threshold
)

classification_times["Multi-resolution"] <-
  
  proc.time()[["elapsed"]]-start

cat(
  
  "Multi-resolution detector term count:",
  
  keys[best_detector],
  
  "\n"
)


# ============================================================
# 28. DIRECT MAX AND DIRECT KNN
#
# Both use the exact same 19 candidate functions.
# Both share the one-term main-effect baseline.
# ============================================================

direct_detector <- fit_detector(
  
  matrixStats::rowMaxs(B8_val$Direct),
  
  matrixStats::rowMaxs(B8_test$Direct)
)


pair_components <- function(pair) {
  
  parts <- strsplit(
    pair,
    "*",
    fixed = TRUE
  )
  
  list(
    
    h = vapply(
      parts,
      function(s) s[1],
      character(1)
    ),
    
    k = vapply(
      parts,
      function(s) s[2],
      character(1)
    )
  )
}


make_direct_result <- function(pair) {
  
  parts <- pair_components(pair)
  
  list(
    
    pred_f = B8_test$PS[["1"]]$pred_f,
    
    pred_g = B8_test$PS[["1"]]$pred_g,
    
    interaction =
      direct_detector$prediction,
    
    pred_h = parts$h,
    
    pred_k = parts$k,
    
    pair = pair,
    
    threshold =
      direct_detector$threshold
  )
}


start <- proc.time()[["elapsed"]]

direct_max_pair <- pair_names[
  
  max.col(
    B8_test$Direct,
    ties.method = "first"
  )
]

B8_models[["Direct Max"]] <-
  
  make_direct_result(direct_max_pair)

classification_times["Direct Max"] <-
  
  proc.time()[["elapsed"]]-start


start <- proc.time()[["elapsed"]]

direct_knn <- fit_knn(
  
  B8_train$Direct[train_yes, , drop = FALSE],
  
  B8_train$metadata$interaction_pair[train_yes],
  
  B8_val$Direct[val_yes, , drop = FALSE],
  
  B8_val$metadata$interaction_pair[val_yes]
)

direct_knn_pair <- predict_knn(
  
  direct_knn,
  
  B8_test$Direct
)

B8_models[["Direct KNN"]] <-
  
  make_direct_result(direct_knn_pair)

classification_times["Direct KNN"] <-
  
  proc.time()[["elapsed"]]-start


# ============================================================
# 29. MAIN ACCURACY TABLE
# ============================================================

actual <- B8_test$metadata

accuracy <- function(a, b) {
  100*mean(a == b)
}


evaluate_model <- function(name, model) {
  
  pred_type <- ifelse(
    
    model$interaction == "Yes",
    
    model$pair,
    
    "None"
  )
  
  correct_f <- model$pred_f == actual$f
  
  correct_g <- model$pred_g == actual$g
  
  correct_I <-
    
    model$interaction == actual$interaction
  
  correct_pair <-
    
    model$pair == actual$interaction_pair
  
  correct_type <-
    
    pred_type == actual$interaction_pair
  
  data.frame(
    
    method = name,
    
    X1_accuracy =
      100*mean(correct_f),
    
    X2_accuracy =
      100*mean(correct_g),
    
    both_main =
      100*mean(correct_f & correct_g),
    
    interaction_accuracy =
      100*mean(correct_I),
    
    interaction_X1_accuracy =
      
      accuracy(
        
        model$pred_h[test_yes],
        
        actual$h[test_yes]
      ),
    
    interaction_X2_accuracy =
      
      accuracy(
        
        model$pred_k[test_yes],
        
        actual$k[test_yes]
      ),
    
    interaction_pair_ungated =
      
      100*mean(
        correct_pair[test_yes]
      ),
    
    interaction_pair_gated =
      
      100*mean(
        correct_type[test_yes]
      ),
    
    interaction_type_including_None =
      
      100*mean(correct_type),
    
    complete_structure =
      
      100*mean(
        
        correct_f &
          
          correct_g &
          
          correct_type
      ),
    
    sensitivity =
      
      100*mean(
        
        model$interaction[test_yes] ==
          "Yes"
      ),
    
    specificity =
      
      100*mean(
        
        model$interaction[test_no] ==
          "No"
      )
  )
}


B8_accuracy_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(B8_models),
    
    function(name) {
      
      evaluate_model(
        name,
        B8_models[[name]]
      )
    }
  )
)

rownames(B8_accuracy_table) <- NULL


cat("\n========================================\n")

cat("B8 MAIN ACCURACY RESULTS (%)\n")

cat("========================================\n\n")

print(
  
  B8_accuracy_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 30. COMPACT ACCURACY TABLE
# ============================================================

B8_compact_table <- B8_accuracy_table[, c(
  
  "method",
  
  "X1_accuracy",
  
  "X2_accuracy",
  
  "interaction_accuracy",
  
  "interaction_X1_accuracy",
  
  "interaction_X2_accuracy",
  
  "interaction_pair_ungated",
  
  "complete_structure"
)]

cat("\nCOMPACT ACCURACY TABLE\n\n")

print(
  
  B8_compact_table,
  
  row.names = FALSE,
  
  digits = 5
)


# ============================================================
# 31. ACCURACY BY INTERACTION TYPE
# ============================================================

B8_type_table <- data.frame(
  
  interaction_pair = sort(unique(
    
    actual$interaction_pair[test_yes]
  ))
)


for (name in names(B8_models)) {
  
  correct <- B8_models[[name]]$pair ==
    
    actual$interaction_pair
  
  B8_type_table[[name]] <- vapply(
    
    B8_type_table$interaction_pair,
    
    function(pair) {
      
      selected <-
        
        actual$interaction_pair == pair
      
      100*mean(correct[selected])
    },
    
    numeric(1)
  )
}

cat("\nACCURACY BY INTERACTION PAIR\n\n")

print(
  
  B8_type_table,
  
  row.names = FALSE
)


# ============================================================
# 32. FUNCTION-SPECIFIC INTERACTION ACCURACY
# ============================================================

B8_candidate_table <- templates

for (name in names(B8_models)) {
  
  model <- B8_models[[name]]
  
  B8_candidate_table[[paste0(name, "_X1")]] <-
    
    vapply(
      
      templates$id,
      
      function(id) {
        
        selected <- test_yes &
          
          actual$id_h == id
        
        if (!any(selected)) {
          return(NA_real_)
        }
        
        accuracy(
          
          model$pred_h[selected],
          
          actual$h[selected]
        )
      },
      
      numeric(1)
    )
  
  
  B8_candidate_table[[paste0(name, "_X2")]] <-
    
    vapply(
      
      templates$id,
      
      function(id) {
        
        selected <- test_yes &
          
          actual$id_k == id
        
        if (!any(selected)) {
          return(NA_real_)
        }
        
        accuracy(
          
          model$pred_k[selected],
          
          actual$k[selected]
        )
      },
      
      numeric(1)
    )
}


# ============================================================
# 33. PAIRED TESTS AGAINST SINGLE-TERM POWERSCAN
# ============================================================

reference <- B8_models[["PowerScan 1-term"]]

B8_paired_results <- list()

counter <- 0

for (name in names(B8_models)) {
  
  if (name == "PowerScan 1-term") next
  
  candidate <- B8_models[[name]]
  
  comparisons <- list(
    
    X1 = list(
      
      A = candidate$pred_f == actual$f,
      
      B = reference$pred_f == actual$f
    ),
    
    X2 = list(
      
      A = candidate$pred_g == actual$g,
      
      B = reference$pred_g == actual$g
    ),
    
    Detection = list(
      
      A = candidate$interaction ==
        actual$interaction,
      
      B = reference$interaction ==
        actual$interaction
    ),
    
    Interaction_X1 = list(
      
      A = candidate$pred_h[test_yes] ==
        actual$h[test_yes],
      
      B = reference$pred_h[test_yes] ==
        actual$h[test_yes]
    ),
    
    Interaction_X2 = list(
      
      A = candidate$pred_k[test_yes] ==
        actual$k[test_yes],
      
      B = reference$pred_k[test_yes] ==
        actual$k[test_yes]
    ),
    
    Interaction_pair = list(
      
      A = candidate$pair[test_yes] ==
        actual$interaction_pair[test_yes],
      
      B = reference$pair[test_yes] ==
        actual$interaction_pair[test_yes]
    )
  )
  
  for (metric in names(comparisons)) {
    
    A <- comparisons[[metric]]$A
    
    B <- comparisons[[metric]]$B
    
    wins <- sum(A & !B)
    
    losses <- sum(!A & B)
    
    p_value <- if (wins+losses == 0) {
      
      1
      
    } else {
      
      binom.test(
        
        wins,
        
        wins+losses,
        
        p = 0.5
      )$p.value
    }
    
    counter <- counter+1
    
    B8_paired_results[[counter]] <- data.frame(
      
      method = name,
      
      metric = metric,
      
      gain_pp =
        
        100*(mean(A)-mean(B)),
      
      wins = wins,
      
      losses = losses,
      
      p_value = p_value
    )
  }
}

B8_paired_table <- do.call(
  
  rbind,
  
  B8_paired_results
)

B8_paired_table$p_adjusted <- p.adjust(
  
  B8_paired_table$p_value,
  
  method = "holm"
)


cat("\nPAIRED COMPARISONS VS ONE TERM\n\n")

print(
  
  B8_paired_table,
  
  row.names = FALSE
)


# ============================================================
# 34. INTERACTION SURFACE MAGNITUDE
# ============================================================

B8_magnitude_table <- do.call(
  
  rbind,
  
  lapply(
    
    keys,
    
    function(key) {
      
      score <- B8_test$PS[[key]]$magnitude
      
      data.frame(
        
        terms = as.integer(key),
        
        mean_positive =
          mean(score[test_yes]),
        
        mean_negative =
          mean(score[test_no]),
        
        median_positive =
          median(score[test_yes]),
        
        median_negative =
          median(score[test_no]),
        
        q05_positive =
          unname(
            quantile(score[test_yes], 0.05)
          ),
        
        q95_negative =
          unname(
            quantile(score[test_no], 0.95)
          )
      )
    }
  )
)

cat("\nINTERACTION MAGNITUDE DIAGNOSTICS\n\n")

print(
  
  B8_magnitude_table,
  
  row.names = FALSE
)


# ============================================================
# 35. COMPUTATIONAL BENCHMARK
#
# Tensor extraction is shared across term counts.
# Do NOT misrepresent shared extraction as independent
# standalone timings for each method.
# ============================================================

B8_extraction_times <-
  
  B8_train$timings+
  
  B8_val$timings+
  
  B8_test$timings

B8_timing_table <- data.frame(
  
  stage = names(B8_extraction_times),
  
  seconds = as.numeric(
    B8_extraction_times
  )
)

B8_timing_table <- rbind(
  
  data.frame(
    
    stage = "Main classifier calibration",
    
    seconds = calibration_seconds
  ),
  
  B8_timing_table
)


feature_counts <- c(
  
  "PowerScan 1-term" = 42,
  
  "PowerScan 3-term" = 42,
  
  "PowerScan 5-term" = 42,
  
  "PowerScan 7-term" = 42,
  
  "Multi-resolution" = 168,
  
  "Direct Max" = 16,
  
  "Direct KNN" = 16
)

B8_speed_table <- data.frame(
  
  method = names(classification_times),
  
  retained_classification_features =
    
    as.numeric(
      feature_counts[names(classification_times)]
    ),
  
  classification_seconds =
    
    as.numeric(classification_times)
)

cat("\nEXTRACTION AND CALIBRATION TIMINGS\n\n")

print(
  
  B8_timing_table,
  
  row.names = FALSE
)

cat("\nCLASSIFICATION TIMINGS\n\n")

print(
  
  B8_speed_table,
  
  row.names = FALSE
)


# ============================================================
# 36. SAVE ALL RESULTS
#
# Includes every original interaction R2 value.
# No need to repeat the expensive regression scans.
# ============================================================

saveRDS(
  
  list(
    
    train = B8_train,
    
    validation = B8_val,
    
    test = B8_test,
    
    templates = templates,
    
    models = B8_models,
    
    accuracy = B8_accuracy_table,
    
    paired = B8_paired_table,
    
    timings = B8_timing_table
  ),
  
  file = "PowerScan_B8_results.rds",
  
  compress = FALSE
)


# ============================================================
# 37. FINISH
# ============================================================

cat("\n========================================\n")

cat("POWERSCAN B8 COMPLETED\n")

cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-B8_start)



print(B8_compact_table, row.names = FALSE)

print(B8_type_table, row.names = FALSE)

print(B8_paired_table, row.names = FALSE)

print(B8_magnitude_table, row.names = FALSE)

print(B8_timing_table, row.names = FALSE)

print(B8_speed_table, row.names = FALSE)