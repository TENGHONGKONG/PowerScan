# ============================================================
# POWERSCAN A5
# GENERALISATION TO UNFAMILIAR FUNCTIONAL STRUCTURES
# ============================================================

library(RANN)

# ============================================================
# 1. CONFIGURATION
# ============================================================

seed <- 2028

sample_sizes <- c(500, 5000)

noise_levels <- c(0, 0.5)

train_reps <- 1000
validation_reps <- 150
test_reps <- 250

x_range <- c(0.5, 6)

power_grid <- seq(-10, 10, by = 1)

k_values <- c(1, 3, 5, 7, 9, 15, 25)

start_time <- Sys.time()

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

n_families <- length(families)

non_null <- families[-1]


# ============================================================
# 2. ORIGINAL TRAINING LIBRARY
# ============================================================

spec <- function(family, fn, ...) {
  list(
    family = family,
    fn = fn,
    parameters = list(...)
  )
}

library_old <- list(
  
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
    function(x, a) x/6 + a*(x/6)^3,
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
    function(x, c, s) exp(-(x-c)^2/(2*s^2)),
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
  names(library_old),
  vapply(
    library_old,
    function(s) s$family,
    character(1)
  )
)


# ============================================================
# 3. UNSEEN FUNCTION LIBRARY
#
# IMPORTANT:
# These functions are ONLY used for testing.
# Neither training nor direct fitting can access them.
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
# 4. CHAOTIC FUNCTION LIBRARY
#
# No unique ground-truth family is assigned.
# ============================================================

library_chaos <- list(
  
  Drunken_polynomial = spec(
    NA_character_,
    function(x, k, a) {
      x^2*sin(k*x)+a*log(x)
    },
    k = c(2, 4),
    a = c(0.5, 2)
  ),
  
  Frankenstein = spec(
    NA_character_,
    function(x, k, a) {
      exp(-a*x)*cos(k*x)+sqrt(x)
    },
    k = c(3, 6),
    a = c(0.2, 1)
  ),
  
  Wobbly_staircase = spec(
    NA_character_,
    function(x, k, a) {
      floor(x)+a*sin(k*x)
    },
    k = c(5, 9),
    a = c(0.5, 1.5)
  ),
  
  Nested_nightmare = spec(
    NA_character_,
    function(x, a) {
      sin(exp(a*x))
    },
    a = c(0.5, 1)
  ),
  
  Mathematical_soup = spec(
    NA_character_,
    function(x, k) {
      x^sin(k*x)+cos(x^2)
    },
    k = c(0.5, 2)
  ),
  
  Double_mountain = spec(
    NA_character_,
    function(x, c1, c2, s1, s2, a) {
      
      exp(-(x-c1)^2/(2*s1^2)) +
        a*exp(-(x-c2)^2/(2*s2^2))
      
    },
    c1 = c(1, 2.5),
    c2 = c(3.5, 5.5),
    s1 = c(0.2, 0.8),
    s2 = c(0.2, 0.8),
    a = c(0.5, 1.5)
  )
)


# ============================================================
# 5. CONTINUOUS PARAMETER GENERATION
# ============================================================

draw_function <- function(x, s, periodic = FALSE) {
  
  parameters <- lapply(
    s$parameters,
    function(v) runif(1, min(v), max(v))
  )
  
  if (periodic) {
    parameters$phi <- runif(1, 0, 2*pi)
  }
  
  mu <- do.call(
    s$fn,
    c(list(x = x), parameters)
  )
  
  spread <- sd(mu)
  
  stopifnot(
    all(is.finite(mu)),
    spread > 1e-12
  )
  
  (mu-mean(mu))/spread
}

generate_known <- function(x, family) {
  
  if (family == "None") {
    return(sample(c(-1, 1), length(x), TRUE))
  }
  
  candidates <- family_specs[[family]]
  
  chosen <- sample(candidates, 1)
  
  draw_function(
    x,
    library_old[[chosen]],
    periodic = chosen == "periodic"
  )
}


# ============================================================
# 6. DIRECT FITTING LIBRARY
#
# Original library ONLY.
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

for (nm in names(library_old)) {
  
  s <- library_old[[nm]]
  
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

cat("Unseen structural functions:",
    length(library_unseen), "\n")

cat("Chaotic functions:",
    length(library_chaos), "\n")


# ============================================================
# 7. NORMALISATION AND FEATURE EXTRACTION
# ============================================================

normalise <- function(M) {
  
  M <- as.matrix(M)
  
  M <- sweep(M, 2, colMeans(M), "-")
  
  norms <- sqrt(colSums(M^2))
  
  norms[norms < 1e-12] <- 1
  
  sweep(M, 2, norms, "/")
}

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

get_direct_matrix <- function(x) {
  
  normalise(
    vapply(
      templates,
      function(t) {
        do.call(
          t$fn,
          c(list(x = x), t$parameters)
        )
      },
      numeric(length(x))
    )
  )
}

get_direct8 <- function(R2) {
  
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
  
  colnames(result) <- non_null
  
  result
}


# ============================================================
# 8. FAST FEATURE GENERATION ACROSS NOISE CONDITIONS
# ============================================================

extract_features <- function(MU, E, Z, F) {
  
  MU <- sweep(MU, 2, colMeans(MU), "-")
  E <- sweep(E, 2, colMeans(E), "-")
  
  ss_mu <- colSums(MU^2)
  ss_e <- colSums(E^2)
  cross <- colSums(MU*E)
  
  P_mu <- crossprod(MU, Z)
  P_e <- crossprod(E, Z)
  
  D_mu <- crossprod(MU, F)
  D_e <- crossprod(E, F)
  
  output <- vector("list", length(noise_levels))
  
  for (j in seq_along(noise_levels)) {
    
    sigma <- noise_levels[j]
    
    denominator <- sqrt(pmax(
      ss_mu+2*sigma*cross+sigma^2*ss_e,
      0
    ))
    
    denominator[denominator < 1e-12] <- Inf
    
    P <- sweep(
      P_mu+sigma*P_e,
      1, denominator, "/"
    )^2
    
    D <- sweep(
      D_mu+sigma*D_e,
      1, denominator, "/"
    )^2
    
    output[[j]] <- list(
      P = pmin(P, 1),
      D = get_direct8(pmin(D, 1))
    )
  }
  
  output
}


# ============================================================
# 9. GENERATE FEATURE POOL
#
# kind:
# known  = ordinary training/validation/control data
# unseen = unfamiliar variants
# chaos  = mixed and unusual relationships
# ============================================================

generate_pool <- function(n, reps, kind, rng_seed) {
  
  set.seed(rng_seed)
  
  if (kind == "known") {
    
    cases <- families
    labels <- families
    
  } else {
    
    lib <- if (kind == "unseen") {
      library_unseen
    } else {
      library_chaos
    }
    
    cases <- names(lib)
    
    labels <- vapply(
      lib,
      function(s) s$family,
      character(1)
    )
  }
  
  m <- length(cases)
  
  P <- array(
    NA_real_,
    dim = c(
      reps*m,
      length(power_grid),
      length(noise_levels)
    )
  )
  
  D <- array(
    NA_real_,
    dim = c(
      reps*m,
      length(non_null),
      length(noise_levels)
    )
  )
  
  for (r in seq_len(reps)) {
    
    x <- runif(n, x_range[1], x_range[2])
    
    if (kind == "known") {
      
      MU <- vapply(
        families,
        function(f) generate_known(x, f),
        numeric(n)
      )
      
    } else {
      
      MU <- vapply(
        lib,
        function(s) draw_function(x, s),
        numeric(n)
      )
    }
    
    E <- matrix(
      sample(c(-1, 1), n*m, TRUE),
      nrow = n,
      ncol = m
    )
    
    if (kind == "known") {
      E[, 1] <- 0
    }
    
    Z <- get_power_matrix(x)
    
    F <- get_direct_matrix(x)
    
    features <- extract_features(MU, E, Z, F)
    
    rows <- ((r-1)*m+1):(r*m)
    
    for (j in seq_along(noise_levels)) {
      
      P[rows, , j] <- features[[j]]$P
      
      D[rows, , j] <- features[[j]]$D
    }
    
    if (r %% 100 == 0 || r == reps) {
      
      cat(
        kind,
        "| n =", n,
        "|", r, "/", reps, "\n"
      )
    }
  }
  
  stopifnot(
    all(is.finite(P)),
    all(is.finite(D))
  )
  
  list(
    P = P,
    D = D,
    labels = rep(labels, reps),
    cases = rep(cases, reps)
  )
}


# ============================================================
# 10. KNN VOTING
# ============================================================

knn_vote <- function(indices, y_train, k) {
  
  indices <- as.matrix(indices)
  
  class_ids <- match(y_train, families)
  
  votes <- matrix(
    0L,
    nrow(indices),
    length(families)
  )
  
  for (j in seq_len(k)) {
    
    pos <- cbind(
      seq_len(nrow(indices)),
      class_ids[indices[, j]]
    )
    
    votes[pos] <- votes[pos]+1L
  }
  
  winner <- max.col(
    votes,
    ties.method = "first"
  )
  
  list(
    prediction = families[winner],
    vote_share = apply(votes, 1, max)/k
  )
}


# ============================================================
# 11. KNN TRAINING AND VALIDATION
# ============================================================

train_knn <- function(X_train, y_train, X_val, y_val) {
  
  best_accuracy <- -Inf
  best_k <- NA_integer_
  best_scaled <- FALSE
  
  centre <- colMeans(X_train)
  
  spread <- apply(X_train, 2, sd)
  spread[spread < 1e-12] <- 1
  
  standardise <- function(X) {
    sweep(
      sweep(X, 2, centre, "-"),
      2, spread, "/"
    )
  }
  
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
      A, B,
      k = max(k_values),
      eps = 0
    )
    
    for (k in k_values) {
      
      pred <- knn_vote(
        nn$nn.idx,
        y_train,
        k
      )$prediction
      
      accuracy <- mean(pred == y_val)
      
      if (accuracy > best_accuracy) {
        
        best_accuracy <- accuracy
        best_k <- k
        best_scaled <- scaled
      }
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
      sweep(X_test, 2, model$centre, "-"),
      2, model$spread, "/"
    )
  }
  
  nn <- RANN::nn2(
    model$X_train,
    X_test,
    k = model$k,
    eps = 0
  )
  
  knn_vote(
    nn$nn.idx,
    model$y_train,
    model$k
  )
}


# ============================================================
# 12. DIRECT MAXIMUM R2
# ============================================================

train_direct_max <- function(X_val, y_val) {
  
  maximum <- apply(X_val, 1, max)
  
  winner <- non_null[
    max.col(X_val, ties.method = "first")
  ]
  
  thresholds <- sort(unique(c(
    0, maximum, 1
  )))
  
  accuracy <- vapply(
    thresholds,
    function(t) {
      mean(
        ifelse(maximum <= t, "None", winner) ==
          y_val
      )
    },
    numeric(1)
  )
  
  thresholds[which.max(accuracy)]
}


predict_direct_max <- function(X, threshold) {
  
  maximum <- apply(X, 1, max)
  
  winner <- non_null[
    max.col(X, ties.method = "first")
  ]
  
  ifelse(
    maximum <= threshold,
    "None",
    winner
  )
}


# ============================================================
# 13. MAIN EXPERIMENT
# ============================================================

results <- list()

counter <- 0

for (n in sample_sizes) {
  
  cat("\n====================================\n")
  cat("SAMPLE SIZE:", n, "\n")
  cat("====================================\n")
  
  
  # Ordinary training data
  
  train <- generate_pool(
    n, train_reps, "known",
    seed+n*10+1
  )
  
  
  # Ordinary validation data
  
  val <- generate_pool(
    n, validation_reps, "known",
    seed+n*10+2
  )
  
  
  # Ordinary test data: control group
  
  control <- generate_pool(
    n, test_reps, "known",
    seed+n*10+3
  )
  
  
  # Unseen variants of known families
  
  unseen <- generate_pool(
    n, test_reps, "unseen",
    seed+n*10+4
  )
  
  
  # Mathematical nonsense
  
  chaos <- generate_pool(
    n, test_reps, "chaos",
    seed+n*10+5
  )
  
  
  test_pools <- list(
    Control = control,
    Unseen = unseen,
    Chaos = chaos
  )
  
  
  for (j in seq_along(noise_levels)) {
    
    noise <- noise_levels[j]
    
    cat("\n------------------------------------\n")
    cat("n =", n, "| Noise =", noise, "\n")
    cat("------------------------------------\n")
    
    
    # Train classifiers using ORIGINAL families only
    
    ps_model <- train_knn(
      train$P[, , j],
      train$labels,
      val$P[, , j],
      val$labels
    )
    
    direct_model <- train_knn(
      train$D[, , j],
      train$labels,
      val$D[, , j],
      val$labels
    )
    
    threshold <- train_direct_max(
      val$D[, , j],
      val$labels
    )
    
    cat(
      "PowerScan K =", ps_model$k,
      "| Scaled =", ps_model$scaled, "\n"
    )
    
    cat(
      "Direct8 K =", direct_model$k,
      "| Scaled =", direct_model$scaled, "\n"
    )
    
    
    # Apply frozen classifiers to all three test pools
    
    for (pool_name in names(test_pools)) {
      
      pool <- test_pools[[pool_name]]
      
      P <- pool$P[, , j]
      
      D <- pool$D[, , j]
      
      ps <- predict_knn(ps_model, P)
      
      direct <- predict_knn(direct_model, D)
      
      direct_max <- predict_direct_max(
        D,
        threshold
      )
      
      predictions <- list(
        "PowerScan KNN" = ps$prediction,
        "Direct8 KNN" = direct$prediction,
        "Direct Max" = direct_max
      )
      
      vote_shares <- list(
        "PowerScan KNN" = ps$vote_share,
        "Direct8 KNN" = direct$vote_share,
        "Direct Max" = rep(NA_real_, nrow(D))
      )
      
      for (method in names(predictions)) {
        
        pred <- predictions[[method]]
        
        counter <- counter+1
        
        results[[counter]] <- data.frame(
          
          n = n,
          
          noise = noise,
          
          test_type = pool_name,
          
          function_name = pool$cases,
          
          actual = pool$labels,
          
          method = method,
          
          predicted = pred,
          
          correct = pool$labels == pred,
          
          vote_share = vote_shares[[method]],
          
          max_direct_R2 = apply(D, 1, max),
          
          max_power_R2 = apply(P, 1, max)
        )
        
        if (pool_name != "Chaos") {
          
          cat(
            pool_name,
            "|", method,
            "| Accuracy:",
            round(
              100*mean(pred == pool$labels),
              2
            ),
            "%\n"
          )
        }
      }
    }
  }
  
  rm(train, val, control, unseen, chaos, test_pools)
  
  invisible(gc())
}


# ============================================================
# 14. COMBINE RESULTS
# ============================================================

results_df <- do.call(rbind, results)

rownames(results_df) <- NULL


# ============================================================
# 15. CONTROL VS UNSEEN ACCURACY
# ============================================================

labelled <- results_df[
  results_df$test_type != "Chaos",
]

accuracy_summary <- aggregate(
  correct ~ n + noise + test_type + method,
  data = labelled,
  FUN = mean
)

accuracy_summary$correct <- round(
  100*accuracy_summary$correct,
  2
)

accuracy_table <- reshape(
  accuracy_summary,
  idvar = c("n", "noise", "method"),
  timevar = "test_type",
  direction = "wide"
)

accuracy_table$generalisation_loss <- round(
  
  accuracy_table$correct.Control -
    accuracy_table$correct.Unseen,
  
  2
)

cat("\n====================================\n")
cat("CONTROL VS UNSEEN ACCURACY (%)\n")
cat("====================================\n\n")

print(accuracy_table, row.names = FALSE)


# ============================================================
# 16. ACCURACY BY UNSEEN FUNCTION
# ============================================================

ood <- results_df[
  results_df$test_type == "Unseen",
]

unseen_accuracy <- aggregate(
  
  correct ~ n + noise + function_name +
    actual + method,
  
  data = ood,
  
  FUN = mean
)

unseen_accuracy$correct <- round(
  100*unseen_accuracy$correct,
  2
)

unseen_table <- reshape(
  
  unseen_accuracy,
  
  idvar = c(
    "n", "noise",
    "function_name", "actual"
  ),
  
  timevar = "method",
  
  direction = "wide"
)

cat("\n====================================\n")
cat("ACCURACY BY UNSEEN FUNCTION (%)\n")
cat("====================================\n\n")

print(unseen_table, row.names = FALSE)


# ============================================================
# 17. CHAOS: PREDICTED FAMILY DISTRIBUTIONS
# ============================================================

chaos_results <- results_df[
  results_df$test_type == "Chaos",
]

chaos_distribution <- as.data.frame(
  
  with(
    chaos_results,
    table(
      n,
      noise,
      function_name,
      method,
      predicted = factor(
        predicted,
        levels = families
      )
    )
  )
)

chaos_distribution$percentage <- round(
  
  100*chaos_distribution$Freq/test_reps,
  
  2
)

chaos_distribution <- chaos_distribution[
  chaos_distribution$Freq > 0,
]


# ============================================================
# 18. MOST COMMON PREDICTION FOR CHAOTIC FUNCTIONS
# ============================================================

top_prediction <- function(d) {
  
  frequency <- table(
    factor(
      d$predicted,
      levels = families
    )
  )
  
  j <- which.max(frequency)
  
  data.frame(
    n = d$n[1],
    noise = d$noise[1],
    function_name = d$function_name[1],
    method = d$method[1],
    
    top_family = names(frequency)[j],
    
    percentage = round(
      100*frequency[j]/nrow(d),
      2
    ),
    
    mean_vote_share = if (
      all(is.na(d$vote_share))
    ) {
      NA_real_
    } else {
      round(mean(d$vote_share), 3)
    },
    
    mean_max_R2 = round(
      mean(d$max_direct_R2),
      4
    )
  )
}

chaos_summary <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      chaos_results,
      list(
        chaos_results$n,
        chaos_results$noise,
        chaos_results$function_name,
        chaos_results$method
      ),
      drop = TRUE
    ),
    
    top_prediction
  )
)

rownames(chaos_summary) <- NULL

cat("\n====================================\n")
cat("WHAT DID THE ALGORITHMS CALL THE NONSENSE?\n")
cat("====================================\n\n")

print(chaos_summary, row.names = FALSE)


# ============================================================
# 19. COMPACT CHAOS COMPARISON
# ============================================================

chaos_compact <- chaos_summary[, c(
  "n",
  "noise",
  "function_name",
  "method",
  "top_family",
  "percentage"
)]

chaos_compact$prediction <- paste0(
  chaos_compact$top_family,
  " (",
  chaos_compact$percentage,
  "%)"
)

chaos_table <- reshape(
  
  chaos_compact[, c(
    "n",
    "noise",
    "function_name",
    "method",
    "prediction"
  )],
  
  idvar = c(
    "n",
    "noise",
    "function_name"
  ),
  
  timevar = "method",
  
  direction = "wide"
)

names(chaos_table) <- sub(
  "^prediction\\.",
  "",
  names(chaos_table)
)

cat("\n====================================\n")
cat("CHAOS COMPARISON\n")
cat("====================================\n\n")

print(chaos_table, row.names = FALSE)


# ============================================================
# 20. FINISH
# ============================================================

cat("\n====================================\n")
cat("POWERSCAN A5 COMPLETED\n")
cat("====================================\n")

print(Sys.time()-start_time)



print(accuracy_table, row.names = FALSE)

print(unseen_table, row.names = FALSE)