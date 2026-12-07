# ============================================================
# POWERSCAN B10 PARALLEL
#
# High-resolution interaction benchmark
# Standalone
# PSOCK parallel workers
# Vectorised tensor regression
# Automatic checkpoint resumption
# ============================================================

# Limit nested BLAS threading inside parallel workers

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)
library(RANN)
library(matrixStats)

B10_start <- Sys.time()


# ============================================================
# 1. CONFIGURATION
# ============================================================

workers <- 4L

pilot_only <- FALSE

resume <- TRUE

output_dir <- "PowerScan_B10_parallel"

seed <- 2040L

n <- 1000L
noise <- 0.5

per_candidate <- 100L
negative_N <- 400L

validation_positive <- 256L
test_positive <- 512L

batch_size <- 32L

parameter_step <- 0.1

k_values <- c(1, 3, 5, 7, 9, 15, 25)

pivot_tolerance <- 1e-7
verification_tolerance <- 1e-6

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

grid_1 <- seq(-10, 10, by = 1)
grid_05 <- seq(-10, 10, by = 0.5)
grid_025 <- seq(-10, 10, by = 0.25)

main_grid <- grid_1

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("Parallel workers:", workers, "\n")
cat("Output directory:", output_dir, "\n")


# ============================================================
# 2. ATOMIC CHECKPOINT SAVING
#
# An interrupted write should not destroy a
# previously completed checkpoint.
# ============================================================

atomic_save <- function(object, path) {
  
  temporary <- paste0(path, ".tmp")
  
  saveRDS(
    object,
    temporary,
    compress = FALSE
  )
  
  if (!file.rename(temporary, path)) {
    stop("Failed to save checkpoint: ", path)
  }
  
  invisible(path)
}


# ============================================================
# 3. GENERATING FUNCTION LIBRARY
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

stopifnot(m == 19L)

family_cols <- setNames(
  
  lapply(
    families,
    function(f) which(templates$family == f)
  ),
  
  families
)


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
# 4. EXPERIMENTAL SPECIFICATIONS
#
# Coarser grids are extracted from finer grids.
# Identical regressions are never repeated.
# ============================================================

make_spec <- function(
    source,
    grid,
    source_grid,
    terms,
    step,
    spacing
) {
  
  indices <- match(grid, source_grid)
  
  stopifnot(!anyNA(indices))
  
  list(
    source = source,
    grid = grid,
    source_grid = source_grid,
    terms = terms,
    step = step,
    spacing = spacing,
    indices = indices
  )
}


specs <- list(
  
  "1-term step 1" = make_spec(
    "Single",
    grid_1, grid_025,
    1, 1, NA_real_
  ),
  
  "1-term step 0.5" = make_spec(
    "Single",
    grid_05, grid_025,
    1, 0.5, NA_real_
  ),
  
  "1-term step 0.25" = make_spec(
    "Single",
    grid_025, grid_025,
    1, 0.25, NA_real_
  ),
  
  "3-term step 1 spacing 1" = make_spec(
    "Triple_S1",
    grid_1, grid_05,
    3, 1, 1
  ),
  
  "3-term step 0.5 spacing 1" = make_spec(
    "Triple_S1",
    grid_05, grid_05,
    3, 0.5, 1
  ),
  
  "3-term step 0.5 spacing 0.5" = make_spec(
    "Triple_S05",
    grid_05, grid_025,
    3, 0.5, 0.5
  ),
  
  "3-term step 0.25 spacing 0.5" = make_spec(
    "Triple_S05",
    grid_025, grid_025,
    3, 0.25, 0.5
  ),
  
  "3-term step 0.25 spacing 0.25" = make_spec(
    "Triple_S025",
    grid_025, grid_025,
    3, 0.25, 0.25
  )
)


triple_settings <- list(
  
  Triple_S1 = list(
    grid = grid_05,
    spacing = 1
  ),
  
  Triple_S05 = list(
    grid = grid_025,
    spacing = 0.5
  ),
  
  Triple_S025 = list(
    grid = grid_025,
    spacing = 0.25
  )
)


source_sizes <- c(
  
  Single = length(grid_025)^2,
  
  Triple_S1 = length(grid_05)^2,
  
  Triple_S05 = length(grid_025)^2,
  
  Triple_S025 = length(grid_025)^2,
  
  Direct = m^2
)


# ============================================================
# 5. GENERATING PLANS
# ============================================================

balanced_ids <- function(N) {
  
  result <- rep(
    seq_len(m),
    times = N %/% m
  )
  
  remainder <- N %% m
  
  if (remainder > 0) {
    
    result <- c(
      result,
      sample.int(m, remainder)
    )
  }
  
  result[sample.int(length(result))]
}


add_labels <- function(plan) {
  
  plan$f <- templates$family[plan$id_f]
  
  plan$g <- templates$family[plan$id_g]
  
  yes <- plan$interaction == "Yes"
  
  plan$h <- "None"
  plan$k <- "None"
  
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

positive_N <- m*per_candidate

positive_plan <- data.frame(
  
  id_f = balanced_ids(positive_N),
  
  id_g = balanced_ids(positive_N),
  
  id_h = balanced_ids(positive_N),
  
  id_k = balanced_ids(positive_N),
  
  interaction = "Yes"
)

negative_plan <- data.frame(
  
  id_f = balanced_ids(negative_N),
  
  id_g = balanced_ids(negative_N),
  
  id_h = 0L,
  
  id_k = 0L,
  
  interaction = "No"
)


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


make_eval_plan <- function(
    reference,
    positive_N,
    rng_seed
) {
  
  set.seed(rng_seed)
  
  stopifnot(positive_N %% 16 == 0)
  
  reps <- positive_N/16
  
  result <- list()
  
  counter <- 0L
  
  for (pair in pair_names) {
    
    yes <- which(
      
      reference$interaction == "Yes" &
        
        reference$interaction_pair == pair
    )
    
    no <- which(
      
      reference$interaction == "No" &
        
        reference$main_pair == pair
    )
    
    stopifnot(
      length(yes) > 0,
      length(no) > 0
    )
    
    counter <- counter+1L
    
    result[[counter]] <- reference[
      
      yes[
        sample.int(
          length(yes),
          reps,
          replace = TRUE
        )
      ],
      
      , drop = FALSE
    ]
    
    counter <- counter+1L
    
    result[[counter]] <- reference[
      
      no[
        sample.int(
          length(no),
          reps,
          replace = TRUE
        )
      ],
      
      , drop = FALSE
    ]
  }
  
  result <- do.call(rbind, result)
  
  result <- result[
    sample.int(nrow(result)),
    , drop = FALSE
  ]
  
  rownames(result) <- NULL
  
  result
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

total_structural_N <-
  
  nrow(train_plan)+
  
  nrow(val_plan)+
  
  nrow(test_plan)


cat("\nSTRUCTURAL DATASETS\n")
cat("Training:", nrow(train_plan), "\n")
cat("Validation:", nrow(val_plan), "\n")
cat("Testing:", nrow(test_plan), "\n")
cat("Total:", total_structural_N, "\n")


# ============================================================
# 6. EXPERIMENT MANIFEST
#
# Prevent accidental resumption with incompatible
# simulation settings.
# Worker count can be changed safely.
# ============================================================

manifest <- list(
  
  version = "B10_parallel_v1",
  
  seed = seed,
  
  n = n,
  
  noise = noise,
  
  batch_size = batch_size,
  
  parameter_step = parameter_step,
  
  k_values = k_values,
  
  pivot_tolerance = pivot_tolerance,
  
  verification_tolerance =
    verification_tolerance,
  
  templates = templates,
  
  specs = specs,
  
  train_plan = train_plan,
  
  val_plan = val_plan,
  
  test_plan = test_plan
)

manifest_path <- file.path(
  output_dir,
  "manifest.rds"
)


if (file.exists(manifest_path)) {
  
  if (!resume) {
    
    stop(
      "Output directory already contains an experiment. ",
      "Choose a new output_dir."
    )
  }
  
  old_manifest <- readRDS(manifest_path)
  
  if (!identical(manifest, old_manifest)) {
    
    stop(
      "Checkpoint settings do not match. ",
      "Choose a new output_dir."
    )
  }
  
  cat("\nExisting experiment verified.\n")
  
} else {
  
  atomic_save(manifest, manifest_path)
}


# ============================================================
# 7. DATA GENERATION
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
    
    b3 <- sample(c(-1, 1), 1) *
      runif(1, 0.7, 1.3)
    
    interaction <- b3*standardise(h*k)
    
  } else {
    
    interaction <- rep(0, n)
  }
  
  mu <- standardise(
    b1*f+b2*g+interaction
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
# 8. MATRIX OPERATIONS
# ============================================================

normalise_columns <- function(M) {
  
  M <- sweep(
    M, 2, colMeans(M), "-"
  )
  
  s <- sqrt(colMeans(M^2))
  
  stopifnot(all(s > 1e-12))
  
  sweep(M, 2, s, "/")
}


power_transform <- function(x, p) {
  
  if (abs(p) < 1e-12) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}


get_power_matrix <- function(x, grid) {
  
  normalise_columns(
    
    vapply(
      
      grid,
      
      function(p) power_transform(x, p),
      
      numeric(length(x))
    )
  )
}


get_direct_matrix <- function(x) {
  
  normalise_columns(
    
    vapply(
      
      templates$id,
      
      function(id) evaluate_function(x, id),
      
      numeric(length(x))
    )
  )
}


intercept_basis <- function(N) {
  
  matrix(1/sqrt(N), N, 1)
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
# 9. EXACT KNN CLASSIFIERS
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
    length(ks)
  )
  
  for (j in seq_len(max(ks))) {
    
    positions <- cbind(
      
      seq_len(nrow(indices)),
      
      ids[indices[, j]]
    )
    
    votes[positions] <-
      votes[positions]+1L
    
    if (j %in% ks) {
      
      predictions[, match(j, ks)] <-
        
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
  
  spread[
    !is.finite(spread) |
      spread < 1e-12
  ] <- 1
  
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
  
  best <- NULL
  
  for (scaled in c(FALSE, TRUE)) {
    
    X <- if (scaled) scale_X(A) else A
    
    Xv <- if (scaled) scale_X(V) else V
    
    nn <- RANN::nn2(
      
      X, Xv,
      
      k = max(ks),
      
      eps = 0
    )
    
    prediction <- knn_vote(
      
      nn$nn.idx,
      
      labels,
      
      ks
    )
    
    accuracy <- colMeans(
      prediction == val_labels
    )
    
    j <- which.max(accuracy)
    
    if (accuracy[j] > best_accuracy) {
      
      best_accuracy <- accuracy[j]
      
      best <- list(
        
        X = X,
        
        labels = labels,
        
        k = ks[j],
        
        scaled = scaled,
        
        centre = centre,
        
        spread = spread,
        
        validation_accuracy =
          accuracy[j]
      )
    }
  }
  
  best
}


predict_knn <- function(model, X) {
  
  if (model$scaled) {
    
    X <- sweep(
      
      sweep(X, 2, model$centre, "-"),
      
      2, model$spread, "/"
    )
  }
  
  nn <- RANN::nn2(
    
    model$X, X,
    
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


# ============================================================
# 10. MAIN-EFFECT POWER PROFILE
# ============================================================

main_profile <- function(x, y, Q) {
  
  Z <- get_power_matrix(x, main_grid)
  
  Zr <- residualise(Z, Q)
  
  yr <- residualise(y, Q)
  
  numerator <- as.numeric(
    
    crossprod(Zr, yr)
    
  )^2
  
  denominator <- colSums(Zr^2)
  
  result <- numeric(ncol(Z))
  
  valid <- denominator > 1e-12
  
  result[valid] <-
    
    numerator[valid]/
    
    denominator[valid]/
    
    sum(y^2)
  
  pmin(pmax(result, 0), 1)
}


# ============================================================
# 11. MAIN-EFFECT PARAMETER SEARCH
# ============================================================

fit_main_effect <- function(x, y, Q, family) {
  
  yr <- as.numeric(
    residualise(y, Q)
  )
  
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
      
      (cc[valid]*sy[valid]-
         sc[valid]*cy[valid])/det[valid]
    
    bc[valid] <-
      
      (ss[valid]*cy[valid]-
         sc[valid]*sy[valid])/det[valid]
    
    score <- rep(-Inf, length(frequencies))
    
    score[valid] <-
      
      bs[valid]*sy[valid]+
      bc[valid]*cy[valid]
    
    j <- which.max(score)
    
    phase <- atan2(bc[j], bs[j])
    
    return(list(
      
      family = family,
      
      parameter = frequencies[j],
      
      phase = phase,
      
      term = standardise(
        sin(frequencies[j]*x+phase)
      )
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
    
    numerator[valid]/denominator[valid]
  
  j <- which.max(score)
  
  list(
    
    family = family,
    
    parameter = parameters[j],
    
    phase = NA_real_,
    
    term = as.numeric(Z[, j])
  )
}


# ============================================================
# 12. MAIN-EFFECT CALIBRATION BANK
# ============================================================

generate_calibration_bank <- function(
    plan,
    rng_seed,
    stage,
    model1 = NULL
) {
  
  set.seed(rng_seed)
  
  N <- nrow(plan)
  
  P <- matrix(
    0, N, length(main_grid)
  )
  
  Q0 <- intercept_basis(n)
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  for (ids in batches) {
    
    raw <- lapply(
      
      ids,
      
      function(i) {
        generate_dataset(plan[i, ])
      }
    )
    
    P1 <- t(
      
      vapply(
        
        raw,
        
        function(d) {
          
          main_profile(d$x1, d$y, Q0)
        },
        
        numeric(length(main_grid))
      )
    )
    
    if (stage == 1) {
      
      P[ids, ] <- P1
      
    } else {
      
      pred1 <- predict_knn(
        model1, P1
      )
      
      for (j in seq_along(ids)) {
        
        d <- raw[[j]]
        
        fit1 <- fit_main_effect(
          
          d$x1,
          
          d$y,
          
          Q0,
          
          pred1[j]
        )
        
        Q1 <- get_basis(
          rep(1, n),
          fit1$term
        )
        
        P[ids[j], ] <- main_profile(
          
          d$x2,
          
          d$y,
          
          Q1
        )
      }
    }
  }
  
  P
}


# ============================================================
# 13. TRAIN OR RESTORE MAIN CLASSIFIERS
# ============================================================

calibration_path <- file.path(
  output_dir,
  "main_models.rds"
)


if (resume && file.exists(calibration_path)) {
  
  calibration <- readRDS(calibration_path)
  
  main_model1 <- calibration$main_model1
  
  main_model2 <- calibration$main_model2
  
  calibration_seconds <-
    calibration$seconds
  
  cat("\nMain classifiers restored.\n")
  
} else {
  
  start <- proc.time()[["elapsed"]]
  
  cat("\nCALIBRATING MAIN X1\n")
  
  M1_train <- generate_calibration_bank(
    train_plan, seed+101, 1
  )
  
  M1_val <- generate_calibration_bank(
    val_plan, seed+102, 1
  )
  
  main_model1 <- fit_knn(
    
    M1_train, train_plan$f,
    
    M1_val, val_plan$f
  )
  
  rm(M1_train, M1_val)
  
  
  cat("\nCALIBRATING MAIN X2\n")
  
  M2_train <- generate_calibration_bank(
    
    train_plan, seed+103, 2,
    
    main_model1
  )
  
  M2_val <- generate_calibration_bank(
    
    val_plan, seed+104, 2,
    
    main_model1
  )
  
  main_model2 <- fit_knn(
    
    M2_train, train_plan$g,
    
    M2_val, val_plan$g
  )
  
  rm(M2_train, M2_val)
  
  calibration_seconds <-
    
    proc.time()[["elapsed"]]-start
  
  atomic_save(
    
    list(
      
      main_model1 = main_model1,
      
      main_model2 = main_model2,
      
      seconds = calibration_seconds
    ),
    
    calibration_path
  )
}


# ============================================================
# 14. COMMON MAIN-EFFECT BASELINE
#
# Estimated in the parent R process.
# Identical baseline used by every interaction method.
# ============================================================

fit_baseline_batch <- function(raw) {
  
  Q0 <- intercept_basis(n)
  
  P1 <- t(
    
    vapply(
      
      raw,
      
      function(d) {
        main_profile(d$x1, d$y, Q0)
      },
      
      numeric(length(main_grid))
    )
  )
  
  pred1 <- predict_knn(
    main_model1, P1
  )
  
  fit1 <- lapply(
    
    seq_along(raw),
    
    function(i) {
      
      d <- raw[[i]]
      
      fit_main_effect(
        
        d$x1, d$y, Q0, pred1[i]
      )
    }
  )
  
  Q1 <- lapply(
    
    fit1,
    
    function(fit) {
      get_basis(rep(1, n), fit$term)
    }
  )
  
  P2 <- t(
    
    vapply(
      
      seq_along(raw),
      
      function(i) {
        
        d <- raw[[i]]
        
        main_profile(
          
          d$x2,
          
          d$y,
          
          Q1[[i]]
        )
      },
      
      numeric(length(main_grid))
    )
  )
  
  pred2 <- predict_knn(
    main_model2, P2
  )
  
  lapply(
    
    seq_along(raw),
    
    function(i) {
      
      d <- raw[[i]]
      
      fit2 <- fit_main_effect(
        
        d$x2,
        
        d$y,
        
        Q1[[i]],
        
        pred2[i]
      )
      
      Q <- get_basis(
        
        rep(1, n),
        
        fit1[[i]]$term,
        
        fit2$term
      )
      
      e <- as.numeric(
        residualise(d$y, Q)
      )
      
      list(
        
        Q = Q,
        
        e = e,
        
        SST = sum(d$y^2),
        
        pred_f = pred1[i],
        
        pred_g = pred2[i],
        
        baseline_R2 =
          
          1-sum(e^2)/sum(d$y^2)
      )
    }
  )
}


# ============================================================
# 15. EXACT SINGLE-TERM INTERACTION SURFACE
# ============================================================

single_scan <- function(A, B, baseline) {
  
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
  
  P <- matrix(
    0, ncol(A), ncol(B)
  )
  
  valid <- denominator > 1e-10
  
  P[valid] <-
    
    numerator[valid]^2/
    
    denominator[valid]/
    
    baseline$SST
  
  pmin(
    
    pmax(P, 0),
    
    sum(e^2)/baseline$SST
  )
}


# ============================================================
# 16. ORTHONORMAL THREE-TERM POWER BASES
# ============================================================

get_triple_basis <- function(x, grid, spacing) {
  
  extended <- sort(unique(c(
    
    grid-spacing,
    
    grid,
    
    grid+spacing
  )))
  
  Z <- get_power_matrix(x, extended)
  
  q <- length(grid)
  
  output <- lapply(
    
    1:3,
    
    function(j) matrix(0, length(x), q)
  )
  
  for (i in seq_len(q)) {
    
    p <- grid[i]
    
    columns <- match(
      
      c(p, p-spacing, p+spacing),
      
      extended
    )
    
    local <- Z[, columns, drop = FALSE]
    
    decomposition <- qr(
      local, tol = 1e-12
    )
    
    stopifnot(
      decomposition$rank == 3
    )
    
    U <- qr.Q(decomposition)*sqrt(length(x))
    
    for (j in 1:3) {
      
      output[[j]][, i] <- U[, j]
    }
  }
  
  output
}


# ============================================================
# 17. TENSOR PRODUCT INDEXING
# ============================================================

tensor <- expand.grid(
  a = 1:3,
  b = 1:3
)

pair_index <- matrix(0L, 3, 3)

pair_list <- list()

counter <- 0L

for (a in 1:3) {
  
  for (b in a:3) {
    
    counter <- counter+1L
    
    pair_index[a, b] <- counter
    
    pair_index[b, a] <- counter
    
    pair_list[[counter]] <- c(a, b)
  }
}


basis_products <- function(B) {
  
  do.call(
    
    cbind,
    
    lapply(
      
      pair_list,
      
      function(pair) {
        
        B[[pair[1]]]*B[[pair[2]]]
      }
    )
  )
}


# ============================================================
# 18. STABLE QR REFERENCE
# ============================================================

qr_cell <- function(A, B, i, j, baseline) {
  
  W <- vapply(
    
    seq_len(9),
    
    function(k) {
      
      A[[tensor$a[k]]][, i] *
        
        B[[tensor$b[k]]][, j]
    },
    
    numeric(nrow(A[[1]]))
  )
  
  Wr <- residualise(W, baseline$Q)
  
  fit <- lm.fit(
    Wr,
    baseline$e,
    tol = 1e-10
  )
  
  explained <-
    
    sum(baseline$e^2)-
    
    sum(fit$residuals^2)
  
  min(
    
    max(explained/baseline$SST, 0),
    
    sum(baseline$e^2)/baseline$SST
  )
}


# ============================================================
# 19. VECTORIZED THREE-TERM TENSOR SCAN
#
# Nine interaction terms per grid cell.
#
# Shared Gram matrix calculations.
# Vectorised Cholesky.
# Direct QR fallback for unstable cells.
# ============================================================

triple_scan <- function(
    A, B, baseline,
    verify = FALSE
) {
  
  N <- nrow(A[[1]])
  
  q <- ncol(A[[1]])
  
  stopifnot(ncol(B[[1]]) == q)
  
  Q <- baseline$Q
  
  e <- baseline$e
  
  SST <- baseline$SST
  
  max_R2 <- sum(e^2)/SST
  
  
  # Shared matrix operations
  
  A_all <- do.call(cbind, A)
  
  B_all <- do.call(cbind, B)
  
  A_products <- basis_products(A)
  
  B_products <- basis_products(B)
  
  G_all <- crossprod(
    
    A_products,
    
    B_products
    
  )/N
  
  Z_all <- crossprod(
    
    A_all,
    
    B_all*e
    
  )/N
  
  Q_all <- lapply(
    
    seq_len(ncol(Q)),
    
    function(j) {
      
      crossprod(
        
        A_all,
        
        B_all*Q[, j]
        
      )/sqrt(N)
    }
  )
  
  
  block <- function(id) {
    
    (id-1L)*q+seq_len(q)
  }
  
  
  get_block <- function(M, a, b) {
    
    as.vector(
      
      M[
        block(a),
        block(b),
        drop = FALSE
      ]
    )
  }
  
  
  z <- lapply(
    
    seq_len(9),
    
    function(r) {
      
      get_block(
        
        Z_all,
        
        tensor$a[r],
        
        tensor$b[r]
      )
    }
  )
  
  
  projections <- lapply(
    
    seq_len(9),
    
    function(r) {
      
      lapply(
        
        Q_all,
        
        function(H) {
          
          get_block(
            
            H,
            
            tensor$a[r],
            
            tensor$b[r]
          )
        }
      )
    }
  )
  
  
  get_gram <- function(r, s) {
    
    pa <- pair_index[
      tensor$a[r],
      tensor$a[s]
    ]
    
    pb <- pair_index[
      tensor$b[r],
      tensor$b[s]
    ]
    
    value <- get_block(
      G_all, pa, pb
    )
    
    for (j in seq_len(ncol(Q))) {
      
      value <- value-
        
        projections[[r]][[j]] *
        
        projections[[s]][[j]]
    }
    
    value
  }
  
  
  # Vectorised Cholesky
  
  diagonal <- lapply(
    
    seq_len(9),
    
    function(j) get_gram(j, j)
  )
  
  scale <- Reduce(pmax, diagonal)
  
  bad <- !is.finite(scale) | scale <= 0
  
  L <- vector("list", 81)
  
  v <- vector("list", 9)
  
  
  index_L <- function(r, s) {
    
    r+9L*(s-1L)
  }
  
  
  for (j in seq_len(9)) {
    
    d <- diagonal[[j]]
    
    rhs <- z[[j]]
    
    if (j > 1) {
      
      for (k in seq_len(j-1L)) {
        
        L_jk <- L[[index_L(j, k)]]
        
        d <- d-L_jk^2
        
        rhs <- rhs-L_jk*v[[k]]
      }
    }
    
    invalid <-
      
      !is.finite(d) |
      
      d <= pivot_tolerance *
      pmax(scale, 1e-12)
    
    bad <- bad | invalid
    
    pivot <- sqrt(
      ifelse(bad, 1, d)
    )
    
    rhs[bad] <- 0
    
    v[[j]] <- rhs/pivot
    
    L[[index_L(j, j)]] <- pivot
    
    if (j < 9) {
      
      for (r in (j+1L):9L) {
        
        value <- get_gram(r, j)
        
        if (j > 1) {
          
          for (k in seq_len(j-1L)) {
            
            value <- value-
              
              L[[index_L(r, k)]] *
              
              L[[index_L(j, k)]]
          }
        }
        
        value[bad] <- 0
        
        L[[index_L(r, j)]] <-
          
          value/pivot
      }
    }
  }
  
  
  score <- Reduce(
    
    "+",
    
    lapply(v, function(x) x^2)
    
  )*N/SST
  
  
  bad <- bad |
    
    !is.finite(score) |
    
    score < -1e-8 |
    
    score > max_R2+1e-7
  
  
  # Direct QR fallback
  
  fallback <- which(bad)
  
  if (length(fallback) > 0) {
    
    for (index in fallback) {
      
      i <- (index-1L) %% q+1L
      
      j <- (index-1L) %/% q+1L
      
      score[index] <- qr_cell(
        
        A, B,
        
        i, j,
        
        baseline
      )
    }
  }
  
  
  P <- matrix(
    
    pmin(pmax(score, 0), max_R2),
    
    q, q
  )
  
  
  # Numerical verification
  
  max_error <- NA_real_
  
  if (verify) {
    
    check_cells <- unique(rbind(
      
      c(1L, 1L),
      
      c(1L, q),
      
      c(q, 1L),
      
      c(q, q),
      
      c(ceiling(q/2), ceiling(q/2)),
      
      c(ceiling(q/4), ceiling(3*q/4))
    ))
    
    errors <- numeric(nrow(check_cells))
    
    for (k in seq_len(nrow(check_cells))) {
      
      i <- check_cells[k, 1]
      
      j <- check_cells[k, 2]
      
      reference <- qr_cell(
        
        A, B,
        
        i, j,
        
        baseline
      )
      
      errors[k] <- abs(
        
        P[i, j]-reference
      )
    }
    
    max_error <- max(errors)
    
    stopifnot(
      max_error <= verification_tolerance
    )
  }
  
  
  list(
    
    P = P,
    
    fallback = length(fallback),
    
    cells = q^2,
    
    max_error = max_error
  )
}


# ============================================================
# 20. DIRECTIONAL FINGERPRINTS
# ============================================================

normalise_vector <- function(x) {
  
  maximum <- max(x)
  
  if (maximum <= 1e-12) {
    return(rep(0, length(x)))
  }
  
  x/maximum
}


extract_directional <- function(P) {
  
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


direct_family_scores <- function(P) {
  
  output <- matrix(0, 4, 4)
  
  for (i in 1:4) {
    
    for (j in 1:4) {
      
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
# 21. INDIVIDUAL PARALLEL WORKER JOB
#
# This function contains no random simulation.
# Workers receive already-generated observations.
# ============================================================

scan_job <- function(job) {
  
  d <- job$d
  
  baseline <- job$baseline
  
  verify <- job$verify
  
  surfaces <- list()
  
  timings <- numeric()
  
  diagnostics <- list()
  
  
  # Finest single-term surface
  
  start <- proc.time()[["elapsed"]]
  
  A <- get_power_matrix(
    d$x1, grid_025
  )
  
  B <- get_power_matrix(
    d$x2, grid_025
  )
  
  surfaces$Single <- single_scan(
    
    A, B, baseline
  )
  
  timings["Single"] <-
    
    proc.time()[["elapsed"]]-start
  
  
  # Three-term surfaces
  
  for (name in names(triple_settings)) {
    
    start <- proc.time()[["elapsed"]]
    
    s <- triple_settings[[name]]
    
    A <- get_triple_basis(
      
      d$x1,
      
      s$grid,
      
      s$spacing
    )
    
    B <- get_triple_basis(
      
      d$x2,
      
      s$grid,
      
      s$spacing
    )
    
    result <- triple_scan(
      
      A, B,
      
      baseline,
      
      verify = verify
    )
    
    surfaces[[name]] <- result$P
    
    diagnostics[[name]] <- c(
      
      fallback = result$fallback,
      
      cells = result$cells,
      
      max_error = result$max_error
    )
    
    timings[name] <-
      
      proc.time()[["elapsed"]]-start
  }
  
  
  # Direct exhaustive fitting
  
  start <- proc.time()[["elapsed"]]
  
  DA <- get_direct_matrix(d$x1)
  
  DB <- get_direct_matrix(d$x2)
  
  surfaces$Direct <- single_scan(
    
    DA, DB, baseline
  )
  
  timings["Direct"] <-
    
    proc.time()[["elapsed"]]-start
  
  
  # Check numerical nesting against common baseline
  
  idx <- match(grid_05, grid_025)
  
  differences <- c(
    
    surfaces$Triple_S1-
      
      surfaces$Single[idx, idx, drop = FALSE],
    
    surfaces$Triple_S05-surfaces$Single,
    
    surfaces$Triple_S025-surfaces$Single
  )
  
  min_difference <- min(differences)
  
  if (min_difference < -verification_tolerance) {
    
    stop(
      
      "Nested regression verification failed: ",
      
      min_difference
    )
  }
  
  
  # Extract compact classification fingerprints
  
  start <- proc.time()[["elapsed"]]
  
  features <- lapply(
    
    specs,
    
    function(s) {
      
      idx <- s$indices
      
      P <- surfaces[[s$source]][
        
        idx, idx, drop = FALSE
      ]
      
      extract_directional(P)
    }
  )
  
  direct <- direct_family_scores(
    surfaces$Direct
  )
  
  timings["Extraction"] <-
    
    proc.time()[["elapsed"]]-start
  
  
  list(
    
    features = features,
    
    direct = direct,
    
    surfaces = lapply(
      surfaces,
      as.vector
    ),
    
    diagnostics = diagnostics,
    
    timings = timings,
    
    minimum_nested_difference =
      min_difference
  )
}


# ============================================================
# 22. PARALLEL CLUSTER
# ============================================================

start_cluster <- function() {
  
  if (workers == 1L) {
    
    cat("\nRunning serial benchmark mode.\n")
    
    return(NULL)
  }
  
  cl <- parallel::makePSOCKcluster(workers)
  
  # Shut down the cluster if setup fails.
  
  successful <- FALSE
  
  on.exit({
    
    if (!successful) {
      
      try(
        parallel::stopCluster(cl),
        silent = TRUE
      )
    }
    
  }, add = TRUE)
  
  
  parallel::clusterEvalQ(cl, {
    
    Sys.setenv(
      
      OPENBLAS_NUM_THREADS = "1",
      
      OMP_NUM_THREADS = "1",
      
      VECLIB_MAXIMUM_THREADS = "1",
      
      MKL_NUM_THREADS = "1"
    )
    
    library(matrixStats)
    
    if (requireNamespace(
      "RhpcBLASctl",
      quietly = TRUE
    )) {
      
      RhpcBLASctl::blas_set_num_threads(1)
    }
    
    NULL
  })
  
  
  # Explicitly export all worker dependencies
  
  worker_exports <- c(
    
    "scan_job",
    
    "evaluate_function",
    
    "normalise_columns",
    
    "power_transform",
    
    "get_power_matrix",
    
    "get_direct_matrix",
    
    "residualise",
    
    "single_scan",
    
    "get_triple_basis",
    
    "basis_products",
    
    "qr_cell",
    
    "triple_scan",
    
    "normalise_vector",
    
    "extract_directional",
    
    "direct_family_scores",
    
    "templates",
    
    "family_cols",
    
    "grid_05",
    
    "grid_025",
    
    "tensor",
    
    "pair_index",
    
    "pair_list",
    
    "specs",
    
    "triple_settings",
    
    "pivot_tolerance",
    
    "verification_tolerance"
  )
  
  
  parallel::clusterExport(
    
    cl,
    
    varlist = worker_exports,
    
    envir = .GlobalEnv
  )
  
  
  cat("\nPARALLEL CLUSTER READY\n")
  
  print(
    
    parallel::clusterCall(
      
      cl,
      
      function() Sys.getpid()
    )
  )
  
  successful <- TRUE
  
  cl
}


# ============================================================
# 23. COMBINE COMPLETED CHECKPOINTS
# ============================================================

combine_parts <- function(parts) {
  
  PS <- lapply(
    
    names(specs),
    
    function(name) {
      
      list(
        
        D1 = do.call(
          
          rbind,
          
          lapply(
            parts,
            function(s) s$PS[[name]]$D1
          )
        ),
        
        D2 = do.call(
          
          rbind,
          
          lapply(
            parts,
            function(s) s$PS[[name]]$D2
          )
        ),
        
        magnitude = unlist(
          
          lapply(
            parts,
            function(s) s$PS[[name]]$magnitude
          ),
          
          use.names = FALSE
        )
      )
    }
  )
  
  names(PS) <- names(specs)
  
  list(
    
    PS = PS,
    
    Direct = do.call(
      
      rbind,
      
      lapply(
        parts,
        function(s) s$Direct
      )
    ),
    
    metadata = do.call(
      
      rbind,
      
      lapply(
        parts,
        function(s) s$metadata
      )
    ),
    
    wall_seconds = sum(
      
      vapply(
        
        parts,
        
        function(s) s$wall_seconds,
        
        numeric(1)
      )
    ),
    
    wall_timings = Reduce(
      
      "+",
      
      lapply(
        parts,
        function(s) s$wall_timings
      )
    ),
    
    worker_timings = Reduce(
      
      "+",
      
      lapply(
        parts,
        function(s) s$worker_timings
      )
    ),
    
    diagnostics = do.call(
      
      rbind,
      
      lapply(
        parts,
        function(s) s$diagnostics
      )
    ),
    
    checkpoint_files = vapply(
      
      parts,
      
      function(s) s$checkpoint_file,
      
      character(1)
    )
  )
}


# ============================================================
# 24. PARALLEL STRUCTURAL FEATURE GENERATION
#
# Every completed batch is saved.
#
# Each batch has a deterministic independent seed.
# Changing worker count does not change observations.
# ============================================================

generate_pool <- function(
    plan,
    split_seed,
    split_name,
    cl,
    first_batch_only = FALSE
) {
  
  N <- nrow(plan)
  
  batches <- split(
    
    seq_len(N),
    
    ceiling(seq_len(N)/batch_size)
  )
  
  if (first_batch_only) {
    
    batches <- batches[1]
  }
  
  parts <- vector(
    "list", length(batches)
  )
  
  pool_start <- proc.time()[["elapsed"]]
  
  
  for (batch in seq_along(batches)) {
    
    ids <- batches[[batch]]
    
    filename <- file.path(
      
      output_dir,
      
      sprintf(
        
        "%s_batch_%04d.rds",
        
        split_name,
        
        batch
      )
    )
    
    
    # --------------------------------------------------------
    # Resume existing checkpoint
    # --------------------------------------------------------
    
    if (resume && file.exists(filename)) {
      
      checkpoint <- readRDS(filename)
      
      stopifnot(
        
        identical(checkpoint$ids, ids),
        
        identical(
          
          checkpoint$batch_seed,
          
          split_seed+batch
        ),
        
        identical(
          
          names(checkpoint$surfaces),
          
          names(source_sizes)
        ),
        
        all(
          
          vapply(
            
            checkpoint$surfaces,
            
            nrow,
            
            integer(1)
          ) == length(ids)
        )
      )
      
      parts[[batch]] <- checkpoint$compact
      
      rm(checkpoint)
      
      cat(
        
        split_name,
        
        "|", max(ids), "/", N,
        
        "| Restored checkpoint\n"
      )
      
      if (
        split_name == "train" &&
        batch == 1L
      ) {
        
        old_rate <-
          
          parts[[batch]]$wall_seconds/
          length(ids)
        
        cat(
          
          "Saved pilot seconds/dataset:",
          
          round(old_rate, 4),
          
          "\n"
        )
      }
      
      next
    }
    
    
    # --------------------------------------------------------
    # New batch
    # --------------------------------------------------------
    
    batch_start <- proc.time()[["elapsed"]]
    
    set.seed(split_seed+batch)
    
    
    wall_timings <- c(
      
      Generation = 0,
      
      MainEffects = 0,
      
      ParallelScan = 0,
      
      Collection = 0
    )
    
    
    # Generate raw observations in parent process
    
    start <- proc.time()[["elapsed"]]
    
    raw <- lapply(
      
      ids,
      
      function(i) {
        
        generate_dataset(plan[i, ])
      }
    )
    
    wall_timings["Generation"] <-
      
      proc.time()[["elapsed"]]-start
    
    
    # Fit common main effects
    
    start <- proc.time()[["elapsed"]]
    
    baselines <- fit_baseline_batch(raw)
    
    wall_timings["MainEffects"] <-
      
      proc.time()[["elapsed"]]-start
    
    
    # Construct independent worker jobs
    
    jobs <- lapply(
      
      seq_along(ids),
      
      function(j) {
        
        list(
          
          d = raw[[j]],
          
          baseline = baselines[[j]],
          
          verify = (
            
            split_name == "train" &&
              
              batch == 1L
            
          ) || ids[j] == 1L
        )
      }
    )
    
    
    # --------------------------------------------------------
    # PARALLEL COMPUTATION
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    if (is.null(cl)) {
      
      results <- lapply(
        jobs, scan_job
      )
      
    } else {
      
      results <- parallel::parLapplyLB(
        
        cl,
        
        jobs,
        
        scan_job,
        
        chunk.size = 1L
      )
    }
    
    wall_timings["ParallelScan"] <-
      
      proc.time()[["elapsed"]]-start
    
    
    # --------------------------------------------------------
    # Collect results
    # --------------------------------------------------------
    
    start <- proc.time()[["elapsed"]]
    
    PS <- lapply(
      
      names(specs),
      
      function(name) {
        
        list(
          
          D1 = do.call(
            
            rbind,
            
            lapply(
              
              results,
              
              function(s) {
                
                s$features[[name]]$D1
              }
            )
          ),
          
          D2 = do.call(
            
            rbind,
            
            lapply(
              
              results,
              
              function(s) {
                
                s$features[[name]]$D2
              }
            )
          ),
          
          magnitude = vapply(
            
            results,
            
            function(s) {
              
              s$features[[name]]$magnitude
            },
            
            numeric(1)
          )
        )
      }
    )
    
    names(PS) <- names(specs)
    
    
    Direct <- do.call(
      
      rbind,
      
      lapply(
        
        results,
        
        function(s) s$direct
      )
    )
    
    
    # Save EVERY original interaction surface
    
    surface_bank <- lapply(
      
      names(source_sizes),
      
      function(name) {
        
        do.call(
          
          rbind,
          
          lapply(
            
            results,
            
            function(s) {
              
              s$surfaces[[name]]
            }
          )
        )
      }
    )
    
    names(surface_bank) <- names(source_sizes)
    
    
    # Metadata
    
    metadata <- plan[
      ids, , drop = FALSE
    ]
    
    metadata$pred_f <- vapply(
      
      baselines,
      
      function(s) s$pred_f,
      
      character(1)
    )
    
    metadata$pred_g <- vapply(
      
      baselines,
      
      function(s) s$pred_g,
      
      character(1)
    )
    
    metadata$baseline_R2 <- vapply(
      
      baselines,
      
      function(s) s$baseline_R2,
      
      numeric(1)
    )
    
    metadata$distribution_x1 <- vapply(
      
      raw,
      
      function(s) s$distribution_x1,
      
      character(1)
    )
    
    metadata$distribution_x2 <- vapply(
      
      raw,
      
      function(s) s$distribution_x2,
      
      character(1)
    )
    
    
    # Numerical diagnostics
    
    diagnostics <- do.call(
      
      rbind,
      
      lapply(
        
        seq_along(results),
        
        function(j) {
          
          d <- results[[j]]$diagnostics
          
          do.call(
            
            rbind,
            
            lapply(
              
              names(d),
              
              function(name) {
                
                data.frame(
                  
                  dataset = ids[j],
                  
                  surface = name,
                  
                  fallback = unname(
                    d[[name]]["fallback"]
                  ),
                  
                  cells = unname(
                    d[[name]]["cells"]
                  ),
                  
                  max_error = unname(
                    d[[name]]["max_error"]
                  ),
                  
                  minimum_nested_difference =
                    
                    results[[j]]$
                    minimum_nested_difference
                )
              }
            )
          )
        }
      )
    )
    
    
    # Sum of elapsed worker times.
    # NOT parallel wall-clock duration.
    
    worker_timings <- Reduce(
      
      "+",
      
      lapply(
        results,
        function(s) s$timings
      )
    )
    
    
    wall_timings["Collection"] <-
      
      proc.time()[["elapsed"]]-start
    
    
    compact <- list(
      
      PS = PS,
      
      Direct = Direct,
      
      metadata = metadata,
      
      wall_seconds =
        
        proc.time()[["elapsed"]]-batch_start,
      
      wall_timings = wall_timings,
      
      worker_timings = worker_timings,
      
      diagnostics = diagnostics,
      
      checkpoint_file = filename
    )
    
    
    # --------------------------------------------------------
    # CHECKPOINT
    # --------------------------------------------------------
    
    atomic_save(
      
      list(
        
        ids = ids,
        
        batch_seed = split_seed+batch,
        
        compact = compact,
        
        surfaces = surface_bank
      ),
      
      filename
    )
    
    
    # Current-session progress includes checkpoint writing.
    
    actual_batch_seconds <-
      
      proc.time()[["elapsed"]]-batch_start
    
    parts[[batch]] <- compact
    
    
    rm(
      
      raw,
      
      baselines,
      
      jobs,
      
      results,
      
      surface_bank,
      
      PS,
      
      Direct,
      
      compact
    )
    
    
    cat(
      
      split_name,
      
      "|", max(ids), "/", N,
      
      "| Batch:",
      
      round(actual_batch_seconds, 2), "s",
      
      "| Scan:",
      
      round(
        wall_timings["ParallelScan"],
        2
      ), "s",
      
      "| Session:",
      
      round(
        
        proc.time()[["elapsed"]]-pool_start,
        
        1
      ), "s\n"
    )
    
    
    # --------------------------------------------------------
    # FIRST 32-DATASET PILOT
    # --------------------------------------------------------
    
    if (
      
      split_name == "train" &&
      
      batch == 1L
    ) {
      
      seconds_per_dataset <-
        
        actual_batch_seconds/length(ids)
      
      estimated_hours <-
        
        seconds_per_dataset *
        
        total_structural_N/3600
      
      cat("\n====================================\n")
      
      cat("PARALLEL PILOT COMPLETE\n")
      
      cat("Workers:", workers, "\n")
      
      cat("Numerical checks passed.\n")
      
      cat(
        
        "Seconds per dataset:",
        
        round(seconds_per_dataset, 4),
        
        "\n"
      )
      
      cat(
        
        "Projected structural hours:",
        
        round(estimated_hours, 3),
        
        "\n"
      )
      
      cat("====================================\n\n")
    }
    
    
    if (batch %% 10L == 0L) {
      
      invisible(gc())
    }
  }
  
  combine_parts(parts)
}


# ============================================================
# 25. RUN STRUCTURAL EXPERIMENT
#
# Ensure workers are terminated after completion
# or interruption.
# ============================================================

run_structural_experiment <- function() {
  
  cl <- start_cluster()
  
  on.exit({
    
    if (!is.null(cl)) {
      
      try(
        
        parallel::stopCluster(cl),
        
        silent = TRUE
      )
    }
    
  }, add = TRUE)
  
  
  if (pilot_only) {
    
    pilot <- generate_pool(
      
      train_plan,
      
      seed+10000L,
      
      "train",
      
      cl,
      
      first_batch_only = TRUE
    )
    
    return(list(pilot = pilot))
  }
  
  
  cat("\nGENERATING TRAINING LIBRARY\n")
  
  training <- generate_pool(
    
    train_plan,
    
    seed+10000L,
    
    "train",
    
    cl
  )
  
  
  cat("\nGENERATING VALIDATION LIBRARY\n")
  
  validation <- generate_pool(
    
    val_plan,
    
    seed+20000L,
    
    "validation",
    
    cl
  )
  
  
  cat("\nGENERATING TEST LIBRARY\n")
  
  testing <- generate_pool(
    
    test_plan,
    
    seed+30000L,
    
    "test",
    
    cl
  )
  
  
  list(
    
    train = training,
    
    validation = validation,
    
    test = testing
  )
}


structural_result <- run_structural_experiment()


if (pilot_only) {
  
  cat("\nPilot saved successfully.\n")
  
  cat(
    "Set pilot_only <- FALSE and rerun ",
    "to resume the full experiment.\n"
  )
  
  cat("Session elapsed time:\n")
  
  print(Sys.time()-B10_start)
}


# ============================================================
# 26. CLASSIFICATION AND EVALUATION
#
# Skipped automatically when pilot_only == TRUE.
# ============================================================

if (!pilot_only) {
  
  B10_train <- structural_result$train
  
  B10_val <- structural_result$validation
  
  B10_test <- structural_result$test
  
  train_yes <-
    
    B10_train$metadata$interaction == "Yes"
  
  val_yes <-
    
    B10_val$metadata$interaction == "Yes"
  
  test_yes <-
    
    B10_test$metadata$interaction == "Yes"
  
  test_no <- !test_yes
  
  actual <- B10_test$metadata
  
  
  # ----------------------------------------------------------
  # 26.1 Interaction detector
  # ----------------------------------------------------------
  
  fit_detector <- function(val_score, test_score) {
    
    thresholds <- c(
      
      -Inf,
      
      sort(unique(val_score)),
      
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
    
    j <- which.max(accuracy)
    
    list(
      
      threshold = thresholds[j],
      
      validation_accuracy = accuracy[j],
      
      prediction = ifelse(
        
        test_score > thresholds[j],
        
        "Yes",
        
        "No"
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # 26.2 Separate interaction factor classifiers
  # ----------------------------------------------------------
  
  fit_factors <- function(A, V, T) {
    
    model_h <- fit_knn(
      
      A$D1[train_yes, , drop = FALSE],
      
      B10_train$metadata$h[train_yes],
      
      V$D1[val_yes, , drop = FALSE],
      
      B10_val$metadata$h[val_yes]
    )
    
    model_k <- fit_knn(
      
      A$D2[train_yes, , drop = FALSE],
      
      B10_train$metadata$k[train_yes],
      
      V$D2[val_yes, , drop = FALSE],
      
      B10_val$metadata$k[val_yes]
    )
    
    pred_h <- predict_knn(
      model_h, T$D1
    )
    
    pred_k <- predict_knn(
      model_k, T$D2
    )
    
    val_h <- predict_knn(
      
      model_h,
      
      V$D1[val_yes, , drop = FALSE]
    )
    
    val_k <- predict_knn(
      
      model_k,
      
      V$D2[val_yes, , drop = FALSE]
    )
    
    list(
      
      model_h = model_h,
      
      model_k = model_k,
      
      pred_h = pred_h,
      
      pred_k = pred_k,
      
      pair = paste(pred_h, pred_k, sep = "*"),
      
      validation_pair_accuracy = mean(
        
        paste(val_h, val_k, sep = "*") ==
          
          B10_val$metadata$
          interaction_pair[val_yes]
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # 26.3 PowerScan classification
  # ----------------------------------------------------------
  
  B10_models <- list()
  
  classification_times <- numeric()
  
  
  for (name in names(specs)) {
    
    cat("\nClassifying:", name, "\n")
    
    start <- proc.time()[["elapsed"]]
    
    A <- B10_train$PS[[name]]
    
    V <- B10_val$PS[[name]]
    
    T <- B10_test$PS[[name]]
    
    detector <- fit_detector(
      
      V$magnitude,
      
      T$magnitude
    )
    
    factors <- fit_factors(
      A, V, T
    )
    
    B10_models[[name]] <- c(
      
      factors,
      
      list(
        
        interaction = detector$prediction,
        
        threshold = detector$threshold,
        
        detection_validation_accuracy =
          
          detector$validation_accuracy
      )
    )
    
    classification_times[name] <-
      
      proc.time()[["elapsed"]]-start
  }
  
  
  # ----------------------------------------------------------
  # 26.4 Direct benchmarks
  # ----------------------------------------------------------
  
  direct_detector <- fit_detector(
    
    matrixStats::rowMaxs(
      B10_val$Direct
    ),
    
    matrixStats::rowMaxs(
      B10_test$Direct
    )
  )
  
  
  make_direct_model <- function(
    test_pair,
    val_pair
  ) {
    
    parts <- strsplit(
      
      test_pair,
      
      "*",
      
      fixed = TRUE
    )
    
    list(
      
      pred_h = vapply(
        
        parts,
        
        function(s) s[1],
        
        character(1)
      ),
      
      pred_k = vapply(
        
        parts,
        
        function(s) s[2],
        
        character(1)
      ),
      
      pair = test_pair,
      
      interaction = direct_detector$prediction,
      
      threshold = direct_detector$threshold,
      
      validation_pair_accuracy = mean(
        
        val_pair ==
          
          B10_val$metadata$
          interaction_pair[val_yes]
      )
    )
  }
  
  
  # Direct Max
  
  start <- proc.time()[["elapsed"]]
  
  direct_max_test <- pair_names[
    
    max.col(
      
      B10_test$Direct,
      
      ties.method = "first"
    )
  ]
  
  direct_max_val <- pair_names[
    
    max.col(
      
      B10_val$Direct[
        val_yes, , drop = FALSE
      ],
      
      ties.method = "first"
    )
  ]
  
  B10_models[["Direct Max"]] <-
    
    make_direct_model(
      
      direct_max_test,
      
      direct_max_val
    )
  
  classification_times["Direct Max"] <-
    
    proc.time()[["elapsed"]]-start
  
  
  # Direct KNN
  
  start <- proc.time()[["elapsed"]]
  
  direct_knn <- fit_knn(
    
    B10_train$Direct[
      train_yes, , drop = FALSE
    ],
    
    B10_train$metadata$
      interaction_pair[train_yes],
    
    B10_val$Direct[
      val_yes, , drop = FALSE
    ],
    
    B10_val$metadata$
      interaction_pair[val_yes]
  )
  
  B10_models[["Direct KNN"]] <-
    
    make_direct_model(
      
      predict_knn(
        
        direct_knn,
        
        B10_test$Direct
      ),
      
      predict_knn(
        
        direct_knn,
        
        B10_val$Direct[
          val_yes, , drop = FALSE
        ]
      )
    )
  
  B10_models[["Direct KNN"]]$model <-
    
    direct_knn
  
  classification_times["Direct KNN"] <-
    
    proc.time()[["elapsed"]]-start
  
  
  # ----------------------------------------------------------
  # 26.5 Accuracy table
  # ----------------------------------------------------------
  
  evaluate_model <- function(name, model) {
    
    correct_f <- actual$pred_f == actual$f
    
    correct_g <- actual$pred_g == actual$g
    
    predicted_type <- ifelse(
      
      model$interaction == "Yes",
      
      model$pair,
      
      "None"
    )
    
    correct_type <-
      
      predicted_type ==
      actual$interaction_pair
    
    correct_pair <-
      
      model$pair ==
      actual$interaction_pair
    
    data.frame(
      
      method = name,
      
      validation_pair_accuracy =
        
        100*model$validation_pair_accuracy,
      
      X1_accuracy =
        100*mean(correct_f),
      
      X2_accuracy =
        100*mean(correct_g),
      
      both_main =
        100*mean(correct_f & correct_g),
      
      interaction_accuracy =
        
        100*mean(
          
          model$interaction ==
            actual$interaction
        ),
      
      interaction_X1_accuracy =
        
        100*mean(
          
          model$pred_h[test_yes] ==
            
            actual$h[test_yes]
        ),
      
      interaction_X2_accuracy =
        
        100*mean(
          
          model$pred_k[test_yes] ==
            
            actual$k[test_yes]
        ),
      
      interaction_pair_ungated =
        
        100*mean(correct_pair[test_yes]),
      
      interaction_pair_gated =
        
        100*mean(correct_type[test_yes]),
      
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
        ),
      
      classification_seconds =
        
        unname(classification_times[name])
    )
  }
  
  
  B10_accuracy_table <- do.call(
    
    rbind,
    
    lapply(
      
      names(B10_models),
      
      function(name) {
        
        evaluate_model(
          
          name,
          
          B10_models[[name]]
        )
      }
    )
  )
  
  rownames(B10_accuracy_table) <- NULL
  
  
  B10_compact_table <- B10_accuracy_table[, c(
    
    "method",
    
    "validation_pair_accuracy",
    
    "X1_accuracy",
    
    "X2_accuracy",
    
    "interaction_accuracy",
    
    "interaction_X1_accuracy",
    
    "interaction_X2_accuracy",
    
    "interaction_pair_ungated",
    
    "complete_structure"
  )]
  
  
  # ----------------------------------------------------------
  # 26.6 Validation-selected winner
  # ----------------------------------------------------------
  
  PS_rows <- which(
    
    B10_accuracy_table$method %in%
      
      names(specs)
  )
  
  best_row <- PS_rows[
    
    which.max(
      
      B10_accuracy_table$
        validation_pair_accuracy[PS_rows]
    )
  ]
  
  B10_best_name <-
    
    B10_accuracy_table$method[best_row]
  
  
  # ----------------------------------------------------------
  # 26.7 Interaction family results
  # ----------------------------------------------------------
  
  B10_type_table <- data.frame(
    
    interaction_pair = sort(unique(
      
      actual$interaction_pair[test_yes]
    ))
  )
  
  
  for (name in names(B10_models)) {
    
    correct <-
      
      B10_models[[name]]$pair ==
      
      actual$interaction_pair
    
    B10_type_table[[name]] <- vapply(
      
      B10_type_table$interaction_pair,
      
      function(pair) {
        
        selected <- test_yes &
          
          actual$interaction_pair == pair
        
        100*mean(correct[selected])
      },
      
      numeric(1)
    )
  }
  
  
  # ----------------------------------------------------------
  # 26.8 Sinusoidal subgroup analysis
  # ----------------------------------------------------------
  
  has_sinusoidal <- test_yes & (
    
    actual$h == "Sinusoidal" |
      
      actual$k == "Sinusoidal"
  )
  
  no_sinusoidal <- test_yes &
    
    !has_sinusoidal
  
  
  B10_group_table <- do.call(
    
    rbind,
    
    lapply(
      
      names(B10_models),
      
      function(name) {
        
        correct <-
          
          B10_models[[name]]$pair ==
          
          actual$interaction_pair
        
        data.frame(
          
          method = name,
          
          contains_sinusoidal =
            
            100*mean(correct[has_sinusoidal]),
          
          no_sinusoidal =
            
            100*mean(correct[no_sinusoidal])
        )
      }
    )
  )
  
  
  # ----------------------------------------------------------
  # 26.9 Controlled paired comparisons
  # ----------------------------------------------------------
  
  comparisons <- list(
    
    c(
      
      "1-term step 1",
      
      "1-term step 0.5",
      
      "Single-term resolution"
    ),
    
    c(
      
      "1-term step 0.5",
      
      "1-term step 0.25",
      
      "Single-term resolution"
    ),
    
    c(
      
      "3-term step 1 spacing 1",
      
      "3-term step 0.5 spacing 1",
      
      "Triple resolution"
    ),
    
    c(
      
      "3-term step 0.5 spacing 0.5",
      
      "3-term step 0.25 spacing 0.5",
      
      "Triple resolution"
    ),
    
    c(
      
      "3-term step 0.5 spacing 1",
      
      "3-term step 0.5 spacing 0.5",
      
      "Basis spacing"
    ),
    
    c(
      
      "3-term step 0.25 spacing 0.5",
      
      "3-term step 0.25 spacing 0.25",
      
      "Basis spacing"
    ),
    
    c(
      
      "1-term step 1",
      
      "3-term step 1 spacing 1",
      
      "Term count"
    ),
    
    c(
      
      "1-term step 0.5",
      
      "3-term step 0.5 spacing 0.5",
      
      "Term count"
    ),
    
    c(
      
      "1-term step 0.25",
      
      "3-term step 0.25 spacing 0.25",
      
      "Term count"
    )
  )
  
  
  B10_paired_table <- do.call(
    
    rbind,
    
    lapply(
      
      comparisons,
      
      function(comparison) {
        
        reference <- comparison[1]
        
        candidate <- comparison[2]
        
        A <-
          
          B10_models[[candidate]]$pair[
            test_yes
          ] ==
          
          actual$interaction_pair[test_yes]
        
        B <-
          
          B10_models[[reference]]$pair[
            test_yes
          ] ==
          
          actual$interaction_pair[test_yes]
        
        wins <- sum(A & !B)
        
        losses <- sum(!A & B)
        
        p <- if (wins+losses == 0) {
          
          1
          
        } else {
          
          binom.test(
            
            wins,
            
            wins+losses,
            
            p = 0.5
          )$p.value
        }
        
        data.frame(
          
          comparison_type = comparison[3],
          
          reference = reference,
          
          candidate = candidate,
          
          gain_pp =
            100*(mean(A)-mean(B)),
          
          wins = wins,
          
          losses = losses,
          
          p_value = p
        )
      }
    )
  )
  
  B10_paired_table$p_adjusted <- p.adjust(
    
    B10_paired_table$p_value,
    
    method = "holm"
  )
  
  
  # ----------------------------------------------------------
  # 26.10 Interaction magnitude diagnostics
  # ----------------------------------------------------------
  
  B10_magnitude_table <- do.call(
    
    rbind,
    
    lapply(
      
      names(specs),
      
      function(name) {
        
        score <- B10_test$PS[[name]]$magnitude
        
        data.frame(
          
          method = name,
          
          mean_positive =
            mean(score[test_yes]),
          
          mean_negative =
            mean(score[test_no]),
          
          q05_positive = unname(
            
            quantile(score[test_yes], 0.05)
          ),
          
          q95_negative = unname(
            
            quantile(score[test_no], 0.95)
          )
        )
      }
    )
  )
  
  
  # ----------------------------------------------------------
  # 26.11 Numerical stability
  # ----------------------------------------------------------
  
  diagnostics <- rbind(
    
    B10_train$diagnostics,
    
    B10_val$diagnostics,
    
    B10_test$diagnostics
  )
  
  
  B10_numerical_table <- do.call(
    
    rbind,
    
    lapply(
      
      unique(diagnostics$surface),
      
      function(name) {
        
        d <- diagnostics[
          diagnostics$surface == name,
          , drop = FALSE
        ]
        
        verified <- d$max_error[
          is.finite(d$max_error)
        ]
        
        data.frame(
          
          surface = name,
          
          cells = sum(d$cells),
          
          QR_fallbacks =
            sum(d$fallback),
          
          fallback_pct =
            
            100*sum(d$fallback)/
            sum(d$cells),
          
          maximum_verified_error =
            
            if (length(verified) > 0) {
              
              max(verified)
              
            } else {
              
              NA_real_
            },
          
          minimum_nested_difference =
            
            min(d$minimum_nested_difference)
        )
      }
    )
  )
  
  
  # ----------------------------------------------------------
  # 26.12 Real wall-clock timing
  # ----------------------------------------------------------
  
  total_wall_timings <-
    
    B10_train$wall_timings+
    
    B10_val$wall_timings+
    
    B10_test$wall_timings
  
  B10_timing_table <- data.frame(
    
    stage = c(
      
      "Main calibration",
      
      names(total_wall_timings)
    ),
    
    wall_seconds = c(
      
      calibration_seconds,
      
      as.numeric(total_wall_timings)
    )
  )
  
  B10_timing_table$hours <-
    
    B10_timing_table$wall_seconds/3600
  
  
  # Summed elapsed worker times are separate
  # from real parallel wall-clock times.
  
  total_worker_timings <-
    
    B10_train$worker_timings+
    
    B10_val$worker_timings+
    
    B10_test$worker_timings
  
  B10_worker_timing_table <- data.frame(
    
    stage = names(total_worker_timings),
    
    summed_worker_seconds =
      
      as.numeric(total_worker_timings),
    
    worker_seconds_per_dataset =
      
      as.numeric(total_worker_timings)/
      total_structural_N
  )
  
  
  B10_parallel_efficiency <- data.frame(
    
    workers_in_current_session = workers,
    
    summed_worker_seconds =
      
      sum(total_worker_timings),
    
    parallel_wall_seconds =
      
      unname(
        total_wall_timings["ParallelScan"]
      ),
    
    worker_time_to_wall_ratio =
      
      sum(total_worker_timings)/
      
      unname(
        total_wall_timings["ParallelScan"]
      )
  )
  
  
  # ----------------------------------------------------------
  # 26.13 Save full fitted models and results
  # ----------------------------------------------------------
  
  B10_results <- list(
    
    train = B10_train,
    
    validation = B10_val,
    
    test = B10_test,
    
    templates = templates,
    
    specifications = specs,
    
    main_model1 = main_model1,
    
    main_model2 = main_model2,
    
    models = B10_models,
    
    selected_method = B10_best_name,
    
    accuracy = B10_accuracy_table,
    
    interaction_types = B10_type_table,
    
    groups = B10_group_table,
    
    paired = B10_paired_table,
    
    magnitude = B10_magnitude_table,
    
    numerical = B10_numerical_table,
    
    wall_timings = B10_timing_table,
    
    worker_timings = B10_worker_timing_table
  )
  
  
  atomic_save(
    
    B10_results,
    
    file.path(
      
      output_dir,
      
      "B10_results.rds"
    )
  )
  
  
  # ----------------------------------------------------------
  # 26.14 Print benchmark results
  # ----------------------------------------------------------
  
  cat("\n========================================\n")
  
  cat("B10 PARALLEL ACCURACY RESULTS\n")
  
  cat("========================================\n\n")
  
  print(
    
    B10_compact_table,
    
    row.names = FALSE,
    
    digits = 5
  )
  
  
  cat("\nVALIDATION-SELECTED WINNER\n")
  
  cat(B10_best_name, "\n\n")
  
  print(
    
    B10_accuracy_table[best_row, ],
    
    row.names = FALSE
  )
  
  
  cat("\nINTERACTION FAMILY RESULTS\n\n")
  
  print(
    
    B10_type_table,
    
    row.names = FALSE,
    
    digits = 5
  )
  
  
  cat("\nSINUSOIDAL VS NON-SINUSOIDAL\n\n")
  
  print(
    
    B10_group_table,
    
    row.names = FALSE,
    
    digits = 5
  )
  
  
  cat("\nPAIRED COMPARISONS\n\n")
  
  print(
    
    B10_paired_table,
    
    row.names = FALSE,
    
    digits = 5
  )
  
  
  cat("\nINTERACTION MAGNITUDE\n\n")
  
  print(
    
    B10_magnitude_table,
    
    row.names = FALSE,
    
    digits = 5
  )
  
  
  cat("\nNUMERICAL STABILITY\n\n")
  
  print(
    
    B10_numerical_table,
    
    row.names = FALSE
  )
  
  
  cat("\nWALL-CLOCK TIMINGS\n\n")
  
  print(
    
    B10_timing_table,
    
    row.names = FALSE
  )
  
  
  cat("\nSUMMED WORKER TIMINGS\n\n")
  
  print(
    
    B10_worker_timing_table,
    
    row.names = FALSE
  )
  
  
  cat("\nPARALLEL COMPUTATION DIAGNOSTIC\n\n")
  
  print(
    
    B10_parallel_efficiency,
    
    row.names = FALSE
  )
  
  
  cat("\n========================================\n")
  
  cat("B10 PARALLEL COMPLETED\n")
  
  cat("========================================\n")
  
  cat("\nOutput directory:", output_dir, "\n")
  
  cat("\nCurrent session execution time:\n")
  
  print(Sys.time()-B10_start)
}