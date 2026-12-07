# ============================================================
# POWERSCAN D6
#
# CORRECTED COEFFICIENT DIVERSITY EXPERIMENT
#
# 5000 DISTINCT training equations PER FAMILY
# 25000 distinct training equations in total
#
# Seen and unseen coefficient evaluation
# Four anomaly detectors
# Original and standardised fingerprints
#
# Standalone / Parallel / Resumable
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)
library(splines)

D6_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

D6_cfg <- list(
  
  # DISTINCT EQUATIONS PER FAMILY
  train_coef_N = 5000L,
  
  # OBSERVATIONS PER DATASET
  n = 400L,
  
  # Two independent normal datasets per training equation
  reference_reps = 2L,
  
  # Distinct calibration equations per family
  calibration_coef_N = 500L,
  
  # Distinct testing equations per family
  test_coef_N = 500L,
  
  coef_sd = 2000 / 3,
  coef_limit = 2000,
  
  strengths = c(0.5, 1.5),
  correlations = c(0, 0.4, 0.8),
  
  noise = 0.5,
  scale_mode = "fixed",
  
  powers = -10:10,
  
  alpha = 0.05,
  k = 5L,
  shrinkage = 0.1,
  
  workers = 4L,
  seed = 6061L,
  
  save_banks = TRUE,
  resume = TRUE,
  
  cache_dir = "PowerScan_D6_cache"
)

stopifnot(
  D6_cfg$reference_reps == 2L,
  
  D6_cfg$calibration_coef_N +
    D6_cfg$test_coef_N <=
    D6_cfg$train_coef_N
)

dir.create(
  D6_cfg$cache_dir,
  showWarnings = FALSE
)

D6_cfg$cache_dir <- normalizePath(
  D6_cfg$cache_dir
)

# Optional fast exact nearest-neighbour search.
# The script also works without RANN.

D6_has_RANN <- requireNamespace(
  "RANN",
  quietly = TRUE
)

if (!D6_has_RANN) {
  
  cat(
    "RANN not installed.",
    "Using exact batched matrix distances.\n"
  )
}

# ============================================================
# 2. MODEL FAMILIES
# ============================================================

D6_families <- c(
  "Linear",
  "Quadratic",
  "Logarithmic",
  "Inverse",
  "Sinusoidal"
)

D6_mechanisms <- c(
  "Additive_Linear",
  "Additive_Quadratic",
  "Multiplicative"
)

D6_design <- expand.grid(
  family = D6_families,
  mechanism = D6_mechanisms,
  strength = D6_cfg$strengths,
  stringsAsFactors = FALSE
)

D6_design$id <- seq_len(
  nrow(D6_design)
)

# ============================================================
# 3. GENERATE DISTINCT COEFFICIENT CONFIGURATIONS
#
# All underlying random coefficients follow
# a truncated N(0, (2000/3)^2).
#
# Training IDs:     1 - 5000
# Calibration IDs:  5001 - 5500
# Unseen test IDs:  5501 - 6000
#
# These IDs apply separately to EACH family.
# ============================================================

set.seed(D6_cfg$seed)

D6_draw_coef <- function(N) {
  
  lower <- pnorm(
    -D6_cfg$coef_limit,
    sd = D6_cfg$coef_sd
  )
  
  upper <- pnorm(
    D6_cfg$coef_limit,
    sd = D6_cfg$coef_sd
  )
  
  qnorm(
    
    runif(N, lower, upper),
    
    mean = 0,
    
    sd = D6_cfg$coef_sd
  )
}

D6_total_coef_per_family <-
  
  D6_cfg$train_coef_N +
  
  D6_cfg$calibration_coef_N +
  
  D6_cfg$test_coef_N

D6_coef_bank <- expand.grid(
  
  family = D6_families,
  
  coef_id = seq_len(
    D6_total_coef_per_family
  ),
  
  stringsAsFactors = FALSE
)

for (nm in c("a", "b", "c", "d")) {
  
  D6_coef_bank[[nm]] <- D6_draw_coef(
    nrow(D6_coef_bank)
  )
}

# Preserve the D3 shape parameter transformations.

D6_coef_bank$shift <- 0.5 * exp(
  0.5 * D6_coef_bank$c /
    D6_cfg$coef_sd
)

D6_coef_bank$frequency <- 2 * exp(
  0.5 * D6_coef_bank$c /
    D6_cfg$coef_sd
)

D6_coef_bank$phase <- pi *
  D6_coef_bank$d /
  (3 * D6_cfg$coef_sd)

D6_coef_bank$role <- ifelse(
  
  D6_coef_bank$coef_id <=
    D6_cfg$train_coef_N,
  
  "Training",
  
  ifelse(
    
    D6_coef_bank$coef_id <=
      D6_cfg$train_coef_N +
      D6_cfg$calibration_coef_N,
    
    "Unseen_Calibration",
    
    "Unseen_Test"
  )
)

# ============================================================
# 4. ORIGINAL REGRESSION EQUATIONS
# ============================================================

D6_function <- function(x, model) {
  
  a <- model$a
  b <- model$b
  c <- model$c
  
  switch(
    
    model$family,
    
    Linear =
      a + b*x,
    
    Quadratic =
      a + b*x + c*x^2,
    
    Logarithmic =
      a + b*log(x + model$shift),
    
    Inverse =
      a + b/(x + model$shift),
    
    Sinusoidal =
      a + b*sin(
        model$frequency*x +
          model$phase
      )
  )
}

# Verify distinct actual parameter configurations.

D6_parameter_columns <- list(
  
  Linear = c("a", "b"),
  
  Quadratic = c("a", "b", "c"),
  
  Logarithmic = c("a", "b", "shift"),
  
  Inverse = c("a", "b", "shift"),
  
  Sinusoidal = c(
    "a", "b", "frequency", "phase"
  )
)

for (family_name in D6_families) {
  
  B <- D6_coef_bank[
    D6_coef_bank$family == family_name,
    D6_parameter_columns[[family_name]],
    drop = FALSE
  ]
  
  stopifnot(
    anyDuplicated(B) == 0L
  )
}

# ============================================================
# 5. POPULATION SIGNAL CHARACTERISTICS
#
# Numerical approximation using a dense grid.
# ============================================================

D6_grid <- seq(
  0.5,
  6,
  length.out = 2048
)

D6_signal_stats <- vapply(
  
  seq_len(nrow(D6_coef_bank)),
  
  function(i) {
    
    f <- D6_function(
      D6_grid,
      as.list(D6_coef_bank[i, ])
    )
    
    c(
      mean(f),
      sqrt(mean((f-mean(f))^2))
    )
  },
  
  numeric(2)
)

D6_coef_bank$signal_mean <-
  D6_signal_stats[1, ]

D6_coef_bank$signal_sd <-
  D6_signal_stats[2, ]

stopifnot(
  all(D6_coef_bank$signal_sd > 0)
)

rm(D6_signal_stats)

# ============================================================
# 6. EXPERIMENTAL SIZE
# ============================================================

D6_datasets_per_group <-
  
  D6_cfg$train_coef_N *
  D6_cfg$reference_reps +
  
  2 * D6_cfg$calibration_coef_N +
  
  2 * D6_cfg$test_coef_N *
  length(D6_cfg$correlations)

D6_total_datasets <-
  
  nrow(D6_design) *
  D6_datasets_per_group

cat("\n========================================\n")
cat("D6 EXPERIMENTAL DESIGN\n")
cat("========================================\n\n")

print(
  table(
    D6_coef_bank$family,
    D6_coef_bank$role
  )
)

cat(
  "\nTraining equations:",
  sum(D6_coef_bank$role == "Training")
)

cat(
  "\nTotal distinct equations:",
  nrow(D6_coef_bank)
)

cat(
  "\nObservations per dataset:",
  D6_cfg$n
)

cat(
  "\nExperimental groups:",
  nrow(D6_design)
)

cat(
  "\nTotal simulated datasets:",
  format(D6_total_datasets, big.mark = ",")
)

cat(
  "\nTotal simulated observations:",
  format(
    D6_total_datasets * D6_cfg$n,
    big.mark = ",",
    scientific = FALSE
  )
)

cat(
  "\nParallel workers:",
  D6_cfg$workers,
  "\n\n"
)

# ============================================================
# 7. DATA GENERATION
#
# Preserve D3:
# - Uniform X
# - Gaussian latent variable
# - Fixed absolute hidden-effect and noise scale
# - Three hidden-effect mechanisms
#
# rho = 0 means normal.
# The latent variable still exists.
# ============================================================

D6_generate <- function(
    model,
    mechanism,
    strength,
    rho
) {
  
  n <- D6_cfg$n
  
  u <- rnorm(n)
  v <- rnorm(n)
  
  x <- 0.5 + 5.5*pnorm(u)
  
  z <- rho*u +
    sqrt(1-rho^2)*v
  
  f <- D6_function(
    x,
    model
  )
  
  fs <- (
    
    f-model$signal_mean
    
  ) / model$signal_sd
  
  scale <- if (
    D6_cfg$scale_mode == "fixed"
  ) {
    
    D6_cfg$coef_sd
    
  } else {
    
    model$signal_sd
  }
  
  lambda <- strength*scale
  
  if (mechanism == "Additive_Linear") {
    
    hidden <- lambda*z
    
    m <- f + lambda*rho*u
    
  } else if (
    mechanism == "Additive_Quadratic"
  ) {
    
    hidden <-
      lambda*(z^2-1)/sqrt(2)
    
    m <- f +
      lambda*rho^2*(u^2-1)/sqrt(2)
    
  } else {
    
    hidden <- lambda*fs*z
    
    m <- f + lambda*fs*rho*u
  }
  
  y <- f + hidden +
    
    rnorm(
      n,
      sd = D6_cfg$noise*scale
    )
  
  list(
    
    x = x,
    y = y,
    fs = fs,
    
    true_distortion =
      max(0, 1-cor(f, m)^2),
    
    true_bias =
      sqrt(mean((m-f)^2))
  )
}

# ============================================================
# 8. MATRIX UTILITIES
# ============================================================

D6_unit <- function(x) {
  
  x <- x-mean(x)
  
  x/max(
    sqrt(sum(x^2)),
    1e-12
  )
}

D6_unit_columns <- function(X) {
  
  X <- sweep(
    as.matrix(X),
    2,
    colMeans(X),
    "-"
  )
  
  sweep(
    
    X,
    
    2,
    
    pmax(
      sqrt(colSums(X^2)),
      1e-12
    ),
    
    "/"
  )
}

D6_shape <- function(x) {
  
  x/max(
    sqrt(sum(x^2)),
    1e-12
  )
}

D6_cor_profile <- function(B, yc) {
  
  as.numeric(
    
    crossprod(
      D6_unit_columns(B),
      yc
    )
  )
}

# ============================================================
# 9. POWERSCAN BASIS
# ============================================================

D6_power_matrix <- function(x, powers) {
  
  lx <- log(x)
  
  B <- vapply(
    
    powers,
    
    function(p) {
      
      if (p == 0) {
        
        lx
        
      } else {
        
        expm1(p*lx)/p
      }
    },
    
    numeric(length(x))
  )
  
  D6_unit_columns(B)
}

# ============================================================
# 10. LEGENDRE BASIS
# ============================================================

D6_legendre <- function(x, degree = 21L) {
  
  t <- 2*(x-0.5)/5.5-1
  
  P <- matrix(
    0,
    length(x),
    degree+1L
  )
  
  P[, 1] <- 1
  P[, 2] <- t
  
  for (k in 2:degree) {
    
    P[, k+1L] <- (
      
      (2*k-1)*t*P[, k] -
        
        (k-1)*P[, k-1L]
      
    )/k
  }
  
  P[, -1, drop = FALSE]
}

# ============================================================
# 11. ALTERNATIVE BASES
# ============================================================

D6_chebyshev <- function(x) {
  
  t <- 2*(x-0.5)/5.5-1
  
  t <- pmin(pmax(t, -1), 1)
  
  cos(
    outer(acos(t), 1:21)
  )
}

D6_fourier <- function(x) {
  
  u <- (x-0.5)/5.5
  
  phase <- 2*pi*outer(
    u,
    1:10
  )
  
  cbind(
    u,
    sin(phase),
    cos(phase)
  )
}

D6_spline <- function(x) {
  
  u <- (x-0.5)/5.5
  
  splines::bs(
    
    u,
    
    knots = seq(
      0, 1,
      length.out = 20
    )[2:19],
    
    degree = 3,
    
    intercept = FALSE,
    
    Boundary.knots = c(0, 1)
  )
}

D6_gaussian <- function(x) {
  
  u <- (x-0.5)/5.5
  
  exp(
    
    -outer(
      
      u,
      
      seq(
        0, 1,
        length.out = 21
      ),
      
      "-"
      
    )^2 / (2*0.1^2)
  )
}

D6_bins <- function(x) {
  
  u <- (x-0.5)/5.5
  
  bins <- pmin(
    floor(u*21)+1L,
    21L
  )
  
  1*outer(
    bins,
    1:21,
    "=="
  )
}

# ============================================================
# 12. RESIDUAL DIAGNOSTICS
# ============================================================

D6_residual <- function(e, P) {
  
  z <- e-mean(e)
  
  z <- z/max(
    sqrt(mean(z^2)),
    1e-12
  )
  
  c(
    
    skewness = mean(z^3),
    
    kurtosis = mean(z^4)-3,
    
    MAE = mean(abs(z)),
    
    as.numeric(
      
      crossprod(
        P,
        D6_unit(e^2)
      )
    )
  )
}

# ============================================================
# 13. EXTRACT ALL D3 FINGERPRINTS
# ============================================================

D6_features <- function(d) {
  
  x <- d$x
  y <- d$y
  fs <- d$fs
  
  yc <- D6_unit(y)
  
  powers <- D6_cfg$powers
  
  extended <- seq(
    min(powers)-1,
    max(powers)+1
  )
  
  Zext <- D6_power_matrix(
    x,
    extended
  )
  
  Z <- Zext[
    ,
    match(powers, extended),
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # PowerScan 1
  # ----------------------------------------------------------
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  rank_profile <- as.numeric(
    
    crossprod(
      
      Z,
      
      D6_unit(rank(y))
    )
  )
  
  # ----------------------------------------------------------
  # PowerScan 3
  # ----------------------------------------------------------
  
  triple <- vapply(
    
    powers,
    
    function(p) {
      
      ids <- match(
        c(p, p-1, p+1),
        extended
      )
      
      decomposition <- qr(
        
        Zext[, ids, drop = FALSE],
        
        tol = 1e-10
      )
      
      Q <- qr.Q(decomposition)[
        
        ,
        
        seq_len(decomposition$rank),
        
        drop = FALSE
      ]
      
      sum(
        crossprod(Q, yc)^2
      )
    },
    
    numeric(1)
  )
  
  # ----------------------------------------------------------
  # PowerScan residual profile
  # ----------------------------------------------------------
  
  E <- matrix(
    
    yc,
    
    nrow = length(x),
    
    ncol = length(powers)
    
  ) - sweep(
    Z, 2, signed, "*"
  )
  
  E <- sweep(
    
    E,
    
    2,
    
    pmax(
      sqrt(colMeans(E^2)),
      1e-12
    ),
    
    "/"
  )
  
  residual_profile <- c(
    
    colMeans(abs(E)),
    
    colMeans(E^3),
    
    colMeans(E^4)-3
  )
  
  # ----------------------------------------------------------
  # Polynomial fingerprints
  # ----------------------------------------------------------
  
  L <- D6_unit_columns(
    D6_legendre(x)
  )
  
  poly21 <- as.numeric(
    crossprod(L, yc)
  )
  
  poly5 <- poly21[1:5]
  poly10 <- poly21[1:10]
  
  P <- L[, 1:5, drop = FALSE]
  
  polynomial_fit <- lm.fit(
    cbind(1, P),
    y
  )
  
  polynomial_R2 <- 1 -
    
    sum(polynomial_fit$residuals^2) /
    
    sum((y-mean(y))^2)
  
  pearson <- cor(x, y)
  
  spearman <- cor(
    rank(x),
    rank(y)
  )
  
  # ----------------------------------------------------------
  # Privileged oracle benchmarks
  # ----------------------------------------------------------
  
  oracle_base <- lm.fit(
    cbind(1, fs),
    y
  )
  
  oracle_extended <- lm.fit(
    cbind(1, fs, P),
    y
  )
  
  oracle_increment <- max(
    
    0,
    
    1-sum(oracle_extended$residuals^2) /
      
      max(
        
        sum(oracle_base$residuals^2),
        
        1e-12
      )
  )
  
  oracle <- c(
    
    oracle_increment,
    
    D6_residual(
      oracle_base$residuals,
      P
    )
  )
  
  oracle_fit <- c(
    
    oracle_base$coefficients[1],
    
    oracle_base$coefficients[2],
    
    log(
      max(
        sd(oracle_base$residuals),
        1e-12
      )
    ),
    
    oracle
  )
  
  # ----------------------------------------------------------
  # Return all 25 fingerprint methods
  # ----------------------------------------------------------
  
  list(
    
    Pearson = pearson,
    
    Spearman = spearman,
    
    Conventional3 = c(
      pearson,
      spearman,
      polynomial_R2
    ),
    
    Polynomial5 = poly5,
    
    Polynomial10 = poly10,
    
    Polynomial21 = poly21,
    
    Polynomial5_Shape =
      D6_shape(poly5),
    
    Polynomial21_Shape =
      D6_shape(poly21),
    
    Chebyshev21 =
      D6_cor_profile(
        D6_chebyshev(x), yc
      ),
    
    Fourier21 =
      D6_cor_profile(
        D6_fourier(x), yc
      ),
    
    Spline21 =
      D6_cor_profile(
        D6_spline(x), yc
      ),
    
    Gaussian21 =
      D6_cor_profile(
        D6_gaussian(x), yc
      ),
    
    Bins21 =
      D6_cor_profile(
        D6_bins(x), yc
      ),
    
    Residual5 =
      D6_residual(
        polynomial_fit$residuals,
        P
      ),
    
    Oracle = oracle,
    
    OracleFit = oracle_fit,
    
    PS1_Signed = signed,
    
    PS1_R2 = R2,
    
    PS1_RankY = rank_profile,
    
    PS1_Shape =
      D6_shape(signed),
    
    PS3_R2 = triple,
    
    PS3_Shape =
      D6_shape(triple),
    
    PS_MultiShape = c(
      
      D6_shape(signed),
      
      D6_shape(triple)
    ),
    
    PS_Residual = residual_profile,
    
    PS_All = c(
      
      signed,
      
      triple,
      
      residual_profile
    )
  )
}

# ============================================================
# 14. BUILD REFERENCE AND TEST METADATA
# ============================================================

D6_make_metadata <- function() {
  
  N_train <- D6_cfg$train_coef_N
  N_cal <- D6_cfg$calibration_coef_N
  N_test <- D6_cfg$test_coef_N
  
  train_ids <- seq_len(N_train)
  
  unseen_cal_ids <-
    N_train + seq_len(N_cal)
  
  unseen_test_ids <-
    N_train + N_cal + seq_len(N_test)
  
  # Seen calibration and seen test equations
  # are different subsets of the training bank.
  
  selected <- sample(
    
    train_ids,
    
    N_cal + N_test,
    
    replace = FALSE
  )
  
  seen_cal_ids <- selected[
    seq_len(N_cal)
  ]
  
  seen_test_ids <- selected[
    N_cal + seq_len(N_test)
  ]
  
  reference <- data.frame(
    
    coef_id = rep(
      
      train_ids,
      
      each = D6_cfg$reference_reps
    ),
    
    rho = 0,
    
    role = "Reference"
  )
  
  make_test <- function(ids, role) {
    
    M <- expand.grid(
      
      coef_id = ids,
      
      rho = D6_cfg$correlations,
      
      KEEP.OUT.ATTRS = FALSE
    )
    
    M$role <- role
    
    M
  }
  
  query <- rbind(
    
    data.frame(
      
      coef_id = seen_cal_ids,
      
      rho = 0,
      
      role = "Cal_Seen"
    ),
    
    data.frame(
      
      coef_id = unseen_cal_ids,
      
      rho = 0,
      
      role = "Cal_Unseen"
    ),
    
    make_test(
      seen_test_ids,
      "Test_Seen"
    ),
    
    make_test(
      unseen_test_ids,
      "Test_Unseen"
    )
  )
  
  stopifnot(
    
    all(seen_test_ids %in% train_ids),
    
    !any(unseen_test_ids %in% train_ids),
    
    !any(
      unseen_test_ids %in% unseen_cal_ids
    ),
    
    !any(
      seen_test_ids %in% seen_cal_ids
    )
  )
  
  list(
    
    reference = reference,
    
    query = query
  )
}

# ============================================================
# 15. GENERATE FINGERPRINT MATRICES
#
# Preallocate matrices.
# Do not retain the raw X and Y observations.
# ============================================================

D6_generate_bank <- function(
    models,
    metadata,
    specification
) {
  
  N <- nrow(metadata)
  
  output <- NULL
  
  truth <- matrix(
    NA_real_,
    N,
    2L
  )
  
  colnames(truth) <- c(
    "distortion",
    "bias"
  )
  
  model_indices <- match(
    
    metadata$coef_id,
    
    vapply(
      
      models,
      
      function(m) {
        as.integer(m$coef_id)
      },
      
      integer(1)
    )
  )
  
  stopifnot(
    !anyNA(model_indices)
  )
  
  for (i in seq_len(N)) {
    
    model <- models[[
      model_indices[i]
    ]]
    
    d <- D6_generate(
      
      model,
      
      specification$mechanism,
      
      specification$strength,
      
      metadata$rho[i]
    )
    
    features <- D6_features(d)
    
    if (i == 1L) {
      
      output <- lapply(
        
        features,
        
        function(v) {
          
          matrix(
            
            NA_real_,
            
            nrow = N,
            
            ncol = length(v)
          )
        }
      )
    }
    
    for (method in names(features)) {
      
      output[[method]][i, ] <-
        features[[method]]
    }
    
    truth[i, ] <- c(
      
      d$true_distortion,
      
      d$true_bias
    )
  }
  
  stopifnot(
    
    all(
      
      vapply(
        
        output,
        
        function(X) {
          all(is.finite(X))
        },
        
        logical(1)
      )
    )
  )
  
  list(
    
    features = output,
    
    metadata = metadata,
    
    truth = truth
  )
}

# ============================================================
# 16. PROFILE STANDARDISATION
#
# Each fingerprint is standardised across its
# own coordinates before entering the detector.
# ============================================================

D6_profile_methods <- c(
  
  "PS1_Signed",
  
  "PS1_R2",
  
  "PS1_RankY",
  
  "PS3_R2",
  
  "Polynomial5",
  
  "Polynomial10",
  
  "Polynomial21",
  
  "Chebyshev21",
  
  "Fourier21",
  
  "Spline21",
  
  "Gaussian21",
  
  "Bins21"
)

D6_profile_z <- function(X) {
  
  X <- as.matrix(X)
  
  if (ncol(X) == 1L) return(X)
  
  X <- sweep(
    
    X,
    
    1,
    
    rowMeans(X),
    
    "-"
  )
  
  s <- sqrt(
    
    rowSums(X^2) /
      
      (ncol(X)-1)
  )
  
  sweep(
    
    X,
    
    1,
    
    pmax(s, 1e-12),
    
    "/"
  )
}

# ============================================================
# 17. REFERENCE-BASED STANDARDISATION
#
# Learn feature means and SDs using ONLY
# normal training fingerprints.
# ============================================================

D6_fit_scale <- function(X) {
  
  spread <- apply(
    X,
    2,
    sd
  )
  
  spread[
    
    !is.finite(spread) |
      
      spread < 1e-8
    
  ] <- 1
  
  list(
    
    centre = colMeans(X),
    
    spread = spread
  )
}

D6_standardise <- function(X, fitted) {
  
  X <- sweep(
    
    X,
    
    2,
    
    fitted$centre,
    
    "-"
  )
  
  sweep(
    
    X,
    
    2,
    
    fitted$spread,
    
    "/"
  )
}

# ============================================================
# 18. EXACT NEAREST-NEIGHBOUR DISTANCES
#
# RANN if available.
# Otherwise bounded-memory exact matrix calculation.
#
# No supervised classifier.
# ============================================================

D6_nn_distance <- function(
    query,
    reference,
    k = 1L
) {
  
  k <- min(k, nrow(reference))
  
  if (requireNamespace(
    "RANN",
    quietly = TRUE
  )) {
    
    nearest <- RANN::nn2(
      
      data = reference,
      
      query = query,
      
      k = k,
      
      eps = 0
    )
    
    return(
      
      rowMeans(
        nearest$nn.dists
      ) / sqrt(ncol(reference))
    )
  }
  
  # Exact fallback.
  
  result <- numeric(
    nrow(query)
  )
  
  reference_norm <- rowSums(
    reference^2
  )
  
  batches <- split(
    
    seq_len(nrow(query)),
    
    ceiling(
      seq_len(nrow(query))/128
    )
  )
  
  for (ids in batches) {
    
    Q <- query[
      ids, ,
      drop = FALSE
    ]
    
    D2 <- outer(
      
      rowSums(Q^2),
      
      reference_norm,
      
      "+"
    ) - 2*tcrossprod(
      Q,
      reference
    )
    
    D2[D2 < 0] <- 0
    
    if (k == 1L) {
      
      result[ids] <- sqrt(
        
        apply(
          D2, 1, min
        )
      )
      
    } else {
      
      result[ids] <- apply(
        
        D2,
        
        1,
        
        function(v) {
          
          nearest <- sort(
            
            v,
            
            partial = k
            
          )[seq_len(k)]
          
          mean(
            sqrt(nearest)
          )
        }
      )
    }
  }
  
  result/sqrt(
    ncol(reference)
  )
}

# ============================================================
# 19. ALL FOUR ANOMALY DETECTORS
#
# Important:
# 5000 separate normal centres.
#
# With only 2 reference replicates per equation,
# individual centre SD estimates are unstable.
#
# Therefore estimate the common within-equation
# sampling variance using ALL 5000 reference pairs.
# ============================================================

D6_detector_scores <- function(
    reference,
    query,
    reference_meta,
    query_meta
) {
  
  d <- ncol(reference)
  
  # ----------------------------------------------------------
  # Global feature standardisation
  # ----------------------------------------------------------
  
  fitted <- D6_fit_scale(
    reference
  )
  
  R <- D6_standardise(
    reference,
    fitted
  )
  
  Q <- D6_standardise(
    query,
    fitted
  )
  
  # ----------------------------------------------------------
  # Detector 1: Pooled RMS
  # ----------------------------------------------------------
  
  pooled <- sqrt(
    rowMeans(Q^2)
  )
  
  # ----------------------------------------------------------
  # Detector 2: Nearest Standardised Centre
  #
  # Reference rows are arranged in consecutive
  # pairs belonging to the same equation.
  # ----------------------------------------------------------
  
  odd <- seq(
    1,
    nrow(reference),
    by = 2
  )
  
  even <- odd+1L
  
  stopifnot(
    
    all(
      
      reference_meta$coef_id[odd] ==
        
        reference_meta$coef_id[even]
    )
  )
  
  A <- reference[
    odd, ,
    drop = FALSE
  ]
  
  B <- reference[
    even, ,
    drop = FALSE
  ]
  
  centres <- (A+B)/2
  
  # Pooled within-equation SD
  
  within_sd <- sqrt(
    
    colMeans(
      (A-B)^2
    )/2
  )
  
  invalid <- !is.finite(within_sd) |
    within_sd < 1e-8
  
  within_sd[invalid] <-
    fitted$spread[invalid]
  
  within_fit <- list(
    
    centre = fitted$centre,
    
    spread = within_sd
  )
  
  Cw <- D6_standardise(
    centres,
    within_fit
  )
  
  Qw <- D6_standardise(
    query,
    within_fit
  )
  
  nearest_centre <- D6_nn_distance(
    
    Qw,
    
    Cw,
    
    k = 1L
  )
  
  # ----------------------------------------------------------
  # Detector 3: KNN anomaly detection
  #
  # All 10000 individual normal fingerprints.
  # ----------------------------------------------------------
  
  knn <- D6_nn_distance(
    
    Q,
    
    R,
    
    k = D6_cfg$k
  )
  
  # ----------------------------------------------------------
  # Detector 4: Regularised Mahalanobis
  # ----------------------------------------------------------
  
  covariance <- crossprod(R) /
    (nrow(R)-1)
  
  regularised <-
    
    (1-D6_cfg$shrinkage)*covariance +
    
    D6_cfg$shrinkage*diag(d)
  
  chol_R <- chol(
    regularised
  )
  
  whitened <- t(
    
    forwardsolve(
      
      t(chol_R),
      
      t(Q)
    )
  )
  
  mahalanobis <- sqrt(
    
    rowMeans(
      whitened^2
    )
  )
  
  # ----------------------------------------------------------
  # Additional coefficient-matched diagnostic
  #
  # Only for seen equations.
  # Receives privileged coefficient identity.
  # NOT included in the blind championship.
  # ----------------------------------------------------------
  
  matched <- rep(
    NA_real_,
    nrow(query)
  )
  
  centre_ids <-
    reference_meta$coef_id[odd]
  
  index <- match(
    
    query_meta$coef_id,
    
    centre_ids
  )
  
  known <- which(
    
    !is.na(index)
  )
  
  if (length(known) > 0) {
    
    difference <-
      
      Qw[
        known, ,
        drop = FALSE
      ] -
      
      Cw[
        index[known], ,
        drop = FALSE
      ]
    
    matched[known] <- sqrt(
      
      rowMeans(
        difference^2
      )
    )
  }
  
  list(
    
    Pooled_RMS = pooled,
    
    Nearest_Centre = nearest_centre,
    
    KNN = knn,
    
    Mahalanobis = mahalanobis,
    
    Matched = matched
  )
}

# ============================================================
# 20. THRESHOLD CALIBRATION
#
# Independent normal calibration only.
#
# Equivalent to:
# p = (1 + number of calibration scores >= s)
#     / (N_cal + 1)
# ============================================================

D6_threshold <- function(scores) {
  
  stopifnot(
    all(is.finite(scores))
  )
  
  k <- floor(
    
    D6_cfg$alpha *
      (length(scores)+1)
  )
  
  if (k < 1L) return(Inf)
  
  sort(
    
    scores,
    
    decreasing = TRUE
    
  )[k]
}

# ============================================================
# 21. CACHE UTILITIES
# ============================================================

D6_atomic_save <- function(object, path) {
  
  tmp <- paste0(
    path,
    ".tmp"
  )
  
  saveRDS(
    
    object,
    
    tmp,
    
    compress = FALSE
  )
  
  if (!file.rename(tmp, path)) {
    
    stop(
      "Could not save checkpoint: ",
      path
    )
  }
}

# ============================================================
# 22. GENERATE OR RELOAD EXPERIMENTAL BANK
# ============================================================

D6_get_banks <- function(specification) {
  
  path <- file.path(
    
    D6_cfg$cache_dir,
    
    sprintf(
      "bank_%03d.rds",
      specification$id
    )
  )
  
  models_df <- D6_coef_bank[
    
    D6_coef_bank$family ==
      specification$family,
    
  ]
  
  signature <- list(
    
    version = "D6_corrected_v1",
    
    configuration = D6_cfg,
    
    specification = specification,
    
    coefficients = models_df
  )
  
  if (
    D6_cfg$resume &&
    file.exists(path)
  ) {
    
    cached <- tryCatch(
      
      readRDS(path),
      
      error = function(e) NULL
    )
    
    if (
      
      !is.null(cached) &&
      
      identical(
        cached$signature,
        signature
      )
    ) {
      
      return(cached)
    }
  }
  
  models <- lapply(
    
    seq_len(nrow(models_df)),
    
    function(i) {
      
      as.list(
        models_df[i, ]
      )
    }
  )
  
  set.seed(
    
    D6_cfg$seed +
      
      10000L*specification$id
  )
  
  metadata <- D6_make_metadata()
  
  reference <- D6_generate_bank(
    
    models,
    
    metadata$reference,
    
    specification
  )
  
  query <- D6_generate_bank(
    
    models,
    
    metadata$query,
    
    specification
  )
  
  result <- list(
    
    signature = signature,
    
    reference = reference,
    
    query = query
  )
  
  if (D6_cfg$save_banks) {
    
    D6_atomic_save(
      result,
      path
    )
  }
  
  result
}

# ============================================================
# 23. EVALUATE THREE GENERALISATION PROTOCOLS
#
# Seen:
#   Calibrate using seen normal equations.
#   Test using seen equations.
#
# Unseen_Frozen:
#   Same threshold as Seen.
#   Test using entirely new equations.
#
# Unseen_Calibrated:
#   Calibrate using separate unseen normal equations.
#   Test using entirely new equations.
#
# Reference training bank is unchanged throughout.
# ============================================================

D6_evaluate <- function(
    scores,
    metadata,
    specification,
    method,
    representation,
    detector
) {
  
  protocols <- list(
    
    Seen = c(
      "Cal_Seen",
      "Test_Seen"
    ),
    
    Unseen_Frozen = c(
      "Cal_Seen",
      "Test_Unseen"
    ),
    
    Unseen_Calibrated = c(
      "Cal_Unseen",
      "Test_Unseen"
    )
  )
  
  if (detector == "Matched") {
    
    protocols <- protocols["Seen"]
  }
  
  do.call(
    
    rbind,
    
    lapply(
      
      names(protocols),
      
      function(protocol) {
        
        roles <- protocols[[protocol]]
        
        cal_ids <- which(
          
          metadata$role == roles[1]
        )
        
        test_ids <- which(
          
          metadata$role == roles[2]
        )
        
        threshold <- D6_threshold(
          
          scores[cal_ids]
        )
        
        test_scores <- scores[
          test_ids
        ]
        
        test_meta <- metadata[
          test_ids, ,
          drop = FALSE
        ]
        
        detected <- test_scores >
          threshold
        
        do.call(
          
          rbind,
          
          lapply(
            
            D6_cfg$correlations,
            
            function(rho) {
              
              ids <- which(
                test_meta$rho == rho
              )
              
              data.frame(
                
                group = specification$id,
                
                family =
                  specification$family,
                
                mechanism =
                  specification$mechanism,
                
                strength =
                  specification$strength,
                
                protocol = protocol,
                
                method = method,
                
                representation =
                  representation,
                
                detector = detector,
                
                rho = rho,
                
                N = length(ids),
                
                hits = sum(
                  detected[ids]
                ),
                
                mean_score = mean(
                  test_scores[ids]
                ),
                
                threshold = threshold
              )
            }
          )
        )
      }
    )
  )
}

# ============================================================
# 24. RUN ONE EXPERIMENTAL GROUP
# ============================================================

D6_run_group <- function(specification) {
  
  banks <- D6_get_banks(
    specification
  )
  
  path <- file.path(
    
    D6_cfg$cache_dir,
    
    sprintf(
      "result_%03d.rds",
      specification$id
    )
  )
  
  if (
    
    D6_cfg$resume &&
    
    file.exists(path)
  ) {
    
    previous <- tryCatch(
      
      readRDS(path),
      
      error = function(e) NULL
    )
    
    if (
      
      !is.null(previous) &&
      
      identical(
        
        previous$signature,
        
        banks$signature
      )
    ) {
      
      return(
        previous$summary
      )
    }
  }
  
  methods <- names(
    banks$reference$features
  )
  
  output <- list()
  score_store <- list()
  
  counter <- 0L
  
  for (method in methods) {
    
    representations <- "Original"
    
    if (
      method %in% D6_profile_methods
    ) {
      
      representations <- c(
        
        "Original",
        
        "Profile_Z"
      )
    }
    
    for (
      representation in representations
    ) {
      
      reference <-
        
        banks$reference$
        features[[method]]
      
      query <-
        
        banks$query$
        features[[method]]
      
      if (
        representation == "Profile_Z"
      ) {
        
        reference <- D6_profile_z(
          reference
        )
        
        query <- D6_profile_z(
          query
        )
      }
      
      scores <- D6_detector_scores(
        
        reference,
        
        query,
        
        banks$reference$metadata,
        
        banks$query$metadata
      )
      
      for (detector in names(scores)) {
        
        counter <- counter+1L
        
        output[[counter]] <- D6_evaluate(
          
          scores[[detector]],
          
          banks$query$metadata,
          
          specification,
          
          method,
          
          representation,
          
          detector
        )
        
        key <- paste(
          
          method,
          
          representation,
          
          detector,
          
          sep = "__"
        )
        
        score_store[[key]] <-
          
          scores[[detector]]
      }
    }
  }
  
  summary <- do.call(
    rbind,
    output
  )
  
  D6_atomic_save(
    
    list(
      
      signature = banks$signature,
      
      summary = summary,
      
      query_metadata =
        banks$query$metadata,
      
      truth =
        banks$query$truth,
      
      anomaly_scores = score_store
    ),
    
    path
  )
  
  summary
}

# ============================================================
# 25. PARALLEL EXECUTION
# ============================================================

D6_run <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(D6_design)),
    
    function(i) {
      
      as.list(
        D6_design[i, ]
      )
    }
  )
  
  if (D6_cfg$workers == 1L) {
    
    return(
      
      lapply(
        jobs,
        D6_run_group
      )
    )
  }
  
  cl <- makePSOCKcluster(
    D6_cfg$workers
  )
  
  on.exit(
    
    stopCluster(cl),
    
    add = TRUE
  )
  
  # Export only the required D6 objects.
  
  clusterExport(
    
    cl,
    
    varlist = c(
      
      "D6_cfg",
      
      "D6_coef_bank",
      
      "D6_profile_methods",
      
      "D6_function",
      
      "D6_generate",
      
      "D6_unit",
      
      "D6_unit_columns",
      
      "D6_shape",
      
      "D6_cor_profile",
      
      "D6_power_matrix",
      
      "D6_legendre",
      
      "D6_chebyshev",
      
      "D6_fourier",
      
      "D6_spline",
      
      "D6_gaussian",
      
      "D6_bins",
      
      "D6_residual",
      
      "D6_features",
      
      "D6_make_metadata",
      
      "D6_generate_bank",
      
      "D6_profile_z",
      
      "D6_fit_scale",
      
      "D6_standardise",
      
      "D6_nn_distance",
      
      "D6_detector_scores",
      
      "D6_threshold",
      
      "D6_atomic_save",
      
      "D6_get_banks",
      
      "D6_evaluate",
      
      "D6_run_group"
    ),
    
    envir = .GlobalEnv
  )
  
  results <- vector(
    
    "list",
    
    length(jobs)
  )
  
  batches <- split(
    
    seq_along(jobs),
    
    ceiling(
      
      seq_along(jobs) /
        D6_cfg$workers
    )
  )
  
  for (ids in batches) {
    
    results[ids] <- parLapplyLB(
      
      cl,
      
      jobs[ids],
      
      D6_run_group
    )
    
    cat(
      
      "Completed groups:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        
        as.numeric(
          
          difftime(
            
            Sys.time(),
            
            D6_start,
            
            units = "mins"
          )
        ),
        
        2
      ),
      
      "\n"
    )
    
    gc(verbose = FALSE)
  }
  
  results
}

D6_raw <- D6_run()

D6_scores <- do.call(
  
  rbind,
  
  D6_raw
)

rownames(D6_scores) <- NULL

# ============================================================
# 26. PERFORMANCE SUMMARY
#
# Always report sensitivity AND false positives.
# Rank using balanced accuracy.
# ============================================================

D6_summarise <- function(data, fields) {
  
  grouping <- do.call(
    
    interaction,
    
    c(
      
      unname(
        as.list(data[fields])
      ),
      
      list(drop = TRUE)
    )
  )
  
  result <- do.call(
    
    rbind,
    
    lapply(
      
      split(data, grouping),
      
      function(d) {
        
        rate <- function(rho) {
          
          ids <- d$rho == rho
          
          100*sum(d$hits[ids]) /
            
            sum(d$N[ids])
        }
        
        FP <- rate(0)
        
        TPR04 <- rate(0.4)
        
        TPR08 <- rate(0.8)
        
        TPR <- mean(
          c(TPR04, TPR08)
        )
        
        cbind(
          
          d[
            1,
            fields,
            drop = FALSE
          ],
          
          data.frame(
            
            False_positive_pct = FP,
            
            Rho_04_pct = TPR04,
            
            Rho_08_pct = TPR08,
            
            Mean_positive_pct = TPR,
            
            Specificity_pct = 100-FP,
            
            Balanced_accuracy_pct =
              
              (TPR+100-FP)/2,
            
            Youden_pp = TPR-FP
          )
        )
      }
    )
  )
  
  rownames(result) <- NULL
  
  result
}

D6_fields <- c(
  
  "protocol",
  
  "method",
  
  "representation",
  
  "detector"
)

D6_detection <- D6_summarise(
  
  D6_scores,
  
  D6_fields
)

D6_detection <- D6_detection[
  
  order(
    
    D6_detection$protocol,
    
    -D6_detection$Balanced_accuracy_pct
  ),
  
]

# ============================================================
# 27. REMOVE PRIVILEGED BENCHMARKS
#
# Oracle and Matched are reported separately.
# ============================================================

D6_nonoracle <- D6_detection[
  
  !D6_detection$method %in%
    c("Oracle", "OracleFit") &
    
    D6_detection$detector != "Matched",
  
]

D6_privileged <- D6_detection[
  
  D6_detection$method %in%
    c("Oracle", "OracleFit") |
    
    D6_detection$detector == "Matched",
  
]

# ============================================================
# 28. THREE CHAMPIONSHIPS
# ============================================================

D6_seen <- subset(
  
  D6_nonoracle,
  
  protocol == "Seen"
)

D6_unseen_frozen <- subset(
  
  D6_nonoracle,
  
  protocol == "Unseen_Frozen"
)

D6_unseen_calibrated <- subset(
  
  D6_nonoracle,
  
  protocol == "Unseen_Calibrated"
)

# ============================================================
# 29. PS1 CHAMPIONSHIP
# ============================================================

D6_PS1 <- subset(
  
  D6_detection,
  
  method %in% c(
    "PS1_Signed",
    "PS1_R2"
  )
)

D6_PS1_original <- subset(
  
  D6_PS1,
  
  representation == "Original"
)

# ============================================================
# 30. PERFORMANCE BY FUNCTION FAMILY
# ============================================================

D6_family <- D6_summarise(
  
  D6_scores,
  
  c(
    D6_fields,
    "family"
  )
)

# ============================================================
# 31. PERFORMANCE BY LATENT MECHANISM
# ============================================================

D6_mechanism <- D6_summarise(
  
  D6_scores,
  
  c(
    D6_fields,
    "mechanism"
  )
)

# ============================================================
# 32. PERFORMANCE BY HIDDEN-EFFECT STRENGTH
# ============================================================

D6_strength <- D6_summarise(
  
  D6_scores,
  
  c(
    D6_fields,
    "strength"
  )
)

# ============================================================
# 33. DIRECT COMPARISON OF THE THREE PROTOCOLS
# ============================================================

D6_generalisation <- reshape(
  
  D6_nonoracle[
    
    ,
    
    c(
      
      "method",
      
      "representation",
      
      "detector",
      
      "protocol",
      
      "False_positive_pct",
      
      "Mean_positive_pct",
      
      "Balanced_accuracy_pct"
    )
  ],
  
  idvar = c(
    
    "method",
    
    "representation",
    
    "detector"
  ),
  
  timevar = "protocol",
  
  direction = "wide"
)

D6_generalisation$Frozen_BA_loss_pp <-
  
  D6_generalisation$
  Balanced_accuracy_pct.Seen -
  
  D6_generalisation$
  Balanced_accuracy_pct.Unseen_Frozen

D6_generalisation$Calibration_gain_pp <-
  
  D6_generalisation$
  Balanced_accuracy_pct.Unseen_Calibrated -
  
  D6_generalisation$
  Balanced_accuracy_pct.Unseen_Frozen

# ============================================================
# 34. STANDARDISATION EFFECT
# ============================================================

D6_original <- subset(
  
  D6_nonoracle,
  
  representation == "Original"
)

D6_standardised <- subset(
  
  D6_nonoracle,
  
  representation == "Profile_Z"
)

D6_standardisation <- merge(
  
  D6_original[
    
    ,
    
    c(
      
      "method",
      
      "detector",
      
      "protocol",
      
      "Mean_positive_pct",
      
      "False_positive_pct",
      
      "Balanced_accuracy_pct"
    )
  ],
  
  D6_standardised[
    
    ,
    
    c(
      
      "method",
      
      "detector",
      
      "protocol",
      
      "Mean_positive_pct",
      
      "False_positive_pct",
      
      "Balanced_accuracy_pct"
    )
  ],
  
  by = c(
    
    "method",
    
    "detector",
    
    "protocol"
  ),
  
  suffixes = c(
    
    "_Original",
    
    "_Standardised"
  )
)

D6_standardisation$BA_gain_pp <-
  
  D6_standardisation$
  Balanced_accuracy_pct_Standardised -
  
  D6_standardisation$
  Balanced_accuracy_pct_Original

# ============================================================
# 35. VERIFY THE ACTUAL TEST DESIGN
# ============================================================

stopifnot(
  
  all(
    
    table(
      
      D6_coef_bank$family[
        D6_coef_bank$role == "Training"
      ]
      
    ) == D6_cfg$train_coef_N
  )
)

cat(
  "\nVERIFIED:",
  D6_cfg$train_coef_N,
  "distinct training equations per family.\n"
)

cat(
  "VERIFIED:",
  "Seen test coefficients are in training.\n"
)

cat(
  "VERIFIED:",
  "Unseen test coefficients are excluded",
  "from training and calibration.\n"
)

# ============================================================
# 36. SAVE FINAL RESULTS
# ============================================================

D6_atomic_save(
  
  list(
    
    configuration = D6_cfg,
    
    coefficients = D6_coef_bank,
    
    design = D6_design,
    
    scores = D6_scores,
    
    detection = D6_detection,
    
    nonoracle = D6_nonoracle,
    
    privileged = D6_privileged,
    
    seen = D6_seen,
    
    unseen_frozen = D6_unseen_frozen,
    
    unseen_calibrated =
      D6_unseen_calibrated,
    
    PS1 = D6_PS1,
    
    family = D6_family,
    
    mechanism = D6_mechanism,
    
    strength = D6_strength,
    
    generalisation =
      D6_generalisation,
    
    standardisation =
      D6_standardisation,
    
    elapsed = Sys.time()-D6_start
  ),
  
  "PowerScan_D6_results.rds"
)

# ============================================================
# 37. PRINT THE RESULTS
# ============================================================

cat("\n========================================\n")
cat("D6 SEEN COEFFICIENT CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  
  head(D6_seen, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("D6 UNSEEN COEFFICIENTS - FROZEN\n")
cat("========================================\n\n")

print(
  
  head(D6_unseen_frozen, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("D6 UNSEEN COEFFICIENTS - CALIBRATED\n")
cat("========================================\n\n")

print(
  
  head(D6_unseen_calibrated, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPS1 ORIGINAL FINGERPRINT RESULTS\n\n")

print(
  
  D6_PS1_original,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPS1 GENERALISATION COMPARISON\n\n")

print(
  
  subset(
    
    D6_generalisation,
    
    method %in% c(
      
      "PS1_Signed",
      
      "PS1_R2"
    ) &
      
      representation == "Original"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPS1 STANDARDISATION EFFECT\n\n")

print(
  
  subset(
    
    D6_standardisation,
    
    method %in% c(
      
      "PS1_Signed",
      
      "PS1_R2"
    )
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPS1 SIGNED BY FAMILY\n\n")

print(
  
  subset(
    
    D6_family,
    
    method == "PS1_Signed" &
      
      representation == "Original" &
      
      detector == "Nearest_Centre"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("D6 COMPLETED\n")
cat("========================================\n\n")

print(Sys.time()-D6_start)

print(head(D6_seen, 15), row.names = FALSE)

print(head(D6_unseen_frozen, 15), row.names = FALSE)

print(head(D6_unseen_calibrated, 15), row.names = FALSE)

print(D6_PS1_original, row.names = FALSE)

print(Sys.time()-D6_start)