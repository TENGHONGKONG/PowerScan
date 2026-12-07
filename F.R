# ============================================================
# POWERSCAN F1-F6
#
# Comprehensive robustness benchmark
#
# A-style functional recognition
# D-style latent distortion detection
#
# 5000 distinct training equations PER FAMILY
# 25000 distinct training equations in total
#
# Frozen training bank
# Independent calibration
# Entirely unseen test coefficients
# Parallel / Standalone / Resumable
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)

if (!requireNamespace("RANN", quietly = TRUE)) {
  stop("Install RANN first: install.packages('RANN')")
}

F_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

F_cfg <- list(
  train_N = 5000L,
  calibration_N = 200L,
  test_N = 200L,
  
  reference_reps = 2L,
  train_n = 400L,
  
  coef_sd = 2000/3,
  coef_limit = 2000,
  
  noise_sd = 2000/6,
  latent_strength = 1,
  
  powers = -10:10,
  
  alpha = 0.05,
  k = 5L,
  shrinkage = 0.1,
  
  workers = 4L,
  seed = 8061L,
  
  resume = TRUE,
  cache_dir = "PowerScan_F_cache"
)

dir.create(
  F_cfg$cache_dir,
  showWarnings = FALSE
)

F_cfg$cache_dir <- normalizePath(
  F_cfg$cache_dir
)

F_families <- c(
  "Linear",
  "Quadratic",
  "Logarithmic",
  "Inverse",
  "Sinusoidal"
)

# ============================================================
# 2. F1-F6 EXPERIMENTAL CONDITIONS
# ============================================================

F_case <- function(id, category, kind,
                   level = 0, n = 400L) {
  
  data.frame(
    id = id,
    category = category,
    kind = kind,
    level = level,
    n = as.integer(n),
    stringsAsFactors = FALSE
  )
}

F_cases <- do.call(rbind, list(
  
  # Clean baseline
  
  F_case("Clean", "Baseline", "Clean"),
  
  # F1: Outliers
  
  F_case("F1_Y_01", "F1", "Vertical", 0.01),
  F_case("F1_Y_05", "F1", "Vertical", 0.05),
  
  F_case("F1_X_01", "F1", "Leverage", 0.01),
  F_case("F1_X_05", "F1", "Leverage", 0.05),
  
  # F2: Measurement error
  
  F_case("F2_X_10", "F2", "X_Error", 0.10),
  F_case("F2_X_25", "F2", "X_Error", 0.25),
  
  F_case("F2_Y_05", "F2", "Y_Error", 0.50),
  F_case("F2_Y_10", "F2", "Y_Error", 1.00),
  
  # F3: Missing observations
  
  F_case("F3_MCAR_10", "F3", "MCAR", 0.10),
  F_case("F3_MCAR_30", "F3", "MCAR", 0.30),
  
  F_case("F3_MAR_10", "F3", "MAR", 0.10),
  F_case("F3_MAR_30", "F3", "MAR", 0.30),
  
  F_case("F3_MNAR_10", "F3", "MNAR", 0.10),
  F_case("F3_MNAR_30", "F3", "MNAR", 0.30),
  
  # F4: Error distribution
  
  F_case("F4_T3", "F4", "Student_t3"),
  F_case("F4_Skewed", "F4", "Skewed"),
  F_case("F4_Hetero", "F4", "Heteroscedastic"),
  
  # F5: Predictor distribution
  
  F_case("F5_Beta25", "F5", "Beta25"),
  F_case("F5_Beta52", "F5", "Beta52"),
  F_case("F5_Exponential", "F5", "Exponential"),
  
  # F6: Sample size
  # n = 400 already represented by Clean
  
  F_case("F6_n50", "F6", "Clean", n = 50L),
  F_case("F6_n100", "F6", "Clean", n = 100L),
  F_case("F6_n200", "F6", "Clean", n = 200L),
  
  F_case("F6_n1000", "F6", "Clean", n = 1000L),
  F_case("F6_n2000", "F6", "Clean", n = 2000L),
  F_case("F6_n5000", "F6", "Clean", n = 5000L)
))

print(F_cases, row.names = FALSE)

# ============================================================
# 3. DISTINCT RANDOM COEFFICIENTS
# ============================================================

set.seed(F_cfg$seed)

F_draw_coef <- function(N) {
  
  lower <- pnorm(
    -F_cfg$coef_limit,
    sd = F_cfg$coef_sd
  )
  
  upper <- pnorm(
    F_cfg$coef_limit,
    sd = F_cfg$coef_sd
  )
  
  qnorm(
    runif(N, lower, upper),
    sd = F_cfg$coef_sd
  )
}

F_total_coef <- F_cfg$train_N +
  F_cfg$calibration_N +
  F_cfg$test_N

F_coef_bank <- expand.grid(
  family = F_families,
  coef_id = seq_len(F_total_coef),
  stringsAsFactors = FALSE
)

for (nm in c("a", "b", "c", "d")) {
  
  F_coef_bank[[nm]] <- F_draw_coef(
    nrow(F_coef_bank)
  )
}

F_coef_bank$shift <- 0.5*exp(
  0.5*F_coef_bank$c/F_cfg$coef_sd
)

F_coef_bank$frequency <- 2*exp(
  0.5*F_coef_bank$c/F_cfg$coef_sd
)

F_coef_bank$phase <- pi*F_coef_bank$d /
  (3*F_cfg$coef_sd)

F_coef_bank$role <- ifelse(
  
  F_coef_bank$coef_id <= F_cfg$train_N,
  
  "Training",
  
  ifelse(
    F_coef_bank$coef_id <=
      F_cfg$train_N + F_cfg$calibration_N,
    
    "Calibration",
    "Test"
  )
)

F_parameter_columns <- list(
  Linear = c("a", "b"),
  Quadratic = c("a", "b", "c"),
  Logarithmic = c("a", "b", "shift"),
  Inverse = c("a", "b", "shift"),
  Sinusoidal = c("a", "b", "frequency", "phase")
)

for (family in F_families) {
  
  B <- F_coef_bank[
    F_coef_bank$family == family,
    F_parameter_columns[[family]],
    drop = FALSE
  ]
  
  stopifnot(anyDuplicated(B) == 0L)
}

stopifnot(
  all(
    table(
      F_coef_bank$family[
        F_coef_bank$role == "Training"
      ]
    ) == 5000L
  )
)

print(
  table(
    F_coef_bank$family,
    F_coef_bank$role
  )
)

# ============================================================
# 4. TRUE REGRESSION FUNCTIONS
# ============================================================

F_function <- function(x, model) {
  
  switch(
    
    model$family,
    
    Linear =
      model$a + model$b*x,
    
    Quadratic =
      model$a + model$b*x + model$c*x^2,
    
    Logarithmic =
      model$a + model$b*log(x + model$shift),
    
    Inverse =
      model$a + model$b/(x + model$shift),
    
    Sinusoidal =
      model$a + model$b*sin(
        model$frequency*x + model$phase
      )
  )
}

# ============================================================
# 5. REPRODUCIBLE PAIRED DATA GENERATION
#
# Separate random-number streams for:
#   predictor
#   latent variable
#   random error
#   contamination
#
# F1-F5: same underlying random observations.
# F6: nested samples across sample sizes.
# ============================================================

F_generate <- function(model, rho, condition,
                       replicate_id = 1L) {
  
  n <- condition$n
  
  family_id <- match(
    model$family,
    F_families
  )
  
  seed <- as.integer(
    F_cfg$seed +
      10000000*family_id +
      1000*model$coef_id +
      100*replicate_id +
      10*round(rho*10)
  )
  
  set.seed(seed)
  u <- rnorm(n)
  
  set.seed(seed+1L)
  v <- rnorm(n)
  
  set.seed(seed+2L)
  e <- rnorm(n)
  
  probability <- pnorm(u)
  
  # Default clean predictor distribution
  
  x01 <- probability
  
  # ----------------------------------------------------------
  # F5: Predictor distribution shift
  # ----------------------------------------------------------
  
  if (condition$kind == "Beta25") {
    x01 <- qbeta(probability, 2, 5)
  }
  
  if (condition$kind == "Beta52") {
    x01 <- qbeta(probability, 5, 2)
  }
  
  if (condition$kind == "Exponential") {
    
    x01 <- -log1p(
      -probability*(1-exp(-3))
    )/3
  }
  
  x_true <- 0.5 + 5.5*x01
  
  # ----------------------------------------------------------
  # Latent variable
  #
  # rho = 0: normal reference
  # rho > 0: latent distortion
  # ----------------------------------------------------------
  
  z <- rho*u + sqrt(1-rho^2)*v
  
  lambda <- F_cfg$latent_strength *
    F_cfg$coef_sd
  
  sigma <- F_cfg$noise_sd
  
  # ----------------------------------------------------------
  # F4: Change ordinary error distribution
  # ----------------------------------------------------------
  
  if (condition$kind == "Student_t3") {
    
    p <- pmin(
      pmax(pnorm(e), 1e-12),
      1-1e-12
    )
    
    # Student t3, rescaled to unit variance
    
    e <- qt(p, df = 3)/sqrt(3)
  }
  
  if (condition$kind == "Skewed") {
    
    p <- pmin(
      pmax(pnorm(e), 1e-12),
      1-1e-12
    )
    
    # Centred exponential with unit variance
    
    e <- -log1p(-p)-1
  }
  
  if (condition$kind == "Heteroscedastic") {
    
    # Average error variance preserved
    # under uniform predictor distribution
    
    e <- e*sqrt(
      0.25 + 2.25*probability^2
    )
  }
  
  # True response
  
  f <- F_function(
    x_true,
    model
  )
  
  y <- f + lambda*z + sigma*e
  
  # Observed predictor
  
  x <- x_true
  
  # Independent contamination stream
  
  set.seed(seed+3L)
  
  level <- condition$level
  
  total_noise_sd <- sqrt(
    sigma^2 + lambda^2
  )
  
  # ----------------------------------------------------------
  # F1: Vertical outliers
  # ----------------------------------------------------------
  
  if (condition$kind == "Vertical") {
    
    m <- max(
      1L,
      round(n*level)
    )
    
    ids <- sample.int(n, m)
    
    y[ids] <- y[ids] +
      
      sample(
        c(-1, 1),
        m,
        replace = TRUE
      ) *
      
      8*total_noise_sd
  }
  
  # ----------------------------------------------------------
  # F1: Bad leverage points
  #
  # Change observed X without changing Y.
  # ----------------------------------------------------------
  
  if (condition$kind == "Leverage") {
    
    m <- max(
      1L,
      round(n*level)
    )
    
    ids <- sample.int(n, m)
    
    x[ids] <- runif(
      m,
      min = 9,
      max = 18
    )
  }
  
  # ----------------------------------------------------------
  # F2: Measurement error in X
  #
  # Multiplicative lognormal error preserves positivity.
  # E[X_observed | X_true] = X_true.
  # ----------------------------------------------------------
  
  if (condition$kind == "X_Error") {
    
    x <- x*exp(
      
      level*rnorm(n) -
        
        level^2/2
    )
  }
  
  # ----------------------------------------------------------
  # F2: Measurement error in Y
  # ----------------------------------------------------------
  
  if (condition$kind == "Y_Error") {
    
    y <- y + rnorm(
      n,
      sd = level*total_noise_sd
    )
  }
  
  # ----------------------------------------------------------
  # F3: Missing data
  #
  # MCAR: uniformly missing
  # MAR: missing probability depends on observed X
  # MNAR: missing probability depends on unobserved Y
  #
  # Complete-case analysis.
  # ----------------------------------------------------------
  
  if (condition$kind %in% c(
    "MCAR", "MAR", "MNAR"
  )) {
    
    m <- round(n*level)
    
    weights <- switch(
      
      condition$kind,
      
      MCAR = rep(1, n),
      
      MAR = 0.1 +
        (rank(x)/n)^3,
      
      MNAR = 0.1 +
        (rank(y)/n)^3
    )
    
    if (m > 0L) {
      
      missing <- sample.int(
        n,
        m,
        replace = FALSE,
        prob = weights
      )
      
      x <- x[-missing]
      y <- y[-missing]
    }
  }
  
  stopifnot(
    length(x) == length(y),
    all(x > 0),
    all(is.finite(x)),
    all(is.finite(y))
  )
  
  list(
    x = x,
    y = y,
    effective_n = length(x)
  )
}

# ============================================================
# 6. MATRIX UTILITIES
# ============================================================

F_unit <- function(x) {
  
  x <- x-mean(x)
  
  x/max(
    sqrt(sum(x^2)),
    1e-12
  )
}

F_unit_columns <- function(X) {
  
  X <- as.matrix(X)
  
  X <- sweep(
    X,
    2,
    colMeans(X),
    "-"
  )
  
  sweep(
    X,
    2,
    pmax(sqrt(colSums(X^2)), 1e-12),
    "/"
  )
}

F_clip <- function(x) {
  
  limits <- quantile(
    x,
    c(0.02, 0.98),
    names = FALSE
  )
  
  pmin(
    pmax(x, limits[1]),
    limits[2]
  )
}

# ============================================================
# 7. POWERSCAN BASIS
# ============================================================

F_power_matrix <- function(x, powers) {
  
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
  
  F_unit_columns(B)
}

# ============================================================
# 8. POLYNOMIAL BASIS
# ============================================================

F_legendre <- function(x, degree = 21L) {
  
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
  
  F_unit_columns(
    P[, -1, drop = FALSE]
  )
}

# ============================================================
# 9. DIRECT FUNCTIONAL FITTING
#
# Five family-specific best R-squared values.
#
# Linear and quadratic: direct regression.
# Logarithmic and inverse: shift parameter grid.
# Sinusoidal: frequency grid + free sine/cosine phase.
#
# Also return approximate grid-based BIC.
# ============================================================

F_pair_R2 <- function(A, B, yc) {
  
  A <- F_unit_columns(A)
  B <- F_unit_columns(B)
  
  rA <- as.numeric(crossprod(A, yc))
  rB <- as.numeric(crossprod(B, yc))
  
  cAB <- colSums(A*B)
  
  denominator <- 1-cAB^2
  
  R2 <- pmax(rA^2, rB^2)
  
  valid <- denominator > 1e-10
  
  R2[valid] <- (
    
    rA[valid]^2 +
      
      rB[valid]^2 -
      
      2*cAB[valid]*rA[valid]*rB[valid]
    
  )/denominator[valid]
  
  pmin(
    pmax(R2, 0),
    1-1e-12
  )
}

F_direct <- function(x, yc) {
  
  n <- length(x)
  
  shifts <- 0.5*exp(
    seq(-1.5, 1.5, length.out = 21)
  )
  
  frequencies <- 2*exp(
    seq(-1.5, 1.5, length.out = 25)
  )
  
  linear <- sum(
    F_unit(x)*yc
  )^2
  
  quadratic <- F_pair_R2(
    matrix(x, ncol = 1),
    matrix(x^2, ncol = 1),
    yc
  )
  
  shifted <- outer(
    x,
    shifts,
    "+"
  )
  
  log_R2 <- max(
    
    as.numeric(
      
      crossprod(
        
        F_unit_columns(log(shifted)),
        
        yc
      )
      
    )^2
  )
  
  inverse_R2 <- max(
    
    as.numeric(
      
      crossprod(
        
        F_unit_columns(1/shifted),
        
        yc
      )
      
    )^2
  )
  
  phase <- outer(
    x,
    frequencies
  )
  
  sinusoidal <- max(
    
    F_pair_R2(
      sin(phase),
      cos(phase),
      yc
    )
  )
  
  R2 <- c(
    linear,
    quadratic,
    log_R2,
    inverse_R2,
    sinusoidal
  )
  
  R2 <- pmin(
    pmax(R2, 0),
    1-1e-12
  )
  
  # Regression parameter counts excluding
  # common intercept and error variance.
  
  k <- c(1, 2, 2, 2, 3)
  
  BIC <- n*log(1-R2) +
    k*log(n)
  
  list(
    R2 = R2,
    BIC = BIC
  )
}

# ============================================================
# 10. EXTRACT FINGERPRINTS
# ============================================================

F_features <- function(d) {
  
  x <- d$x
  y <- d$y
  
  yc <- F_unit(y)
  
  powers <- F_cfg$powers
  extended <- -11:11
  
  Zext <- F_power_matrix(
    x,
    extended
  )
  
  Z <- Zext[
    ,
    match(powers, extended),
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # PS1 signed correlations
  # ----------------------------------------------------------
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  rank_profile <- as.numeric(
    
    crossprod(
      Z,
      F_unit(rank(y))
    )
  )
  
  # ----------------------------------------------------------
  # PS3: local three-power regression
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
  # Residual fingerprints
  # ----------------------------------------------------------
  
  E <- matrix(
    yc,
    nrow = length(x),
    ncol = length(powers)
  ) - sweep(
    Z,
    2,
    signed,
    "*"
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
  
  ps_mae <- colMeans(abs(E))
  ps_skew <- colMeans(E^3)
  ps_kurt <- colMeans(E^4)-3
  
  ps_residual <- c(
    ps_mae,
    ps_skew,
    ps_kurt
  )
  
  # ----------------------------------------------------------
  # Robust winsorised PowerScan
  #
  # Clip X and Y at their 2nd and 98th percentiles.
  # Apply to BOTH clean and contaminated observations.
  # ----------------------------------------------------------
  
  xw <- F_clip(x)
  yw <- F_clip(y)
  
  ps_winsor <- as.numeric(
    
    crossprod(
      
      F_power_matrix(xw, powers),
      
      F_unit(yw)
    )
  )
  
  # ----------------------------------------------------------
  # Conventional and polynomial benchmarks
  # ----------------------------------------------------------
  
  P <- F_legendre(x)
  
  poly <- as.numeric(
    crossprod(P, yc)
  )
  
  fit <- lm.fit(
    cbind(1, P[, 1:5, drop = FALSE]),
    y
  )
  
  polynomial_R2 <- 1 -
    
    sum(fit$residuals^2) /
    
    sum((y-mean(y))^2)
  
  pearson <- cor(x, y)
  
  spearman <- cor(
    rank(x),
    rank(y)
  )
  
  # ----------------------------------------------------------
  # Fourier and Gaussian fingerprints
  # ----------------------------------------------------------
  
  u <- (x-0.5)/5.5
  
  phase <- 2*pi*outer(
    u,
    1:10
  )
  
  Fourier <- F_unit_columns(
    
    cbind(
      u,
      sin(phase),
      cos(phase)
    )
  )
  
  Gaussian <- F_unit_columns(
    
    exp(
      
      -outer(
        
        u,
        
        seq(
          0, 1,
          length.out = 21
        ),
        
        "-"
        
      )^2/(2*0.1^2)
    )
  )
  
  # ----------------------------------------------------------
  # Direct function fitting
  # ----------------------------------------------------------
  
  direct <- F_direct(
    x,
    yc
  )
  
  # ----------------------------------------------------------
  # Return all fingerprints
  # ----------------------------------------------------------
  
  list(
    
    Pearson = pearson,
    
    Spearman = spearman,
    
    Conventional3 = c(
      pearson,
      spearman,
      polynomial_R2
    ),
    
    Polynomial5 = poly[1:5],
    
    Polynomial21 = poly,
    
    Fourier21 = as.numeric(
      crossprod(Fourier, yc)
    ),
    
    Gaussian21 = as.numeric(
      crossprod(Gaussian, yc)
    ),
    
    Direct_R2 = direct$R2,
    
    Direct_BIC = direct$BIC,
    
    PS1_Signed = signed,
    
    PS1_R2 = R2,
    
    PS1_RankY = rank_profile,
    
    PS1_Winsor = ps_winsor,
    
    PS3_R2 = triple,
    
    PS_MAE = ps_mae,
    
    PS_Residual = ps_residual,
    
    PS_All = c(
      signed,
      triple,
      ps_residual
    )
  )
}

# ============================================================
# 11. FINGERPRINT BANK GENERATION
#
# Preallocate feature matrices.
# Do not store raw observations.
# ============================================================

F_generate_bank <- function(
    family, role, rho, condition,
    reps = 1L
) {
  
  models <- F_coef_bank[
    
    F_coef_bank$family == family &
      
      F_coef_bank$role == role,
    
    ,
    
    drop = FALSE
  ]
  
  ids <- rep(
    seq_len(nrow(models)),
    each = reps
  )
  
  replicate_ids <- rep(
    seq_len(reps),
    times = nrow(models)
  )
  
  N <- length(ids)
  
  output <- NULL
  effective_n <- integer(N)
  
  for (i in seq_len(N)) {
    
    model <- as.list(
      models[ids[i], ]
    )
    
    d <- F_generate(
      
      model,
      
      rho,
      
      condition,
      
      replicate_id = replicate_ids[i]
    )
    
    features <- F_features(d)
    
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
    
    effective_n[i] <- d$effective_n
  }
  
  stopifnot(
    
    all(
      
      vapply(
        
        output,
        
        function(X) all(is.finite(X)),
        
        logical(1)
      )
    )
  )
  
  list(
    
    features = output,
    
    coef_id = models$coef_id[ids],
    
    effective_n = effective_n
  )
}

# ============================================================
# 12. CHECKPOINT UTILITIES
# ============================================================

F_atomic_save <- function(object, path) {
  
  tmp <- paste0(path, ".tmp")
  
  saveRDS(
    object,
    tmp,
    compress = FALSE
  )
  
  stopifnot(
    file.rename(tmp, path)
  )
}

F_load_cache <- function(path, signature) {
  
  if (!F_cfg$resume || !file.exists(path)) {
    return(NULL)
  }
  
  object <- tryCatch(
    readRDS(path),
    error = function(e) NULL
  )
  
  if (
    !is.null(object) &&
    identical(object$signature, signature)
  ) {
    
    return(object)
  }
  
  NULL
}

# ============================================================
# 13. GENERATE THE CLEAN TRAINING BANK
#
# 5000 distinct equations per family.
# Two independent normal datasets per equation.
# ============================================================

F_get_train <- function(family) {
  
  condition <- as.list(
    F_cases[1, ]
  )
  
  condition$n <- F_cfg$train_n
  
  path <- file.path(
    
    F_cfg$cache_dir,
    
    paste0(
      "training_",
      family,
      ".rds"
    )
  )
  
  signature <- list(
    version = "F_v1",
    cfg = F_cfg,
    family = family,
    coefficients = F_coef_bank
  )
  
  cached <- F_load_cache(
    path,
    signature
  )
  
  if (!is.null(cached)) {
    return(cached$bank)
  }
  
  bank <- F_generate_bank(
    
    family,
    
    role = "Training",
    
    rho = 0,
    
    condition = condition,
    
    reps = F_cfg$reference_reps
  )
  
  F_atomic_save(
    
    list(
      signature = signature,
      bank = bank
    ),
    
    path
  )
  
  bank
}

# ============================================================
# 14. STANDARDISATION
#
# Fitted only using clean training fingerprints.
# ============================================================

F_fit_scale <- function(X) {
  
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

F_standardise <- function(X, fitted) {
  
  sweep(
    
    sweep(
      X,
      2,
      fitted$centre,
      "-"
    ),
    
    2,
    
    fitted$spread,
    
    "/"
  )
}

# ============================================================
# 15. FIT A-STYLE CLASSIFIER
#
# Use 25000 equation centres.
# Average the two reference fingerprints.
#
# Same exact 5-NN classifier for every method.
# ============================================================

F_get_centres <- function(X) {
  
  odd <- seq(
    1,
    nrow(X),
    by = 2
  )
  
  even <- odd+1L
  
  (X[odd, , drop = FALSE] +
      X[even, , drop = FALSE])/2
}

F_fit_classifier <- function(reference_list) {
  
  centres <- lapply(
    reference_list,
    F_get_centres
  )
  
  X <- do.call(
    rbind,
    centres
  )
  
  labels <- rep(
    seq_along(centres),
    times = vapply(
      centres,
      nrow,
      integer(1)
    )
  )
  
  fitted <- F_fit_scale(X)
  
  list(
    
    reference = F_standardise(
      X,
      fitted
    ),
    
    labels = labels,
    
    fitted = fitted
  )
}

F_predict_class <- function(model, X) {
  
  Q <- F_standardise(
    X,
    model$fitted
  )
  
  neighbours <- RANN::nn2(
    
    data = model$reference,
    
    query = Q,
    
    k = F_cfg$k,
    
    eps = 0
  )$nn.idx
  
  predictions <- apply(
    
    neighbours,
    
    1,
    
    function(ids) {
      
      labels <- model$labels[ids]
      
      counts <- tabulate(
        labels,
        nbins = length(F_families)
      )
      
      # Break ties using the nearest neighbour
      # among the tied families.
      
      tied <- which(
        counts == max(counts)
      )
      
      labels[
        which(labels %in% tied)[1]
      ]
    }
  )
  
  F_families[predictions]
}

# ============================================================
# 16. FIT D-STYLE ANOMALY DETECTORS
#
# Normal training data only.
#
# Nearest centre:
#   5000 centres, pooled within-equation SD.
#
# Mahalanobis:
#   regularised covariance.
#
# Pooled RMS:
#   global standardised distance.
# ============================================================

F_fit_detector <- function(X) {
  
  odd <- seq(
    1,
    nrow(X),
    by = 2
  )
  
  even <- odd+1L
  
  A <- X[odd, , drop = FALSE]
  B <- X[even, , drop = FALSE]
  
  centres <- (A+B)/2
  
  fitted <- F_fit_scale(X)
  
  within_sd <- sqrt(
    colMeans((A-B)^2)/2
  )
  
  invalid <- !is.finite(within_sd) |
    within_sd < 1e-8
  
  within_sd[invalid] <-
    fitted$spread[invalid]
  
  within_fit <- list(
    centre = fitted$centre,
    spread = within_sd
  )
  
  R <- F_standardise(
    X,
    fitted
  )
  
  covariance <- crossprod(R) /
    (nrow(R)-1)
  
  regularised <-
    
    (1-F_cfg$shrinkage)*covariance +
    
    F_cfg$shrinkage*diag(ncol(R))
  
  list(
    
    fitted = fitted,
    
    within_fit = within_fit,
    
    centres = F_standardise(
      centres,
      within_fit
    ),
    
    chol_covariance = chol(
      regularised
    )
  )
}

F_Dscore <- function(model, X) {
  
  Q <- F_standardise(
    X,
    model$fitted
  )
  
  Qw <- F_standardise(
    X,
    model$within_fit
  )
  
  nearest <- RANN::nn2(
    
    data = model$centres,
    
    query = Qw,
    
    k = 1L,
    
    eps = 0
  )$nn.dists[, 1]/sqrt(ncol(X))
  
  whitened <- t(
    
    forwardsolve(
      
      t(model$chol_covariance),
      
      t(Q)
    )
  )
  
  list(
    
    Nearest_Centre = nearest,
    
    Mahalanobis = sqrt(
      rowMeans(whitened^2)
    ),
    
    Pooled_RMS = sqrt(
      rowMeans(Q^2)
    )
  )
}

# ============================================================
# 17. FIT ALL METHODS
# ============================================================

F_fit_models <- function(training) {
  
  methods <- setdiff(
    
    names(training[[1]]$features),
    
    "Direct_BIC"
  )
  
  output <- setNames(
    vector("list", length(methods)),
    methods
  )
  
  for (method in methods) {
    
    reference_list <- lapply(
      
      training,
      
      function(B) {
        B$features[[method]]
      }
    )
    
    detectors <- lapply(
      reference_list,
      F_fit_detector
    )
    
    names(detectors) <- F_families
    
    output[[method]] <- list(
      
      classifier = F_fit_classifier(
        reference_list
      ),
      
      detectors = detectors
    )
  }
  
  output
}

# ============================================================
# 18. GENERATE F1-F6 CALIBRATION AND TEST BANKS
#
# Each condition has:
#   200 normal calibration equations per family
#   200 normal test equations per family
#   200 distorted test equations at rho = 0.4
#   200 distorted test equations at rho = 0.8
#
# Test coefficients never enter training/calibration.
# ============================================================

F_get_case <- function(condition) {
  
  path <- file.path(
    
    F_cfg$cache_dir,
    
    paste0(
      "bank_",
      condition$id,
      ".rds"
    )
  )
  
  signature <- list(
    version = "F_v1",
    cfg = F_cfg,
    condition = condition,
    coefficients = F_coef_bank
  )
  
  cached <- F_load_cache(
    path,
    signature
  )
  
  if (!is.null(cached)) {
    return(cached$bank)
  }
  
  output <- setNames(
    
    lapply(
      
      F_families,
      
      function(family) {
        
        list(
          
          calibration = F_generate_bank(
            
            family,
            "Calibration",
            0,
            condition
          ),
          
          normal = F_generate_bank(
            
            family,
            "Test",
            0,
            condition
          ),
          
          distorted04 = F_generate_bank(
            
            family,
            "Test",
            0.4,
            condition
          ),
          
          distorted08 = F_generate_bank(
            
            family,
            "Test",
            0.8,
            condition
          )
        )
      }
    ),
    
    F_families
  )
  
  F_atomic_save(
    
    list(
      signature = signature,
      bank = output
    ),
    
    path
  )
  
  output
}

# ============================================================
# 19. THRESHOLD CALIBRATION
# ============================================================

F_threshold <- function(scores) {
  
  k <- floor(
    F_cfg$alpha*(length(scores)+1)
  )
  
  if (k < 1L) return(Inf)
  
  sort(
    scores,
    decreasing = TRUE
  )[k]
}

F_calibrate_clean <- function(models, baseline) {
  
  output <- lapply(
    
    names(models),
    
    function(method) {
      
      thresholds <- lapply(
        
        F_families,
        
        function(family) {
          
          X <- baseline[[family]]$
            calibration$features[[method]]
          
          scores <- F_Dscore(
            
            models[[method]]$
              detectors[[family]],
            
            X
          )
          
          vapply(
            
            scores,
            
            F_threshold,
            
            numeric(1)
          )
        }
      )
      
      names(thresholds) <- F_families
      
      thresholds
    }
  )
  
  names(output) <- names(models)
  
  output
}

# ============================================================
# 20. A-STYLE EVALUATION
#
# Recognition on normal test datasets.
# Distortion classification is not mixed into A.
# ============================================================

F_evaluate_A <- function(bank, condition) {
  
  output <- list()
  
  true_labels <- rep(
    F_families,
    each = F_cfg$test_N
  )
  
  for (method in names(F_models)) {
    
    query <- do.call(
      
      rbind,
      
      lapply(
        
        bank,
        
        function(B) {
          B$normal$features[[method]]
        }
      )
    )
    
    predictions <- F_predict_class(
      
      F_models[[method]]$classifier,
      
      query
    )
    
    output[[method]] <- data.frame(
      
      condition = condition$id,
      
      category = condition$category,
      
      method = method,
      
      family = F_families,
      
      accuracy = vapply(
        
        F_families,
        
        function(family) {
          
          ids <- true_labels == family
          
          100*mean(
            predictions[ids] == family
          )
        },
        
        numeric(1)
      )
    )
  }
  
  # Direct BIC: no KNN classifier.
  
  BIC <- do.call(
    
    rbind,
    
    lapply(
      
      bank,
      
      function(B) {
        B$normal$features$Direct_BIC
      }
    )
  )
  
  predictions <- F_families[
    max.col(-BIC, ties.method = "first")
  ]
  
  output[["Direct_BIC"]] <- data.frame(
    
    condition = condition$id,
    
    category = condition$category,
    
    method = "Direct_BIC",
    
    family = F_families,
    
    accuracy = vapply(
      
      F_families,
      
      function(family) {
        
        ids <- true_labels == family
        
        100*mean(
          predictions[ids] == family
        )
      },
      
      numeric(1)
    )
  )
  
  do.call(
    rbind,
    output
  )
}

# ============================================================
# 21. THRESHOLD-INDEPENDENT AUROC
# ============================================================

F_auc <- function(normal, positive) {
  
  n0 <- length(normal)
  n1 <- length(positive)
  
  ranks <- rank(
    c(normal, positive),
    ties.method = "average"
  )
  
  (
    
    sum(
      ranks[n0+seq_len(n1)]
    ) -
      
      n1*(n1+1)/2
    
  )/(n0*n1)
}

# ============================================================
# 22. D-STYLE EVALUATION
#
# Frozen:
#   use thresholds calibrated on clean data.
#
# Recalibrated:
#   use independent normal calibration data
#   under the current contamination condition.
#
# Neither protocol retrains the reference bank.
# ============================================================

F_evaluate_D <- function(bank, condition) {
  
  output <- list()
  counter <- 0L
  
  for (method in names(F_models)) {
    
    for (family in F_families) {
      
      B <- bank[[family]]
      
      query <- rbind(
        
        B$calibration$features[[method]],
        
        B$normal$features[[method]],
        
        B$distorted04$features[[method]],
        
        B$distorted08$features[[method]]
      )
      
      scores <- F_Dscore(
        
        F_models[[method]]$
          detectors[[family]],
        
        query
      )
      
      Ncal <- F_cfg$calibration_N
      Ntest <- F_cfg$test_N
      
      cal_ids <- seq_len(Ncal)
      
      normal_ids <- Ncal +
        seq_len(Ntest)
      
      positive04_ids <- Ncal +
        Ntest +
        seq_len(Ntest)
      
      positive08_ids <- Ncal +
        2*Ntest +
        seq_len(Ntest)
      
      for (detector in names(scores)) {
        
        S <- scores[[detector]]
        
        normal <- S[normal_ids]
        positive04 <- S[positive04_ids]
        positive08 <- S[positive08_ids]
        
        thresholds <- c(
          
          Frozen = unname(
            
            F_frozen[[method]][[family]][detector]
          ),
          
          Recalibrated = F_threshold(
            S[cal_ids]
          )
        )
        
        auc <- F_auc(
          
          normal,
          
          c(
            positive04,
            positive08
          )
        )
        
        for (protocol in names(thresholds)) {
          
          threshold <- thresholds[[protocol]]
          
          FP <- mean(
            normal > threshold
          )
          
          TPR04 <- mean(
            positive04 > threshold
          )
          
          TPR08 <- mean(
            positive08 > threshold
          )
          
          TPR <- mean(
            c(TPR04, TPR08)
          )
          
          counter <- counter+1L
          
          output[[counter]] <- data.frame(
            
            condition = condition$id,
            
            category = condition$category,
            
            method = method,
            
            family = family,
            
            detector = detector,
            
            protocol = protocol,
            
            FP = 100*FP,
            
            TPR04 = 100*TPR04,
            
            TPR08 = 100*TPR08,
            
            TPR = 100*TPR,
            
            BA = 50*(TPR+1-FP),
            
            AUROC = auc,
            
            threshold = threshold
          )
        }
      }
    }
  }
  
  do.call(
    rbind,
    output
  )
}

# ============================================================
# 23. MEASURE FINGERPRINT DRIFT DIRECTLY
#
# Compare each corrupted fingerprint against
# its paired clean fingerprint.
#
# Standardise using the clean training SD.
# ============================================================

F_evaluate_drift <- function(bank, condition) {
  
  output <- list()
  counter <- 0L
  
  for (method in names(F_models)) {
    
    for (family in F_families) {
      
      clean <- F_baseline[[family]]$
        normal$features[[method]]
      
      changed <- bank[[family]]$
        normal$features[[method]]
      
      stopifnot(
        
        identical(
          
          bank[[family]]$normal$coef_id,
          
          F_baseline[[family]]$normal$coef_id
        )
      )
      
      fitted <- F_models[[method]]$
        detectors[[family]]$fitted
      
      difference <- sweep(
        
        changed-clean,
        
        2,
        
        fitted$spread,
        
        "/"
      )
      
      distance <- sqrt(
        rowMeans(difference^2)
      )
      
      counter <- counter+1L
      
      output[[counter]] <- data.frame(
        
        condition = condition$id,
        
        category = condition$category,
        
        method = method,
        
        family = family,
        
        mean_drift = mean(distance),
        
        median_drift = median(distance),
        
        p90_drift = unname(
          quantile(distance, 0.9)
        )
      )
    }
  }
  
  do.call(
    rbind,
    output
  )
}

# ============================================================
# 24. RUN ONE ROBUSTNESS CONDITION
# ============================================================

F_run_case <- function(condition) {
  
  path <- file.path(
    
    F_cfg$cache_dir,
    
    paste0(
      "result_",
      condition$id,
      ".rds"
    )
  )
  
  signature <- list(
    version = "F_v1",
    cfg = F_cfg,
    condition = condition,
    coefficients = F_coef_bank
  )
  
  cached <- F_load_cache(
    path,
    signature
  )
  
  if (!is.null(cached)) {
    return(cached$result)
  }
  
  bank <- F_get_case(
    condition
  )
  
  result <- list(
    
    A = F_evaluate_A(
      bank,
      condition
    ),
    
    D = F_evaluate_D(
      bank,
      condition
    ),
    
    drift = F_evaluate_drift(
      bank,
      condition
    ),
    
    effective_n = mean(
      
      unlist(
        
        lapply(
          
          bank,
          
          function(B) {
            B$normal$effective_n
          }
        )
      )
    )
  )
  
  F_atomic_save(
    
    list(
      signature = signature,
      result = result
    ),
    
    path
  )
  
  result
}

# ============================================================
# 25. PARALLEL WORKER EXPORTS
# ============================================================

F_exports <- c(
  
  "F_cfg",
  "F_families",
  "F_coef_bank",
  "F_cases",
  
  "F_function",
  "F_generate",
  
  "F_unit",
  "F_unit_columns",
  "F_clip",
  
  "F_power_matrix",
  "F_legendre",
  
  "F_pair_R2",
  "F_direct",
  "F_features",
  
  "F_generate_bank",
  
  "F_atomic_save",
  "F_load_cache",
  
  "F_get_train",
  "F_get_case",
  
  "F_fit_scale",
  "F_standardise",
  "F_get_centres",
  
  "F_fit_classifier",
  "F_predict_class",
  
  "F_fit_detector",
  "F_Dscore",
  
  "F_fit_models",
  
  "F_threshold",
  "F_calibrate_clean",
  
  "F_evaluate_A",
  "F_auc",
  "F_evaluate_D",
  "F_evaluate_drift",
  
  "F_run_case"
)

F_parallel <- function(jobs, FUN,
                       extra_exports = character()) {
  
  if (F_cfg$workers == 1L) {
    return(lapply(jobs, FUN))
  }
  
  cl <- makePSOCKcluster(
    F_cfg$workers
  )
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  clusterExport(
    
    cl,
    
    varlist = unique(
      c(F_exports, extra_exports)
    ),
    
    envir = .GlobalEnv
  )
  
  output <- vector(
    "list",
    length(jobs)
  )
  
  batches <- split(
    
    seq_along(jobs),
    
    ceiling(
      seq_along(jobs)/F_cfg$workers
    )
  )
  
  for (ids in batches) {
    
    output[ids] <- parLapplyLB(
      cl,
      jobs[ids],
      FUN
    )
    
    cat(
      
      "Completed:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        
        as.numeric(
          
          difftime(
            Sys.time(),
            F_start,
            units = "mins"
          )
        ),
        
        2
      ),
      
      "\n"
    )
    
    gc(verbose = FALSE)
  }
  
  output
}

# ============================================================
# 26. COMPUTATIONAL SCALE
# ============================================================

F_training_datasets <-
  
  length(F_families) *
  
  F_cfg$train_N *
  
  F_cfg$reference_reps

F_datasets_per_condition <-
  
  length(F_families) *
  
  (
    
    F_cfg$calibration_N +
      
      3*F_cfg$test_N
  )

F_total_datasets <-
  
  F_training_datasets +
  
  F_datasets_per_condition*nrow(F_cases)

F_total_observations <-
  
  F_training_datasets*F_cfg$train_n +
  
  F_datasets_per_condition*sum(F_cases$n)

cat("\n========================================\n")
cat("F1-F6 COMPUTATIONAL SCALE\n")
cat("========================================\n\n")

cat(
  "Distinct training equations:",
  sum(F_coef_bank$role == "Training"),
  "\n"
)

cat(
  "Training datasets:",
  F_training_datasets,
  "\n"
)

cat(
  "Experimental conditions:",
  nrow(F_cases),
  "\n"
)

cat(
  "Total datasets:",
  format(F_total_datasets, big.mark = ","),
  "\n"
)

cat(
  "Total generated observations:",
  format(
    F_total_observations,
    big.mark = ",",
    scientific = FALSE
  ),
  "\n\n"
)

# ============================================================
# 27. GENERATE TRAINING FINGERPRINTS
# ============================================================

cat("\nSTAGE 1: CLEAN TRAINING BANK\n\n")

F_training <- F_parallel(
  
  as.list(F_families),
  
  F_get_train
)

names(F_training) <- F_families

# ============================================================
# 28. FIT ALL MODELS
# ============================================================

cat("\nSTAGE 2: FIT CLASSIFIERS AND DETECTORS\n\n")

F_models <- F_fit_models(
  F_training
)

# Release raw training matrices from RAM.
# They are still available in the checkpoint directory.

rm(F_training)
gc(verbose = FALSE)

# ============================================================
# 29. ESTABLISH CLEAN BASELINE AND FROZEN THRESHOLDS
# ============================================================

cat("\nSTAGE 3: CLEAN BASELINE\n\n")

F_baseline <- F_get_case(
  as.list(F_cases[1, ])
)

F_frozen <- F_calibrate_clean(
  F_models,
  F_baseline
)

F_atomic_save(
  
  list(
    
    configuration = F_cfg,
    
    coefficients = F_coef_bank,
    
    models = F_models,
    
    thresholds = F_frozen
  ),
  
  "PowerScan_F_trained_models.rds"
)

# ============================================================
# 30. RUN ALL F1-F6 CONDITIONS
# ============================================================

cat("\nSTAGE 4: ROBUSTNESS EXPERIMENTS\n\n")

F_jobs <- lapply(
  
  seq_len(nrow(F_cases)),
  
  function(i) {
    as.list(F_cases[i, ])
  }
)

F_raw <- F_parallel(
  
  F_jobs,
  
  F_run_case,
  
  extra_exports = c(
    
    "F_models",
    
    "F_baseline",
    
    "F_frozen"
  )
)

# ============================================================
# 31. COLLECT RESULTS
# ============================================================

F_A_family <- do.call(
  
  rbind,
  
  lapply(
    F_raw,
    function(R) R$A
  )
)

F_D_family <- do.call(
  
  rbind,
  
  lapply(
    F_raw,
    function(R) R$D
  )
)

F_drift_family <- do.call(
  
  rbind,
  
  lapply(
    F_raw,
    function(R) R$drift
  )
)

F_effective_n <- data.frame(
  
  condition = F_cases$id,
  
  original_n = F_cases$n,
  
  effective_n = vapply(
    
    F_raw,
    
    function(R) R$effective_n,
    
    numeric(1)
  )
)

# ============================================================
# 32. A-STYLE FUNCTIONAL RECOGNITION SUMMARY
# ============================================================

F_A <- aggregate(
  
  accuracy ~
    
    condition +
    category +
    method,
  
  data = F_A_family,
  
  FUN = mean
)

F_A_clean <- subset(
  F_A,
  condition == "Clean"
)

F_A$clean_accuracy <- F_A_clean$accuracy[
  
  match(
    
    F_A$method,
    
    F_A_clean$method
  )
]

F_A$change_pp <-
  
  F_A$accuracy -
  
  F_A$clean_accuracy

F_A <- F_A[
  
  order(
    
    match(
      F_A$condition,
      F_cases$id
    ),
    
    -F_A$accuracy
  ),
  
]

rownames(F_A) <- NULL

# ============================================================
# 33. D-STYLE DISTORTION DETECTION SUMMARY
# ============================================================

F_D <- aggregate(
  
  cbind(
    FP,
    TPR04,
    TPR08,
    TPR,
    BA,
    AUROC
  ) ~
    
    condition +
    category +
    method +
    detector +
    protocol,
  
  data = F_D_family,
  
  FUN = mean
)

F_D_clean <- subset(
  F_D,
  condition == "Clean"
)

F_D_key <- function(d) {
  
  paste(
    d$method,
    d$detector,
    d$protocol,
    sep = "__"
  )
}

index <- match(
  
  F_D_key(F_D),
  
  F_D_key(F_D_clean)
)

F_D$clean_FP <- F_D_clean$FP[index]
F_D$clean_TPR <- F_D_clean$TPR[index]
F_D$clean_BA <- F_D_clean$BA[index]

F_D$FP_change_pp <-
  F_D$FP-F_D$clean_FP

F_D$TPR_change_pp <-
  F_D$TPR-F_D$clean_TPR

F_D$BA_change_pp <-
  F_D$BA-F_D$clean_BA

F_D <- F_D[
  
  order(
    
    match(
      F_D$condition,
      F_cases$id
    ),
    
    F_D$protocol,
    
    -F_D$BA
  ),
  
]

rownames(F_D) <- NULL

# ============================================================
# 34. FINGERPRINT DRIFT SUMMARY
# ============================================================

F_drift <- aggregate(
  
  cbind(
    mean_drift,
    median_drift,
    p90_drift
  ) ~
    
    condition +
    category +
    method,
  
  data = F_drift_family,
  
  FUN = mean
)

F_drift <- F_drift[
  
  order(
    
    match(
      F_drift$condition,
      F_cases$id
    ),
    
    F_drift$mean_drift
  ),
  
]

# ============================================================
# 35. ROBUSTNESS CHAMPIONSHIP
#
# Exclude Clean and F6 from the corruption average.
#
# F6 is sample-size scaling, not corruption.
#
# Report average loss and worst-case performance.
# ============================================================

F_A_corruption <- subset(
  
  F_A,
  
  category %in% paste0("F", 1:5)
)

F_A_robustness <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      F_A_corruption,
      F_A_corruption$method
    ),
    
    function(d) {
      
      data.frame(
        
        method = d$method[1],
        
        clean_accuracy = d$clean_accuracy[1],
        
        mean_accuracy = mean(d$accuracy),
        
        mean_change_pp = mean(d$change_pp),
        
        worst_accuracy = min(d$accuracy),
        
        worst_change_pp = min(d$change_pp)
      )
    }
  )
)

F_A_robustness <- F_A_robustness[
  
  order(
    -F_A_robustness$mean_accuracy
  ),
  
]

rownames(F_A_robustness) <- NULL

F_D_corruption <- subset(
  
  F_D,
  
  category %in% paste0("F", 1:5)
)

F_D_robustness <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      F_D_corruption,
      
      F_D_key(F_D_corruption)
    ),
    
    function(d) {
      
      data.frame(
        
        method = d$method[1],
        
        detector = d$detector[1],
        
        protocol = d$protocol[1],
        
        clean_BA = d$clean_BA[1],
        
        mean_BA = mean(d$BA),
        
        mean_BA_change_pp =
          mean(d$BA_change_pp),
        
        mean_FP = mean(d$FP),
        
        worst_FP = max(d$FP),
        
        mean_TPR = mean(d$TPR),
        
        worst_BA = min(d$BA),
        
        mean_AUROC = mean(d$AUROC)
      )
    }
  )
)

F_D_robustness <- F_D_robustness[
  
  order(
    
    F_D_robustness$protocol,
    
    -F_D_robustness$mean_BA
  ),
  
]

rownames(F_D_robustness) <- NULL

# ============================================================
# 36. RESULTS BY F1-F5 CATEGORY
# ============================================================

F_A_category <- aggregate(
  
  cbind(
    accuracy,
    change_pp
  ) ~
    
    category +
    method,
  
  data = F_A_corruption,
  
  FUN = mean
)

F_D_category <- aggregate(
  
  cbind(
    FP,
    TPR,
    BA,
    AUROC,
    BA_change_pp
  ) ~
    
    category +
    method +
    detector +
    protocol,
  
  data = F_D_corruption,
  
  FUN = mean
)

# ============================================================
# 37. F6 SAMPLE SIZE SCALING
#
# Clean 400-observation baseline included.
# ============================================================

F_A_n <- subset(
  
  F_A,
  
  category %in% c(
    "Baseline",
    "F6"
  )
)

F_A_n$n <- F_cases$n[
  
  match(
    F_A_n$condition,
    F_cases$id
  )
]

F_A_n <- F_A_n[
  
  order(
    F_A_n$n,
    -F_A_n$accuracy
  ),
  
]

F_D_n <- subset(
  
  F_D,
  
  category %in% c(
    "Baseline",
    "F6"
  )
)

F_D_n$n <- F_cases$n[
  
  match(
    F_D_n$condition,
    F_cases$id
  )
]

F_D_n <- F_D_n[
  
  order(
    F_D_n$n,
    F_D_n$protocol,
    -F_D_n$BA
  ),
  
]

# ============================================================
# 38. ROBUST POWERSCAN VS ORIGINAL POWERSCAN
# ============================================================

F_A_original <- subset(
  F_A,
  method == "PS1_Signed"
)

F_A_winsor <- subset(
  F_A,
  method == "PS1_Winsor"
)

F_A_winsor_gain <- merge(
  
  F_A_original[
    ,
    c(
      "condition",
      "category",
      "accuracy"
    )
  ],
  
  F_A_winsor[
    ,
    c(
      "condition",
      "category",
      "accuracy"
    )
  ],
  
  by = c(
    "condition",
    "category"
  ),
  
  suffixes = c(
    "_Original",
    "_Winsor"
  )
)

F_A_winsor_gain$Gain_pp <-
  
  F_A_winsor_gain$accuracy_Winsor -
  
  F_A_winsor_gain$accuracy_Original

F_D_original <- subset(
  F_D,
  method == "PS1_Signed"
)

F_D_winsor <- subset(
  F_D,
  method == "PS1_Winsor"
)

F_D_winsor_gain <- merge(
  
  F_D_original[
    ,
    c(
      "condition",
      "detector",
      "protocol",
      "FP",
      "TPR",
      "BA"
    )
  ],
  
  F_D_winsor[
    ,
    c(
      "condition",
      "detector",
      "protocol",
      "FP",
      "TPR",
      "BA"
    )
  ],
  
  by = c(
    "condition",
    "detector",
    "protocol"
  ),
  
  suffixes = c(
    "_Original",
    "_Winsor"
  )
)

F_D_winsor_gain$BA_gain_pp <-
  
  F_D_winsor_gain$BA_Winsor -
  
  F_D_winsor_gain$BA_Original

# ============================================================
# 39. SAVE EVERYTHING
# ============================================================

F_atomic_save(
  
  list(
    
    configuration = F_cfg,
    
    coefficients = F_coef_bank,
    
    conditions = F_cases,
    
    effective_n = F_effective_n,
    
    A = F_A,
    
    D = F_D,
    
    A_family = F_A_family,
    
    D_family = F_D_family,
    
    drift = F_drift,
    
    drift_family = F_drift_family,
    
    A_category = F_A_category,
    
    D_category = F_D_category,
    
    A_robustness = F_A_robustness,
    
    D_robustness = F_D_robustness,
    
    A_sample_size = F_A_n,
    
    D_sample_size = F_D_n,
    
    A_winsor_gain = F_A_winsor_gain,
    
    D_winsor_gain = F_D_winsor_gain,
    
    elapsed = Sys.time()-F_start
  ),
  
  "PowerScan_F1_F6_results.rds"
)

# ============================================================
# 40. PRINT CLEAN BASELINE
# ============================================================

cat("\n========================================\n")
cat("CLEAN BASELINE: FUNCTIONAL RECOGNITION\n")
cat("========================================\n\n")

print(
  
  subset(
    F_A,
    condition == "Clean"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nCLEAN BASELINE: DISTORTION DETECTION\n\n")

print(
  
  head(
    
    subset(
      
      F_D,
      
      condition == "Clean" &
        
        protocol == "Frozen"
    ),
    
    20
  ),
  
  row.names = FALSE,
  
  digits = 5
)

# ============================================================
# 41. PRINT OVERALL ROBUSTNESS
# ============================================================

cat("\n========================================\n")
cat("A-STYLE ROBUSTNESS CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  
  F_A_robustness,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nD-STYLE ROBUSTNESS: FROZEN THRESHOLDS\n\n")

print(
  
  head(
    
    subset(
      F_D_robustness,
      protocol == "Frozen"
    ),
    
    20
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nD-STYLE ROBUSTNESS: RECALIBRATED\n\n")

print(
  
  head(
    
    subset(
      F_D_robustness,
      protocol == "Recalibrated"
    ),
    
    20
  ),
  
  row.names = FALSE,
  
  digits = 5
)

# ============================================================
# 42. F1-F5 CATEGORY BREAKDOWN
# ============================================================

F_selected <- c(
  
  "PS1_Signed",
  
  "PS1_R2",
  
  "PS1_Winsor",
  
  "PS1_RankY",
  
  "PS3_R2",
  
  "PS_All",
  
  "Polynomial5",
  
  "Polynomial21",
  
  "Direct_R2",
  
  "Direct_BIC"
)

cat("\nA-STYLE PERFORMANCE BY CATEGORY\n\n")

print(
  
  subset(
    
    F_A_category,
    
    method %in% F_selected
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nD-STYLE PERFORMANCE BY CATEGORY\n\n")

print(
  
  subset(
    
    F_D_category,
    
    method %in% F_selected &
      
      detector == "Nearest_Centre"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

# ============================================================
# 43. F6 SAMPLE SIZE SCALING
# ============================================================

cat("\n========================================\n")
cat("F6: FUNCTIONAL RECOGNITION VS SAMPLE SIZE\n")
cat("========================================\n\n")

print(
  
  subset(
    
    F_A_n,
    
    method %in% c(
      
      "PS1_Signed",
      
      "PS1_R2",
      
      "PS3_R2",
      
      "Polynomial5",
      
      "Direct_R2",
      
      "Direct_BIC"
    )
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nF6: DISTORTION DETECTION VS SAMPLE SIZE\n\n")

print(
  
  subset(
    
    F_D_n,
    
    method %in% c(
      
      "PS1_Signed",
      
      "PS1_R2",
      
      "Polynomial5",
      
      "Direct_R2"
    ) &
      
      detector == "Nearest_Centre"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

# ============================================================
# 44. WINSORISATION EFFECT
# ============================================================

cat("\nWINSORISED POWERSCAN: A-STYLE\n\n")

print(
  
  subset(
    
    F_A_winsor_gain,
    
    category %in% c(
      "Baseline",
      "F1",
      "F2",
      "F4"
    )
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nWINSORISED POWERSCAN: D-STYLE\n\n")

print(
  
  subset(
    
    F_D_winsor_gain,
    
    detector == "Nearest_Centre" &
      
      protocol == "Frozen"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

# ============================================================
# 45. FINAL SUMMARY
# ============================================================

cat("\nEFFECTIVE SAMPLE SIZES\n\n")

print(
  F_effective_n,
  row.names = FALSE
)

cat("\n========================================\n")
cat("POWERSCAN F1-F6 COMPLETED\n")
cat("========================================\n\n")

cat(
  "Training equations:",
  sum(F_coef_bank$role == "Training"),
  "\n"
)

cat(
  "Simulated datasets:",
  format(
    F_total_datasets,
    big.mark = ","
  ),
  "\n"
)

cat(
  "Simulated observations:",
  format(
    F_total_observations,
    big.mark = ",",
    scientific = FALSE
  ),
  "\n"
)

print(Sys.time()-F_start)




print(F_A_robustness, row.names = FALSE)

print(
  head(subset(F_D_robustness,
              protocol == "Frozen"), 20),
  row.names = FALSE
)

print(
  head(subset(F_D_robustness,
              protocol == "Recalibrated"), 20),
  row.names = FALSE
)

print(
  subset(F_D_category,
         method == "PS1_Signed" &
           detector == "Nearest_Centre"),
  row.names = FALSE
)

print(
  subset(F_D_n,
         method == "PS1_Signed" &
           detector == "Nearest_Centre"),
  row.names = FALSE
)

print(Sys.time()-F_start)


