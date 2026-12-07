# ============================================================
# PowerScan D7
# Independent validation of relationship-distortion detection
# ============================================================

library(parallel)
library(RANN)
library(splines)

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

CFG <- list(
  seed = 7077L,
  workers = 4L,
  n = 400L,
  train_eq = 5000L,
  cal_eq = 500L,
  test_eq = 500L,
  noise = 0.5,
  strengths = c(0.5, 1.5),
  powers = -10:10,
  alpha = 0.05,
  bootstrap = 2000L,
  integration_grid = 1024L
)

FAMILIES <- c(
  "Linear",
  "Quadratic",
  "Logarithmic",
  "Inverse",
  "Sinusoidal"
)

MECHANISMS <- c(
  "Additive_Linear",
  "Additive_Quadratic",
  "Multiplicative"
)

CONDITIONS <- data.frame(
  Condition = c(
    "Normal",
    "Linear_04",
    "Linear_08",
    "Nonlinear_04",
    "Nonlinear_08"
  ),
  Link = c(
    "Linear",
    "Linear",
    "Linear",
    "Nonlinear",
    "Nonlinear"
  ),
  Rho = c(0, 0.4, 0.8, 0.4, 0.8),
  stringsAsFactors = FALSE
)

GROUPS <- expand.grid(
  Family = FAMILIES,
  Mechanism = MECHANISMS,
  Strength = CFG$strengths,
  stringsAsFactors = FALSE
)

GROUPS$Group <- seq_len(nrow(GROUPS))

CACHE <- "PowerScan_D7_cache"
dir.create(CACHE, showWarnings = FALSE)

signature <- list(
  version = "D7_v1",
  config = CFG,
  groups = GROUPS,
  conditions = CONDITIONS,
  R = R.version.string,
  RANN = as.character(packageVersion("RANN"))
)

manifest <- file.path(CACHE, "manifest.rds")

if (file.exists(manifest)) {
  if (!identical(readRDS(manifest), signature)) {
    stop("Cache mismatch. Use a new cache directory.")
  }
} else {
  saveRDS(signature, manifest)
}

# ------------------------------------------------------------
# 2. Numerical utilities
# ------------------------------------------------------------

zscore <- function(x) {
  
  x <- x - mean(x)
  s <- sqrt(mean(x^2))
  
  if (!is.finite(s) || s < 1e-12) {
    return(rep(0, length(x)))
  }
  
  x/s
}

standardise_columns <- function(Z) {
  
  Z <- as.matrix(Z)
  
  Z <- sweep(Z, 2, colMeans(Z), "-")
  
  s <- sqrt(colMeans(Z^2))
  s[!is.finite(s) | s < 1e-12] <- 1
  
  sweep(Z, 2, s, "/")
}

cor_features <- function(Z, y) {
  
  Z <- standardise_columns(Z)
  y <- zscore(y)
  
  as.numeric(crossprod(Z, y)/length(y))
}

power_transform <- function(x, p) {
  
  if (p == 0) {
    log(x)
  } else {
    expm1(p*log(x))/p
  }
}

truncated_normal <- function(n) {
  
  x <- rnorm(n, sd = 2000/3)
  
  bad <- abs(x) > 2000
  
  while (any(bad)) {
    
    x[bad] <- rnorm(sum(bad), sd = 2000/3)
    
    bad <- abs(x) > 2000
  }
  
  x
}

# ------------------------------------------------------------
# 3. Random regression equations
# ------------------------------------------------------------

raw_function <- function(x, theta, family) {
  
  a <- theta[1]
  b <- theta[2]
  c <- theta[3]
  d <- theta[4]
  
  coefficient_sd <- 2000/3
  
  shift <- 0.5*exp(
    0.5*c/coefficient_sd
  )
  
  frequency <- 2*exp(
    0.5*c/coefficient_sd
  )
  
  phase <- pi*d/(3*coefficient_sd)
  
  switch(
    family,
    
    Linear =
      a + b*x,
    
    Quadratic =
      a + b*x + c*x^2,
    
    Logarithmic =
      a + b*log(x + shift),
    
    Inverse =
      a + b/(x + shift),
    
    Sinusoidal =
      a + b*sin(frequency*x + phase),
    
    stop("Unknown family")
  )
}

make_equations <- function(N, family, cfg) {
  
  # Deterministic quadrature grid for approximating
  # population means and variances under U(0.5,6).
  
  grid <- 0.5 + 5.5*(
    (seq_len(cfg$integration_grid)-0.5) /
      cfg$integration_grid
  )
  
  ans <- matrix(
    NA_real_,
    nrow = N,
    ncol = 6
  )
  
  for (i in seq_len(N)) {
    
    repeat {
      
      theta <- truncated_normal(4)
      
      f <- raw_function(grid, theta, family)
      
      mu <- mean(f)
      
      s <- sqrt(mean((f-mu)^2))
      
      if (is.finite(s) && s > 1e-8) {
        break
      }
    }
    
    ans[i, ] <- c(theta, mu, s)
  }
  
  colnames(ans) <- c(
    "a", "b", "c", "d",
    "Population_Mean",
    "Population_SD"
  )
  
  ans
}

standardised_function <- function(x, eq, family) {
  
  f <- raw_function(x, eq[1:4], family)
  
  (f-eq[5])/eq[6]
}

# ------------------------------------------------------------
# 4. Data generation
# ------------------------------------------------------------

make_draws <- function(eq, family, cfg) {
  
  U <- rnorm(cfg$n)
  V <- rnorm(cfg$n)
  E <- rnorm(cfg$n, sd = cfg$noise)
  
  u <- pnorm(U)
  
  x <- 0.5 + 5.5*u
  
  f <- standardised_function(
    x, eq, family
  )
  
  # Folded probability integral transformation.
  #
  # H(U) is marginally standard normal but is
  # non-monotonically related to U.
  
  folded <- 2*abs(u-0.5)
  
  folded <- pmin(
    pmax(folded, 1e-12),
    1-1e-12
  )
  
  H <- qnorm(folded)
  
  list(
    x = x,
    U = U,
    V = V,
    H = H,
    E = E,
    f = f
  )
}

generate_response <- function(
    draws, mechanism, strength,
    rho, link = "Linear") {
  
  association <- if (link == "Linear") {
    draws$U
  } else {
    draws$H
  }
  
  Z <- rho*association +
    sqrt(1-rho^2)*draws$V
  
  latent_effect <- switch(
    mechanism,
    
    Additive_Linear =
      Z,
    
    Additive_Quadratic =
      (Z^2-1)/sqrt(2),
    
    Multiplicative =
      draws$f*Z,
    
    stop("Unknown mechanism")
  )
  
  draws$f +
    strength*latent_effect +
    draws$E
}

# ------------------------------------------------------------
# 5. Alternative basis representations
# ------------------------------------------------------------

legendre_basis <- function(u, degree) {
  
  z <- 2*u-1
  
  P <- matrix(
    0,
    nrow = length(z),
    ncol = degree+1
  )
  
  P[, 1] <- 1
  
  if (degree >= 1) {
    P[, 2] <- z
  }
  
  if (degree >= 2) {
    
    for (k in 2:degree) {
      
      P[, k+1] <- (
        (2*k-1)*z*P[, k] -
          (k-1)*P[, k-1]
      )/k
    }
  }
  
  P[, -1, drop = FALSE]
}

gaussian_basis <- function(u) {
  
  centres <- seq(0, 1, length.out = 21)
  
  exp(
    -0.5*(outer(u, centres, "-")/0.1)^2
  )
}

fourier_basis <- function(u) {
  
  angle <- outer(u, 2*pi*(1:10))
  
  cbind(
    u,
    sin(angle),
    cos(angle)
  )
}

spline_basis <- function(u) {
  
  splines::bs(
    u,
    knots = seq(0, 1, length.out = 20)[-c(1,20)],
    degree = 3,
    intercept = FALSE,
    Boundary.knots = c(0,1)
  )
}

# ------------------------------------------------------------
# 6. Conditional moment representation
# ------------------------------------------------------------

conditional_moments <- function(u, y, bins = 10) {
  
  group <- pmin(
    bins,
    floor(u*bins)+1
  )
  
  means <- numeric(bins)
  variances <- numeric(bins)
  
  for (j in seq_len(bins)) {
    
    yy <- y[group == j]
    
    if (length(yy) >= 2) {
      
      means[j] <- mean(yy)
      
      variances[j] <- mean(
        (yy-mean(yy))^2
      )
      
    } else {
      
      means[j] <- mean(y)
      variances[j] <- var(y)
    }
  }
  
  c(means, variances)
}

# ------------------------------------------------------------
# 7. Residual statistics
# ------------------------------------------------------------

residual_statistics <- function(e) {
  
  e <- zscore(e)
  
  c(
    MAE = mean(abs(e)),
    Skewness = abs(mean(e^3)),
    Kurtosis = mean(e^4)-3,
    Max = max(abs(e))
  )
}

# ------------------------------------------------------------
# 8. Feature extraction
# ------------------------------------------------------------

extract_features <- function(x, y, true_f, cfg) {
  
  n <- length(y)
  
  u <- (x-0.5)/5.5
  
  yc <- zscore(y)
  
  # ----------------------------------------------------------
  # PowerScan
  # ----------------------------------------------------------
  
  extended_powers <- seq(
    min(cfg$powers)-1,
    max(cfg$powers)+1
  )
  
  Z <- vapply(
    extended_powers,
    function(p) power_transform(x, p),
    numeric(n)
  )
  
  Z <- standardise_columns(Z)
  
  central <- match(
    cfg$powers,
    extended_powers
  )
  
  Z1 <- Z[, central, drop = FALSE]
  
  signed <- as.numeric(
    crossprod(Z1, yc)/n
  )
  
  signed <- pmax(-1, pmin(1, signed))
  
  R2 <- signed^2
  
  # PS3
  
  PS3 <- vapply(
    central,
    function(j) {
      
      H <- Z[, (j-1):(j+1), drop = FALSE]
      
      e <- qr.resid(
        qr(H, tol = 1e-9),
        yc
      )
      
      max(0, min(1, 1-mean(e^2)))
    },
    numeric(1)
  )
  
  # Residual-augmented fingerprints
  
  E <- matrix(
    yc,
    nrow = n,
    ncol = length(signed)
  ) - sweep(Z1, 2, signed, "*")
  
  E <- standardise_columns(E)
  
  PS_All <- c(
    R2,
    colMeans(abs(E)),
    abs(colMeans(E^3)),
    colMeans(E^4)-3,
    apply(abs(E), 2, max)
  )
  
  # ----------------------------------------------------------
  # Alternative transformation dictionaries
  # ----------------------------------------------------------
  
  P21 <- legendre_basis(u, 21)
  
  Polynomial21 <- cor_features(P21, y)
  
  Polynomial5 <- Polynomial21[1:5]
  
  Gaussian21 <- cor_features(
    gaussian_basis(u),
    y
  )
  
  Fourier21 <- cor_features(
    fourier_basis(u),
    y
  )
  
  Spline21 <- cor_features(
    spline_basis(u),
    y
  )
  
  # ----------------------------------------------------------
  # Conventional regression and residual diagnostics
  # ----------------------------------------------------------
  
  P5 <- P21[, 1:5, drop = FALSE]
  
  fit5 <- lm.fit(
    cbind(1, P5),
    y
  )
  
  e5 <- fit5$residuals
  
  R2_poly5 <- 1 -
    sum(e5^2)/sum((y-mean(y))^2)
  
  Conventional <- c(
    Pearson = cor(x,y),
    Spearman = cor(x,y,method = "spearman"),
    Polynomial_R2 = R2_poly5
  )
  
  Residual5 <- c(
    residual_statistics(e5),
    cor_features(P5, e5^2)
  )
  
  CondMoments <- conditional_moments(
    u, yc
  )
  
  # ----------------------------------------------------------
  # Privileged oracle benchmark
  #
  # Uses the exact original regression function.
  # Not directly comparable with observable-only features.
  # ----------------------------------------------------------
  
  oracle_residual <- y-true_f
  
  Oracle <- c(
    mean(oracle_residual),
    sd(oracle_residual),
    cov(true_f,y)/var(true_f),
    residual_statistics(oracle_residual),
    conditional_moments(u, oracle_residual)
  )
  
  features <- list(
    PS1_Signed = signed,
    PS1_R2 = R2,
    PS3_R2 = PS3,
    PS_All = PS_All,
    Polynomial5 = Polynomial5,
    Polynomial21 = Polynomial21,
    Gaussian21 = Gaussian21,
    Fourier21 = Fourier21,
    Spline21 = Spline21,
    Conventional = Conventional,
    Residual5 = Residual5,
    CondMoments = CondMoments,
    Oracle = Oracle
  )
  
  if (any(!is.finite(unlist(features)))) {
    stop("Non-finite feature detected.")
  }
  
  features
}

# ------------------------------------------------------------
# 9. Simulate and extract one dataset
# ------------------------------------------------------------

simulate_features <- function(
    eq, group, cfg, rho = 0,
    link = "Linear", draws = NULL) {
  
  if (is.null(draws)) {
    
    draws <- make_draws(
      eq, group$Family, cfg
    )
  }
  
  y <- generate_response(
    draws = draws,
    mechanism = group$Mechanism,
    strength = group$Strength,
    rho = rho,
    link = link
  )
  
  extract_features(
    draws$x,
    y,
    draws$f,
    cfg
  )
}

allocate_features <- function(example, n) {
  
  lapply(
    example,
    function(v) {
      matrix(
        NA_real_,
        nrow = n,
        ncol = length(v)
      )
    }
  )
}

# ------------------------------------------------------------
# 10. Nearest-centre detector
# ------------------------------------------------------------

fit_detector <- function(A, B) {
  
  # Two independent reference datasets per equation.
  
  centres <- (A+B)/2
  
  # Estimate within-equation feature variability.
  
  within_sd <- sqrt(
    colMeans((A-B)^2)/2
  )
  
  between_sd <- apply(centres, 2, sd)
  
  # Numerical floors prevent excessive weighting
  # of nearly constant features.
  
  scale <- pmax(
    within_sd,
    1e-3*between_sd,
    1e-6
  )
  
  mu <- colMeans(centres)
  
  centres_scaled <- sweep(
    centres, 2, mu, "-"
  )
  
  centres_scaled <- sweep(
    centres_scaled, 2, scale, "/"
  )
  
  list(
    centres = centres_scaled,
    scale = scale,
    mu = mu,
    dimension = ncol(centres)
  )
}

score_detector <- function(model, X) {
  
  X <- sweep(X, 2, model$mu, "-")
  
  X <- sweep(X, 2, model$scale, "/")
  
  result <- RANN::nn2(
    data = model$centres,
    query = X,
    k = 1,
    eps = 0
  )
  
  as.numeric(result$nn.dists) /
    sqrt(model$dimension)
}

calibrate_threshold <- function(scores, alpha) {
  
  m <- length(scores)
  
  index <- ceiling((m+1)*(1-alpha))
  
  if (index > m) return(Inf)
  
  sort(scores)[index]
}

# ------------------------------------------------------------
# 11. Run one experimental group
# ------------------------------------------------------------

run_group <- function(group, cfg) {
  
  start <- proc.time()[["elapsed"]]
  
  set.seed(
    cfg$seed + 1000L*group$Group
  )
  
  total_eq <- cfg$train_eq +
    cfg$cal_eq +
    cfg$test_eq
  
  equations <- make_equations(
    total_eq,
    group$Family,
    cfg
  )
  
  train_ids <- seq_len(cfg$train_eq)
  
  cal_ids <- cfg$train_eq +
    seq_len(cfg$cal_eq)
  
  test_ids <- cfg$train_eq +
    cfg$cal_eq +
    seq_len(cfg$test_eq)
  
  # ----------------------------------------------------------
  # Reference bank
  # ----------------------------------------------------------
  
  for (i in train_ids) {
    
    a <- simulate_features(
      equations[i,],
      group, cfg
    )
    
    b <- simulate_features(
      equations[i,],
      group, cfg
    )
    
    if (i == 1) {
      
      REF_A <- allocate_features(
        a, cfg$train_eq
      )
      
      REF_B <- allocate_features(
        b, cfg$train_eq
      )
    }
    
    for (method in names(a)) {
      
      REF_A[[method]][i,] <- a[[method]]
      REF_B[[method]][i,] <- b[[method]]
    }
  }
  
  methods <- names(REF_A)
  
  models <- setNames(
    lapply(methods, function(method) {
      
      fit_detector(
        REF_A[[method]],
        REF_B[[method]]
      )
      
    }),
    methods
  )
  
  # ----------------------------------------------------------
  # Independent normal calibration datasets
  # ----------------------------------------------------------
  
  CAL <- allocate_features(
    a, cfg$cal_eq
  )
  
  for (i in seq_along(cal_ids)) {
    
    value <- simulate_features(
      equations[cal_ids[i],],
      group,
      cfg
    )
    
    for (method in methods) {
      CAL[[method]][i,] <- value[[method]]
    }
  }
  
  # ----------------------------------------------------------
  # Independent test equations
  # ----------------------------------------------------------
  
  C <- nrow(CONDITIONS)
  
  TEST <- allocate_features(
    a, cfg$test_eq*C
  )
  
  for (i in seq_along(test_ids)) {
    
    eq <- equations[test_ids[i],]
    
    # Shared underlying observations across conditions.
    # Only the latent association changes.
    
    draws <- make_draws(
      eq, group$Family, cfg
    )
    
    for (j in seq_len(C)) {
      
      value <- simulate_features(
        eq = eq,
        group = group,
        cfg = cfg,
        rho = CONDITIONS$Rho[j],
        link = CONDITIONS$Link[j],
        draws = draws
      )
      
      row <- (j-1)*cfg$test_eq+i
      
      for (method in methods) {
        
        TEST[[method]][row,] <-
          value[[method]]
      }
    }
  }
  
  # ----------------------------------------------------------
  # Frozen threshold evaluation
  # ----------------------------------------------------------
  
  SCORES <- list()
  DECISIONS <- list()
  THRESHOLDS <- numeric(length(methods))
  
  names(THRESHOLDS) <- methods
  
  SUMMARY <- list()
  
  for (method in methods) {
    
    model <- models[[method]]
    
    cal_scores <- score_detector(
      model,
      CAL[[method]]
    )
    
    threshold <- calibrate_threshold(
      cal_scores,
      cfg$alpha
    )
    
    test_scores <- score_detector(
      model,
      TEST[[method]]
    )
    
    S <- matrix(
      test_scores,
      nrow = cfg$test_eq,
      ncol = C
    )
    
    colnames(S) <- CONDITIONS$Condition
    
    detected <- S > threshold
    
    SCORES[[method]] <- S
    
    DECISIONS[[method]] <- detected
    
    THRESHOLDS[method] <- threshold
    
    rates <- colMeans(detected)
    
    FPR <- rates[1]
    
    TPR <- mean(rates[-1])
    
    SUMMARY[[method]] <- data.frame(
      Group = group$Group,
      Family = group$Family,
      Mechanism = group$Mechanism,
      Strength = group$Strength,
      Method = method,
      Features = model$dimension,
      FPR = 100*FPR,
      Linear_04 = 100*rates[2],
      Linear_08 = 100*rates[3],
      Nonlinear_04 = 100*rates[4],
      Nonlinear_08 = 100*rates[5],
      TPR = 100*TPR,
      BA = 100*(TPR+1-FPR)/2,
      row.names = NULL
    )
  }
  
  elapsed <- proc.time()[["elapsed"]]-start
  
  list(
    group = group,
    summary = do.call(rbind, SUMMARY),
    scores = SCORES,
    decisions = DECISIONS,
    thresholds = THRESHOLDS,
    equations = equations,
    elapsed_seconds = elapsed
  )
}

# ------------------------------------------------------------
# 12. Checkpointed parallel execution
# ------------------------------------------------------------

run_group_cached <- function(group, cfg, cache) {
  
  path <- file.path(
    cache,
    sprintf("group_%03d.rds", group$Group)
  )
  
  if (file.exists(path)) {
    
    cat("Loaded group", group$Group, "\n")
    
    return(readRDS(path))
  }
  
  result <- run_group(group, cfg)
  
  temporary <- paste0(path, ".tmp")
  
  saveRDS(result, temporary)
  
  if (!file.rename(temporary, path)) {
    stop("Checkpoint could not be saved.")
  }
  
  cat(
    "Completed group", group$Group,
    "|", group$Family,
    "|", group$Mechanism,
    "| strength", group$Strength,
    "|", round(result$elapsed_seconds/60,2),
    "min\n"
  )
  
  result
}

run_all_groups <- function() {
  
  cl <- makeCluster(
    CFG$workers,
    type = "PSOCK",
    outfile = ""
  )
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  clusterEvalQ(cl, {
    
    library(RANN)
    library(splines)
    
    NULL
  })
  
  exports <- c(
    "CONDITIONS",
    "zscore",
    "standardise_columns",
    "cor_features",
    "power_transform",
    "truncated_normal",
    "raw_function",
    "make_equations",
    "standardised_function",
    "make_draws",
    "generate_response",
    "legendre_basis",
    "gaussian_basis",
    "fourier_basis",
    "spline_basis",
    "conditional_moments",
    "residual_statistics",
    "extract_features",
    "simulate_features",
    "allocate_features",
    "fit_detector",
    "score_detector",
    "calibrate_threshold",
    "run_group",
    "run_group_cached"
  )
  
  clusterExport(
    cl,
    exports,
    envir = .GlobalEnv
  )
  
  tasks <- lapply(
    seq_len(nrow(GROUPS)),
    function(i) {
      as.list(GROUPS[i,])
    }
  )
  
  parLapplyLB(
    cl,
    tasks,
    run_group_cached,
    cfg = CFG,
    cache = CACHE
  )
}

# ------------------------------------------------------------
# 13. Start D7
# ------------------------------------------------------------

datasets_per_group <-
  2*CFG$train_eq +
  CFG$cal_eq +
  CFG$test_eq*nrow(CONDITIONS)

cat(
  "Total datasets:",
  datasets_per_group*nrow(GROUPS),
  "\n"
)

cat(
  "Total observations:",
  datasets_per_group*nrow(GROUPS)*CFG$n,
  "\n"
)

START <- Sys.time()

RESULTS <- run_all_groups()

WALL_TIME <- difftime(
  Sys.time(),
  START,
  units = "mins"
)

# ------------------------------------------------------------
# 14. Aggregate results
# ------------------------------------------------------------

DETAIL <- do.call(
  rbind,
  lapply(RESULTS, function(r) r$summary)
)

rownames(DETAIL) <- NULL

OVERALL <- aggregate(
  cbind(
    FPR,
    Linear_04,
    Linear_08,
    Nonlinear_04,
    Nonlinear_08,
    TPR,
    BA
  ) ~ Method,
  data = DETAIL,
  FUN = mean
)

OVERALL$Linear_TPR <- (
  OVERALL$Linear_04 +
    OVERALL$Linear_08
)/2

OVERALL$Nonlinear_TPR <- (
  OVERALL$Nonlinear_04 +
    OVERALL$Nonlinear_08
)/2

OVERALL <- OVERALL[
  order(-OVERALL$BA),
]

BY_FAMILY <- aggregate(
  cbind(FPR,TPR,BA) ~ Method+Family,
  DETAIL,
  mean
)

BY_MECHANISM <- aggregate(
  cbind(FPR,TPR,BA) ~ Method+Mechanism,
  DETAIL,
  mean
)

BY_STRENGTH <- aggregate(
  cbind(FPR,TPR,BA) ~ Method+Strength,
  DETAIL,
  mean
)

# ------------------------------------------------------------
# 15. Paired equation-level comparisons
# ------------------------------------------------------------
#
# Primary representation: PS1 signed correlation.
#
# Primary competitors:
# Gaussian21 and Polynomial5.
#
# These are selected before inspecting D7 results.
#
# Each test equation is the independent evaluation unit.
# Its normal and four distorted datasets are treated
# as a correlated cluster.
# ------------------------------------------------------------

PRIMARY <- "PS1_Signed"

PRIMARY_BENCHMARKS <- c(
  "Gaussian21",
  "Polynomial5"
)

SECONDARY_BENCHMARKS <- c(
  "PS1_R2",
  "PS3_R2",
  "PS_All",
  "Polynomial21",
  "Fourier21",
  "Spline21",
  "Conventional",
  "Residual5",
  "CondMoments"
)

BENCHMARKS <- c(
  PRIMARY_BENCHMARKS,
  SECONDARY_BENCHMARKS
)

equation_BA <- function(d) {
  
  # Balanced accuracy contribution per equation.
  
  TN <- 1-as.numeric(d[,1])
  
  TPR <- rowMeans(
    d[,-1,drop = FALSE]
  )
  
  (TN+TPR)/2
}

DIFFERENCES <- lapply(
  RESULTS,
  function(r) {
    
    a <- equation_BA(
      r$decisions[[PRIMARY]]
    )
    
    D <- vapply(
      BENCHMARKS,
      function(method) {
        
        b <- equation_BA(
          r$decisions[[method]]
        )
        
        100*(a-b)
      },
      numeric(CFG$test_eq)
    )
    
    colnames(D) <- BENCHMARKS
    
    D
  }
)

G <- length(DIFFERENCES)

group_means <- do.call(
  rbind,
  lapply(DIFFERENCES,colMeans)
)

ESTIMATES <- colMeans(group_means)

# ------------------------------------------------------------
# 16. Stratified paired bootstrap
# ------------------------------------------------------------
#
# Resample whole equations within each experimental group.
# All methods and conditions remain paired.
#
# Experimental groups are treated as fixed strata.
# ------------------------------------------------------------

set.seed(CFG$seed+900000L)

BOOT <- matrix(
  0,
  nrow = CFG$bootstrap,
  ncol = length(BENCHMARKS)
)

colnames(BOOT) <- BENCHMARKS

for (D in DIFFERENCES) {
  
  n <- nrow(D)
  
  W <- rmultinom(
    CFG$bootstrap,
    size = n,
    prob = rep(1/n,n)
  )
  
  BOOT <- BOOT +
    crossprod(W,D)/(n*G)
}

CI <- apply(
  BOOT,
  2,
  quantile,
  probs = c(0.025,0.975)
)

# Stratified paired standard error.
# Used for approximate normal tests.

VAR_EST <- Reduce(
  "+",
  lapply(
    DIFFERENCES,
    function(D) {
      
      apply(D,2,var)/nrow(D)
    }
  )
)/G^2

SE <- sqrt(VAR_EST)

P <- ifelse(
  SE > 0,
  2*pnorm(-abs(ESTIMATES/SE)),
  ifelse(ESTIMATES == 0,1,0)
)

PAIRED <- data.frame(
  Benchmark = BENCHMARKS,
  Difference_pp = as.numeric(ESTIMATES),
  SE = as.numeric(SE),
  CI_Lower = as.numeric(CI[1,]),
  CI_Upper = as.numeric(CI[2,]),
  P_value = as.numeric(P),
  Groups_Won = colSums(group_means > 0),
  Groups_Tied = colSums(group_means == 0),
  Groups_Lost = colSums(group_means < 0)
)

PAIRED$Comparison <- ifelse(
  PAIRED$Benchmark %in% PRIMARY_BENCHMARKS,
  "Primary",
  "Secondary"
)

PAIRED$P_Holm <- NA_real_

for (type in c("Primary","Secondary")) {
  
  i <- PAIRED$Comparison == type
  
  PAIRED$P_Holm[i] <- p.adjust(
    PAIRED$P_value[i],
    method = "holm"
  )
}

# ------------------------------------------------------------
# 17. Print results
# ------------------------------------------------------------

cat("\n========================================\n")
cat("D7: OVERALL RESULTS\n")
cat("========================================\n")

print(
  OVERALL,
  row.names = FALSE,
  digits = 5
)

cat("\n========================================\n")
cat("D7: LINEAR VS NONLINEAR DISTORTION\n")
cat("========================================\n")

print(
  OVERALL[,c(
    "Method",
    "FPR",
    "Linear_TPR",
    "Nonlinear_TPR",
    "BA"
  )],
  row.names = FALSE
)

cat("\n========================================\n")
cat("D7: PAIRED COMPARISONS\n")
cat("========================================\n")

print(
  PAIRED,
  row.names = FALSE
)

cat("\n========================================\n")
cat("D7: PERFORMANCE BY FUNCTIONAL FAMILY\n")
cat("========================================\n")

print(
  BY_FAMILY,
  row.names = FALSE
)

cat("\n========================================\n")
cat("D7: PERFORMANCE BY LATENT MECHANISM\n")
cat("========================================\n")

print(
  BY_MECHANISM,
  row.names = FALSE
)

cat("\n========================================\n")
cat("D7: PERFORMANCE BY LATENT STRENGTH\n")
cat("========================================\n")

print(
  BY_STRENGTH,
  row.names = FALSE
)

cat("\nWall time in minutes:\n")
print(WALL_TIME)

# ------------------------------------------------------------
# 18. Save results
# ------------------------------------------------------------

saveRDS(
  list(
    config = CFG,
    signature = signature,
    groups = GROUPS,
    conditions = CONDITIONS,
    results = RESULTS,
    detail = DETAIL,
    overall = OVERALL,
    by_family = BY_FAMILY,
    by_mechanism = BY_MECHANISM,
    by_strength = BY_STRENGTH,
    paired = PAIRED,
    bootstrap = BOOT,
    wall_time = WALL_TIME,
    session = sessionInfo()
  ),
  "PowerScan_D7_results.rds"
)

write.csv(
  OVERALL,
  "PowerScan_D7_summary.csv",
  row.names = FALSE
)

write.csv(
  DETAIL,
  "PowerScan_D7_detail.csv",
  row.names = FALSE
)

write.csv(
  BY_FAMILY,
  "PowerScan_D7_families.csv",
  row.names = FALSE
)

write.csv(
  BY_MECHANISM,
  "PowerScan_D7_mechanisms.csv",
  row.names = FALSE
)

write.csv(
  BY_STRENGTH,
  "PowerScan_D7_strength.csv",
  row.names = FALSE
)

write.csv(
  PAIRED,
  "PowerScan_D7_paired.csv",
  row.names = FALSE
)

cat("\nD7 COMPLETE\n")