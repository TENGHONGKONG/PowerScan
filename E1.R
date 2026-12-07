# ============================================================
# POWERSCAN E1
# Hidden population heterogeneity
#
# Intercept mixtures and slope mixtures
# Moment-matched Gaussian controls
# 5000 DISTINCT training equations
# Independent calibration and unseen testing
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)

E1_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

cfg <- list(
  n = 400L,
  train_N = 5000L,
  reference_reps = 2L,
  calibration_N = 1000L,
  test_N = 1000L,
  
  coef_sd = 2000/3,
  coef_limit = 2000,
  
  noise_sd = 2000/6,
  
  strengths = c(0.5, 1, 2),
  
  powers = -10:10,
  
  alpha = 0.05,
  k = 5L,
  shrinkage = 0.1,
  
  workers = 4L,
  seed = 7011L,
  
  resume = TRUE,
  cache_dir = "PowerScan_E1_cache"
)

dir.create(
  cfg$cache_dir,
  showWarnings = FALSE
)

cfg$cache_dir <- normalizePath(cfg$cache_dir)

# Optional RANN package accelerates nearest neighbours.
# Exact matrix-based fallback is provided.

# install.packages("RANN")

# ============================================================
# 2. EXPERIMENTAL DESIGN
# ============================================================

design <- expand.grid(
  scenario = c("Intercept", "Slope"),
  strength = cfg$strengths,
  stringsAsFactors = FALSE
)

design$id <- seq_len(nrow(design))

# ============================================================
# 3. GENERATE DISTINCT REGRESSION EQUATIONS
#
# Y = a + bX + error
#
# 5000 training equations
# 1000 independent calibration equations
# 1000 unseen testing equations
# ============================================================

set.seed(cfg$seed)

draw_coef <- function(N) {
  
  lower <- pnorm(
    -cfg$coef_limit,
    sd = cfg$coef_sd
  )
  
  upper <- pnorm(
    cfg$coef_limit,
    sd = cfg$coef_sd
  )
  
  qnorm(
    runif(N, lower, upper),
    sd = cfg$coef_sd
  )
}

total_coef_N <- cfg$train_N +
  cfg$calibration_N +
  cfg$test_N

coef_bank <- data.frame(
  coef_id = seq_len(total_coef_N),
  a = draw_coef(total_coef_N),
  b = draw_coef(total_coef_N)
)

coef_bank$role <- rep(
  c("Training", "Calibration", "Test"),
  c(
    cfg$train_N,
    cfg$calibration_N,
    cfg$test_N
  )
)

stopifnot(
  anyDuplicated(coef_bank[, c("a", "b")]) == 0L
)

train_bank <- subset(
  coef_bank,
  role == "Training"
)

calibration_bank <- subset(
  coef_bank,
  role == "Calibration"
)

test_bank <- subset(
  coef_bank,
  role == "Test"
)

print(table(coef_bank$role))

# ============================================================
# 4. DATA GENERATION
#
# Let G = -1 or +1 with equal probabilities.
#
# Intercept mixture:
# Y = a + bX + delta*G + error
#
# Slope mixture:
# Y = a + bX + delta*G*h(X) + error
#
# h(X) = population-standardised X
#
# Gaussian control:
# Y = a + bX + N(0, sigma^2 + delta^2*h(X)^2)
#
# IMPORTANT:
# Both populations have identical conditional
# means AND conditional variances.
# ============================================================

generate_data <- function(
    model,
    scenario,
    strength,
    mixture
) {
  
  n <- cfg$n
  
  x <- runif(n, 0.5, 6)
  
  h <- if (scenario == "Intercept") {
    
    rep(1, n)
    
  } else {
    
    (x-3.25)/(5.5/sqrt(12))
  }
  
  sigma <- cfg$noise_sd
  delta <- strength*sigma
  
  f <- model$a + model$b*x
  
  if (mixture) {
    
    G <- sample(
      c(-1, 1),
      n,
      replace = TRUE
    )
    
    y <- f +
      delta*G*h +
      rnorm(n, sd = sigma)
    
  } else {
    
    y <- f +
      
      rnorm(
        n,
        sd = sqrt(
          sigma^2 + delta^2*h^2
        )
      )
  }
  
  list(
    x = x,
    y = y,
    h = h
  )
}

# ============================================================
# 5. MATRIX UTILITIES
# ============================================================

unit_vector <- function(x) {
  
  x <- x-mean(x)
  
  x/max(
    sqrt(sum(x^2)),
    1e-12
  )
}

unit_columns <- function(X) {
  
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

profile_z <- function(X) {
  
  X <- sweep(
    X,
    1,
    rowMeans(X),
    "-"
  )
  
  s <- sqrt(
    rowSums(X^2)/(ncol(X)-1)
  )
  
  sweep(
    X,
    1,
    pmax(s, 1e-12),
    "/"
  )
}

# ============================================================
# 6. POWERSCAN BASIS
# ============================================================

power_matrix <- function(x, powers) {
  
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
  
  unit_columns(B)
}

# ============================================================
# 7. LEGENDRE POLYNOMIAL BASIS
# ============================================================

legendre_matrix <- function(x, degree = 21L) {
  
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
  
  unit_columns(
    P[, -1, drop = FALSE]
  )
}

# ============================================================
# 8. RESIDUAL MOMENTS
# ============================================================

residual_moments <- function(e) {
  
  z <- e-mean(e)
  
  z <- z/max(
    sqrt(mean(z^2)),
    1e-12
  )
  
  c(
    MAE = mean(abs(z)),
    Skewness = mean(z^3),
    Kurtosis = mean(z^4)-3,
    Moment6 = mean(z^6)
  )
}

# ============================================================
# 9. ESTIMATE CONDITIONAL GAUSSIAN VARIANCE
#
# Variance model:
#
# Var(error | X) = sigma2*(1 + t*h(X)^2)
#
# Parameters estimated separately from each dataset.
# No access to its true coefficients or group labels.
# ============================================================

conditional_standardise <- function(e, h) {
  
  if (sd(h^2) < 1e-12) {
    
    variance <- rep(
      mean(e^2),
      length(e)
    )
    
  } else {
    
    objective <- function(log_ratio) {
      
      ratio <- expm1(log_ratio)
      
      v <- 1 + ratio*h^2
      
      sigma2 <- mean(e^2/v)
      
      log(max(sigma2, 1e-12)) +
        mean(log(v))
    }
    
    fitted <- optimize(
      objective,
      interval = c(0, log(101))
    )
    
    ratio <- if (
      objective(0) <= fitted$objective
    ) {
      
      0
      
    } else {
      
      expm1(fitted$minimum)
    }
    
    v <- 1 + ratio*h^2
    
    sigma2 <- mean(e^2/v)
    
    variance <- sigma2*v
  }
  
  e/sqrt(
    pmax(variance, 1e-12)
  )
}

# ============================================================
# 10. DIRECT MIXTURE LIKELIHOOD SCORE
#
# Compare standard Gaussian residuals against
# symmetric Gaussian-mixture residuals with
# the same conditional variance.
#
# This is a plug-in likelihood score, not a
# fully optimised mixture regression MLE.
# ============================================================

log_cosh <- function(x) {
  
  abs(x) +
    log1p(exp(-2*abs(x))) -
    log(2)
}

mixture_score <- function(z, h) {
  
  ratios <- c(
    0,
    0.25,
    0.5,
    1,
    2,
    4,
    8,
    16,
    64
  )
  
  scores <- vapply(
    
    ratios,
    
    function(ratio) {
      
      q <- ratio*h^2 /
        (1+ratio*h^2)
      
      q <- pmin(q, 0.999)
      
      log_ratio <-
        
        -0.5*log(1-q) -
        
        0.5*(z^2+q)/(1-q) +
        
        0.5*z^2 +
        
        log_cosh(
          z*sqrt(q)/(1-q)
        )
      
      mean(log_ratio)
    },
    
    numeric(1)
  )
  
  max(scores)
}

# ============================================================
# 11. EXTRACT ALL FINGERPRINTS
# ============================================================

extract_features <- function(d) {
  
  x <- d$x
  y <- d$y
  
  yc <- unit_vector(y)
  
  extended <- -11:11
  
  Zext <- power_matrix(
    x,
    extended
  )
  
  Z <- Zext[
    ,
    match(cfg$powers, extended),
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # PS1 signed correlations and R-squared
  # ----------------------------------------------------------
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  # ----------------------------------------------------------
  # PS3 R-squared
  # ----------------------------------------------------------
  
  triple <- vapply(
    
    cfg$powers,
    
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
  # PowerScan residual matrix
  # ----------------------------------------------------------
  
  E <- matrix(
    yc,
    nrow = length(x),
    ncol = length(cfg$powers)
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
  
  ps_moment6 <- colMeans(E^6)
  
  ps_residual <- c(
    ps_mae,
    ps_skew,
    ps_kurt
  )
  
  # PowerScan squared-residual correlation profile
  
  ps_variance <- vapply(
    
    seq_along(cfg$powers),
    
    function(j) {
      
      sum(
        Z[, j] *
          unit_vector(E[, j]^2)
      )
    },
    
    numeric(1)
  )
  
  # ----------------------------------------------------------
  # Polynomial fingerprints
  # ----------------------------------------------------------
  
  P <- legendre_matrix(x)
  
  polynomial <- as.numeric(
    crossprod(P, yc)
  )
  
  # ----------------------------------------------------------
  # Conventional linear regression
  # ----------------------------------------------------------
  
  fit <- lm.fit(
    cbind(1, x),
    y
  )
  
  e <- fit$residuals
  
  ordinary_R2 <- 1 -
    
    sum(e^2) /
    
    sum((y-mean(y))^2)
  
  residual_stats <- residual_moments(e)
  
  # Jarque-Bera statistic
  
  JB <- length(e)/6 * (
    
    residual_stats["Skewness"]^2 +
      
      residual_stats["Kurtosis"]^2/4
  )
  
  # Shapiro-Wilk:
  # larger score means stronger departure from normality
  
  SW <- 1-as.numeric(
    shapiro.test(e)$statistic
  )
  
  # Squared-residual dependence on X
  
  variance_profile <- as.numeric(
    
    crossprod(
      P[, 1:5, drop = FALSE],
      unit_vector(e^2)
    )
  )
  
  # Auxiliary variance regression
  
  aux <- lm.fit(
    cbind(1, P[, 1:5, drop = FALSE]),
    e^2
  )
  
  BP <- length(e) * (
    
    1-sum(aux$residuals^2) /
      
      sum((e^2-mean(e^2))^2)
  )
  
  # ----------------------------------------------------------
  # Conditional normality diagnostics
  #
  # Account for possible heteroscedasticity
  # before examining the residual distribution.
  # ----------------------------------------------------------
  
  ez <- conditional_standardise(
    e,
    d$h
  )
  
  conditional_stats <- residual_moments(ez)
  
  conditional_JB <- length(ez)/6 * (
    
    conditional_stats["Skewness"]^2 +
      
      conditional_stats["Kurtosis"]^2/4
  )
  
  conditional_SW <- 1-as.numeric(
    shapiro.test(ez)$statistic
  )
  
  direct_mixture <- mixture_score(
    ez,
    d$h
  )
  
  # ----------------------------------------------------------
  # Return fingerprints
  # ----------------------------------------------------------
  
  list(
    
    Pearson = cor(x, y),
    
    Spearman = cor(x, y, method = "spearman"),
    
    Conventional3 = c(
      cor(x, y),
      cor(x, y, method = "spearman"),
      ordinary_R2
    ),
    
    Polynomial5 = polynomial[1:5],
    
    Polynomial21 = polynomial,
    
    ResidualMoments = residual_stats,
    
    ResidualKurtosis =
      unname(residual_stats["Kurtosis"]),
    
    JarqueBera = unname(JB),
    
    ShapiroWilk = SW,
    
    VarianceProfile = variance_profile,
    
    BreuschPaganStyle = BP,
    
    ConditionalMoments = conditional_stats,
    
    ConditionalKurtosis =
      unname(conditional_stats["Kurtosis"]),
    
    ConditionalJB = unname(conditional_JB),
    
    ConditionalSW = conditional_SW,
    
    MixtureScore = direct_mixture,
    
    PS1_Signed = signed,
    
    PS1_R2 = R2,
    
    PS3_R2 = triple,
    
    PS_MAE = ps_mae,
    
    PS_Skewness = ps_skew,
    
    PS_Kurtosis = ps_kurt,
    
    PS_Moment6 = ps_moment6,
    
    PS_Residual = ps_residual,
    
    PS_Variance = ps_variance,
    
    PS_All = c(
      signed,
      triple,
      ps_residual
    )
  )
}

# ============================================================
# 12. GENERATE FINGERPRINT BANK
#
# Store fingerprints only, not raw observations.
# ============================================================

generate_bank <- function(
    models,
    specification,
    mixture,
    reps = 1L
) {
  
  ids <- rep(
    seq_len(nrow(models)),
    each = reps
  )
  
  N <- length(ids)
  
  output <- NULL
  
  for (i in seq_len(N)) {
    
    model <- as.list(
      models[ids[i], ]
    )
    
    d <- generate_data(
      
      model,
      
      specification$scenario,
      
      specification$strength,
      
      mixture
    )
    
    features <- extract_features(d)
    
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
  
  output
}

# ============================================================
# 13. REFERENCE STANDARDISATION
# ============================================================

fit_scale <- function(X) {
  
  spread <- apply(X, 2, sd)
  
  spread[
    !is.finite(spread) |
      spread < 1e-8
  ] <- 1
  
  list(
    centre = colMeans(X),
    spread = spread
  )
}

standardise <- function(X, fitted) {
  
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
# 14. EXACT NEAREST-NEIGHBOUR DISTANCE
# ============================================================

nn_distance <- function(query, reference, k) {
  
  k <- min(
    k,
    nrow(reference)
  )
  
  if (requireNamespace("RANN", quietly = TRUE)) {
    
    nearest <- RANN::nn2(
      
      data = reference,
      
      query = query,
      
      k = k,
      
      eps = 0
    )
    
    return(
      rowMeans(nearest$nn.dists) /
        sqrt(ncol(reference))
    )
  }
  
  result <- numeric(nrow(query))
  
  reference_norm <- rowSums(reference^2)
  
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
    ) - 2*tcrossprod(Q, reference)
    
    D2[D2 < 0] <- 0
    
    if (k == 1L) {
      
      result[ids] <- sqrt(
        apply(D2, 1, min)
      )
      
    } else {
      
      result[ids] <- apply(
        
        D2,
        
        1,
        
        function(v) {
          
          mean(
            
            sqrt(
              
              sort(
                v,
                partial = k
              )[seq_len(k)]
            )
          )
        }
      )
    }
  }
  
  result/sqrt(ncol(reference))
}

# ============================================================
# 15. FOUR ANOMALY DETECTORS
#
# Same general design as D6.
# ============================================================

detector_scores <- function(reference, query) {
  
  fitted <- fit_scale(reference)
  
  R <- standardise(reference, fitted)
  Q <- standardise(query, fitted)
  
  # Pooled RMS
  
  pooled <- sqrt(rowMeans(Q^2))
  
  # Nearest standardised centre
  #
  # Two independent normal datasets per equation.
  # Estimate pooled within-equation variability.
  
  odd <- seq(
    1,
    nrow(reference),
    by = 2
  )
  
  even <- odd+1L
  
  A <- reference[odd, , drop = FALSE]
  B <- reference[even, , drop = FALSE]
  
  centres <- (A+B)/2
  
  within_sd <- sqrt(
    colMeans((A-B)^2)/2
  )
  
  invalid <- !is.finite(within_sd) |
    within_sd < 1e-8
  
  within_sd[invalid] <- fitted$spread[invalid]
  
  within_fit <- list(
    centre = fitted$centre,
    spread = within_sd
  )
  
  nearest <- nn_distance(
    
    standardise(query, within_fit),
    
    standardise(centres, within_fit),
    
    k = 1L
  )
  
  # KNN
  
  knn <- nn_distance(
    Q,
    R,
    k = cfg$k
  )
  
  # Regularised Mahalanobis
  
  covariance <- crossprod(R) /
    (nrow(R)-1)
  
  regularised <-
    
    (1-cfg$shrinkage)*covariance +
    
    cfg$shrinkage*diag(ncol(R))
  
  C <- chol(regularised)
  
  whitened <- t(
    forwardsolve(t(C), t(Q))
  )
  
  mahalanobis <- sqrt(
    rowMeans(whitened^2)
  )
  
  list(
    Pooled_RMS = pooled,
    Nearest_Centre = nearest,
    KNN = knn,
    Mahalanobis = mahalanobis
  )
}

# ============================================================
# 16. INDEPENDENT CALIBRATION
# ============================================================

calibrate_threshold <- function(scores) {
  
  k <- floor(
    cfg$alpha*(length(scores)+1)
  )
  
  if (k < 1L) return(Inf)
  
  sort(
    scores,
    decreasing = TRUE
  )[k]
}

# ============================================================
# 17. EVALUATE DETECTION PERFORMANCE
# ============================================================

evaluate <- function(
    scores,
    specification,
    method,
    representation,
    detector
) {
  
  N_cal <- cfg$calibration_N
  N_test <- cfg$test_N
  
  cal_ids <- seq_len(N_cal)
  
  normal_ids <- N_cal +
    seq_len(N_test)
  
  mixture_ids <- N_cal +
    N_test +
    seq_len(N_test)
  
  threshold <- calibrate_threshold(
    scores[cal_ids]
  )
  
  FP <- mean(
    scores[normal_ids] > threshold
  )
  
  TPR <- mean(
    scores[mixture_ids] > threshold
  )
  
  # Threshold-independent AUROC
  
  normal <- scores[normal_ids]
  positive <- scores[mixture_ids]
  
  ranks <- rank(
    c(normal, positive),
    ties.method = "average"
  )
  
  auc <- (
    
    sum(
      ranks[N_test+seq_len(N_test)]
    ) -
      
      N_test*(N_test+1)/2
    
  )/(N_test^2)
  
  data.frame(
    
    scenario = specification$scenario,
    
    strength = specification$strength,
    
    method = method,
    
    representation = representation,
    
    detector = detector,
    
    False_positive_pct = 100*FP,
    
    Detection_pct = 100*TPR,
    
    Balanced_accuracy_pct =
      50*(TPR+1-FP),
    
    AUROC = auc,
    
    Threshold = threshold
  )
}

# ============================================================
# 18. OPTIONAL INDIVIDUAL PROFILE STANDARDISATION
# ============================================================

profile_methods <- c(
  
  "PS1_Signed",
  "PS1_R2",
  "PS3_R2",
  
  "PS_MAE",
  "PS_Skewness",
  "PS_Kurtosis",
  "PS_Moment6",
  "PS_Variance",
  
  "Polynomial5",
  "Polynomial21"
)

# ============================================================
# 19. DIRECT STATISTICAL TEST SCORES
#
# These do not require nearest-neighbour detectors.
#
# Larger scores always indicate more evidence
# against conditional Gaussian normality.
# ============================================================

direct_methods <- c(
  
  "JarqueBera",
  
  "ShapiroWilk",
  
  "BreuschPaganStyle",
  
  "ConditionalJB",
  
  "ConditionalSW",
  
  "MixtureScore",
  
  "ResidualKurtosis",
  
  "ConditionalKurtosis"
)

# ============================================================
# 20. SAVE CHECKPOINT ATOMICALLY
# ============================================================

atomic_save <- function(object, path) {
  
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

# ============================================================
# 21. GENERATE OR RELOAD BANKS
# ============================================================

get_banks <- function(specification) {
  
  path <- file.path(
    
    cfg$cache_dir,
    
    sprintf(
      "bank_%02d.rds",
      specification$id
    )
  )
  
  signature <- list(
    
    version = "E1_v1",
    
    configuration = cfg,
    
    specification = specification,
    
    coefficients = coef_bank
  )
  
  if (cfg$resume && file.exists(path)) {
    
    old <- tryCatch(
      readRDS(path),
      error = function(e) NULL
    )
    
    if (
      
      !is.null(old) &&
      
      identical(
        old$signature,
        signature
      )
    ) {
      
      return(old)
    }
  }
  
  set.seed(
    cfg$seed+10000L*specification$id
  )
  
  # Normal reference bank
  
  reference <- generate_bank(
    
    train_bank,
    
    specification,
    
    mixture = FALSE,
    
    reps = cfg$reference_reps
  )
  
  # Independent normal calibration
  
  calibration <- generate_bank(
    
    calibration_bank,
    
    specification,
    
    mixture = FALSE
  )
  
  # Completely unseen normal equations
  
  normal <- generate_bank(
    
    test_bank,
    
    specification,
    
    mixture = FALSE
  )
  
  # Identical test coefficients, but now with
  # hidden population membership.
  #
  # Independent observations.
  
  mixture <- generate_bank(
    
    test_bank,
    
    specification,
    
    mixture = TRUE
  )
  
  result <- list(
    
    signature = signature,
    
    reference = reference,
    
    calibration = calibration,
    
    normal = normal,
    
    mixture = mixture
  )
  
  atomic_save(result, path)
  
  result
}

# ============================================================
# 22. RUN ONE EXPERIMENTAL GROUP
# ============================================================

run_group <- function(specification) {
  
  banks <- get_banks(specification)
  
  result_path <- file.path(
    
    cfg$cache_dir,
    
    sprintf(
      "result_%02d.rds",
      specification$id
    )
  )
  
  if (cfg$resume && file.exists(result_path)) {
    
    previous <- tryCatch(
      readRDS(result_path),
      error = function(e) NULL
    )
    
    if (
      
      !is.null(previous) &&
      
      identical(
        previous$signature,
        banks$signature
      )
    ) {
      
      return(previous$summary)
    }
  }
  
  output <- list()
  score_store <- list()
  
  counter <- 0L
  
  for (method in names(banks$reference)) {
    
    reference <- banks$reference[[method]]
    
    query <- rbind(
      
      banks$calibration[[method]],
      
      banks$normal[[method]],
      
      banks$mixture[[method]]
    )
    
    representations <- "Original"
    
    if (method %in% profile_methods) {
      
      representations <- c(
        "Original",
        "Profile_Z"
      )
    }
    
    for (representation in representations) {
      
      R <- reference
      Q <- query
      
      if (representation == "Profile_Z") {
        
        R <- profile_z(R)
        Q <- profile_z(Q)
      }
      
      scores <- detector_scores(R, Q)
      
      for (detector in names(scores)) {
        
        counter <- counter+1L
        
        output[[counter]] <- evaluate(
          
          scores[[detector]],
          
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
        
        score_store[[key]] <- scores[[detector]]
      }
    }
    
    # Direct statistical scores
    
    if (method %in% direct_methods) {
      
      score <- as.numeric(query)
      
      # Symmetric mixtures generally have
      # lower kurtosis than Gaussian controls.
      
      if (method %in% c(
        
        "ResidualKurtosis",
        
        "ConditionalKurtosis"
      )) {
        
        score <- -score
      }
      
      counter <- counter+1L
      
      output[[counter]] <- evaluate(
        
        score,
        
        specification,
        
        method,
        
        "Original",
        
        "Direct"
      )
      
      score_store[[
        paste0(method, "__Direct")
      ]] <- score
    }
  }
  
  summary <- do.call(
    rbind,
    output
  )
  
  atomic_save(
    
    list(
      
      signature = banks$signature,
      
      summary = summary,
      
      scores = score_store
    ),
    
    result_path
  )
  
  summary
}

# ============================================================
# 23. COMPUTATIONAL SCALE
# ============================================================

datasets_per_group <-
  
  cfg$train_N*cfg$reference_reps +
  
  cfg$calibration_N +
  
  2*cfg$test_N

total_datasets <-
  
  nrow(design)*datasets_per_group

cat("\nE1 DESIGN\n\n")

print(design)

cat(
  "\nDistinct training equations:",
  cfg$train_N
)

cat(
  "\nTotal datasets:",
  total_datasets
)

cat(
  "\nTotal observations:",
  format(
    total_datasets*cfg$n,
    big.mark = ",",
    scientific = FALSE
  )
)

cat(
  "\nWorkers:",
  cfg$workers,
  "\n\n"
)

# ============================================================
# 24. PARALLEL EXECUTION
# ============================================================

run_experiment <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(design)),
    
    function(i) as.list(design[i, ])
  )
  
  if (cfg$workers == 1L) {
    
    return(
      lapply(jobs, run_group)
    )
  }
  
  cl <- makePSOCKcluster(
    cfg$workers
  )
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  clusterExport(
    
    cl,
    
    varlist = c(
      
      "cfg",
      
      "coef_bank",
      "train_bank",
      "calibration_bank",
      "test_bank",
      
      "generate_data",
      
      "unit_vector",
      "unit_columns",
      "profile_z",
      
      "power_matrix",
      "legendre_matrix",
      
      "residual_moments",
      "conditional_standardise",
      
      "log_cosh",
      "mixture_score",
      
      "extract_features",
      "generate_bank",
      
      "fit_scale",
      "standardise",
      
      "nn_distance",
      "detector_scores",
      
      "calibrate_threshold",
      "evaluate",
      
      "profile_methods",
      "direct_methods",
      
      "atomic_save",
      "get_banks",
      "run_group"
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
      seq_along(jobs)/cfg$workers
    )
  )
  
  for (ids in batches) {
    
    output[ids] <- parLapplyLB(
      
      cl,
      
      jobs[ids],
      
      run_group
    )
    
    cat(
      
      "Completed groups:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        
        as.numeric(
          
          difftime(
            Sys.time(),
            E1_start,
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

E1_raw <- run_experiment()

E1_results <- do.call(
  rbind,
  E1_raw
)

rownames(E1_results) <- NULL

# ============================================================
# 25. OVERALL PERFORMANCE SUMMARY
# ============================================================

metrics <- c(
  
  "False_positive_pct",
  
  "Detection_pct",
  
  "Balanced_accuracy_pct",
  
  "AUROC"
)

summarise_results <- function(data, fields) {
  
  output <- aggregate(
    
    data[, metrics, drop = FALSE],
    
    by = data[, fields, drop = FALSE],
    
    FUN = mean
  )
  
  output <- output[
    
    order(
      -output$Balanced_accuracy_pct
    ),
    
  ]
  
  rownames(output) <- NULL
  
  output
}

fields <- c(
  
  "method",
  
  "representation",
  
  "detector"
)

E1_overall <- summarise_results(
  
  E1_results,
  
  fields
)

E1_intercept <- summarise_results(
  
  subset(
    E1_results,
    scenario == "Intercept"
  ),
  
  fields
)

E1_slope <- summarise_results(
  
  subset(
    E1_results,
    scenario == "Slope"
  ),
  
  fields
)

E1_strength <- summarise_results(
  
  E1_results,
  
  c(
    fields,
    "scenario",
    "strength"
  )
)

# ============================================================
# 26. POWERSCAN CHAMPIONSHIP
# ============================================================

E1_PS <- subset(
  
  E1_overall,
  
  grepl("^PS", method)
)

E1_PS_original <- subset(
  
  E1_PS,
  
  representation == "Original"
)

# ============================================================
# 27. DIRECT STATISTICAL TEST CHAMPIONSHIP
# ============================================================

E1_direct <- subset(
  
  E1_overall,
  
  detector == "Direct"
)

# ============================================================
# 28. BEST CONFIGURATION FOR EACH FINGERPRINT
#
# Descriptive ranking, not independent validation
# of the selected configuration.
# ============================================================

E1_best_methods <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      E1_overall,
      E1_overall$method
    ),
    
    function(d) {
      
      d[
        which.max(d$Balanced_accuracy_pct),
        ,
        drop = FALSE
      ]
    }
  )
)

E1_best_methods <- E1_best_methods[
  
  order(
    -E1_best_methods$Balanced_accuracy_pct
  ),
  
]

rownames(E1_best_methods) <- NULL

# ============================================================
# 29. STANDARDISATION EFFECT
# ============================================================

E1_standardisation <- merge(
  
  subset(
    E1_overall,
    representation == "Original"
  ),
  
  subset(
    E1_overall,
    representation == "Profile_Z"
  ),
  
  by = c(
    "method",
    "detector"
  ),
  
  suffixes = c(
    "_Original",
    "_ProfileZ"
  )
)

E1_standardisation$BA_gain_pp <-
  
  E1_standardisation$
  Balanced_accuracy_pct_ProfileZ -
  
  E1_standardisation$
  Balanced_accuracy_pct_Original

# ============================================================
# 30. SAVE RESULTS
# ============================================================

atomic_save(
  
  list(
    
    configuration = cfg,
    
    design = design,
    
    coefficients = coef_bank,
    
    results = E1_results,
    
    overall = E1_overall,
    
    intercept = E1_intercept,
    
    slope = E1_slope,
    
    strength = E1_strength,
    
    PowerScan = E1_PS,
    
    direct = E1_direct,
    
    best_methods = E1_best_methods,
    
    standardisation = E1_standardisation,
    
    elapsed = Sys.time()-E1_start
  ),
  
  "PowerScan_E1_results.rds"
)

# ============================================================
# 31. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("E1 OVERALL CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  
  head(E1_overall, 25),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nINTERCEPT MIXTURE CHAMPIONSHIP\n\n")

print(
  
  head(E1_intercept, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nSLOPE MIXTURE CHAMPIONSHIP\n\n")

print(
  
  head(E1_slope, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nBEST CONFIGURATION PER METHOD\n\n")

print(
  
  E1_best_methods,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPOWERSCAN CHAMPIONSHIP\n\n")

print(
  
  head(E1_PS_original, 20),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nDIRECT STATISTICAL TESTS\n\n")

print(
  
  E1_direct,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPERFORMANCE BY MIXTURE STRENGTH\n\n")

print(
  
  subset(
    
    E1_strength,
    
    method %in% c(
      
      "PS1_Signed",
      
      "PS1_R2",
      
      "PS_Residual",
      
      "PS_Kurtosis",
      
      "PS_All"
    ) &
      
      representation == "Original" &
      
      detector == "Nearest_Centre"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nDIRECT TESTS BY MIXTURE STRENGTH\n\n")

print(
  
  subset(
    
    E1_strength,
    
    detector == "Direct"
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("E1 COMPLETED\n")
cat("========================================\n\n")

print(Sys.time()-E1_start)







print(E1_best_methods, row.names = FALSE)

print(head(E1_intercept, 20), row.names = FALSE)

print(head(E1_slope, 20), row.names = FALSE)

print(E1_direct, row.names = FALSE)

print(Sys.time()-E1_start)