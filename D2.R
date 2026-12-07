# ============================================================
# POWERSCAN D2
# FINGERPRINT CHAMPIONSHIP
#
# Standalone / Parallel / No ML classifiers
#
# Same statistical detection procedure as D1.
# Fresh simulations.
# Dimension-matched competing fingerprints.
# Independent reference banks.
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)
library(splines)

D2_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

cfg <- list(
  n = 400L,
  seed = 2061L,
  workers = 4L,
  
  reference_N = 40L,
  calibration_N = 99L,
  test_N = 60L,
  
  banks = 2L,
  
  noise = 0.5,
  alpha = 0.05,
  
  powers = -10:10,
  
  strengths = c(0.5, 1.5),
  correlations = c(0, 0.4, 0.8),
  
  use_distance_cor = TRUE
)

families <- c(
  "Linear",
  "Quadratic",
  "Logarithmic",
  "Inverse",
  "Sinusoidal"
)

mechanisms <- c(
  "Additive_Linear",
  "Additive_Quadratic",
  "Multiplicative"
)

design <- expand.grid(
  family = families,
  mechanism = mechanisms,
  strength = cfg$strengths,
  bank = seq_len(cfg$banks),
  stringsAsFactors = FALSE
)

design$id <- seq_len(nrow(design))

total_N <- nrow(design) * (
  cfg$reference_N +
    cfg$calibration_N +
    cfg$test_N * length(cfg$correlations)
)

cat("Total simulated datasets:", total_N, "\n")
cat("Workers:", cfg$workers, "\n")
cat("Independent banks:", cfg$banks, "\n")


# ============================================================
# 2. DATA GENERATION
#
# Same population models as D1.
# ============================================================

direct_function <- function(x, family) {
  
  switch(
    family,
    
    Linear = x,
    
    Quadratic = (x-3)^2,
    
    Logarithmic = log(x),
    
    Inverse = 1/x,
    
    Sinusoidal = sin(2*x)
  )
}

population_grid <- seq(
  0.5, 6,
  length.out = 20000
)

function_constants <- setNames(
  
  lapply(families, function(family) {
    
    f <- direct_function(
      population_grid,
      family
    )
    
    c(
      centre = mean(f),
      spread = sqrt(mean((f-mean(f))^2))
    )
  }),
  
  families
)

generate_data <- function(
    family,
    mechanism,
    strength,
    rho
) {
  
  n <- cfg$n
  
  u <- rnorm(n)
  v <- rnorm(n)
  
  z <- rho*u + sqrt(1-rho^2)*v
  
  x <- 0.5 + 5.5*pnorm(u)
  
  constants <- function_constants[[family]]
  
  f <- (
    direct_function(x, family) -
      constants["centre"]
  ) / constants["spread"]
  
  eps <- rnorm(
    n,
    sd = cfg$noise
  )
  
  if (mechanism == "Additive_Linear") {
    
    hidden <- strength*z
    
    m <- f + strength*rho*u
    
  } else if (
    mechanism == "Additive_Quadratic"
  ) {
    
    hidden <- strength*(z^2-1)/sqrt(2)
    
    m <- f +
      strength*rho^2*(u^2-1)/sqrt(2)
    
  } else {
    
    hidden <- strength*f*z
    
    m <- f*(1+strength*rho*u)
  }
  
  y <- f + hidden + eps
  
  truth <- c(
    
    distortion =
      max(0, 1-cor(f, m)^2),
    
    signed_distortion =
      1-cor(f, m),
    
    bias_RMS =
      sqrt(mean((m-f)^2))
  )
  
  list(
    x = x,
    y = y,
    f = f,
    truth = truth
  )
}


# ============================================================
# 3. BASIC MATRIX OPERATIONS
# ============================================================

unit_vector <- function(x) {
  
  z <- x-mean(x)
  
  s <- sqrt(sum(z^2))
  
  if (s < 1e-12) {
    return(rep(0, length(x)))
  }
  
  z/s
}

unit_columns <- function(X) {
  
  apply(
    as.matrix(X),
    2,
    unit_vector
  )
}

shape_normalise <- function(x) {
  
  s <- sqrt(sum(x^2))
  
  if (s < 1e-12) return(x)
  
  x/s
}

correlation_profile <- function(
    basis,
    y
) {
  
  as.numeric(
    
    crossprod(
      
      unit_columns(basis),
      
      unit_vector(y)
    )
  )
}


# ============================================================
# 4. POWERSCAN BASIS
# ============================================================

power_transform <- function(x, p) {
  
  if (p == 0) return(log(x))
  
  expm1(p*log(x))/p
}

power_matrix <- function(x, powers) {
  
  vapply(
    
    powers,
    
    function(p) {
      
      unit_vector(
        power_transform(x, p)
      )
    },
    
    numeric(length(x))
  )
}


# ============================================================
# 5. LEGENDRE POLYNOMIAL BASIS
#
# Degrees 1 through 21.
# Fixed population domain [-1,1].
#
# Polynomial5 and Polynomial10 are extracted
# directly from the same basis.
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
  
  P[, -1, drop = FALSE]
}


# ============================================================
# 6. CHEBYSHEV POLYNOMIAL BASIS
#
# Another conventional polynomial system.
#
# T_k(t) = cos(k * acos(t))
# ============================================================

chebyshev_matrix <- function(x) {
  
  t <- 2*(x-0.5)/5.5-1
  
  t <- pmin(pmax(t, -1), 1)
  
  cos(
    
    outer(
      acos(t),
      1:21
    )
  )
}


# ============================================================
# 7. FOURIER BASIS
#
# One linear term.
# Ten sine terms.
# Ten cosine terms.
#
# Total = 21.
# ============================================================

fourier_matrix <- function(x) {
  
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


# ============================================================
# 8. SPLINE BASIS
#
# Fixed cubic B-spline basis.
# 18 interior knots + degree 3 = 21 features.
# ============================================================

spline_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  knots <- seq(
    0, 1,
    length.out = 20
  )[2:19]
  
  B <- splines::bs(
    
    u,
    
    knots = knots,
    
    degree = 3,
    
    intercept = FALSE,
    
    Boundary.knots = c(0, 1)
  )
  
  stopifnot(ncol(B) == 21L)
  
  as.matrix(B)
}


# ============================================================
# 9. GAUSSIAN BASIS
#
# 21 smooth local probes.
# Fixed centres and bandwidth.
# ============================================================

gaussian_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  centres <- seq(
    0, 1,
    length.out = 21
  )
  
  bandwidth <- 0.10
  
  exp(
    
    -outer(
      u,
      centres,
      "-"
    )^2 /
      
      (2*bandwidth^2)
  )
}


# ============================================================
# 10. BIN-INDICATOR BASIS
#
# 21 equal-width bins.
#
# Correlation with the indicator of each bin.
# ============================================================

bins_matrix <- function(x) {
  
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
# 11. DISTANCE CORRELATION
#
# Biased sample distance correlation.
# Its null behaviour is handled by calibration.
# ============================================================

centered_distance <- function(x) {
  
  D <- abs(
    outer(x, x, "-")
  )
  
  r <- rowMeans(D)
  
  sweep(
    
    sweep(D, 1, r, "-"),
    
    2, r, "-"
    
  ) + mean(r)
}

distance_cor <- function(x, y) {
  
  A <- centered_distance(x)
  B <- centered_distance(y)
  
  denominator <- sqrt(
    
    sum(A^2)*sum(B^2)
  )
  
  if (denominator < 1e-12) return(0)
  
  sqrt(
    
    max(
      0,
      sum(A*B)/denominator
    )
  )
}


# ============================================================
# 12. RESIDUAL STATISTICS
# ============================================================

residual_moments <- function(e) {
  
  z <- e-mean(e)
  
  z <- z/max(
    
    sqrt(mean(z^2)),
    
    1e-12
  )
  
  c(
    
    skewness = mean(z^3),
    
    kurtosis = mean(z^4)-3,
    
    MAE = mean(abs(z))
  )
}

residual_diagnostics <- function(e, P) {
  
  c(
    
    residual_moments(e),
    
    as.numeric(
      
      crossprod(
        
        P,
        
        unit_vector(e^2)
      )
    )
  )
}


# ============================================================
# 13. EXTRACT EVERY FINGERPRINT
#
# All methods receive the same observations.
# ============================================================

extract_features <- function(d) {
  
  x <- d$x
  y <- d$y
  f <- d$f
  
  n <- length(x)
  
  yc <- unit_vector(y)
  
  powers <- cfg$powers
  
  extended <- -11:11
  
  Zext <- power_matrix(
    x,
    extended
  )
  
  Z <- Zext[
    ,
    match(powers, extended),
    drop = FALSE
  ]
  
  
  # ----------------------------------------------------------
  # 13.1 ORIGINAL POWERSCAN
  # ----------------------------------------------------------
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  rank_y <- as.numeric(
    
    crossprod(
      
      Z,
      
      unit_vector(rank(y))
    )
  )
  
  triple <- vapply(
    
    powers,
    
    function(p) {
      
      indices <- match(
        
        c(p, p-1, p+1),
        
        extended
      )
      
      decomposition <- qr(
        
        Zext[, indices, drop = FALSE],
        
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
  
  stopifnot(
    min(triple-R2) > -1e-8
  )
  
  
  # Original residual PowerScan
  
  E <- matrix(
    yc,
    nrow = n,
    ncol = length(powers)
  ) - sweep(
    Z,
    2,
    signed,
    "*"
  )
  
  E_standard <- sweep(
    
    E,
    
    2,
    
    pmax(
      sqrt(colMeans(E^2)),
      1e-12
    ),
    
    "/"
  )
  
  residual_profile <- c(
    
    colMeans(abs(E_standard)),
    
    colMeans(E_standard^3),
    
    colMeans(E_standard^4)-3
  )
  
  
  # ----------------------------------------------------------
  # 13.2 POLYNOMIAL FINGERPRINTS
  # ----------------------------------------------------------
  
  L <- unit_columns(
    legendre_matrix(x)
  )
  
  poly21 <- as.numeric(
    crossprod(L, yc)
  )
  
  poly5 <- poly21[1:5]
  
  poly10 <- poly21[1:10]
  
  
  # ----------------------------------------------------------
  # 13.3 NEW DIMENSION-MATCHED COMPETITORS
  # ----------------------------------------------------------
  
  cheb21 <- correlation_profile(
    
    chebyshev_matrix(x),
    
    y
  )
  
  fourier21 <- correlation_profile(
    
    fourier_matrix(x),
    
    y
  )
  
  spline21 <- correlation_profile(
    
    spline_matrix(x),
    
    y
  )
  
  gaussian21 <- correlation_profile(
    
    gaussian_matrix(x),
    
    y
  )
  
  bins21 <- correlation_profile(
    
    bins_matrix(x),
    
    y
  )
  
  
  # ----------------------------------------------------------
  # 13.4 CONVENTIONAL D1 BENCHMARKS
  # ----------------------------------------------------------
  
  P <- L[, 1:5, drop = FALSE]
  
  polynomial_fit <- lm.fit(
    
    cbind(1, P),
    
    y
  )
  
  polynomial_R2 <- 1 -
    
    sum(polynomial_fit$residuals^2)/
    
    sum((y-mean(y))^2)
  
  conventional <- c(
    
    Pearson = cor(x, y),
    
    Spearman = cor(
      x, y,
      method = "spearman"
    ),
    
    Kendall = cor(
      x, y,
      method = "kendall"
    ),
    
    Polynomial_R2 = polynomial_R2
  )
  
  polynomial_residual <- residual_diagnostics(
    
    polynomial_fit$residuals,
    
    P
  )
  
  
  # ----------------------------------------------------------
  # 13.5 ORACLE BENCHMARK
  # ----------------------------------------------------------
  
  oracle_base <- lm.fit(
    cbind(1, f),
    y
  )
  
  oracle_extended <- lm.fit(
    cbind(1, f, P),
    y
  )
  
  oracle_increment <- 1 -
    
    sum(oracle_extended$residuals^2)/
    
    max(
      sum(oracle_base$residuals^2),
      1e-12
    )
  
  oracle <- c(
    
    partial_R2 = max(oracle_increment, 0),
    
    residual_diagnostics(
      
      oracle_base$residuals,
      
      P
    )
  )
  
  
  # ----------------------------------------------------------
  # 13.6 ALL FINGERPRINTS
  # ----------------------------------------------------------
  
  features <- list(
    
    # Conventional competitors
    
    Pearson = conventional["Pearson"],
    
    Spearman = conventional["Spearman"],
    
    Conventional = conventional,
    
    Polynomial5 = poly5,
    
    Polynomial10 = poly10,
    
    Polynomial21 = poly21,
    
    Polynomial5_Shape =
      shape_normalise(poly5),
    
    Polynomial21_Shape =
      shape_normalise(poly21),
    
    Chebyshev21 = cheb21,
    
    Fourier21 = fourier21,
    
    Spline21 = spline21,
    
    Gaussian21 = gaussian21,
    
    Bins21 = bins21,
    
    Residual5 = polynomial_residual,
    
    Oracle = oracle,
    
    
    # PowerScan competitors
    
    PS1_Signed = signed,
    
    PS1_R2 = R2,
    
    PS1_RankY = rank_y,
    
    PS1_Shape =
      shape_normalise(signed),
    
    PS3_R2 = triple,
    
    PS3_Shape =
      shape_normalise(triple),
    
    PS_MultiShape = c(
      
      shape_normalise(signed),
      
      shape_normalise(triple)
    ),
    
    PS_Residual = residual_profile,
    
    PS_All = c(
      
      signed,
      
      triple,
      
      residual_profile
    )
  )
  
  if (cfg$use_distance_cor) {
    
    features$DistanceCor <- distance_cor(
      x, y
    )
  }
  
  features
}


# ============================================================
# 14. GENERATE A FEATURE BANK
# ============================================================

generate_bank <- function(
    specification,
    rho,
    N
) {
  
  lapply(
    
    seq_len(N),
    
    function(i) {
      
      d <- generate_data(
        
        specification$family,
        
        specification$mechanism,
        
        specification$strength,
        
        rho
      )
      
      list(
        
        features = extract_features(d),
        
        truth = d$truth
      )
    }
  )
}

get_matrix <- function(bank, method) {
  
  do.call(
    
    rbind,
    
    lapply(
      
      bank,
      
      function(d) {
        
        d$features[[method]]
      }
    )
  )
}


# ============================================================
# 15. IDENTICAL ANOMALY DETECTOR FOR ALL METHODS
#
# No classifier.
#
# Exactly the D1 standardised RMS distance.
# ============================================================

fit_reference <- function(X) {
  
  centre <- colMeans(X)
  
  spread <- apply(X, 2, sd)
  
  spread[
    
    !is.finite(spread) |
      spread < 1e-8
    
  ] <- 1
  
  list(
    centre = centre,
    spread = spread
  )
}

distortion_score <- function(X, reference) {
  
  Z <- sweep(
    
    X,
    
    2,
    
    reference$centre,
    
    "-"
  )
  
  Z <- sweep(
    
    Z,
    
    2,
    
    reference$spread,
    
    "/"
  )
  
  sqrt(rowMeans(Z^2))
}

calibrated_p <- function(
    scores,
    calibration_scores
) {
  
  vapply(
    
    scores,
    
    function(s) {
      
      (
        
        1+sum(calibration_scores >= s)
        
      ) / (
        
        length(calibration_scores)+1
      )
    },
    
    numeric(1)
  )
}


# ============================================================
# 16. RUN ONE INDEPENDENT EXPERIMENTAL BLOCK
# ============================================================

run_block <- function(specification) {
  
  set.seed(
    
    cfg$seed +
      
      10000L*specification$id
  )
  
  start <- proc.time()[["elapsed"]]
  
  
  # Normal reference datasets
  
  reference <- generate_bank(
    
    specification,
    
    rho = 0,
    
    N = cfg$reference_N
  )
  
  
  # Independent null calibration datasets
  
  calibration <- generate_bank(
    
    specification,
    
    rho = 0,
    
    N = cfg$calibration_N
  )
  
  methods <- names(
    reference[[1]]$features
  )
  
  dimensions <- lengths(
    reference[[1]]$features
  )
  
  
  # Fit identical detectors to every fingerprint
  
  fitted <- setNames(
    
    lapply(
      
      methods,
      
      function(method) {
        
        fit_reference(
          
          get_matrix(reference, method)
        )
      }
    ),
    
    methods
  )
  
  calibration_scores <- setNames(
    
    lapply(
      
      methods,
      
      function(method) {
        
        distortion_score(
          
          get_matrix(calibration, method),
          
          fitted[[method]]
        )
      }
    ),
    
    methods
  )
  
  
  # Independent test samples
  
  output <- lapply(
    
    cfg$correlations,
    
    function(rho) {
      
      test <- generate_bank(
        
        specification,
        
        rho,
        
        cfg$test_N
      )
      
      truth <- do.call(
        
        rbind,
        
        lapply(
          
          test,
          
          function(d) d$truth
        )
      )
      
      do.call(
        
        rbind,
        
        lapply(
          
          methods,
          
          function(method) {
            
            score <- distortion_score(
              
              get_matrix(test, method),
              
              fitted[[method]]
            )
            
            p <- calibrated_p(
              
              score,
              
              calibration_scores[[method]]
            )
            
            data.frame(
              
              block = specification$id,
              
              bank = specification$bank,
              
              family = specification$family,
              
              mechanism =
                specification$mechanism,
              
              strength =
                specification$strength,
              
              rho = rho,
              
              replicate = seq_along(score),
              
              method = method,
              
              features =
                unname(dimensions[method]),
              
              score = score,
              
              p_value = p,
              
              detected = p <= cfg$alpha,
              
              true_distortion =
                truth[, "distortion"],
              
              true_signed_distortion =
                truth[, "signed_distortion"],
              
              true_bias_RMS =
                truth[, "bias_RMS"]
            )
          }
        )
      )
    }
  )
  
  list(
    
    scores = do.call(rbind, output),
    
    seconds =
      proc.time()[["elapsed"]]-start
  )
}


# ============================================================
# 17. PARALLEL EXECUTION
# ============================================================

run_experiment <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(design)),
    
    function(i) {
      
      as.list(design[i, ])
    }
  )
  
  if (cfg$workers == 1L) {
    
    return(
      lapply(jobs, run_block)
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
      
      "direct_function",
      
      "function_constants",
      
      "generate_data",
      
      "unit_vector",
      
      "unit_columns",
      
      "shape_normalise",
      
      "correlation_profile",
      
      "power_transform",
      
      "power_matrix",
      
      "legendre_matrix",
      
      "chebyshev_matrix",
      
      "fourier_matrix",
      
      "spline_matrix",
      
      "gaussian_matrix",
      
      "bins_matrix",
      
      "centered_distance",
      
      "distance_cor",
      
      "residual_moments",
      
      "residual_diagnostics",
      
      "extract_features",
      
      "generate_bank",
      
      "get_matrix",
      
      "fit_reference",
      
      "distortion_score",
      
      "calibrated_p",
      
      "run_block"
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
      seq_along(jobs)/cfg$workers
    )
  )
  
  for (ids in batches) {
    
    results[ids] <- parLapplyLB(
      
      cl,
      
      jobs[ids],
      
      run_block,
      
      chunk.size = 1L
    )
    
    cat(
      
      "Completed blocks:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed:",
      
      round(
        
        as.numeric(
          
          difftime(
            
            Sys.time(),
            
            D2_start,
            
            units = "secs"
          )
        ),
        
        2
      ),
      
      "seconds\n"
    )
  }
  
  results
}


D2_raw <- run_experiment()

D2_scores <- do.call(
  
  rbind,
  
  lapply(
    
    D2_raw,
    
    function(s) s$scores
  )
)

rownames(D2_scores) <- NULL


# ============================================================
# 18. MAIN DETECTION TABLE
# ============================================================

methods <- unique(D2_scores$method)

D2_detection <- do.call(
  
  rbind,
  
  lapply(
    
    methods,
    
    function(method) {
      
      d <- D2_scores[
        
        D2_scores$method == method,
        
      ]
      
      rate <- function(rho) {
        
        100*mean(
          
          d$detected[d$rho == rho]
        )
      }
      
      data.frame(
        
        method = method,
        
        features = d$features[1],
        
        False_positive_pct = rate(0),
        
        Rho_04_pct = rate(0.4),
        
        Rho_08_pct = rate(0.8),
        
        Mean_positive_pct = mean(
          
          c(rate(0.4), rate(0.8))
        )
      )
    }
  )
)

D2_detection <- D2_detection[
  
  order(-D2_detection$Mean_positive_pct),
  
]

rownames(D2_detection) <- NULL


# ============================================================
# 19. PERFORMANCE BY MECHANISM
# ============================================================

positive <- subset(
  D2_scores,
  rho > 0
)

make_summary <- function(data, variable) {
  
  formula <- as.formula(
    
    paste(
      
      "detected ~ method +",
      
      variable
    )
  )
  
  result <- aggregate(
    
    formula,
    
    data = data,
    
    FUN = function(x) 100*mean(x)
  )
  
  result <- reshape(
    
    result,
    
    idvar = "method",
    
    timevar = variable,
    
    direction = "wide"
  )
  
  names(result) <- sub(
    
    "detected.",
    
    "",
    
    names(result),
    
    fixed = TRUE
  )
  
  result
}

D2_mechanism <- make_summary(
  
  positive,
  
  "mechanism"
)

D2_strength <- make_summary(
  
  positive,
  
  "strength"
)

D2_family <- make_summary(
  
  positive,
  
  "family"
)

D2_bank <- make_summary(
  
  positive,
  
  "bank"
)


# ============================================================
# 20. MATCHED-DIMENSION CHAMPIONSHIP
#
# The main comparison.
# Every competitor has exactly 21 features.
# ============================================================

D2_matched21 <- subset(
  
  D2_detection,
  
  features == 21
)


# ============================================================
# 21. TRUE DISTORTION ASSOCIATION
#
# Correlations calculated within each block.
# Then averaged across independent blocks.
# ============================================================

safe_spearman <- function(x, y) {
  
  if (
    
    sd(x) < 1e-12 ||
    
    sd(y) < 1e-12
    
  ) {
    
    return(NA_real_)
  }
  
  suppressWarnings(
    
    cor(x, y, method = "spearman")
  )
}

D2_distortion_links <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      D2_scores,
      
      interaction(
        
        D2_scores$block,
        
        D2_scores$method,
        
        drop = TRUE
      )
    ),
    
    function(d) {
      
      data.frame(
        
        method = d$method[1],
        
        block = d$block[1],
        
        Shape_correlation = safe_spearman(
          
          d$score,
          
          d$true_distortion
        ),
        
        Signed_shape_correlation =
          safe_spearman(
            
            d$score,
            
            d$true_signed_distortion
          ),
        
        Bias_correlation = safe_spearman(
          
          d$score,
          
          d$true_bias_RMS
        )
      )
    }
  )
)

D2_distortion_summary <- aggregate(
  
  cbind(
    
    Shape_correlation,
    
    Signed_shape_correlation,
    
    Bias_correlation
    
  ) ~ method,
  
  data = D2_distortion_links,
  
  FUN = mean,
  
  na.rm = TRUE,
  
  na.action = na.pass
)

D2_distortion_summary <-
  
  D2_distortion_summary[
    
    order(
      
      -D2_distortion_summary$Shape_correlation
    ),
    
  ]


# ============================================================
# 22. PAIRED COMPARISONS AGAINST PS1 SIGNED
#
# Evaluate exactly the same test datasets.
#
# Report:
#   - detection-rate difference
#   - paired wins/losses
#   - consistency across 60 independent blocks
#
# No pooled binomial p-value, because observations
# within a block share fitted reference/calibration.
# ============================================================

reference <- positive[
  
  positive$method == "PS1_Signed",
  
  c(
    "block",
    "rho",
    "replicate",
    "detected"
  )
]

D2_paired <- do.call(
  
  rbind,
  
  lapply(
    
    setdiff(methods, "PS1_Signed"),
    
    function(method) {
      
      competitor <- positive[
        
        positive$method == method,
        
        c(
          "block",
          "rho",
          "replicate",
          "detected"
        )
      ]
      
      M <- merge(
        
        reference,
        
        competitor,
        
        by = c(
          "block",
          "rho",
          "replicate"
        ),
        
        suffixes = c("_PS", "_Ref")
      )
      
      stopifnot(
        nrow(M) == nrow(reference)
      )
      
      M$gain <- 100*(
        
        as.numeric(M$detected_PS) -
          
          as.numeric(M$detected_Ref)
      )
      
      block_gain <- aggregate(
        
        gain ~ block,
        
        data = M,
        
        FUN = mean
      )
      
      data.frame(
        
        competitor = method,
        
        PS_gain_pp = mean(M$gain),
        
        PS_wins = sum(
          
          M$detected_PS &
            !M$detected_Ref
        ),
        
        PS_losses = sum(
          
          !M$detected_PS &
            M$detected_Ref
        ),
        
        blocks_PS_wins = sum(
          
          block_gain$gain > 1e-8
        ),
        
        blocks_PS_ties = sum(
          
          abs(block_gain$gain) <= 1e-8
        ),
        
        blocks_PS_losses = sum(
          
          block_gain$gain < -1e-8
        ),
        
        median_block_gain_pp = median(
          
          block_gain$gain
        )
      )
    }
  )
)

D2_paired <- D2_paired[
  
  order(D2_paired$PS_gain_pp),
  
]

rownames(D2_paired) <- NULL


# ============================================================
# 23. SAVE ALL RESULTS
# ============================================================

saveRDS(
  
  list(
    
    configuration = cfg,
    
    design = design,
    
    scores = D2_scores,
    
    detection = D2_detection,
    
    matched21 = D2_matched21,
    
    mechanism = D2_mechanism,
    
    strength = D2_strength,
    
    family = D2_family,
    
    bank = D2_bank,
    
    distortion = D2_distortion_summary,
    
    paired = D2_paired,
    
    elapsed = Sys.time()-D2_start
  ),
  
  "PowerScan_D2_results.rds",
  
  compress = FALSE
)


# ============================================================
# 24. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("D2 MAIN DETECTION CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  
  D2_detection,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n21-FEATURE CHAMPIONSHIP\n\n")

print(
  
  D2_matched21,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPERFORMANCE BY MECHANISM\n\n")

print(
  
  D2_mechanism,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPERFORMANCE BY STRENGTH\n\n")

print(
  
  D2_strength,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPERFORMANCE BY INDEPENDENT BANK\n\n")

print(
  
  D2_bank,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nTRUE DISTORTION ASSOCIATION\n\n")

print(
  
  D2_distortion_summary,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPAIRED COMPARISONS AGAINST PS1 SIGNED\n")

cat("Positive gain means PowerScan wins.\n\n")

print(
  
  D2_paired,
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("POWERSCAN D2 COMPLETED\n")
cat("========================================\n\n")

print(Sys.time()-D2_start)

print(D2_detection, row.names = FALSE)

print(D2_matched21, row.names = FALSE)

print(D2_strength, row.names = FALSE)

print(D2_distortion_summary, row.names = FALSE)

print(D2_paired, row.names = FALSE)

print(Sys.time()-D2_start)