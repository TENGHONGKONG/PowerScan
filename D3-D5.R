# ============================================================
# POWERSCAN D3
# Random coefficients + n = 5000
# Matched and pooled reference environments
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)
library(splines)

D3_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

cfg <- list(
  n = 5000L,
  workers = 4L,
  seed = 2063L,
  
  coef_N = 5L,
  coef_sd = 2000 / 3,
  coef_limit = 2000,
  
  reference_N = 40L,
  calibration_N = 99L,
  test_N = 30L,
  
  strengths = c(0.5, 1.5),
  correlations = c(0, 0.4, 0.8),
  
  powers = -10:10,
  noise = 0.5,
  alpha = 0.05,
  
  # "fixed": common noise and latent-effect scale
  # "relative": scale depends on original signal SD
  scale_mode = "fixed"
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

# ============================================================
# 2. RANDOM COEFFICIENT GENERATION
# ============================================================

set.seed(cfg$seed)

draw_coefficient <- function() {
  
  repeat {
    
    z <- rnorm(1, 0, cfg$coef_sd)
    
    if (abs(z) <= cfg$coef_limit) {
      return(z)
    }
  }
}

coef_bank <- expand.grid(
  family = families,
  coef_id = seq_len(cfg$coef_N),
  stringsAsFactors = FALSE
)

for (name in c("a", "b", "c", "d")) {
  
  coef_bank[[name]] <- replicate(
    nrow(coef_bank),
    draw_coefficient()
  )
}

# Shape parameters derived from random coefficients

coef_bank$shift <- 0.5 * exp(
  0.5 * coef_bank$c / cfg$coef_sd
)

coef_bank$frequency <- 2 * exp(
  0.5 * coef_bank$c / cfg$coef_sd
)

coef_bank$phase <- pi * coef_bank$d /
  (3 * cfg$coef_sd)

# ============================================================
# 3. TRUE REGRESSION FUNCTIONS
# ============================================================

direct_function <- function(x, model) {
  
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
        model$frequency*x + model$phase
      )
  )
}

grid <- seq(0.5, 6, length.out = 20000)

coef_bank$signal_mean <- NA_real_
coef_bank$signal_sd <- NA_real_

for (i in seq_len(nrow(coef_bank))) {
  
  f <- direct_function(
    grid,
    as.list(coef_bank[i, ])
  )
  
  coef_bank$signal_mean[i] <- mean(f)
  
  coef_bank$signal_sd[i] <- sqrt(
    mean((f-mean(f))^2)
  )
}

cat("\nRANDOM COEFFICIENT BANK\n\n")

print(
  coef_bank,
  digits = 4,
  row.names = FALSE
)

# ============================================================
# 4. EXPERIMENTAL DESIGN
# ============================================================

design <- expand.grid(
  family = families,
  mechanism = mechanisms,
  strength = cfg$strengths,
  stringsAsFactors = FALSE
)

design$id <- seq_len(nrow(design))

total_N <- nrow(design) * cfg$coef_N * (
  cfg$reference_N +
    cfg$calibration_N +
    cfg$test_N * length(cfg$correlations)
)

cat("\nDatasets:", total_N)
cat("\nObservations:", total_N*cfg$n)
cat("\nWorkers:", cfg$workers, "\n")

# ============================================================
# 5. GENERATE DATA
# ============================================================

generate_data <- function(model, mechanism,
                          strength, rho) {
  
  n <- cfg$n
  
  u <- rnorm(n)
  v <- rnorm(n)
  
  x <- 0.5 + 5.5*pnorm(u)
  
  z <- rho*u + sqrt(1-rho^2)*v
  
  # Original unstandardised regression
  
  f <- direct_function(x, model)
  
  # Standardised signal used ONLY to define
  # multiplicative latent effects and oracle features
  
  fs <- (
    f-model$signal_mean
  ) / model$signal_sd
  
  # Common absolute scale, or relative signal scale
  
  scale <- if (cfg$scale_mode == "fixed") {
    cfg$coef_sd
  } else {
    model$signal_sd
  }
  
  lambda <- strength*scale
  
  if (mechanism == "Additive_Linear") {
    
    hidden <- lambda*z
    
    conditional_mean <- f + lambda*rho*u
    
  } else if (mechanism == "Additive_Quadratic") {
    
    hidden <- lambda*(z^2-1)/sqrt(2)
    
    conditional_mean <- f +
      lambda*rho^2*(u^2-1)/sqrt(2)
    
  } else {
    
    hidden <- lambda*fs*z
    
    conditional_mean <- f +
      lambda*fs*rho*u
  }
  
  y <- f + hidden +
    rnorm(n, sd = cfg$noise*scale)
  
  list(
    x = x,
    y = y,
    f = f,
    fs = fs,
    
    true_distortion =
      max(0, 1-cor(f, conditional_mean)^2),
    
    true_bias =
      sqrt(mean((conditional_mean-f)^2))
  )
}

# ============================================================
# 6. MATRIX UTILITIES
# ============================================================

unit_vector <- function(x) {
  
  x <- x-mean(x)
  
  x/max(sqrt(sum(x^2)), 1e-12)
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
    pmax(sqrt(colSums(X^2)), 1e-12),
    "/"
  )
}

normalise_shape <- function(x) {
  
  x/max(sqrt(sum(x^2)), 1e-12)
}

cor_profile <- function(B, yc) {
  
  as.numeric(
    crossprod(unit_columns(B), yc)
  )
}

# ============================================================
# 7. POWERSCAN TRANSFORMATIONS
# ============================================================

power_transform <- function(x, p) {
  
  if (p == 0) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}

power_matrix <- function(x, powers) {
  
  unit_columns(
    
    vapply(
      powers,
      function(p) power_transform(x, p),
      numeric(length(x))
    )
  )
}

# ============================================================
# 8. LEGENDRE BASIS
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
# 9. OTHER BASIS FUNCTIONS
# ============================================================

chebyshev_matrix <- function(x) {
  
  t <- 2*(x-0.5)/5.5-1
  
  t <- pmin(pmax(t, -1), 1)
  
  cos(outer(acos(t), 1:21))
}

fourier_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  phase <- 2*pi*outer(u, 1:10)
  
  cbind(
    u,
    sin(phase),
    cos(phase)
  )
}

spline_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  splines::bs(
    u,
    knots = seq(0, 1, length.out = 20)[2:19],
    degree = 3,
    intercept = FALSE,
    Boundary.knots = c(0, 1)
  )
}

gaussian_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  exp(
    -outer(
      u,
      seq(0, 1, length.out = 21),
      "-"
    )^2/(2*0.1^2)
  )
}

bins_matrix <- function(x) {
  
  u <- (x-0.5)/5.5
  
  bins <- pmin(
    floor(u*21)+1L,
    21L
  )
  
  1*outer(bins, 1:21, "==")
}

# ============================================================
# 10. RESIDUAL DIAGNOSTICS
# ============================================================

residual_diagnostics <- function(e, P) {
  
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
      crossprod(P, unit_vector(e^2))
    )
  )
}

# ============================================================
# 11. EXTRACT ALL FINGERPRINTS
# ============================================================

extract_features <- function(d) {
  
  x <- d$x
  y <- d$y
  fs <- d$fs
  
  yc <- unit_vector(y)
  
  powers <- cfg$powers
  extended <- -11:11
  
  Zext <- power_matrix(x, extended)
  
  Z <- Zext[
    ,
    match(powers, extended),
    drop = FALSE
  ]
  
  # PS1 signed and R-squared
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  ranked_y <- unit_vector(rank(y))
  
  rank_profile <- as.numeric(
    crossprod(Z, ranked_y)
  )
  
  # PS3 R-squared
  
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
      
      sum(crossprod(Q, yc)^2)
    },
    
    numeric(1)
  )
  
  # PowerScan residual profiles
  
  E <- matrix(
    yc,
    nrow = length(x),
    ncol = length(powers)
  ) - sweep(Z, 2, signed, "*")
  
  E <- sweep(
    E,
    2,
    pmax(sqrt(colMeans(E^2)), 1e-12),
    "/"
  )
  
  residual_profile <- c(
    colMeans(abs(E)),
    colMeans(E^3),
    colMeans(E^4)-3
  )
  
  # Polynomial profiles
  
  L <- unit_columns(
    legendre_matrix(x)
  )
  
  poly21 <- as.numeric(
    crossprod(L, yc)
  )
  
  poly5 <- poly21[1:5]
  poly10 <- poly21[1:10]
  
  P <- L[, 1:5, drop = FALSE]
  
  # Conventional regression diagnostics
  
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
  
  conventional <- c(
    pearson,
    spearman,
    polynomial_R2
  )
  
  # Original D2 oracle
  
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
    
    residual_diagnostics(
      oracle_base$residuals,
      P
    )
  )
  
  # Stronger oracle:
  # knows original f and monitors fitted coefficients,
  # residual spread, and residual diagnostics.
  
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
  
  # Return all competitors
  
  list(
    
    Pearson = pearson,
    
    Spearman = spearman,
    
    Conventional3 = conventional,
    
    Polynomial5 = poly5,
    
    Polynomial10 = poly10,
    
    Polynomial21 = poly21,
    
    Polynomial5_Shape =
      normalise_shape(poly5),
    
    Polynomial21_Shape =
      normalise_shape(poly21),
    
    Chebyshev21 =
      cor_profile(chebyshev_matrix(x), yc),
    
    Fourier21 =
      cor_profile(fourier_matrix(x), yc),
    
    Spline21 =
      cor_profile(spline_matrix(x), yc),
    
    Gaussian21 =
      cor_profile(gaussian_matrix(x), yc),
    
    Bins21 =
      cor_profile(bins_matrix(x), yc),
    
    Residual5 = residual_diagnostics(
      polynomial_fit$residuals,
      P
    ),
    
    Oracle = oracle,
    
    OracleFit = oracle_fit,
    
    PS1_Signed = signed,
    
    PS1_R2 = R2,
    
    PS1_RankY = rank_profile,
    
    PS1_Shape =
      normalise_shape(signed),
    
    PS3_R2 = triple,
    
    PS3_Shape =
      normalise_shape(triple),
    
    PS_MultiShape = c(
      normalise_shape(signed),
      normalise_shape(triple)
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
# 12. GENERATE FINGERPRINT BANK
# ============================================================

generate_bank <- function(model, specification,
                          rho, N) {
  
  samples <- lapply(
    
    seq_len(N),
    
    function(i) {
      
      d <- generate_data(
        model,
        specification$mechanism,
        specification$strength,
        rho
      )
      
      list(
        features = extract_features(d),
        
        truth = c(
          distortion = d$true_distortion,
          bias = d$true_bias
        )
      )
    }
  )
  
  methods <- names(samples[[1]]$features)
  
  features <- setNames(
    
    lapply(
      
      methods,
      
      function(method) {
        
        do.call(
          rbind,
          
          lapply(
            samples,
            function(d) d$features[[method]]
          )
        )
      }
    ),
    
    methods
  )
  
  list(
    
    features = features,
    
    truth = do.call(
      rbind,
      lapply(samples, function(d) d$truth)
    )
  )
}

# ============================================================
# 13. D1/D2 ANOMALY SCORE
# ============================================================

fit_reference <- function(X) {
  
  spread <- apply(X, 2, sd)
  
  spread[
    !is.finite(spread) | spread < 1e-8
  ] <- 1
  
  list(
    centre = colMeans(X),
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

calibrated_p <- function(scores, calibration) {
  
  vapply(
    
    scores,
    
    function(s) {
      
      (1+sum(calibration >= s)) /
        (length(calibration)+1)
    },
    
    numeric(1)
  )
}

# ============================================================
# 14. BUILD DETECTOR
# ============================================================

build_detector <- function(reference, calibration) {
  
  methods <- names(reference)
  
  setNames(
    
    lapply(
      
      methods,
      
      function(method) {
        
        fitted <- fit_reference(
          reference[[method]]
        )
        
        calibration_scores <- distortion_score(
          calibration[[method]],
          fitted
        )
        
        list(
          fitted = fitted,
          calibration = calibration_scores
        )
      }
    ),
    
    methods
  )
}

# Pool banks without retaining coefficient identity

pool_banks <- function(banks) {
  
  methods <- names(banks[[1]]$features)
  
  setNames(
    
    lapply(
      
      methods,
      
      function(method) {
        
        do.call(
          rbind,
          
          lapply(
            banks,
            function(b) b$features[[method]]
          )
        )
      }
    ),
    
    methods
  )
}

# ============================================================
# 15. SCORE ONE TEST BANK
# ============================================================

evaluate_bank <- function(test, detector,
                          specification, model,
                          rho, mode) {
  
  methods <- names(detector)
  
  do.call(
    
    rbind,
    
    lapply(
      
      methods,
      
      function(method) {
        
        score <- distortion_score(
          test$features[[method]],
          detector[[method]]$fitted
        )
        
        p <- calibrated_p(
          score,
          detector[[method]]$calibration
        )
        
        data.frame(
          
          group = specification$id,
          
          family = specification$family,
          
          mechanism = specification$mechanism,
          
          strength = specification$strength,
          
          coef_id = model$coef_id,
          
          signal_sd = model$signal_sd,
          
          rho = rho,
          
          replicate = seq_along(score),
          
          mode = mode,
          
          method = method,
          
          features =
            ncol(test$features[[method]]),
          
          score = score,
          
          p_value = p,
          
          detected = p <= cfg$alpha,
          
          true_distortion =
            test$truth[, "distortion"],
          
          true_bias =
            test$truth[, "bias"]
        )
      }
    )
  )
}

# ============================================================
# 16. RUN ONE EXPERIMENTAL GROUP
#
# Each group contains all five coefficient sets.
#
# Matched detector:
#   40 reference / 99 calibration per coefficient set.
#
# Pooled detector:
#   200 reference / 495 calibration pooled together.
#
# Test datasets are IDENTICAL for both detectors.
# ============================================================

run_group <- function(specification) {
  
  set.seed(
    cfg$seed+10000L*specification$id
  )
  
  models <- coef_bank[
    coef_bank$family == specification$family,
  ]
  
  models <- lapply(
    
    seq_len(nrow(models)),
    
    function(i) as.list(models[i, ])
  )
  
  # Generate all normal reference datasets
  
  reference <- lapply(
    
    models,
    
    function(model) {
      
      generate_bank(
        model,
        specification,
        rho = 0,
        N = cfg$reference_N
      )
    }
  )
  
  # Generate independent normal calibration datasets
  
  calibration <- lapply(
    
    models,
    
    function(model) {
      
      generate_bank(
        model,
        specification,
        rho = 0,
        N = cfg$calibration_N
      )
    }
  )
  
  # Coefficient-matched detectors
  
  matched_detectors <- lapply(
    
    seq_along(models),
    
    function(i) {
      
      build_detector(
        reference[[i]]$features,
        calibration[[i]]$features
      )
    }
  )
  
  # One pooled detector
  
  pooled_detector <- build_detector(
    pool_banks(reference),
    pool_banks(calibration)
  )
  
  # Generate test datasets
  
  result <- vector(
    "list",
    length(models)*length(cfg$correlations)*2
  )
  
  counter <- 0L
  
  for (i in seq_along(models)) {
    
    model <- models[[i]]
    
    for (rho in cfg$correlations) {
      
      test <- generate_bank(
        model,
        specification,
        rho,
        N = cfg$test_N
      )
      
      counter <- counter+1L
      
      result[[counter]] <- evaluate_bank(
        
        test,
        matched_detectors[[i]],
        specification,
        model,
        rho,
        mode = "Matched"
      )
      
      counter <- counter+1L
      
      result[[counter]] <- evaluate_bank(
        
        test,
        pooled_detector,
        specification,
        model,
        rho,
        mode = "Pooled"
      )
    }
  }
  
  do.call(rbind, result)
}

# ============================================================
# 17. PARALLEL EXECUTION
# ============================================================

run_experiment <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(design)),
    
    function(i) as.list(design[i, ])
  )
  
  if (cfg$workers == 1L) {
    return(lapply(jobs, run_group))
  }
  
  cl <- makePSOCKcluster(cfg$workers)
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  clusterExport(
    
    cl,
    
    varlist = c(
      
      "cfg", "coef_bank",
      
      "direct_function",
      "generate_data",
      
      "unit_vector",
      "unit_columns",
      "normalise_shape",
      "cor_profile",
      
      "power_transform",
      "power_matrix",
      
      "legendre_matrix",
      "chebyshev_matrix",
      "fourier_matrix",
      "spline_matrix",
      "gaussian_matrix",
      "bins_matrix",
      
      "residual_diagnostics",
      "extract_features",
      "generate_bank",
      
      "fit_reference",
      "distortion_score",
      "calibrated_p",
      "build_detector",
      "pool_banks",
      "evaluate_bank",
      "run_group"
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
      run_group
    )
    
    cat(
      "\nGroups completed:",
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        as.numeric(
          difftime(
            Sys.time(),
            D3_start,
            units = "mins"
          )
        ),
        2
      ),
      
      "\n"
    )
    
    # Intermediate checkpoint
    
    saveRDS(
      list(
        configuration = cfg,
        coefficients = coef_bank,
        results = results
      ),
      "PowerScan_D3_checkpoint.rds",
      compress = FALSE
    )
  }
  
  results
}

D3_raw <- run_experiment()

D3_scores <- do.call(
  rbind,
  D3_raw
)

rownames(D3_scores) <- NULL

# ============================================================
# 18. MAIN DETECTION TABLE
# ============================================================

methods <- unique(D3_scores$method)
modes <- unique(D3_scores$mode)

D3_detection <- do.call(
  
  rbind,
  
  lapply(
    
    modes,
    
    function(mode) {
      
      do.call(
        
        rbind,
        
        lapply(
          
          methods,
          
          function(method) {
            
            d <- D3_scores[
              D3_scores$mode == mode &
                D3_scores$method == method,
            ]
            
            rate <- function(rho) {
              
              100*mean(
                d$detected[d$rho == rho]
              )
            }
            
            data.frame(
              
              mode = mode,
              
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
    }
  )
)

D3_detection <- D3_detection[
  order(
    D3_detection$mode,
    -D3_detection$Mean_positive_pct
  ),
]

D3_matched <- subset(
  D3_detection,
  mode == "Matched"
)

D3_pooled <- subset(
  D3_detection,
  mode == "Pooled"
)

# ============================================================
# 19. PERFORMANCE BREAKDOWNS
# ============================================================

positive <- subset(
  D3_scores,
  rho > 0
)

D3_family <- aggregate(
  detected ~ mode + method + family,
  data = positive,
  FUN = function(x) 100*mean(x)
)

D3_mechanism <- aggregate(
  detected ~ mode + method + mechanism,
  data = positive,
  FUN = function(x) 100*mean(x)
)

D3_strength <- aggregate(
  detected ~ mode + method + strength,
  data = positive,
  FUN = function(x) 100*mean(x)
)

D3_coefficients <- aggregate(
  
  detected ~ mode + method +
    family + coef_id + signal_sd,
  
  data = positive,
  
  FUN = function(x) 100*mean(x)
)

# False-positive rate by coefficient configuration.
# Important for the pooled detector.

D3_null_coefficients <- aggregate(
  
  detected ~ mode + method +
    family + coef_id,
  
  data = subset(D3_scores, rho == 0),
  
  FUN = function(x) 100*mean(x)
)

# ============================================================
# 20. MATCHED VS POOLED PERFORMANCE LOSS
# ============================================================

D3_pool_loss <- merge(
  
  D3_matched[
    ,
    c(
      "method",
      "Mean_positive_pct",
      "False_positive_pct"
    )
  ],
  
  D3_pooled[
    ,
    c(
      "method",
      "Mean_positive_pct",
      "False_positive_pct"
    )
  ],
  
  by = "method",
  
  suffixes = c("_Matched", "_Pooled")
)

D3_pool_loss$Detection_loss_pp <-
  
  D3_pool_loss$Mean_positive_pct_Matched -
  
  D3_pool_loss$Mean_positive_pct_Pooled

D3_pool_loss <- D3_pool_loss[
  
  order(D3_pool_loss$Detection_loss_pp),
  
]

# ============================================================
# 21. PAIRED COMPARISONS
# ============================================================

D3_paired <- do.call(
  
  rbind,
  
  lapply(
    
    modes,
    
    function(mode) {
      
      current <- positive[
        positive$mode == mode,
        ,
        drop = FALSE
      ]
      
      keys <- c(
        "group",
        "coef_id",
        "rho",
        "replicate"
      )
      
      PS <- current[
        current$method == "PS1_Signed",
        c(keys, "detected")
      ]
      
      do.call(
        
        rbind,
        
        lapply(
          
          setdiff(methods, "PS1_Signed"),
          
          function(method) {
            
            competitor <- current[
              current$method == method,
              c(keys, "detected")
            ]
            
            M <- merge(
              PS,
              competitor,
              by = keys,
              suffixes = c("_PS", "_Ref")
            )
            
            stopifnot(
              nrow(M) == nrow(PS)
            )
            
            data.frame(
              
              mode = mode,
              
              competitor = method,
              
              PS_gain_pp = 100*mean(
                
                as.numeric(M$detected_PS) -
                  
                  as.numeric(M$detected_Ref)
              ),
              
              PS_wins = sum(
                M$detected_PS &
                  !M$detected_Ref
              ),
              
              PS_losses = sum(
                !M$detected_PS &
                  M$detected_Ref
              )
            )
          }
        )
      )
    }
  )
)

D3_paired <- D3_paired[
  order(
    D3_paired$mode,
    D3_paired$PS_gain_pp
  ),
]

# ============================================================
# 22. ASSOCIATION WITH TRUE DISTORTION
# ============================================================

D3_distortion <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      D3_scores,
      
      interaction(
        D3_scores$group,
        D3_scores$coef_id,
        D3_scores$mode,
        D3_scores$method,
        drop = TRUE
      )
    ),
    
    function(d) {
      
      data.frame(
        
        mode = d$mode[1],
        
        method = d$method[1],
        
        shape_correlation = suppressWarnings(
          cor(
            d$score,
            d$true_distortion,
            method = "spearman"
          )
        ),
        
        bias_correlation = suppressWarnings(
          cor(
            d$score,
            d$true_bias,
            method = "spearman"
          )
        )
      )
    }
  )
)

D3_distortion_summary <- aggregate(
  
  cbind(
    shape_correlation,
    bias_correlation
  ) ~ mode + method,
  
  data = D3_distortion,
  
  FUN = function(x) mean(x, na.rm = TRUE),
  
  na.action = na.pass
)

# ============================================================
# 23. SAVE RESULTS
# ============================================================

saveRDS(
  
  list(
    
    configuration = cfg,
    
    coefficients = coef_bank,
    
    design = design,
    
    scores = D3_scores,
    
    detection = D3_detection,
    
    matched = D3_matched,
    
    pooled = D3_pooled,
    
    pool_loss = D3_pool_loss,
    
    family = D3_family,
    
    mechanism = D3_mechanism,
    
    strength = D3_strength,
    
    coefficient_results = D3_coefficients,
    
    coefficient_false_positives =
      D3_null_coefficients,
    
    paired = D3_paired,
    
    distortion = D3_distortion_summary,
    
    elapsed = Sys.time()-D3_start
  ),
  
  "PowerScan_D3_results.rds",
  
  compress = FALSE
)

# ============================================================
# 24. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("D3 COEFFICIENT-MATCHED CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  D3_matched,
  row.names = FALSE,
  digits = 5
)

cat("\n========================================\n")
cat("D3 POOLED COEFFICIENT CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  D3_pooled,
  row.names = FALSE,
  digits = 5
)

cat("\nPERFORMANCE LOSS FROM POOLING\n\n")

print(
  D3_pool_loss,
  row.names = FALSE,
  digits = 5
)

cat("\nPAIRED COMPARISONS\n\n")

print(
  D3_paired,
  row.names = FALSE,
  digits = 5
)

cat("\nTRUE DISTORTION ASSOCIATION\n\n")

print(
  D3_distortion_summary,
  row.names = FALSE,
  digits = 5
)

cat("\nPS1 SIGNED BY COEFFICIENT SET\n\n")

print(
  subset(
    D3_coefficients,
    method == "PS1_Signed"
  ),
  row.names = FALSE
)

cat("\nPS1 SIGNED FALSE POSITIVES BY COEFFICIENT\n\n")

print(
  subset(
    D3_null_coefficients,
    method == "PS1_Signed"
  ),
  row.names = FALSE
)

cat("\nD3 COMPLETED\n\n")

print(Sys.time()-D3_start)

print(D3_matched, row.names = FALSE)

print(D3_pooled, row.names = FALSE)

print(D3_pool_loss, row.names = FALSE)



# ============================================================
# POWERSCAN D4
# Four anomaly detectors + fingerprint standardisation
#
# Run AFTER D3 in the same R session.
# Same datasets, coefficients and random seeds as D3.
# ============================================================

library(parallel)

D4_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

stopifnot(
  exists("cfg"),
  exists("coef_bank"),
  exists("design"),
  exists("generate_bank")
)

D4_cfg <- list(
  workers = 4L,
  k = 5L,
  shrinkage = 0.1,
  alpha = 0.05,
  
  # Save fingerprints for subsequent experiments
  save_banks = TRUE
)

dir.create(
  "PowerScan_D4_banks",
  showWarnings = FALSE
)

D4_cfg$cache_dir <- normalizePath(
  "PowerScan_D4_banks"
)

# Homogeneous fingerprints suitable for
# individual profile standardisation.

D4_profile_methods <- c(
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

cat("D4 sample size:", cfg$n, "\n")
cat("Coefficient configurations per family:",
    cfg$coef_N, "\n")
cat("KNN neighbours:", D4_cfg$k, "\n")
cat("Mahalanobis shrinkage:",
    D4_cfg$shrinkage, "\n")


# ============================================================
# 2. STANDARDISE EACH INDIVIDUAL FINGERPRINT
#
# Removes each fingerprint's own mean and SD.
# Applied BEFORE reference pooling.
# ============================================================

D4_profile_z <- function(X) {
  
  X <- as.matrix(X)
  
  if (ncol(X) == 1L) return(X)
  
  X <- sweep(
    X,
    1,
    rowMeans(X),
    "-"
  )
  
  spread <- sqrt(
    rowSums(X^2)/(ncol(X)-1)
  )
  
  sweep(
    X,
    1,
    pmax(spread, 1e-12),
    "/"
  )
}


# ============================================================
# 3. FEATURE-WISE REFERENCE STANDARDISATION
#
# Learn means and SDs from normal reference data.
# Apply the SAME transformation to calibration and test.
# ============================================================

D4_z <- function(X, reference) {
  
  X <- sweep(
    X,
    2,
    reference$centre,
    "-"
  )
  
  sweep(
    X,
    2,
    reference$spread,
    "/"
  )
}


# ============================================================
# 4. DETECTOR 1: POOLED RMS
#
# Original D3 pooled approach.
# ============================================================

D4_pooled_rms <- function(Z) {
  
  sqrt(rowMeans(Z^2))
}


# ============================================================
# 5. DETECTOR 2: NEAREST STANDARDISED CENTRE
#
# Each coefficient configuration retains its own
# reference mean and reference SD.
#
# Test coefficient identity is NOT supplied.
# ============================================================

D4_nearest_centre <- function(
    X,
    reference_list
) {
  
  distances <- lapply(
    
    reference_list,
    
    function(R) {
      
      fitted <- fit_reference(R)
      
      Z <- D4_z(X, fitted)
      
      sqrt(rowMeans(Z^2))
    }
  )
  
  D <- do.call(
    cbind,
    distances
  )
  
  apply(D, 1, min)
}


# ============================================================
# 6. DETECTOR 3: KNN ANOMALY DETECTION
#
# Reference data have already been standardised.
# Uses normal reference fingerprints ONLY.
# ============================================================

D4_knn <- function(
    query,
    reference,
    k = 5L
) {
  
  k <- min(k, nrow(reference))
  
  # Squared Euclidean distances
  
  D2 <- outer(
    
    rowSums(query^2),
    
    rowSums(reference^2),
    
    "+"
  ) - 2*tcrossprod(query, reference)
  
  D2 <- pmax(D2, 0)
  
  # Average distance to the k nearest
  # normal reference fingerprints.
  
  apply(
    
    D2,
    
    1,
    
    function(d) {
      
      nearest <- sort(
        d,
        partial = k
      )[seq_len(k)]
      
      mean(sqrt(nearest))
    }
  ) / sqrt(ncol(reference))
}


# ============================================================
# 7. DETECTOR 4: REGULARISED MAHALANOBIS
#
# Covariance-aware distance.
#
# Shrinkage prevents nearly identical PowerScan
# coordinates from producing an unstable inverse.
# ============================================================

D4_mahalanobis <- function(
    query,
    reference,
    shrinkage = 0.1
) {
  
  d <- ncol(reference)
  
  covariance <- crossprod(reference) /
    (nrow(reference)-1)
  
  regularised <-
    
    (1-shrinkage)*covariance +
    
    shrinkage*diag(d)
  
  R <- chol(regularised)
  
  # Whiten the query without directly
  # calculating the covariance inverse.
  
  whitened <- t(
    
    forwardsolve(
      
      t(R),
      
      t(query)
    )
  )
  
  sqrt(rowMeans(whitened^2))
}


# ============================================================
# 8. INDEPENDENT THRESHOLD CALIBRATION
#
# Equivalent to the D1-D3 rank-based test:
#
# p = (1 + number of calibration scores >= score)
#     / (N_calibration + 1)
# ============================================================

D4_threshold <- function(
    calibration_scores,
    alpha = 0.05
) {
  
  N <- length(calibration_scores)
  
  k <- floor(alpha*(N+1))
  
  if (k < 1L) return(Inf)
  
  sort(
    calibration_scores,
    decreasing = TRUE
  )[k]
}


# ============================================================
# 9. APPLY ALL FOUR DETECTORS
#
# Every detector receives the same reference,
# calibration and test fingerprints.
# ============================================================

D4_apply_detectors <- function(
    reference_list,
    calibration,
    test
) {
  
  reference <- do.call(
    rbind,
    reference_list
  )
  
  # Combine queries for efficiency.
  # Reference fitting does not use either set.
  
  query <- rbind(
    calibration,
    test
  )
  
  N_cal <- nrow(calibration)
  
  fitted <- fit_reference(reference)
  
  Z_reference <- D4_z(
    reference,
    fitted
  )
  
  Z_query <- D4_z(
    query,
    fitted
  )
  
  scores <- list(
    
    Pooled_RMS = D4_pooled_rms(
      Z_query
    ),
    
    Nearest_Centre = D4_nearest_centre(
      query,
      reference_list
    ),
    
    KNN = D4_knn(
      Z_query,
      Z_reference,
      k = D4_cfg$k
    ),
    
    Mahalanobis = D4_mahalanobis(
      Z_query,
      Z_reference,
      shrinkage = D4_cfg$shrinkage
    )
  )
  
  lapply(
    
    scores,
    
    function(s) {
      
      cal <- s[seq_len(N_cal)]
      
      test_score <- s[
        N_cal+seq_len(nrow(test))
      ]
      
      threshold <- D4_threshold(
        cal,
        D4_cfg$alpha
      )
      
      list(
        detected = test_score > threshold,
        score = test_score,
        threshold = threshold
      )
    }
  )
}


# ============================================================
# 10. GENERATE OR RELOAD NORMAL AND TEST BANKS
#
# Identical generation order and seeds to D3.
#
# Each group:
#   5 coefficient configurations
#   200 normal reference datasets
#   495 normal calibration datasets
#   450 test datasets
# ============================================================

D4_get_banks <- function(specification) {
  
  cache_file <- file.path(
    
    D4_cfg$cache_dir,
    
    sprintf(
      "group_%03d.rds",
      specification$id
    )
  )
  
  models <- coef_bank[
    coef_bank$family ==
      specification$family,
  ]
  
  signature <- list(
    configuration = cfg,
    specification = specification,
    coefficients = models
  )
  
  # Reload if an identical bank already exists.
  
  if (file.exists(cache_file)) {
    
    cached <- tryCatch(
      readRDS(cache_file),
      error = function(e) NULL
    )
    
    if (
      !is.null(cached) &&
      identical(cached$signature, signature)
    ) {
      
      return(cached)
    }
  }
  
  models <- lapply(
    
    seq_len(nrow(models)),
    
    function(i) as.list(models[i, ])
  )
  
  set.seed(
    cfg$seed+10000L*specification$id
  )
  
  # Normal reference datasets
  
  reference <- lapply(
    
    models,
    
    function(model) {
      
      generate_bank(
        model,
        specification,
        rho = 0,
        N = cfg$reference_N
      )
    }
  )
  
  # Independent null calibration datasets
  
  calibration <- lapply(
    
    models,
    
    function(model) {
      
      generate_bank(
        model,
        specification,
        rho = 0,
        N = cfg$calibration_N
      )
    }
  )
  
  # Independent test datasets
  
  test <- list()
  metadata <- list()
  
  counter <- 0L
  
  for (i in seq_along(models)) {
    
    for (rho in cfg$correlations) {
      
      counter <- counter+1L
      
      test[[counter]] <- generate_bank(
        models[[i]],
        specification,
        rho,
        N = cfg$test_N
      )
      
      metadata[[counter]] <- data.frame(
        
        coef_id = models[[i]]$coef_id,
        
        rho = rho,
        
        replicate = seq_len(cfg$test_N)
      )
    }
  }
  
  result <- list(
    
    signature = signature,
    
    reference = reference,
    
    calibration = calibration,
    
    test = test,
    
    metadata = do.call(rbind, metadata)
  )
  
  # Save for subsequent experiments.
  
  if (D4_cfg$save_banks) {
    
    saveRDS(
      result,
      cache_file,
      compress = FALSE
    )
  }
  
  result
}


# ============================================================
# 11. EXTRACT ONE FINGERPRINT METHOD FROM A BANK
# ============================================================

D4_extract_bank <- function(
    banks,
    method,
    representation
) {
  
  lapply(
    
    banks,
    
    function(B) {
      
      X <- B$features[[method]]
      
      if (representation == "Profile_Z") {
        
        X <- D4_profile_z(X)
      }
      
      X
    }
  )
}


# ============================================================
# 12. RUN ONE EXPERIMENTAL GROUP
# ============================================================

D4_run_group <- function(specification) {
  
  banks <- D4_get_banks(
    specification
  )
  
  methods <- names(
    banks$reference[[1]]$features
  )
  
  meta <- banks$metadata
  
  # Aggregate results without retaining millions
  # of duplicate rows in memory.
  
  groups <- split(
    
    seq_len(nrow(meta)),
    
    interaction(
      meta$coef_id,
      meta$rho,
      drop = TRUE
    )
  )
  
  output <- list()
  counter <- 0L
  
  for (method in methods) {
    
    representations <- "Original"
    
    if (method %in% D4_profile_methods) {
      
      representations <- c(
        "Original",
        "Profile_Z"
      )
    }
    
    for (representation in representations) {
      
      reference_list <- D4_extract_bank(
        
        banks$reference,
        
        method,
        
        representation
      )
      
      calibration <- do.call(
        
        rbind,
        
        D4_extract_bank(
          banks$calibration,
          method,
          representation
        )
      )
      
      test <- do.call(
        
        rbind,
        
        D4_extract_bank(
          banks$test,
          method,
          representation
        )
      )
      
      detector_results <- D4_apply_detectors(
        
        reference_list,
        
        calibration,
        
        test
      )
      
      for (detector in names(detector_results)) {
        
        detected <-
          
          detector_results[[detector]]$detected
        
        counter <- counter+1L
        
        output[[counter]] <- do.call(
          
          rbind,
          
          lapply(
            
            groups,
            
            function(ids) {
              
              data.frame(
                
                group = specification$id,
                
                family = specification$family,
                
                mechanism =
                  specification$mechanism,
                
                strength = specification$strength,
                
                coef_id = meta$coef_id[ids[1]],
                
                rho = meta$rho[ids[1]],
                
                method = method,
                
                representation = representation,
                
                detector = detector,
                
                N = length(ids),
                
                hits = sum(detected[ids]),
                
                mean_score = mean(
                  detector_results[[detector]]$
                    score[ids]
                ),
                
                threshold =
                  detector_results[[detector]]$
                  threshold
              )
            }
          )
        )
      }
    }
  }
  
  do.call(rbind, output)
}


# ============================================================
# 13. PARALLEL EXECUTION
# ============================================================

D4_run <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(design)),
    
    function(i) as.list(design[i, ])
  )
  
  if (D4_cfg$workers == 1L) {
    
    return(
      lapply(jobs, D4_run_group)
    )
  }
  
  cl <- makePSOCKcluster(
    D4_cfg$workers
  )
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  # Export original D3 functions
  # and new D4 functions.
  
  clusterExport(
    
    cl,
    
    varlist = c(
      
      "cfg",
      "coef_bank",
      
      "direct_function",
      "generate_data",
      
      "unit_vector",
      "unit_columns",
      "normalise_shape",
      "cor_profile",
      
      "power_transform",
      "power_matrix",
      
      "legendre_matrix",
      "chebyshev_matrix",
      "fourier_matrix",
      "spline_matrix",
      "gaussian_matrix",
      "bins_matrix",
      
      "residual_diagnostics",
      "extract_features",
      "generate_bank",
      "fit_reference",
      
      "D4_cfg",
      "D4_profile_methods",
      
      "D4_profile_z",
      "D4_z",
      
      "D4_pooled_rms",
      "D4_nearest_centre",
      "D4_knn",
      "D4_mahalanobis",
      "D4_threshold",
      "D4_apply_detectors",
      
      "D4_get_banks",
      "D4_extract_bank",
      "D4_run_group"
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
      seq_along(jobs)/D4_cfg$workers
    )
  )
  
  for (ids in batches) {
    
    results[ids] <- parLapplyLB(
      
      cl,
      
      jobs[ids],
      
      D4_run_group
    )
    
    cat(
      
      "Groups completed:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        
        as.numeric(
          
          difftime(
            Sys.time(),
            D4_start,
            units = "mins"
          )
        ),
        
        2
      ),
      
      "\n"
    )
  }
  
  results
}

D4_raw <- D4_run()

D4_scores <- do.call(
  rbind,
  D4_raw
)

rownames(D4_scores) <- NULL


# ============================================================
# 14. OVERALL DETECTION TABLE
# ============================================================

D4_detection <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      D4_scores,
      
      interaction(
        
        D4_scores$method,
        
        D4_scores$representation,
        
        D4_scores$detector,
        
        drop = TRUE
      )
    ),
    
    function(d) {
      
      rate <- function(rho) {
        
        ids <- d$rho == rho
        
        100*sum(d$hits[ids]) /
          sum(d$N[ids])
      }
      
      data.frame(
        
        method = d$method[1],
        
        representation = d$representation[1],
        
        detector = d$detector[1],
        
        False_positive_pct = rate(0),
        
        Rho_04_pct = rate(0.4),
        
        Rho_08_pct = rate(0.8),
        
        Mean_positive_pct = mean(
          
          c(
            rate(0.4),
            rate(0.8)
          )
        )
      )
    }
  )
)

D4_detection <- D4_detection[
  
  order(
    -D4_detection$Mean_positive_pct
  ),
  
]

rownames(D4_detection) <- NULL


# ============================================================
# 15. CHECK REPRODUCTION OF D3
#
# Original + Pooled_RMS should reproduce D3.
# ============================================================

D4_reproduction <- NULL

if (exists("D3_pooled")) {
  
  D4_old <- subset(
    
    D4_detection,
    
    representation == "Original" &
      detector == "Pooled_RMS"
  )
  
  D4_reproduction <- merge(
    
    D3_pooled[
      ,
      c(
        "method",
        "Mean_positive_pct"
      )
    ],
    
    D4_old[
      ,
      c(
        "method",
        "Mean_positive_pct"
      )
    ],
    
    by = "method",
    
    suffixes = c("_D3", "_D4")
  )
  
  D4_reproduction$Difference_pp <-
    
    D4_reproduction$Mean_positive_pct_D4 -
    
    D4_reproduction$Mean_positive_pct_D3
}


# ============================================================
# 16. PS1 SIGNED AND R2 CHAMPIONSHIP
# ============================================================

D4_PS1 <- subset(
  
  D4_detection,
  
  method %in% c(
    "PS1_Signed",
    "PS1_R2"
  )
)


# ============================================================
# 17. BEST METHODS WITHOUT ORACLE PRIVILEGES
# ============================================================

D4_nonoracle <- subset(
  
  D4_detection,
  
  !method %in% c(
    "Oracle",
    "OracleFit"
  )
)

D4_best_by_detector <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      D4_nonoracle,
      
      interaction(
        
        D4_nonoracle$detector,
        
        D4_nonoracle$representation,
        
        drop = TRUE
      )
    ),
    
    function(d) {
      
      head(
        
        d[
          
          order(
            -d$Mean_positive_pct
          ),
          
        ],
        
        10
      )
    }
  )
)

rownames(D4_best_by_detector) <- NULL


# ============================================================
# 18. STANDARDISATION EFFECT
#
# Positive gain means individual fingerprint
# standardisation improves detection.
# ============================================================

D4_original <- subset(
  
  D4_detection,
  
  representation == "Original"
)

D4_standardised <- subset(
  
  D4_detection,
  
  representation == "Profile_Z"
)

D4_standardisation_gain <- merge(
  
  D4_original[
    ,
    c(
      "method",
      "detector",
      "Mean_positive_pct",
      "False_positive_pct"
    )
  ],
  
  D4_standardised[
    ,
    c(
      "method",
      "detector",
      "Mean_positive_pct",
      "False_positive_pct"
    )
  ],
  
  by = c(
    "method",
    "detector"
  ),
  
  suffixes = c(
    "_Original",
    "_Standardised"
  )
)

D4_standardisation_gain$Gain_pp <-
  
  D4_standardisation_gain$
  Mean_positive_pct_Standardised -
  
  D4_standardisation_gain$
  Mean_positive_pct_Original

D4_standardisation_gain <-
  
  D4_standardisation_gain[
    
    order(
      -D4_standardisation_gain$Gain_pp
    ),
    
  ]


# ============================================================
# 19. PERFORMANCE BY FUNCTION FAMILY
# ============================================================

D4_family <- aggregate(
  
  cbind(hits, N) ~
    
    family +
    method +
    representation +
    detector,
  
  data = subset(
    D4_scores,
    rho > 0
  ),
  
  FUN = sum
)

D4_family$Detection_pct <-
  
  100*D4_family$hits/D4_family$N


# ============================================================
# 20. PERFORMANCE BY LATENT MECHANISM
# ============================================================

D4_mechanism <- aggregate(
  
  cbind(hits, N) ~
    
    mechanism +
    method +
    representation +
    detector,
  
  data = subset(
    D4_scores,
    rho > 0
  ),
  
  FUN = sum
)

D4_mechanism$Detection_pct <-
  
  100*D4_mechanism$hits/D4_mechanism$N


# ============================================================
# 21. FALSE POSITIVES BY COEFFICIENT SET
#
# Important: a 5% pooled false-positive rate
# may conceal severe coefficient-specific errors.
# ============================================================

D4_null_coef <- aggregate(
  
  cbind(hits, N) ~
    
    family +
    coef_id +
    method +
    representation +
    detector,
  
  data = subset(
    D4_scores,
    rho == 0
  ),
  
  FUN = sum
)

D4_null_coef$False_positive_pct <-
  
  100*D4_null_coef$hits/D4_null_coef$N

D4_worst_null <- aggregate(
  
  False_positive_pct ~
    
    method +
    representation +
    detector,
  
  data = D4_null_coef,
  
  FUN = max
)

names(D4_worst_null)[4] <-
  
  "Worst_coefficient_FP_pct"

D4_PS1_null <- subset(
  
  D4_worst_null,
  
  method %in% c(
    "PS1_Signed",
    "PS1_R2"
  )
)


# ============================================================
# 22. SAVE ALL RESULTS
# ============================================================

saveRDS(
  
  list(
    
    configuration = D4_cfg,
    
    original_configuration = cfg,
    
    coefficients = coef_bank,
    
    scores = D4_scores,
    
    detection = D4_detection,
    
    PS1 = D4_PS1,
    
    best_by_detector = D4_best_by_detector,
    
    standardisation_gain =
      D4_standardisation_gain,
    
    family = D4_family,
    
    mechanism = D4_mechanism,
    
    null_by_coefficient = D4_null_coef,
    
    worst_null = D4_worst_null,
    
    reproduction = D4_reproduction,
    
    elapsed = Sys.time()-D4_start
  ),
  
  "PowerScan_D4_results.rds",
  
  compress = FALSE
)


# ============================================================
# 23. PRINT MAIN RESULTS
# ============================================================

cat("\n========================================\n")
cat("D4 PS1 CHAMPIONSHIP\n")
cat("========================================\n\n")

print(
  D4_PS1,
  row.names = FALSE,
  digits = 5
)

cat("\nTOP NON-ORACLE CONFIGURATIONS\n\n")

print(
  head(D4_nonoracle, 30),
  row.names = FALSE,
  digits = 5
)

cat("\nSTANDARDISATION EFFECT ON PS1\n\n")

print(
  
  subset(
    
    D4_standardisation_gain,
    
    method %in% c(
      "PS1_Signed",
      "PS1_R2"
    )
  ),
  
  row.names = FALSE,
  
  digits = 5
)

cat("\nPS1 WORST COEFFICIENT FALSE POSITIVES\n\n")

print(
  D4_PS1_null,
  row.names = FALSE,
  digits = 5
)

cat("\nD3 REPRODUCTION CHECK\n\n")

print(
  D4_reproduction,
  row.names = FALSE,
  digits = 5
)

cat("\nD4 COMPLETED\n\n")

print(Sys.time()-D4_start)



print(D4_PS1, row.names = FALSE)

print(head(D4_nonoracle, 30), row.names = FALSE)

print(D4_PS1_null, row.names = FALSE)

print(D4_reproduction, row.names = FALSE)

print(Sys.time()-D4_start)







































# ============================================================
# POWERSCAN D5
# Unseen coefficient generalisation
#
# Frozen D4 reference and calibration banks
# No retraining or threshold adjustment
# ============================================================

library(parallel)

D5_start <- Sys.time()

# ============================================================
# 1. CONFIGURATION
# ============================================================

stopifnot(
  exists("cfg"),
  exists("coef_bank"),
  exists("design"),
  exists("D4_cfg"),
  exists("D4_apply_detectors"),
  exists("D4_detection")
)

D5_cfg <- list(
  seed = 5065L,
  workers = 4L,
  new_coef_N = 20L,
  test_N = 5L
)

# Check that all frozen D4 banks exist

D5_cache_files <- file.path(
  D4_cfg$cache_dir,
  sprintf("group_%03d.rds", design$id)
)

stopifnot(all(file.exists(D5_cache_files)))


# ============================================================
# 2. GENERATE ENTIRELY NEW COEFFICIENTS
# ============================================================

set.seed(D5_cfg$seed)

D5_draw_coefficient <- function() {
  
  repeat {
    
    z <- rnorm(1, 0, cfg$coef_sd)
    
    if (abs(z) <= cfg$coef_limit) {
      return(z)
    }
  }
}

D5_coef_bank <- expand.grid(
  
  family = unique(coef_bank$family),
  
  coef_id = cfg$coef_N +
    seq_len(D5_cfg$new_coef_N),
  
  stringsAsFactors = FALSE
)

for (name in c("a", "b", "c", "d")) {
  
  D5_coef_bank[[name]] <- replicate(
    nrow(D5_coef_bank),
    D5_draw_coefficient()
  )
}

# Exactly the same parameter transformations as D3

D5_coef_bank$shift <- 0.5 * exp(
  0.5 * D5_coef_bank$c / cfg$coef_sd
)

D5_coef_bank$frequency <- 2 * exp(
  0.5 * D5_coef_bank$c / cfg$coef_sd
)

D5_coef_bank$phase <- pi * D5_coef_bank$d /
  (3 * cfg$coef_sd)


# ============================================================
# 3. COMPUTE SIGNAL CHARACTERISTICS
# ============================================================

D5_grid <- seq(
  0.5, 6,
  length.out = 20000
)

D5_coef_bank$signal_mean <- NA_real_
D5_coef_bank$signal_sd <- NA_real_

for (i in seq_len(nrow(D5_coef_bank))) {
  
  f <- direct_function(
    
    D5_grid,
    
    as.list(D5_coef_bank[i, ])
  )
  
  D5_coef_bank$signal_mean[i] <- mean(f)
  
  D5_coef_bank$signal_sd[i] <- sqrt(
    mean((f-mean(f))^2)
  )
}


# ============================================================
# 4. VERIFY COEFFICIENTS ARE UNSEEN
# ============================================================

D5_parameters <- list(
  
  Linear = c("a", "b"),
  
  Quadratic = c("a", "b", "c"),
  
  Logarithmic = c("a", "b", "shift"),
  
  Inverse = c("a", "b", "shift"),
  
  Sinusoidal = c(
    "a", "b", "frequency", "phase"
  )
)

for (family_name in names(D5_parameters)) {
  
  old <- coef_bank[
    coef_bank$family == family_name,
  ]
  
  new <- D5_coef_bank[
    D5_coef_bank$family == family_name,
  ]
  
  overlap <- merge(
    
    old,
    new,
    
    by = c(
      "family",
      D5_parameters[[family_name]]
    )
  )
  
  stopifnot(nrow(overlap) == 0L)
}

D5_total_N <- nrow(design) *
  D5_cfg$new_coef_N *
  D5_cfg$test_N *
  length(cfg$correlations)

cat("\nD5 EXPERIMENT\n\n")

cat("Known equations:",
    nrow(coef_bank), "\n")

cat("Unseen equations:",
    nrow(D5_coef_bank), "\n")

cat("New datasets:",
    D5_total_N, "\n")

cat("New observations:",
    D5_total_N*cfg$n, "\n")

cat("Coefficient overlap: ZERO\n")


# ============================================================
# 5. LOAD FROZEN D4 REFERENCE BANKS
#
# Never regenerate or modify the old banks.
# ============================================================

D5_load_reference <- function(specification) {
  
  cache_file <- file.path(
    
    D4_cfg$cache_dir,
    
    sprintf(
      "group_%03d.rds",
      specification$id
    )
  )
  
  stopifnot(file.exists(cache_file))
  
  cached <- readRDS(cache_file)
  
  expected <- list(
    
    configuration = cfg,
    
    specification = specification,
    
    coefficients = coef_bank[
      coef_bank$family ==
        specification$family,
    ]
  )
  
  stopifnot(
    identical(cached$signature, expected)
  )
  
  # Do not use old test observations for fitting.
  
  list(
    
    reference = cached$reference,
    
    calibration = cached$calibration
  )
}


# ============================================================
# 6. GENERATE NEW TEST DATASETS
#
# Both normal and distorted data use unseen
# coefficient configurations.
# ============================================================

D5_generate_test <- function(specification) {
  
  set.seed(
    
    D5_cfg$seed +
      10000L*specification$id
  )
  
  models <- D5_coef_bank[
    D5_coef_bank$family ==
      specification$family,
  ]
  
  test <- list()
  metadata <- list()
  
  counter <- 0L
  
  for (i in seq_len(nrow(models))) {
    
    model <- as.list(models[i, ])
    
    for (rho in cfg$correlations) {
      
      counter <- counter+1L
      
      test[[counter]] <- generate_bank(
        
        model,
        
        specification,
        
        rho,
        
        N = D5_cfg$test_N
      )
      
      metadata[[counter]] <- data.frame(
        
        coef_id = model$coef_id,
        
        signal_sd = model$signal_sd,
        
        rho = rho,
        
        replicate = seq_len(
          D5_cfg$test_N
        )
      )
    }
  }
  
  list(
    
    test = test,
    
    metadata = do.call(
      rbind,
      metadata
    )
  )
}


# ============================================================
# 7. EVALUATE ALL FROZEN D4 DETECTORS
# ============================================================

D5_run_group <- function(specification) {
  
  frozen <- D5_load_reference(
    specification
  )
  
  new_data <- D5_generate_test(
    specification
  )
  
  methods <- names(
    frozen$reference[[1]]$features
  )
  
  meta <- new_data$metadata
  
  groups <- split(
    
    seq_len(nrow(meta)),
    
    interaction(
      meta$coef_id,
      meta$rho,
      drop = TRUE
    )
  )
  
  output <- list()
  counter <- 0L
  
  for (method in methods) {
    
    representations <- "Original"
    
    if (method %in% D4_profile_methods) {
      
      representations <- c(
        "Original",
        "Profile_Z"
      )
    }
    
    for (representation in representations) {
      
      # Frozen D4 reference fingerprints
      
      reference_list <- D4_extract_bank(
        
        frozen$reference,
        
        method,
        
        representation
      )
      
      # Frozen D4 calibration fingerprints
      
      calibration <- do.call(
        
        rbind,
        
        D4_extract_bank(
          frozen$calibration,
          method,
          representation
        )
      )
      
      # Only these fingerprints are new
      
      test <- do.call(
        
        rbind,
        
        D4_extract_bank(
          new_data$test,
          method,
          representation
        )
      )
      
      # Reconstruct precisely the same D4 detector
      # from the same frozen normal banks.
      
      detector_results <- D4_apply_detectors(
        
        reference_list,
        
        calibration,
        
        test
      )
      
      for (detector in names(detector_results)) {
        
        result <- detector_results[[detector]]
        
        counter <- counter+1L
        
        output[[counter]] <- do.call(
          
          rbind,
          
          lapply(
            
            groups,
            
            function(ids) {
              
              data.frame(
                
                group = specification$id,
                
                family = specification$family,
                
                mechanism =
                  specification$mechanism,
                
                strength =
                  specification$strength,
                
                coef_id =
                  meta$coef_id[ids[1]],
                
                signal_sd =
                  meta$signal_sd[ids[1]],
                
                rho =
                  meta$rho[ids[1]],
                
                method = method,
                
                representation =
                  representation,
                
                detector = detector,
                
                N = length(ids),
                
                hits = sum(
                  result$detected[ids]
                ),
                
                mean_score = mean(
                  result$score[ids]
                ),
                
                threshold =
                  result$threshold
              )
            }
          )
        )
      }
    }
  }
  
  do.call(rbind, output)
}


# ============================================================
# 8. PARALLEL EXECUTION
# ============================================================

D5_run <- function() {
  
  jobs <- lapply(
    
    seq_len(nrow(design)),
    
    function(i) as.list(design[i, ])
  )
  
  if (D5_cfg$workers == 1L) {
    
    return(
      lapply(jobs, D5_run_group)
    )
  }
  
  cl <- makePSOCKcluster(
    D5_cfg$workers
  )
  
  on.exit(
    stopCluster(cl),
    add = TRUE
  )
  
  clusterExport(
    
    cl,
    
    varlist = c(
      
      # Original D3 configuration
      
      "cfg",
      "coef_bank",
      
      # Original D3 simulation functions
      
      "direct_function",
      "generate_data",
      
      "unit_vector",
      "unit_columns",
      "normalise_shape",
      "cor_profile",
      
      "power_transform",
      "power_matrix",
      
      "legendre_matrix",
      "chebyshev_matrix",
      "fourier_matrix",
      "spline_matrix",
      "gaussian_matrix",
      "bins_matrix",
      
      "residual_diagnostics",
      "extract_features",
      "generate_bank",
      
      "fit_reference",
      
      # Frozen D4 detector functions
      
      "D4_cfg",
      "D4_profile_methods",
      
      "D4_profile_z",
      "D4_z",
      "D4_pooled_rms",
      "D4_nearest_centre",
      "D4_knn",
      "D4_mahalanobis",
      "D4_threshold",
      "D4_apply_detectors",
      "D4_extract_bank",
      
      # New D5 functions and coefficients
      
      "D5_cfg",
      "D5_coef_bank",
      
      "D5_load_reference",
      "D5_generate_test",
      "D5_run_group"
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
      seq_along(jobs)/D5_cfg$workers
    )
  )
  
  for (ids in batches) {
    
    results[ids] <- parLapplyLB(
      
      cl,
      
      jobs[ids],
      
      D5_run_group
    )
    
    cat(
      
      "Completed:",
      
      max(ids), "/", length(jobs),
      
      "| Elapsed minutes:",
      
      round(
        
        as.numeric(
          
          difftime(
            Sys.time(),
            D5_start,
            units = "mins"
          )
        ),
        
        2
      ),
      
      "\n"
    )
  }
  
  results
}

D5_raw <- D5_run()

D5_scores <- do.call(
  rbind,
  D5_raw
)

rownames(D5_scores) <- NULL


# ============================================================
# 9. VERIFY THRESHOLDS DID NOT CHANGE
# ============================================================

D5_threshold_check <- NULL

if (exists("D4_scores")) {
  
  threshold_columns <- c(
    
    "group",
    "method",
    "representation",
    "detector",
    "threshold"
  )
  
  old_thresholds <- unique(
    
    D4_scores[, threshold_columns]
  )
  
  new_thresholds <- unique(
    
    D5_scores[, threshold_columns]
  )
  
  D5_threshold_check <- merge(
    
    old_thresholds,
    
    new_thresholds,
    
    by = threshold_columns[1:4],
    
    suffixes = c("_D4", "_D5")
  )
  
  stopifnot(
    
    nrow(D5_threshold_check) ==
      nrow(old_thresholds),
    
    nrow(D5_threshold_check) ==
      nrow(new_thresholds)
  )
  
  D5_threshold_check$difference <-
    
    D5_threshold_check$threshold_D5 -
    
    D5_threshold_check$threshold_D4
  
  max_difference <- max(
    
    abs(D5_threshold_check$difference)
  )
  
  cat(
    "\nMaximum threshold difference:",
    max_difference,
    "\n"
  )
  
  stopifnot(max_difference < 1e-8)
}


# ============================================================
# 10. GENERAL PERFORMANCE SUMMARY
# ============================================================

D5_summarise <- function(data, fields) {
  
  grouping <- do.call(
    
    interaction,
    
    c(
      unname(as.list(data[fields])),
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
        
        TPR <- mean(c(TPR04, TPR08))
        
        cbind(
          
          d[1, fields, drop = FALSE],
          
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

D5_detection <- D5_summarise(
  
  D5_scores,
  
  c(
    "method",
    "representation",
    "detector"
  )
)

D5_detection <- D5_detection[
  
  order(
    -D5_detection$Balanced_accuracy_pct
  ),
  
]


# ============================================================
# 11. D4 VS D5 GENERALISATION
# ============================================================

D5_generalisation <- merge(
  
  D4_detection,
  
  D5_detection,
  
  by = c(
    "method",
    "representation",
    "detector"
  ),
  
  suffixes = c("_D4", "_D5")
)

D5_generalisation$Detection_loss_pp <-
  
  D5_generalisation$Mean_positive_pct_D4 -
  
  D5_generalisation$Mean_positive_pct_D5

D5_generalisation$FP_increase_pp <-
  
  D5_generalisation$False_positive_pct_D5 -
  
  D5_generalisation$False_positive_pct_D4

D5_generalisation$Balanced_accuracy_D4 <-
  
  (
    
    D5_generalisation$Mean_positive_pct_D4 +
      
      100 -
      
      D5_generalisation$False_positive_pct_D4
    
  )/2

D5_generalisation$Balanced_accuracy_loss_pp <-
  
  D5_generalisation$Balanced_accuracy_D4 -
  
  D5_generalisation$Balanced_accuracy_pct


# ============================================================
# 12. PERFORMANCE BY FUNCTION FAMILY
# ============================================================

D5_family <- D5_summarise(
  
  D5_scores,
  
  c(
    
    "family",
    
    "method",
    
    "representation",
    
    "detector"
  )
)


# ============================================================
# 13. PERFORMANCE BY LATENT MECHANISM
# ============================================================

D5_mechanism <- D5_summarise(
  
  D5_scores,
  
  c(
    
    "mechanism",
    
    "method",
    
    "representation",
    
    "detector"
  )
)


# ============================================================
# 14. PERFORMANCE BY INDIVIDUAL UNSEEN EQUATION
# ============================================================

D5_coefficients <- D5_summarise(
  
  D5_scores,
  
  c(
    
    "family",
    
    "coef_id",
    
    "signal_sd",
    
    "method",
    
    "representation",
    
    "detector"
  )
)


# ============================================================
# 15. THE PRIMARY TEST
#
# D4 winner selected BEFORE seeing D5 results.
# ============================================================

D5_primary <- subset(
  
  D5_detection,
  
  method == "PS1_Signed" &
    
    representation == "Original" &
    
    detector == "Nearest_Centre"
)

D5_primary_family <- subset(
  
  D5_family,
  
  method == "PS1_Signed" &
    
    representation == "Original" &
    
    detector == "Nearest_Centre"
)

D5_primary_mechanism <- subset(
  
  D5_mechanism,
  
  method == "PS1_Signed" &
    
    representation == "Original" &
    
    detector == "Nearest_Centre"
)

D5_primary_coefficients <- subset(
  
  D5_coefficients,
  
  method == "PS1_Signed" &
    
    representation == "Original" &
    
    detector == "Nearest_Centre"
)


# ============================================================
# 16. FALSE-POSITIVE DISTRIBUTION
#
# How many entirely new normal equations
# are being incorrectly rejected?
# ============================================================

D5_primary_FP <- data.frame(
  
  Mean_FP = mean(
    
    D5_primary_coefficients$
      False_positive_pct
  ),
  
  Median_FP = median(
    
    D5_primary_coefficients$
      False_positive_pct
  ),
  
  P90_FP = unname(
    
    quantile(
      
      D5_primary_coefficients$
        False_positive_pct,
      
      0.9
    )
  ),
  
  Worst_FP = max(
    
    D5_primary_coefficients$
      False_positive_pct
  ),
  
  Equations_FP_above_10 = sum(
    
    D5_primary_coefficients$
      False_positive_pct > 10
  ),
  
  Equations_FP_above_50 = sum(
    
    D5_primary_coefficients$
      False_positive_pct > 50
  )
)


# ============================================================
# 17. PS1 DETECTOR COMPARISON
# ============================================================

D5_PS1 <- subset(
  
  D5_detection,
  
  method %in% c(
    "PS1_Signed",
    "PS1_R2"
  )
)

D5_PS1_comparison <- subset(
  
  D5_generalisation,
  
  method %in% c(
    "PS1_Signed",
    "PS1_R2"
  ) & representation == "Original"
)

D5_PS1_comparison <- D5_PS1_comparison[
  
  ,
  
  c(
    
    "method",
    
    "detector",
    
    "Mean_positive_pct_D4",
    
    "Mean_positive_pct_D5",
    
    "Detection_loss_pp",
    
    "False_positive_pct_D4",
    
    "False_positive_pct_D5",
    
    "FP_increase_pp",
    
    "Balanced_accuracy_pct"
  )
]


# ============================================================
# 18. NON-ORACLE CHAMPIONSHIP
#
# Rank by balanced accuracy, NOT just sensitivity.
# ============================================================

D5_nonoracle <- subset(
  
  D5_detection,
  
  !method %in% c(
    "Oracle",
    "OracleFit"
  )
)

D5_nonoracle <- D5_nonoracle[
  
  order(
    -D5_nonoracle$Balanced_accuracy_pct
  ),
  
]


# ============================================================
# 19. SAVE RESULTS
# ============================================================

saveRDS(
  
  list(
    
    configuration = D5_cfg,
    
    original_configuration = cfg,
    
    known_coefficients = coef_bank,
    
    unseen_coefficients = D5_coef_bank,
    
    scores = D5_scores,
    
    detection = D5_detection,
    
    generalisation = D5_generalisation,
    
    family = D5_family,
    
    mechanism = D5_mechanism,
    
    coefficient_results = D5_coefficients,
    
    primary = D5_primary,
    
    primary_FP = D5_primary_FP,
    
    PS1 = D5_PS1,
    
    nonoracle = D5_nonoracle,
    
    threshold_check = D5_threshold_check,
    
    elapsed = Sys.time()-D5_start
  ),
  
  "PowerScan_D5_results.rds",
  
  compress = FALSE
)


# ============================================================
# 20. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("D5 PRIMARY TEST: D4 WINNER\n")
cat("========================================\n\n")

print(
  D5_primary,
  row.names = FALSE,
  digits = 5
)

cat("\nD5 PS1 DETECTOR CHAMPIONSHIP\n\n")

print(
  D5_PS1,
  row.names = FALSE,
  digits = 5
)

cat("\nD4 VS D5 GENERALISATION\n\n")

print(
  D5_PS1_comparison,
  row.names = FALSE,
  digits = 5
)

cat("\nTOP NON-ORACLE CONFIGURATIONS\n\n")

print(
  head(D5_nonoracle, 25),
  row.names = FALSE,
  digits = 5
)

cat("\nPRIMARY PERFORMANCE BY FAMILY\n\n")

print(
  D5_primary_family,
  row.names = FALSE,
  digits = 5
)

cat("\nPRIMARY PERFORMANCE BY MECHANISM\n\n")

print(
  D5_primary_mechanism,
  row.names = FALSE,
  digits = 5
)

cat("\nPRIMARY FALSE-POSITIVE DISTRIBUTION\n\n")

print(
  D5_primary_FP,
  row.names = FALSE,
  digits = 5
)

cat("\nD5 COMPLETED\n\n")

print(Sys.time()-D5_start)




print(D5_primary, row.names = FALSE)

print(D5_PS1_comparison, row.names = FALSE)

print(head(D5_nonoracle, 25), row.names = FALSE)

print(D5_primary_family, row.names = FALSE)

print(D5_primary_FP, row.names = FALSE)

print(Sys.time()-D5_start)