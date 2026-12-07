# ============================================================
# POWERSCAN D1
# HIDDEN VARIABLE DISTORTION
# Standalone / parallel / no classification
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)

D1_start <- Sys.time()

cfg <- list(
  n = 400L,
  seed = 2060L,
  workers = 4L,
  reference_N = 40L,
  calibration_N = 99L,
  test_N = 60L,
  noise = 0.5,
  alpha = 0.05,
  powers = -10:10,
  strengths = c(0.5, 1.5),
  correlations = c(0, 0.4, 0.8)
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
  stringsAsFactors = FALSE
)

design$id <- seq_len(nrow(design))

cat(
  "Total simulated datasets:",
  nrow(design) * (
    cfg$reference_N +
      cfg$calibration_N +
      cfg$test_N * length(cfg$correlations)
  ),
  "\n"
)


# ============================================================
# 1. DIRECT FUNCTIONS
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

# Fixed population-scale approximation.
# Avoid sample-dependent structural coefficients.

population_grid <- seq(
  0.5, 6,
  length.out = 20000
)

function_constants <- setNames(
  
  lapply(families, function(family) {
    
    y <- direct_function(
      population_grid,
      family
    )
    
    c(
      centre = mean(y),
      spread = sqrt(mean((y-mean(y))^2))
    )
  }),
  
  families
)

standard_direct <- function(x, family) {
  
  constants <- function_constants[[family]]
  
  (
    direct_function(x, family) -
      constants["centre"]
  ) / constants["spread"]
}


# ============================================================
# 2. DATA GENERATION
#
# U and Z are correlated standard normals.
# X = 0.5 + 5.5 * Phi(U)
#
# rho = correlation between U and Z,
# NOT exactly correlation between X and Z.
# ============================================================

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
  
  f <- standard_direct(x, family)
  
  eps <- rnorm(
    n,
    sd = cfg$noise
  )
  
  if (mechanism == "Additive_Linear") {
    
    hidden <- strength*z
    
    conditional_mean <-
      f + strength*rho*u
    
  } else if (
    mechanism == "Additive_Quadratic"
  ) {
    
    hidden <-
      strength*(z^2-1)/sqrt(2)
    
    conditional_mean <-
      
      f + strength*rho^2 *
      (u^2-1)/sqrt(2)
    
  } else {
    
    hidden <- strength*f*z
    
    conditional_mean <-
      f*(1+strength*rho*u)
  }
  
  y <- f + hidden + eps
  
  # Truth available only in simulation.
  # Distinguish functional shape distortion
  # from changes in overall slope and magnitude.
  
  truth <- c(
    
    distortion =
      1-cor(f, conditional_mean)^2,
    
    signed_distortion =
      1-cor(f, conditional_mean),
    
    slope_ratio =
      cov(f, conditional_mean)/var(f),
    
    conditional_bias_RMS =
      sqrt(mean((conditional_mean-f)^2)),
    
    actual_cor_XZ = cor(x, z),
    
    direct_R2 = cor(x, f)^2,
    
    observed_R2 = cor(x, y)^2
  )
  
  list(
    x = x,
    y = y,
    f = f,
    truth = truth
  )
}


# ============================================================
# 3. BASIC TRANSFORMATIONS
# ============================================================

unit_vector <- function(x) {
  
  x <- x-mean(x)
  
  s <- sqrt(sum(x^2))
  
  if (s < 1e-12) {
    return(rep(0, length(x)))
  }
  
  x/s
}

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

shape_normalise <- function(x) {
  
  s <- sqrt(sum(x^2))
  
  if (s < 1e-12) return(x)
  
  x/s
}


# ============================================================
# 4. FIXED LEGENDRE POLYNOMIAL BENCHMARK
#
# Fixed basis on [-1,1], allowing comparisons
# across independently generated datasets.
# ============================================================

legendre_matrix <- function(x, degree = 5L) {
  
  t <- 2*(x-0.5)/5.5-1
  
  P <- matrix(
    0,
    length(x),
    degree+1L
  )
  
  P[, 1] <- 1
  P[, 2] <- t
  
  if (degree >= 2L) {
    
    for (k in 2:degree) {
      
      P[, k+1L] <-
        
        (
          (2*k-1)*t*P[, k] -
            (k-1)*P[, k-1L]
        )/k
    }
  }
  
  apply(
    P[, -1, drop = FALSE],
    2,
    unit_vector
  )
}


# ============================================================
# 5. RESIDUAL DIAGNOSTICS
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
  
  scale_association <- as.numeric(
    
    crossprod(
      P,
      unit_vector(e^2)
    )
  )
  
  c(
    residual_moments(e),
    scale_association
  )
}


# ============================================================
# 6. EXTRACT ALL REPRESENTATIONS
#
# Includes ordinary statistics, polynomial
# benchmarks and PowerScan fingerprints.
# ============================================================

extract_features <- function(d) {
  
  x <- d$x
  y <- d$y
  f <- d$f
  
  n <- length(x)
  
  powers <- cfg$powers
  
  extended <- seq(
    min(powers)-1,
    max(powers)+1
  )
  
  yc <- unit_vector(y)
  
  Zext <- power_matrix(
    x, extended
  )
  
  Z <- Zext[
    ,
    match(powers, extended),
    drop = FALSE
  ]
  
  
  # ----------------------------------------------------------
  # 6.1 Single-term PowerScan
  # ----------------------------------------------------------
  
  signed <- as.numeric(
    crossprod(Z, yc)
  )
  
  R2 <- signed^2
  
  
  # ----------------------------------------------------------
  # 6.2 Three-term PowerScan
  # ----------------------------------------------------------
  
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
  
  
  # ----------------------------------------------------------
  # 6.3 Residual-statistic PowerScan
  #
  # Residuals from every single-term regression.
  # ----------------------------------------------------------
  
  E <- matrix(
    yc,
    nrow = n,
    ncol = length(powers)
  ) - sweep(
    Z, 2, signed, "*"
  )
  
  residual_sd <- sqrt(
    colMeans(E^2)
  )
  
  E_standard <- sweep(
    
    E,
    
    2,
    
    pmax(residual_sd, 1e-12),
    
    "/"
  )
  
  residual_profile <- c(
    
    colMeans(abs(E_standard)),
    
    colMeans(E_standard^3),
    
    colMeans(E_standard^4)-3
  )
  
  
  # ----------------------------------------------------------
  # 6.4 Conventional correlation benchmarks
  # ----------------------------------------------------------
  
  conventional <- c(
    
    Pearson = cor(x, y),
    
    Spearman = cor(
      x, y,
      method = "spearman"
    ),
    
    Kendall = cor(
      x, y,
      method = "kendall"
    )
  )
  
  
  # ----------------------------------------------------------
  # 6.5 Polynomial benchmarks
  # ----------------------------------------------------------
  
  P <- legendre_matrix(
    x,
    degree = 5L
  )
  
  polynomial_signed <- as.numeric(
    crossprod(P, yc)
  )
  
  polynomial_fit <- lm.fit(
    
    cbind(1, P),
    
    y
  )
  
  polynomial_R2 <-
    
    1-sum(polynomial_fit$residuals^2)/
    sum((y-mean(y))^2)
  
  conventional <- c(
    conventional,
    Polynomial_R2 = polynomial_R2
  )
  
  polynomial_residual <- residual_diagnostics(
    
    polynomial_fit$residuals,
    
    P
  )
  
  
  # ----------------------------------------------------------
  # 6.6 Oracle diagnostic
  #
  # Knows the TRUE reference direct function.
  # A deliberately strong benchmark.
  #
  # Tests additional polynomial explanatory power
  # after fitting that direct function.
  # ----------------------------------------------------------
  
  oracle_base <- lm.fit(
    
    cbind(1, f),
    
    y
  )
  
  oracle_extended <- lm.fit(
    
    cbind(1, f, P),
    
    y
  )
  
  oracle_increment <-
    
    1 -
    
    sum(oracle_extended$residuals^2) /
    
    max(
      sum(oracle_base$residuals^2),
      1e-12
    )
  
  oracle <- c(
    
    partial_R2 = max(
      oracle_increment,
      0
    ),
    
    residual_diagnostics(
      oracle_base$residuals,
      P
    )
  )
  
  
  # ----------------------------------------------------------
  # 6.7 Return statistical fingerprints
  # ----------------------------------------------------------
  
  list(
    
    Pearson = conventional["Pearson"],
    
    Conventional = conventional,
    
    Polynomial5 = polynomial_signed,
    
    Polynomial5_Shape =
      shape_normalise(polynomial_signed),
    
    Residual5 = polynomial_residual,
    
    Oracle = oracle,
    
    PS1_R2 = R2,
    
    PS1_Signed = signed,
    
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
}


# ============================================================
# 7. GENERATE FEATURE BANK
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
      
      function(d) d$features[[method]]
    )
  )
}


# ============================================================
# 8. REFERENCE DISTRIBUTION
#
# Estimate centre and coordinate scales from
# independent reference samples at rho = 0.
#
# No test observations used.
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


# ============================================================
# 9. CALIBRATED ANOMALY P-VALUES
#
# Independent calibration datasets under rho = 0.
# 99 calibration examples give resolution 0.01.
#
# This detects departure from a reference,
# NOT confounding itself.
# ============================================================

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
# 10. RUN ONE EXPERIMENTAL BLOCK
# ============================================================

run_block <- function(specification) {
  
  start <- proc.time()[["elapsed"]]
  
  set.seed(
    cfg$seed+10000L*specification$id
  )
  
  
  # Clean reference:
  # hidden effect exists but rho = 0.
  #
  # This accounts for independent hidden noise,
  # including independent multiplicative effects.
  
  reference <- generate_bank(
    
    specification,
    
    rho = 0,
    
    N = cfg$reference_N
  )
  
  calibration <- generate_bank(
    
    specification,
    
    rho = 0,
    
    N = cfg$calibration_N
  )
  
  methods <- names(
    reference[[1]]$features
  )
  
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
  
  
  # ----------------------------------------------------------
  # Independent testing at three correlation levels
  # ----------------------------------------------------------
  
  output <- lapply(
    
    cfg$correlations,
    
    function(rho) {
      
      test <- generate_bank(
        
        specification,
        
        rho,
        
        N = cfg$test_N
      )
      
      truth <- as.data.frame(
        
        do.call(
          
          rbind,
          
          lapply(
            test,
            function(s) s$truth
          )
        )
      )
      
      truth$family <- specification$family
      
      truth$mechanism <-
        specification$mechanism
      
      truth$strength <-
        specification$strength
      
      truth$rho <- rho
      
      truth$replicate <-
        seq_len(nrow(truth))
      
      scores <- do.call(
        
        rbind,
        
        lapply(
          
          methods,
          
          function(method) {
            
            s <- distortion_score(
              
              get_matrix(test, method),
              
              fitted[[method]]
            )
            
            p <- calibrated_p(
              
              s,
              
              calibration_scores[[method]]
            )
            
            data.frame(
              
              family =
                specification$family,
              
              mechanism =
                specification$mechanism,
              
              strength =
                specification$strength,
              
              rho = rho,
              
              replicate =
                seq_along(s),
              
              method = method,
              
              score = s,
              
              p_value = p,
              
              detected =
                p <= cfg$alpha,
              
              true_distortion =
                truth$distortion,
              
              true_signed_distortion =
                truth$signed_distortion,
              
              true_bias_RMS =
                truth$conditional_bias_RMS
            )
          }
        )
      )
      
      list(
        
        truth = truth,
        
        scores = scores,
        
        mean_features = setNames(
          
          lapply(
            
            methods,
            
            function(method) {
              
              colMeans(
                get_matrix(test, method)
              )
            }
          ),
          
          methods
        )
      )
    }
  )
  
  list(
    
    specification = specification,
    
    output = output,
    
    reference = fitted,
    
    seconds =
      
      proc.time()[["elapsed"]]-start
  )
}


# ============================================================
# 11. PARALLEL EXPERIMENT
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
      
      "standard_direct",
      
      "generate_data",
      
      "unit_vector",
      
      "power_transform",
      
      "power_matrix",
      
      "shape_normalise",
      
      "legendre_matrix",
      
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
  
  if (requireNamespace(
    "RhpcBLASctl",
    quietly = TRUE
  )) {
    
    clusterEvalQ(cl, {
      
      RhpcBLASctl::blas_set_num_threads(1)
      
      NULL
    })
  }
  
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
            D1_start,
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


D1_raw <- run_experiment()


# ============================================================
# 12. COMBINE RESULTS
# ============================================================

D1_truth <- do.call(
  
  rbind,
  
  lapply(
    
    D1_raw,
    
    function(block) {
      
      do.call(
        
        rbind,
        
        lapply(
          block$output,
          function(s) s$truth
        )
      )
    }
  )
)

D1_scores <- do.call(
  
  rbind,
  
  lapply(
    
    D1_raw,
    
    function(block) {
      
      do.call(
        
        rbind,
        
        lapply(
          block$output,
          function(s) s$scores
        )
      )
    }
  )
)

rownames(D1_truth) <- NULL
rownames(D1_scores) <- NULL


# ============================================================
# 13. MAIN DETECTION TABLE
#
# rho = 0: empirical false positive rate.
# rho > 0: reference departure detection rate.
# ============================================================

D1_detection <- aggregate(
  
  detected ~ method + rho,
  
  data = D1_scores,
  
  FUN = function(x) 100*mean(x)
)

D1_detection <- reshape(
  
  D1_detection,
  
  idvar = "method",
  
  timevar = "rho",
  
  direction = "wide"
)

names(D1_detection) <- c(
  
  "method",
  
  "False_positive_pct",
  
  "Rho_04_pct",
  
  "Rho_08_pct"
)

D1_detection$Mean_positive_pct <- (
  
  D1_detection$Rho_04_pct +
    
    D1_detection$Rho_08_pct
  
)/2

D1_detection <- D1_detection[
  
  order(
    -D1_detection$Mean_positive_pct
  ),
  
]

rownames(D1_detection) <- NULL


# ============================================================
# 14. PERFORMANCE BY HIDDEN MECHANISM
# ============================================================

D1_mechanism <- aggregate(
  
  detected ~ method + mechanism,
  
  data = subset(
    D1_scores,
    rho > 0
  ),
  
  FUN = function(x) 100*mean(x)
)

D1_mechanism <- reshape(
  
  D1_mechanism,
  
  idvar = "method",
  
  timevar = "mechanism",
  
  direction = "wide"
)

names(D1_mechanism) <- sub(
  
  "detected.",
  
  "",
  
  names(D1_mechanism),
  
  fixed = TRUE
)


# ============================================================
# 15. PERFORMANCE BY CONFOUNDING STRENGTH
# ============================================================

D1_strength <- aggregate(
  
  detected ~ method + strength,
  
  data = subset(
    D1_scores,
    rho > 0
  ),
  
  FUN = function(x) 100*mean(x)
)

D1_strength <- reshape(
  
  D1_strength,
  
  idvar = "method",
  
  timevar = "strength",
  
  direction = "wide"
)

names(D1_strength) <- c(
  
  "method",
  
  "Strength_05",
  
  "Strength_15"
)


# ============================================================
# 16. PERFORMANCE BY DIRECT FUNCTION
# ============================================================

D1_family <- aggregate(
  
  detected ~ method + family,
  
  data = subset(
    D1_scores,
    rho > 0
  ),
  
  FUN = function(x) 100*mean(x)
)

D1_family <- reshape(
  
  D1_family,
  
  idvar = "method",
  
  timevar = "family",
  
  direction = "wide"
)

names(D1_family) <- sub(
  
  "detected.",
  
  "",
  
  names(D1_family),
  
  fixed = TRUE
)


# ============================================================
# 17. TRUE FUNCTIONAL DISTORTION
#
# Available only in simulation.
#
# distortion = 1 - cor(f, E[Y|X])^2
#
# This ignores affine changes in the function.
# signed_distortion additionally retains reversal.
# ============================================================

D1_truth_table <- aggregate(
  
  cbind(
    
    distortion,
    
    signed_distortion,
    
    slope_ratio,
    
    conditional_bias_RMS,
    
    actual_cor_XZ
    
  ) ~ mechanism + strength + rho,
  
  data = D1_truth,
  
  FUN = mean
)


# ============================================================
# 18. ASSOCIATION WITH TRUE DISTORTION
#
# Does a larger statistical anomaly score imply
# a more distorted underlying relationship?
#
# Calculate within each experimental setting
# to avoid pooling incompatible score scales.
# ============================================================

D1_distortion_links <- do.call(
  
  rbind,
  
  lapply(
    
    split(
      
      D1_scores,
      
      interaction(
        
        D1_scores$method,
        
        D1_scores$family,
        
        D1_scores$mechanism,
        
        D1_scores$strength,
        
        drop = TRUE
      )
    ),
    
    function(d) {
      
      data.frame(
        
        method = d$method[1],
        
        family = d$family[1],
        
        mechanism = d$mechanism[1],
        
        strength = d$strength[1],
        
        Shape_correlation = cor(
          
          d$score,
          
          d$true_distortion,
          
          method = "spearman"
        ),
        
        Signed_shape_correlation = cor(
          
          d$score,
          
          d$true_signed_distortion,
          
          method = "spearman"
        ),
        
        Bias_correlation = cor(
          
          d$score,
          
          d$true_bias_RMS,
          
          method = "spearman"
        )
      )
    }
  )
)

D1_distortion_summary <- aggregate(
  
  cbind(
    
    Shape_correlation,
    
    Signed_shape_correlation,
    
    Bias_correlation
    
  ) ~ method,
  
  data = D1_distortion_links,
  
  FUN = mean,
  
  na.rm = TRUE
)

D1_distortion_summary <-
  
  D1_distortion_summary[
    
    order(
      -D1_distortion_summary$Shape_correlation
    ),
    
  ]


# ============================================================
# 19. DIRECT PAIRED COMPARISONS
#
# All methods evaluate the SAME test datasets.
#
# Polynomial5 and Residual5 are conventional
# competitors. Oracle has extra information.
# ============================================================

PS_methods <- unique(
  
  D1_scores$method[
    grepl("^PS", D1_scores$method)
  ]
)

references <- c(
  
  "Polynomial5",
  
  "Polynomial5_Shape",
  
  "Residual5",
  
  "Oracle"
)

positive <- subset(
  D1_scores,
  rho > 0
)

id_columns <- c(
  
  "family",
  
  "mechanism",
  
  "strength",
  
  "rho",
  
  "replicate"
)

D1_paired <- do.call(
  
  rbind,
  
  lapply(
    
    PS_methods,
    
    function(method) {
      
      do.call(
        
        rbind,
        
        lapply(
          
          references,
          
          function(reference) {
            
            A <- positive[
              
              positive$method == method,
              
              c(id_columns, "detected")
            ]
            
            B <- positive[
              
              positive$method == reference,
              
              c(id_columns, "detected")
            ]
            
            M <- merge(
              
              A,
              
              B,
              
              by = id_columns,
              
              suffixes = c("_PS", "_Ref")
            )
            
            wins <- sum(
              
              M$detected_PS &
                
                !M$detected_Ref
            )
            
            losses <- sum(
              
              !M$detected_PS &
                
                M$detected_Ref
            )
            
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
              
              method = method,
              
              reference = reference,
              
              gain_pp = 100*(
                
                mean(M$detected_PS) -
                  
                  mean(M$detected_Ref)
              ),
              
              wins = wins,
              
              losses = losses,
              
              p_value = p
            )
          }
        )
      )
    }
  )
)

D1_paired$p_adjusted <- p.adjust(
  
  D1_paired$p_value,
  
  method = "holm"
)


# ============================================================
# 20. SAVE RESULTS
# ============================================================

saveRDS(
  
  list(
    
    configuration = cfg,
    
    design = design,
    
    raw = D1_raw,
    
    truth = D1_truth,
    
    scores = D1_scores,
    
    detection = D1_detection,
    
    mechanism = D1_mechanism,
    
    strength = D1_strength,
    
    family = D1_family,
    
    truth_summary = D1_truth_table,
    
    distortion_summary =
      D1_distortion_summary,
    
    paired = D1_paired,
    
    elapsed = Sys.time()-D1_start
  ),
  
  "PowerScan_D1_results.rds",
  
  compress = FALSE
)


# ============================================================
# 21. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("D1 MAIN DETECTION RESULTS (%)\n")
cat("========================================\n\n")

print(
  D1_detection,
  row.names = FALSE,
  digits = 5
)

cat("\nPERFORMANCE BY HIDDEN MECHANISM\n\n")

print(
  D1_mechanism,
  row.names = FALSE,
  digits = 5
)

cat("\nPERFORMANCE BY HIDDEN STRENGTH\n\n")

print(
  D1_strength,
  row.names = FALSE,
  digits = 5
)

cat("\nPERFORMANCE BY DIRECT FUNCTION\n\n")

print(
  D1_family,
  row.names = FALSE,
  digits = 5
)

cat("\nTRUE FUNCTIONAL DISTORTION\n\n")

print(
  D1_truth_table,
  row.names = FALSE,
  digits = 5
)

cat("\nCORRELATION WITH TRUE DISTORTION\n\n")

print(
  D1_distortion_summary,
  row.names = FALSE,
  digits = 5
)

cat("\nPAIRED COMPARISONS\n\n")

print(
  D1_paired,
  row.names = FALSE,
  digits = 5
)

cat("\n========================================\n")
cat("POWERSCAN D1 COMPLETED\n")
cat("========================================\n")

print(Sys.time()-D1_start)


print(D1_detection, row.names = FALSE)

print(D1_mechanism, row.names = FALSE)

print(D1_strength, row.names = FALSE)

print(D1_distortion_summary, row.names = FALSE)

print(D1_paired, row.names = FALSE)

print(Sys.time()-D1_start)