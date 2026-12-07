# ============================================================
# POWERSCAN C1
# FUNCTIONAL DEPENDENCE AND CORRELATION SURFACES
#
# No classification
# No training library
# Permutation-calibrated dependence detection
# Matched marginal distributions and correlations
# Descriptive fingerprint geometry
# ============================================================

Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(parallel)

C1_start <- Sys.time()


# ============================================================
# 1. CONFIGURATION
# ============================================================

cfg <- list(
  n = 250L,
  repetitions = 60L,
  null_repetitions = 160L,
  permutations = 99L,
  alpha = 0.05,
  contamination = 0.25,
  workers = 4L,
  seed = 2050L,
  powers = seq(-10, 10, 1)
)

scenarios <- c(
  "Independent",
  "Linear",
  "Cubic",
  "Inverse",
  "Gaussian45",
  "Copy45",
  "Opposing45",
  "Tent0",
  "DoubleTent0",
  "Variance0",
  "Checkerboard0"
)

repetitions <- rep(
  cfg$repetitions,
  length(scenarios)
)

repetitions[1] <- cfg$null_repetitions

names(repetitions) <- scenarios

cat("Total datasets:", sum(repetitions), "\n")
cat("Parallel workers:", cfg$workers, "\n")


# ============================================================
# 2. DATA GENERATION
#
# All predictors are strictly positive.
#
# Matched-correlation scenarios:
# population uniform marginals, Pearson = 0.45
#
# Zero-correlation scenarios:
# population uniform marginals, Pearson = 0
#
# 25% of dependent observations are replaced
# by independent responses.
# ============================================================

generate_data <- function(scenario) {
  
  n <- cfg$n
  
  u <- runif(n)
  v <- runif(n)
  
  x <- 0.5 + 5.5*u
  
  y <- switch(
    
    scenario,
    
    Independent = v,
    
    Linear = u,
    
    Cubic = (
      x^3 - 0.5^3
    ) / (
      6^3 - 0.5^3
    ),
    
    Inverse = (
      1/x - 1/6
    ) / (
      1/0.5 - 1/6
    ),
    
    Gaussian45 = {
      
      # Uniform Pearson correlation = 0.6
      # before independent contamination.
      
      rho <- 2*sin(pi*0.6/6)
      
      pnorm(
        rho*qnorm(u) +
          sqrt(1-rho^2)*rnorm(n)
      )
    },
    
    Copy45 = {
      
      # 60% perfectly dependent
      # 40% independent
      
      ifelse(
        runif(n) < 0.6,
        u,
        v
      )
    },
    
    Opposing45 = {
      
      # 80% positive
      # 20% negative
      # Population correlation = 0.6
      
      ifelse(
        runif(n) < 0.8,
        u,
        1-u
      )
    },
    
    Tent0 = {
      
      1-abs(2*u-1)
    },
    
    DoubleTent0 = {
      
      1-abs(
        2*((2*u) %% 1)-1
      )
    },
    
    Variance0 = {
      
      # E(Y | X) is constant.
      # Var(Y | X) depends on X.
      
      0.5 +
        sample(
          c(-1, 1),
          n,
          replace = TRUE
        )*u/2
    },
    
    Checkerboard0 = {
      
      # Central X values imply central Y values.
      # Extreme X values imply extreme Y values.
      #
      # Conditional means are constant
      # in both directions.
      
      central <- abs(u-0.5) <= 0.25
      
      central_y <- 0.25+0.5*v
      
      outer_y <- ifelse(
        runif(n) < 0.5,
        v/4,
        0.75+v/4
      )
      
      ifelse(
        central,
        central_y,
        outer_y
      )
    },
    
    stop("Unknown scenario")
  )
  
  if (scenario != "Independent") {
    
    replace <- runif(n) < cfg$contamination
    
    y[replace] <- runif(sum(replace))
  }
  
  list(
    x = x,
    y = 0.5+5.5*y
  )
}


# ============================================================
# 3. STANDARDISATION AND POWER TRANSFORMATION
# ============================================================

unit_vector <- function(x) {
  
  z <- x-mean(x)
  
  s <- sqrt(sum(z^2))
  
  stopifnot(s > 1e-12)
  
  z/s
}


power_transform <- function(x, p) {
  
  if (abs(p) < 1e-12) {
    return(log(x))
  }
  
  expm1(p*log(x))/p
}


power_bank <- function(x, powers) {
  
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
# 4. THREE-TERM ORTHONORMAL BASES
#
# Each central power uses:
# p-1, p, p+1
#
# QR preserves the local regression span.
# ============================================================

triple_bank <- function(Z, extended, powers) {
  
  bases <- lapply(
    
    powers,
    
    function(p) {
      
      index <- match(
        c(p, p-1, p+1),
        extended
      )
      
      Q <- qr(
        Z[, index, drop = FALSE],
        tol = 1e-10
      )
      
      stopifnot(Q$rank == 3L)
      
      qr.Q(Q)
    }
  )
  
  do.call(cbind, bases)
}


# ============================================================
# 5. DISTANCE CORRELATION
#
# Biased sample distance correlation.
# Permutation calibration controls its null bias.
# ============================================================

centered_distance <- function(x) {
  
  D <- abs(outer(x, x, "-"))
  
  r <- rowMeans(D)
  
  sweep(
    sweep(D, 1, r, "-"),
    2, r, "-"
  ) + mean(r)
}


# ============================================================
# 6. PRECOMPUTE DATASET REPRESENTATIONS
#
# Only once per dataset, not once per permutation.
# ============================================================

prepare_data <- function(x, y) {
  
  powers <- cfg$powers
  
  extended <- seq(
    min(powers)-1,
    max(powers)+1,
    1
  )
  
  index <- match(
    powers,
    extended
  )
  
  AX <- power_bank(x, extended)
  AY <- power_bank(y, extended)
  
  A <- AX[, index, drop = FALSE]
  B <- AY[, index, drop = FALSE]
  
  QX <- triple_bank(
    AX,
    extended,
    powers
  )
  
  QY <- triple_bank(
    AY,
    extended,
    powers
  )
  
  DX <- centered_distance(x)
  DY <- centered_distance(y)
  
  distance_denominator <- sqrt(
    sum(DX^2)*sum(DY^2)
  )
  
  stopifnot(distance_denominator > 0)
  
  list(
    
    A = A,
    
    B = B,
    
    QX = QX,
    
    QY = QY,
    
    rank_x = unit_vector(rank(x)),
    
    rank_y = unit_vector(rank(y)),
    
    DX = DX,
    
    DY = DY,
    
    distance_denominator =
      distance_denominator,
    
    # Conventional polynomial benchmark.
    # Five orthogonal polynomial terms
    # on BOTH variables.
    
    PX = poly(x, degree = 5),
    
    PY = poly(y, degree = 5)
  )
}


# ============================================================
# 7. CALCULATE ALL DEPENDENCE STATISTICS
#
# idx specifies a permutation of Y.
#
# PowerScan statistics:
# PS1_XY   = max one-term forward R2
# PS1_YX   = max one-term reverse R2
# PS1_Both = max of both directions
# PS3_Both = max three-term R2 in either direction
# PS2D     = max squared correlation surface
#
# Conventional polynomial benchmark:
# Mean squared canonical correlation between
# degree-5 polynomial spaces.
# ============================================================

calculate_statistics <- function(
    d,
    idx,
    details = FALSE
) {
  
  powers <- cfg$powers
  
  q <- length(powers)
  
  i1 <- match(1, powers)
  
  inverse_idx <- order(idx)
  
  
  # ----------------------------------------------------------
  # 7.1 Two-dimensional power correlation surface
  # ----------------------------------------------------------
  
  R <- crossprod(
    
    d$A,
    
    d$B[idx, , drop = FALSE]
  )
  
  S <- R^2
  
  
  # ----------------------------------------------------------
  # 7.2 Single-term profiles
  # ----------------------------------------------------------
  
  line_xy <- S[, i1]
  
  line_yx <- S[i1, ]
  
  
  # ----------------------------------------------------------
  # 7.3 Three-term profiles
  # ----------------------------------------------------------
  
  coefficients_xy <- crossprod(
    
    d$QX,
    
    d$B[idx, i1]
  )
  
  triple_xy <- colSums(
    
    matrix(
      coefficients_xy,
      nrow = 3,
      ncol = q
    )^2
  )
  
  coefficients_yx <- crossprod(
    
    d$QY,
    
    d$A[inverse_idx, i1]
  )
  
  triple_yx <- colSums(
    
    matrix(
      coefficients_yx,
      nrow = 3,
      ncol = q
    )^2
  )
  
  
  # ----------------------------------------------------------
  # 7.4 Conventional dependence measures
  # ----------------------------------------------------------
  
  pearson <- R[i1, i1]
  
  spearman <- sum(
    
    d$rank_x*d$rank_y[idx]
  )
  
  distance_squared <- sum(
    
    d$DX*d$DY[idx, idx]
    
  ) / d$distance_denominator
  
  distance_correlation <- sqrt(
    
    max(0, distance_squared)
  )
  
  
  # ----------------------------------------------------------
  # 7.5 Polynomial dependence benchmark
  # ----------------------------------------------------------
  
  polynomial_R <- crossprod(
    
    d$PX,
    
    d$PY[idx, , drop = FALSE]
  )
  
  polynomial_score <- sum(
    
    polynomial_R^2
    
  )/5
  
  
  # ----------------------------------------------------------
  # 7.6 Statistics used for permutation testing
  # ----------------------------------------------------------
  
  statistics <- c(
    
    Pearson = abs(pearson),
    
    Spearman = abs(spearman),
    
    DistanceCor = distance_correlation,
    
    Polynomial5 = polynomial_score,
    
    PS1_XY = max(line_xy),
    
    PS1_YX = max(line_yx),
    
    PS1_Both = max(
      line_xy,
      line_yx
    ),
    
    PS3_Both = max(
      triple_xy,
      triple_yx
    ),
    
    PS2D = max(S)
  )
  
  if (!details) {
    
    return(statistics)
  }
  
  
  # Preserve direction separately from R2.
  
  conventional <- c(
    
    Pearson = pearson,
    
    Spearman = spearman,
    
    DistanceCor = distance_correlation,
    
    Polynomial5 = polynomial_score
  )
  
  
  list(
    
    statistics = statistics,
    
    conventional = conventional,
    
    signed_surface = R,
    
    surface = S,
    
    line_xy = line_xy,
    
    line_yx = line_yx,
    
    triple_xy = triple_xy,
    
    triple_yx = triple_yx,
    
    polynomial_surface = polynomial_R^2
  )
}


# ============================================================
# 8. SURFACE GEOMETRY
#
# Descriptive measurements only.
# No classification.
# ============================================================

surface_geometry <- function(result) {
  
  S <- result$surface
  
  powers <- cfg$powers
  
  peak <- arrayInd(
    which.max(S),
    dim(S)
  )
  
  maximum <- max(S)
  
  c(
    
    max_R2 = maximum,
    
    mean_R2 = mean(S),
    
    sd_R2 = sd(as.vector(S)),
    
    peak_p = powers[peak[1]],
    
    peak_q = powers[peak[2]],
    
    peak_area_90 = mean(
      S >= 0.9*maximum
    ),
    
    area_above_01 = mean(
      S >= 0.1
    ),
    
    area_above_05 = mean(
      S >= 0.5
    ),
    
    roughness = mean(c(
      
      abs(apply(S, 1, diff)),
      
      abs(apply(S, 2, diff))
    )),
    
    forward_max = max(
      result$line_xy
    ),
    
    reverse_max = max(
      result$line_yx
    ),
    
    directional_difference = mean(abs(
      
      result$line_xy -
        result$line_yx
    )),
    
    triple_gain =
      
      max(
        result$triple_xy,
        result$triple_yx
      ) -
      
      max(
        result$line_xy,
        result$line_yx
      ),
    
    surface_gain =
      
      maximum -
      
      max(
        result$line_xy,
        result$line_yx
      )
  )
}


# ============================================================
# 9. ONE COMPLETE SIMULATION
#
# Identical permutations for every method.
#
# Each method has its own permutation null,
# accounting for different model complexity.
# ============================================================

run_one <- function(job) {
  
  start <- proc.time()[["elapsed"]]
  
  set.seed(
    
    cfg$seed +
      
      100000L*job$scenario_id +
      
      job$replicate
  )
  
  raw <- generate_data(job$scenario)
  
  prepared <- prepare_data(
    raw$x,
    raw$y
  )
  
  observed <- calculate_statistics(
    
    prepared,
    
    seq_len(cfg$n),
    
    details = TRUE
  )
  
  
  # Numerical verification:
  # squared Pearson correlation must agree
  # with the ordinary linear regression R2.
  
  reference <- summary(
    
    lm(raw$y ~ raw$x)
    
  )$r.squared
  
  i1 <- match(1, cfg$powers)
  
  stopifnot(
    
    abs(
      observed$surface[i1, i1] -
        reference
    ) < 1e-9
  )
  
  
  # Three-term regression must contain
  # the corresponding single-term regression.
  
  stopifnot(
    
    min(
      observed$triple_xy -
        observed$line_xy
    ) > -1e-8,
    
    min(
      observed$triple_yx -
        observed$line_yx
    ) > -1e-8
  )
  
  
  null_statistics <- vapply(
    
    seq_len(cfg$permutations),
    
    function(j) {
      
      calculate_statistics(
        
        prepared,
        
        sample.int(cfg$n)
      )
    },
    
    FUN.VALUE = observed$statistics
  )
  
  
  # Monte Carlo permutation p-value:
  #
  # p = (1 + number >= observed) / (B + 1)
  
  exceedances <- rowSums(
    
    sweep(
      
      null_statistics,
      
      1,
      
      observed$statistics,
      
      "-"
    ) >= -1e-12
  )
  
  p_values <- (
    
    1+exceedances
    
  ) / (
    
    cfg$permutations+1
  )
  
  
  null_95 <- apply(
    
    null_statistics,
    
    1,
    
    quantile,
    
    probs = 0.95,
    
    names = FALSE
  )
  
  
  list(
    
    scenario = job$scenario,
    
    replicate = job$replicate,
    
    statistics = observed$statistics,
    
    p_values = p_values,
    
    null_95 = null_95,
    
    conventional = observed$conventional,
    
    geometry = surface_geometry(observed),
    
    surface = observed$surface,
    
    signed_surface =
      observed$signed_surface,
    
    polynomial_surface =
      observed$polynomial_surface,
    
    line_xy = observed$line_xy,
    
    line_yx = observed$line_yx,
    
    triple_xy = observed$triple_xy,
    
    triple_yx = observed$triple_yx,
    
    seconds =
      proc.time()[["elapsed"]]-start
  )
}


# ============================================================
# 10. PARALLEL EXPERIMENT
# ============================================================

run_experiment <- function() {
  
  cl <- NULL
  
  if (cfg$workers > 1L) {
    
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
        
        "generate_data",
        
        "unit_vector",
        
        "power_transform",
        
        "power_bank",
        
        "triple_bank",
        
        "centered_distance",
        
        "prepare_data",
        
        "calculate_statistics",
        
        "surface_geometry",
        
        "run_one"
      ),
      
      envir = .GlobalEnv
    )
  }
  
  results <- vector(
    "list",
    length(scenarios)
  )
  
  names(results) <- scenarios
  
  for (i in seq_along(scenarios)) {
    
    scenario <- scenarios[i]
    
    start <- proc.time()[["elapsed"]]
    
    jobs <- lapply(
      
      seq_len(repetitions[i]),
      
      function(j) {
        
        list(
          
          scenario = scenario,
          
          scenario_id = i,
          
          replicate = j
        )
      }
    )
    
    results[[scenario]] <- if (
      
      is.null(cl)
      
    ) {
      
      lapply(jobs, run_one)
      
    } else {
      
      parLapplyLB(
        
        cl,
        
        jobs,
        
        run_one,
        
        chunk.size = 1L
      )
    }
    
    cat(
      
      "Completed:", scenario,
      
      "| Replications:", length(jobs),
      
      "| Seconds:", round(
        
        proc.time()[["elapsed"]]-start,
        
        2
      ),
      
      "\n"
    )
  }
  
  results
}


C1_raw <- run_experiment()


# ============================================================
# 11. DEPENDENCE DETECTION RESULTS
#
# Under independence:
# rejection rate = empirical Type I error.
#
# Under dependence:
# rejection rate = empirical power.
# ============================================================

C1_detection <- do.call(
  
  rbind,
  
  lapply(
    
    C1_raw,
    
    function(results) {
      
      P <- do.call(
        
        rbind,
        
        lapply(
          results,
          function(s) s$p_values
        )
      )
      
      100*colMeans(
        P <= cfg$alpha
      )
    }
  )
)

C1_detection <- data.frame(
  
  scenario = rownames(C1_detection),
  
  C1_detection,
  
  row.names = NULL,
  
  check.names = FALSE
)


# ============================================================
# 12. DETECTION UNCERTAINTY
#
# Wilson 95% confidence intervals for the
# simulated rejection proportions.
#
# These quantify Monte Carlo uncertainty.
# ============================================================

wilson_interval <- function(k, n) {
  
  z <- qnorm(0.975)
  
  p <- k/n
  
  denominator <- 1+z^2/n
  
  centre <- (
    p+z^2/(2*n)
  )/denominator
  
  half_width <- z*sqrt(
    
    p*(1-p)/n +
      
      z^2/(4*n^2)
    
  )/denominator
  
  100*c(
    
    lower = centre-half_width,
    
    upper = centre+half_width
  )
}


C1_detection_CI <- do.call(
  
  rbind,
  
  lapply(
    
    names(C1_raw),
    
    function(scenario) {
      
      P <- do.call(
        
        rbind,
        
        lapply(
          
          C1_raw[[scenario]],
          
          function(s) s$p_values
        )
      )
      
      do.call(
        
        rbind,
        
        lapply(
          
          colnames(P),
          
          function(method) {
            
            k <- sum(
              P[, method] <= cfg$alpha
            )
            
            interval <- wilson_interval(
              k,
              nrow(P)
            )
            
            data.frame(
              
              scenario = scenario,
              
              method = method,
              
              rejection_pct =
                100*k/nrow(P),
              
              lower_95 = interval[1],
              
              upper_95 = interval[2]
            )
          }
        )
      )
    }
  )
)

rownames(C1_detection_CI) <- NULL


# ============================================================
# 13. CONVENTIONAL STATISTICS
#
# Verify the matched-correlation scenarios.
# ============================================================

C1_conventional_table <- do.call(
  
  rbind,
  
  lapply(
    
    names(C1_raw),
    
    function(scenario) {
      
      M <- do.call(
        
        rbind,
        
        lapply(
          
          C1_raw[[scenario]],
          
          function(s) s$conventional
        )
      )
      
      data.frame(
        
        scenario = scenario,
        
        Pearson = mean(M[, "Pearson"]),
        
        Pearson_sd = sd(M[, "Pearson"]),
        
        Spearman = mean(M[, "Spearman"]),
        
        DistanceCor = mean(
          M[, "DistanceCor"]
        ),
        
        Polynomial5 = mean(
          M[, "Polynomial5"]
        )
      )
    }
  )
)

rownames(C1_conventional_table) <- NULL


# ============================================================
# 14. MEAN STATISTICS AND PERMUTATION REFERENCES
# ============================================================

C1_mean_statistics <- do.call(
  
  rbind,
  
  lapply(
    
    C1_raw,
    
    function(results) {
      
      colMeans(
        
        do.call(
          
          rbind,
          
          lapply(
            results,
            function(s) s$statistics
          )
        )
      )
    }
  )
)


C1_null_thresholds <- do.call(
  
  rbind,
  
  lapply(
    
    C1_raw,
    
    function(results) {
      
      colMeans(
        
        do.call(
          
          rbind,
          
          lapply(
            results,
            function(s) s$null_95
          )
        )
      )
    }
  )
)


# ============================================================
# 15. AVERAGE SURFACE GEOMETRY
# ============================================================

C1_geometry <- do.call(
  
  rbind,
  
  lapply(
    
    C1_raw,
    
    function(results) {
      
      colMeans(
        
        do.call(
          
          rbind,
          
          lapply(
            results,
            function(s) s$geometry
          )
        )
      )
    }
  )
)

C1_geometry <- data.frame(
  
  scenario = rownames(C1_geometry),
  
  C1_geometry,
  
  row.names = NULL
)


# ============================================================
# 16. MEAN PROFILES AND SURFACES
#
# Retain original R2 magnitude.
# No normalisation for the primary analysis.
# ============================================================

mean_field <- function(results, field) {
  
  Reduce(
    
    "+",
    
    lapply(
      
      results,
      
      function(s) s[[field]]
    )
    
  )/length(results)
}


C1_profiles <- lapply(
  
  C1_raw,
  
  function(results) {
    
    list(
      
      Surface = mean_field(
        results, "surface"
      ),
      
      Signed = mean_field(
        results, "signed_surface"
      ),
      
      Forward = mean_field(
        results, "line_xy"
      ),
      
      Reverse = mean_field(
        results, "line_yx"
      ),
      
      Triple_Forward = mean_field(
        results, "triple_xy"
      ),
      
      Triple_Reverse = mean_field(
        results, "triple_yx"
      ),
      
      Surface_SD = apply(
        
        simplify2array(
          
          lapply(
            
            results,
            
            function(s) s$surface
          )
        ),
        
        c(1, 2),
        
        sd
      )
    )
  }
)


for (scenario in names(C1_profiles)) {
  
  labels <- as.character(cfg$powers)
  
  dimnames(
    
    C1_profiles[[scenario]]$Surface
    
  ) <- list(
    labels,
    labels
  )
  
  dimnames(
    
    C1_profiles[[scenario]]$Signed
    
  ) <- list(
    labels,
    labels
  )
  
  dimnames(
    
    C1_profiles[[scenario]]$Surface_SD
    
  ) <- list(
    labels,
    labels
  )
}


# ============================================================
# 17. STRUCTURAL SEPARABILITY WITHOUT CLASSIFICATION
#
# Compare distances:
#
#   Between different dependence scenarios
#   Within repeated samples of the same scenario
#
# Ratio = between-distance / within-distance
#
# Approximately 1:
# separation comparable to sampling variation.
#
# Larger ratio:
# more reproducible structural differences.
#
# This is descriptive, NOT classification
# accuracy or a formal hypothesis test.
# ============================================================

get_representation <- function(s, method) {
  
  switch(
    
    method,
    
    Pearson = s$conventional["Pearson"],
    
    Spearman = s$conventional["Spearman"],
    
    DistanceCor = s$conventional[
      "DistanceCor"
    ],
    
    Conventional = s$conventional[
      c(
        "Pearson",
        "Spearman",
        "DistanceCor"
      )
    ],
    
    ConventionalPlusPoly = s$conventional,
    
    PolynomialSurface = as.vector(
      s$polynomial_surface
    ),
    
    PS1 = c(
      s$line_xy,
      s$line_yx
    ),
    
    PS3 = c(
      s$triple_xy,
      s$triple_yx
    ),
    
    PS2D = as.vector(
      s$surface
    ),
    
    PS2D_Signed = as.vector(
      s$signed_surface
    ),
    
    PS2D_Shape = {
      
      P <- as.vector(s$surface)
      
      if (max(P) > 1e-12) {
        
        P/max(P)
        
      } else {
        
        P
      }
    },
    
    stop("Unknown representation")
  )
}


rms_row_distance <- function(A, B) {
  
  sqrt(
    rowMeans((A-B)^2)
  )
}


compare_geometry <- function(
    scenario_A,
    scenario_B,
    method
) {
  
  A <- do.call(
    
    rbind,
    
    lapply(
      
      C1_raw[[scenario_A]],
      
      get_representation,
      
      method = method
    )
  )
  
  B <- do.call(
    
    rbind,
    
    lapply(
      
      C1_raw[[scenario_B]],
      
      get_representation,
      
      method = method
    )
  )
  
  # Use disjoint pairs within each scenario.
  
  m <- floor(
    min(nrow(A), nrow(B))/2
  )
  
  i <- seq_len(m)
  
  j <- m+i
  
  A1 <- A[i, , drop = FALSE]
  A2 <- A[j, , drop = FALSE]
  
  B1 <- B[i, , drop = FALSE]
  B2 <- B[j, , drop = FALSE]
  
  within <- mean(c(
    
    rms_row_distance(A1, A2),
    
    rms_row_distance(B1, B2)
  ))
  
  between <- mean(c(
    
    rms_row_distance(A1, B2),
    
    rms_row_distance(A2, B1)
  ))
  
  data.frame(
    
    contrast = paste(
      scenario_A,
      scenario_B,
      sep = " vs "
    ),
    
    representation = method,
    
    within_distance = within,
    
    between_distance = between,
    
    separation_ratio = if (
      
      within > 1e-12
      
    ) {
      
      between/within
      
    } else {
      
      NA_real_
    }
  )
}


# ============================================================
# 18. PRESPECIFIED STRUCTURAL CONTRASTS
#
# Do not choose comparisons based on the results.
# ============================================================

contrasts <- list(
  
  c("Gaussian45", "Copy45"),
  
  c("Gaussian45", "Opposing45"),
  
  c("Copy45", "Opposing45"),
  
  c("Tent0", "DoubleTent0"),
  
  c("Tent0", "Variance0"),
  
  c("Variance0", "Checkerboard0"),
  
  c("Independent", "Checkerboard0"),
  
  c("Independent", "Variance0")
)

representations <- c(
  
  "Pearson",
  
  "Spearman",
  
  "DistanceCor",
  
  "Conventional",
  
  "ConventionalPlusPoly",
  
  "PolynomialSurface",
  
  "PS1",
  
  "PS3",
  
  "PS2D",
  
  "PS2D_Signed",
  
  "PS2D_Shape"
)


C1_contrasts <- do.call(
  
  rbind,
  
  lapply(
    
    contrasts,
    
    function(pair) {
      
      methods <- representations
      
      # Do not normalise independent noise
      # to maximum height 1.
      
      if ("Independent" %in% pair) {
        
        methods <- setdiff(
          
          methods,
          
          "PS2D_Shape"
        )
      }
      
      do.call(
        
        rbind,
        
        lapply(
          
          methods,
          
          function(method) {
            
            compare_geometry(
              
              pair[1],
              
              pair[2],
              
              method
            )
          }
        )
      )
    }
  )
)

rownames(C1_contrasts) <- NULL


# ============================================================
# 19. COMPACT SEPARATION TABLE
#
# Greater values indicate greater separation
# relative to sampling variability.
# ============================================================

C1_separation_table <- reshape(
  
  C1_contrasts[, c(
    
    "contrast",
    
    "representation",
    
    "separation_ratio"
  )],
  
  idvar = "contrast",
  
  timevar = "representation",
  
  direction = "wide"
)

names(C1_separation_table) <- sub(
  
  "separation_ratio.",
  
  "",
  
  names(C1_separation_table),
  
  fixed = TRUE
)


# ============================================================
# 20. WHAT DOES THE SURFACE ADD BEYOND TWO LINES?
#
# Maximum R2 from full surface compared with
# maximum of the forward and reverse profiles.
# ============================================================

C1_surface_advantage <- do.call(
  
  rbind,
  
  lapply(
    
    names(C1_raw),
    
    function(scenario) {
      
      M <- do.call(
        
        rbind,
        
        lapply(
          
          C1_raw[[scenario]],
          
          function(s) s$statistics
        )
      )
      
      gain <- M[, "PS2D"] -
        
        M[, "PS1_Both"]
      
      data.frame(
        
        scenario = scenario,
        
        mean_single = mean(
          M[, "PS1_Both"]
        ),
        
        mean_triple = mean(
          M[, "PS3_Both"]
        ),
        
        mean_surface = mean(
          M[, "PS2D"]
        ),
        
        mean_surface_gain =
          mean(gain),
        
        gain_above_005_pct =
          100*mean(gain > 0.05),
        
        gain_above_010_pct =
          100*mean(gain > 0.10)
      )
    }
  )
)

rownames(C1_surface_advantage) <- NULL


# ============================================================
# 21. OPTIONAL PROFILE INSPECTION FUNCTIONS
#
# Inspect numerical matrices or draw plots
# manually after the experiment.
# ============================================================

C1_show_surface <- function(scenario) {
  
  print(
    
    round(
      
      C1_profiles[[scenario]]$Surface,
      
      3
    )
  )
}


C1_show_lines <- function(scenario) {
  
  p <- C1_profiles[[scenario]]
  
  print(
    
    data.frame(
      
      power = cfg$powers,
      
      Forward = round(
        p$Forward, 4
      ),
      
      Reverse = round(
        p$Reverse, 4
      ),
      
      Triple_Forward = round(
        p$Triple_Forward, 4
      ),
      
      Triple_Reverse = round(
        p$Triple_Reverse, 4
      )
    ),
    
    row.names = FALSE
  )
}


C1_compare_surfaces <- function(A, B) {
  
  print(
    
    round(
      
      C1_profiles[[A]]$Surface -
        
        C1_profiles[[B]]$Surface,
      
      3
    )
  )
}


# ============================================================
# 22. SAVE EVERYTHING
# ============================================================

C1_elapsed <- Sys.time()-C1_start

saveRDS(
  
  list(
    
    configuration = cfg,
    
    raw_results = C1_raw,
    
    detection = C1_detection,
    
    detection_CI = C1_detection_CI,
    
    conventional = C1_conventional_table,
    
    mean_statistics = C1_mean_statistics,
    
    null_thresholds = C1_null_thresholds,
    
    geometry = C1_geometry,
    
    profiles = C1_profiles,
    
    contrasts = C1_contrasts,
    
    separation = C1_separation_table,
    
    surface_advantage =
      C1_surface_advantage,
    
    elapsed = C1_elapsed
  ),
  
  "PowerScan_C1_results.rds",
  
  compress = FALSE
)


# ============================================================
# 23. PRINT RESULTS
# ============================================================

cat("\n========================================\n")
cat("C1 DEPENDENCE DETECTION POWER (%)\n")
cat("========================================\n\n")

print(
  
  C1_detection,
  
  row.names = FALSE,
  
  digits = 4
)


cat("\nCONVENTIONAL DEPENDENCE STATISTICS\n\n")

print(
  
  C1_conventional_table,
  
  row.names = FALSE,
  
  digits = 4
)


cat("\nMEAN POWERSCAN STATISTICS\n\n")

print(
  round(C1_mean_statistics, 4)
)


cat("\nAVERAGE PERMUTATION NULL THRESHOLDS\n\n")

print(
  round(C1_null_thresholds, 4)
)


cat("\nSURFACE GEOMETRY\n\n")

print(
  
  C1_geometry,
  
  row.names = FALSE,
  
  digits = 4
)


cat("\nSTRUCTURAL SEPARATION RATIOS\n\n")

print(
  
  C1_separation_table,
  
  row.names = FALSE,
  
  digits = 4
)


cat("\nADDITIONAL INFORMATION FROM FULL SURFACE\n\n")

print(
  
  C1_surface_advantage,
  
  row.names = FALSE,
  
  digits = 4
)


cat("\nINDEPENDENCE TYPE I ERROR INTERVALS\n\n")

print(
  
  subset(
    
    C1_detection_CI,
    
    scenario == "Independent"
  ),
  
  row.names = FALSE,
  
  digits = 4
)


cat("\n========================================\n")
cat("POWERSCAN C1 COMPLETED\n")
cat("========================================\n")

cat("\nTotal execution time:\n")

print(Sys.time()-C1_start)


print(C1_detection, row.names = FALSE)

print(C1_conventional_table, row.names = FALSE)

print(C1_separation_table, row.names = FALSE)

print(C1_surface_advantage, row.names = FALSE)

print(C1_geometry, row.names = FALSE)

print(Sys.time()-C1_start)