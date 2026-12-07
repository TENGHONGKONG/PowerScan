# ============================================================
# PowerScan A7
# Comparison with literature-based statistical representations
# ============================================================

library(parallel)
library(RANN)

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

CFG <- list(
  seed = 7071L,
  workers = 4L,
  n = 500L,
  noise = c(0.5, 1),
  train = 200L,
  validation = 75L,
  test = 125L,
  unseen = 100L,
  powers = -10:10,
  K = c(1, 3, 5, 7, 9, 15, 25),
  batch = 100L
)

FAMILIES <- c(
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

CACHE <- "PowerScan_A7_cache"
dir.create(CACHE, showWarnings = FALSE)

PKGS <- c("ECoL", "scagnostics", "RANN")

for (pkg in PKGS) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package unavailable: ", pkg)
  }
}

# ------------------------------------------------------------
# 2. Utility functions
# ------------------------------------------------------------

zscore <- function(x) {
  s <- sd(x)
  if (!is.finite(s) || s < 1e-12) {
    return(rep(0, length(x)))
  }
  (x - mean(x)) / s
}

unit_scale <- function(x) {
  r <- range(x)
  if (diff(r) < 1e-12) return(rep(0, length(x)))
  (x - r[1]) / diff(r)
}

power_transform <- function(x, p) {
  if (p == 0) {
    log(x)
  } else {
    expm1(p * log(x)) / p
  }
}

R2_fit <- function(y, Z) {
  
  Z <- as.matrix(Z)
  
  Z <- apply(Z, 2, zscore)
  Z <- matrix(Z, nrow = length(y))
  
  fit <- lm.fit(cbind(1, Z), y)
  
  sst <- sum((y - mean(y))^2)
  
  if (sst < 1e-12) return(0)
  
  max(0, min(1,
             1 - sum(fit$residuals^2) / sst
  ))
}

column_R2 <- function(y, Z) {
  
  Z <- as.matrix(Z)
  
  r <- suppressWarnings(
    as.numeric(cor(Z, y))
  )
  
  r[!is.finite(r)] <- 0
  
  r^2
}

timed <- function(fun) {
  
  t0 <- proc.time()[["elapsed"]]
  
  value <- fun()
  
  list(
    value = value,
    time = proc.time()[["elapsed"]] - t0
  )
}

# ------------------------------------------------------------
# 3. Data-generating mechanisms
# ------------------------------------------------------------

generate_data <- function(family, unseen, n, noise, seed) {
  
  set.seed(seed)
  
  x <- runif(n, 0.5, 6)
  u <- (x - 0.5) / 5.5
  
  # Random parameters
  a <- runif(1, 0.3, 3)
  b <- runif(1, 1, 6)
  c0 <- runif(1, 0.2, 0.8)
  w <- runif(1, 0.06, 0.25)
  phase <- runif(1, 0, 2*pi)
  
  if (!unseen) {
    
    f <- switch(
      family,
      
      None = rep(0, n),
      
      Power = x^(
        sample(c(-1, 1), 1) * a
      ),
      
      Logarithmic = log(x),
      
      Exponential = exp(
        sample(c(-1, 1), 1) * a * u
      ),
      
      Trigonometric = sin(
        2*pi*b*u + phase
      ),
      
      Saturation = 1 - exp(-b*u),
      
      Sigmoid = plogis(
        b*3*(u-c0)
      ),
      
      Localised = exp(
        -0.5*((u-c0)/w)^2
      ),
      
      Threshold = if (runif(1) < 0.5) {
        as.numeric(u > c0)
      } else {
        pmax(0, u-c0)
      }
    )
    
  } else {
    
    # Alternative functional forms not used
    # in training or validation
    
    f <- switch(
      family,
      
      Power = (x + runif(1, 0.5, 2))^a,
      
      Logarithmic = log1p(x^a),
      
      Exponential = exp(
        a*u^runif(1, 1.5, 3)
      ),
      
      Trigonometric = sin(
        2*pi*b*u^2 + phase
      ),
      
      Saturation = u/(u + runif(1, 0.05, 0.5)),
      
      Sigmoid = exp(
        -exp(-3*b*(u-c0))
      ),
      
      Localised = 1/(1 + ((u-c0)/w)^2),
      
      Threshold = log1p(
        exp(30*(u-c0))
      )/30
    )
  }
  
  if (family == "None") {
    
    y <- rnorm(n)
    
  } else {
    
    f <- zscore(f)
    
    # Random direction prevents classification
    # based solely on positive or negative slope
    
    f <- sample(c(-1, 1), 1)*f
    
    y <- f + rnorm(n, sd = noise)
  }
  
  list(x = x, y = y)
}

# ------------------------------------------------------------
# 4. PowerScan representations
# ------------------------------------------------------------

PS1_signed <- function(x, y, powers) {
  
  Z <- vapply(
    powers,
    function(p) power_transform(x, p),
    numeric(length(x))
  )
  
  as.numeric(cor(Z, y))
}

PS1_unsigned_all <- function(x, y, powers) {
  
  result <- vapply(
    powers,
    function(p) {
      
      z <- zscore(power_transform(x, p))
      
      fit <- lm.fit(cbind(1, z), y)
      
      e <- fit$residuals
      
      s <- sqrt(mean(e^2))
      
      r2 <- max(
        0,
        1 - sum(e^2)/sum((y-mean(y))^2)
      )
      
      if (s < 1e-12) {
        return(c(r2, 0, 0, 0, 0))
      }
      
      e <- e/s
      
      c(
        r2,
        mean(abs(e)),
        abs(mean(e^3)),
        mean(e^4)-3,
        max(abs(e))
      )
    },
    numeric(5)
  )
  
  as.numeric(t(result))
}

PS_multiple <- function(x, y, powers, k = 3, h = 1) {
  
  offsets <- seq(
    -(k-1)/2,
    (k-1)/2
  )*h
  
  vapply(
    powers,
    function(p) {
      
      Z <- vapply(
        p + offsets,
        function(a) power_transform(x, a),
        numeric(length(x))
      )
      
      R2_fit(y, Z)
    },
    numeric(1)
  )
}

# ------------------------------------------------------------
# 5. Scherer-style regressional features
# ------------------------------------------------------------
#
# Adaptation of the functional-family descriptor
# in Scherer, Bernard and Schreck (2011).
#
# Uses their nine model families, but replaces
# continuous nonlinear optimisation with grid search.
#
# ------------------------------------------------------------

Scherer_R2 <- function(x, y) {
  
  z <- zscore(x)
  y <- zscore(y)
  
  shifts <- seq(-3, 3, length.out = 13)
  
  positive_shifts <- -min(z) +
    c(0.02, 0.1, 0.25, 0.5, 1, 2, 4, 8)
  
  rates <- c(-3, -2, -1, -0.5, 0.5, 1, 2, 3)
  
  freq <- seq(0.5, 6, length.out = 9)
  
  best <- numeric(9)
  
  # Linear
  best[1] <- cor(z, y)^2
  
  # Shifted quadratic
  Z <- outer(z, shifts, "+")^2
  best[2] <- max(column_R2(y, Z))
  
  # Shifted cubic
  Z <- outer(z, shifts, "+")^3
  best[3] <- max(column_R2(y, Z))
  
  # Shifted square root
  Z <- sqrt(outer(z, positive_shifts, "+"))
  best[4] <- max(column_R2(y, Z))
  
  # Reciprocal
  Z <- 1/outer(z, positive_shifts, "+")
  best[5] <- max(column_R2(y, Z))
  
  # Trigonometric:
  # combinations of two oscillatory components
  trig <- lapply(freq, function(a) {
    cbind(sin(a*z), cos(a*z))
  })
  
  trig_scores <- numeric(0)
  
  for (i in seq_along(freq)) {
    
    for (j in i:length(freq)) {
      
      H <- if (i == j) {
        trig[[i]]
      } else {
        cbind(trig[[i]], trig[[j]])
      }
      
      trig_scores <- c(
        trig_scores,
        R2_fit(y, H)
      )
    }
  }
  
  best[6] <- max(trig_scores)
  
  # Shifted logarithm
  Z <- log(outer(z, positive_shifts, "+"))
  best[7] <- max(column_R2(y, Z))
  
  # Double exponential
  E <- exp(outer(z, rates))
  
  exp_scores <- numeric(0)
  
  for (i in seq_along(rates)) {
    
    for (j in i:length(rates)) {
      
      exp_scores <- c(
        exp_scores,
        R2_fit(y, E[, unique(c(i,j)), drop = FALSE])
      )
    }
  }
  
  best[8] <- max(exp_scores)
  
  # Sigmoid
  grid <- expand.grid(
    rate = c(0.5, 1, 2, 4, 8),
    centre = seq(-2, 2, length.out = 9)
  )
  
  Z <- vapply(
    seq_len(nrow(grid)),
    function(i) {
      plogis(
        grid$rate[i]*(z-grid$centre[i])
      )
    },
    numeric(length(z))
  )
  
  best[9] <- max(column_R2(y, Z))
  
  names(best) <- c(
    "Linear", "Quadratic", "Cubic",
    "Sqrt", "Reciprocal", "Trigonometric",
    "Logarithmic", "Exponential", "Sigmoid"
  )
  
  best
}

Scherer_descriptor <- function(r2) {
  
  # Normalised SSE weighted by R2,
  # following the construction in Figure 1.
  
  sse_relative <- 1-r2
  
  zscore(sse_relative)*r2
}

# ------------------------------------------------------------
# 6. Lorena regression complexity features
# ------------------------------------------------------------

Lorena_features <- function(x, y) {
  
  # Normalisation to [0,1] for the
  # regression complexity measures.
  
  x <- unit_scale(x)
  y <- unit_scale(y)
  
  v <- ECoL::complexity(
    x = data.frame(X = x),
    y = y,
    summary = "mean"
  )
  
  unlist(v)
}

# ------------------------------------------------------------
# 7. Scagnostics
# ------------------------------------------------------------

Scagnostics_features <- function(x, y) {
  
  result <- scagnostics::scagnostics(x, y)
  
  as.numeric(result)
}

# ------------------------------------------------------------
# 8. Direct functional fitting benchmark
# ------------------------------------------------------------

Direct_features <- function(x, y) {
  
  u <- (x-0.5)/5.5
  
  best <- numeric(8)
  
  # Power
  a <- c(
    seq(-3, -0.25, length.out = 15),
    seq(0.25, 3, length.out = 15)
  )
  
  best[1] <- max(
    column_R2(y, outer(x, a, "^"))
  )
  
  # Logarithmic
  best[2] <- cor(log(x), y)^2
  
  # Exponential
  a <- c(seq(-3, -0.25, length.out = 15),
         seq(0.25, 3, length.out = 15))
  
  best[3] <- max(
    column_R2(y, exp(outer(u, a)))
  )
  
  # Trigonometric:
  # fit phase through sine and cosine coefficients
  freq <- seq(1, 6, length.out = 31)
  
  best[4] <- max(vapply(
    freq,
    function(b) {
      R2_fit(
        y,
        cbind(
          sin(2*pi*b*u),
          cos(2*pi*b*u)
        )
      )
    },
    numeric(1)
  ))
  
  # Saturation
  b <- seq(1, 6, length.out = 21)
  
  best[5] <- max(
    column_R2(y, 1-exp(-outer(u, b)))
  )
  
  # Sigmoid
  grid <- expand.grid(
    b = seq(3, 18, length.out = 9),
    c = seq(0.2, 0.8, length.out = 13)
  )
  
  Z <- vapply(
    seq_len(nrow(grid)),
    function(i) {
      plogis(grid$b[i]*(u-grid$c[i]))
    },
    numeric(length(x))
  )
  
  best[6] <- max(column_R2(y, Z))
  
  # Localised
  grid <- expand.grid(
    c = seq(0.2, 0.8, length.out = 13),
    w = seq(0.06, 0.25, length.out = 9)
  )
  
  Z <- vapply(
    seq_len(nrow(grid)),
    function(i) {
      exp(-0.5*((u-grid$c[i])/grid$w[i])^2)
    },
    numeric(length(x))
  )
  
  best[7] <- max(column_R2(y, Z))
  
  # Threshold
  thresholds <- seq(0.2, 0.8, length.out = 31)
  
  H <- outer(u, thresholds, "-")
  
  Z <- cbind(
    1*(H > 0),
    pmax(H, 0)
  )
  
  best[8] <- max(column_R2(y, Z))
  
  names(best) <- FAMILIES[-1]
  
  best
}

# ------------------------------------------------------------
# 9. Extract all representations
# ------------------------------------------------------------

extract_all <- function(job) {
  
  dat <- generate_data(
    family = job$family,
    unseen = job$split == "Unseen",
    n = CFG$n,
    noise = job$noise,
    seed = job$seed
  )
  
  x <- dat$x
  y <- dat$y
  
  # Separate reproducible seed for stochastic
  # operations during feature extraction.
  
  set.seed(job$seed + 1000000L)
  
  ps <- timed(function() {
    PS1_signed(x, y, CFG$powers)
  })
  
  ps_all <- timed(function() {
    PS1_unsigned_all(x, y, CFG$powers)
  })
  
  ps3 <- timed(function() {
    PS_multiple(x, y, CFG$powers, k = 3)
  })
  
  sch <- timed(function() {
    Scherer_R2(x, y)
  })
  
  sch_descriptor <- timed(function() {
    Scherer_descriptor(sch$value)
  })
  
  lor <- timed(function() {
    Lorena_features(x, y)
  })
  
  sca <- timed(function() {
    Scagnostics_features(x, y)
  })
  
  direct <- timed(function() {
    Direct_features(x, y)
  })
  
  stopifnot(length(sca$value) == 9)
  
  features <- list(
    PS1_R2 = ps$value^2,
    PS1_Signed = ps$value,
    PS1_AllUnsigned = ps_all$value,
    PS3_R2 = ps3$value,
    Scherer_R2 = sch$value,
    Scherer_Descriptor = sch_descriptor$value,
    Lorena_ECoL = lor$value,
    Scagnostics = sca$value,
    Direct8_R2 = direct$value
  )
  
  times <- c(
    PS1_R2 = ps$time,
    PS1_Signed = ps$time,
    PS1_AllUnsigned = ps_all$time,
    PS3_R2 = ps3$time,
    Scherer_R2 = sch$time,
    Scherer_Descriptor =
      sch$time + sch_descriptor$time,
    Lorena_ECoL = lor$time,
    Scagnostics = sca$time,
    Direct8_R2 = direct$time
  )
  
  list(
    features = features,
    times = times
  )
}

# ------------------------------------------------------------
# 10. Construct shared experimental datasets
# ------------------------------------------------------------

make_jobs <- function() {
  
  blocks <- list()
  counter <- 0L
  
  sizes <- c(
    Train = CFG$train,
    Validation = CFG$validation,
    Test = CFG$test,
    Unseen = CFG$unseen
  )
  
  for (noise in CFG$noise) {
    
    for (split in names(sizes)) {
      
      families <- if (split == "Unseen") {
        FAMILIES[-1]
      } else {
        FAMILIES
      }
      
      counter <- counter + 1L
      
      blocks[[counter]] <- expand.grid(
        replicate = seq_len(sizes[[split]]),
        family = families,
        split = split,
        noise = noise,
        stringsAsFactors = FALSE
      )
    }
  }
  
  jobs <- do.call(rbind, blocks)
  
  rownames(jobs) <- NULL
  
  jobs$id <- seq_len(nrow(jobs))
  
  jobs$seed <- CFG$seed + jobs$id
  
  jobs
}

jobs <- make_jobs()

cat("Total datasets:", nrow(jobs), "\n")
cat("Total observations:", nrow(jobs)*CFG$n, "\n")

# ------------------------------------------------------------
# 11. Package and extraction preflight
# ------------------------------------------------------------

cat("\nRunning preflight checks...\n")

probe <- extract_all(
  as.list(jobs[1, ])
)

feature_names <- names(probe$features)

dimensions <- vapply(
  probe$features,
  length,
  integer(1)
)

print(dimensions)

stopifnot(
  dimensions["PS1_R2"] == 21,
  dimensions["PS1_Signed"] == 21,
  dimensions["PS1_AllUnsigned"] == 105,
  dimensions["PS3_R2"] == 21,
  dimensions["Scagnostics"] == 9,
  dimensions["Direct8_R2"] == 8
)

cat("Preflight passed.\n")

# Cache compatibility check
signature <- list(
  version = "A7_v1",
  config = CFG,
  families = FAMILIES,
  dimensions = dimensions,
  packages = sapply(
    PKGS,
    function(p) as.character(packageVersion(p))
  ),
  R = R.version.string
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
# 12. Parallel feature extraction with checkpoints
# ------------------------------------------------------------

run_extraction <- function(jobs) {
  
  cl <- makeCluster(CFG$workers, type = "PSOCK")
  
  on.exit(stopCluster(cl), add = TRUE)
  
  clusterEvalQ(cl, {
    library(ECoL)
    library(scagnostics)
    NULL
  })
  
  exports <- c(
    "CFG", "FAMILIES",
    "zscore", "unit_scale",
    "power_transform", "R2_fit",
    "column_R2", "timed",
    "generate_data",
    "PS1_signed", "PS1_unsigned_all",
    "PS_multiple",
    "Scherer_R2", "Scherer_descriptor",
    "Lorena_features",
    "Scagnostics_features",
    "Direct_features",
    "extract_all"
  )
  
  clusterExport(
    cl,
    exports,
    envir = .GlobalEnv
  )
  
  batches <- split(
    seq_len(nrow(jobs)),
    ceiling(seq_len(nrow(jobs))/CFG$batch)
  )
  
  all_results <- vector(
    "list",
    length(batches)
  )
  
  start <- Sys.time()
  
  for (b in seq_along(batches)) {
    
    ids <- batches[[b]]
    
    path <- file.path(
      CACHE,
      sprintf("batch_%04d.rds", b)
    )
    
    if (file.exists(path)) {
      
      cached <- readRDS(path)
      
      stopifnot(identical(cached$ids, ids))
      
      all_results[[b]] <- cached$results
      
    } else {
      
      tasks <- lapply(ids, function(i) {
        as.list(jobs[i, ])
      })
      
      result <- parLapply(
        cl,
        tasks,
        function(job) {
          
          tryCatch(
            extract_all(job),
            error = function(e) {
              stop(
                "Dataset ", job$id,
                ": ", conditionMessage(e)
              )
            }
          )
        }
      )
      
      tmp <- paste0(path, ".tmp")
      
      saveRDS(
        list(ids = ids, results = result),
        tmp
      )
      
      if (!file.rename(tmp, path)) {
        stop("Could not save checkpoint.")
      }
      
      all_results[[b]] <- result
    }
    
    elapsed <- as.numeric(
      difftime(Sys.time(), start, units = "mins")
    )
    
    cat(sprintf(
      "Batch %d/%d | %d/%d datasets | %.2f min\n",
      b, length(batches),
      max(ids), nrow(jobs), elapsed
    ))
  }
  
  do.call(c, all_results)
}

results <- run_extraction(jobs)

# ------------------------------------------------------------
# 13. Assemble feature matrices
# ------------------------------------------------------------

stopifnot(length(results) == nrow(jobs))

FEATURES <- setNames(
  lapply(feature_names, function(method) {
    
    values <- lapply(
      results,
      function(r) r$features[[method]]
    )
    
    stopifnot(all(
      lengths(values) == dimensions[[method]]
    ))
    
    do.call(rbind, values)
    
  }),
  feature_names
)

TIMES <- do.call(
  rbind,
  lapply(results, function(r) r$times)
)

# ------------------------------------------------------------
# 14. Training-only preprocessing
# ------------------------------------------------------------

prepare_features <- function(
    train, validation, test, unseen, scaled) {
  
  train[!is.finite(train)] <- NA_real_
  validation[!is.finite(validation)] <- NA_real_
  test[!is.finite(test)] <- NA_real_
  unseen[!is.finite(unseen)] <- NA_real_
  
  med <- apply(train, 2, function(v) {
    if (all(is.na(v))) 0 else median(v, na.rm = TRUE)
  })
  
  impute <- function(M) {
    
    for (j in seq_len(ncol(M))) {
      M[is.na(M[,j]), j] <- med[j]
    }
    
    M
  }
  
  train <- impute(train)
  validation <- impute(validation)
  test <- impute(test)
  unseen <- impute(unseen)
  
  mu <- colMeans(train)
  s <- apply(train, 2, sd)
  
  keep <- which(
    is.finite(s) & s > 1e-12
  )
  
  if (!length(keep)) {
    stop("No nonconstant training features.")
  }
  
  transform <- function(M) {
    
    M <- M[, keep, drop = FALSE]
    
    if (scaled) {
      
      M <- sweep(M, 2, mu[keep], "-")
      M <- sweep(M, 2, s[keep], "/")
    }
    
    M
  }
  
  list(
    train = transform(train),
    validation = transform(validation),
    test = transform(test),
    unseen = transform(unseen),
    dimensions = length(keep)
  )
}

# ------------------------------------------------------------
# 15. KNN classifier
# ------------------------------------------------------------

knn_predict <- function(indices, labels, k) {
  
  indices <- indices[, seq_len(k), drop = FALSE]
  
  apply(indices, 1, function(ii) {
    
    votes <- tabulate(
      match(labels[ii], FAMILIES),
      nbins = length(FAMILIES)
    )
    
    # Resolve voting ties using the nearest
    # neighbour among the tied classes.
    
    tied <- FAMILIES[votes == max(votes)]
    
    labels[ii][which(labels[ii] %in% tied)[1]]
  })
}

accuracy <- function(pred, truth) {
  mean(pred == truth)
}

macro_accuracy <- function(pred, truth) {
  
  mean(tapply(
    pred == truth,
    truth,
    mean
  ))
}

# ------------------------------------------------------------
# 16. Validation and final testing
# ------------------------------------------------------------

evaluate_method <- function(M, method, noise) {
  
  tr <- which(jobs$noise == noise &
                jobs$split == "Train")
  
  va <- which(jobs$noise == noise &
                jobs$split == "Validation")
  
  te <- which(jobs$noise == noise &
                jobs$split == "Test")
  
  un <- which(jobs$noise == noise &
                jobs$split == "Unseen")
  
  tuning <- list()
  count <- 0L
  
  prepared <- list()
  
  for (scaled in c(FALSE, TRUE)) {
    
    key <- as.character(scaled)
    
    P <- prepare_features(
      M[tr, , drop = FALSE],
      M[va, , drop = FALSE],
      M[te, , drop = FALSE],
      M[un, , drop = FALSE],
      scaled
    )
    
    prepared[[key]] <- P
    
    nn <- RANN::nn2(
      data = P$train,
      query = P$validation,
      k = max(CFG$K),
      eps = 0
    )$nn.idx
    
    for (k in CFG$K) {
      
      pred <- knn_predict(
        nn,
        jobs$family[tr],
        k
      )
      
      count <- count + 1L
      
      tuning[[count]] <- data.frame(
        scaled = scaled,
        k = k,
        validation = accuracy(
          pred,
          jobs$family[va]
        )
      )
    }
  }
  
  tuning <- do.call(rbind, tuning)
  
  # Selection depends exclusively on validation.
  # In a tie, retain the first configuration.
  
  best <- tuning[
    which.max(tuning$validation),
  ]
  
  P <- prepared[[as.character(best$scaled)]]
  
  nn_test <- RANN::nn2(
    P$train,
    P$test,
    k = best$k,
    eps = 0
  )$nn.idx
  
  nn_unseen <- RANN::nn2(
    P$train,
    P$unseen,
    k = best$k,
    eps = 0
  )$nn.idx
  
  pred_test <- knn_predict(
    nn_test,
    jobs$family[tr],
    best$k
  )
  
  pred_unseen <- knn_predict(
    nn_unseen,
    jobs$family[tr],
    best$k
  )
  
  list(
    
    summary = data.frame(
      Method = method,
      Noise = noise,
      Features = ncol(M),
      Retained = P$dimensions,
      K = best$k,
      Scaled = best$scaled,
      Validation = 100*best$validation,
      Test = 100*accuracy(
        pred_test, jobs$family[te]
      ),
      Test_NonNull = 100*accuracy(
        pred_test[jobs$family[te] != "None"],
        jobs$family[te][jobs$family[te] != "None"]
      ),
      Unseen = 100*accuracy(
        pred_unseen, jobs$family[un]
      )
    ),
    
    test = data.frame(
      ID = jobs$id[te],
      Truth = jobs$family[te],
      Prediction = pred_test
    ),
    
    unseen = data.frame(
      ID = jobs$id[un],
      Truth = jobs$family[un],
      Prediction = pred_unseen
    ),
    
    tuning = tuning
  )
}

EVALUATION <- list()

for (noise in CFG$noise) {
  
  for (method in names(FEATURES)) {
    
    key <- paste(method, noise, sep = "__")
    
    EVALUATION[[key]] <- evaluate_method(
      FEATURES[[method]],
      method,
      noise
    )
  }
}

SUMMARY <- do.call(
  rbind,
  lapply(EVALUATION, function(e) e$summary)
)

rownames(SUMMARY) <- NULL

SUMMARY <- SUMMARY[
  order(SUMMARY$Noise, -SUMMARY$Test),
]

# ------------------------------------------------------------
# 17. Per-family performance
# ------------------------------------------------------------

FAMILY_RESULTS <- do.call(
  rbind,
  lapply(names(EVALUATION), function(key) {
    
    e <- EVALUATION[[key]]
    
    get_family <- function(d, split) {
      
      a <- aggregate(
        as.numeric(d$Truth == d$Prediction),
        list(Family = d$Truth),
        mean
      )
      
      names(a)[2] <- "Accuracy"
      
      a$Accuracy <- 100*a$Accuracy
      
      a$Method <- e$summary$Method
      a$Noise <- e$summary$Noise
      a$Split <- split
      
      a
    }
    
    rbind(
      get_family(e$test, "Test"),
      get_family(e$unseen, "Unseen")
    )
  })
)

# ------------------------------------------------------------
# 18. Paired statistical comparisons
# ------------------------------------------------------------
#
# Prespecified primary comparison:
# PS1 combined unsigned statistics versus
# literature-based and direct representations.
#
# Exact paired test based on discordant predictions.
# ------------------------------------------------------------

PRIMARY <- "PS1_AllUnsigned"

BENCHMARKS <- c(
  "Scherer_R2",
  "Scherer_Descriptor",
  "Lorena_ECoL",
  "Scagnostics",
  "Direct8_R2"
)

paired_compare <- function(A, B) {
  
  stopifnot(
    identical(A$ID, B$ID),
    identical(A$Truth, B$Truth)
  )
  
  ca <- A$Prediction == A$Truth
  cb <- B$Prediction == B$Truth
  
  win <- sum(ca & !cb)
  loss <- sum(!ca & cb)
  
  p <- if (win + loss == 0) {
    1
  } else {
    binom.test(win, win+loss, p = 0.5)$p.value
  }
  
  c(
    Difference_pp = 100*(mean(ca)-mean(cb)),
    PS_wins = win,
    PS_losses = loss,
    P_value = p
  )
}

PAIRED <- list()
counter <- 0L

for (noise in CFG$noise) {
  
  for (benchmark in BENCHMARKS) {
    
    a <- EVALUATION[[
      paste(PRIMARY, noise, sep = "__")
    ]]
    
    b <- EVALUATION[[
      paste(benchmark, noise, sep = "__")
    ]]
    
    for (split in c("test", "unseen")) {
      
      p <- paired_compare(
        a[[split]],
        b[[split]]
      )
      
      counter <- counter + 1L
      
      PAIRED[[counter]] <- data.frame(
        Benchmark = benchmark,
        Noise = noise,
        Split = split,
        as.list(p)
      )
    }
  }
}

PAIRED <- do.call(rbind, PAIRED)

PAIRED$P_Holm <- p.adjust(
  PAIRED$P_value,
  method = "holm"
)

# ------------------------------------------------------------
# 19. Computational efficiency
# ------------------------------------------------------------

TIMING <- data.frame(
  Method = colnames(TIMES),
  Summed_Extraction_Seconds = colSums(TIMES),
  Mean_ms_Per_Dataset = colMeans(TIMES)*1000
)

TIMING <- TIMING[
  order(TIMING$Mean_ms_Per_Dataset),
]

# Missing/non-finite feature diagnostics
DIAGNOSTICS <- data.frame(
  Method = names(FEATURES),
  Nonfinite_Features = sapply(
    FEATURES,
    function(M) sum(!is.finite(M))
  ),
  Total_Features = sapply(
    FEATURES,
    length
  )
)

DIAGNOSTICS$Nonfinite_Rate <- with(
  DIAGNOSTICS,
  Nonfinite_Features/Total_Features
)

# ------------------------------------------------------------
# 20. Final results
# ------------------------------------------------------------

cat("\n========================================\n")
cat("A7: CLASSIFICATION RESULTS\n")
cat("========================================\n")

print(SUMMARY, row.names = FALSE)

cat("\n========================================\n")
cat("A7: FAMILY-LEVEL RESULTS\n")
cat("========================================\n")

print(FAMILY_RESULTS, row.names = FALSE)

cat("\n========================================\n")
cat("A7: PAIRED COMPARISONS\n")
cat("========================================\n")

print(PAIRED, row.names = FALSE)

cat("\n========================================\n")
cat("A7: EXTRACTION TIME\n")
cat("========================================\n")

print(TIMING, row.names = FALSE)

cat("\n========================================\n")
cat("A7: FEATURE DIAGNOSTICS\n")
cat("========================================\n")

print(DIAGNOSTICS, row.names = FALSE)

# ------------------------------------------------------------
# 21. Save everything needed for the report
# ------------------------------------------------------------

saveRDS(
  list(
    config = CFG,
    signature = signature,
    metadata = jobs,
    features = FEATURES,
    evaluation = EVALUATION,
    summary = SUMMARY,
    family_results = FAMILY_RESULTS,
    paired = PAIRED,
    timing = TIMING,
    diagnostics = DIAGNOSTICS,
    session = sessionInfo()
  ),
  "PowerScan_A7_results.rds"
)

write.csv(
  SUMMARY,
  "PowerScan_A7_summary.csv",
  row.names = FALSE
)

write.csv(
  FAMILY_RESULTS,
  "PowerScan_A7_families.csv",
  row.names = FALSE
)

write.csv(
  PAIRED,
  "PowerScan_A7_paired.csv",
  row.names = FALSE
)

write.csv(
  TIMING,
  "PowerScan_A7_timing.csv",
  row.names = FALSE
)

cat("\nA7 COMPLETE\n")