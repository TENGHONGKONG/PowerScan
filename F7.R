# ============================================================
# PowerScan F7
# Fair comparison of robust preprocessing
# ============================================================

library(parallel)
library(RANN)

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

CFG <- list(
  seed = 8077L,
  workers = 4L,
  n = 400L,
  train_eq = 5000L,
  cal_eq = 500L,
  test_eq = 500L,
  powers = -10:10,
  latent_scale = 2000/3,
  noise_sd = 1000/3,
  winsor = 0.02,
  alpha = 0.05,
  knn_k = 5L
)

FAMILIES <- c(
  "Linear", "Quadratic", "Logarithmic",
  "Inverse", "Sinusoidal"
)

CONDITIONS <- c(
  "Clean",
  "Vertical_1",
  "Vertical_5",
  "Leverage_1",
  "Leverage_5"
)

RHOS <- c(0, 0.4, 0.8)

METHODS <- c(
  "PS1_Signed",
  "PS1_R2",
  "PS3_R2",
  "Gaussian21",
  "Polynomial5",
  "Polynomial21",
  "Conventional",
  "Direct_R2"
)

MODES <- c("Raw", "Winsor")

CACHE <- "PowerScan_F7_cache"

dir.create(CACHE, showWarnings = FALSE)

signature <- list(
  version = "F7_v1",
  config = CFG,
  families = FAMILIES,
  conditions = CONDITIONS,
  methods = METHODS,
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
  
  r <- as.numeric(
    crossprod(Z, zscore(y))/length(y)
  )
  
  pmax(-1, pmin(1, r))
}

R2_fit <- function(Z, y) {
  
  Z <- standardise_columns(Z)
  yc <- zscore(y)
  
  e <- qr.resid(
    qr(Z, tol = 1e-9),
    yc
  )
  
  max(0, min(1, 1-mean(e^2)))
}

power_transform <- function(x, p) {
  
  if (p == 0) {
    log(x)
  } else {
    expm1(p*log(x))/p
  }
}

winsorise <- function(x, eta) {
  
  q <- quantile(
    x,
    probs = c(eta, 1-eta),
    names = FALSE,
    type = 7
  )
  
  pmin(pmax(x, q[1]), q[2])
}

truncated_normal <- function(n) {
  
  x <- rnorm(n, sd = 2000/3)
  
  bad <- abs(x) > 2000
  
  while (any(bad)) {
    
    x[bad] <- rnorm(
      sum(bad),
      sd = 2000/3
    )
    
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
  
  s <- 2000/3
  
  shift <- 0.5*exp(0.5*c/s)
  frequency <- 2*exp(0.5*c/s)
  phase <- pi*d/(3*s)
  
  switch(
    family,
    
    Linear =
      a+b*x,
    
    Quadratic =
      a+b*x+c*x^2,
    
    Logarithmic =
      a+b*log(x+shift),
    
    Inverse =
      a+b/(x+shift),
    
    Sinusoidal =
      a+b*sin(frequency*x+phase),
    
    stop("Unknown family")
  )
}

# ------------------------------------------------------------
# 4. Shared data-generating mechanism
# ------------------------------------------------------------

make_draws <- function(theta, family, cfg) {
  
  n <- cfg$n
  
  U <- rnorm(n)
  V <- rnorm(n)
  
  x <- 0.5+5.5*pnorm(U)
  
  f <- raw_function(x, theta, family)
  
  E <- rnorm(
    n,
    sd = cfg$noise_sd
  )
  
  list(
    x = x,
    f = f,
    U = U,
    V = V,
    E = E,
    
    # Shared contamination information.
    # The 1% contaminated observations are
    # nested within the 5% contaminated observations.
    
    permutation = sample.int(n),
    vertical_sign = sample(c(-1,1), n, TRUE),
    leverage_x = runif(n, 9, 18)
  )
}

make_response <- function(draws, rho, cfg) {
  
  Z <- rho*draws$U +
    sqrt(1-rho^2)*draws$V
  
  draws$f +
    cfg$latent_scale*Z +
    draws$E
}

# ------------------------------------------------------------
# 5. Contamination
# ------------------------------------------------------------

contaminate <- function(
    draws, rho, condition, cfg) {
  
  x <- draws$x
  
  y <- make_response(
    draws, rho, cfg
  )
  
  if (condition == "Clean") {
    return(list(x=x, y=y))
  }
  
  fraction <- if (
    grepl("_1$", condition)
  ) 0.01 else 0.05
  
  m <- max(
    1L,
    round(length(x)*fraction)
  )
  
  id <- draws$permutation[
    seq_len(m)
  ]
  
  if (grepl("^Vertical", condition)) {
    
    noise_scale <- sqrt(
      cfg$latent_scale^2 +
        cfg$noise_sd^2
    )
    
    y[id] <- y[id] +
      8*noise_scale*
      draws$vertical_sign[id]
    
  } else if (
    grepl("^Leverage", condition)
  ) {
    
    # Bad leverage:
    # change X but retain the original Y.
    
    x[id] <- draws$leverage_x[id]
    
  } else {
    
    stop("Unknown contamination condition.")
  }
  
  list(x=x, y=y)
}

# ------------------------------------------------------------
# 6. Alternative statistical representations
# ------------------------------------------------------------

legendre_basis <- function(u, degree) {
  
  z <- 2*u-1
  
  P <- matrix(
    0,
    nrow = length(z),
    ncol = degree+1
  )
  
  P[,1] <- 1
  P[,2] <- z
  
  if (degree >= 2) {
    
    for (k in 2:degree) {
      
      P[,k+1] <- (
        (2*k-1)*z*P[,k] -
          (k-1)*P[,k-1]
      )/k
    }
  }
  
  P[,-1,drop=FALSE]
}

gaussian_basis <- function(u) {
  
  centres <- seq(
    0, 1,
    length.out = 21
  )
  
  exp(
    -0.5*
      (outer(u,centres,"-")/0.1)^2
  )
}

# ------------------------------------------------------------
# 7. Direct functional fitting
# ------------------------------------------------------------
#
# Five R2 features corresponding to the five
# investigated functional families.
#
# Log/inverse shifts and sinusoidal frequencies
# are estimated using fixed parameter grids.
# ------------------------------------------------------------

direct_features <- function(x, y) {
  
  best <- numeric(5)
  
  # Linear
  
  best[1] <- cor(x,y)^2
  
  # Quadratic
  
  best[2] <- R2_fit(
    cbind(x,x^2), y
  )
  
  # Logarithmic and inverse
  
  shifts <- 0.5*exp(
    seq(-1.5,1.5,length.out=21)
  )
  
  H <- outer(x,shifts,"+")
  
  best[3] <- max(
    cor_features(log(H),y)^2
  )
  
  best[4] <- max(
    cor_features(1/H,y)^2
  )
  
  # Sinusoidal: free phase through
  # sine and cosine coefficients.
  
  frequencies <- 2*exp(
    seq(-1.5,1.5,length.out=25)
  )
  
  best[5] <- max(vapply(
    frequencies,
    function(a) {
      
      R2_fit(
        cbind(
          sin(a*x),
          cos(a*x)
        ),
        y
      )
    },
    numeric(1)
  ))
  
  best
}

# ------------------------------------------------------------
# 8. Feature extraction
# ------------------------------------------------------------

extract_features <- function(x, y, cfg) {
  
  n <- length(y)
  
  yc <- zscore(y)
  
  # PowerScan
  
  extended <- seq(
    min(cfg$powers)-1,
    max(cfg$powers)+1
  )
  
  Z <- vapply(
    extended,
    function(p) {
      power_transform(x,p)
    },
    numeric(n)
  )
  
  Z <- standardise_columns(Z)
  
  central <- match(
    cfg$powers,
    extended
  )
  
  signed <- as.numeric(
    crossprod(
      Z[,central,drop=FALSE],
      yc
    )/n
  )
  
  signed <- pmax(
    -1,
    pmin(1,signed)
  )
  
  PS3 <- vapply(
    central,
    function(j) {
      
      R2_fit(
        Z[,(j-1):(j+1),drop=FALSE],
        y
      )
    },
    numeric(1)
  )
  
  # Alternative dictionaries
  
  u <- (x-0.5)/5.5
  
  P21 <- legendre_basis(u,21)
  
  Polynomial21 <- cor_features(
    P21,y
  )
  
  Polynomial5 <- Polynomial21[1:5]
  
  Gaussian21 <- cor_features(
    gaussian_basis(u),y
  )
  
  Conventional <- c(
    cor(x,y),
    cor(x,y,method="spearman"),
    R2_fit(P21[,1:5,drop=FALSE],y)
  )
  
  result <- list(
    PS1_Signed = signed,
    PS1_R2 = signed^2,
    PS3_R2 = PS3,
    Gaussian21 = Gaussian21,
    Polynomial5 = Polynomial5,
    Polynomial21 = Polynomial21,
    Conventional = Conventional,
    Direct_R2 = direct_features(x,y)
  )
  
  if (any(!is.finite(unlist(result)))) {
    stop("Non-finite feature detected.")
  }
  
  result
}

# ------------------------------------------------------------
# 9. Identical preprocessing for every method
# ------------------------------------------------------------

extract_both <- function(x,y,cfg) {
  
  raw <- extract_features(
    x,y,cfg
  )
  
  robust <- extract_features(
    winsorise(x,cfg$winsor),
    winsorise(y,cfg$winsor),
    cfg
  )
  
  c(
    setNames(
      raw,
      paste0(names(raw),"__Raw")
    ),
    
    setNames(
      robust,
      paste0(names(robust),"__Winsor")
    )
  )
}

allocate_features <- function(example,n) {
  
  lapply(
    example,
    function(v) {
      
      matrix(
        NA_real_,
        nrow=n,
        ncol=length(v)
      )
    }
  )
}

# ------------------------------------------------------------
# 10. Independent family-specific feature banks
# ------------------------------------------------------------

build_bank <- function(
    family_id,cfg,cache) {
  
  family <- FAMILIES[family_id]
  
  path <- file.path(
    cache,
    sprintf("family_%02d.rds",family_id)
  )
  
  if (file.exists(path)) {
    
    cat("Loaded",family,"\n")
    
    return(readRDS(path))
  }
  
  start <- proc.time()[["elapsed"]]
  
  set.seed(
    cfg$seed+10000L*family_id
  )
  
  N <- cfg$train_eq+
    cfg$cal_eq+
    cfg$test_eq
  
  equations <- matrix(
    truncated_normal(4*N),
    nrow=N,
    ncol=4,
    byrow=TRUE
  )
  
  # ----------------------------------------------------------
  # Clean reference bank
  # ----------------------------------------------------------
  
  for (i in seq_len(cfg$train_eq)) {
    
    d1 <- make_draws(
      equations[i,],family,cfg
    )
    
    d2 <- make_draws(
      equations[i,],family,cfg
    )
    
    a <- extract_both(
      d1$x,
      make_response(d1,0,cfg),
      cfg
    )
    
    b <- extract_both(
      d2$x,
      make_response(d2,0,cfg),
      cfg
    )
    
    if (i == 1) {
      
      REF_A <- allocate_features(
        a,cfg$train_eq
      )
      
      REF_B <- allocate_features(
        b,cfg$train_eq
      )
    }
    
    for (key in names(a)) {
      
      REF_A[[key]][i,] <- a[[key]]
      REF_B[[key]][i,] <- b[[key]]
    }
  }
  
  keys <- names(REF_A)
  
  NC <- length(CONDITIONS)
  NR <- length(RHOS)
  
  CAL <- allocate_features(
    a,cfg$cal_eq*NC
  )
  
  TEST <- allocate_features(
    a,cfg$test_eq*NC*NR
  )
  
  # ----------------------------------------------------------
  # Independent normal calibration equations
  # ----------------------------------------------------------
  
  for (i in seq_len(cfg$cal_eq)) {
    
    eq <- equations[
      cfg$train_eq+i,
    ]
    
    draws <- make_draws(
      eq,family,cfg
    )
    
    for (j in seq_len(NC)) {
      
      dat <- contaminate(
        draws,0,CONDITIONS[j],cfg
      )
      
      v <- extract_both(
        dat$x,dat$y,cfg
      )
      
      row <- (j-1)*cfg$cal_eq+i
      
      for (key in keys) {
        CAL[[key]][row,] <- v[[key]]
      }
    }
  }
  
  # ----------------------------------------------------------
  # Independent test equations
  # ----------------------------------------------------------
  
  for (i in seq_len(cfg$test_eq)) {
    
    eq <- equations[
      cfg$train_eq+cfg$cal_eq+i,
    ]
    
    draws <- make_draws(
      eq,family,cfg
    )
    
    for (j in seq_len(NC)) {
      
      for (r in seq_len(NR)) {
        
        dat <- contaminate(
          draws,
          RHOS[r],
          CONDITIONS[j],
          cfg
        )
        
        v <- extract_both(
          dat$x,dat$y,cfg
        )
        
        row <- (
          (j-1)*NR+r-1
        )*cfg$test_eq+i
        
        for (key in keys) {
          
          TEST[[key]][row,] <-
            v[[key]]
        }
      }
    }
  }
  
  elapsed <- proc.time()[["elapsed"]]-start
  
  result <- list(
    family=family,
    ref_a=REF_A,
    ref_b=REF_B,
    cal=CAL,
    test=TEST,
    elapsed=elapsed
  )
  
  tmp <- paste0(path,".tmp")
  
  saveRDS(result,tmp)
  
  if (!file.rename(tmp,path)) {
    stop("Checkpoint could not be saved.")
  }
  
  cat(
    "Completed",family,
    "|",round(elapsed/60,2),
    "min\n"
  )
  
  result
}

# ------------------------------------------------------------
# 11. Parallel simulation
# ------------------------------------------------------------

run_banks <- function() {
  
  cl <- makeCluster(
    CFG$workers,
    type="PSOCK",
    outfile=""
  )
  
  on.exit(
    stopCluster(cl),
    add=TRUE
  )
  
  exports <- c(
    "FAMILIES",
    "CONDITIONS",
    "RHOS",
    "zscore",
    "standardise_columns",
    "cor_features",
    "R2_fit",
    "power_transform",
    "winsorise",
    "truncated_normal",
    "raw_function",
    "make_draws",
    "make_response",
    "contaminate",
    "legendre_basis",
    "gaussian_basis",
    "direct_features",
    "extract_features",
    "extract_both",
    "allocate_features",
    "build_bank"
  )
  
  clusterExport(
    cl,exports,
    envir=.GlobalEnv
  )
  
  parLapplyLB(
    cl,
    seq_along(FAMILIES),
    build_bank,
    cfg=CFG,
    cache=CACHE
  )
}

# ------------------------------------------------------------
# 12. Start feature extraction
# ------------------------------------------------------------

START <- Sys.time()

total <- length(FAMILIES)*(
  2*CFG$train_eq+
    CFG$cal_eq*length(CONDITIONS)+
    CFG$test_eq*length(CONDITIONS)*length(RHOS)
)

cat("Dataset-condition evaluations:",total,"\n")
cat("Feature extraction pipelines:",2*total,"\n")

BANKS <- run_banks()

KEYS <- names(BANKS[[1]]$ref_a)

# ------------------------------------------------------------
# 13. Indexing helpers
# ------------------------------------------------------------

cal_rows <- function(j) {
  
  (j-1)*CFG$cal_eq+
    seq_len(CFG$cal_eq)
}

test_rows <- function(j,r) {
  
  ((j-1)*length(RHOS)+r-1)*
    CFG$test_eq+
    seq_len(CFG$test_eq)
}

# ------------------------------------------------------------
# 14. Functional recognition
# ------------------------------------------------------------
#
# All representations use 5-NN.
# Training features are equation-specific centres.
# Standardisation is estimated from training only.
# ------------------------------------------------------------

knn_predict <- function(
    reference,query,labels,k) {
  
  nn <- RANN::nn2(
    reference,
    query,
    k=k,
    eps=0
  )$nn.idx
  
  apply(nn,1,function(i) {
    
    votes <- tabulate(
      match(labels[i],FAMILIES),
      nbins=length(FAMILIES)
    )
    
    tied <- FAMILIES[
      votes==max(votes)
    ]
    
    labels[i][
      which(labels[i] %in% tied)[1]
    ]
  })
}

A_RESULTS <- list()

A_CORRECT <- list()

counter <- 0L

for (key in KEYS) {
  
  reference <- do.call(
    rbind,
    lapply(BANKS,function(b) {
      
      (b$ref_a[[key]]+
         b$ref_b[[key]])/2
    })
  )
  
  labels <- rep(
    FAMILIES,
    each=CFG$train_eq
  )
  
  mu <- colMeans(reference)
  
  s <- apply(reference,2,sd)
  
  s[!is.finite(s) | s<1e-8] <- 1
  
  ref_scaled <- sweep(
    sweep(reference,2,mu,"-"),
    2,s,"/"
  )
  
  for (j in seq_along(CONDITIONS)) {
    
    # Functional recognition uses normal
    # relationships: rho = 0.
    
    query <- do.call(
      rbind,
      lapply(BANKS,function(b) {
        
        b$test[[key]][
          test_rows(j,1),
          ,
          drop=FALSE
        ]
      })
    )
    
    query <- sweep(
      sweep(query,2,mu,"-"),
      2,s,"/"
    )
    
    truth <- rep(
      FAMILIES,
      each=CFG$test_eq
    )
    
    pred <- knn_predict(
      ref_scaled,
      query,
      labels,
      CFG$knn_k
    )
    
    correct <- pred==truth
    
    A_CORRECT[[
      paste(key,CONDITIONS[j],sep="__")
    ]] <- matrix(
      correct,
      nrow=CFG$test_eq,
      ncol=length(FAMILIES)
    )
    
    counter <- counter+1L
    
    parts <- strsplit(
      key,"__",fixed=TRUE
    )[[1]]
    
    A_RESULTS[[counter]] <- data.frame(
      Method=parts[1],
      Preprocessing=parts[2],
      Condition=CONDITIONS[j],
      Accuracy=100*mean(correct)
    )
  }
}

A_RESULTS <- do.call(
  rbind,A_RESULTS
)

# ------------------------------------------------------------
# 15. Reference-based anomaly detection
# ------------------------------------------------------------

fit_detector <- function(A,B) {
  
  centres <- (A+B)/2
  
  within_sd <- sqrt(
    colMeans((A-B)^2)/2
  )
  
  between_sd <- apply(
    centres,2,sd
  )
  
  scale <- pmax(
    within_sd,
    1e-3*between_sd,
    1e-6
  )
  
  mu <- colMeans(centres)
  
  centres <- sweep(
    sweep(centres,2,mu,"-"),
    2,scale,"/"
  )
  
  list(
    centres=centres,
    scale=scale,
    mu=mu
  )
}

score_detector <- function(model,X) {
  
  X <- sweep(
    sweep(X,2,model$mu,"-"),
    2,model$scale,"/"
  )
  
  as.numeric(
    RANN::nn2(
      model$centres,
      X,
      k=1,
      eps=0
    )$nn.dists
  )/sqrt(ncol(X))
}

threshold <- function(scores,alpha) {
  
  n <- length(scores)
  
  i <- ceiling(
    (n+1)*(1-alpha)
  )
  
  if (i>n) return(Inf)
  
  sort(scores)[i]
}

D_RESULTS <- list()
D_CORRECT <- list()

counter <- 0L

for (key in KEYS) {
  
  parts <- strsplit(
    key,"__",fixed=TRUE
  )[[1]]
  
  for (f in seq_along(BANKS)) {
    
    b <- BANKS[[f]]
    
    model <- fit_detector(
      b$ref_a[[key]],
      b$ref_b[[key]]
    )
    
    cal_scores <- score_detector(
      model,b$cal[[key]]
    )
    
    test_scores <- score_detector(
      model,b$test[[key]]
    )
    
    frozen_threshold <- threshold(
      cal_scores[cal_rows(1)],
      CFG$alpha
    )
    
    for (j in seq_along(CONDITIONS)) {
      
      recalibrated_threshold <- threshold(
        cal_scores[cal_rows(j)],
        CFG$alpha
      )
      
      S <- sapply(
        seq_along(RHOS),
        function(r) {
          
          test_scores[
            test_rows(j,r)
          ]
        }
      )
      
      for (protocol in c(
        "Frozen","Recalibrated"
      )) {
        
        tau <- if (
          protocol=="Frozen"
        ) {
          
          frozen_threshold
          
        } else {
          
          recalibrated_threshold
        }
        
        detected <- S>tau
        
        rates <- colMeans(detected)
        
        FPR <- rates[1]
        TPR <- mean(rates[-1])
        
        # Balanced accuracy contribution
        # for each test equation.
        
        eq_BA <- (
          1-as.numeric(detected[,1])+
            rowMeans(
              detected[,-1,drop=FALSE]
            )
        )/2
        
        id <- paste(
          key,
          CONDITIONS[j],
          protocol,
          b$family,
          sep="__"
        )
        
        D_CORRECT[[id]] <- eq_BA
        
        counter <- counter+1L
        
        D_RESULTS[[counter]] <- data.frame(
          Method=parts[1],
          Preprocessing=parts[2],
          Family=b$family,
          Condition=CONDITIONS[j],
          Protocol=protocol,
          FPR=100*FPR,
          TPR_04=100*rates[2],
          TPR_08=100*rates[3],
          TPR=100*TPR,
          BA=100*(1-FPR+TPR)/2
        )
      }
    }
  }
}

D_DETAIL <- do.call(
  rbind,D_RESULTS
)

D_RESULTS <- aggregate(
  cbind(FPR,TPR_04,TPR_08,TPR,BA) ~
    Method+Preprocessing+
    Condition+Protocol,
  D_DETAIL,
  mean
)

# ------------------------------------------------------------
# 16. Quantify robustness improvements
# ------------------------------------------------------------

A_RAW <- subset(
  A_RESULTS,
  Preprocessing=="Raw"
)

A_WIN <- subset(
  A_RESULTS,
  Preprocessing=="Winsor"
)

A_GAIN <- merge(
  A_RAW[,c(
    "Method","Condition","Accuracy"
  )],
  
  A_WIN[,c(
    "Method","Condition","Accuracy"
  )],
  
  by=c("Method","Condition"),
  suffixes=c("_Raw","_Winsor")
)

A_GAIN$Gain_pp <-
  A_GAIN$Accuracy_Winsor-
  A_GAIN$Accuracy_Raw

D_RAW <- subset(
  D_RESULTS,
  Preprocessing=="Raw"
)

D_WIN <- subset(
  D_RESULTS,
  Preprocessing=="Winsor"
)

D_GAIN <- merge(
  D_RAW[,c(
    "Method","Condition",
    "Protocol","FPR","TPR","BA"
  )],
  
  D_WIN[,c(
    "Method","Condition",
    "Protocol","FPR","TPR","BA"
  )],
  
  by=c(
    "Method","Condition","Protocol"
  ),
  
  suffixes=c("_Raw","_Winsor")
)

D_GAIN$Gain_pp <-
  D_GAIN$BA_Winsor-
  D_GAIN$BA_Raw

D_GAIN$FPR_Change_pp <-
  D_GAIN$FPR_Winsor-
  D_GAIN$FPR_Raw

# ------------------------------------------------------------
# 17. Mean performance across contaminated conditions
# ------------------------------------------------------------

A_AVERAGE <- aggregate(
  cbind(
    Accuracy_Raw,
    Accuracy_Winsor,
    Gain_pp
  ) ~ Method,
  
  subset(
    A_GAIN,
    Condition!="Clean"
  ),
  
  mean
)

A_AVERAGE <- A_AVERAGE[
  order(-A_AVERAGE$Accuracy_Winsor),
]

D_AVERAGE <- aggregate(
  cbind(
    FPR_Raw,
    FPR_Winsor,
    TPR_Raw,
    TPR_Winsor,
    BA_Raw,
    BA_Winsor,
    Gain_pp
  ) ~ Method+Protocol,
  
  subset(
    D_GAIN,
    Condition!="Clean"
  ),
  
  mean
)

D_AVERAGE <- D_AVERAGE[
  order(
    D_AVERAGE$Protocol,
    -D_AVERAGE$BA_Winsor
  ),
]

# ------------------------------------------------------------
# 18. Paired statistical comparisons
# ------------------------------------------------------------
#
# Primary condition: 1% leverage contamination.
#
# Recognition:
# PS1 R2 versus Direct R2.
#
# Detection:
# PS1 R2 versus Gaussian21 and Polynomial5.
#
# Two estimands:
# 1. Performance difference after winsorisation.
# 2. Difference in improvement from winsorisation.
#
# Test equations remain paired within each family.
# ------------------------------------------------------------

get_A <- function(method,mode,condition) {
  
  A_CORRECT[[
    paste(
      method,mode,condition,
      sep="__"
    )
  ]]
}

get_D <- function(
    method,mode,condition,protocol) {
  
  vapply(
    FAMILIES,
    function(family) {
      
      D_CORRECT[[
        paste(
          method,
          mode,
          condition,
          protocol,
          family,
          sep="__"
        )
      ]]
    },
    numeric(CFG$test_eq)
  )
}

paired_summary <- function(D) {
  
  # Fixed-family stratified standard error.
  
  D <- 100*D
  
  estimate <- mean(D)
  
  G <- ncol(D)
  n <- nrow(D)
  
  se <- sqrt(
    sum(apply(D,2,var)/n)/G^2
  )
  
  p <- if (se>0) {
    
    2*pnorm(-abs(estimate/se))
    
  } else {
    
    if (estimate==0) 1 else 0
  }
  
  data.frame(
    Difference_pp=estimate,
    SE=se,
    CI_Lower=estimate-1.96*se,
    CI_Upper=estimate+1.96*se,
    P_value=p
  )
}

compare_methods <- function(
    task,benchmark,
    condition="Leverage_1") {
  
  get <- if (task=="Recognition") {
    
    function(method,mode) {
      
      get_A(
        method,mode,condition
      )
    }
    
  } else {
    
    function(method,mode) {
      
      get_D(
        method,mode,
        condition,
        "Recalibrated"
      )
    }
  }
  
  PS_raw <- get("PS1_R2","Raw")
  PS_win <- get("PS1_R2","Winsor")
  
  B_raw <- get(benchmark,"Raw")
  B_win <- get(benchmark,"Winsor")
  
  performance <- cbind(
    data.frame(
      Task=task,
      Benchmark=benchmark,
      Estimand="Winsorised_Performance"
    ),
    
    paired_summary(
      PS_win-B_win
    )
  )
  
  gain <- cbind(
    data.frame(
      Task=task,
      Benchmark=benchmark,
      Estimand="Difference_in_Gain"
    ),
    
    paired_summary(
      (PS_win-PS_raw)-
        (B_win-B_raw)
    )
  )
  
  rbind(performance,gain)
}

PAIRED <- rbind(
  compare_methods(
    "Recognition","Direct_R2"
  ),
  
  compare_methods(
    "Detection","Gaussian21"
  ),
  
  compare_methods(
    "Detection","Polynomial5"
  )
)

PAIRED$P_Holm <- p.adjust(
  PAIRED$P_value,
  method="holm"
)

# ------------------------------------------------------------
# 19. Print results
# ------------------------------------------------------------

cat("\n========================================\n")
cat("F7: FUNCTIONAL RECOGNITION\n")
cat("========================================\n")

print(
  A_GAIN[
    order(
      A_GAIN$Condition,
      -A_GAIN$Accuracy_Winsor
    ),
  ],
  row.names=FALSE
)

cat("\n========================================\n")
cat("F7: MEAN ROBUST RECOGNITION\n")
cat("========================================\n")

print(
  A_AVERAGE,
  row.names=FALSE
)

cat("\n========================================\n")
cat("F7: DISTORTION DETECTION\n")
cat("========================================\n")

print(
  D_GAIN,
  row.names=FALSE
)

cat("\n========================================\n")
cat("F7: MEAN ROBUST DETECTION\n")
cat("========================================\n")

print(
  D_AVERAGE,
  row.names=FALSE
)

cat("\n========================================\n")
cat("F7: PRIMARY PAIRED COMPARISONS\n")
cat("========================================\n")

print(
  PAIRED,
  row.names=FALSE
)

WALL_TIME <- difftime(
  Sys.time(),
  START,
  units="mins"
)

cat("\nWall time:\n")
print(WALL_TIME)

# ------------------------------------------------------------
# 20. Save results
# ------------------------------------------------------------

saveRDS(
  list(
    config=CFG,
    signature=signature,
    recognition=A_RESULTS,
    recognition_gain=A_GAIN,
    recognition_average=A_AVERAGE,
    detection=D_RESULTS,
    detection_detail=D_DETAIL,
    detection_gain=D_GAIN,
    detection_average=D_AVERAGE,
    recognition_correct=A_CORRECT,
    detection_correct=D_CORRECT,
    paired=PAIRED,
    wall_time=WALL_TIME,
    session=sessionInfo()
  ),
  
  "PowerScan_F7_results.rds"
)

write.csv(
  A_GAIN,
  "PowerScan_F7_recognition.csv",
  row.names=FALSE
)

write.csv(
  A_AVERAGE,
  "PowerScan_F7_recognition_average.csv",
  row.names=FALSE
)

write.csv(
  D_GAIN,
  "PowerScan_F7_detection.csv",
  row.names=FALSE
)

write.csv(
  D_AVERAGE,
  "PowerScan_F7_detection_average.csv",
  row.names=FALSE
)

write.csv(
  PAIRED,
  "PowerScan_F7_paired.csv",
  row.names=FALSE
)

cat("\nF7 COMPLETE\n")