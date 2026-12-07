# ============================================================
# PowerScan H1
# Supervised empirical validation on UCI hydraulic data
# ============================================================

CFG <- list(
  seed = 9081L,
  workers = 4L,
  outer_folds = 4L,
  inner_folds = 3L,
  fractions = c(.1, .2, .4, .6, .8, 1),
  n = 600L,
  trees = 200L,
  spline_max_obs = 50000L,
  data = "hydraulic.zip"
)

START <- Sys.time()

PACKAGES <- c(
  "data.table",
  "glmnet",
  "ranger",
  "e1071",
  "FNN"
)

missing <- PACKAGES[
  !vapply(
    PACKAGES,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing)) {
  install.packages(missing)
}

set.seed(CFG$seed)

# ============================================================
# 1. DOWNLOAD AND READ DATA
# ============================================================

URL <- paste0(
  "https://archive.ics.uci.edu/static/public/",
  "447/condition+monitoring+of+hydraulic+systems.zip"
)

if (!file.exists(CFG$data)) {
  
  options(timeout = 600)
  
  download.file(
    URL,
    CFG$data,
    mode = "wb"
  )
}

read_data <- function(path) {
  
  required <- c(
    "PS1.txt",
    "FS1.txt",
    "profile.txt"
  )
  
  root <- tempfile("hydraulic_")
  dir.create(root)
  
  on.exit(
    unlink(root, recursive = TRUE)
  )
  
  extract_zip <- function(path) {
    
    members <- unzip(
      path,
      list = TRUE
    )$Name
    
    selected <- members[
      basename(members) %in% required |
        grepl("\\.zip$", members, ignore.case = TRUE)
    ]
    
    if (!length(selected)) {
      return(invisible(NULL))
    }
    
    unzip(
      path,
      files = selected,
      exdir = root
    )
    
    nested <- file.path(
      root,
      selected[
        grepl(
          "\\.zip$",
          selected,
          ignore.case = TRUE
        )
      ]
    )
    
    for (z in nested) {
      extract_zip(z)
    }
  }
  
  if (dir.exists(path)) {
    
    folder <- path
    
  } else {
    
    extract_zip(path)
    folder <- root
  }
  
  read_one <- function(name) {
    
    candidates <- list.files(
      folder,
      recursive = TRUE,
      full.names = TRUE
    )
    
    candidates <- candidates[
      basename(candidates) == name
    ]
    
    if (!length(candidates)) {
      stop("Missing file: ", name)
    }
    
    as.matrix(
      data.table::fread(
        candidates[1],
        header = FALSE,
        showProgress = FALSE
      )
    )
  }
  
  pressure <- read_one("PS1.txt")
  flow <- read_one("FS1.txt")
  profile <- read_one("profile.txt")
  
  stopifnot(
    nrow(pressure) == nrow(flow),
    nrow(flow) == nrow(profile),
    ncol(pressure) == 10*ncol(flow)
  )
  
  # Convert pressure from 100 Hz to 10 Hz.
  # Average each consecutive block of ten observations.
  
  X <- matrix(
    0,
    nrow = nrow(flow),
    ncol = ncol(flow)
  )
  
  for (j in 1:10) {
    
    X <- X +
      pressure[
        ,
        seq(j, ncol(pressure), by = 10),
        drop = FALSE
      ]/10
  }
  
  list(
    X = X,
    Y = flow,
    profile = profile
  )
}

DATA <- read_data(CFG$data)

X <- DATA$X
Y <- DATA$Y
L <- DATA$profile

rm(DATA)
gc()

valid <- (
  L[,5] == 0 &
    rowSums(!is.finite(X)) == 0 &
    rowSums(!is.finite(Y)) == 0 &
    rowSums(X <= 0) == 0
)

X <- X[valid,,drop = FALSE]
Y <- Y[valid,,drop = FALSE]
L <- L[valid,,drop = FALSE]

# Binary target:
# 0 = no pump leakage
# 1 = weak or severe pump leakage

TARGET <- as.integer(L[,3] > 0)

# Hold out complete nuisance-condition combinations.
# Cooler, valve and accumulator conditions.

GROUP <- apply(
  L[,c(1,2,4),drop = FALSE],
  1,
  paste,
  collapse = ":"
)

stopifnot(CFG$n <= ncol(X))

ix <- round(
  seq(
    1,
    ncol(X),
    length.out = CFG$n
  )
)

X <- X[,ix,drop = FALSE]
Y <- Y[,ix,drop = FALSE]

cat("\nDATA SUMMARY\n")

cat("Cycles:", nrow(X), "\n")
cat("Observations per cycle:", ncol(X), "\n")
cat("Operating groups:", length(unique(GROUP)), "\n")

print(table(TARGET))

# ============================================================
# 2. STATISTICAL FEATURE UTILITIES
# ============================================================

sd0 <- function(x) {
  sqrt(mean((x-mean(x))^2))
}

unit <- function(z) {
  
  z <- as.matrix(z)
  
  z <- sweep(
    z, 2, colMeans(z), "-"
  )
  
  norms <- sqrt(colSums(z^2))
  
  norms[norms < 1e-14] <- 1
  
  sweep(z, 2, norms, "/")
}

power_basis <- function(x, powers) {
  
  lx <- log(x)
  lx <- lx-mean(lx)
  
  vapply(
    powers,
    function(p) {
      
      if (p == 0) {
        lx
      } else {
        sign(p)*exp(p*lx)
      }
    },
    numeric(length(x))
  )
}

quant <- function(x, p) {
  
  unname(
    quantile(
      x,
      probs = p,
      names = FALSE
    )
  )
}

legendre <- function(z, degree = 5L) {
  
  P <- matrix(
    0,
    length(z),
    degree+1L
  )
  
  P[,1] <- 1
  P[,2] <- z
  
  for (k in 2:degree) {
    
    P[,k+1] <- (
      (2*k-1)*z*P[,k] -
        (k-1)*P[,k-1]
    )/k
  }
  
  P[,-1,drop = FALSE]
}

# ============================================================
# 3. POWERSCAN AND FIXED FEATURES
# ============================================================

raw_features <- function(x, y) {
  
  v <- unit(y)
  
  Z <- unit(
    power_basis(x, -11:11)
  )
  
  r <- as.numeric(
    crossprod(
      Z[,2:22,drop = FALSE],
      v
    )
  )
  
  ps3 <- vapply(
    1:21,
    function(i) {
      
      S <- svd(
        Z[,i:(i+2),drop = FALSE],
        nu = 3,
        nv = 0
      )
      
      if (max(S$d) < 1e-14) {
        return(0)
      }
      
      keep <- S$d > max(S$d)*1e-10
      
      sum(
        crossprod(
          S$u[,keep,drop = FALSE],
          v
        )^2
      )
    },
    numeric(1)
  )
  
  ps3 <- pmin(1, pmax(0, ps3))
  
  xc <- x-mean(x)
  yc <- y-mean(y)
  
  beta <- sum(xc*yc)/
    max(sum(xc^2), 1e-14)
  
  residual <- yc-beta*xc
  
  linear <- c(
    
    sum(unit(x)*unit(y)),
    
    sum(
      unit(rank(x))*unit(rank(y))
    ),
    
    beta,
    
    sd0(residual),
    
    mean(abs(residual))
  )
  
  marginal <- c(
    
    mean(x),
    sd0(x),
    quant(x, c(.1,.5,.9)),
    
    mean(y),
    sd0(y),
    quant(y, c(.1,.5,.9))
  )
  
  list(
    PS1_Signed = r,
    PS1_R2 = r^2,
    PS3_R2 = ps3,
    Linear_rank = linear,
    Marginal = marginal
  )
}

cat("\nExtracting PowerScan features...\n")

raw <- lapply(
  seq_len(nrow(X)),
  function(i) {
    
    raw_features(
      X[i,],
      Y[i,]
    )
  }
)

RAW <- setNames(
  
  lapply(
    names(raw[[1]]),
    function(name) {
      
      do.call(
        rbind,
        lapply(raw, `[[`, name)
      )
    }
  ),
  
  names(raw[[1]])
)

rm(raw)
gc()

# ============================================================
# 4. TRAINING-DEPENDENT REPRESENTATIONS
# ============================================================

make_meta <- function(tr) {
  
  healthy <- tr[TARGET[tr] == 0]
  
  if (length(healthy) < 2) {
    stop("Insufficient healthy training cycles")
  }
  
  x <- as.vector(
    t(X[healthy,,drop = FALSE])
  )
  
  y <- as.vector(
    t(Y[healthy,,drop = FALSE])
  )
  
  limits <- quant(x, c(.01,.99))
  
  lo <- limits[1]
  hi <- max(limits[2], lo+1e-8)
  
  # Limit spline-fitting cost.
  # Sampling is deterministic and training-only.
  
  if (length(x) > CFG$spline_max_obs) {
    
    i <- round(
      seq(
        1,
        length(x),
        length.out = CFG$spline_max_obs
      )
    )
    
    xs <- x[i]
    ys <- y[i]
    
  } else {
    
    xs <- x
    ys <- y
  }
  
  basis <- splines::ns(
    xs,
    df = 8
  )
  
  A <- cbind(1, basis)
  
  # Small fixed ridge penalty for stability.
  
  penalty <- diag(
    1e-6,
    ncol(A)
  )
  
  penalty[1,1] <- 0
  
  coefficients <- solve(
    crossprod(A)+penalty,
    crossprod(A, ys)
  )
  
  list(
    
    lo = lo,
    hi = hi,
    
    centers = seq(
      lo, hi,
      length.out = 21
    ),
    
    width = (hi-lo)/10,
    
    spline_basis = basis,
    
    spline_coef = coefficients
  )
}

dependent_features <- function(x,y,meta) {
  
  v <- unit(y)
  
  G <- exp(
    -0.5*(
      outer(
        x,
        meta$centers,
        "-"
      )/meta$width
    )^2
  )
  
  gaussian <- as.numeric(
    crossprod(unit(G),v)
  )
  
  z <- 2*(x-meta$lo)/
    (meta$hi-meta$lo)-1
  
  z <- pmax(-1,pmin(1,z))
  
  polynomial <- as.numeric(
    crossprod(
      unit(legendre(z,5)),
      v
    )
  )
  
  B <- cbind(
    
    1,
    
    predict(
      meta$spline_basis,
      newx = x
    )
  )
  
  residual <- y-as.numeric(
    B %*% meta$spline_coef
  )
  
  spline <- c(
    
    mean(residual),
    sd0(residual),
    mean(abs(residual)),
    
    sum(
      unit(x)*unit(residual)
    ),
    
    quant(residual,c(.1,.9))
  )
  
  list(
    Gaussian21 = gaussian,
    Legendre5 = polynomial,
    Reference_spline = spline
  )
}

METHODS <- c(
  
  "PS1_Signed",
  "PS1_R2",
  "PS3_R2",
  
  "Gaussian21",
  "Legendre5",
  "Linear_rank",
  "Reference_spline",
  "Marginal",
  
  "Marginal_PS1",
  "Marginal_Gaussian",
  "Marginal_Spline",
  
  "Marginal_Spline_PS1",
  "Marginal_Spline_Gaussian"
)

build_features <- function(tr, ev) {
  
  meta <- make_meta(tr)
  
  ids <- c(tr,ev)
  
  A <- lapply(
    RAW,
    function(z) {
      z[ids,,drop = FALSE]
    }
  )
  
  dep <- lapply(
    ids,
    function(i) {
      
      dependent_features(
        X[i,],
        Y[i,],
        meta
      )
    }
  )
  
  for (name in names(dep[[1]])) {
    
    A[[name]] <- do.call(
      rbind,
      lapply(dep, `[[`, name)
    )
  }
  
  # Combined representations
  
  A$Marginal_PS1 <- cbind(
    A$Marginal,
    A$PS1_Signed
  )
  
  A$Marginal_Gaussian <- cbind(
    A$Marginal,
    A$Gaussian21
  )
  
  A$Marginal_Spline <- cbind(
    A$Marginal,
    A$Reference_spline
  )
  
  A$Marginal_Spline_PS1 <- cbind(
    A$Marginal,
    A$Reference_spline,
    A$PS1_Signed
  )
  
  A$Marginal_Spline_Gaussian <- cbind(
    A$Marginal,
    A$Reference_spline,
    A$Gaussian21
  )
  
  ntr <- length(tr)
  
  list(
    
    train = lapply(
      A,
      function(z) {
        z[seq_len(ntr),,drop = FALSE]
      }
    ),
    
    test = lapply(
      A,
      function(z) {
        
        z[
          ntr+seq_along(ev),
          ,
          drop = FALSE
        ]
      }
    )
  )
}

# ============================================================
# 5. GROUP-HELD-OUT SPLITS
# ============================================================

group_folds <- function(ids,k,seed) {
  
  groups <- unique(GROUP[ids])
  
  if (length(groups) < k) {
    return(NULL)
  }
  
  counts <- table(GROUP[ids])
  
  for (attempt in 1:100) {
    
    set.seed(seed+attempt)
    
    ordered <- sample(groups)
    
    ordered <- ordered[
      order(
        -as.numeric(counts[ordered])
      )
    ]
    
    assignment <- setNames(
      integer(length(groups)),
      groups
    )
    
    loads <- rep(0,k)
    
    for (g in ordered) {
      
      candidates <- which(
        loads == min(loads)
      )
      
      f <- candidates[
        sample.int(length(candidates),1)
      ]
      
      assignment[g] <- f
      
      loads[f] <- loads[f]+counts[g]
    }
    
    folds <- lapply(
      seq_len(k),
      function(f) {
        
        ids[
          assignment[GROUP[ids]] == f
        ]
      }
    )
    
    ok <- all(
      vapply(
        folds,
        function(te) {
          
          tr <- setdiff(ids,te)
          
          length(unique(TARGET[te])) == 2 &&
            length(unique(TARGET[tr])) == 2
        },
        logical(1)
      )
    )
    
    if (ok) {
      return(folds)
    }
  }
  
  NULL
}

OUTER <- group_folds(
  seq_len(nrow(X)),
  CFG$outer_folds,
  CFG$seed
)

if (is.null(OUTER)) {
  stop("Unable to construct valid outer group folds")
}

# ============================================================
# 6. CLASSIFIER UTILITIES
# ============================================================

scale_pair <- function(a,b) {
  
  a <- as.matrix(a)
  b <- as.matrix(b)
  
  mu <- colMeans(a)
  
  s <- sqrt(
    colMeans(
      sweep(a,2,mu,"-")^2
    )
  )
  
  keep <- s >
    1e-10*pmax(1,abs(mu))
  
  if (!any(keep)) {
    stop("All training features are constant")
  }
  
  a <- a[,keep,drop = FALSE]
  b <- b[,keep,drop = FALSE]
  
  mu <- mu[keep]
  s <- s[keep]
  
  a <- sweep(
    sweep(a,2,mu,"-"),
    2,s,"/"
  )
  
  b <- sweep(
    sweep(b,2,mu,"-"),
    2,s,"/"
  )
  
  # glmnet requires at least two columns.
  
  if (ncol(a) == 1) {
    
    a <- cbind(a,0)
    b <- cbind(b,0)
  }
  
  colnames(a) <- paste0(
    "V",seq_len(ncol(a))
  )
  
  colnames(b) <- colnames(a)
  
  list(a = a,b = b)
}

GRID <- list(
  
  KNN = c(3,15),
  
  Logistic = c(.01,.1),
  
  SVM = c(1,10),
  
  RF = c(.5,1)
)

predict_model <- function(
    classifier, parameter,
    a, y, b, seed) {
  
  set.seed(seed)
  
  scaled <- scale_pair(a,b)
  
  a <- scaled$a
  b <- scaled$b
  
  if (classifier == "KNN") {
    
    k <- min(
      as.integer(parameter),
      nrow(a)
    )
    
    neighbours <- FNN::get.knnx(
      data = a,
      query = b,
      k = k
    )$nn.index
    
    return(
      
      rowMeans(
        matrix(
          y[neighbours],
          nrow = nrow(b)
        )
      )
    )
  }
  
  if (classifier == "Logistic") {
    
    fit <- glmnet::glmnet(
      
      x = a,
      y = y,
      
      family = "binomial",
      
      alpha = 0,
      
      lambda = c(
        parameter,
        parameter/2
      ),
      
      standardize = FALSE
    )
    
    return(
      as.numeric(
        predict(
          fit,
          newx = b,
          s = parameter,
          type = "response"
        )
      )
    )
  }
  
  yf <- factor(
    ifelse(y == 1, "fault", "normal"),
    levels = c("normal","fault")
  )
  
  if (classifier == "SVM") {
    
    fit <- e1071::svm(
      
      x = a,
      y = yf,
      
      kernel = "radial",
      
      cost = parameter,
      gamma = 1/ncol(a),
      
      scale = FALSE,
      probability = TRUE
    )
    
    pr <- predict(
      fit,
      b,
      probability = TRUE
    )
    
    return(
      as.numeric(
        attr(pr,"probabilities")[,"fault"]
      )
    )
  }
  
  if (classifier == "RF") {
    
    mtry <- if (parameter == .5) {
      
      max(
        1,
        floor(sqrt(ncol(a)))
      )
      
    } else {
      
      max(
        1,
        floor(ncol(a)/2)
      )
    }
    
    fit <- ranger::ranger(
      
      x = as.data.frame(a),
      y = yf,
      
      probability = TRUE,
      
      num.trees = CFG$trees,
      
      mtry = mtry,
      
      min.node.size = 5,
      
      num.threads = 1,
      
      seed = seed
    )
    
    return(
      as.numeric(
        predict(
          fit,
          data = as.data.frame(b),
          num.threads = 1
        )$predictions[,"fault"]
      )
    )
  }
  
  stop("Unknown classifier")
}

# ============================================================
# 7. PERFORMANCE METRICS
# ============================================================

auc <- function(y,p) {
  
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  
  if (n1 == 0 || n0 == 0) {
    return(NA_real_)
  }
  
  r <- rank(p,ties.method = "average")
  
  (
    sum(r[y == 1])-
      n1*(n1+1)/2
  )/(n1*n0)
}

metrics <- function(y,p,threshold) {
  
  predicted <- as.integer(
    p >= threshold
  )
  
  tpr <- mean(
    predicted[y == 1] == 1
  )
  
  fpr <- mean(
    predicted[y == 0] == 1
  )
  
  c(
    
    Accuracy = mean(predicted == y),
    
    BA = (1+tpr-fpr)/2,
    
    TPR = tpr,
    
    FPR = fpr,
    
    AUROC = auc(y,p)
  )
}

choose_threshold <- function(y,p) {
  
  candidates <- c(
    Inf,
    sort(unique(p),decreasing = TRUE),
    -Inf
  )
  
  score <- vapply(
    candidates,
    function(t) {
      
      metrics(y,p,t)["BA"]
    },
    numeric(1)
  )
  
  candidates[which.max(score)]
}

# ============================================================
# 8. NESTED GROUP CROSS-VALIDATION
# ============================================================

run_fold <- function(f) {
  
  test <- OUTER[[f]]
  
  development <- setdiff(
    seq_len(nrow(X)),
    test
  )
  
  stopifnot(
    !any(
      GROUP[test] %in%
        GROUP[development]
    )
  )
  
  set.seed(CFG$seed+1000*f)
  
  group_order <- sample(
    unique(GROUP[development])
  )
  
  total_groups <- length(group_order)
  
  RESULTS <- list()
  
  counter <- 0L
  
  for (fraction in CFG$fractions) {
    
    # Select complete operating groups, not
    # randomly selected individual cycles.
    #
    # Training sets are nested within each fold.
    
    requested <- max(
      3L,
      ceiling(fraction*total_groups)
    )
    
    requested <- min(
      requested,total_groups
    )
    
    inner <- NULL
    
    for (ng in requested:total_groups) {
      
      tr <- development[
        GROUP[development] %in%
          group_order[seq_len(ng)]
      ]
      
      k <- min(
        CFG$inner_folds,
        ng
      )
      
      inner <- group_folds(
        tr,
        k,
        CFG$seed+f*10000+ng
      )
      
      if (is.null(inner) && k > 2) {
        
        inner <- group_folds(
          tr,
          2,
          CFG$seed+f*10000+ng
        )
      }
      
      if (!is.null(inner)) {
        break
      }
    }
    
    if (is.null(inner)) {
      stop("Unable to construct inner folds")
    }
    
    # All learned feature dictionaries are
    # reconstructed inside each inner fold.
    
    INNER_DATA <- lapply(
      
      inner,
      
      function(va) {
        
        it <- setdiff(tr,va)
        
        stopifnot(
          !any(
            GROUP[it] %in% GROUP[va]
          )
        )
        
        list(
          
          y_train = TARGET[it],
          
          y_valid = TARGET[va],
          
          valid_position = match(va,tr),
          
          features = build_features(it,va)
        )
      }
    )
    
    FINAL_DATA <- build_features(
      tr,test
    )
    
    for (method in METHODS) {
      
      METHOD_ROWS <- list()
      
      for (classifier in names(GRID)) {
        
        parameters <- GRID[[classifier]]
        
        validation_auc <- rep(
          NA_real_,
          length(parameters)
        )
        
        OOF <- vector(
          "list",
          length(parameters)
        )
        
        # Tune hyperparameters using only
        # inner group-held-out predictions.
        
        for (j in seq_along(parameters)) {
          
          p <- rep(
            NA_real_,
            length(tr)
          )
          
          for (i in seq_along(INNER_DATA)) {
            
            D <- INNER_DATA[[i]]
            
            p[D$valid_position] <-
              predict_model(
                
                classifier,
                
                parameters[j],
                
                D$features$train[[method]],
                
                D$y_train,
                
                D$features$test[[method]],
                
                CFG$seed+f*1000+i
              )
          }
          
          stopifnot(all(is.finite(p)))
          
          validation_auc[j] <- auc(
            TARGET[tr],p
          )
          
          OOF[[j]] <- p
        }
        
        best <- which.max(
          validation_auc
        )
        
        parameter <- parameters[best]
        
        # Choose classification threshold
        # exclusively from training OOF predictions.
        
        threshold <- choose_threshold(
          TARGET[tr],
          OOF[[best]]
        )
        
        t0 <- proc.time()[["elapsed"]]
        
        prediction <- predict_model(
          
          classifier,
          parameter,
          
          FINAL_DATA$train[[method]],
          
          TARGET[tr],
          
          FINAL_DATA$test[[method]],
          
          CFG$seed+f*1000
        )
        
        elapsed <- proc.time()[["elapsed"]]-t0
        
        M <- metrics(
          
          TARGET[test],
          
          prediction,
          
          threshold
        )
        
        METHOD_ROWS[[classifier]] <- data.frame(
          
          Fold = f,
          
          Fraction = fraction,
          
          Actual_Group_Fraction =
            ng/total_groups,
          
          Actual_Cycle_Fraction =
            length(tr)/length(development),
          
          Training_Groups = ng,
          
          Training_Cycles = length(tr),
          
          Test_Cycles = length(test),
          
          Method = method,
          
          Classifier = classifier,
          
          Parameter = parameter,
          
          Threshold = threshold,
          
          Inner_AUROC =
            validation_auc[best],
          
          Accuracy = unname(M["Accuracy"]),
          
          BA = unname(M["BA"]),
          
          TPR = unname(M["TPR"]),
          
          FPR = unname(M["FPR"]),
          
          AUROC = unname(M["AUROC"]),
          
          Model_Fit_Predict_sec = elapsed
        )
      }
      
      A <- do.call(
        rbind,
        METHOD_ROWS
      )
      
      # Select the classifier using INNER
      # validation, never test performance.
      
      A$Selected <- FALSE
      
      A$Selected[
        which.max(A$Inner_AUROC)
      ] <- TRUE
      
      counter <- counter+1L
      
      RESULTS[[counter]] <- A
    }
    
    cat(
      
      "Fold:",f,
      
      "| Fraction:",fraction,
      
      "| Training groups:",ng,
      
      "| Training cycles:",length(tr),
      
      "| Test cycles:",length(test),
      
      "\n"
    )
  }
  
  do.call(rbind,RESULTS)
}

# ============================================================
# 9. PARALLEL EXECUTION
# ============================================================

cat("\nStarting H1 benchmark...\n")

cl <- parallel::makeCluster(
  CFG$workers,
  type = "PSOCK",
  outfile = ""
)

EXPORTS <- c(
  
  "CFG",
  "X",
  "Y",
  "TARGET",
  "GROUP",
  "RAW",
  "METHODS",
  "GRID",
  "OUTER",
  
  "sd0",
  "unit",
  "quant",
  "legendre",
  
  "make_meta",
  "dependent_features",
  "build_features",
  
  "group_folds",
  
  "scale_pair",
  "predict_model",
  
  "auc",
  "metrics",
  "choose_threshold",
  
  "run_fold"
)

parallel::clusterExport(
  cl,
  EXPORTS,
  envir = environment()
)

RESULTS <- tryCatch(
  
  parallel::parLapply(
    cl,
    seq_len(CFG$outer_folds),
    run_fold
  ),
  
  finally = parallel::stopCluster(cl)
)

RESULTS <- do.call(
  rbind,
  RESULTS
)

rownames(RESULTS) <- NULL

# ============================================================
# 10. SUMMARISE RESULTS
# ============================================================

SELECTED <- RESULTS[
  RESULTS$Selected,
]

PERFORMANCE_COLUMNS <- c(
  
  "Accuracy",
  "BA",
  "TPR",
  "FPR",
  "AUROC",
  "Training_Cycles",
  "Actual_Group_Fraction",
  "Actual_Cycle_Fraction",
  "Model_Fit_Predict_sec"
)

SUMMARY <- aggregate(
  
  SELECTED[,PERFORMANCE_COLUMNS],
  
  by = list(
    
    Fraction = SELECTED$Fraction,
    
    Method = SELECTED$Method
  ),
  
  FUN = mean
)

SUMMARY <- SUMMARY[
  order(
    SUMMARY$Fraction,
    -SUMMARY$AUROC
  ),
]

FULL <- SUMMARY[
  SUMMARY$Fraction == 1,
]

FULL <- FULL[
  order(-FULL$AUROC),
]

CLASSIFIER_SUMMARY <- aggregate(
  
  RESULTS[,PERFORMANCE_COLUMNS],
  
  by = list(
    
    Fraction = RESULTS$Fraction,
    
    Method = RESULTS$Method,
    
    Classifier = RESULTS$Classifier
  ),
  
  FUN = mean
)

# ============================================================
# 11. LEARNING CURVES
# ============================================================

LEARNING_AUC <- reshape(
  
  SUMMARY[,c(
    "Fraction",
    "Method",
    "AUROC"
  )],
  
  idvar = "Method",
  
  timevar = "Fraction",
  
  direction = "wide"
)

LEARNING_BA <- reshape(
  
  SUMMARY[,c(
    "Fraction",
    "Method",
    "BA"
  )],
  
  idvar = "Method",
  
  timevar = "Fraction",
  
  direction = "wide"
)

LEARNING_AUC$Gain_10_to_100 <- (
  
  LEARNING_AUC[["AUROC.1"]]-
    
    LEARNING_AUC[["AUROC.0.1"]]
)

LEARNING_BA$Gain_10_to_100 <- (
  
  LEARNING_BA[["BA.1"]]-
    
    LEARNING_BA[["BA.0.1"]]
)

# ============================================================
# 12. INCREMENTAL INFORMATION
# ============================================================

compare_methods <- function(
    baseline, augmented) {
  
  A <- SELECTED[
    SELECTED$Method == baseline &
      SELECTED$Fraction == 1,
  ]
  
  B <- SELECTED[
    SELECTED$Method == augmented &
      SELECTED$Fraction == 1,
  ]
  
  P <- merge(
    
    A[,c("Fold","BA","AUROC")],
    
    B[,c("Fold","BA","AUROC")],
    
    by = "Fold",
    
    suffixes = c(".base",".aug")
  )
  
  delta_ba <- P$BA.aug-P$BA.base
  
  delta_auc <- P$AUROC.aug-P$AUROC.base
  
  data.frame(
    
    Baseline = baseline,
    
    Augmented = augmented,
    
    Baseline_BA = mean(P$BA.base),
    
    Augmented_BA = mean(P$BA.aug),
    
    BA_Gain_pp = 100*mean(delta_ba),
    
    Baseline_AUROC = mean(P$AUROC.base),
    
    Augmented_AUROC = mean(P$AUROC.aug),
    
    AUROC_Gain = mean(delta_auc),
    
    BA_Folds_Won = sum(delta_ba > 0),
    
    AUROC_Folds_Won = sum(delta_auc > 0),
    
    Total_Folds = nrow(P)
  )
}

INCREMENTAL <- rbind(
  
  compare_methods(
    "Marginal",
    "Marginal_PS1"
  ),
  
  compare_methods(
    "Marginal",
    "Marginal_Gaussian"
  ),
  
  compare_methods(
    "Marginal",
    "Marginal_Spline"
  ),
  
  compare_methods(
    "Marginal_Spline",
    "Marginal_Spline_PS1"
  ),
  
  compare_methods(
    "Marginal_Spline",
    "Marginal_Spline_Gaussian"
  ),
  
  compare_methods(
    "Marginal_Gaussian",
    "Marginal_PS1"
  )
)

# ============================================================
# 13. SAVE OUTPUTS
# ============================================================

WALL_TIME <- difftime(
  Sys.time(),
  START,
  units = "mins"
)

H1 <- list(
  
  config = CFG,
  
  results = RESULTS,
  
  selected = SELECTED,
  
  summary = SUMMARY,
  
  full = FULL,
  
  classifier_summary = CLASSIFIER_SUMMARY,
  
  learning_auc = LEARNING_AUC,
  
  learning_ba = LEARNING_BA,
  
  incremental = INCREMENTAL,
  
  outer_folds = OUTER,
  
  groups = GROUP,
  
  target = TARGET,
  
  wall_time = WALL_TIME,
  
  session = sessionInfo()
)

saveRDS(
  H1,
  "PowerScan_H1_results.rds"
)

OUTPUTS <- list(
  
  metrics = RESULTS,
  
  selected = SELECTED,
  
  summary = SUMMARY,
  
  full = FULL,
  
  classifier_summary = CLASSIFIER_SUMMARY,
  
  learning_auc = LEARNING_AUC,
  
  learning_ba = LEARNING_BA,
  
  incremental = INCREMENTAL
)

for (name in names(OUTPUTS)) {
  
  write.csv(
    
    OUTPUTS[[name]],
    
    paste0(
      "PowerScan_H1_",
      name,
      ".csv"
    ),
    
    row.names = FALSE
  )
}

# ============================================================
# 14. PRINT IMPORTANT RESULTS
# ============================================================

cat("\n========================================\n")
cat("H1.1 FULL TRAINING PERFORMANCE\n")
cat("========================================\n")

print(
  
  FULL[,c(
    "Method",
    "Accuracy",
    "BA",
    "TPR",
    "FPR",
    "AUROC"
  )],
  
  row.names = FALSE,
  
  digits = 5
)

cat("\n========================================\n")
cat("H1.2 AUROC LEARNING CURVES\n")
cat("========================================\n")

print(
  LEARNING_AUC,
  row.names = FALSE,
  digits = 5
)

cat("\n========================================\n")
cat("H1.2 BALANCED ACCURACY LEARNING CURVES\n")
cat("========================================\n")

print(
  LEARNING_BA,
  row.names = FALSE,
  digits = 5
)

cat("\n========================================\n")
cat("H1.3 INCREMENTAL INFORMATION\n")
cat("========================================\n")

print(
  INCREMENTAL,
  row.names = FALSE,
  digits = 5
)

cat("\nTotal runtime:\n")

print(WALL_TIME)

cat("\nH1 COMPLETE\n")




H1 <- readRDS("PowerScan_H1_results.rds")

print(H1$full)
print(H1$learning_auc)
print(H1$learning_ba)
print(H1$incremental)
print(H1$wall_time)