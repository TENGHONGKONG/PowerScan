# ============================================================
# PowerScan G1
# Mathematical and information structure
# ============================================================

CFG <- list(
  seed = 9071L,
  n = 2048L,
  powers = -10:10,
  steps = c(1, 0.5, 0.25),
  terms = c(1, 3, 5, 7, 9),
  tolerance = 1e-10,
  noise = c(0, 0.25, 0.5, 1, 2, 4),
  repetitions = 200L,
  equations_per_family = 20L
)

set.seed(CFG$seed)

START <- Sys.time()

# ------------------------------------------------------------
# 1. Mathematical utilities
# ------------------------------------------------------------

sd0 <- function(x) {
  sqrt(mean((x-mean(x))^2))
}

zscore <- function(x) {
  
  s <- sd0(x)
  
  if (!is.finite(s) || s < 1e-14) {
    return(rep(0,length(x)))
  }
  
  (x-mean(x))/s
}

standardise <- function(Z) {
  
  Z <- as.matrix(Z)
  
  Z <- sweep(Z,2,colMeans(Z),"-")
  
  s <- sqrt(colMeans(Z^2))
  
  s[!is.finite(s) | s < 1e-14] <- 1
  
  sweep(Z,2,s,"/")
}

power_transform <- function(x,p) {
  
  if (p == 0) {
    
    log(x)
    
  } else {
    
    expm1(p*log(x))/p
    
  }
}

power_dictionary <- function(x,powers) {
  
  vapply(
    powers,
    function(p) power_transform(x,p),
    numeric(length(x))
  )
}

signed_scan <- function(x,y,powers) {
  
  Z <- standardise(
    power_dictionary(x,powers)
  )
  
  Y <- standardise(y)
  
  crossprod(Z,Y)/length(x)
}

orthogonal_basis <- function(
    Z,tol=CFG$tolerance) {
  
  Z <- standardise(Z)
  
  S <- svd(
    Z,
    nu=min(dim(Z)),
    nv=0
  )
  
  keep <- which(
    S$d > max(S$d)*tol
  )
  
  S$u[,keep,drop=FALSE]
}

make_local_bases <- function(
    x,powers,k,h=1) {
  
  offsets <- seq(
    -(k-1)/2,
    (k-1)/2
  )*h
  
  lapply(
    powers,
    function(p) {
      
      orthogonal_basis(
        power_dictionary(x,p+offsets)
      )
    }
  )
}

scan_from_bases <- function(Y,bases) {
  
  Y <- standardise(Y)
  
  n <- nrow(Y)
  
  ans <- vapply(
    bases,
    function(Q) {
      
      colSums(
        crossprod(Q,Y)^2
      )/n
      
    },
    numeric(ncol(Y))
  )
  
  matrix(
    ans,
    nrow=ncol(Y),
    ncol=length(bases)
  )
}

multiple_scan <- function(
    x,y,powers,k) {
  
  Q <- make_local_bases(
    x,powers,k
  )
  
  scan_from_bases(y,Q)
}

rms <- function(x) {
  sqrt(mean(x^2))
}

legendre_basis <- function(u,degree) {
  
  z <- 2*u-1
  
  P <- matrix(
    0,
    nrow=length(z),
    ncol=degree+1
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
    0,1,length.out=21
  )
  
  exp(
    -0.5*
      (outer(u,centres,"-")/0.1)^2
  )
}

# Deterministic approximation to X ~ U(0.5,6)

u <- (
  seq_len(CFG$n)-0.5
)/CFG$n

x <- 0.5+5.5*u

powers <- CFG$powers

# ============================================================
# G1.1: INVARIANCE
# ============================================================

cat("\n========================================\n")
cat("G1.1: INVARIANCE\n")
cat("========================================\n")

y <- sin(2*x)+0.3*x+
  rnorm(length(x),sd=0.5)

base_signed <- as.numeric(
  signed_scan(x,y,powers)
)

base_R2 <- base_signed^2

base_PS3 <- multiple_scan(
  x,y,powers,3
)

invariance_case <- function(
    name,x_new,y_new,
    expected_sign=1) {
  
  r <- as.numeric(
    signed_scan(
      x_new,y_new,powers
    )
  )
  
  ps3 <- multiple_scan(
    x_new,y_new,powers,3
  )
  
  data.frame(
    Transformation=name,
    
    Signed_Max_Error=max(
      abs(
        r-expected_sign*base_signed
      )
    ),
    
    R2_Max_Error=max(
      abs(r^2-base_R2)
    ),
    
    PS3_Max_Error=max(
      abs(ps3-base_PS3)
    )
  )
}

INVARIANCE <- rbind(
  
  invariance_case(
    "X multiplied by 3",
    3*x,y
  ),
  
  invariance_case(
    "Y multiplied by 5",
    x,5*y
  ),
  
  invariance_case(
    "Y shifted by 100",
    x,y+100
  ),
  
  invariance_case(
    "Y multiplied by -2",
    x,-2*y,
    expected_sign=-1
  ),
  
  invariance_case(
    "X multiplied and Y affine",
    4*x,7-3*y,
    expected_sign=-1
  ),
  
  invariance_case(
    "X shifted by 2",
    x+2,y
  )
)

print(INVARIANCE,row.names=FALSE)

# ============================================================
# G1.2: DICTIONARY REDUNDANCY
# ============================================================

cat("\n========================================\n")
cat("G1.2: DICTIONARY REDUNDANCY\n")
cat("========================================\n")

dictionary_summary <- function(
    Z,name) {
  
  Z <- standardise(Z)
  
  n <- nrow(Z)
  K <- ncol(Z)
  
  G <- crossprod(Z)/n
  
  # Using singular values avoids negative
  # eigenvalues caused by floating-point error.
  
  singular <- svd(
    Z/sqrt(n),
    nu=0,nv=0
  )$d
  
  lambda <- singular^2
  
  weights <- lambda/sum(lambda)
  
  positive <- weights[weights>0]
  
  participation <- (
    sum(lambda)^2
  )/sum(lambda^2)
  
  entropy_rank <- exp(
    -sum(positive*log(positive))
  )
  
  cumulative <- cumsum(weights)
  
  numerical_rank <- sum(
    singular >
      max(singular)*CFG$tolerance
  )
  
  adjacent <- G[
    cbind(
      seq_len(K-1),
      seq_len(K-1)+1
    )
  ]
  
  summary <- data.frame(
    Dictionary=name,
    Dimensions=K,
    
    Participation_Ratio=participation,
    
    Entropy_Rank=entropy_rank,
    
    Numerical_Rank=numerical_rank,
    
    Dimensions_95pct=which(
      cumulative>=0.95
    )[1],
    
    Dimensions_99pct=which(
      cumulative>=0.99
    )[1],
    
    First_Eigenvalue_Share=
      100*weights[1],
    
    Mean_Abs_Adjacent_Correlation=
      mean(abs(adjacent)),
    
    Mean_Abs_OffDiagonal_Correlation=
      mean(abs(G[upper.tri(G)]))
  )
  
  list(
    summary=summary,
    Gram=G,
    eigenvalues=lambda,
    explained_share=weights,
    cumulative_share=cumulative
  )
}

DICTIONARIES <- list()

for (step in CFG$steps) {
  
  name <- paste0("PowerScan_",step)
  
  DICTIONARIES[[name]] <-
    dictionary_summary(
      
      power_dictionary(
        x,seq(-10,10,by=step)
      ),
      
      name
    )
}

DICTIONARIES[["Gaussian21"]] <-
  dictionary_summary(
    gaussian_basis(u),
    "Gaussian21"
  )

DICTIONARIES[["Legendre21"]] <-
  dictionary_summary(
    legendre_basis(u,21),
    "Legendre21"
  )

REDUNDANCY <- do.call(
  rbind,
  lapply(
    DICTIONARIES,
    function(v) v$summary
  )
)

print(
  REDUNDANCY,
  row.names=FALSE,
  digits=6
)

# Complete eigenvalue spectra

SPECTRUM <- do.call(
  rbind,
  lapply(
    names(DICTIONARIES),
    function(name) {
      
      d <- DICTIONARIES[[name]]
      
      data.frame(
        Dictionary=name,
        Component=seq_along(
          d$eigenvalues
        ),
        Eigenvalue=d$eigenvalues,
        Share=d$explained_share,
        Cumulative=d$cumulative_share
      )
    }
  )
)

# ============================================================
# G1.3: NON-IDENTIFIABILITY
# ============================================================

cat("\n========================================\n")
cat("G1.3: NON-IDENTIFIABILITY\n")
cat("========================================\n")

# Extended dictionary contains every power
# used by PS1, PS3, PS5, PS7 and PS9.

extended_powers <- -14:14

Z <- standardise(
  power_dictionary(
    x,extended_powers
  )
)

Q <- orthogonal_basis(Z)

orthogonal_component <- function(h,Q) {
  
  h <- h-mean(h)
  
  # Repeated projection improves
  # numerical orthogonality.
  
  for (i in 1:2) {
    
    h <- h-as.numeric(
      Q %*% crossprod(Q,h)
    )
    
    h <- h-mean(h)
  }
  
  zscore(h)
}

# Construct deterministic functions whose
# correlations with the dictionary are zero
# up to numerical precision.

h <- orthogonal_component(
  sin(24*pi*u),
  Q
)

Q_extended <- cbind(
  Q,h/sqrt(length(h))
)

g <- orthogonal_component(
  cos(34*pi*u),
  Q_extended
)

f <- zscore(x)

# Distinct deterministic functions

Y1 <- h
Y2 <- g

# Distinct deterministic functions sharing
# an identical visible dictionary component

Y3 <- f+h
Y4 <- f+g

Y_nonid <- cbind(
  Y1,Y2,Y3,Y4
)

colnames(Y_nonid) <- c(
  "Invisible_h",
  "Invisible_g",
  "Shared_plus_h",
  "Shared_plus_g"
)

R_nonid <- signed_scan(
  x,Y_nonid,powers
)

# Projection onto the complete dictionary.

projection_R2 <- colSums(
  crossprod(
    Q,standardise(Y_nonid)
  )^2
)/length(x)

NONIDENTIFIABILITY <- data.frame(
  Function=colnames(Y_nonid),
  
  SD=apply(Y_nonid,2,sd0),
  
  Maximum_Abs_PS1_Correlation=
    apply(abs(R_nonid),2,max),
  
  Mean_PS1_R2=
    colMeans(R_nonid^2),
  
  Maximum_PS1_R2=
    apply(R_nonid^2,2,max),
  
  Full_Dictionary_Projection_R2=
    projection_R2
)

print(
  NONIDENTIFIABILITY,
  row.names=FALSE,
  digits=8
)

NONID_PAIRS <- data.frame(
  
  Pair=c(
    "Invisible_h_vs_g",
    "Shared_h_vs_g"
  ),
  
  Response_Correlation=c(
    cor(Y1,Y2),
    cor(Y3,Y4)
  ),
  
  Response_RMS_Difference=c(
    rms(Y1-Y2),
    rms(Y3-Y4)
  ),
  
  Signed_Fingerprint_Max_Difference=c(
    
    max(abs(
      R_nonid[,1]-R_nonid[,2]
    )),
    
    max(abs(
      R_nonid[,3]-R_nonid[,4]
    ))
  )
)

print(
  NONID_PAIRS,
  row.names=FALSE,
  digits=8
)

NONID_MULTIPLE <- do.call(
  rbind,
  lapply(
    CFG$terms,
    function(k) {
      
      P <- multiple_scan(
        x,Y_nonid,powers,k
      )
      
      data.frame(
        Terms=k,
        
        Invisible_Max_R2=
          max(P[1:2,]),
        
        Invisible_Pair_Max_Difference=
          max(abs(P[1,]-P[2,])),
        
        Shared_Pair_Max_Difference=
          max(abs(P[3,]-P[4,]))
      )
    }
  )
)

print(
  NONID_MULTIPLE,
  row.names=FALSE,
  digits=8
)

# ============================================================
# G1.4: SIGNAL-TO-NOISE ATTENUATION
# ============================================================

cat("\n========================================\n")
cat("G1.4: SIGNAL-TO-NOISE ATTENUATION\n")
cat("========================================\n")

signal <- zscore(
  sin(2*x)+0.3*x
)

signal_r <- as.numeric(
  signed_scan(
    x,signal,powers
  )
)

# Same noise draws across noise levels.

E <- matrix(
  rnorm(
    CFG$n*CFG$repetitions
  ),
  nrow=CFG$n
)

SIGNAL_RESULTS <- list()
SIGNAL_PROFILES <- list()

for (i in seq_along(CFG$noise)) {
  
  sigma <- CFG$noise[i]
  
  # Population theoretical attenuation.
  
  attenuation <- 1/sqrt(1+sigma^2)
  
  theoretical <- signal_r*attenuation
  
  Y <- matrix(
    signal,
    nrow=CFG$n,
    ncol=CFG$repetitions
  )+sigma*E
  
  empirical <- signed_scan(
    x,Y,powers
  )
  
  empirical_mean <- rowMeans(
    empirical
  )
  
  SIGNAL_RESULTS[[i]] <- data.frame(
    
    Noise_SD=sigma,
    
    Theoretical_Attenuation=
      attenuation,
    
    Theoretical_Signal_Fraction=
      1/(1+sigma^2),
    
    Theoretical_Max_R2=
      max(theoretical^2),
    
    Empirical_Mean_Max_R2=
      mean(
        apply(empirical^2,2,max)
      ),
    
    Profile_RMSE=
      rms(
        empirical_mean-theoretical
      ),
    
    Mean_Profile_Shape_Correlation=
      mean(
        apply(
          empirical,2,
          function(r) cor(r,signal_r)
        )
      )
  )
  
  SIGNAL_PROFILES[[i]] <- data.frame(
    Noise_SD=sigma,
    Power=powers,
    Theoretical=theoretical,
    Empirical_Mean=empirical_mean,
    Empirical_SD=apply(
      empirical,1,sd
    )
  )
}

SIGNAL_ATTENUATION <- do.call(
  rbind,SIGNAL_RESULTS
)

SIGNAL_PROFILES <- do.call(
  rbind,SIGNAL_PROFILES
)

print(
  SIGNAL_ATTENUATION,
  row.names=FALSE,
  digits=6
)

# ============================================================
# G1.5: DISTRIBUTION DEPENDENCE
# ============================================================

cat("\n========================================\n")
cat("G1.5: DISTRIBUTION DEPENDENCE\n")
cat("========================================\n")

# Fixed underlying regression function.
# Only the distribution of X changes.

fixed_function <- function(x) {
  sin(2*x)+0.3*x
}

distributions <- list(
  
  Uniform=u,
  
  Beta_2_5=qbeta(u,2,5),
  
  Beta_5_2=qbeta(u,5,2),
  
  Truncated_Exponential=
    -log(
      1-u*(1-exp(-3))
    )/3,
  
  Truncated_Normal=qnorm(
    pnorm(0,0.5,0.2)+
      u*(
        pnorm(1,0.5,0.2)-
          pnorm(0,0.5,0.2)
      ),
    mean=0.5,
    sd=0.2
  )
)

uniform_r <- as.numeric(
  signed_scan(
    x,fixed_function(x),powers
  )
)

DISTRIBUTION_RESULTS <- list()
DISTRIBUTION_PROFILES <- list()

sigma <- 0.5

for (name in names(distributions)) {
  
  xd <- 0.5+5.5*
    distributions[[name]]
  
  m <- fixed_function(xd)
  
  s <- sd0(m)
  
  r <- as.numeric(
    signed_scan(xd,m,powers)
  )
  
  # Population fingerprint under fixed
  # absolute independent noise.
  
  r_noisy <- r*s/
    sqrt(s^2+sigma^2)
  
  # Constant signal-to-noise ratio:
  # isolates distribution-induced shape changes.
  
  r_equal_SNR <- r/
    sqrt(1+sigma^2)
  
  DISTRIBUTION_RESULTS[[name]] <-
    data.frame(
      
      Distribution=name,
      
      Signal_SD=s,
      
      Signal_Fraction=
        s^2/(s^2+sigma^2),
      
      Noiseless_Profile_Drift=
        rms(r-uniform_r),
      
      Noiseless_Profile_Correlation=
        cor(r,uniform_r),
      
      Noiseless_Max_R2=
        max(r^2),
      
      Fixed_Noise_Max_R2=
        max(r_noisy^2),
      
      Equal_SNR_Max_R2=
        max(r_equal_SNR^2)
    )
  
  DISTRIBUTION_PROFILES[[name]] <-
    data.frame(
      
      Distribution=name,
      Power=powers,
      
      Noiseless=r,
      
      Fixed_Noise=r_noisy,
      
      Equal_SNR=r_equal_SNR
    )
}

DISTRIBUTION <- do.call(
  rbind,DISTRIBUTION_RESULTS
)

DISTRIBUTION_PROFILES <- do.call(
  rbind,DISTRIBUTION_PROFILES
)

print(
  DISTRIBUTION,
  row.names=FALSE,
  digits=6
)

# ============================================================
# G1.6: REGRESSION SATURATION
# ============================================================

cat("\n========================================\n")
cat("G1.6: REGRESSION SATURATION\n")
cat("========================================\n")

FAMILIES <- c(
  "Linear",
  "Quadratic",
  "Logarithmic",
  "Inverse",
  "Sinusoidal"
)

make_function <- function(family,x) {
  
  a <- runif(1,-3,3)
  b <- runif(1,0.1,2)
  phase <- runif(1,0,2*pi)
  
  f <- switch(
    
    family,
    
    Linear=x,
    
    Quadratic=(x-a)^2,
    
    Logarithmic=log(x+b),
    
    Inverse=1/(x+b),
    
    Sinusoidal=sin(
      runif(1,0.5,5)*x+phase
    )
  )
  
  zscore(f)
}

labels <- rep(
  FAMILIES,
  each=CFG$equations_per_family
)

Y_clean <- vapply(
  labels,
  function(family) {
    
    make_function(family,x)
  },
  numeric(length(x))
)

E_saturation <- matrix(
  rnorm(length(Y_clean)),
  nrow=nrow(Y_clean)
)

# Cache local orthogonal bases.
# Reuse across every simulated function.

LOCAL_BASES <- setNames(
  
  lapply(
    CFG$terms,
    function(k) {
      
      make_local_bases(
        x,powers,k
      )
    }
  ),
  
  as.character(CFG$terms)
)

separation_metrics <- function(
    P,labels) {
  
  D <- as.matrix(
    dist(P)
  )/sqrt(ncol(P))
  
  same <- outer(
    labels,labels,"=="
  )
  
  upper <- upper.tri(D)
  
  within <- sqrt(
    mean(D[upper & same]^2)
  )
  
  between <- sqrt(
    mean(D[upper & !same]^2)
  )
  
  c(
    Within_RMS=within,
    Between_RMS=between,
    Separation_Ratio=
      between/max(within,1e-12)
  )
}

SATURATION_RESULTS <- list()
SATURATION_PROFILES <- list()
SATURATION_FAMILY <- list()

counter <- 0L

for (sigma in c(0,0.5,1)) {
  
  Y <- Y_clean+
    sigma*E_saturation
  
  previous <- NULL
  
  for (k in CFG$terms) {
    
    P <- scan_from_bases(
      Y,
      LOCAL_BASES[[
        as.character(k)
      ]]
    )
    
    separation <- separation_metrics(
      P,labels
    )
    
    delta <- if (is.null(previous)) {
      
      NA_real_
      
    } else {
      
      P-previous
    }
    
    counter <- counter+1L
    
    SATURATION_RESULTS[[counter]] <-
      data.frame(
        
        Noise_SD=sigma,
        
        Terms=k,
        
        Mean_R2=mean(P),
        
        Mean_Max_R2=mean(
          apply(P,1,max)
        ),
        
        Mean_Min_R2=mean(
          apply(P,1,min)
        ),
        
        Mean_Profile_SD=mean(
          apply(P,1,sd)
        ),
        
        Near_Saturation_Pct=
          100*mean(P>=0.99),
        
        Mean_Increment=
          mean(delta),
        
        Minimum_Increment=
          min(delta),
        
        Nesting_Violations=
          if (is.null(previous)) {
            NA_integer_
          } else {
            sum(delta < -1e-8)
          },
        
        Within_RMS=
          separation["Within_RMS"],
        
        Between_RMS=
          separation["Between_RMS"],
        
        Separation_Ratio=
          separation["Separation_Ratio"],
        
        row.names=NULL
      )
    
    SATURATION_FAMILY[[counter]] <-
      do.call(
        rbind,
        lapply(
          FAMILIES,
          function(family) {
            
            A <- P[
              labels==family,
              ,drop=FALSE
            ]
            
            data.frame(
              Family=family,
              Noise_SD=sigma,
              Terms=k,
              Mean_R2=mean(A),
              Mean_Max_R2=mean(
                apply(A,1,max)
              ),
              Mean_Profile_SD=mean(
                apply(A,1,sd)
              )
            )
          }
        )
      )
    
    key <- paste(
      sigma,k,sep="__"
    )
    
    SATURATION_PROFILES[[key]] <- P
    
    previous <- P
  }
}

SATURATION <- do.call(
  rbind,SATURATION_RESULTS
)

SATURATION_FAMILY <- do.call(
  rbind,SATURATION_FAMILY
)

print(
  SATURATION,
  row.names=FALSE,
  digits=6
)

cat("\nSaturation by functional family:\n")

print(
  SATURATION_FAMILY,
  row.names=FALSE,
  digits=5
)

# ============================================================
# G1.7: EXTREME PREDICTOR SENSITIVITY
# ============================================================

cat("\n========================================\n")
cat("G1.7: EXTREME PREDICTOR SENSITIVITY\n")
cat("========================================\n")

# Replace a single predictor observation.
# Keep its original response unchanged.

y <- zscore(
  sin(2*x)+0.3*x
)+rnorm(length(x),sd=0.5)

outlier_index <- which.min(
  abs(x-3.25)
)

transformations <- list(
  
  Power_1=function(x) {
    power_transform(x,1)
  },
  
  Power_5=function(x) {
    power_transform(x,5)
  },
  
  Power_10=function(x) {
    power_transform(x,10)
  },
  
  Gaussian_Central=function(x) {
    
    ux <- (x-0.5)/5.5
    
    exp(
      -0.5*((ux-0.5)/0.1)^2
    )
  }
)

LEVERAGE_RESULTS <- list()

counter <- 0L

for (extreme in c(9,18,36,100)) {
  
  xx <- x
  
  xx[outlier_index] <- extreme
  
  for (name in names(transformations)) {
    
    fun <- transformations[[name]]
    
    z_clean <- fun(x)
    
    z_contaminated <- fun(xx)
    
    r_clean <- cor(z_clean,y)
    
    r_contaminated <- cor(
      z_contaminated,y
    )
    
    # Hat diagonal for the contaminated
    # observation in a simple regression
    # with intercept and one predictor.
    
    zz <- zscore(z_contaminated)
    
    leverage <- (
      1+zz[outlier_index]^2
    )/length(xx)
    
    counter <- counter+1L
    
    LEVERAGE_RESULTS[[counter]] <-
      data.frame(
        
        Transformation=name,
        
        Extreme_X=extreme,
        
        Transformed_Extreme=
          z_contaminated[outlier_index],
        
        Clean_Correlation=r_clean,
        
        Contaminated_Correlation=
          r_contaminated,
        
        Absolute_Correlation_Change=
          abs(
            r_contaminated-r_clean
          ),
        
        Outlier_Leverage=leverage
      )
  }
}

LEVERAGE <- do.call(
  rbind,LEVERAGE_RESULTS
)

print(
  LEVERAGE,
  row.names=FALSE,
  digits=7
)

# Whole fingerprint sensitivity

LEVERAGE_PROFILE <- do.call(
  rbind,
  lapply(
    c(9,18,36,100),
    function(extreme) {
      
      xx <- x
      xx[outlier_index] <- extreme
      
      r0 <- as.numeric(
        signed_scan(x,y,powers)
      )
      
      r1 <- as.numeric(
        signed_scan(xx,y,powers)
      )
      
      G0 <- as.numeric(
        crossprod(
          standardise(
            gaussian_basis(
              (x-0.5)/5.5
            )
          ),
          zscore(y)
        )
      )/length(x)
      
      G1 <- as.numeric(
        crossprod(
          standardise(
            gaussian_basis(
              (xx-0.5)/5.5
            )
          ),
          zscore(y)
        )
      )/length(x)
      
      data.frame(
        
        Extreme_X=extreme,
        
        PS1_Signed_Profile_Drift=
          rms(r1-r0),
        
        PS1_R2_Profile_Drift=
          rms(r1^2-r0^2),
        
        Gaussian_Signed_Profile_Drift=
          rms(G1-G0)
      )
    }
  )
)

cat("\nWhole fingerprint sensitivity:\n")

print(
  LEVERAGE_PROFILE,
  row.names=FALSE,
  digits=7
)

# ============================================================
# 8. SUMMARY AND NUMERICAL CHECKS
# ============================================================

cat("\n========================================\n")
cat("G1: NUMERICAL CHECKS\n")
cat("========================================\n")

CHECKS <- data.frame(
  
  Check=c(
    "PS1 multiplicative X invariance",
    "PS1 affine Y invariance",
    "Invisible function h",
    "Invisible function g",
    "Shared fingerprint equivalence",
    "Nested regression monotonicity"
  ),
  
  Passed=c(
    
    INVARIANCE$R2_Max_Error[1]<
      1e-8,
    
    max(
      INVARIANCE$R2_Max_Error[2:5]
    )<1e-8,
    
    max(abs(R_nonid[,1]))<
      1e-8,
    
    max(abs(R_nonid[,2]))<
      1e-8,
    
    max(abs(
      R_nonid[,3]-R_nonid[,4]
    ))<1e-8,
    
    sum(
      SATURATION$Nesting_Violations,
      na.rm=TRUE
    )==0
  )
)

print(CHECKS,row.names=FALSE)

WALL_TIME <- difftime(
  Sys.time(),
  START,
  units="secs"
)

cat("\nWall time:\n")
print(WALL_TIME)

# ============================================================
# 9. SAVE ALL RESULTS
# ============================================================

saveRDS(
  
  list(
    
    config=CFG,
    
    integration_grid=x,
    
    invariance=INVARIANCE,
    
    redundancy=REDUNDANCY,
    
    dictionaries=DICTIONARIES,
    
    spectrum=SPECTRUM,
    
    nonidentifiability=
      NONIDENTIFIABILITY,
    
    nonidentifiability_pairs=
      NONID_PAIRS,
    
    nonidentifiability_multiple=
      NONID_MULTIPLE,
    
    nonidentifiable_functions=
      Y_nonid,
    
    signal_attenuation=
      SIGNAL_ATTENUATION,
    
    signal_profiles=
      SIGNAL_PROFILES,
    
    distribution=DISTRIBUTION,
    
    distribution_profiles=
      DISTRIBUTION_PROFILES,
    
    saturation=SATURATION,
    
    saturation_family=
      SATURATION_FAMILY,
    
    saturation_profiles=
      SATURATION_PROFILES,
    
    saturation_labels=labels,
    
    leverage=LEVERAGE,
    
    leverage_profiles=
      LEVERAGE_PROFILE,
    
    checks=CHECKS,
    
    wall_time=WALL_TIME,
    
    session=sessionInfo()
  ),
  
  "PowerScan_G1_results.rds"
)

OUTPUTS <- list(
  
  invariance=INVARIANCE,
  
  redundancy=REDUNDANCY,
  
  spectrum=SPECTRUM,
  
  nonidentifiability=
    NONIDENTIFIABILITY,
  
  nonidentifiability_pairs=
    NONID_PAIRS,
  
  nonidentifiability_multiple=
    NONID_MULTIPLE,
  
  signal_attenuation=
    SIGNAL_ATTENUATION,
  
  signal_profiles=
    SIGNAL_PROFILES,
  
  distribution=DISTRIBUTION,
  
  distribution_profiles=
    DISTRIBUTION_PROFILES,
  
  saturation=SATURATION,
  
  saturation_family=
    SATURATION_FAMILY,
  
  leverage=LEVERAGE,
  
  leverage_profiles=
    LEVERAGE_PROFILE,
  
  checks=CHECKS
)

for (name in names(OUTPUTS)) {
  
  write.csv(
    
    OUTPUTS[[name]],
    
    paste0(
      "PowerScan_G1_",
      name,
      ".csv"
    ),
    
    row.names=FALSE
  )
}

cat("\nG1 COMPLETE\n")







G <- readRDS("PowerScan_G1_results.rds")

print(G$invariance)
print(G$redundancy)
print(G$nonidentifiability)
print(G$nonidentifiability_pairs)
print(G$nonidentifiability_multiple)
print(G$signal_attenuation)
print(G$distribution)
