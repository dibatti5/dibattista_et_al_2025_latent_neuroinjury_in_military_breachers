#########################################################################
# Joint model of memory, biomarkers and latent degeneration by occupation 
#########################################################################

# Libraries
library(cmdstanr)
library(rethinking)
library(tidybayes)
library(ggplot2)
library(forcats)
library(cowplot)
library(MASS)

# Load files
bio <- read.csv("bio_df.csv", stringsAsFactors = FALSE)
rpq <- read.csv("rpq_df.csv", stringsAsFactors = FALSE)
mem <- read.csv("mem_df.csv", stringsAsFactors = FALSE)
covariates <- read.csv("covariates.csv", stringsAsFactors = FALSE)

##############
# Functions
##############
# Derive ordinal responses from linear predictor and cutpoints (used in simulations)
simulate_ordered_logit <- function(eta, cutpoints) {
  # Cumulative probabilities
  probs <- numeric(length(cutpoints) + 1)
  
  probs[1] <- plogis(cutpoints[1] - eta)
  for (k in 2:length(cutpoints)) {
    probs[k] <- plogis(cutpoints[k] - eta) - sum(probs[1:(k-1)])
  }
  probs[length(probs)] <- 1 - sum(probs[1:(length(probs)-1)])
  
  # Sample category
  sample(1:length(probs), size = 1, prob = probs)
}
# Derive cutpoints from probabilites (used in simulations)
cutpoints_from_probs <- function(probs, eta = 0, eps = 1e-9, normalize = TRUE) {
  p <- as.numeric(probs)
  if (normalize) p <- p / sum(p)
  if (any(p < 0) || any(!is.finite(p))) stop("probs must be nonnegative & finite")
  if (abs(sum(p) - 1) > 1e-7) stop("probs must sum to 1 (or set normalize=TRUE)")
  K <- length(p); if (K < 2) stop("Need at least 2 categories")
  cum <- cumsum(p)[-K]                          
  cum <- pmin(pmax(cum, eps), 1 - eps)          
  eta + qlogis(cum)                            
}
get_y_pred_array <-function(fit, var, N, J) {
  dm <- fit$draws(variables = var, format = "draws_matrix")  # posterior::draws_matrix
  cn <- colnames(dm)
  var_cols <- grep(paste0("^", var, "\\["), cn, value = TRUE)
  M <- as.matrix(dm[, var_cols, drop = FALSE])               # base matrix
  S <- nrow(M)
  arr <- array(NA_real_, dim = c(S, N, J))
  for (j in 1:J) for (i in 1:N) {
    lab <- sprintf("%s[%d,%d]", var, i, j)
    arr[, i, j] <- M[, lab]
  }
  arr
}
# PPC func for categorical items 
ppc_cat_density_base <- function(y_pred, y_obs, K,
                                 item_names = NULL,
                                 ncols = 5,
                                 ndraws = NULL,
                                 main_prefix = "PPC",
                                 col_light = "green",
                                 col_med = "green3",
                                 col_dark  = "darkgreen") { # dark green
  
  if (!is.array(y_pred) || length(dim(y_pred)) != 3)
    stop("y_pred must be a 3D array: draws x N x items.")
  if (!is.matrix(y_obs)) stop("y_obs must be an N x J integer matrix.")
  
  S <- dim(y_pred)[1]; N <- dim(y_pred)[2]; J <- dim(y_pred)[3]
  if (nrow(y_obs) != N || ncol(y_obs) != J)
    stop("Dimensions of y_obs must be N x J matching y_pred.")
  
  if (is.null(item_names)) item_names <- paste0("Item ", seq_len(J))
  cols <- grDevices::colorRampPalette(c(col_light, col_med, col_dark))(K)
  
  # optional thinning for speed
  if (!is.null(ndraws) && ndraws < S) {
    set.seed(1)
    keep <- sample.int(S, ndraws)
    y_pred <- y_pred[keep, , , drop = FALSE]
    S <- ndraws
  }
  
  # observed proportions per item and category
  obs_props <- matrix(0, nrow = J, ncol = K)
  for (j in 1:J) {
    tabj <- tabulate(y_obs[, j], nbins = K)
    obs_props[j, ] <- tabj / sum(tabj)
  }
  
  # layout
  nrows <- ceiling(J / ncols)
  op <- par(mfrow = c(nrows, ncols), mar = c(3, 3, 2, 1), oma = c(0, 0, 2, 0))
  on.exit(par(op))
  
  for (j in 1:J) {
    # proportions across draws for this item
    props <- matrix(0, nrow = S, ncol = K)
    for (s in 1:S) {
      tabs <- tabulate(y_pred[s, , j], nbins = K)
      props[s, ] <- tabs / N
    }
    
    # compute densities per category (on [0,1])
    dens_list <- vector("list", K)
    ymax <- 0
    for (k in 1:K) {
      d <- density(props[, k], from = 0, to = 1, na.rm = TRUE, n = 512, adjust = 1)
      dens_list[[k]] <- d
      yy <- if (length(d$y)) max(d$y, na.rm = TRUE) else 0
      if (is.finite(yy) && yy > ymax) ymax <- yy
    }
    if (!is.finite(ymax) || ymax == 0) ymax <- 1
    
    # empty panel, then overlay category densities + observed lines
    plot(NA, xlim = c(0, 1), ylim = c(0, ymax * 1.05),
         xlab = "Proportion", ylab = "Density",
         main = paste0(main_prefix, ": ", item_names[j]), bty = "l")
    
    for (k in 1:K) {
      d <- dens_list[[k]]
      if (length(d$x)) lines(d$x, d$y, col = cols[k], lwd = 2)
      abline(v = obs_props[j, k], col = cols[k], lty = 2)
    }
    legend("topright", legend = paste("Cat", seq_len(K)),
           col = cols, lwd = 2, bty = "n", cex = 0.8)
  }
  mtext(main_prefix, outer = TRUE, line = 0.5, cex = 1.1)
}
ordlogit_probs_mat <- function(eta, cuts) {
  K <- length(cuts) + 1L
  F <- plogis(outer(as.numeric(eta), cuts, function(e, c) c - e))  # N x (K-1)
  if (K == 2L) return(cbind(F[,1], 1 - F[,1]))
  cbind(F[,1],
        F[, 2:(K-1), drop = FALSE] - F[, 1:(K-2), drop = FALSE],
        1 - F[, K-1])
}
sample_ordlogit_vec <- function(eta, cuts) {
  P  <- ordlogit_probs_mat(eta, cuts)    
  cs <- t(apply(P, 1, cumsum))           
  u  <- runif(nrow(cs))
  rowSums(cs < u) + 1L                    
}
sim_items <- function(nd, betas, cuts_list) {
  J <- length(betas)
  out <- sapply(seq_len(J), function(j) {
    eta <- betas[j] * nd
    sample_ordlogit_vec(eta, cuts_list[[j]])
  })
  storage.mode(out) <- "integer"
  out   # N x J
}

# Compile model
mod_prior <- cmdstan_model("joint_model_prior.stan")

# Set up prior data list for STAN
dat_prior <- list(
  N = 500, 
  K_bio = 3,
  K_rpq = 3,
  B = 13,
  Q = 16,
  NB = 3,
  group = sample(0:1, 500, replace = TRUE),
  age = rep(33, 500) # base age in the model is 33
)

str(dat_prior)

# Sample from model
fit_prior <- mod_prior$sample(dat_prior, 
                              iter_sampling = 1000, 
                              chains = 4, 
                              seed = 123)

# Diagnose
fit_prior$sampler_diagnostics()
fit_prior$diagnostic_summary()
dev.off()

plot(precis(fit_prior, 3, pars = c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                                   "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                                   "beta_nb_nd[3]","beta_age_mem[1]", "beta_age_mem[2]", "beta_age_mem[3]",
                                   "sig_nb", 
                                   "alpha_intercept", "beta_group", 
                                   "beta_age_bio[1]", "beta_age_bio[2]", "beta_age_bio[3]",
                                   "beta_age_bio[4]", "beta_age_bio[5]", "beta_age_bio[6]",
                                   "beta_age_bio[7]", "beta_age_bio[8]", "beta_age_bio[9]",
                                   "beta_age_bio[10]", "beta_age_bio[11]", "beta_age_bio[12]",
                                   "beta_age_bio[13]", 
                                   "beta_bio_nd[1]", "beta_bio_nd[2]",  "beta_bio_nd[3]",  
                                   "beta_bio_nd[4]", "beta_bio_nd[5]", "beta_bio_nd[6]",
                                   "beta_bio_nd[7]", "beta_bio_nd[8]", "beta_bio_nd[9]",
                                   "beta_bio_nd[10]", "beta_bio_nd[11]", "beta_bio_nd[12]",
                                   "beta_bio_nd[13]",
                                   "beta_age_rpq[1]", "beta_age_rpq[2]", "beta_age_rpq[3]",
                                   "beta_age_rpq[4]", "beta_age_rpq[5]", "beta_age_rpq[6]",
                                   "beta_age_rpq[7]", "beta_age_rpq[8]", "beta_age_rpq[9]",
                                   "beta_age_rpq[10]", "beta_age_rpq[11]", "beta_age_rpq[12]",
                                   "beta_age_rpq[13]", "beta_age_rpq[14]", "beta_age_rpq[15]",
                                   "beta_age_rpq[16]",
                                   "beta_rpq_nd[1]", "beta_rpq_nd[2]", 
                                   "beta_rpq_nd[3]","beta_rpq_nd[4]", "beta_rpq_nd[5]", 
                                   "beta_rpq_nd[6]", "beta_rpq_nd[7]", "beta_rpq_nd[8]", 
                                   "beta_rpq_nd[9]","beta_rpq_nd[10]", "beta_rpq_nd[11]", 
                                   "beta_rpq_nd[12]", "beta_rpq_nd[13]", 
                                   "beta_rpq_nd[14]", "beta_rpq_nd[15]", "beta_rpq_nd[16]"
)))

# Extract posterior
prior_post_df <- fit_prior$draws(format = "df")

colnames(prior_post_df)

# Pairs plots
colnames(prior_post_df)

pairs(prior_post_df[, c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                        "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                        "beta_nb_nd[3]", "beta_age_mem[1]", "sig_nb[1]", 
                        "sig_nb[2]", "sig_nb[3]",
                        "alpha_intercept", "beta_group",
                        "beta_age_bio[1]","beta_age_bio[2]", "beta_age_bio[3]",
                        "beta_bio_nd[1]", "beta_bio_nd[2]", 
                        "beta_rpq_nd[1]", "beta_rpq_nd[2]", "beta_age_rpq[1]", 
                        "beta_age_rpq[2]"
)],
pch = 1, cex = 1.2, col = "darkgreen",
main = "Simulated Parameter Pairs")

## Plot prior predictive checks
nd <- prior_post_df[, grepl("^nd", colnames(prior_post_df))]

# Summarize each observation's posterior mean and 90% interval
nd_summary <- apply(nd, 2, function(x) {
  c(mean = mean(x),
    lower = quantile(x, 0.05),
    upper = quantile(x, 0.95))
})

nd_summary <- as.data.frame(t(nd_summary))
colnames(nd_summary) <- c("mean", "lower", "upper")

hist(nd_summary$mean, main = "Prior Latent ND", 
     xlab = "ND", col = "lightgreen", breaks = 20)

# Plot prior predictive draws of biomarkers (first b)
bio_pred <- as.data.frame(prior_post_df[, grepl("y_pred_bio", colnames(prior_post_df))])
bio1_pred <- bio_pred[, grepl(",1\\]", colnames(bio_pred)), drop = FALSE]
ones <- apply(bio1_pred, 1, function(x) length(which(x==1)))/500*100
twos <- apply(bio1_pred, 1, function(x) length(which(x==2)))/500*100
threes <- apply(bio1_pred, 1, function(x) length(which(x==3)))/500*100

par(mfrow = c(3, 1))
hist(ones)
hist(twos)
hist(threes)

# Plot prior predictive draws of rpq (first q)
rpq_pred <- as.data.frame(prior_post_df[, grepl("y_pred_rpq", colnames(prior_post_df))])
rpq1_pred <- rpq_pred[, grepl(",1\\]", colnames(rpq_pred)), drop = FALSE]
ones <- apply(rpq1_pred, 1, function(x) length(which(x==1)))/500*100
twos <- apply(rpq1_pred, 1, function(x) length(which(x==2)))/500*100
threes <- apply(rpq1_pred, 1, function(x) length(which(x==3)))/500*100

par(mfrow = c(3, 1))
hist(ones)
hist(twos)
hist(threes)

# Save outputs for posterior summaries reporting
saveRDS(fit_prior$draws(),"prior_draws.rds") 

#######################
# Simulations
#######################
set.seed(123)

# Setup determinant values
N  <- 100
B  <- 4
Q  <- 4
NB <- 3
K_bio <- 3
K_rpq <- 3
base_age <- 33

# Covariates
age   <- rnorm(N, mean = base_age, sd = 5)  # Stan uses (age - 33)
group <- sample(0:1, N, replace = TRUE)

# Latent ND
alpha_intercept <- 0
beta_group      <- 1
nd_sim <- rnorm(N, mean = alpha_intercept + beta_group * group, sd = 1)

## Ordinal items
beta_bio <- c(0.7, 0.2, 0.7, 0.5)
beta_rpq <- c(0.8, 0.3, 0.9, 0.6)

cuts_bio <- list(
  cutpoints_from_probs(c(0.30, 0.40, 0.30), 0),
  cutpoints_from_probs(c(0.40, 0.40, 0.20), 0),
  cutpoints_from_probs(c(0.20, 0.50, 0.30), 0),
  cutpoints_from_probs(c(0.20, 0.50, 0.30), 0)
)
cuts_rpq <- list(
  cutpoints_from_probs(c(0.30, 0.40, 0.30), 0),
  cutpoints_from_probs(c(0.40, 0.40, 0.20), 0),
  cutpoints_from_probs(c(0.20, 0.50, 0.30), 0),
  cutpoints_from_probs(c(0.20, 0.50, 0.30), 0)
)

# Simulate ordinal responses (no direct age effects)
bio <- sim_items(nd_sim, beta_bio, cuts_bio)
rpq <- sim_items(nd_sim, beta_rpq, cuts_rpq)
colnames(bio) <- paste0("bio", 1:B)
colnames(rpq) <- paste0("rpq", 1:Q)

# Memory model
alpha_nb <- c(4.0, 3.0, 1.5)
beta_nb  <- c(-0.6, -0.5, -0.4)          
gamma_age_nb <- c(-0.20, -0.15, -0.10)   
sig_nb   <- c(1, 1, 1)             

# Generate each task independently (ignore covariance)
nback_prime <- cbind(
  alpha_nb[1] + beta_nb[1]*nd_sim + gamma_age_nb[1]*(age - base_age) + rnorm(N, sd = sig_nb[1]),
  alpha_nb[2] + beta_nb[2]*nd_sim + gamma_age_nb[2]*(age - base_age) + rnorm(N, sd = sig_nb[2]),
  alpha_nb[3] + beta_nb[3]*nd_sim + gamma_age_nb[3]*(age - base_age) + rnorm(N, sd = sig_nb[3])
)
colnames(nback_prime) <- paste0("nback", 1:NB)

# Stan data list
dat_sim <- list(
  N = N,
  K_bio = K_bio,
  K_rpq = K_rpq,
  B = B,
  Q = Q,
  NB = NB,
  bio = unname(bio),
  rpq = unname(rpq),
  nback_prime = unname(nback_prime),
  group = as.integer(group),
  age = age   
)

str(dat_sim)

# Compile model
mod_joint <- cmdstan_model("joint_model.stan")

# Sample from model
m_sim <- mod_joint$sample(dat_sim, 
                          iter_sampling = 1000, 
                          chains = 4, 
                          seed = 123)

# Diagnose
m_sim$diagnostic_summary()

dev.off()
plot(precis(m_sim, 2, pars = c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                               "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                               "beta_nb_nd[3]","beta_age_mem[1]", "beta_age_mem[2]", "beta_age_mem[3]",
                               "sig_nb", 
                               "alpha_intercept", "beta_group", 
                               "beta_age_bio[1]", "beta_age_bio[2]", "beta_age_bio[3]",
                               "beta_age_bio[4]", 
                               "beta_bio_nd[1]", "beta_bio_nd[2]",  "beta_bio_nd[3]",  
                               "beta_bio_nd[4]", 
                               "beta_age_rpq[1]", "beta_age_rpq[2]", "beta_age_rpq[3]",
                               "beta_age_rpq[4]",
                               "beta_rpq_nd[1]", "beta_rpq_nd[2]", 
                               "beta_rpq_nd[3]","beta_rpq_nd[4]"
)))

# look at traces/pairs
posterior_df <- m_sim$draws(format = "df")

pairs(posterior_df[, c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                       "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                       "beta_nb_nd[3]", "beta_age_mem[1]", "sig_nb[1]", 
                       "sig_nb[2]", "sig_nb[3]",
                       "alpha_intercept", "beta_group",
                       "beta_age_bio[1]","beta_age_bio[2]", "beta_age_bio[3]",
                       "beta_bio_nd[1]", "beta_bio_nd[2]", 
                       "beta_rpq_nd[1]", "beta_rpq_nd[2]", "beta_age_rpq[1]", 
                       "beta_age_rpq[2]"
)],
pch = 1, cex = 1.2, col = "darkgreen",
main = "Simulated Parameter Pairs")

## PPCs
arr_bio <- get_y_pred_array(m_sim, "y_pred_bio", N, B)  
arr_rpq <- get_y_pred_array(m_sim, "y_pred_rpq", N, Q)  

ppc_cat_density_base(y_pred = arr_bio,
                     y_obs  = dat_sim$bio,
                     K      = dat_sim$K_bio,
                     ncols  = 2,
                     ndraws = 400,
                     main_prefix = "Biomarkers")

ppc_cat_density_base(y_pred = arr_rpq,
                     y_obs  = dat_sim$rpq,
                     K      = dat_sim$K_rpq,
                     ncols  = 2,
                     ndraws = 400,
                     main_prefix = "RPQ")

# PPC for memory
# Get draws as a plain matrix (rows = draws, cols = variables)
dm <-m_sim$draws("y_pred_mem", format = "draws_matrix")
vn <- colnames(dm)

# Parse 
x <- gsub("^y_pred_mem\\[|\\]$", "", vn)              
ij <- do.call(rbind, strsplit(x, ",", fixed = TRUE))  
i_idx <- as.integer(ij[, 1])                         
l_idx <- as.integer(ij[, 2]) 

# Dimensions from your observed matrix
N  <- nrow(dat_sim$nback_prime)
NB <- ncol(dat_sim$nback_prime)

# Allocate summary matrices
pred_mean <- matrix(NA_real_, N, NB)
pred_lo90 <- matrix(NA_real_, N, NB)
pred_hi90 <- matrix(NA_real_, N, NB)

# Fill summaries (loop over columns once)
for (k in seq_along(vn)) {
  i <- i_idx[k]; l <- l_idx[k]
  v <- dm[, k]
  pred_mean[i, l] <- mean(v)
  q <- quantile(v, c(0.05, 0.95), names = FALSE)
  pred_lo90[i, l] <- q[1]
  pred_hi90[i, l] <- q[2]
}

cols <- c("steelblue", "tomato") 
par(mfrow = c(1, NB), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))

for (l in 1:NB) {
  x <- pred_mean[, l]
  y <- dat_sim$nback_prime[, l]
  g <- as.integer(dat_sim$group) + 1L  # 1 or 2 for color index
  
  # axis limits padded a bit
  xr <- range(c(pred_lo90[, l], pred_hi90[, l], x, y), na.rm = TRUE)
  yr <- xr
  
  plot(NA, xlim = xr, ylim = yr,
       xlab = "Posterior predictive mean d′",
       ylab = "Observed d′",
       main = paste0("N-back ", l),
       bty  = "l")
  abline(0, 1, lty = 3, col = "grey60")  # 45° reference
  
  # horizontal 90% intervals
  for (i in 1:N) {
    segments(pred_lo90[i, l], y[i], pred_hi90[i, l], y[i],
             col = cols[g[i]], lwd = 1)
  }
  
  # points
  points(x[g == 1], y[g == 1], pch = 16, col = cols[1])
  points(x[g == 2], y[g == 2], pch = 16, col = cols[2])
  
  # light grid
  abline(h = pretty(yr), v = pretty(xr), col = "grey92", lty = 3)
  legend("topleft", bty = "n", cex = 0.9,
         legend = c("Controls", "Breachers"),
         col    = cols, pch = 16)
}

mtext("n-back PPC: observed vs posterior predictive", 
      side = 3, outer = TRUE, line = 0.5)

# Looking at covariance in N-Back (wasn't modelled explicitly)
# get all draws of the matrix variable as a 2D matrix: draws x (NB*NB)
dmR <- m_sim$draws("R_nb", format = "draws_matrix")  
cn  <- colnames(dmR)

# parse indices i,j from the column names
ij   <- do.call(rbind, strsplit(gsub("^R_nb\\[|\\]$", "", cn), ",", fixed = TRUE))
iidx <- as.integer(ij[,1])
jidx <- as.integer(ij[,2])

NB <- ncol(dat_sim$nback_prime)

# allocate summary matrices
R_med <- matrix(NA_real_, NB, NB)
R_lo  <- matrix(NA_real_, NB, NB)
R_hi  <- matrix(NA_real_, NB, NB)

# fill summaries
for (k in seq_along(cn)) {
  v <- dmR[, k]
  R_med[iidx[k], jidx[k]] <- median(v, na.rm = TRUE)
  q <- quantile(v, c(0.05, 0.95), names = FALSE, na.rm = TRUE)
  R_lo [iidx[k], jidx[k]] <- q[1]
  R_hi [iidx[k], jidx[k]] <- q[2]
}

################################################
# Modelling Real Data #
################################################

# STAN data list
dat <- list(
  N = nrow(bio),
  K_rpq = 3,
  K_bio = 3,
  NB = 3,
  B = ncol(bio),
  Q = ncol(rpq),
  bio = as.matrix(bio),
  age = covariates$age,
  rpq = as.matrix(rpq),
  nback_prime = as.matrix(mem),
  group = as.integer(covariates$group)
)

# Check
str(dat)


# Compile model
mod_joint <- cmdstan_model("joint_model.stan")

# Sample from model
m <- mod_joint$sample(dat, 
                      iter_sampling = 1000, 
                      chains = 4, 
                      seed = 123)

# Diagnose
m$diagnostic_summary()

# Extract posterior
posterior_df <- m$draws(format = "df")

dev.off()
plot(precis(m, 3, pars = c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                           "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                           "beta_nb_nd[3]","beta_age_mem[1]", "beta_age_mem[2]", "beta_age_mem[3]",
                           "sig_nb", 
                           "alpha_intercept", "beta_group", 
                           "beta_age_bio[1]", "beta_age_bio[2]", "beta_age_bio[3]",
                           "beta_age_bio[4]", "beta_age_bio[5]", "beta_age_bio[6]",
                           "beta_age_bio[7]", "beta_age_bio[8]", "beta_age_bio[9]",
                           "beta_age_bio[10]", "beta_age_bio[11]", "beta_age_bio[12]",
                           "beta_age_bio[13]", 
                           "beta_bio_nd[1]", "beta_bio_nd[2]",  "beta_bio_nd[3]",  
                           "beta_bio_nd[4]", "beta_bio_nd[5]", "beta_bio_nd[6]",
                           "beta_bio_nd[7]", "beta_bio_nd[8]", "beta_bio_nd[9]",
                           "beta_bio_nd[10]", "beta_bio_nd[11]", "beta_bio_nd[12]",
                           "beta_bio_nd[13]",
                           "beta_age_rpq[1]", "beta_age_rpq[2]", "beta_age_rpq[3]",
                           "beta_age_rpq[4]", "beta_age_rpq[5]", "beta_age_rpq[6]",
                           "beta_age_rpq[7]", "beta_age_rpq[8]", "beta_age_rpq[9]",
                           "beta_age_rpq[10]", "beta_age_rpq[11]", "beta_age_rpq[12]",
                           "beta_age_rpq[13]", "beta_age_rpq[14]", "beta_age_rpq[15]",
                           "beta_age_rpq[16]",
                           "beta_rpq_nd[1]", "beta_rpq_nd[2]", 
                           "beta_rpq_nd[3]","beta_rpq_nd[4]", "beta_rpq_nd[5]", 
                           "beta_rpq_nd[6]", "beta_rpq_nd[7]", "beta_rpq_nd[8]", 
                           "beta_rpq_nd[9]","beta_rpq_nd[10]", "beta_rpq_nd[11]", 
                           "beta_rpq_nd[12]", "beta_rpq_nd[13]", 
                           "beta_rpq_nd[14]", "beta_rpq_nd[15]", "beta_rpq_nd[16]"
)))

# Pairs plots
while (!is.null(dev.list())) dev.off()
pairs(posterior_df[, c("alpha_nb_intercept[1]", "alpha_nb_intercept[2]", 
                       "alpha_nb_intercept[3]", "beta_nb_nd[1]", "beta_nb_nd[2]",
                       "beta_nb_nd[3]", "beta_age_mem[1]", "sig_nb[1]", 
                       "sig_nb[2]", "sig_nb[3]",
                       "alpha_intercept", "beta_group",
                       "beta_age_bio[1]","beta_age_bio[2]", "beta_age_bio[3]",
                       "beta_bio_nd[1]", "beta_bio_nd[2]", 
                       "beta_rpq_nd[1]", "beta_rpq_nd[2]", "beta_age_rpq[1]", 
                       "beta_age_rpq[2]"
)],
pch = 1, cex = 1.2, col = "darkgreen",
main = "Simulated Parameter Pairs")

## PPCs for biomarkers and RPQ
arr_bio <- get_y_pred_array(m, "y_pred_bio", dat$N, dat$B)  
arr_rpq <- get_y_pred_array(m, "y_pred_rpq", dat$N, dat$Q)  

ppc_cat_density_base(y_pred = arr_bio,
                     y_obs  = dat$bio,
                     K      = dat$K_bio,
                     ncols  = 2,
                     ndraws = 400,
                     main_prefix = "Biomarkers")

ppc_cat_density_base(y_pred = arr_rpq,
                     y_obs  = dat$rpq,
                     K      = dat$K_rpq,
                     ncols  = 2,
                     ndraws = 400,
                     main_prefix = "RPQ")

# PPC for memory
# Get draws as a plain matrix (rows = draws, cols = variables)
dm <-m$draws("y_pred_mem", format = "draws_matrix")
vn <- colnames(dm)

# Parse 
x <- gsub("^y_pred_mem\\[|\\]$", "", vn)              
ij <- do.call(rbind, strsplit(x, ",", fixed = TRUE))  
i_idx <- as.integer(ij[, 1])                         
l_idx <- as.integer(ij[, 2]) 

# Dimensions from your observed matrix
N  <- nrow(dat$nback_prime)
NB <- ncol(dat$nback_prime)

# Allocate summary matrices
pred_mean <- matrix(NA_real_, N, NB)
pred_lo90 <- matrix(NA_real_, N, NB)
pred_hi90 <- matrix(NA_real_, N, NB)

# Fill summaries (loop over columns once)
for (k in seq_along(vn)) {
  i <- i_idx[k]; l <- l_idx[k]
  v <- dm[, k]
  pred_mean[i, l] <- mean(v)
  q <- quantile(v, c(0.05, 0.95), names = FALSE)
  pred_lo90[i, l] <- q[1]
  pred_hi90[i, l] <- q[2]
}

cols <- c("steelblue", "tomato") 
par(mfrow = c(1, NB), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))

for (l in 1:NB) {
  x <- pred_mean[, l]
  y <- dat$nback_prime[, l]
  g <- as.integer(dat$group) + 1L  # 1 or 2 for color index
  
  # axis limits padded a bit
  xr <- range(c(pred_lo90[, l], pred_hi90[, l], x, y), na.rm = TRUE)
  yr <- xr
  
  plot(NA, xlim = xr, ylim = yr,
       xlab = "Posterior predictive mean d′",
       ylab = "Observed d′",
       main = paste0("N-back ", l),
       bty  = "l")
  abline(0, 1, lty = 3, col = "grey60")  # 45° reference
  
  # horizontal 90% intervals
  for (i in 1:N) {
    segments(pred_lo90[i, l], y[i], pred_hi90[i, l], y[i],
             col = cols[g[i]], lwd = 1)
  }
  
  # points
  points(x[g == 1], y[g == 1], pch = 16, col = cols[1])
  points(x[g == 2], y[g == 2], pch = 16, col = cols[2])
  
  # light grid
  abline(h = pretty(yr), v = pretty(xr), col = "grey92", lty = 3)
  legend("topleft", bty = "n", cex = 0.9,
         legend = c("Controls", "Breachers"),
         col    = cols, pch = 16)
}

mtext("n-back PPC: observed vs posterior predictive", 
      side = 3, outer = TRUE, line = 0.5)

# Save rds for posterior summaries reporting
saveRDS(m$draws(),"posterior_draws.rds")

# Save additional outputs for reporting and plots
meta <- list(
  bio_names       = colnames(dat$bio),
  rpq_names       = colnames(dat$rpq),
  group_labels    = c("Controls","Breachers"),
  bio_cat_labels  = c("Low","Medium","High"),
  rpq_cat_labels  = c("None (0)", "Mild (1–2)", "Severe (3–4)")
)

saveRDS(meta, "meta.rds")
