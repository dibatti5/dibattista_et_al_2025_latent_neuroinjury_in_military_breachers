###############################################################################
# This script generates plots and summary statistics from the stan
# models run in joint_model.R
###############################################################################

# Libraries
library(rethinking)
library(tidybayes)
library(dplyr)
library(ggplot2)
library(forcats)
library(cowplot)
library(MASS)
library(posterior)

# Load RDS files
posterior_draws  <- readRDS("posterior_draws.rds")
prior_draws <- readRDS("prior_draws.rds")
meta <- readRDS("meta.rds")

# Create DFs from draws
posterior_df  <- posterior::as_draws_df(posterior_draws)
prior_post_df <- posterior::as_draws_df(prior_draws)

# Derive posterior loadings
latent_loadings <- posterior_df[, grepl("^beta_nb_nd|^beta_bio_nd|^beta_rpq_nd", 
                                        colnames(posterior_df))]

# Change colnames
colnames(latent_loadings)[grepl("beta_nb_nd", colnames(latent_loadings))] <- 
  c("1-Back", "2-Back", "3-Back")
colnames(latent_loadings)[grepl("beta_bio_nd", colnames(latent_loadings))] <- 
  meta$bio_names
colnames(latent_loadings)[grepl("beta_rpq_nd", colnames(latent_loadings))] <- 
  meta$rpq_names

# Reshape to long format with "Biomarker" "RPQ Item" "Memory" variable 
X <- as.matrix(latent_loadings)
long_df <- data.frame(
  draw    = rep(seq_len(nrow(X)), times = ncol(X)),
  item    = rep(colnames(X),       each  = nrow(X)),
  loading = as.vector(X),
  stringsAsFactors = FALSE
)

# 2) Add Measures facet label
nb_items  <- c("1-Back","2-Back","3-Back")
bio_items <- meta$bio_names
rpq_items <- meta$rpq_names

long_df$Measures <- ifelse(long_df$item %in% nb_items,  "Memory",
                           ifelse(long_df$item %in% bio_items, "Biomarkers",
                                  ifelse(long_df$item %in% rpq_items, "RPQ", "Other")))

# keep a clean item order
long_df$Measures <- factor(long_df$Measures, levels = c("Biomarkers","RPQ","Memory"))
long_df$Sample <- "Posterior"

# Add the prior 
latent_prior_loadings <- prior_post_df[, grepl("^beta_nb_nd|^beta_bio_nd|^beta_rpq_nd", 
                                               colnames(prior_post_df))]

# Change colnames to equal the posterior loadings
colnames(latent_prior_loadings) <- colnames(latent_loadings)

# Reshape to long format with "Biomarker" "RPQ Item" "Memory" variable 
X <- as.matrix(latent_prior_loadings)
long_prior_df <- data.frame(
  draw    = rep(seq_len(nrow(X)), times = ncol(X)),
  item    = rep(colnames(X),       each  = nrow(X)),
  loading = as.vector(X),
  stringsAsFactors = FALSE
)

# 2) Add Measures facet label
nb_items  <- c("1-Back","2-Back","3-Back")
bio_items <- meta$bio_names
rpq_items <- meta$rpq_names

long_prior_df$Measures <- ifelse(long_prior_df$item %in% nb_items,  "Memory",
                                 ifelse(long_prior_df$item %in% bio_items, "Biomarkers",
                                        ifelse(long_prior_df$item %in% rpq_items, "RPQ", "Other")))

# keep a clean item order
long_prior_df$Measures <- factor(long_prior_df$Measures, levels = c("Biomarkers","RPQ","Memory"))
long_prior_df$Sample <- "Prior"

# Combine with posterior
combined_df <- rbind(long_df, long_prior_df)

# Flip memory signs
combined_df$loading[combined_df$Measures == "Memory"] <- 
  -combined_df$loading[combined_df$Measures == "Memory"]

# For results reporting
combined_df %>%
  group_by(Measures, Sample) %>%
  summarise(mean_loading = mean(loading),
            low_interval = quantile(loading, probs = c(0.05)),
            high_interval = quantile(loading, probs = c(0.95)))


# Plot
df_post <- subset(
  combined_df,
  Sample == "Posterior" & !grepl("memory", Measures, ignore.case = TRUE)
)

loadings_hist <- ggplot(df_post, aes(y = fct_rev(item))) +
  ggdist::stat_histinterval(
    aes(
      x = loading,
      fill  = "Posterior",
      interval_colour = after_scale(fill),
      point_colour    = after_scale(fill)
    ),
    orientation = "y",
    normalize = "groups",
    slab_alpha = 0.7,
  
    outline_bars = TRUE,
    slab_color = "black",
    slab_linewidth = 0.12,   
    
    interval_size = 0.3,
    point_size = 1.0,
    .width = c(0.70, 0.90),
    breaks = 50,
    
  
  ) +
  scale_fill_manual(values = c(Posterior = "darkgreen"), name = NULL) +
  geom_vline(xintercept = 0, linetype = 3, linewidth = 0.25) +
  facet_grid(Measures ~ ., space = "free_y", scales = "free_y") +
  labs(x = "Latent Variable Loadings (SD Units)", y = "") +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text.x.top = element_text(face = 'bold', size = 10),
    strip.text.y = element_text(face = 'bold', size = 10),
    axis.title.x = element_text(size = 10, face = 'bold'),
    axis.text.y  = element_text(face = 'bold', size = 8),
    axis.text.x  = element_text(face = 'bold', size = 10),
    legend.position = "none",
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

loadings_hist

# Save
ggsave("loadings_fig.png", plot = loadings_hist, width = 7, height = 10, dpi = 600)

# ND score densities and contrasts

# Expectations
nd_g0 <- posterior_df$alpha_intercept 
nd_g1 <- posterior_df$alpha_intercept + posterior_df$beta_group

# Prior expectations
nd_g0_prior <- prior_post_df$alpha_intercept
nd_g1_prior <- prior_post_df$alpha_intercept + prior_post_df$beta_group

# PPDs
nd_g0_ppd <- rnorm(nrow(posterior_df), nd_g0, 1)
nd_g1_ppd <- rnorm(nrow(posterior_df), nd_g1, 1)

# Prior PPDs
nd_g0_ppd_prior <- rnorm(nrow(prior_post_df), nd_g0_prior, 1)
nd_g1_ppd_prior <- rnorm(nrow(prior_post_df), nd_g1_prior, 1)

# Contrasts
contrast_exp <- nd_g1 - nd_g0
contrast_exp_prior <- nd_g1_prior - nd_g0_prior
contrast_ppd <- nd_g1_ppd - nd_g0_ppd
contrast_ppd_prior <- nd_g1_ppd_prior - nd_g0_ppd_prior

# Posterior probabilities
mean(contrast_exp > 0)
mean(contrast_exp_prior > 0)

draw_plots_hist <- function() {
  op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), cex.lab = 0.85)
  
  clip_to <- function(x, lo, hi) pmin(pmax(x, lo), hi)
  
  xlimA <- c(-1.5, 1.5)
  binwidthA <- 0.05  # smaller = more bins
  breaksA <- seq(xlimA[1], xlimA[2], by = binwidthA)
  
  g0  <- clip_to(nd_g0,       xlimA[1], xlimA[2])
  g1  <- clip_to(nd_g1,       xlimA[1], xlimA[2])
  p0  <- clip_to(nd_g0_prior, xlimA[1], xlimA[2])
  p1  <- clip_to(nd_g1_prior, xlimA[1], xlimA[2])
  
  h_g0 <- hist(g0, breaks = breaksA, plot = FALSE)
  h_g1 <- hist(g1, breaks = breaksA, plot = FALSE)
  h_p0 <- hist(p0, breaks = breaksA, plot = FALSE)
  h_p1 <- hist(p1, breaks = breaksA, plot = FALSE)
  ylimA <- c(0, max(c(h_g0$density, h_g1$density, h_p0$density, h_p1$density)) * 1.10)
  
  plot(NA, xlim = xlimA, ylim = ylimA,
       xlab = "Latent Neuroinjury Scores (SD Units)", ylab = "Density",
       frame.plot = FALSE, xaxt = "n")
  
  
  # Prior outlines (no fill)
  hist(p0, breaks = breaksA, freq = FALSE, add = TRUE,
       col = adjustcolor("grey90", alpha.f = 0.4), border = NA, lwd = 0.2, lty = 5)
  hist(p1, breaks = breaksA, freq = FALSE, add = TRUE,
       col = adjustcolor("grey50", alpha.f = 0.4),  border = NA,lwd = 0.2, lty = 5)

  # Posterior fills (with bin borders)
  hist(g0, breaks = breaksA, freq = FALSE, add = TRUE, 
       col = grDevices::adjustcolor("lightgreen", alpha.f = 0.9),
       border = grDevices::adjustcolor("black", alpha.f = 0.35), lwd = 0.4)
  hist(g1, breaks = breaksA, freq = FALSE, add = TRUE,
       col = grDevices::adjustcolor("darkgreen", alpha.f = 0.9),
       border = grDevices::adjustcolor("black", alpha.f = 0.35), lwd = 0.4)  
  axis(1, at = seq(-1.5, 1.5, by = 0.5), labels = c(-1.5,-1,-0.5,0,0.5,1,1.5))
  
  legend("topright", inset = c(-0.02, 0), bty = "n", cex = 0.8,
         legend = c("Controls (Posterior)", "Breachers (Posterior)",
                    "Controls (Prior)",     "Breachers (Prior)"),
         pch = c(15, 15, 15, 15),
         col = c(grDevices::adjustcolor("lightgreen", 0.8),
                 grDevices::adjustcolor("darkgreen", 0.8),
                 "grey90", "grey50"))
  mtext("A", side = 3, line = 0.5, adj = 0, font = 2)

  xlimB <- c(-2, 2)
  binwidthB <- 0.05
  breaksB <- seq(xlimB[1], xlimB[2], by = binwidthB)
  
  c_post <- clip_to(contrast_exp,       xlimB[1], xlimB[2])
  c_pri  <- clip_to(contrast_exp_prior, xlimB[1], xlimB[2])
  
  h_post <- hist(c_post, breaks = breaksB, plot = FALSE)
  h_pri  <- hist(c_pri,  breaks = breaksB, plot = FALSE)
  ylimB  <- c(0, max(c(h_post$density, h_pri$density)) * 1.10)
  
  plot(NA, xlim = xlimB, ylim = ylimB,
       xlab = "Contrast (Breachers - Controls; SD Units)", ylab = "",
       frame.plot = FALSE)
 
  hist(c_pri, breaks = breaksB, freq = FALSE, add = TRUE,
       col = adjustcolor("grey80", alpha.f = 0.4), border = NA, lwd = 0.2, lty = 5)
  hist(c_post, breaks = breaksB, freq = FALSE, add = TRUE,
       col = grDevices::adjustcolor("black", alpha.f = 0.8),
       border = "black", lwd = 1.1)
  
  
  abline(v = 0, lty = 3)
  legend("topright", bty = "n", cex = 0.8,
         legend = c("Posterior", "Prior"),
         pch = c(15, 15), col = c("black", "grey80"))
  mtext("B", side = 3, line = 0.5, adj = 0, font = 2)
}

# write png
grDevices::png("expectations_latent_hist.png", width = 8, height = 4, units = "in", res = 600)
draw_plots_hist()
dev.off()

# Look at n_back task correlations
summarize_R_matrices <- function(draws_obj, var = "R_nb", probs = c(0.05, 0.95)) {
  # 1) Coerce to a plain draws_matrix (rows = draws, cols = parameters)
  dm <- posterior::as_draws_matrix(draws_obj)
  cn <- colnames(dm)
  
  # 2) Keep only the correlation-matrix variables, e.g. "R_nb[1,2]"
  pat <- paste0("^", var, "\\[")
  keep <- grep(pat, cn, value = TRUE)
  if (length(keep) == 0L) stop("No columns found matching ", dQuote(pat),
                               ". Available examples: ", paste(head(cn), collapse = ", "))
  
  dmR <- as.matrix(dm[, keep, drop = FALSE])
  cnR <- colnames(dmR)
  
  # 3) Parse i,j indices from names like "R_nb[2,3]"
  ij   <- do.call(rbind, strsplit(gsub(paste0("^", var, "\\[|\\]$"), "", cnR), ",", fixed = TRUE))
  iidx <- as.integer(ij[, 1])
  jidx <- as.integer(ij[, 2])
  
  # Infer NB from max index (or pass NB in if you prefer)
  NB <- max(c(iidx, jidx), na.rm = TRUE)
  
  # 4) Allocate summary matrices
  R_med <- matrix(NA_real_, NB, NB)
  R_lo  <- matrix(NA_real_, NB, NB)
  R_hi  <- matrix(NA_real_, NB, NB)
  dimnames(R_med) <- dimnames(R_lo) <- dimnames(R_hi) <- list(1:NB, 1:NB)
  
  # 5) Fill summaries
  a <- min(probs); b <- max(probs)
  for (k in seq_along(cnR)) {
    v <- dmR[, k]
    i <- iidx[k]; j <- jidx[k]
    R_med[i, j] <- median(v, na.rm = TRUE)
    q <- quantile(v, c(a, b), names = FALSE, na.rm = TRUE)
    R_lo [i, j] <- q[1]
    R_hi [i, j] <- q[2]
  }
  
  list(NB = NB, R_med = R_med, R_lo = R_lo, R_hi = R_hi)
}

# run mini func
R_sum <- summarize_R_matrices(posterior_draws, var = "R_nb")
R_med <- R_sum$R_med
R_lo  <- R_sum$R_lo
R_hi  <- R_sum$R_hi

# check
R_med
  
##############################################################
# Posterior group expectations for RPQ, Memory, and Biomarkers
##############################################################

# Extract probabilities
bio_tb <- posterior_draws %>% tidybayes::spread_draws(P_bio_grp[i, g, k]) %>%
  rename(prob = P_bio_grp)
rpq_tb <- posterior_draws %>% tidybayes::spread_draws(P_rpq_grp[i, g, k]) %>%
  rename(prob = P_rpq_grp)

# Sanity checks so names align with the saved draws
I_bio <- max(bio_tb$i); K_bio <- max(bio_tb$k)
I_rpq <- max(rpq_tb$i); K_rpq <- max(rpq_tb$k)
stopifnot(length(meta$bio_names)      == I_bio)
stopifnot(length(meta$rpq_names)      == I_rpq)
stopifnot(length(meta$bio_cat_labels) == K_bio)
stopifnot(length(meta$rpq_cat_labels) == K_rpq)

# Attach  labels
bio_tb <- bio_tb %>%
  mutate(
    item_name     = factor(meta$bio_names[i],      levels = sort(unique(meta$bio_names))),
    category_name = factor(meta$bio_cat_labels[k], levels = meta$bio_cat_labels),
    group         = factor(meta$group_labels[g],   levels = meta$group_labels),
    domain        = "Biomarker"
  )

rpq_tb <- rpq_tb %>%
  mutate(
    item_name     = factor(meta$rpq_names[i],      levels = sort(unique(meta$rpq_names))),
    category_name = factor(meta$rpq_cat_labels[k], levels = meta$rpq_cat_labels),
    group         = factor(meta$group_labels[g],   levels = meta$group_labels),
    domain        = "RPQ"
  )

plot_df <- bind_rows(bio_tb, rpq_tb)

# Plot
bio_fig <- ggplot(filter(plot_df, domain == "Biomarker"),
                  aes(x = prob * 100, y = fct_rev(item_name), color = group, fill = group)) +
  tidybayes::stat_pointinterval(.width = 0.9, point_size = 1.5,
                                position = position_dodge(width = 0.5)) +
  facet_grid(~ category_name, scales = "free") +
  labs(x = "Probability (%)", y = NULL) +
  theme_bw() +
  scale_color_manual(values = c("Breachers" = "darkgreen", "Controls" = "lightgreen")) +
  scale_fill_manual(values  = c("Breachers" = "darkgreen", "Controls" = "lightgreen")) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_rect(fill = "white", color = NA),
        strip.text.x.top = element_text(face = 'bold', size = 10),
        axis.title.x = element_text(face = "bold", size = 10),
        axis.text.y   = element_text(face = "bold"))

ggsave("supplementary_figure1.pdf",  plot = bio_fig, width = 8, height = 6, dpi = 600)
ggsave("bio_fig.png",  plot = bio_fig, width = 8, height = 6, dpi = 600)

rpq_fig <- ggplot(filter(plot_df, domain == "RPQ"),
                  aes(x = prob * 100, y = fct_rev(item_name), color = group, fill = group)) +
  tidybayes::stat_pointinterval(.width = 0.9, point_size = 1.5,
                                position = position_dodge(width = 0.5)) +
  facet_grid(~ category_name, scales = "free") +
  labs(x = "Probability (%)", y = NULL) +
  theme_bw() +
  scale_color_manual(values = c("Breachers" = "darkgreen", "Controls" = "lightgreen")) +
  scale_fill_manual(values  = c("Breachers" = "darkgreen", "Controls" = "lightgreen")) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_rect(fill = "white", color = NA),
        strip.text.x.top = element_text(face = 'bold', size = 10),
        axis.title.x = element_text(face = "bold", size = 10),
        axis.text.y   = element_text(face = "bold"))

ggsave("supplementary_figure2.pdf", plot = rpq_fig, width = 8, height = 6, dpi = 600)
ggsave("rpq_fig.png", plot = rpq_fig, width = 8, height = 6, dpi = 600)

###################
# Memory plotting 
###################

# Start with prepping the group expectations of memory
# Pull memory model parameters

## Prior
mem_alpha_prior <- prior_post_df[, grepl("alpha_nb_intercept", colnames(prior_post_df))]
beta_nb_nd_prior <- prior_post_df[, grepl("beta_nb_nd", colnames(prior_post_df))]

mem_g0_prior <- sapply(1:3, function(x) mem_alpha_prior[,x] + (beta_nb_nd_prior[,x] * nd_g0_prior))
mem_g1_prior <- sapply(1:3, function(x) mem_alpha_prior[,x] + (beta_nb_nd_prior[,x] * nd_g1_prior))

# Convert to dataframes
mem_g0_prior_df <- data.frame(t(do.call(rbind, mem_g0_prior)))
colnames(mem_g0_prior_df) <- c("1-Back", "2-Back", "3-Back")
mem_g1_prior_df <- data.frame(t(do.call(rbind, mem_g1_prior)))
colnames(mem_g1_prior_df) <- c("1-Back", "2-Back", "3-Back")

# Create contrasts
contrast_prior_df <- mem_g1_prior_df - mem_g0_prior_df

# Put to long form for plotting
mem_g0_prior_df$Sample <- "Prior"
mem_g0_prior_df$Group  <- "Controls"
mem_g1_prior_df$Sample <- "Prior"
mem_g1_prior_df$Group  <- "Breachers"

prior_long <- rbind(
  transform(mem_g0_prior_df, Sample = "Prior", Group = "Controls"),
  transform(mem_g1_prior_df, Sample = "Prior", Group = "Breachers")
)

# Factor where necessary
prior_long$Sample <- factor(prior_long$Sample, levels = c("Prior","Posterior"))
prior_long$Group  <- factor(prior_long$Group,  levels = c("Controls","Breachers"))

## Posterior
mem_alpha <- posterior_df[, grepl("alpha_nb_intercept", colnames(posterior_df))]
beta_nb_nd <- posterior_df[, grepl("beta_nb_nd", colnames(posterior_df))]

# Combine with previously created nd_g0 and nd_g1, which are now passed as data
mem_g0 <- sapply(1:3, function(x) mem_alpha[,x] + (beta_nb_nd[,x] * nd_g0))
mem_g1 <- sapply(1:3, function(x) mem_alpha[,x] + (beta_nb_nd[,x] * nd_g1))

# Convert to dataframes
mem_g0_df <- data.frame(t(do.call(rbind, mem_g0)))
colnames(mem_g0_df) <- c("1-Back", "2-Back", "3-Back")
mem_g1_df <- data.frame(t(do.call(rbind, mem_g1)))
colnames(mem_g1_df) <- c("1-Back", "2-Back", "3-Back")

# Create contrasts
contrast_df <- mem_g1_df - mem_g0_df

# Put to long form for plotting
mem_g0_df$Sample <- "Posterior"
mem_g0_df$Group  <- "Controls"
mem_g1_df$Sample <- "Posterior"
mem_g1_df$Group  <- "Breachers"

posterior_long <- rbind(
  transform(mem_g0_df, Sample = "Posterior", Group = "Controls"),
  transform(mem_g1_df, Sample = "Posterior", Group = "Breachers")
)

# Factor where necessary
posterior_long$Sample <- factor(posterior_long$Sample, levels = c("Prior","Posterior"))
posterior_long$Group  <- factor(posterior_long$Group,  levels = c("Controls","Breachers"))

# Merge prior and posterior
mem_long <- rbind(prior_long, posterior_long)

# Plot
plot_nback_histograms <- function(mem_long,
                                  items = c("1-Back","2-Back","3-Back"),
                                  png_file = "supplementary_figure3_hist.png",
                                  pdf_file = NULL,
                                  width = 10, height = 4, res = 600,
                                  bins = 80, binwidth = NULL) {

  get_vec <- function(sample, group, item) {
    x <- mem_long[mem_long$Sample == sample & mem_long$Group == group, item, drop = TRUE]
    x[is.finite(x)]
  }
  
  dens_max <- function(x, breaks) {
    if (length(x) < 2) return(0)
    h <- hist(x, breaks = breaks, plot = FALSE) 
    max(h$density, na.rm = TRUE)
  }
  
  draw_once <- function() {
    op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
    par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), cex.lab = 0.9)
    
    for (p in seq_along(items)) {
      item <- items[p]
      
      ctrl_post  <- get_vec("Posterior", "Controls", item)
      brea_post  <- get_vec("Posterior", "Breachers", item)
      ctrl_prior <- get_vec("Prior",     "Controls", item)
      brea_prior <- get_vec("Prior",     "Breachers", item)
      
      allx <- c(ctrl_post, brea_post, ctrl_prior, brea_prior)
      xlim <- range(allx, na.rm = TRUE)
      
      # breaks: either fixed binwidth or fixed number of bins
      if (!is.null(binwidth)) {
        breaks <- seq(floor(xlim[1]/binwidth)*binwidth,
                      ceiling(xlim[2]/binwidth)*binwidth,
                      by = binwidth)
      } else {
        breaks <- seq(xlim[1], xlim[2], length.out = bins + 1)
      }
      
      ymax <- 1.05 * max(
        dens_max(ctrl_post,  breaks),
        dens_max(brea_post,  breaks),
        dens_max(ctrl_prior, breaks),
        dens_max(brea_prior, breaks)
      )
      
      plot(NA, NA,
           xlim = xlim, ylim = c(0, ymax),
           xlab = paste(item, "Score"),
           ylab = if (p == 1) "Density" else "",
           main = "", frame.plot = FALSE)
      
      hist(ctrl_prior, breaks = breaks, freq = FALSE, add = TRUE,
           col = grDevices::adjustcolor("lightgrey", alpha.f = 0.35),
           border = NA)
      hist(brea_prior, breaks = breaks, freq = FALSE, add = TRUE,
           col = grDevices::adjustcolor("grey40", alpha.f = 0.18),
           border = NA)
      
      hist(ctrl_post, breaks = breaks, freq = FALSE, add = TRUE,
           col = grDevices::adjustcolor("lightgreen", alpha.f = 0.40),
           border = grDevices::adjustcolor("darkgreen", alpha.f = 0.85),
           lwd = 0.35)
      hist(brea_post, breaks = breaks, freq = FALSE, add = TRUE,
           col = grDevices::adjustcolor("darkgreen", alpha.f = 0.4),
           border = grDevices::adjustcolor("black", alpha.f = 0.70),
           lwd = 0.35)
      
      # panel letter
      mtext(LETTERS[p], side = 3, line = 0.5, adj = 0, font = 2)
      
      # legend only on first panel
      if (p == 1) {
        legend("topright", inset = c(-0.02, 0), bty = "n", cex = 1,
               legend = c("Controls (Posterior)", "Breachers (Posterior)",
                          "Controls (Prior)",     "Breachers (Prior)"),
               pch = c(15, 15, 15, 15),
               pt.cex = 1.5,
               col = c(grDevices::adjustcolor("lightgreen", 0.9),
                       grDevices::adjustcolor("darkgreen", 0.9),
                       grDevices::adjustcolor("lightgrey", 0.75),
                       grDevices::adjustcolor("grey40",   0.6)))
      }
    }
  }
  
  if (!is.null(pdf_file)) {
    grDevices::pdf(pdf_file, width = width, height = height, useDingbats = FALSE)
    draw_once()
    dev.off()
  }
  
  if (!is.null(png_file)) {
    grDevices::png(png_file, width = width, height = height, units = "in", res = res)
    draw_once()
    dev.off()
  }
}

# run helper
plot_nback_histograms(mem_long,
                      png_file = "supplementary_figure3_hist.png",
                      width = 10, height = 4, res = 600,
                      bins = 80)   # increase bins for thinner bars



#################################
# Contrasts for results reporting
#################################

# Create contrast_df
keys <- c("domain","item_name","category_name",".draw")
g1 <- subset(plot_df, group == "Breachers", select = c(keys, "prob"))
g0 <- subset(plot_df, group == "Controls",  select = c(keys, "prob"))
names(g1)[names(g1)=="prob"] <- "p1"
names(g0)[names(g0)=="prob"] <- "p0"
contrast_df <- merge(g1, g0, by = keys, all = FALSE)
contrast_df$contrast <- contrast_df$p1 - contrast_df$p0

# Group keys
grp_keys <- intersect(names(contrast_df),
                      c("domain","item_name","category_name","category"))

# Summarize func
statfun <- function(x) c(
  mean       = mean(x, na.rm = TRUE),
  lo90       = unname(quantile(x, 0.05, na.rm = TRUE)),
  hi90       = unname(quantile(x, 0.95, na.rm = TRUE)),
  pprob_above0  = mean(x > 0, na.rm = TRUE)
)

# Aggregate
agg <- aggregate(contrast_df$contrast, by = contrast_df[grp_keys], FUN = statfun)

# For results reporting, the group summaries
agg_g0 <- aggregate(contrast_df$p0, by = contrast_df[grp_keys], FUN = statfun)
agg_g1 <- aggregate(contrast_df$p1, by = contrast_df[grp_keys], FUN = statfun)

stats <-
  if (is.matrix(agg$x)) {
    as.data.frame(agg$x)
  } else {
    as.data.frame(do.call(rbind, agg$x))
  }

# Create final stats table
contrast_stats <- cbind(agg[grp_keys], stats)

# For group level stats summaries
stats_g0 <-
  if (is.matrix(agg_g0$x)) {
    as.data.frame(agg_g0$x)
  } else {
    as.data.frame(do.call(rbind, agg_g0$x))
  }

# Create final stats table
group_0_stats <- cbind(agg_g0[grp_keys], stats_g0)

stats_g1 <-
  if (is.matrix(agg_g1$x)) {
    as.data.frame(agg_g1$x)
  } else {
    as.data.frame(do.call(rbind, agg_g1$x))
  }

# Create final stats table
group_1_stats <- cbind(agg_g1[grp_keys], stats_g1)

group_stats <- merge(group_0_stats[-c(7)], group_1_stats[-c(7)], 
                     by = c("domain","item_name","category_name"))


# Plot bio
contrast_bio <- ggplot(contrast_df[contrast_df$domain=="Biomarker",], 
                       aes(y = fct_rev(item_name), x = contrast * 100,
                           fill = contrast)) +
  stat_halfeye(
    aes(fill = after_stat(x > 0)),   # fill green by sign of contrast
    slab_alpha = 0.8, adjust = 0.8, .width = c(0.5, 0.8, 0.95)
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "darkgreen", `FALSE` = "lightgreen"),
    guide = "none"
  ) +
  geom_vline(xintercept = 0, linetype = 3, linewidth = 0.25) + xlim(-15,15) + 
  facet_grid(.~ category_name, space = "free_y", scales = "free_y") +
  labs(x = "Posterior Contrasts (Breacher - Control)", y = "") +
  theme_bw() + panel_border() +
  theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text.x.top = element_text(face = 'bold', size = 10),
    strip.text.y = element_text(face = 'bold', size = 8),
    axis.title.x = element_text(size = 10, face = 'bold'),
    axis.text.y  = element_text(face = 'bold', size = 8),
    axis.text.x  = element_text(face = 'bold', size = 10),
    legend.position = "top", legend.title = element_blank(),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )
contrast_bio

ggsave("contrast_bio.pdf", plot = contrast_bio, width = 7, height = 10, dpi = 600)

# Plot rpq
contrast_rpq <- ggplot(contrast_df[contrast_df$domain=="RPQ",], 
                       aes(y = fct_rev(item_name), x = contrast * 100,
                           fill = contrast)) +
  stat_halfeye(
    aes(fill = after_stat(x > 0)),   # fill green by sign of contrast
    slab_alpha = 0.8, adjust = 0.8, .width = c(0.5, 0.8, 0.95)
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "darkgreen", `FALSE` = "lightgreen"),
    guide = "none"
  ) +
  geom_vline(xintercept = 0, linetype = 3, linewidth = 0.25) + xlim(-20, 20) + 
  facet_grid(.~ category_name, space = "free_y", scales = "free_y") +
  labs(x = "Posterior Contrasts (Breacher - Control)", y = "") +
  theme_bw() + panel_border() +
  theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text.x.top = element_text(face = 'bold', size = 10),
    strip.text.y = element_text(face = 'bold', size = 8),
    axis.title.x = element_text(size = 10, face = 'bold'),
    axis.text.y  = element_text(face = 'bold', size = 8),
    axis.text.x  = element_text(face = 'bold', size = 10),
    legend.position = "top", legend.title = element_blank(),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

contrast_rpq
ggsave("contrast_rpq.pdf", plot = contrast_rpq, width = 7, height = 10, dpi = 600)