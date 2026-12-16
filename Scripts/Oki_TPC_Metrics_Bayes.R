#####Okinawa Bulk Coral Physiology 2025
###Bayesian analysis of TPC metrics
##Maya Powell
#Created November 3rd 2026

#### Setup ####

library(tidyverse)
library(here)
library(ggpubr)
library(patchwork)
library(brms)
library(tidybayes)
library(posterior)
library(performance)
library(vegan)
library(pairwiseAdonis)

seed    <- 8
out_dir <- here("Output/TPC_Metrics_Bayes") #figures and tables
mod_dir <- here("Data/Bayes_TPC_Metrics/models") #saved model fits
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mod_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(theme_classic(base_size = 18))

species_colors <- c(
  "Acropora hyacinthus" = '#d8aedd',
  "Echinopora lamellosa" = '#ba7999',
  "Favites complanata"   = '#dd4124',
  "Montipora aequituberculata" = '#ed8b00',
  "Montipora vietnamensis" = '#efbc82',
  "Pachyseris rugosa" = '#edd746',
  "Pocillopora grandis" = '#d0e2af',
  "Porites cylindrica" = '#45681e',
  "Porites rus" = '#7bbcd5',
  "Turbinaria frondens" = '#00496f'
)

#### Read in data ####

all_tpc <- read.csv(here("Data/RespoFiles/TPC/bayes_params_clean.csv"))
all_tpc$full_species <- gsub('eydouxi', 'grandis', all_tpc$full_species)

#One set of columns per rate type (GP, NP, R), renamed with a suffix
get_rate <- function(pr, suffix) {
  all_tpc |>
    filter(PR == pr) |>
    select(frag_ID, topt = T_opt_median, e = e_median,
           rmax = rmax_median, breadth = breadth_median) |>
    rename_with(\(x) paste0(x, "_", suffix), -frag_ID)
}

phys_meta <- read.csv(here("Data", "Physiology", "Physio_meta_all.csv"))

tpc <- get_rate("GrossPhoto", "gp") |>
  left_join(get_rate("NetPhoto", "np"),    by = "frag_ID") |>
  left_join(get_rate("Respiration", "r"),  by = "frag_ID") |>
  left_join(phys_meta, by = "frag_ID") |>
  mutate(breadth_np_log = log(breadth_np)) #transform bc NP breadth is right-skewed

#topt_r, r34, breadth_r are NOT included: no fragment had a respiration peak in our data - extrapolation
#for r - add in rate at 34C, and keep e_r
r34 <- read_csv(here("Data", "RespoFiles", "TPC", "bayes_rates_PR.csv")) |>
  filter(temp_c_value == 34) |>
  select(frag_ID, r34 = R_median)

tpc <- tpc |> left_join(r34, by = "frag_ID")

#Metrics to analyse
metrics <- c("topt_gp", "topt_np",
             "e_gp", "e_np", "e_r",
             "rmax_gp", "rmax_np", "r34",
             "breadth_gp", "breadth_np_log")

#### Outliers ####
#Within each metric, each value is compared to its species median.
#Values with a robust (MAD-based) z-score > 3 are flagged (Leys et al. 2013)
#and set to NA for that metric only (the rest of the fragment is kept).

outliers <- tpc |>
  select(frag_ID, full_species, all_of(metrics)) |>
  pivot_longer(all_of(metrics), names_to = "metric") |>
  filter(!is.na(value)) |>
  group_by(metric, full_species) |>
  mutate(resid = value - median(value)) |>
  group_by(metric) |>
  mutate(outlier = as.logical(check_outliers(resid, method = "zscore_robust", threshold = 3))) |>
  ungroup()

#outliers |> filter(outlier) #can look at outlier values

tpc_clean <- tpc |>
  pivot_longer(all_of(metrics), names_to = "metric") |>
  left_join(outliers |> select(frag_ID, metric, outlier), by = c("frag_ID", "metric")) |>
  mutate(value = if_else(outlier %in% TRUE, NA_real_, value)) |>
  select(-outlier) |>
  pivot_wider(names_from = metric, values_from = value)

#### Data checks ####

tpc_long <- tpc_clean |> pivot_longer(all_of(metrics), names_to = "metric")

#histograms
ggplot(tpc_long, aes(value)) +
  geom_histogram() +
  facet_wrap(~metric, scales = "free")

#qq plots
ggplot(tpc_long, aes(sample = value)) +
  stat_qq() + stat_qq_line() +
  facet_wrap(~metric, scales = "free")

#normality test
tpc_long |>
  group_by(metric) |>
  summarise(p = shapiro.test(value)$p.value)

# 1 breadth_gp     0.208
# 2 breadth_np_log 0.546
# 3 e_gp           0.396
# 4 e_np           0.478
# 5 e_r            0.689
# 6 r34            0.161
# 7 rmax_gp        0.973
# 8 rmax_np        0.728
# 9 topt_gp        0.449
# 10 topt_np       0.118

#### Bayesian models ####
#One model per metric: metric ~ species (Gaussian)
#Prior on species differences: Normal(0, 2.5 * SD(y)), in the metric's own units.
#This is weakly informative: it allows any realistic difference between species.

d <- tpc_clean |> mutate(full_species = factor(full_species))

#Data for one metric (drops NAs)
metric_data <- function(m) {
  d |>
    transmute(full_species, y = .data[[m]]) |>
    filter(!is.na(y)) |>
    droplevels()
}

fit_model <- function(m) {
  dm <- metric_data(m)
  brm(
    y ~ full_species,
    family  = gaussian(),
    data    = dm,
    prior   = prior_string(sprintf("normal(0, %s)", signif(2.5 * sd(dm$y), 3)), class = "b"),
    chains  = 4, iter = 10000, warmup = 2000, cores = 4,
    control = list(adapt_delta = 0.95),
    seed    = seed,
    file    = file.path(mod_dir, m), #saves the fit; re-running loads it instead of refitting
    file_refit = "on_change" #refits only if the data or model change
  )
}

##THIS STEP RUNS THE MODELS AND TAKES A WHILE (~10 min)
fits <- map(set_names(metrics), fit_model)

map(fits, summary)

#### Diagnostics ####

##Rhat and ESS
#Rhat: do the 4 chains agree? Good if < 1.01
#Bulk ESS: effective number of independent draws for the median/mean. Good if > 400
#Tail ESS: same, for the 95% interval limits. Good if > 400
diagnostics <- imap_dfr(fits, \(fit, m)
                        summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail") |>
                          filter(str_detect(variable, "^b_|^sigma$")) |>   #model parameters only
                          mutate(metric = m, .before = 1)) |>
  mutate(rhat_flag     = if_else(rhat < 1.01,    "good", "bad"),
         ess_bulk_flag = if_else(ess_bulk > 400, "good", "bad"),
         ess_tail_flag = if_else(ess_tail > 400, "good", "bad"))

#diagnostics
#diagnostics |> filter(if_any(ends_with("_flag"), \(x) x == "bad"))   #anything to worry about?
#all look great yayyyyy!!
#max Rhat: 1.0005699
#min ess bulk: 7602.232
#min ess tail: 12292.82

write_csv(diagnostics, file.path(out_dir, "model_diagnostics.csv"))

##Posterior predictive checks
#Does data simulated from the model look like the real data?
#Top: all data. Bottom: by species. The dark line (data) should sit within the light lines (simulations).

#### Posterior predictive (pp!) checks by species ####
pp_species <- function(fit, m) {
  p1 <- pp_check(fit, ndraws = 100) +
    ggtitle(paste(m))
  p2 <- pp_check(fit, type = "dens_overlay_grouped",
                 group = "full_species", ndraws = 50) +
    facet_wrap(~group, scales = "free") +
    ggtitle("Density by species")
  p <- p1 / p2 + plot_layout(heights = c(1, 2))
  ggsave(here("Output/TPC_Metrics_Bayes", paste0(m, "_ppcheck.png")), p, width = 12, height = 10)
  p
}

pp_plots <- imap(fits, pp_species)
#pp_plots$topt_gp

#### Species estimates and contrasts ####

#Posterior draws of each species mean
get_epred <- function(fit, m) {
  sp   <- levels(metric_data(m)$full_species)
  newd <- tibble(full_species = factor(sp, levels = sp))
  fit |>
    epred_draws(newdata = newd) |>
    ungroup() |>
    mutate(metric = m)
}

AllEpred <- imap_dfr(fits, get_epred)

#Species medians + 95% credible intervals
SpeciesEst <- AllEpred |>
  group_by(metric, full_species) |>
  median_qi(.epred)

write_csv(SpeciesEst, file.path(out_dir, "species_estimates.csv"))

#All pairwise differences between species
#pd = probability of direction (how sure we are the difference is > 0 or < 0)
#excludes_zero = TRUE if the 95% interval of the difference does not include 0
get_contrasts <- function(m) {
  AllEpred |>
    filter(metric == m) |>
    compare_levels(.epred, by = full_species, comparison = "pairwise") |>
    group_by(contrast = full_species) |>
    summarise(median = median(.epred),
              lower  = quantile(.epred, 0.025),
              upper  = quantile(.epred, 0.975),
              pd     = max(mean(.epred > 0), mean(.epred < 0)),
              .groups = "drop") |>
    mutate(metric = m, excludes_zero = sign(lower) == sign(upper), .before = 1)
}

AllContrasts <- map_dfr(metrics, get_contrasts)
#for breadth_np_log, differences are on the log scale; exp(median) = ratio between species

write_csv(AllContrasts, file.path(out_dir, "species_contrasts.csv"))

#### Species plots: raw data + posterior estimates ####

metric_labels <- list(
  topt_gp = "Thermal optimum (°C)",
  topt_np = "Thermal optimum (°C)",
  e_gp = "Activation energy (eV)",
  e_np = "Activation energy (eV)",
  e_r  = "Activation energy (eV)",
  rmax_gp = expression("Rate max" ~ (mu*mol ~ cm^{-2} ~ hr^{-1})),
  rmax_np = expression("Rate max" ~ (mu*mol ~ cm^{-2} ~ hr^{-1})),
  r34  = expression("Rate at 34 °C" ~ (mu*mol ~ cm^{-2} ~ hr^{-1})),
  breadth_gp = "Thermal breadth (°C)",
  breadth_np_log = "Thermal breadth (°C)"
)

plot_species <- function(m) {
  is_log <- str_detect(m, "_log$")   #log metrics are plotted back in original units
  
  ep <- AllEpred |>
    filter(metric == m) |>
    mutate(est = if (is_log) exp(.epred) else .epred)
  
  #Order species from lowest to highest posterior median
  sp_order <- ep |>
    group_by(full_species) |>
    summarise(med = median(est)) |>
    arrange(med) |>
    pull(full_species) |>
    as.character()
  
  raw_d <- metric_data(m) |>
    mutate(y = if (is_log) exp(y) else y)
  
  p <- ggplot(mapping = aes(x = factor(full_species, levels = sp_order))) +
    # geom_jitter(data = raw_d, aes(y = y, color = full_species),
    #             width = 0.25, height = 0, size = 2.5, alpha = 0.8) +
    # stat_pointinterval(data = ep, aes(y = est),
    #                    .width = c(0.5, 0.95), point_interval = median_qi,
    #                    color = "black", point_size = 1.8,
    #                    show.legend = FALSE) +
    geom_point(data = raw_d, aes(y = y, color = full_species),
                size = 2.5, alpha = 0.8) +
    stat_halfeye(data = ep, aes(y = est, fill = full_species),
                 position = position_nudge(x = 0.25), width = 0.5,
                 .width = c(0.5, 0.95), slab_alpha = 0.5, point_size = 1.8,
                 show.legend = FALSE) +
    scale_fill_manual(values = species_colors, guide = "none") +
    scale_color_manual(values = species_colors, breaks = sp_order, name = "Species") +
    labs(x = NULL, y = metric_labels[[m]]) +
    theme_classic(base_size = 14) +
    theme(axis.text.x  = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(face = "italic"))
  
  if (is_log) p <- p + scale_y_log10()
  p
}

species_plots <- map(set_names(metrics), plot_species)

iwalk(species_plots, \(p, m)
      ggsave(file.path(out_dir, paste0(m, "_species_bayes.png")), p, width = 8, height = 4.5))

### Save plots ###
tpc_schematic <- readRDS(here("Output/Okinawa_Map/tpc_schematic.rds"))

tpc_top <- ggarrange(species_plots$topt_gp, species_plots$rmax_gp, 
                     species_plots$e_gp,
                     ncol = 3, nrow = 1, 
                     legend = "none", common.legend = TRUE,
                     labels = c("A","B","C"),
                     font.label = list(size = 20, color = "black"))
tpc_bottom <- ggarrange(species_plots$breadth_gp,tpc_schematic,
                        ncol = 2, nrow = 1, widths = c(1.45,1),
                        legend = "right", common.legend = F,
                        labels = c("D","E"),
                        font.label = list(size = 20, color = "black"))
tpc_metrics_main_bayes <- ggarrange(tpc_top,tpc_bottom, ncol = 1, nrow = 2)

ggsave(file.path(out_dir, "tpc_metrics_gp_main_bayes.png"), tpc_metrics_main_bayes, h = 6, w = 10)

tpc_metrics_supp_bayes <- ggarrange(species_plots$topt_np, species_plots$rmax_np, species_plots$e_np, species_plots$breadth_np,
                                    species_plots$r34, species_plots$e_r,
                                    ncol = 3, nrow = 2, legend = "right", common.legend = TRUE,
                                    labels = c("A","B","C","D","E","F"),
                                    font.label = list(size = 20, color = "black"))
#tpc_metrics_supp_bayes
ggsave(file.path(out_dir, "tpc_metrics_supp_bayes.png"), tpc_metrics_supp_bayes, h = 7, w = 12)

#### Ordination plot of data ####

#load metadata

#separate out data, make sure to put frag_ID as rownames so you can re-join with metadata later
topt_r_data <- tpc %>% select(frag_ID, topt_r, e_r, r34) %>% column_to_rownames("frag_ID")
topt_np_data <- tpc %>% select(frag_ID, topt_np, e_np, rmax_np, breadth_np) %>% 
  drop_na() |> 
  column_to_rownames("frag_ID")
topt_gp_data <- tpc %>% select(frag_ID, topt_gp, e_gp, rmax_gp, breadth_gp) %>% 
  drop_na() |> 
  column_to_rownames("frag_ID")
#make them matrices
topt_r <- as.matrix(topt_r_data)
topt_np <- as.matrix(topt_np_data)
topt_gp <- as.matrix(topt_gp_data)
#quick glance at data to look for strong patterns
pairs(x = topt_r, gap = 0, cex.labels = 0.5) #look similar even between metrics
#scale across variable types
topt_r <- scale(topt_r)
topt_np <- scale(topt_np)
topt_g <- scale(topt_gp)
#generate pca data
pca_topt_r <- prcomp(topt_r)
pca_topt_np <- prcomp(topt_np)
pca_topt_gp <- prcomp(topt_gp)
#collapse PCA data
pc_axes_r <- as.data.frame(pca_topt_r$x)
pc_axes_np <- as.data.frame(pca_topt_np$x)
pc_axes_gp <- as.data.frame(pca_topt_gp$x)
#add frag_ID back
pc_axes_r$frag_ID <- rownames(pc_axes_r) 
pc_axes_np$frag_ID <- rownames(pc_axes_np) 
pc_axes_gp$frag_ID <- rownames(pc_axes_gp) 
#put it back with metadata
pca_r <- pc_axes_r %>% left_join(phys_meta, by = "frag_ID")
pca_np <- pc_axes_np %>% left_join(phys_meta, by = "frag_ID")
pca_gp <- pc_axes_gp %>% left_join(phys_meta, by = "frag_ID")

topt_fit_r <- envfit(pca_topt_r$x[, c("PC1", "PC2")], topt_r_data, permutations = 999, na.rm = TRUE)
topt_fit_np <- envfit(pca_topt_np$x[, c("PC1", "PC2")], topt_np_data, permutations = 999, na.rm = TRUE)
topt_fit_gp <- envfit(pca_topt_gp$x[, c("PC1", "PC2")], topt_gp_data, permutations = 999, na.rm = TRUE)

#topt_fit #can look at p-values of data to see what is significant in driving differences

topt_scores_r <- as.data.frame(scores(topt_fit_r, display = "vectors")) %>% mutate(variable = rownames(.))
topt_scores_np <- as.data.frame(scores(topt_fit_np, display = "vectors")) %>% mutate(variable = rownames(.))
topt_scores_gp <- as.data.frame(scores(topt_fit_gp, display = "vectors")) %>% mutate(variable = rownames(.))

gp_pca_spp_arrows <- ggplot(pca_gp, aes(x = PC1, y = PC2, color = full_species, fill = full_species)) +
  scale_color_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  scale_fill_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  stat_ellipse(level = 0.00001, geom = "point", shape = 21) +
  #stat_ellipse(level = 0.95, alpha = 0, linewidth = 0)+
  geom_segment(data = topt_scores_gp,
               aes(x = 0, y = 0, xend = PC1*1, yend = PC2*1),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "black", inherit.aes = FALSE) +
  geom_text(data = topt_scores_gp,
            aes(x = PC1 * 1.2, y = PC2 * 1.2, label = variable),
            color = "black", size = 5, inherit.aes = FALSE) +
  theme_classic(base_size = 18)

gp_pca_spp_arrows

#ggsave(here("Output", "Physiology", "gp_pca_spp_arrows.png"), gp_pca_spp_arrows, h = 8, w = 12)

np_pca_spp_arrows <- ggplot(pca_np, aes(x = PC1, y = PC2, color = full_species, fill = full_species)) +
  scale_color_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  scale_fill_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  stat_ellipse(level = 0.00001, geom = "point", shape = 21) +
  #stat_ellipse(level = 0.95, alpha = 0, linewidth = 0)+
  geom_segment(data = topt_scores_np,
               aes(x = 0, y = 0, xend = PC1*1, yend = PC2*1),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "black", inherit.aes = FALSE) +
  geom_text(data = topt_scores_np,
            aes(x = PC1 * 1.2, y = PC2 * 1.2, label = variable),
            color = "black", size = 5, inherit.aes = FALSE) +
  theme_classic(base_size = 18)

np_pca_spp_arrows
#ggsave(here("Output", "Physiology", "np_pca_spp_arrows.png"), np_pca_spp_arrows, h = 8, w = 12)


r_pca_spp_arrows <- ggplot(pca_r, aes(x = PC1, y = PC2, color = full_species, fill = full_species)) +
  scale_color_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  scale_fill_manual(values = species_colors, name = "Species", labels = function(x) parse(text = paste0("italic('", gsub("'", "\\\\'", x), "')")))+
  stat_ellipse(level = 0.00001, geom = "point", shape = 21) +
  #stat_ellipse(level = 0.95, alpha = 0.5, linewidth = 1)+
  geom_segment(data = topt_scores_r,
               aes(x = 0, y = 0, xend = PC1*1, yend = PC2*1),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "black", inherit.aes = FALSE) +
  geom_text(data = topt_scores_r,
            aes(x = PC1 * 1.2, y = PC2 * 1.2, label = variable),
            color = "black", size = 5, inherit.aes = FALSE) +
  theme_classic(base_size = 18)

r_pca_spp_arrows

#ggsave(here("Output", "Physiology", "r_pca_spp_arrows.png"), r_pca_spp_arrows, h = 8, w = 12)

### Dispersion and PERMANOVA stats ###

#generate distance matrix
np_dist <- vegdist(pca_topt_np$x, method = "euclidean")

set.seed(8)
#beta dispersion comparisons
bet.np <- betadisper(np_dist,pca_np$species)
anova(bet.np) 
#species: p= 0.7557
#plot(bet.phys)
#permutest(bet.phys, pairwise = TRUE, permutations = 999)

np_perm <- adonis2(np_dist ~ species, data = pca_np, permutations = 999)
np_perm
#species: R2 = 0.37422, F = 2.4585, p = 0.015 *
pw_comps_np <- pairwise.adonis2(np_dist ~ species, data=pca_np, permutations = 999)

#table of pairwise comparison output
pw_list_np <- pw_comps_np[names(pw_comps_np) != "parent_call"]
pw_table_np <- do.call(rbind, lapply(names(pw_list_np), function(nm) {
  df <- as.data.frame(pw_list_np[[nm]])
  df$Term <- rownames(df)
  df$comparison <- nm
  df[, c("comparison", "Term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)")]
}))

write.csv(pw_table_np, here("Output/Physiology/PERMANOVA_ord_pairwise_comparisons_np_tpc_params.csv"))

#gp
#generate distance matrix
gp_dist <- vegdist(pca_topt_gp$x, method = "euclidean")

#beta dispersion comparisons
bet.gp <- betadisper(gp_dist,pca_gp$species)
anova(bet.gp) 
#species: p= 0.3966

#plot(bet.phys)
#permutest(bet.phys, pairwise = TRUE, permutations = 999)

gp_perm <- adonis2(gp_dist ~ species, data = pca_gp, permutations = 999)
gp_perm
#species: 0.27322 1.5873  0.132

#pairwise.adonis2(gp_dist ~ morphology, data=pca_gp, permutations = 999)

#r
#generate distance matrix
r_dist <- vegdist(pca_topt_r$x, method = "euclidean")

#beta dispersion comparisons
bet.r <- betadisper(r_dist,pca_r$species)
anova(bet.r) 
#species: p= 0.6735

#plot(bet.phys)
#permutest(bet.phys, pairwise = TRUE, permutations = 999)

r_perm <- adonis2(r_dist ~ species, data = pca_r, permutations = 999)
r_perm
#0.21271 1.1708  0.302

#ggsave(here("Output", "Physiology", "physio_params_spp_arrows_nolabels.pdf"), pca_physio_spp_arrows, h = 8, w = 12)

#### All plots together ###
tpc_schematic <- readRDS(here("Output/Okinawa_Map/tpc_schematic.rds"))

np_plots_bayes <- ggarrange(species_plots$topt_np, species_plots$rmax_np, species_plots$e_np,
                            species_plots$breadth_np_log, tpc_schematic,
                            ncol = 3, nrow = 2, legend = "right", common.legend = TRUE,
                            labels = c("A", "B", "C", "D", "E"),
                            font.label = list(size = 20, color = "black"))
np_plots_bayes
ggsave(file.path(out_dir, "np_plots_bayes.pdf"), np_plots_bayes, h = 8, w = 16)

gp_r_plots_bayes <- ggarrange(species_plots$topt_gp, species_plots$rmax_gp, species_plots$e_gp, gp_pca_spp_arrows,
                              species_plots$r34, species_plots$e_r, r_pca_spp_arrows,
                              ncol = 4, nrow = 2, legend = "right", common.legend = TRUE,
                              labels = c("A", "B", "C", "D", "E", "F", "G"),
                              font.label = list(size = 20, color = "black"))
gp_r_plots_bayes
ggsave(file.path(out_dir, "gp_r_plots_bayes.pdf"), gp_r_plots_bayes, h = 8, w = 16)

all_tpc_metrics_bayes <- ggarrange(species_plots$topt_np, species_plots$rmax_np, species_plots$e_np, species_plots$breadth_np_log,
                                   species_plots$topt_gp, species_plots$rmax_gp, species_plots$e_gp, species_plots$breadth_gp,
                                   species_plots$r34, species_plots$e_r, tpc_schematic,
                                   np_pca_spp_arrows, gp_pca_spp_arrows, r_pca_spp_arrows,
                                   ncol = 4, nrow = 4, legend = "right", common.legend = TRUE,
                                   labels = LETTERS[1:14],
                                   font.label = list(size = 20, color = "black"))
all_tpc_metrics_bayes
ggsave(file.path(out_dir, "all_tpc_metrics_bayes.png"), all_tpc_metrics_bayes, h = 14, w = 20)

#### SYMBIONT GROUP MODELS (species as random effect) ####
#One model per metric: metric ~ symbiont group + (1 | species)
#Species is a random effect because symbiont type is largely host-specific:
#fragments of the same species are not independent evidence about symbionts.
#Symbiont estimates are for an "average" species, and their uncertainty
#accounts for how few species host each symbiont group.

#Collapse ITS2 majority types into broader groups
d <- d |>
  mutate(sym_group = case_when(
    Majority_ITS2 == "C15" ~ "C15",
    Majority_ITS2 %in% c("C1", "C1b", "C1/C42.2") ~ "C1",
    Majority_ITS2 == "C21a" ~ "C21a",
    Majority_ITS2 %in% c("C27", "C27/C50a") ~ "C27",
    Majority_ITS2 %in% c("C50a", "C50a/C50c", "C50a/C21a") ~ "C50",
    Majority_ITS2 == "D1" ~ "D1",
    TRUE ~ NA_character_),   #missing ITS2 dropped
    sym_group = factor(sym_group))

sym_colors <- c(C1 = "#3E7B31", C15 = "#CC79A7", C21a = "#E69F00", C27 = "#AFF6E7",
                C50 = "#0072B2", D1 = "#D55E00")

#Data for one metric (drops NAs and small groups)
sym_data <- function(m) {
  d |>
    transmute(full_species, sym_group, y = .data[[m]]) |>
    filter(!is.na(y), !is.na(sym_group), !sym_group == "D1") |>
    droplevels()
}

fit_sym_model <- function(m) {
  dm <- sym_data(m)
  brm(
    y ~ sym_group + (1 | full_species),
    family  = gaussian(),
    data    = dm,
    prior   = prior_string(sprintf("normal(0, %s)", signif(2.5 * sd(dm$y), 3)), class = "b"),
    chains  = 4, iter = 10000, warmup = 2000, cores = 4,
    control = list(adapt_delta = 0.99), #random effects with few groups need this
    seed    = seed,
    file    = file.path(mod_dir, paste0(m, "_sym_speciesRE")),
    file_refit = "on_change"
  )
}

##THIS STEP RUNS THE MODELS AND TAKES A WHILE
fits_sym <- map(set_names(metrics), fit_sym_model)

map(fits_sym, summary)

#### Symbiont model diagnostics ####

##Rhat and ESS (now including the species random-effect SD, sd_full_species__Intercept)
diagnostics_sym <- imap_dfr(fits_sym, \(fit, m)
                            summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail") |>
                              filter(str_detect(variable, "^b_|^sd_|^sigma$")) |>
                              mutate(metric = m, .before = 1)) |>
  mutate(rhat_flag     = if_else(rhat < 1.01,    "good", "bad"),
         ess_bulk_flag = if_else(ess_bulk > 400, "good", "bad"),
         ess_tail_flag = if_else(ess_tail > 400, "good", "bad"))

#diagnostics_sym |> filter(if_any(ends_with("_flag"), \(x) x == "bad"))   #anything to worry about?
#all look good
write_csv(diagnostics_sym, file.path(out_dir, "model_diagnostics_symbiont.csv"))

##Posterior predictive checks
pp_sym <- function(fit, m) {
  p1 <- pp_check(fit, ndraws = 100) +
    ggtitle(paste(m))
  p2 <- pp_check(fit, type = "dens_overlay_grouped",
                 group = "sym_group", ndraws = 50) +
    facet_wrap(~group, scales = "free") +
    ggtitle("Density by symbiont group")
  p <- p1 / p2 + plot_layout(heights = c(1, 2))
  ggsave(file.path(out_dir, paste0(m, "_ppcheck_symbiont.png")), p, width = 12, height = 10)
  p
}

pp_plots_sym <- imap(fits_sym, pp_sym)
#pp_plots_sym$topt_gp

#### Symbiont group estimates and contrasts ####

#Posterior draws of each symbiont group's mean, for an average species
#(re_formula = NA leaves out the species random effects)
get_epred_sym <- function(fit, m) {
  grps <- levels(sym_data(m)$sym_group)
  fit |>
    epred_draws(newdata = tibble(sym_group = factor(grps, levels = grps)), re_formula = NA) |>
    ungroup() |>
    mutate(metric = m)
}

SymEpred <- imap_dfr(fits_sym, get_epred_sym)

#Symbiont group medians + 95% credible intervals (log metrics are on the log scale here)
SymEst <- SymEpred |>
  group_by(metric, sym_group) |>
  median_qi(.epred)

write_csv(SymEst, file.path(out_dir, "symbiont_estimates.csv"))

#How much species vary within symbiont groups (SD of the species random effect)
species_sd <- imap_dfr(fits_sym, \(fit, m)
                       as_draws_df(fit) |>
                         summarise(median = median(sd_full_species__Intercept),
                                   lower  = quantile(sd_full_species__Intercept, 0.025),
                                   upper  = quantile(sd_full_species__Intercept, 0.975)) |>
                         mutate(metric = m, .before = 1))
species_sd

#All pairwise differences between symbiont groups
#pd = probability of direction; excludes_zero = 95% interval of the difference excludes 0
#For log metrics, ratio columns give exp(difference) = ratio between groups
get_contrasts_sym <- function(m) {
  SymEpred |>
    filter(metric == m) |>
    compare_levels(.epred, by = sym_group, comparison = "pairwise") |>
    group_by(contrast = sym_group) |>
    summarise(median = median(.epred),
              lower  = quantile(.epred, 0.025),
              upper  = quantile(.epred, 0.975),
              pd     = max(mean(.epred > 0), mean(.epred < 0)),
              .groups = "drop") |>
    mutate(metric = m, excludes_zero = sign(lower) == sign(upper), .before = 1)
}

SymContrasts <- map_dfr(metrics, get_contrasts_sym) |>
  mutate(across(c(median, lower, upper),
                \(x) if_else(str_detect(metric, "_log$"), exp(x), NA_real_),
                .names = "ratio_{.col}"))

SymContrasts |> filter(excludes_zero)
#none of them differ for TPC metrics

write_csv(SymContrasts, file.path(out_dir, "symbiont_contrasts.csv"))

#### Symbiont plots: raw data + posterior estimates ####
#Points = fragments, colored by species (shows which species make up each group)
#Halfeyes = posterior of each symbiont group's mean for an average species

plot_sym <- function(m) {
  is_log <- str_detect(m, "_log$")   #log metrics are plotted back in original units
  
  ep <- SymEpred |>
    filter(metric == m) |>
    mutate(est = if (is_log) exp(.epred) else .epred)
  
  #Order symbiont groups from lowest to highest posterior median
  grp_order <- ep |>
    group_by(sym_group) |>
    summarise(med = median(est)) |>
    arrange(med) |>
    pull(sym_group) |>
    as.character()
  
  raw_d <- sym_data(m) |>
    mutate(y = if (is_log) exp(y) else y)
  
  p <- ggplot(mapping = aes(x = factor(sym_group, levels = grp_order))) +
    geom_point(data = raw_d, aes(y = y, color = full_species),
               position = position_jitter(width = 0.1, height = 0, seed = 8),
               size = 2.5, alpha = 0.8) +
    stat_halfeye(data = ep, aes(y = est, fill = sym_group),
                 position = position_nudge(x = 0.3), width = 0.5,
                 .width = c(0.5, 0.95), slab_alpha = 1, point_size = 1.8,
                 show.legend = FALSE) +
    scale_fill_manual(values = sym_colors, guide = "none") +
    scale_color_manual(values = species_colors, name = "Species") +
    labs(x = "Symbiont Type", y = metric_labels[[m]]) +
    theme_classic(base_size = 14) +
    theme(panel.grid.minor = element_blank(),
          legend.text = element_text(face = "italic"))
  
  if (is_log) p <- p + scale_y_log10()
  p
}

sym_plots <- map(set_names(metrics), plot_sym)

iwalk(sym_plots, \(p, m)
      ggsave(file.path(out_dir, paste0(m, "_symbiont_bayes.png")), p, width = 8, height = 4.5))

##Supplementary figure of all symbiont for physio:
sym_tpc_plots <- ggarrange(sym_plots$topt_gp, sym_plots$rmax_gp, sym_plots$e_gp, sym_plots$breadth_gp,
                           sym_plots$topt_np, sym_plots$rmax_np, sym_plots$e_np, sym_plots$breadth_np,
                                    sym_plots$r34, sym_plots$e_r,
                                    ncol = 4, nrow = 3, legend = "right", common.legend = TRUE,
                                    labels = c("A","B","C","D","E","F","G","H","I","J"),
                                    font.label = list(size = 20, color = "black"))
ggsave(here("Output/TPC_Metrics_Bayes","sym_tpc_plots_supp_bayes.png"), sym_tpc_plots, h = 10, w = 15)
#not going to include this figure bc none are significant