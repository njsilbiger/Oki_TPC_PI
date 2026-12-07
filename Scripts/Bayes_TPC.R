#Bayesian thermal performance curves (TPCs) with bayesTPC
#Maya Powell
#
#What this script does:
#  1. Fits a Bayesian TPC to every fragment for net photosynthesis, gross photosynthesis
#     and respiration, then combines the results
#  2. Builds one table of convergence diagnostics (R-hat, bulk ESS, tail ESS) for every
#     parameter of every model, with a good/bad flag for each
#  3. Builds one table of parameter estimates (posterior median and 95% HPD interval),
#     including rmax and thermal breadth calculated from each fitted curve
#  4. Saves posterior predictive check (PPC) plots for every model in one PDF
#  5. Plots the fitted TPCs
#
#bayesTPC: https://github.com/johnwilliamsmithjr/bayesTPC
#paper:    https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.70004

library(here)
library(tidyverse)
library(nimble)     #does the MCMC sampling
library(bayesTPC)   #remotes::install_github("johnwilliamsmithjr/bayesTPC")
library(coda)       #HPD intervals
library(posterior)  #R-hat and ESS
library(bayesplot)  #posterior predictive check plots
library(ggpubr)     #combining plots

#### 1. SETUP ####

#The model: pawar_shsch, a Sharpe-Schoolfield curve with high-temperature inactivation.
#Parameters:
#  r_tref   rate at T_ref if there were no high-temperature inactivation (sets curve height)
#  e        activation energy (eV): how steeply the rate rises with temperature
#  e_h      deactivation energy (eV): how steeply the rate falls after the peak
#  T_opt    temperature of peak performance (ºC)
#  sigma.sq variance of the data around the curve
#Calculated from each fitted curve (not model parameters):
#  rmax     the rate at T_opt (peak performance)
#  breadth  width of the curve (ºC) where the rate is at least 80% of rmax.
#           Its cool edge (t_low80) often falls below 24.5 ºC, our lowest temperature,
#           so it is partly an extrapolation of the rising side of the curve.
get_default_model_specification("pawar_shsch")

T_REF     <- 27          #reference temperature (ºC), middle of our measured range (24.5-34)
NITER     <- 20000       #MCMC iterations per chain
BURN      <- 5000        #iterations discarded at the start of each chain (burn-in)
NCHAINS   <- 4           #independent chains; R-hat compares them
SAMPLER   <- "AF_slice"  #handles correlated parameters much better than the default "RW"
THIN_SAVE <- 100        #save every 200th draw to keep files small

TEMP_GRID    <- seq(15, 50, by = 0.1)  #temperatures used to find breadth on each curve
BREADTH_FRAC <- 0.8                    #breadth is measured at 80% of rmax

#Priors (nimble syntax; dgamma = shape, rate)
#e and e_h use weakly informative priors from coral literature
#(e: mean 0.5 eV; e_h: mean 4 eV) - flat priors gave poorly mixing chains
base_priors <- list(r_tref = "dunif(0, 5)",
                    e      = "T(dgamma(4, 8), 0, 1)",       #removes ~4% of the prior (e above 1 eV)
                    e_h    = "T(dgamma(2, 0.5), 1, 30)")    #keeps e_h above e, so the curve has a peak
priors_by_PR <- list(
  NetPhoto    = c(base_priors, T_opt = "dunif(24, 40)"),
  GrossPhoto  = c(base_priors, T_opt = "dunif(24, 40)"),
  Respiration = c(base_priors, T_opt = "dunif(24, 50)")  #respiration often peaks above 34 ºC
)

#Data: one row per measurement (PR = rate type, Values = rate, temp_c_value = temperature)
df_clean <- read_csv(here("Data", "RespoFiles", "TPC", "PnR_clean_no4.csv"))

#Species names for each fragment
species_meta <- read_csv(here("Data", "RespoFiles", "TPC", "Fragment_Measurements_TPC.csv")) |>
  distinct(frag_ID, .keep_all = TRUE) |>
  select(frag_ID, full_species, species_ID)

#### 2. HELPER FUNCTIONS ####

#Evaluate the fitted curve at temperature Temp for every posterior draw
tpc_formula <- get_formula("pawar_shsch")
eval_tpc <- function(draws, Temp) {
  eval(tpc_formula, envir = list(r_tref = draws$r_tref, e = draws$e,
                                 e_h = draws$e_h, T_opt = draws$T_opt,
                                 Temp = Temp, T_ref = T_REF))
}

#Median and 95% highest posterior density (HPD) interval of a set of draws
summ_draws <- function(x) {
  hpd <- HPDinterval(as.mcmc(x), prob = 0.95)
  tibble(median = median(x), lower = hpd[1], upper = hpd[2])
}

#95% HPD interval, in a form summarise_draws() can use (gives "lower" and "upper" columns)
hpd95 <- function(x) HPDinterval(as.mcmc(x), prob = 0.95)[1, ]

#rmax and breadth for every posterior draw.
#Each draw is a whole curve: evaluate it across TEMP_GRID, then find where it is >= 80% of rmax.
#Done in chunks of 5000 draws so the draws x temperatures matrix doesn't fill the memory.
curve_metrics <- function(draws) {
  chunks <- split(seq_len(nrow(draws)), ceiling(seq_len(nrow(draws)) / 5000))
  map_dfr(chunks, function(rows) {
    d      <- draws[rows, ]
    curves <- sapply(TEMP_GRID, \(t) eval_tpc(d, t))   #one row per draw, one column per temp
    rmax   <- eval_tpc(d, d$T_opt)                     #rate at each draw's own T_opt
    above  <- (curves >= BREADTH_FRAC * rmax) * 1      #1 where the curve is within 80% of rmax
    t_low  <- TEMP_GRID[max.col(above, ties.method = "first")]  #first temp at >= 80%
    t_high <- TEMP_GRID[max.col(above, ties.method = "last")]   #last temp at >= 80%
    tibble(rmax = rmax, breadth = t_high - t_low, t_low80 = t_low, t_high80 = t_high)
  })
}

#Simulate new datasets from the fitted model (for posterior predictive checks).
#The model's likelihood is a normal distribution truncated at 0, so we simulate from that.
#Returns a matrix: one row per simulated dataset, one column per observation.
simulate_yrep <- function(draws, temps, n_rep = 500) {
  d   <- draws[sample(nrow(draws), n_rep), ]
  mu  <- sapply(temps, \(t) eval_tpc(d, t))              #predicted mean for each draw x temp
  sdv <- sqrt(d$sigma.sq)                                #recycled down the columns
  u   <- runif(length(mu), pnorm(0, mu, sdv), 1)         #uniform above the truncation point
  matrix(qnorm(pmin(u, 1 - 1e-12), mu, sdv), nrow = n_rep)
}

#### 3. FIT THE MODELS ####
#Each b_TPC() call compiles C++ code that stays loaded in R, and R can only hold ~600 of these.
#So fit ONE rate type per R session:
#  set PR_TO_RUN -> run sections 1-3 -> restart R -> repeat for the other two rate types.

PR_TO_RUN <- "Respiration"   # "NetPhoto", "GrossPhoto" or "Respiration"

summary_list <- list()
draws_list   <- list()

for (frag in unique(df_clean$frag_ID[df_clean$PR == PR_TO_RUN])) {
  
  key <- paste(PR_TO_RUN, frag, sep = "_")
  message("Fitting ", key)
  
  my_df <- df_clean |> filter(PR == PR_TO_RUN, frag_ID == frag)
  dat   <- list(Trait = my_df$Values, Temp = my_df$temp_c_value)  #bayesTPC needs these names
  
  fit <- tryCatch(
    b_TPC(data = dat, model = "pawar_shsch",
          niter = NITER, burn = BURN, nchains = NCHAINS,
          samplerType = SAMPLER,
          constants = list(T_ref = T_REF),
          priors = priors_by_PR[[PR_TO_RUN]],
          verbose = FALSE),
    error = function(err) { message("Fit failed for ", key, ": ", conditionMessage(err)); NULL }
  )
  if (is.null(fit)) next
  
  draws <- as_draws_df(fit$samples)  #all draws, with chain labels
  
  #Add rmax and breadth for every draw, so they get estimates and diagnostics too
  m <- curve_metrics(draws)
  draws <- mutate_variables(draws, rmax = m$rmax, breadth = m$breadth,
                            t_low80 = m$t_low80, t_high80 = m$t_high80)
  
  #Estimates (median, 95% HPD) and convergence diagnostics for every parameter,
  #calculated from ALL draws
  summary_list[[key]] <- summarise_draws(draws, median, hpd95, "rhat", "ess_bulk", "ess_tail") |>
    mutate(PR = PR_TO_RUN, frag_ID = frag)
  
  #Save a thinned set of draws for plotting
  draws_list[[key]] <- as_tibble(thin_draws(draws, THIN_SAVE)) |>
    mutate(PR = PR_TO_RUN, frag_ID = frag)
}

##Save RDS of data - restart R to clear cache
saveRDS(list(summary = bind_rows(summary_list), draws = bind_rows(draws_list)),
        here("Data", "RespoFiles", "TPC", paste0("bayes_results_", PR_TO_RUN, ".rds")))

#### 4. COMBINE THE THREE RATE TYPES ####
#Run after all three rate types have been fitted and saved (rerun sections 1-2 first)

results <- map(c("NetPhoto", "GrossPhoto", "Respiration"),
               \(pr) readRDS(here("Data", "RespoFiles", "TPC", paste0("bayes_results_", pr, ".rds"))))

draws_all   <- map(results, "draws")   |> list_rbind()
summary_all <- map(results, "summary") |> list_rbind() |>
  rename(param = variable) |>
  left_join(species_meta, by = "frag_ID")

#### 5. MODEL DIAGNOSTICS ####
#R-hat:    do the chains agree? Good if < 1.01
#Bulk ESS: effective number of independent draws for the median. Good if > 400
#Tail ESS: effective number of independent draws for the 95% interval. Good if > 400

diagnostics <- summary_all |>
  mutate(rhat_flag     = if_else(rhat < 1.01,    "good", "bad"),
         ess_bulk_flag = if_else(ess_bulk > 400, "good", "bad"),
         ess_tail_flag = if_else(ess_tail > 400, "good", "bad")) |>
  select(PR, frag_ID, full_species, param,
         rhat, rhat_flag, ess_bulk, ess_bulk_flag, ess_tail, ess_tail_flag)

#diagnostics

#Quick overview: how many models pass each check, by rate type and parameter
diag_summary <- diagnostics |>
  group_by(PR, param) |>
  summarise(across(ends_with("_flag"), \(x) sum(x == "good")), n = n(), .groups = "drop")

write_csv(diagnostics, here("Data", "RespoFiles", "TPC", "bayes_diagnostics.csv"))

#### 6. PARAMETER ESTIMATES ####
#One row per model: posterior median and 95% HPD interval for each parameter.
#Only trust a model's estimates if its diagnostics above are good.

params_summary <- summary_all |>
  select(PR, frag_ID, full_species, species_ID, param, median, lower, upper) |>
  pivot_wider(names_from = param, values_from = c(median, lower, upper),
              names_glue = "{param}_{.value}") |>
  select(PR, frag_ID, full_species, species_ID,
         starts_with("T_opt_"), starts_with("rmax_"), starts_with("breadth_"),
         starts_with("e_"), starts_with("e_h_"), starts_with("r_tref_"),
         starts_with("t_low80_"), starts_with("t_high80_"), starts_with("sigma.sq_"))

#params_summary

write_csv(params_summary, here("Data", "RespoFiles", "TPC", "bayes_params.csv"))

#### 7. POSTERIOR PREDICTIVE CHECKS ####
#Simulate new data from each fitted model and compare it with the real data.
#If the model fits well, the real data should look like a typical simulated dataset.

plot_ppc <- function(pr, frag) {
  obs   <- df_clean  |> filter(PR == pr, frag_ID == frag)
  draws <- draws_all |> filter(PR == pr, frag_ID == frag)
  yrep  <- simulate_yrep(draws, obs$temp_c_value)
  
  ggarrange(
    ppc_dens_overlay(obs$Values, yrep[1:100, ]) +
      labs(title = "Observed vs simulated data", x = "Rate"),
    ppc_intervals(obs$Values, yrep, x = obs$temp_c_value) +
      labs(title = "Predictive intervals by temperature", x = "Temperature (ºC)"),
    ppc_stat(obs$Values, yrep, stat = "max") +
      labs(title = "Maximum rate: observed vs simulated"),
    nrow = 1) |>
    annotate_figure(top = text_grob(paste(pr, frag), face = "bold", size = 14))
}

models <- distinct(draws_all, PR, frag_ID)

pdf(here("Output", "TPC", "Graphs", "bayes_ppc_all_models.pdf"), width = 15, height = 5)
walk2(models$PR, models$frag_ID, \(pr, frag) print(plot_ppc(pr, frag)))
dev.off()

#### 8. TPC PLOTS ####

PnR_clean <- df_clean |> left_join(species_meta, by = "frag_ID")

sp_cols <- c(
  "Acropora hyacinthus" = '#d8aedd',
  "Echinopora lamellosa" = '#ba7999',
  "Favites complanata"   = '#dd4124',
  "Montipora aequituberculata" = '#ed8b00',
  "Montipora vietnamensis" = '#efbc82',
  "Pachyseris rugosa" = '#edd746',
  "Pocillopora eydouxi" = '#d0e2af',
  "Porites cylindrica" = '#45681e',
  "Porites rus" = '#7bbcd5',
  "Turbinaria frondens" = '#00496f'
)

#Smooth curves: median of the posterior curves at each temperature
plot_temps <- seq(min(PnR_clean$temp_c_value), max(PnR_clean$temp_c_value), by = 0.1)

curves_bayes <- draws_all |>
  group_by(PR, frag_ID) |>
  slice(seq(1, n(), by = 10)) |>
  group_modify(~ map_dfr(plot_temps, \(t) summ_draws(eval_tpc(.x, t)) |>
                           mutate(temp_c_value = t))) |>
  ungroup() |>
  rename(.fitted = median, conf_lower = lower, conf_upper = upper) |>
  left_join(species_meta, by = "frag_ID")

plot_bayes_tpc <- function(pr, ylab) {
  ggplot(filter(PnR_clean, PR == pr),
         aes(x = temp_c_value, y = Values, color = full_species)) +
    geom_line(data = filter(curves_bayes, PR == pr),
              aes(y = .fitted, group = frag_ID), linewidth = 0.6) +
    geom_point(alpha = 0.7, shape = 21) +
    scale_color_manual(values = sp_cols) +
    facet_wrap(~ full_species, nrow = 2, ncol = 5) +
    theme_classic(base_size = 12) +
    theme(strip.text = element_text(face = "italic"), legend.position = "none") +
    labs(x = "Temperature (ºC)", y = ylab)
}

np_pred_plot   <- plot_bayes_tpc("NetPhoto",    expression("NP Rate" ~ (mu*mol ~ cm^{-2} ~ h^{-1})))
gp_pred_plot   <- plot_bayes_tpc("GrossPhoto",  expression("GP Rate" ~ (mu*mol ~ cm^{-2} ~ h^{-1})))
resp_pred_plot <- plot_bayes_tpc("Respiration", expression("R Rate" ~ (mu*mol ~ cm^{-2} ~ h^{-1})))

all_pred_plots <- ggarrange(np_pred_plot, gp_pred_plot, resp_pred_plot,
                            nrow = 3, ncol = 1, labels = c("A", "B", "C"),
                            font.label = list(size = 20, color = "black"))
all_pred_plots

ggsave(here("Output", "TPC", "Graphs", "tpc_pred_all_gp_np_r_bayesian.pdf"),
       all_pred_plots, h = 12, w = 12)
