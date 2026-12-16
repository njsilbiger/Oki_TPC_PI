#Bayesian thermal performance curves (TPCs) with bayesTPC
#Maya Powell

#Fit Bayesian TPC to every fragment for net photosynthesis, gross photosynthesis and respiration, then combines the results
#Diagnostics table (R-hat, bulk ESS, tail ESS) for every parameter of every model w/ good/bad flag for each
#Estimates (posterior median and 95% equal-tailed credible interval) for topt, e, rmax, and breadth (some from model, some calculated from fitted curve)
#Posterior predictive check (PPC) plots for every model in one PDF
#Fitted TPCs plots

###If you have already run your models and want to look at your data:
##Go to section "COMBINE THE THREE RATE TYPES"

##Info about BayesTPC
#bayesTPC: https://github.com/johnwilliamsmithjr/bayesTPC
#paper: https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.70004

library(here)
library(tidyverse)
library(nimble) #mcmc
#remotes::install_github("johnwilliamsmithjr/bayesTPC")
library(bayesTPC)
library(posterior) #R-hat and ESS
library(bayesplot) #posterior predictive check plots
library(ggplot2)
library(ggpubr)

#### SETUP ####

#The model: pawar_shsch, a Sharpe-Schoolfield curve with high-temperature inactivation.
#Parameters:
#  r_tref   rate at T_ref if there were no high-temperature inactivation (sets curve height)
#  e        activation energy (eV): how steeply the rate rises with temperature
#  e_h      deactivation energy (eV): how steeply the rate falls after the peak
#  T_opt    temperature of peak performance (ºC)
#  sigma.sq variance of the data around the curve
#Calculated from each fitted curve (not model parameters):
#  rmax     the rate at T_opt (peak performance)
#  breadth  width of the curve (ºC) where the rate is at least 80% of rmax. Low/cool edge (t_low80) often <24.5 ºC - extrapolation of rising side of curve
get_default_model_specification("pawar_shsch")

T_REF     <- 27 #reference temperature (ºC)
NITER     <- 20000 #MCMC iterations per chain
BURN      <- 5000 #iterations discarded at the start of each chain (burn-in)
NCHAINS   <- 4 #independent chains (R-hat compares them, >= 4 chains good for rhat)
SAMPLER   <- "AF_slice" #handles correlated parameters much better than the default "RW"
THIN_SAVE <- 100 #save every 100th draw to keep files smaller

TEMP_GRID    <- seq(15, 50, by = 0.1) #temperatures used to find breadth on each curve
BREADTH_FRAC <- 0.8 #breadth is measured at 80% of rmax

#Priors (nimble syntax; dgamma = shape, rate)
#e and e_h use weakly informative priors from literature
#(e: mean 0.5 eV; e_h: mean 4 eV) - flat priors gave poorly mixing chains
base_priors <- list(r_tref = "dunif(0, 5)",
                    e      = "T(dgamma(4, 8), 0, 1)", #gamma + bounded between 0-1
                    e_h    = "T(dgamma(2, 0.5), 1, 30)")    #gamma + bounded betweeen 1-30, keeps e_h above e, so the curve has a peak
priors_by_PR <- list(
  NetPhoto    = c(base_priors, T_opt = "dunif(24, 40)"),
  GrossPhoto  = c(base_priors, T_opt = "dunif(24, 40)"),
  Respiration = c(base_priors, T_opt = "dunif(24, 50)")  #respiration often peaks above 34 ºC
)

#Data: one row per measurement (PR = rate type, Values = rate, temp_c_value = temperature)
df_clean <- read_csv(here("Data","RespoFiles","TPC","PnR_clean_no4.csv"))

#Species names for each fragment
species_meta <- read_csv(here("Data", "RespoFiles", "TPC", "Fragment_Measurements_TPC.csv")) |>
  distinct(frag_ID, .keep_all = TRUE) |>
  select(frag_ID, full_species, species_ID)

#### HELPER FUNCTIONS ####

#Evaluate the fitted curve at Temp for every posterior draw
tpc_formula <- get_formula("pawar_shsch")
eval_tpc <- function(draws, Temp) {
  eval(tpc_formula, envir = list(r_tref = draws$r_tref, e = draws$e,
                                 e_h = draws$e_h, T_opt = draws$T_opt,
                                 Temp = Temp, T_ref = T_REF))
}

#Median and 95% equal-tailed credible interval (2.5% and 97.5% quantiles) of a set of draws
summ_draws <- function(x) {
  tibble(median = median(x),
         lower  = quantile(x, 0.025, names = FALSE),
         upper  = quantile(x, 0.975, names = FALSE))
}

#95% equal-tailed interval, in a form summarize_draws() can use (gives "lower" and "upper" columns)
eti95 <- function(x) c(lower = quantile(x, 0.025, names = FALSE),
                       upper = quantile(x, 0.975, names = FALSE))

#rmax and breadth for every posterior draw.
#Each draw is a whole curve: evaluate it across TEMP_GRID, then find where it is >= 80% of rmax.
#Done in chunks of 5000 draws so the draws x temperatures matrix doesn't fill the memory.
curve_metrics <- function(draws) {
  chunks <- split(seq_len(nrow(draws)), ceiling(seq_len(nrow(draws)) / 5000))
  map_dfr(chunks, function(rows) {
    d      <- draws[rows, ]
    curves <- sapply(TEMP_GRID, \(t) eval_tpc(d, t)) #one row per draw, one column per temp
    rmax   <- eval_tpc(d, d$T_opt) #rate at each draw's own T_opt
    above  <- (curves >= BREADTH_FRAC * rmax) * 1  #1 where the curve is within 80% of rmax
    t_low  <- TEMP_GRID[max.col(above, ties.method = "first")] #first temp at >= 80%
    t_high <- TEMP_GRID[max.col(above, ties.method = "last")] #last temp at >= 80%
    tibble(rmax = rmax, breadth = t_high - t_low, t_low80 = t_low, t_high80 = t_high)
  })
}

#Simulate new datasets from the fitted model (for posterior predictive checks).
#The model's likelihood is a normal distribution truncated at 0, so we simulate from that.
#Returns a matrix: one row per simulated dataset, one column per observation.
simulate_yrep <- function(draws, temps, n_rep = 500) {
  d   <- draws[sample(nrow(draws), n_rep), ]
  mu  <- sapply(temps, \(t) eval_tpc(d, t)) #predicted mean for each draw x temp
  sdv <- sqrt(d$sigma.sq) #recycled down the columns
  u   <- runif(length(mu), pnorm(0, mu, sdv), 1) #uniform above the cutoff point
  matrix(qnorm(pmin(u, 1 - 1e-12), mu, sdv), nrow = n_rep)
}

#### FIT THE MODELS ####
#Each b_TPC() call compiles C++ code that stays loaded in R, and R can only hold ~600 of these.
#So fit ONE rate type per R session
#  set PR_TO_RUN -> run sections 1-3 -> restart R -> repeat for the other two rate types.

PR_TO_RUN <- "Respiration"   # "NetPhoto", "GrossPhoto" or "Respiration"

summary_list <- list() #create summary list object to fill
draws_list   <- list() #create draws list object to fill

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
  
  #Estimates (median, 95% equal-tailed interval) and convergence diagnostics for every parameter,
  #calculated from ALL draws
  summary_list[[key]] <- summarize_draws(draws, median, eti95, "rhat", "ess_bulk", "ess_tail") |>
    mutate(PR = PR_TO_RUN, frag_ID = frag)
  
  #Save a thinned set of draws for plotting
  draws_list[[key]] <- as_tibble(thin_draws(draws, THIN_SAVE)) |>
    mutate(PR = PR_TO_RUN, frag_ID = frag)
}

saveRDS(list(summary = bind_rows(summary_list), draws = bind_rows(draws_list)),
        here("Data", "RespoFiles", "TPC", paste0("bayes_results_", PR_TO_RUN, ".rds")))

##Save RDS of data - then restart R to clear cache
#Repeat for other two rate types!!

#### COMBINE THE THREE RATE TYPES ####
#Run after all three rate types have been fitted and saved (rerun sections 1-2 first)

results <- map(c("NetPhoto", "GrossPhoto", "Respiration"),
               \(pr) readRDS(here("Data", "RespoFiles", "TPC", paste0("bayes_results_", pr, ".rds"))))

draws_all   <- map(results, "draws")   |> list_rbind()
summary_all <- map(results, "summary") |> list_rbind() |>
  rename(param = variable) |>
  left_join(species_meta, by = "frag_ID")

#### MODEL DIAGNOSTICS ####
#R-hat: do the chains agree? Good if < 1.01
#Bulk ESS: effective number of independent draws for the median. Good if > 400
#Tail ESS: effective number of independent draws for the 95% interval. Good if > 400

diagnostics <- summary_all |>
  mutate(rhat_flag     = if_else(rhat < 1.01,    "good", "bad"),
         ess_bulk_flag = if_else(ess_bulk > 400, "good", "bad"),
         ess_tail_flag = if_else(ess_tail > 400, "good", "bad")) |>
  select(PR, frag_ID, full_species, param,
         rhat, rhat_flag, ess_bulk, ess_bulk_flag, ess_tail, ess_tail_flag)

#diagnostics

#How many models pass each check - by rate type and parameter
diag_summary <- diagnostics |>
  group_by(PR, param) |>
  summarize(across(ends_with("_flag"), \(x) sum(x == "good")), n = n(), .groups = "drop")

write_csv(diagnostics, here("Data", "RespoFiles", "TPC", "bayes_diagnostics.csv"))

##Remove bad data from diagnostics (where ess <400 and rhat >1.01)
#drop entire model if any parameters are >1.05
#otherwise drop only the individual values that fail 
#R-hat >= 1.01, bulk or tail ESS <= 400
keep <- diagnostics |>
  group_by(PR, frag_ID) |>
  mutate(keep = all(rhat < 1.05) & rhat_flag == "good" & ess_bulk_flag == "good" &
           ess_tail_flag %in% "good" & !(PR == "Respiration" & param %in% c("breadth", "t_high80"))) |>
  ungroup() |>
  select(PR, frag_ID, param, keep)

#### PARAMETER ESTIMATES ####
#One row per model: posterior median and 95% equal-tailed interval for each parameter.

parameters_clean <- summary_all |>
  left_join(keep, by = c("PR", "frag_ID", "param")) |>
  mutate(across(c(median, lower, upper), \(x) if_else(keep, x, NA_real_))) |>
  select(PR, frag_ID, full_species, species_ID, param, median, lower, upper) |>
  pivot_wider(names_from = param, values_from = c(median, lower, upper),
              names_glue = "{param}_{.value}")

#Probability that Topt lies within the measured range, from the posterior draws
peak_check <- draws_all |>
  group_by(PR, frag_ID) |>
  summarise(p_peak_in_range = mean(T_opt < 34), .groups = "drop")

parameters_clean <- parameters_clean |>
  left_join(peak_check, by = c("PR", "frag_ID")) |>
  mutate(peak_observed = p_peak_in_range >= 0.95,
         T_opt_report  = case_when(is.na(T_opt_median) ~ NA_character_, #failed diagnostics
                                   peak_observed       ~ sprintf("%.1f", T_opt_median),
                                   TRUE                ~ paste0(">", 34)))

#How many fragments have an observed peak, by rate type
#literally all of the respiration peaks are >34 so it's not estimated by the models
#so R-topt does not matter for us - don't report
parameters_clean |> count(PR, peak_observed)

#write clean dataframe to assess parameters in new script
write_csv(parameters_clean, here("Data", "RespoFiles", "TPC", "bayes_params_clean.csv"))

#### POSTERIOR PREDICTIVE CHECKS ####
#Simulate new data from each fitted model and compare it with the real data
#If the model fits well, the real data should look like a typical simulated dataset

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

#save all models into one pdf (takes a while with lots of models!)
pdf(here("Output", "TPC", "Graphs", "bayes_ppc_all_models.pdf"), width = 15, height = 5)
walk2(models$PR, models$frag_ID, \(pr, frag) print(plot_ppc(pr, frag)))
dev.off()

#### TPC PLOTS ####
species_meta$full_species <- gsub('eydouxi', 'grandis', species_meta$full_species)
PnR_clean <- df_clean |> left_join(species_meta, by = "frag_ID")

sp_cols <- c(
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
ggsave(here("Output", "TPC", "Graphs", "tpc_pred_all_gp_np_r_bayesian.png"),
       all_pred_plots, h = 12, w = 12)

#### RATES AND P:R RATIOS AT EACH TEMPERATURE ####
#NP, GP and R at each measured temperature for every fragment, from the posterior draws.
#Daily GP:R and NP:R are calculated for each draw, then summarised (median and 95% equal-tailed interval),
#so their uncertainty includes the uncertainty of both curves.
#Day length during the experiment:
#july 29 13:25:02
#july 30 13:23:57
#july 31 13:22:50
#aug 1 13:21:42
#aug 2 13:20:33
#aug 3 13:19:23
#aug 4 13:18:12
#use average day length = 13:21 at this time period for L
#GP:R_day = (GP × L) / (|LEDR| × 24)
#NP:R_day = (NP × L) / (|LEDR| × 24)
#using LEDR x 24hrs does overestimate R potential, but still good metric bc just comparison between values here
#13:21 = 13.35 h of light per day

temps <- sort(unique(df_clean$temp_c_value))

#Models that passed the model-level check (no parameter with R-hat >= 1.05)
models_ok <- diagnostics |>
  group_by(PR, frag_ID) |>
  summarise(model_ok = all(rhat < 1.05), .groups = "drop") |>
  filter(model_ok)

#Get a fragment's draws for one rate type, or NULL if that model failed
get_draws <- function(pr, frag) {
  if (!any(models_ok$PR == pr & models_ok$frag_ID == frag)) return(NULL)
  draws_all |> filter(PR == pr, frag_ID == frag)
}

#Summarise draws, or return NAs if the model is missing
summ_or_na <- function(x) {
  if (is.null(x)) tibble(median = NA_real_, lower = NA_real_, upper = NA_real_) else summ_draws(x)
}

#Daily P:R ratio for each draw (NULL if either rate is missing)
daily_ratio <- function(p, r) {
  if (is.null(p) || is.null(r)) return(NULL)
  (p * 13.35) / (abs(r) * 24)
}

rates_PR <- map_dfr(unique(models_ok$frag_ID), function(frag) {
  np <- get_draws("NetPhoto",    frag)
  gp <- get_draws("GrossPhoto",  frag)
  r  <- get_draws("Respiration", frag)
  
  #pair draws one-to-one across the three models (they were fitted independently)
  n <- min(c(nrow(np), nrow(gp), nrow(r)))
  if (!is.null(np)) np <- np[seq_len(n), ]
  if (!is.null(gp)) gp <- gp[seq_len(n), ]
  if (!is.null(r))  r  <- r[seq_len(n), ]
  
  map_dfr(temps, function(t) {
    np_t <- if (!is.null(np)) eval_tpc(np, t)   #rate at temperature t, for every draw
    gp_t <- if (!is.null(gp)) eval_tpc(gp, t)
    r_t  <- if (!is.null(r))  eval_tpc(r,  t)
    
    bind_rows(NP       = summ_or_na(np_t),
              GP       = summ_or_na(gp_t),
              R        = summ_or_na(r_t),
              GP_R_day = summ_or_na(daily_ratio(gp_t, r_t)),
              NP_R_day = summ_or_na(daily_ratio(np_t, r_t)),
              .id = "metric") |>
      mutate(frag_ID = frag, temp_c_value = t)
  })
}) |>
  pivot_wider(names_from = metric, values_from = c(median, lower, upper),
              names_glue = "{metric}_{.value}") |>
  left_join(species_meta, by = "frag_ID") |>
  select(frag_ID, full_species, species_ID, temp_c_value,
         starts_with("NP_median"), starts_with("NP_lower"), starts_with("NP_upper"),
         starts_with("GP_median"), starts_with("GP_lower"), starts_with("GP_upper"),
         starts_with("R_"), starts_with("GP_R_day_"), starts_with("NP_R_day_"))

write_csv(rates_PR, here("Data", "RespoFiles", "TPC", "bayes_rates_PR.csv"))
