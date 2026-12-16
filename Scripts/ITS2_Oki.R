###Author: Maya Powell
###Last updated: November 27th, 2026
#This script describes ITS2 processing of Symbiodiniaceae samples
#These samples were collected from corals in Okinawa at Afuso Reef

#load libraries
#install.packages("BiocManager") #use BiocManager to install packages if not available through CRAN
#BiocManager::install("phyloseq") #replace with any packages to install as needed
library("phyloseq"); packageVersion("phyloseq") #‘1.54.0’
library('ggplot2'); packageVersion("ggplot2") #‘4.0.1’
library('Rmisc'); packageVersion("Rmisc") #1.5.1’
library("cowplot"); packageVersion("cowplot") #‘1.2.0’
library("ggpubr"); packageVersion("ggpubr") #‘0.6.2’
library("vegan"); packageVersion("vegan") #‘2.7.2’
library("tidyverse"); packageVersion("tidyverse") #‘2.0.0’
library("stats"); packageVersion("stats") #‘4.5.2’
library("microbiome"); packageVersion("microbiome") #1.32.0
#remotes::install_github("KarstensLab/microshades")
#library("microshades"); packageVersion("microshades") #only needed for microshades section
#library("remotes")
#remotes::install_github("mikemc/speedyseq")
library("speedyseq"); packageVersion("speedyseq") #‘0.5.3.9021’
#remotes::install_github("david-barnett/microViz")
#remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
library(pairwiseAdonis)
library("pairwiseAdonis")
library("microViz"); packageVersion("microViz") #‘0.12.7’
library("nnet"); packageVersion("nnet") #‘7.3.20’
library("car"); packageVersion("car") #‘3.1.3’
library("emmeans"); packageVersion("emmeans") #‘2.0.0’
library("tidymodels"); packageVersion("tidymodels") #1.0.5
library("here"); packageVersion("here") #‘1.0.2’
#here() starts at /Users/mayapowell/Documents/Castillo_Lab/CW_2020/CW_2020_Repo

####INITIAL DATA PROCESSING####
#Commented out because only needed once initially - read in all processed data below
# #Check for low read samples
# counts <- read.csv(here("Data/ITS2/ITS2_type_profiles.csv"),header=TRUE,row.names=1,check.names=FALSE)
# counts_all <- read.csv(here("Data/ITS2/its2_all.csv"),header=TRUE,row.names=1,check.names=FALSE)
# plot(rowSums(counts))
# plot(rowSums(counts_all))
# counts$sum <- rowSums(counts)
# counts_all$sum <- rowSums(counts_all)
# print(counts$sum == "0")
# print(counts_all$sum == "0")
# #none are zeros b/c the negative control already taken out
# 
# #sample dataframe
# samdf<-read.csv(here("Data/Physiology/Physio_meta_all.csv"))
# head(samdf)
# #samdf <- samdf %>% select(-X)
# rownames(samdf) <- samdf$frag_ID
# 
# #Make all phyloseq objects
# #ran this once and then read them in later
# #import taxa info
# taxa <- read.csv(here("Data/ITS2/its2_taxa.csv"),header=TRUE)
# taxa_all <- read.csv(here("Data/ITS2/its2_taxa_all.csv"),header=TRUE)
# rownames(taxa) <- as.factor(taxa$ITS2_type_profile)
# rownames(taxa_all) <- as.factor(taxa_all$DIV)
# mtaxa <- as.matrix(taxa)
# mtaxa_all <- as.matrix(taxa_all)
# # import counts (absolute abundance from its2 type profiles)
# mcounts <- as.matrix(counts)
# mcounts_all <- as.matrix(counts_all)
# # Construct phyloseq object
# ps <- phyloseq(otu_table(mcounts, taxa_are_rows=FALSE),
#                sample_data(samdf),
#                tax_table(mtaxa))
# ps
# #44 taxa and 96 samples
# ps_all <- phyloseq(otu_table(mcounts_all, taxa_are_rows=FALSE),
#                sample_data(samdf),
#                tax_table(mtaxa_all))
# ps_all
# #415 taxa and 96 samples
# 
# ##save data
# saveRDS(ps, here("Data/ITS2/ps.its2.RDS"))
# saveRDS(ps_all, here("Data/ITS2/ps.its2.all.RDS"))

#####READ IN DATA####
ps <- readRDS(here::here("Data/ITS2/ps.its2.RDS"))
ps_all <- readRDS(here::here("Data/ITS2/ps.its2.all.RDS"))

#create relative dataframes using the no-duplicate (nd) dataframes
ps.rel <- transform_sample_counts(ps, function(x) x / sum(x))
ps.all.rel <- transform_sample_counts(ps_all, function(x) x / sum(x))

#make "other category for 
ps.all.rel.div <- aggregate_rare(ps.all.rel,
                              level = "DIV",
                              detection = 0.1,   # 10% RA threshold
                              prevalence = 0,      # keep all genera, just lump low-RA
                              aggregate_name = "Other")
ps.all.rel.div
#21 taxa and 96 samples

######BAR PLOTS#####

#Majority ITS2 types
#taxa <- as.data.frame(ps.rel@tax_table)
#unique(taxa$Majority_ITS2)
#"C21a"      "C15"       "C50a/C50c" "C50a"      "C27"       "C1"       
#"C1/C42.2"  "C50a/C21a" "C27/C50a"  "C115k"     "C116"      "C1b"      
#"D1"        "D4"        "G3l"  

#c("A4","A4ch","B19","B19aq","B19ao","B19ap","B5","B2","C46","C3","C42ef/C42eg","C46/C3","C46/C1","C47a","C46/C42.2","C42eg/C42ef","C1","C45l","C45a","C3af","C42.2","D1")
maj_its2_colors = c("C21a"= "#E69F00","C15" = "#CC79A7",
                    "C50a/C50c"= "#56B4E9","C50a" = "#0072B2","C27" = "#AFF6E7",
                    "C50a/C21a"="#222255","C27/C50a"="#23A0B6",
                    "C1"= "#3E7B31","C1/C42.2"="#A3AD21", "C1b"= "#009E73",
                    "C115k"="#854684","C116"= "#6148EF",
                    "D1"="#D55E00","D4"= "#B22F48","G3l"="#F0E442")


##QUICK GLANCES AT DATA##
#All data by species
gg.bar <- plot_bar(ps.rel,"frag_ID",fill="Majority_ITS2")+
  geom_bar(stat="identity")+
  theme_classic(base_size = 18) +
  facet_wrap(~ full_species, scales = "free_x", nrow = 2) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  scale_fill_manual(name = "Majority \nITS2 Type", values = maj_its2_colors, guide = guide_legend(ncol = 1))+
  ylab("Relative Abundance")+
  xlab("Sample ID") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 90, size = 15),axis.ticks.x = element_blank(),
        strip.text = element_text(face = "italic"))
gg.bar
ggsave(gg.bar, file=here::here("Output/ITS2/its2.coralspecies.pdf"), h = 8, w = 16)
ggsave(gg.bar, file=here::here("Output/ITS2/its2.coralspecies.png"), h = 8, w = 16)

##save data
saveRDS(gg.bar, here::here("Data/ITS2/its2.barplot.RDS"))

## All ITS2 types - top 10% relative abundance
#taxa_all <- as.data.frame(ps.all.rel.div@tax_table)
#unique(taxa_all$DIV)
#[1] "71352_C" "C1"      "C15"     "C15ew"   "C15mc"   "C15qd"   "C15qn"   "C1b"     "C1c"     "C21"    
#[11] "C21a"    "C21k"    "C27"     "C3"      "C3cg"    "C42.2"   "C50a"    "C50c"    "D1"      "D4"     
#[21] "Other"  

all_its2_colors <- c(
  "C1"= "#3E7B31", "C1b"= "#1B4D14", "C1c"= "#8FD175",
  "C15"= "#CC79A7", "C15ew" = "#882255", "C15mc"= "#F2C4DE",
  "C15qd" = "#AA4499", "C15qn" = "#6A3D9A",
  "C21" = "#E69F00", "C21a"= "#FFD27F", "C21k"= "#8F5A00",
  "C27"= "#AFF6E7",
  "C3" = "#009E73", "C3cg" = "#00604A",
  "C42.2" = "#A3AD21",
  "C50a"= "#0072B2", "C50c" = "#56B4E9",
  "D1" = "#D55E00", "D4" = "#B22F48",
  "71352_C" = "#DDCC77", "Other" = "#999999")


#All data by species
gg.bar.all <- plot_bar(ps.all.rel.div,"frag_ID",fill="DIV")+
  geom_bar(stat="identity")+
  theme_classic(base_size = 18) +
  facet_wrap(~ full_species, scales = "free_x", nrow = 2) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  scale_fill_manual(name = "ITS2 DIV", values = all_its2_colors, , guide = guide_legend(ncol = 2))+
  ylab("Relative Abundance")+
  xlab("Sample ID") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 90, size = 15),axis.ticks.x = element_blank(),
        strip.text = element_text(face = "italic"))
gg.bar.all
ggsave(file=here::here("Output/ITS2/its2.all.coralspecies.pdf"), gg.bar.all, h = 8, w = 16)
ggsave(file=here::here("Output/ITS2/its2.all.coralspecies.png"), gg.bar.all, h = 8, w = 16)

##Get dominant types to add to metadata

#filter to just get dominant taxa
ps.dom <- tax_filter(
  ps,
  min_prevalence = 1,
  prev_detection_threshold = 1,
  min_total_abundance = .005,
  min_sample_abundance = 1,
  tax_level = NA,
  names_only = FALSE,
  use_counts = TRUE,
  undetected = NULL,
  verbose = TRUE)

taxa_dom <- as.data.frame(ps.dom@tax_table)

ps.dom.rel <- transform_sample_counts(ps.dom, function(x) x / sum(x))
ps.dom.rel
#36 taxa and 96 samples

#melt to make dataframe from ps object
its2.dom <- ps_melt(ps.dom.rel) |> 
  filter(Abundance != 0) |> 
  select(frag_ID,UID, Clade, Genus, Majority_ITS2, ITS2_type_profile)

#read in metadata (already combined its2 info with physio so just removing here)
meta <-read.csv(here("Data/Physiology/Physio_meta_all.csv")) |> 
  select(-UID, -its2_clade, -its2_genus, -Majority_ITS2, -ITS2_type_profile)

its2_dom <- meta |> left_join(its2.dom)

write.csv(its2_dom, file = here("Data/ITS2/its2_dom.csv"), row.names = F)


##### ITS2 stats with multinomial models #####
#read in data
its2_dom <- read.csv(here("Data/ITS2/its2_dom.csv"))
unique(its2_dom$Majority_ITS2)
#[1] "C15"       NA          "C21a"      "C50a"      "C50a/C50c" "C50a/C21a" "C1"       
#[8] "C1b"       "C1/C42.2"  "C27"       "D1"        "C27/C50a" 

#create count summary for each different symbiont type for each species
its2_dom_summary <- its2_dom %>%
  count(full_species, Majority_ITS2) %>%
  group_by(full_species) %>%
  mutate(total = sum(n),
         prop  = n / total) %>%
  ungroup()

#coral species
spp_model <- multinom(Majority_ITS2 ~ full_species, data = its2_dom)
Anova(spp_model, type = 3)
summary(spp_model)
# Response: Majority_ITS2
# LR Chisq Df Pr(>Chisq)    
# full_species    255.2 90  < 2.2e-16 ***
coeffs<-tidy(spp_model)
results<-glance(spp_model) 

spp_em <- emmeans(spp_model, ~ full_species | Majority_ITS2, type = "response")
pairs(spp_em)

#significant differences in C1, C15, and C21a for various species

###Trying bayesian categorical model instead
library(brms)
library(tidybayes)

its2_mod <- its2_dom %>%
  filter(!is.na(Majority_ITS2)) %>%
  mutate(
    sym_group = case_when(
      Majority_ITS2 %in% c("C1", "C1b", "C1/C42.2")          ~ "C1",
      Majority_ITS2 == "C15"                                 ~ "C15",
      Majority_ITS2 == "C21a"                                ~ "C21",
      Majority_ITS2 %in% c("C27", "C27/C50a")                ~ "C27",
      Majority_ITS2 %in% c("C50a", "C50a/C50c", "C50a/C21a") ~ "C50",
      Majority_ITS2 == "D1"                                  ~ "D1"
    ),
    # first level = reference category for the logits
    sym_group    = factor(sym_group, levels = c("C15", "C1", "C21", "C27", "C50", "D1")),
    full_species = factor(full_species)
  )

#check table of data
table(its2_mod$full_species, its2_mod$sym_group)

## set priors
# "0 + full_species" estimates one logit per species and category (vs. C15),
# so the same normal(0, 2) prior applies to every species and no species
# acts as a reference. Priors must be set for each category's predictor.
dpars <- paste0("mu", levels(its2_mod$sym_group)[-1])   # muC1, muC21, ...

priors_spp <- do.call(c, lapply(dpars, function(d)
  set_prior("normal(0, 3)", class = "b", dpar = d)))

priors_null <- do.call(c, lapply(dpars, function(d)
  set_prior("normal(0, 3)", class = "Intercept", dpar = d)))

### run models
# file = ... saves the fit, so re-running the script loads it instead of refitting!! slay!!
fit_spp <- brm(
  sym_group ~ 0 + full_species, data = its2_mod, family = categorical(),
  prior = priors_spp, chains = 4, cores = 4, iter = 4000, warmup = 2000,
  seed = 1, file = here("Data/ITS2/fit_its2_spp")
)

fit_null <- brm(
  sym_group ~ 1, data = its2_mod, family = categorical(), 
  prior = priors_null, chains = 4, cores = 4, iter = 4000, warmup = 2000, 
  seed = 1, file = here("Data/ITS2/fit_its2_null")
)

## check model diagnostics - rhat, ess, pp checks
summary(fit_spp) # Rhat should be <= 1.01, Bulk/Tail ESS ideally > 1000
#Nice yes look really good!!
# posterior predictive check: simulated vs. observed counts per species
pp_check(fit_spp, type = "bars_grouped", group = "full_species", ndraws = 200)

##STATS - does species matter overall (basically bayesian LR tests)
loo_spp  <- loo(fit_spp)
loo_null <- loo(fit_null)
loo_compare(loo_spp, loo_null)
# A difference in elpd several times larger than its SE favours the species model.
# If loo warns about high Pareto k values (likely with ~10 corals per species):
# kfold(fit_spp, K = 10)

 #    model elpd_diff se_diff p_worse diag_diff diag_elpd
 #  fit_spp       0.0     0.0      NA                    
 # fit_null     -88.5     6.1    1.00   N < 100    

## Posterior probability of each symbiont being dominant per species
nd <- distinct(its2_mod, full_species)

probs <- nd %>%
  add_epred_draws(fit_spp) %>%  # one row per species x category x draw
  ungroup() %>%
  select(full_species, .category, .draw, .epred)

probs_summary <- probs %>%
  group_by(full_species, .category) %>%
  median_qi(.epred, .width = 0.95)

#View(probs_summary)

#plot probabilities colored by symbiont lineage
sym_cols <- c("C1" = "#3E7B31", "C15" = "#CC79A7", "C21" = "#E69F00",
              "C27" = "#AFF6E7", "C50" = "#0072B2", "D1" = "#D55E00")

sym_dom_epred <- ggplot(probs, aes(x = .epred, y = full_species, fill = .category)) +
  stat_halfeye(.width = 0.95, normalize = "groups", point_size = 1) +
  facet_wrap(~ .category, nrow = 1) +
  theme_classic(base_size = 18) +
  scale_fill_manual(values = sym_cols, guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1))+
  labs(x = "Posterior probability of being the dominant symbiont", y = NULL) +
  theme(axis.text.y = element_text(face = "italic"), panel.spacing.x = unit(1, "lines"))
sym_dom_epred

ggsave(sym_dom_epred, file=here("Output/ITS2/its2.model.posterior.probs.pdf"), h = 4, w = 12)

## look at pairwise comparisons between the species for each symbiont type
pair_draws <- probs %>%
  inner_join(probs, by = c(".category", ".draw"),
             suffix = c("_a", "_b"), relationship = "many-to-many") %>%
  filter(as.integer(full_species_a) < as.integer(full_species_b)) %>%
  mutate(pair = paste(full_species_a, "-", full_species_b),
         diff = .epred_a - .epred_b)

pairs_post <- pair_draws %>%
  group_by(.category, pair) %>%
  summarise(
    median_diff = median(diff),
    lower_95    = quantile(diff, 0.025),
    upper_95    = quantile(diff, 0.975),
    # probability of direction: posterior mass on the side of the median
    p_direction = max(mean(diff > 0), mean(diff < 0)),
    # probability that the difference is bigger than 0.10 in either direction
    p_gt_10pct  = mean(abs(diff) > 0.10),
    credible    = lower_95 > 0 | upper_95 < 0,   # 95% interval excludes 0
    .groups = "drop"
  ) %>%
  arrange(.category, desc(abs(median_diff)))

#pairs_post
# pairs whose 95% interval excludes 0:
pairs_sig <- pairs_post %>% filter(credible)

write.csv(pairs_post, here("Data/ITS2/its2_pairwise_posterior.csv"), row.names = FALSE)

# plot_pairs <- function(lineage) {
#   pair_draws %>%
#     filter(.category == lineage) %>%
#     ggplot(aes(x = diff, y = reorder(pair, diff, median))) +
#     geom_vline(xintercept = 0, linetype = "dashed") +
#     stat_pointinterval(.width = c(0.66, 0.95)) +
#     labs(x = paste0("Difference in P(", lineage, " dominant)"), y = NULL) +
#     theme_bw()
# }
# 
# plot_pairs("C15")
# plot_pairs("C21")
# plot_pairs("C1")
# plot_pairs("C27")
# plot_pairs("C50")
# plot_pairs("D1")
