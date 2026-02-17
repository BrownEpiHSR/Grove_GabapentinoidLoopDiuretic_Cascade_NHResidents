## Load the required libraries
library(survival)
library(survminer)
library (tidyverse)
library(stringr)
library(ggplot2)
library(survminer)
library(ggsurvfit)
library (dplyr)
library(KMsurv)
library(tidyr)
library(furrr)
library(future)
library(here)
library(lubridate)
library(data.table)
library(haven)
library(here())

# Use the here package to create a reproducible file path.
# It constructs a path pointing to the R path:
here('src', 'setup.R')
cat('loading canon packages....')

# -----------------------------------------------------------
# Package List Definition
# -----------------------------------------------------------
# Purpose:
#   Defines a centralized list of R packages required for this analysis. Storing package names in a vector allows
#   consistent loading, installation, and dependency management across scripts.

# Why this approach:
#   - Improves reproducibility
#   - Avoids repeated library() calls scattered across scripts
#   - Makes dependency tracking easier for collaborators
#   - Supports automated installation/loading workflows

pkg_toload <- c('tidyverse', 
                'lubridate', 'here', 'knitr', 'quarto',
                'survival', 'future', 'progressr', 
                'ggpubr', 'survminer', 'furrr',
                'data.table', 'parglm')

hold_del <- sapply(pkg_toload, require, 
                   warn.conflicts=F, quietly=T,
                   character.only=T)
here()

cat('Done', '\n')

## ------------------------------------------------------------------
## Bootstrap / parallel setup (CCW analysis)
## ------------------------------------------------------------------

# Allow large objects (e.g., data, model objects, weight models) to be
# exported to parallel workers when using the 'future' framework.
options(future.globals.maxSize = +Inf) 

grid.draw.ggsurvplot = function(x) {
  survminer:::print.ggsurvplot(x, newpage=F)
}

# analysis options stored in list and saved
d_output = list(runtime = Sys.time(),
                runplan = list(boots = 500,
                               workers = 2, 
                               seed = as.integer(ymd('2025-08-14'))
                ))


# Set the random number generator seed to ensure reproducibility.
# Using the seed stored in the runplan ensures that bootstrap samples and any stochastic procedures produce 
# the same results if the analysis is rerun.
set.seed(d_output$runplan$seed)


# Read the analytic dataset containing cloned observations, censoring dates, treatment assignment, and outcome information.
# The dataset was previously constructed in SAS and is imported here for bootstrap analysis and outcome modeling in R.

outcome_data <- read_sas("P:/casca/rj/rj/Updated_data_2013_2022/Aim3_Lexie/Lexie_data_shared/Death/Both_assign_death_final.sas7bdat",  
                          NULL)

# Display the frequency distribution of DONH_cens.
# This variable indicates whether follow-up ended due to the end of the nursing home stay.

table(outcome_data$DONH_cens)

# Subset data for clones assigned to the non-exposed strategy (assign = 0)
# and restrict to intervals within the 12-week grace period (t_intrv <= 12).
# Artificial censoring can occur during this window if:
#   - they did start a loop diuretics during the grace period
#   - gabapentinoid is discontinued or switched.
# This subset is used to calculate artificial censoring probabilities for assign = 0 during intervals 1–12.

art_cens_0 <- outcome_data %>%
  filter(assign == 0 & t_intrv <= 12)

# Fit a logistic regression model for the probability of artificial censoring in each interval, conditional on time (t_intrv) 

# This model is used to build inverse-probability-of- censoring weights (IPCW): 
# Each clone is weighted by the inverse probability of remaining uncensored up to that interval under the assigned strategy.

# Outcome:
#   artificial_cens = 1 if the clone is artificially censored in/at the interval due to strategy deviation 

# Key features:
# - poly(t_intrv, 2, raw=TRUE): flexible (quadratic) time trend in censoring risk
# - across the 12-week grace period.
# - Baseline demographics and time-varying covariates included to adjust for predictors of artificial censoring 
d_glm_wt0 = glm(artificial_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + 
                  as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                  as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                  as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                  as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                  as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                  as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(Avg_dose_category_TV) + 
                  as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) + as.factor(m3_cfs_TV) + as.factor(musc_relax), 
                  data=art_cens_0, family=binomial())

# Add the model-predicted probability of artificial censoring to the dataset.
# fitted.values from the logistic model are Pr(artificial_cens = 1)
art_cens_0$pr_art_cens = d_glm_wt0$fitted.values  

# Display a summary of the logistic regression model used to estimate artificial censoring probabilities for assign = 0
# This provides coefficient estimates, standard errors, z-values, and p-values for each predictor
# Store the model summary object for further extraction
summary(d_glm_wt0)
summary_out<- summary (d_glm_wt0)

# Extract the regression coefficients table and convert it into a data frame for exporting or reporting.
coef_df <- as.data.frame((summary_out$coefficients))

# Save the coefficient table to a CSV file 
write.csv(coef_df,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/odds_ratio_assign0_artiticial_censor.csv', row.names=TRUE)


## calculate artificial censoring probabilities for assign = 1, intervals 1-12

# subset panel dataset to intervals 1-12 for assign = 0

## ------------------------------------------------------------------
## Step: Estimate artificial censoring probabilities for assign = 1
##  (cascade-exposed strategy) during the 12-week grace period
## ------------------------------------------------------------------

# Subset data to clones assigned to the exposed strategy (assign = 1) 
# and restrict to intervals within the 12-week grace period (t_intrv <= 12).
# Artificial censoring can occur during this window if:
#   - a loop diuretic is not initiated within the grace period, or
#   - gabapentinoid is discontinued or switched.

art_cens_1 <- outcome_data %>%
  filter(assign == 1 & t_intrv <= 12)

# Fit a logistic regression model to estimate the probability of artificial censoring in each interval among assign = 1 clones.

# Outcome:
#   artificial_cens = 1 if the clone is artificially censored in that interval,

# Key features:
# - poly(t_intrv, 2, raw=TRUE): flexible (quadratic) time trend in censoring risk
# - across the 12-week grace period.
# - Baseline demographics and time-varying covariates included to adjust for predictors of artificial censoring 

d_glm_wt1 = glm(artificial_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + 
                  as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                  as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                  as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                  as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                  as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                  as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) +
                  as.factor(Avg_dose_category_TV) + as.factor(m3_cfs_TV) + as.factor(musc_relax), data=art_cens_1, family=binomial())

# Add the model-predicted probability of artificial censoring to the dataset.
# fitted.values from the logistic model are Pr(artificial_cens = 1)
# These probabilities will be used to construct inverse-probability- of-censoring weights (IPCW) in later steps of the CCW analysis.
art_cens_1$pr_art_cens = d_glm_wt1$fitted.values  

# Display a summary of the logistic regression model used to estimate artificial censoring probabilities for assign = 1
# This provides coefficient estimates, standard errors, z-values, and p-values for each predictor
# Store the model summary object for further extraction
summary(d_glm_wt1)
summary_out<- summary (d_glm_wt1)

# Extract the regression coefficients table and convert it into a data frame for exporting or reporting
coef_df_1 <- as.data.frame((summary_out$coefficients))


write.csv(coef_df_1,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/odds_ratio_assign1_artiticial_censor.csv', row.names=TRUE)

# Combine the two datasets containing predicted probabilities of artificial censoring for each treatment strategy.

# art_cens_0: clones assigned to strategy 0 (no loop diuretic within 12 weeks)
# art_cens_1: clones assigned to strategy 1 (initiate loop diuretic within 12 weeks)

# After this step, art_cens_both contains all clones with their interval-specific predicted probabilities of artificial censoring,
# which will be used to construct inverse-probability-of-censoring weights.

art_cens_both <- rbind(art_cens_0,
                       art_cens_1)


# Merge predicted probabilities of artificial censoring back into the full analytic panel dataset.
# From art_cens_both we keep:
#   - BENE_ID_18900 : resident identifier
#   - t_intrv       : follow-up interval
#   - assign        : treatment strategy
#   - pr_art_cens   : predicted probability of artificial censoring

# The join is performed by resident ID, interval, and assigned strategy to ensure that each person-interval receives the correct predicted
# censoring probability from the strategy-specific model.

outcome_data_join = left_join(outcome_data,
                              select(art_cens_both, BENE_ID_18900, t_intrv, pr_art_cens, assign),
                              by=c('BENE_ID_18900', 't_intrv', 'assign'))

# Convert the dataset to a data.table object for efficient row-wise operations and variable creation.
setDT(outcome_data_join)

# Construct inverse-probability-of-censoring weights (IPCW).
# pr_art_cens represents: Pr(artificial censoring in this interval)
# Therefore, the probability of remaining uncensored in the interval is: 1 - pr_art_cens

# The IPCW weight for each interval during the grace period is:
#   1 / Pr(remaining uncensored)

# After the 12-week grace period (t_intrv > 12), artificial censoring due to treatment strategy deviation no longer occurs, 
# so weights are set to 1.
outcome_data_join[, art_cens_wt := fcase(
  assign==0 & t_intrv <= 12, 1 / (1-pr_art_cens), # inverse prob of remaining uncensored during grace period
  assign==0 & t_intrv > 12, 1, # can't artificially censor after grace period 
  assign==1 & t_intrv <= 12, 1 / (1-pr_art_cens), # inverse prob of remaining uncensored during grace period
  assign==1 & t_intrv > 12, 1 # can't artificially censor after grace period 
)]

# Calculate cumulative inverse-probability-of-censoring weights (IPCW).

# art_cens_wt contains the interval-specific weight: 
#   1 / Pr(remaining uncensored in that interval)

# The cumulative product of these weights over time gives the probability
# of remaining uncensored up to each interval

# Compute the cumulative product separately for each resident and treatment strategy (clone), identified by BENE_ID_18900 and assign.

outcome_data_join[
  , `:=`(art_cens_ipw = cumprod(art_cens_wt))
  , by = list(BENE_ID_18900, assign)]

# Examine the distribution of cumulative inverse-probability-of-censoring weights (IPCW) across all observations. 
summary(outcome_data_join$art_cens_ipw)

# Summarize the distribution of cumulative weights separately by treatment strategy.
# This is useful because censoring mechanisms and weight distributions may differ between assign = 0 and assign = 1.
outcome_data_join %>%
  group_by(assign) %>% 
  summarise(summary_stats = list(as.data.frame(as.list(summary(art_cens_ipw))))) %>%
  unnest(summary_stats)

# Examine selected quantiles of the cumulative inverse-probability-of- censoring weights (IPCW) across all observations.
quantile(outcome_data_join$art_cens_ipw,
         probs = c(0.01, 0.05, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.995, 0.997, 0.998),
         na.rm = TRUE)

# Compute the same quantiles separately by treatment strategy (assign).
# Weight distributions may differ by strategy because the censoring mechanisms differ between exposed and non-exposed clones.
outcome_data_join %>%
  group_by(assign) %>%
  summarise(quantiles = list(quantile(art_cens_ipw, probs = c(0.01, 0.05, 0.25, 0.5, 
                                                              0.75, 0.9, 0.95, 0.99, 
                                                              0.995, 0.997, 0.998, 1.00), 
                                      na.rm = TRUE))) %>%
  unnest_wider(quantiles)

# Save a PNG graphics device to save a plot of the distribution of cumulative inverse-probability-of-censoring weights.
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_overall_art_cens.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative inverse-probability-of-censoring weights (IPCW) by follow-up interval (t_intrv).
# This diagnostic plot helps assess:
#   - how weights evolve over time,
#   - overall stability of the censoring weights.
boxplot(
  art_cens_ipw ~ t_intrv,
  data = outcome_data_join,
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative ART Censoring IPW",
  main = "ART Censoring IPW by Time Interval\n(Overall)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()

# Save a PNG graphics device to save a plot of cumulative inverse-probability-of-censoring weights (IPCW) for clones assigned
# to the non-exposed strategy (assign = 0).

png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign0_art_cens.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative inverse-probability-of-censoring weights by follow-up interval restricted to assign = 0 clones.
boxplot(
  art_cens_ipw ~ t_intrv,
  data = outcome_data_join[assign == 0],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative ART Censoring IPW",
  main = "ART Censoring IPW by Time Interval\n(assign = 0)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()

# Save a PNG graphics device to save a plot of cumulative inverse-probability-of-censoring weights (IPCW) for clones assigned
# to the non-exposed strategy (assign = 1).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign1_art_cens.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative inverse-probability-of-censoring weights by follow-up interval restricted to assign = 1 clones.
boxplot(
  art_cens_ipw ~ t_intrv,
  data = outcome_data_join[assign == 1],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative ART Censoring IPW",
  main = "ART Censoring IPW by Time Interval\n(assign = 1)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)
dev.off()

## calculate DONH end censoring probabilities for assign = 0, all intervals

## ----------------------------------------------------------------------------------------
## Step: Estimate Drug Observable Nursing Home (DONH) censoring probabilities for assign = 0
## -----------------------------------------------------------------------------------------

# Subset to clones assigned to strategy 0 (assign = 0).
# DONH_cens is a censoring indicator for end of nursing home stay followup 

donh_cens_0 <- outcome_data %>%
  filter(assign == 0)

# Fit a pooled logistic regression model for DONH censoring.

# Outcome:
#   DONH_cens = 1 if follow-up is censored due to end of nursing home stay at/within a given interval

# Predictors:
#   - poly(t_intrv, 2, raw=TRUE): 
#     flexibly over follow-up time.
#   - baseline/time-varying covariates: included to model the probability of

# Purpose in this analysis:
#   This model provides Pr(DONH_cens = 1 | covariates), which can be used to
#   create inverse-probability-of-censoring weights for nursing home censoring (separately from artificial censoring weights).

d_glm_wt2 = glm(DONH_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + 
                  as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                  as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                  as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                  as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                  as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                  as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) +
                  as.factor(Avg_dose_category_TV) + as.factor(m3_cfs_TV) + as.factor(musc_relax), data=donh_cens_0, family=binomial())


# Store the predicted probability of DONH censoring for each person-interval among clones assigned to strategy 0 (assign = 0).
donh_cens_0$pr_donh_cens = d_glm_wt2$fitted.values  

# retrieve coefficients and odds ratios from assign = 0 DONH censoring model

# Display a summary of the pooled logistic regression model used to estimate DONH censoring probabilities for assign = 0.
# This provides coefficient estimates, standard errors, z-values, and p-values for each predictor.
summary(d_glm_wt2)

# Store the model summary object for extracting results.
summary_out<- summary (d_glm_wt2)

# Extract the regression coefficients table (estimates, SE, z, p-values) and convert it to a data frame for exporting or reporting.
coef_df <- as.data.frame((summary_out$coefficients))

# Save the coefficient table to a CSV file 
write.csv(coef_df,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/odds_ratio_assign0_DONH_censor.csv', row.names=TRUE)

## ------------------------------------------------------------------
## Step: Estimate nursing home (DONH) censoring probabilities
##       for clones assigned to strategy 1 (assign = 1)
## ------------------------------------------------------------------

# Subset the dataset to clones assigned to the exposed strategy (assign = 1).
donh_cens_1 <- outcome_data %>%
  filter(assign == 1)

# Fit a pooled logistic regression model to estimate the probability of DOMH censoring in each interval among assign = 1 clones.

# Outcome:
#   DONH_cens = 1 if follow-up ends due to DONH end at that interval

# Predictors:
#   - poly(t_intrv, 2, raw=TRUE): 
#   - Baseline and time-varying covariates representing demographics,
#     clinical status, medication use, utilization, and facility characteristics.

# Purpose:
#   The fitted probabilities from this model are later used to construct IPCW weights for DONH censoring
d_glm_wt3 = glm(DONH_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + as.factor(Prescriber_Type1) 
                  + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) +  as.factor(Anti_Dep_TCA) +
                  as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                  as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                  as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                  as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                  as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) +
                  as.factor(Avg_dose_category_TV) + as.factor(m3_cfs_TV) + as.factor(musc_relax), data=donh_cens_1, family=binomial())

# Store the predicted probability of nursing home censoring for each person-interval among clones assigned to strategy 1 (assign = 1).
donh_cens_1$pr_donh_cens = d_glm_wt3$fitted.values  

# Display a summary of the pooled logistic regression model used to estimate DONH censoring probabilities for assign = 1.
# This provides coefficient estimates, standard errors, z-values, and p-values for each predictor.
summary(d_glm_wt3)

# Store the model summary object for extracting results.
summary_out<- summary (d_glm_wt3)

# Extract the regression coefficients table (estimates, SE, z, p-values) and convert it to a data frame for exporting or reporting.
coef_df <- as.data.frame((summary_out$coefficients))

# Save the coefficient table to a CSV file 
write.csv(coef_df,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/odds_ratio_assign1_DONH_censor.csv', row.names=TRUE)

# Combine the datasets containing predicted probabilities of DONH censoring for both treatment strategies.

# donh_cens_0: clones assigned to strategy 0 (assign = 0)
# donh_cens_1: clones assigned to strategy 1 (assign = 1)

# After this step, donh_cens_both contains all clones with their interval-specific predicted probabilities of DONH censoring,
# which will be used to construct inverse-probability-of-censoring weights
donh_cens_both <- rbind(donh_cens_0,
                        donh_cens_1)

# Merge predicted probabilities of DONH censoring back into the main analytic dataset that already contains artificial censoring weights.

# From donh_cens_both we keep:
#   - BENE_ID_18900 : resident identifier
#   - t_intrv       : follow-up interval
#   - assign        : treatment strategy
#   - pr_donh_cens  : predicted probability of nursing home censoring

# The join is performed at the resident–interval–assign level so that each observation receives the correct predicted probability 
outcome_data_final = left_join(outcome_data_join,
                               select(donh_cens_both, BENE_ID_18900, t_intrv, pr_donh_cens, assign),
                               by=c('BENE_ID_18900', 't_intrv', 'assign'))

# Convert the dataset to a data.table object to allow efficient creation of new variables by reference.
setDT(outcome_data_final)

# Construct interval-specific inverse-probability-of-censoring weights for DONH censoring

# The probability of remaining uncensored due to DONH end in the interval is:
#   1 - pr_donh_cens

# The interval-specific weight is:
#   1 / Pr(remaining uncensored)

# This is applied to both treatment strategies because administrative
# censoring due to nursing home discharge can occur under either strategy.
outcome_data_final[, donh_cens_wt := fcase(
  assign==0, 1 / (1-pr_donh_cens), # inverse prob of no DONH censoring
  assign==1, 1 / (1-pr_donh_cens) # inverse prob of no DONH censoring
)]

# Calculate cumulative inverse-probability-of-censoring weights (IPCW) for DONH censoring.

# donh_cens_wt contains the interval-specific weight:
#   1 / Pr(remaining uncensored due to DONH censoring in that interval)

# Taking the cumulative product over time gives the inverse probability of remaining uncensored due to DONH end up to each interval.

# The cumulative weights are calculated separately for each resident and treatment strategy (clone), by BENE_ID_18900 and assign.
outcome_data_final[
  , `:=`(donh_cens_ipw = cumprod(donh_cens_wt))
  , by = list(BENE_ID_18900, assign)]

# Overall distribution of cumulative DONH censoring weights
summary(outcome_data_final$donh_cens_ipw)

# Distribution of cumulative DONH weights by assigned strategy (assign)
outcome_data_final %>%
  group_by(assign) %>%
  summarise(summary_stats = list(as.data.frame(as.list(summary(donh_cens_ipw))))) %>%
  unnest(summary_stats)

# Selected quantiles of cumulative DONH weights (overall)
quantile(outcome_data_final$donh_cens_ipw,
         probs = c(0.01, 0.05, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.995, 0.997, 0.998),
         na.rm = TRUE)

# Selected quantiles of cumulative DONH weights by assigned strategy (assign)
outcome_data_final %>%
  group_by(assign) %>%
  summarise(quantiles = list(quantile(donh_cens_ipw, probs = c(0.01, 0.05, 0.25, 0.5, 
                                                               0.75, 0.9, 0.95, 0.99, 
                                                               0.995, 0.997, 0.998), 
                                      na.rm = TRUE))) %>%
  unnest_wider(quantiles)

# Save a PNG graphics to save a plot of cumulative inverse-probability-of-censoring weights for DONH censoring.
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_overall_DONH_cens1.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative inverse-probability-of-censoring weights (IPCW) for DONH censoring by follow-up interval.
boxplot(
  donh_cens_ipw ~ t_intrv,
  data = outcome_data_final,
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative DONH Censoring IPW",
  main = "DONH Censoring IPW by Time Interval\n(Overall)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()


# Save a PNG graphics to save a plot of cumulative inverse-probability-of-censoring weights (IPCW) for DONH
# censoring among clones assigned to strategy 0 (assign = 0).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign0_DONH_cens.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative DONH censoring weights by follow-up interval restricted to assign = 0 clones.
boxplot(
  donh_cens_ipw ~ t_intrv,
  data = outcome_data_final[assign == 0],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative DONH Censoring IPW",
  main = "DONH Censoring IPW by Time Interval\n(assign = 0)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()

# Save a PNG graphics to save a plot of cumulative inverse-probability-of-censoring weights (IPCW) for DONH
# censoring among clones assigned to strategy 1 (assign = 1).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign1_DONH_cens.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of cumulative DONH censoring weights by follow-up interval restricted to assign = 1 clones.
boxplot(
  donh_cens_ipw ~ t_intrv,
  data = outcome_data_final[assign == 1],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative DONH Censoring IPW",
  main = "DONH Censoring IPW by Time Interval\n(assign = 1)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)
dev.off()


## calculate final ipw by multiplying artificial and natural censoring weights

# Construct the final inverse-probability-of-censoring weight (IPCW) by multiplying cumulative weights for:
#   1) Artificial censoring 
#   2) Drug Observable Nursing Home Time censoring 

# The final weight represents the inverse probability that a clone remains uncensored due to BOTH censoring processes up to each interval.
outcome_data_final$ipw = outcome_data_final$art_cens_ipw * outcome_data_final$donh_cens_ipw


# ------------------------------------------------------------------------------
# Weight diagnostics: FINAL combined IPCW (artificial censoring × DONH censoring)
# -------------------------------------------------------------------------------
# These summaries and quantiles assess the distribution and stability of the final inverse-probability-of-censoring weights (ipw), which combine:
#   - cumulative artificial censoring weights (art_cens_ipw), and
#   - cumulative drug observable nursing home time weights (donh_cens_ipw).

# Overall distribution of the final combined weights

summary(outcome_data_final$ipw)

# Distribution of final weights by assigned strategy (assign)
# (useful because weight distributions often differ by strategy in CCW analyses)
outcome_data_final %>%
  group_by(assign) %>%
  summarise(summary_stats = list(as.data.frame(as.list(summary(ipw))))) %>%
  unnest(summary_stats)

# Selected quantiles of the final combined weights (overall).
quantile(outcome_data_final$ipw,
         probs = c(0.01, 0.05, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.995, 0.997, 0.998),
         na.rm = TRUE)

# Selected quantiles of final weights by assigned strategy (assign)
outcome_data_final %>%
  group_by(assign) %>%
  summarise(quantiles = list(quantile(ipw, probs = c(0.01, 0.05, 0.25, 0.5, 
                                                     0.75, 0.9, 0.95, 0.99, 
                                                     0.995, 0.997, 0.998), 
                                      na.rm = TRUE))) %>%
  unnest_wider(quantiles)

# Save a PNG graphics to save a plot of the final combined inverse-probability weights (IPW).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_overall_combined_IPW1.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of the final combined weights by follow-up interval.
boxplot(
  ipw ~ t_intrv,
  data = outcome_data_final,
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative combined IPW",
  main = "Combined IPW by Time Interval\n(Overall)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()
 
# Save a PNG graphics to save a plot of the final combined inverse-probability weights (IPW) for clones
# assigned to strategy 0 (assign = 0).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign0_combined_IPW.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of the final combined weights by follow-up interval, restricted to assign = 0 clones.
boxplot(
  ipw ~ t_intrv,
  data = outcome_data_final[assign == 0],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative combined IPW",
  main = "Combined IPW by Time Interval\n(assign0)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()

# Save a PNG graphics to save a plot of the final combined inverse-probability weights (IPW) for clones
# assigned to strategy 1 (assign = 1).
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/boxplot_assign1_combined_IPW.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Create a boxplot of the final combined weights by follow-up interval, restricted to assign = 1 clones.
boxplot(
  ipw ~ t_intrv,
  data = outcome_data_final[assign == 1],
  xlab = "Time Interval (t_intrv)",
  ylab = "Cumulative combined IPW",
  main = "Combined IPW by Time Interval\n(assign1)",
  notch = TRUE,
  varwidth = TRUE,
  outline = FALSE,
  col = "lightblue", 
  border = "darkblue" 
)

dev.off()

# -----------------------------Outcome model -----------------------------

# Fit a pooled logistic regression model to estimate the probability of death during follow-up under each treatment strategy.

# Outcome:
#   event_death_final = 1 if death occurred 

# Predictors:
#   - poly(t_intrv, 2, raw = TRUE): 
#     to vary flexibly over follow-up time.
#   - assign: treatment strategy (0 = non-exposed, 1 = exposed).
#   - Interaction between time and assign allows the effect of strategy to vary over time.

# Weights:
#   ipw = final inverse-probability weights accounting for both artificial censoring and DONH time censoring.

# This weighted pooled logistic regression approximates a discrete-time hazard model for estimating cumulative incidence
# under each treatment strategy in the clone–censor–weight framework.
d_glm_pe = glm(event_death_final~ poly(t_intrv, 2, raw=T)*assign,data=outcome_data_final,
               family= binomial(), weights = ipw)


# Create new blank datasets to generate predicted probabilities of death from the weighted pooled logistic regression model.

# pred_prob0:  observations for treatment strategy 0
# pred_prob1:  observations for treatment strategy 1

# t_intrv = 1:53 represents the sequence of follow-up intervals over which predicted probabilities 
# (and later survival estimates) will be calculated.

# Combine the two datasets so that predicted probabilities can be generated for both strategies over all intervals.

pred_prob0 <- data.frame(t_intrv = 1:53, assign = 0)
pred_prob1 <- data.frame(t_intrv = 1:53, assign = 1)
pred_prob <- rbind(pred_prob0,
                   pred_prob1)

# Generate predicted probabilities of death for each follow-up interval and treatment strategy using the weighted pooled logistic regression model.
# type = "response" returns predicted probabilities on the probability scale:
#   Pr(event_death_final = 1 | t_intrv, assign)

pred_prob$pr_ev <- predict(d_glm_pe, pred_prob, type="response") 

# Summarize the distribution of predicted probabilities to check that values are within a reasonable range and to inspect overall scale.
summary(pred_prob$pr_ev) 

# Calculate predicted interval-specific event probabilities (pr_ev) by treatment strategy.
# pr_ev is the predicted discrete-time hazard:
#   Pr(death in interval t | alive and uncensored at start of interval t, assign)
# Survival through interval t is computed as the cumulative product of (1 - pr_ev) over intervals:
# Cumulative incidence (risk) through interval t is: 1 - pr_surv

pred_prob_surv <- pred_prob %>%
  group_by(assign) %>%
  mutate(pr_surv := cumprod(1-pr_ev)) %>%
  mutate(cumpr_ev = 1 - pr_surv) %>%
  ungroup()

# Reshape cumulative incidence estimates to compare treatment strategies.

# pred_prob_surv contains cumulative incidence of death (cumpr_ev) by interval (t_intrv) and treatment strategy (assign).

# pivot_wider reshapes the dataset so that cumulative incidence for each strategy appears in separate columns:
#   pr_ev_0 = cumulative incidence under strategy 0
#   pr_ev_1 = cumulative incidence under strategy 1

d_res1 = pred_prob_surv %>%
  pivot_wider(., id_cols =c('t_intrv'), 
              names_from = assign,
              names_prefix = 'pr_ev_',
              values_from = cumpr_ev
  ) %>%
  mutate(cid = pr_ev_1 - pr_ev_0,
         
         cir = pr_ev_1 / pr_ev_0)

# Save results to a CSV file for reporting, tables, or plotting.
write.csv(d_res1,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/d_res1_bl_TV_adjusted.csv', row.names=FALSE)

# ------------------------------------------------------------------
# Bootstrap setup (parallel + reproducibility)
# ------------------------------------------------------------------

# Allow large objects to be exported to parallel workers in the 'future' framework.
options(future.globals.maxSize = +Inf)

# allow ggsurvplot objects to be drawn in grid-based layouts (useful when saving multiple plots to a single page/device).
grid.draw.ggsurvplot = function(x) {
  survminer:::print.ggsurvplot(x, newpage=F)
}

# Store run metadata and bootstrap plan settings.
d_output = list(runtime = Sys.time(),
                runplan = list(boots = 500,
                               workers = 2, 
                               seed = as.integer(ymd('2025-08-14'))
                ))

# Set up parallel processing for bootstrap runs. multisession uses separate R sessions.
plan(multisession, workers = d_output$runplan$workers)

# Set seed so the bootstrap procedure is reproducible.
set.seed(d_output$runplan$seed)

# ------------------------------------------------------------------
# Bootstrap function: one replicate of the CCW analysis
# ------------------------------------------------------------------
d_fun_getplrwt = function(dta_outc, ...) {
  
  # --------------------------------------------------------------
  # Poisson bootstrap with clustering at the person level
  # --------------------------------------------------------------
  #  Generate a frequency weight per resident (cluster), then join it back to all person-interval rows for that resident.
  
  # freqwt ~ Poisson(1) approximates bootstrap resampling with replacement,
  d_freqwt = distinct(dta_outc, BENE_ID_18900) %>%
    mutate(., freqwt = rpois(n(), 1L))
  
  # Attach the cluster-level frequency weight to the full person-interval dataset.
  dta_outc = left_join(dta_outc, d_freqwt, by='BENE_ID_18900')
  
  # --------------------------------------------------------------
  # Create analysis subsets used to estimate censoring models
  # --------------------------------------------------------------
  # Artificial censoring models are fit within the 12-week grace period only,
  # because strategy adherence (loop initiation vs non-initiation) is defined there.
  dta_art0 <- dta_outc %>%
    filter(assign == 0 & t_intrv <= 12) # strategy 0 during grace period
  
  dta_art1 <- dta_outc %>%
    filter(assign == 1 & t_intrv <= 12) # strategy 1 during grace period
  
  # Nursing home (DONH) censoring models are fit over the full follow-up, since DONH discharge can occur at any time and ends observation.
  dta_donh0 <- dta_outc %>%
    filter(assign == 0)  # strategy 0, all intervals
  
  dta_donh1 <- dta_outc %>%
    filter(assign == 1) # strategy 1, all intervals
  
  # --------------------------------------------------------------
  # Artificial censoring models (bootstrap replicate)
  #   - Fit separately by assigned strategy (assign = 0 and assign = 1)
  #   - Restrict to grace period (t_intrv <= 12) via dta_art0/dta_art1
  #   - Use Poisson bootstrap frequency weights (freqwt) clustered by person
  # --------------------------------------------------------------
  
  # Strategy 0 (assign = 0): pooled logistic model for artificial censoring
  # Outcome:
  #   artificial_cens = 1 if the clone is artificially censored in the interval 
  #                    due to strategy deviation OR gabapentinoid discontinuation
  #                    OR gabapentinoid switch; 0 otherwise.
  # Predictors:
  #   poly(t_intrv, 2): flexible time trend in censoring risk over the grace period
  #   + measured covariates affecting censoring
  
  # Bootstrap:
  #   weights = freqwt applies the cluster-level Poisson bootstrap resampling
  
  d_glm_art0 = glm(artificial_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + 
                     as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                     as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                     as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                     as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                     as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                     as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(Avg_dose_category_TV) + 
                     as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) + as.factor(m3_cfs_TV) + as.factor(musc_relax), 
                   data=dta_art0, family=binomial(), weights=freqwt)
  
  # Store predicted probabilities of artificial censoring for strategy 0
  dta_art0$pr_art_cens = d_glm_art0$fitted.values
  
  # Strategy 1 (assign = 1): pooled logistic model for artificial censoring
  # Same structure as above, fit within assign = 1 clones during grace period
  d_glm_art1 = glm(artificial_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) + 
                     as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                     as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                     as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                     as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                     as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                     as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(Avg_dose_category_TV) + 
                     as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) + as.factor(m3_cfs_TV) + as.factor(musc_relax), 
                   data=dta_art1, family=binomial(), weights=freqwt)
  
  # Store predicted probabilities of artificial censoring for strategy 1
  dta_art1$pr_art_cens = d_glm_art1$fitted.values
  
  dta_art <- rbind(dta_art0,
                   dta_art1)
  
  # Combine strategy-specific datasets so predicted probabilities can be merged
  # back to the full person-interval dataset for weight construction.
  art_cens_dta = left_join(dta_outc, select(dta_art, BENE_ID_18900, t_intrv, pr_art_cens, assign),
                           by=c('BENE_ID_18900', 't_intrv', 'assign'))
  
  # --------------------------------------------------------------
  # Construct artificial censoring weights (interval + cumulative)
  # --------------------------------------------------------------
  
  # Convert to data.table for fast in-place assignment.
  setDT(art_cens_dta)
  
  # Create the interval-specific inverse-probability-of-censoring weight (IPCW) for artificial censoring.
  
  # pr_art_cens is the model-based probability of being artificially censored in the interval
  #   pr_art_cens = Pr(artificial_cens = 1 | covariates, assign)
  
  # Therefore, the probability of remaining uncensored in the interval is:
  #   1 - pr_art_cens
  
  # Interval-specific IPCW during the 12-week grace period:
  #   art_cens_wt = 1 / (1 - pr_art_cens)
  
  # After the grace period (t_intrv > 12), artificial censoring due to strategy
  # deviation (and the grace-period medication requirements) is not applied, so weights are set to 1.
  art_cens_dta[, art_cens_wt := fcase(
    assign==0 & t_intrv <= 12, 1 / (1-pr_art_cens), # inverse prob of remaining uncensored during grace period
    assign==0 & t_intrv > 12, 1, # can't artificially censor after grace period 
    assign==1 & t_intrv <= 12, 1 / (1-pr_art_cens), # inverse prob of remaining uncensored during grace period
    assign==1 & t_intrv > 12, 1 # can't artificially censor after grace period 
  )]
  
  # Calculate cumulative artificial censoring weights over time.
  
  # The cumulative product accumulates interval-specific IPCW to represent the inverse probability that a clone remains *artificially uncensored*
  # up to each interval:
  # Computed separately within each resident and assigned strategy (clone).
  
  art_cens_dta[
    , `:=`(art_cens_ipw = cumprod(art_cens_wt))
    , by = list(BENE_ID_18900, assign)]
  
  
  # --------------------------------------------------------------
  # Nursing home (DONH) censoring model (bootstrap replicate)
  #   - Fit separately by assigned strategy (assign = 0 here)
  #   - Uses pooled logistic regression over person-interval data
  #   - Applies Poisson bootstrap frequency weights (freqwt) clustered by person
  # --------------------------------------------------------------
  
  # Strategy 0 (assign = 0): pooled logistic model for administrative censoring
  # due to end of nursing home stay.
  
  # Outcome:
  #   DONH_cens = 1 if follow-up ends due to DONH time end 

  # Predictors:
  #   poly(t_intrv, 2): flexible time trend in NH discharge risk
  #   + measured covariates that may predict discharge/exit from NH.
  
  # Bootstrap:
  #   weights = freqwt applies cluster-level Poisson bootstrap resampling.
  d_glm_donh0 = glm(DONH_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) +
                      as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                      as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                      as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                      as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                      as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                      as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(Avg_dose_category_TV) + 
                      as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) + as.factor(m3_cfs_TV) + as.factor(musc_relax), 
                    data=dta_donh0, family=binomial(), weights=freqwt)
  
  # Store predicted probabilities of nursing home censoring for strategy 0:
  dta_donh0$pr_donh_cens = d_glm_donh0$fitted.values
  
  # Strategy 1 (assign = 1): pooled logistic model for DONH time censoring
  # Same structure as above, fit within assign = 1 clones during grace period
  d_glm_donh1 = glm(DONH_cens ~ poly(t_intrv, 2, raw=T) + as.factor(hkrtrace) + as.factor(hksex) + as.factor(calander_year) + as.factor(pain) +  
                      as.factor(Prescriber_Type1) + gagne_combined_wt + as.factor(Thia_Thia_Like_Diu) + as.factor(Anti_Dep_SSRI) + as.factor(Anti_Dep_SNRI) + 
                      as.factor(Anti_Dep_TCA) + as.factor(Benzodiazepines) + as.factor (opioid_final) + as.factor(Potassium_spa_diu) + as.factor(Corti_glu) + 
                      as.factor(ANTIPSYCHOTICS) + as.factor(antiepileptics) + as.factor(Dihydropyridine_CCB) + as.factor(Non_Dihydropyridine_CCB) + pos_nursing1+ 
                      as.factor(pain_fibro) + as.factor(epilep) + as.factor(adrd_final) + as.factor(Anxi_final) + as.factor(dip_bip_final) + as.factor(dib_mel_final)+
                      as.factor(sizecat4) + as.factor(profit) + as.factor(hosp_category) + as.factor(oupt_category) + as.factor(ER_category) + as.factor(drug_cnt_category)+
                      as.factor(age_category1) + as.factor(Pregabalin) + as.factor(dose_category_baseline)+ as.factor(Avg_dose_category_TV) + 
                      as.factor(m3_CFS_baseline) + as.factor(m3_adl_baseline) + as.factor(m3_cfs_TV) + as.factor(musc_relax), 
                    data=dta_donh1, family=binomial(), weights=freqwt)
  
  # Store predicted probabilities of DONH censoring for strategy 1
  dta_donh1$pr_donh_cens = d_glm_donh1$fitted.values
  
  # ----------------------------------------------------------------------------------------------------------------------
  # Combine DONH censoring predictions and merge with artificial censoring dataset to prepare for final weight construction
  # ------------------------------------------------------------------------------------------------------------------------
  
  # Combine strategy-specific DONH datasets so that predicted probabilities
  # of DONH censoring are available for all clones and intervals.
  dta_donh <- rbind(dta_donh0,
                    dta_donh1)
  
  # Merge predicted probabilities of DONH censoring into the dataset that already contains artificial censoring probabilities and weights.
  
  # Keys used for merging:
  #   BENE_ID_18900 : resident identifier
  #   t_intrv       : follow-up interval
  #   assign        : treatment strategy (clone)
  
  # After this step, cens_dta contains:
  #   - artificial censoring predictions and weights
  #   - predicted probabilities of DONH censoring (pr_donh_cens)

  cens_dta = left_join(art_cens_dta, select(dta_donh, BENE_ID_18900, t_intrv, pr_donh_cens, assign),
                       by=c('BENE_ID_18900', 't_intrv', 'assign'))
  
  # --------------------------------------------------------------
  # Construct interval-specific IPCW for DONH censoring
  # --------------------------------------------------------------
  
  # Convert to data.table for efficient in-place operations
  setDT(cens_dta)
  
  # pr_donh_cens is the model-based probability of being censored due to  end of DONH time in a given interval:
  #   pr_donh_cens = Pr(DONH_cens = 1 | covariates, assign)
  
  # Therefore, the probability of remaining uncensored due to DONH censoring is:
  #   1 - pr_donh_cens
  
  # The interval-specific inverse-probability-of-censoring weight (IPCW) is:
  #   donh_cens_wt = 1 / (1 - pr_donh_cens)
  
  # This applies to both treatment strategies because censoring due to DONH time can occur under either strategy.
  cens_dta[, donh_cens_wt := fcase(
    assign==0, 1 / (1-pr_donh_cens), # inverse prob of no DONH censoring
    assign==1, 1 / (1-pr_donh_cens) # inverse prob of no DONH censoring
  )]
  
  # --------------------------------------------------------------
  # Calculate cumulative IPCW for DONH censoring
  # --------------------------------------------------------------
  
  # donh_cens_wt contains the interval-specific inverse probability of remaining uncensored due to DONH end
  # The cumulative product over time gives the inverse probability  of remaining uncensored due to DONH censoring up to each interval
  # Computed separately within each resident and treatment strategy 
  
  cens_dta[
    , `:=`(donh_cens_ipw = cumprod(donh_cens_wt))
    , by = list(BENE_ID_18900, assign)]
  
  # --------------------------------------------------------------
  # Construct final inverse-probability-of-censoring weights (IPCW)
  # --------------------------------------------------------------
  
  # The final weight is the product of:
  #   1) cumulative artificial censoring weight (art_cens_ipw)
  #   2) cumulative DONH censoring weight (donh_cens_ipw)
  
  # This combined weight represents the inverse probability that a clone remains uncensored due to BOTH:
  #   - strategy-related censoring (artificial censoring), and
  #   - DONH end censoring
  # up to each follow-up interval.
  
  cens_dta$ipw = cens_dta$art_cens_ipw * cens_dta$donh_cens_ipw
  
  # --------------------------------------------------------------
  # Weighted outcome model (bootstrap replicate)
  # --------------------------------------------------------------
  
  # Fit a weighted pooled logistic regression model for the outcome.
  
  # Outcome:
  #   event_death_final = 1 if death occurred 
  
  # Predictors:
  #   poly(t_intrv, 2)        : flexible baseline hazard over time
  #   assign                  : treatment strategy
  #   poly(t_intrv, 2)*assign : allows time-varying effect of strategy
  
  # Weights:
  #   ipw     = inverse probability weights accounting for artificial
  #             and DONH censoring
  #   freqwt  = Poisson bootstrap frequency weights (clustered at person level)
  # Using weights = ipw * freqwt applies both censoring adjustment and bootstrap resampling in the same model fit.
  
  d_glm_outc = glm(event_death_final ~ poly(t_intrv, 2, raw=T)*assign, data=cens_dta,
                   family=binomial(), weights = ipw*freqwt)
  
  # --------------------------------------------------------------
  # Generate predicted probabilities of death under each strategy
  # --------------------------------------------------------------
  
  # Create hypothetical datasets representing follow-up intervals under each treatment strategy.
  pred0 <- data.frame(t_intrv = 1:53, assign = 0)
  pred1 <- data.frame(t_intrv = 1:53, assign = 1)
 
  # Combine both strategies into one dataset for prediction
   pred <- rbind(pred0,
                pred1)
  
  # Obtain predicted probabilities of death for each interval and strategy.
  pred$pr_ev <- predict(d_glm_outc, pred, type="response")
  
  # -------------------------------------------------------------------------------------
  # Convert predicted interval probabilities into survival and cumulative incidence estimates
  # -------------------------------------------------------------------------------------
    pred_surv <- pred %>%
    group_by(assign) %>%
    mutate(pr_surv := cumprod(1-pr_ev)) %>%
    mutate(cumpr_ev = 1 - pr_surv) %>%
    ungroup()
  
  
  # --------------------------------------------------------------
  # Summarize strategy-specific cumulative incidence and contrast them
  # --------------------------------------------------------------
  
  # Reshape cumulative incidence estimates so that strategy-specific risks are stored in separate columns at each follow-up interval:
  #   pr_ev_0 = cumulative incidence under strategy 0 (assign = 0)
  #   pr_ev_1 = cumulative incidence under strategy 1 (assign = 1)
  
  # Then compute contrasts:
  #   cid = pr_ev_1 - pr_ev_0   (cumulative incidence difference / risk difference)
  #   cir = pr_ev_1 / pr_ev_0   (cumulative incidence ratio / risk ratio)
  d_res_bs = pred_surv %>%
    pivot_wider(., id_cols =c('t_intrv'), 
                names_from = assign,
                names_prefix = 'pr_ev_',
                values_from = cumpr_ev
    ) %>%
    mutate(cid = pr_ev_1 - pr_ev_0,
           
           cir = pr_ev_1 / pr_ev_0)
  
  # Return the interval-specific cumulative incidence under each strategy and the resulting CID/CIR for this bootstrap replicate.
  return(d_res_bs)
}


# --------------------------------------------------------------
# Run Poisson bootstrap replicates in parallel and collect results
# --------------------------------------------------------------

# Extract the unique resident IDs (cluster unit for bootstrapping).
d_ids_1= distinct(outcome_data_final, BENE_ID_18900)

# Run the bootstrap replicates using parallel workers.

# future_map() iterates over 1:boots and calls the bootstrap function once per replicate. The bootstrap function:
#   - generates Poisson(1) frequency weights at the person level,
#   - re-fits censoring models,
#   - re-computes CCW weights,
#   - re-fits the weighted outcome model,
#   - returns interval-specific cumulative incidence under each strategy
#     and contrasts (CID/CIR).

# furrr_options(seed = TRUE) ensures reproducible parallel streams.
d_bs = future_map(.x = 1:d_output$runplan$boots,
                  .f = ~d_fun_getplrwt(outcome_data, d_ids_1,
                                       .x),
                  .options = furrr_options(seed = T))

# Combine results from all bootstrap replicates into a single long dataset.
# bind_rows(.id='boot') creates a bootstrap replicate identifier as a character; then convert it to numeric.
d_surv = d_bs %>%
  bind_rows(.id = 'boot') %>%
  mutate(boot = as.numeric(boot))

# focus on a (last) specific follow-up interval (week 52) to summarize bootstrap uncertainty for the 52-week estimand (e.g., risk difference CID).
d_hist = d_surv %>%
  filter(t_intrv == 52) 

# --------------------------------------------------------------
# Plot bootstrap distribution 
# --------------------------------------------------------------

# Save a PNG graphics to save a histogram plot of bootstrap estimates
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/bs_hist_rd.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# --------------------------------------------------------------
# Histogram of bootstrap distribution: Risk Difference (CID)
# --------------------------------------------------------------

# Plot histogram of the bootstrap estimates of cumulative incidence difference
# (risk difference) at the selected follow-up interval 
# This visualizes the sampling variability of the estimand across bootstrap replicates.
h_rd <- hist(d_hist$cid, main = "Bootstrap distribution", xlab = "Risk difference")

dev.off()

# --------------------------------------------------------------
# Histogram of bootstrap distribution: Risk Ratio (CIR)
# --------------------------------------------------------------

# Save a new PNG figure for the risk ratio histogram
png(
  filename = "P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/bs_hist_rr.png",
  width    = 800,    # in pixels
  height   = 600,    # in pixels
  res      = 100     # resolution in ppi
)

# Plot histogram of bootstrap estimates of cumulative incidence ratio (risk ratio) at the selected follow-up interval.
h_rr <- hist(d_hist$cir, main = "Bootstrap distribution", xlab = "Risk ratio")

dev.off()

# --------------------------------------------------------------
# Construct bootstrap confidence intervals for cumulative incidence and effect estimates
# --------------------------------------------------------------

# d_surv contains results from all bootstrap replicates.
# For each follow-up interval, we compute percentile-based 95% confidence intervals (2.5th and 97.5th percentiles)
# for:
#   - cumulative incidence under strategy 0 (pr_ev_0)
#   - cumulative incidence under strategy 1 (pr_ev_1)
#   - cumulative incidence ratio (cir)
#   - cumulative incidence difference (cid)

d_summ_surv1 = d_surv %>%
  group_by(t_intrv) %>%
  summarize(pr_ev_0_lc = quantile(pr_ev_0, 0.025, na.rm=T),
            pr_ev_1_lc = quantile(pr_ev_1, 0.025, na.rm=T),
            cir_lc = quantile(cir, 0.025, na.rm=T),
            cid_lc = quantile(cid, 0.025, na.rm=T),
            pr_ev_0_uc = quantile(pr_ev_0, 0.975, na.rm=T),
            pr_ev_1_uc = quantile(pr_ev_1, 0.975, na.rm=T),
            cir_uc = quantile(cir, 0.975, na.rm=T),
            cid_uc = quantile(cid, 0.975, na.rm=T)) %>%
  
  # Combine point estimates from the main (non-bootstrap) analysis stored in d_res1, so each interval contains:
  #   point estimate + bootstrap confidence interval
  bind_cols(select(d_res1, pr_ev_0, pr_ev_1, cir, cid),
            .)
# Save results in CSV file
write.csv(d_summ_surv1,file='P:/casca/shared/Richa/Aim 3A/Death/TV_adjusted/death_bl_tv_adjusted_ci.csv', row.names=FALSE)

