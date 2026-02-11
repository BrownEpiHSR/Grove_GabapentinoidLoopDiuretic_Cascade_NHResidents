# IN PROGRESS...Target-Trial-Emulation-Using-CCW-and-Bootstrap-Inference
### Estimating the Effect of Prescribing Cascades on All-Cause Mortality Using Clone–Censor–Weighting with Bootstrap-Based Inference in R

## Overview
This repository contains code to estimate the effect of loop diuretic prescribing cascades following gabapentinoid initiation on all-cause mortality among older nursing home residents. The analysis emulates a target trial using a clone–censor–weight (CCW) design and estimates uncertainty using bootstrap-based inference in R.

In this study, eligible residents are individuals initiating a gabapentinoid. The date of gabapentinoid initiation defines time zero.

### Two treatment strategies are compared:
1. Cascade-exposed strategy: Initiate a loop diuretic within 12 weeks of gabapentinoid initiation and remain on gabapentinoid therapy during this period.
2. Non-exposed strategy: Do not initiate a loop diuretic within 12 weeks of gabapentinoid initiation and remain on gabapentinoid therapy during this period.

A 12-week grace period is used to allow loop diuretic initiation while avoiding immortal time bias.

### Clone–Censor–Weight Design

The analysis follows below core steps:

1. Cloning
Each eligible resident is duplicated (cloned) and assigned to both treatment strategies at baseline. At the start of follow-up, both clones are identical and contribute person-time under their assigned strategy.

2. Artificial Censoring
Clones are artificially censored when their observed treatment trajectory deviates from the assigned strategy. Deviations include:
* Initiating a loop diuretic within the grace period when assigned to the non-exposed strategy.
* Failing to initiate a loop diuretic within the grace period when assigned to the exposed strategy.
* Discontinuation or switching of gabapentinoid during the grace period, when continued use is required under both strategies.
  
Follow-up for each clone ends at the earliest of:
* Death
* Deviation from assigned strategy
* Hospice
* Enrollment end
* Drug observable nursing home time end
* Study end date (December 31, 2022)
* End of followup time

3. Durg Observable Nurisng Home Time (DONH) Censoring
Clones are censored when their observed treatment trajectory deviates from the assigned strategy. Deviations include:
* Initiating a loop diuretic within the grace period when assigned to the non-exposed strategy.
* Failing to initiate a loop diuretic within the grace period when assigned to the exposed strategy.
* Discontinuation or switching of gabapentinoid during the grace period, when continued use is required under both strategies.
  
Follow-up for each clone ends at the earliest of:
* Death
* Deviation from assigned strategy
* Hospice
* Enrollment end
* Drug observable nursing home time end
* Study end date (December 31, 2022)
* End of followup time

5. Weighting

Outcome models are weighted by the inverse probability of remaining uncensored, estimated using measured baseline and time-varying covariates. 
Generated inverse probability weights that account for 2 types of censoring: 
* 1) artificial censoring due to deviation from the assigned treatment strategy (as part of the clone-censor-weight approach), and
* 2) censoring due to the end of the nursing home episode, which was the most common form of natural censoring in our study
These weights allow estimation of outcome risks that approximate those expected under sustained adherence to each strategy.

### Outcome
The primary outcome is all-cause mortality. Deaths are counted if they occur before censoring.
### Statistical Inference
Risk estimates and confidence intervals are obtained using bootstrap resampling in R.

### Data Structure
The analytic dataset is a weekly panel dataset in which each eligible resident is duplicated into two clones corresponding to the two treatment strategies.
* Included both set of cloned assigned and unassigned
* Person weekly panel dataset
* Contains treatment strategy indicator (Assign)
* Contains baseline and time varying covariates
