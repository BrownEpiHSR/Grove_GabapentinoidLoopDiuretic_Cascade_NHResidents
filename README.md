# IN PROGRESS...Target-Trial-Emulation-Using-CCW-and-Bootstrap-Inference
### Estimating the Effect of Prescribing Cascades on All-Cause Mortality Using Clone–Censor–Weighting with Bootstrap-Based Inference in R

## Overview
This repository contains code to estimate the effect of loop diuretic prescribing cascades following gabapentinoid initiation on all-cause mortality among older nursing home residents. The analysis emulates a target trial using a clone–censor–weight (CCW) design and estimates uncertainty using bootstrap-based inference in R.

In this study, eligible residents are individuals initiating a gabapentinoid. The date of gabapentinoid initiation defines time zero.

### Two treatment strategies are compared:
1. Cascade-exposed strategy: initiate a loop diuretic within 12 weeks of gabapentinoid initiation and remain on gabapentinoid therapy during this period.
2. Non-exposed strategy: do not initiate a loop diuretic within 12 weeks of gabapentinoid initiation and remain on gabapentinoid therapy during this period.

A 12-week grace period is used to allow loop diuretic initiation while avoiding immortal time bias.
