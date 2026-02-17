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
