##############################################################
#
#   CENSORED DATA EXPLORATION - R scripts
#
#   LOADING OF LIBRARIES AND EXTERNAL SCRIPTS
#
#   - R packages
#   - Webexpo scripts (JAGS , informedvar model) from github
#   - BayesianMixture scripts (STAN) from github , including compilation of the STAN models
#
#   Author : Jérôme Lavoué
#
#   V1.0 December 2026
#
#############################################################

# NOTE : JAGS (https://mcmc-jags.sourceforge.io/) must be installed on the system for rjags
# NOTE : the compilation of the STAN models takes a few minutes ; it is done once here,
#        and the compiled model (stanmodel.mixt) is passed as an argument to mixture.posterior()


## 1. required libraries

library(rjags)
library(rstan)
library(devtools)


## 2. helper : sourcing a script from a github repository

github.source <- function( base_url , rel_path , file_name ) {

  # Encode components individually (spaces -> %20)
  rel_path_enc <- vapply(strsplit(rel_path, "/")[[1]], URLencode, character(1), reserved = TRUE)
  file_name_enc <- URLencode(file_name, reserved = TRUE)

  # Concatenation
  full_url <- paste(c(base_url, rel_path_enc, file_name_enc), collapse = "/")

  message("Sourcing: ", full_url)
  devtools::source_url(full_url)
}


## 3. Webexpo scripts

webexpo_url <- "https://raw.githubusercontent.com/webexpo/webexpo_r_lib/refs/heads/master"

    #data preparation
    github.source( webexpo_url , "DATA PREPARATION/SEG ANALYSIS" , "webexpo.seg.dataprep.R" )

    #bayesian models (informedvar)
    github.source( webexpo_url , "jags models/SEG ANALYSIS" , "webexpo.seg.mainbayesian.R" )
    github.source( webexpo_url , "jags models/SEG ANALYSIS" , "webexpo.seg.informedvarbayesian.R" )
    github.source( webexpo_url , "jags models/SEG ANALYSIS" , "webexpo.seg.informedvarbayesian.models.R" )


## 4. BayesianMixture scripts

mixture_url <- "https://raw.githubusercontent.com/webexpo/BayesianMixture/refs/heads/main"

    #STAN model definition and compilation (creates stanmodel.mixt and stanmodel.cens) - takes some minutes
    github.source( mixture_url , "stan scripts" , "STAN_models_definition.R" )

    #posterior sample generation (stan_bayes.mixt)
    github.source( mixture_url , "stan scripts" , "STAN_posterior_creation.R" )


## 5. local functions

    source("scripts/expostats_posterior.R")
    source("scripts/mixture_posterior.R")
    source("scripts/binomial_posterior.R")
