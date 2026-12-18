##############################################################
#
#   CENSORED DATA EXPLORATION - R scripts
#
#   BAYESIAN MIXTURE MODEL (lognormal + point mass of true zeros)
#
#   Posterior sample of the mixture parameters
#
#   Author : Jérôme Lavoué
#
#   V1.0 December 2026
#
#############################################################


## required libraries and scripts (see load_libraries.R)

# library(rstan)
# source("stan scripts/STAN_models_definition.R")   creates the compiled model stanmodel.mixt
# source("stan scripts/STAN_posterior_creation.R")  stan_bayes.mixt function


##
#
#  MODEL (BayesianMixture repository) :
#
#  with probability omega          : X = 0 (true zero , always reported as non-detect)
#  with probability (1 - omega)    : log(X) ~ N(mu , sigma)
#
#  priors : mu ~ N(0 , 3.16) (on the median-centered scale) , log(sigma) ~ N(-0.1744 , 0.626) ,
#           Pmax ~ Beta(N0 , N - N0) , omega ~ U(0 , Pmax)
#
#  The model only handles left censoring. Therefore :
#     interval censored "[a-b]" -> converted into "<b"
#     right censored ">x"       -> not supported (error)
#
#  The Pmax prior requires at least one non-detect and one detected value.
#
##


##
#
#  INPUT :
#
# vector of observations (webexpo format : "27.8" , "<36.3" , "[40.1-90.2]")
# compiled STAN model
# MCMC parameters (4 chains)
#
##

##
#
#  OUTPUT : list
#
# mu.chain    : posterior sample of mu (mean of log(X) for the lognormal component , original units)
# sigma.chain : posterior sample of sigma (SD of log(X) for the lognormal component)
# omega.chain : posterior sample of omega (proportion of true zeros)
#
##


mixture.posterior <- function(

                      data.sample = c("27.8","41","29","<36.3","<41.7","<10.8","54.4","30","[40.1-90.2]","200") ,

                      #compiled STAN model (from STAN_models_definition.R)
                      mymodel = stanmodel.mixt ,

                      #MCMC parameters (per chain , n.iter includes n.warmup)
                      n.iter = 10000 ,
                      n.warmup = 2000 ) {


#input preparation

      data.sample <- trimws( data.sample[!is.na(data.sample) & data.sample!=""] )

      #right censored : not supported
      if ( any(substring(data.sample,1,1)==">") ) stop("Right censored observations ('>x') are not supported by the mixture model")

      #interval censored : "[a-b]" -> "<b"
      is.int <- substring(data.sample,1,1)=="["

      if ( any(is.int) ) {

        data.sample[is.int] <- paste0( "<" , substring(data.sample[is.int],regexpr("-",data.sample[is.int],fixed=TRUE)+1,nchar(data.sample[is.int])-1) )

        message( sum(is.int) , " interval censored observation(s) converted to '<upper bound'" )
      }

      #formatting for stan_bayes.mixt
      x.is.observed <- substring(data.sample,1,1)!="<"

      x <- suppressWarnings( as.numeric(data.sample) )
      x[!x.is.observed] <- as.numeric( substring(data.sample[!x.is.observed],2) )

      if ( any(is.na(x)) ) stop("Some observations could not be parsed : ", paste(data.sample[is.na(x)], collapse=" , "))

      n  <- length(x)
      n0 <- sum(!x.is.observed)

      if ( n0==0 | n0==n ) stop("The mixture model requires at least one non-detect and one detected value")

      formatted.data <- list( data = data.sample ,
                              x.is.observed = x.is.observed ,
                              x = x ,
                              n = n ,
                              n0 = n0 ,
                              LOQ = x[!x.is.observed] )


#bayesian calculations (BayesianMixture function , data centered on the median)

      res <- stan_bayes.mixt( data.sample = formatted.data ,
                              n.iter = n.iter ,
                              n.warmup = n.warmup ,
                              mymodel = mymodel )

      chains <- rstan::extract( res$stanFit , c("mu","sigma","omega") , permuted = TRUE , inc_warmup = FALSE )


#results (mu back-transformed to original units)

      return( list( mu.chain = as.numeric(chains$mu) + log(res$centering) ,
                    sigma.chain = as.numeric(chains$sigma) ,
                    omega.chain = as.numeric(chains$omega) ) )

}
