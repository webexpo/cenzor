##############################################################
#
#   CENSORED DATA EXPLORATION - R scripts
#
#   EXPOSTATS MODEL (lognormal , informedvar prior)
#
#   Posterior sample of the lognormal parameters
#
#   Author : Jérôme Lavoué
#
#   V1.0 December 2026
#
#############################################################


## required libraries and scripts (see load_libraries.R)

# library(rjags)
# source("DATA PREPARATION/SEG ANALYSIS/webexpo.seg.dataprep.R")
# source("JAGS MODELS/SEG ANALYSIS/webexpo.seg.mainbayesian.R")
# source("JAGS MODELS/SEG ANALYSIS/webexpo.seg.informedvarbayesian.R")
# source("JAGS MODELS/SEG ANALYSIS/webexpo.seg.informedvarbayesian.models.R")


##
#
#  MODEL :
#
#  log(X) ~ N(mu , sigma)
#
#  informedvar prior (Expostats) :
#
#     mu - log(OEL) ~ U(mu.lower , mu.upper)      (i.e. prior on log(GM/OEL))
#     log(sigma)    ~ N(log.sigma.mu , 1/sqrt(log.sigma.prec))
#
#  Expostats "default" prior : mu.lower = -20 , mu.upper = 20
#  (examples of alternatives : mu.lower = log(0.0005) "ihda" , mu.lower = log(0.1) "worstcase")
#
#  NOTE : because the prior on mu is defined relative to the OEL, the OEL influences the
#  posterior only through the bounds mu.lower / mu.upper
#
##


##
#
#  INPUT :
#
# vector of observations (webexpo format : "27.8" , "<36.3" , ">200" , "[40.1-90.2]")
# OEL
# prior specification (informedvar)
# MCMC parameters
#
##

##
#
#  OUTPUT : list
#
# mu.chain    : posterior sample of mu (mean of log(X) , original units)
# sigma.chain : posterior sample of sigma (SD of log(X))
#
##


expostats.posterior <- function(

                      data.sample = c("27.8","41","29","<36.3","<41.7","<10.8","54.4","30","[40.1-90.2]","200") ,

                      #input parameters
                      oel = 100 ,

                      #prior informedvar (default values valid for the lognormal distribution)
                      mu.lower = -20 ,
                      mu.upper = 20  ,
                      log.sigma.mu = -0.1744 ,
                      log.sigma.prec = 2.5523 ,

                      #MCMC parameters
                      n.iter = 25000 ,
                      n.burnin = 5000 ,

                      init.mu = log(0.3) ,
                      init.sigma = log(2.5) ) {


#input preparation

      data.sample <- data.sample[!is.na(data.sample) & data.sample!=""]

      if ( mu.lower >= mu.upper ) stop("mu.lower must be smaller than mu.upper")

      #initial value of mu (log(GM/OEL) scale) must lie within the prior support : moved just inside the nearest bound
      margin <- 0.01 * (mu.upper - mu.lower)

      if ( init.mu <= mu.lower | init.mu >= mu.upper ) {

        init.mu <- min( max( init.mu , mu.lower + margin ) , mu.upper - margin )

        message( "init.mu outside [mu.lower , mu.upper] : set to " , signif(init.mu,3) )
      }


#bayesian calculations (Webexpo global function , lognormal informedvar model , no measurement error)

      res <- Webexpo.seg.globalbayesian.jags( data.sample = data.sample ,
                                              is.lognormal = TRUE ,
                                              error.type = "none" ,
                                              oel = oel ,
                                              prior.model = "informedvar" ,
                                              mu.lower = mu.lower ,
                                              mu.upper = mu.upper ,
                                              log.sigma.mu = log.sigma.mu ,
                                              log.sigma.prec = log.sigma.prec ,
                                              n.iter = n.iter ,
                                              n.burnin = n.burnin ,
                                              init.mu = init.mu ,
                                              init.sigma = init.sigma )


#results (mu.chain already back-transformed to original units by the Webexpo function)

      return( list( mu.chain = as.numeric(res$mu.chain) ,
                    sigma.chain = as.numeric(res$sigma.chain) ) )

}
