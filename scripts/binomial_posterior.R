##############################################################
#
#   CENSORED DATA EXPLORATION - R scripts
#
#   BETA-BINOMIAL MODEL
#
#   Posterior sample of the probability of exceeding the OEL
#
#   Author : Jérôme Lavoué
#
#   V1.0 December 2026
#
#############################################################


## required libraries

# none (rbeta is in the stats package, loaded by default)


##
#
#  PRINCIPLE :
#
#  Each observation is classified with regard to the OEL, by comparing its plausible
#  range of values to the OEL :
#
#     upper bound <= OEL   -> failure   (does not exceed the OEL)
#     lower bound >= OEL   -> success   (exceeds the OEL)
#     otherwise            -> exclusion (censoring range straddles the OEL, undeterminable)
#
#  Plausible range of values according to the censoring type :
#
#     exact value  "x"      -> [x , x]
#     left censored "<x"    -> [0 , x]
#     right censored ">x"   -> [x , Inf]
#     interval "[a-b]"      -> [a , b]
#
#  p (probability of exceeding the OEL) ~ Beta(prior.alpha , prior.beta)
#  Posterior : Beta(prior.alpha + n.success , prior.beta + n.failure)  (conjugate, no MCMC)
#
##


##
#
#  INPUT :
#
# vector of observations (webexpo format : "27.8" , "<36.3" , ">200" , "[40.1-90.2]")
# OEL
# prior specification (Beta distribution on p)
# number of posterior draws
#
##

##
#
#  OUTPUT : list
#
# p.chain     : posterior sample of p (probability of exceeding the OEL , 0-1 scale)
# n.success   : number of observations exceeding the OEL
# n.failure   : number of observations not exceeding the OEL
# n.exclusion : number of observations excluded (censoring range straddles the OEL)
# post.alpha , post.beta : parameters of the Beta posterior
# status      : classification of each observation ("success" / "failure" / "exclusion")
#
##



##### helper : plausible range of values of one observation (webexpo format)

binomial.parse.range <- function( x ) {

  x <- trimws(x)

  #left censored
  if (substring(x,1,1)=="<") return( c( lower = 0 , upper = as.numeric(substring(x,2)) ) )

  #right censored
  if (substring(x,1,1)==">") return( c( lower = as.numeric(substring(x,2)) , upper = Inf ) )

  #interval censored
  if (substring(x,1,1)=="[") {

    lower <- as.numeric(substring(x,2,regexpr("-",x,fixed=TRUE)-1))
    upper <- as.numeric(substring(x,regexpr("-",x,fixed=TRUE)+1,nchar(x)-1))

    return( c( lower = lower , upper = upper ) )
  }

  #observed value
  return( c( lower = as.numeric(x) , upper = as.numeric(x) ) )

}



##### main function

binomial.posterior <- function(

                      data.sample = c("27.8","41","29","<36.3","<41.7","<10.8","54.4","30","[40.1-90.2]","200") ,

                      #input parameters
                      oel = 100 ,

                      #prior (Beta distribution on p , default is uniform)
                      prior.alpha = 1 ,
                      prior.beta = 1 ,

                      #number of posterior draws
                      n.iter = 25000 ) {


#input preparation (plausible range of each observation)

      data.sample <- data.sample[!is.na(data.sample) & data.sample!=""]

      ranges <- t( vapply( data.sample , binomial.parse.range , numeric(2) ) )

      if ( any(is.na(ranges)) ) stop("Some observations could not be parsed : ",
                                     paste(data.sample[apply(is.na(ranges),1,any)], collapse=" , "))


#classification with regard to the OEL

      status <- ifelse( ranges[,"upper"] <= oel , "failure" ,
                        ifelse( ranges[,"lower"] >= oel , "success" , "exclusion" ) )

      names(status) <- NULL

      n.success   <- sum(status=="success")
      n.failure   <- sum(status=="failure")
      n.exclusion <- sum(status=="exclusion")

      if (n.exclusion > 0) message( n.exclusion , " observation(s) excluded : censoring range straddles the OEL" )


#posterior (conjugate Beta-Binomial)

      post.alpha <- prior.alpha + n.success
      post.beta  <- prior.beta  + n.failure

      p.chain <- rbeta( n.iter , post.alpha , post.beta )


#results

      return( list( p.chain = p.chain ,
                    n.success = n.success ,
                    n.failure = n.failure ,
                    n.exclusion = n.exclusion ,
                    post.alpha = post.alpha ,
                    post.beta = post.beta ,
                    status = status ) )

}
