### logLik.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: apr 11 2024 (14:16) 
## Version: 
## Last-Updated: aug 10 2026 (10:58) 
##           By: Brice Ozenne
##     Update #: 141
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * logLik.lmbreak
##' @export
logLik.lmbreak <- function(object, continuity = NULL, ...){

    ## ** normalize user input
    ## *** dots
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** continuity
    if(is.null(continuity)){
        continuity <- (object$opt$continuity==FALSE)
    }

    ## ** extract from object
    if(continuity && !is.null(attr(object$model,"continuity"))){
        model <- attr(object$model,"continuity")
    }else{
        model <- object$model
    }

    out <- as.double(stats::logLik(model))

    ## ** export
    return(out)

}

## * logLik.lmmbreak
##' @export
logLik.lmmbreak <- function(object, ...){

    ## ** normalize user input
    ## *** dots
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** continuity
    out <- object$opt$value

    ## ** export
    return(out)

}

## * logLik.mlmbreak
##' @export
logLik.mlmbreak <- function(object, cluster = FALSE, ...){

        ## ** extract from object
    var.cluster <- object$args$cluster
    U.cluster <- object$args$U.cluster

    ## ** normalize user input
    ## *** cluster
    if(is.null(cluster) || identical(cluster,FALSE)){
        cluster.level <- U.cluster
    }else if(is.numeric(cluster)){
        if(cluster %in% 1:length(U.cluster) == FALSE){
            stop("When a numeric value \'cluster\' should be an integer between 1 and the number of cluster (here ",length(U.cluster),"). \n")
        }else{
            cluster.level <- U.cluster[cluster]
        }
    }else if(is.character(cluster) || is.factor(cluster)){
        cluster <- as.character(cluster) 
        if(cluster %in% U.cluster == FALSE){
            stop("When a character or factor value, \'cluster\' should be one of the strings representing the clusters (here \"",utils::head(U.cluster,1),"\", ... \"",utils::tail(U.cluster,1),"\"). \n")
        }else{
            cluster.level <- cluster
        }
    }else{
        stop("\'cluster\' should either be indexing the cluster (1 or 2 or ..., i.e. numeric) \n",
             "or the character string identifying the cluster (character or factor).")
    }

    ## ** extract logLik
    vec.logLik <- unlist(lapply(object$model,stats::logLik, ...))
    if(is.null(cluster) || identical(cluster,FALSE)){
        ## total log-likelihood
        out <- sum(vec.logLik)
    }else{
        ## individual log-likelihood
        out <- vec.logLik[match(cluster.level,U.cluster)]
    }

    ## ** export
    return(out)

}

## * .logLik.lmmbreak (documentation)
##' @title Mixed Model Likelihood for 10 pattern
##' @description Evaluate the log-likelihood of a breakpoint model with 1 random slope, 1 random breakpoint, and one plateau (10 pattern) using numerical integration.
##'
##' @param Y [numeric vector] outcome values
##' @param t [numeric vector] timepoints at which the outcome value were measured.
##' @param beta [numeric] value of the population slope parameter.
##' @param psi [numeric] value of the population breakpoint.
##' @param tau_uu [numeric,>0] variance of the subject specific deviations to the population slope.
##' @param tau_vv [numeric] variance of the subject specific deviations to the population breakpoint.
##' @param tau_uv [numeric,>0] covariance between the subject specific deviations slope and breapoint.
##' @param sigma2 [numeric,>0] residual variance.
##' @param lower [numeric] lower bound for the numerical integration: below this value the density of the random effect distribution is ignored.
##' @param upper [numeric] upper bound for the numerical integration: above this value the density of the random effect distribution is ignored.
##' @param indiv [logical] should the log-likelihood be output for each observation or only its sum across all observations
##' @param transformation [FALSE or numeric] should the population parameter be back-transformed? If so the value used to rescale the breakpoints should be provided. 
##' @param integration [character] method use to compute the likelihood: \code{"bivariate"} or \code{"univariate"}.
##' The latter is much faster. \code{"univariate-fast"} precomputes some quantities involved in \code{"univariate"} so is slightly faster.
##'
##' @return A numeric value for the value of the total log-likelihood (\code{indiv=FALSE}) or a \code{data.frame} with as many rows as observations (\code{indiv=TRUE}).

## * .logLik.lmmbreak (examples)
##' @examples
##' #### EXAMPLE 1 ####
##' .logLik.lmmbreak(Y = 0, t = 0, beta = 0, psi = 0, tau_uu = 1, tau_uv = 0, tau_vv = 1, sigma2 = 1)
##' ##   integral1 error1 integral2       error2  integral error    logLik
##' ## 1 0.1994711      0 0.1575104 2.383673e-06 0.3569815    NA -1.030071
##'
##' ## first integral
##' pnorm(5)*(1-pnorm(0)) / sqrt(2*pi)
##' ## second integral
##' pnorm(0) * integrate(f = function(u){return(exp(-u^2/2) / sqrt(1+u^2))}, lower = -5, upper = 5)$value / (2*pi)
##'
##' .logLik.lmmbreak(Y = 0, t = 0, beta = 0, psi = 0, tau_uu = 1, tau_uv = 0, tau_vv = 1, sigma2 = 1, lower = -5, upper = 5, integration = "bivariate")
##' ## integral1 error1 integral2 error2  integral        error    logLik
##' ##        NA     NA        NA     NA 0.3569812 3.522105e-06 -1.030072
##' 
##' #### EXAMPLE 2 ####
##' .logLik.lmmbreak(Y = 0, t = 0, beta = 1, psi = 1, tau_uu = 1, tau_uv = 0, tau_vv = 1, sigma2 = 1)
##' ##   integral1 error1  integral2       error2  integral error     logLik
##' ## 1  0.335648      0 0.05056138 1.418779e-06 0.3862094    NA -0.9513756
##' .logLik.lmmbreak(Y = 0, t = 0, beta = 1, psi = 1, tau_uu = 1, tau_uv = 0, tau_vv = 1, sigma2 = 1, lower = -5, upper = 5, integration = "bivariate")
##' ##  integral1 error1 integral2 error2  integral        error     logLik
##' ##         NA     NA        NA     NA 0.3862079 3.845569e-06 -0.9513795
##' 
##' #### EXAMPLE 3 ####
##' .logLik.lmmbreak(Y = 0.5, t = 2.2, beta = 1, psi = 3, tau_uu = 2, tau_uv = 0.3, tau_vv = 0.25, sigma2 = 1)
##' ##    integral1 error1   integral2       error2  integral error    logLik
##' ## 1 0.09976617      0 0.007462217 5.292738e-08 0.1072284    NA -2.232794
##' 
##' .logLik.lmmbreak(Y = 0.5, t = 2.2, beta = 1, psi = 3, tau_uu = 2, tau_uv = 0.3, tau_vv = 0.25, sigma2 = 1, lower = -5, upper = 5, integration = "bivariate")
##' ##   integral1 error1 integral2 error2  integral        error    logLik
##' ## 1        NA     NA        NA     NA 0.1072284 1.061953e-06 -2.232794


## * .logLik.lmmbreak (code)
##' @export
.logLik.lmmbreak <- function(Y, t,
                             beta, psi, tau_uu, tau_uv, tau_vv, sigma2,
                             lower = -Inf, upper = Inf, indiv = TRUE, integration = "univariate-fast", transformation = FALSE){

    ## ** normalize user input
    ## *** transformation
    if(transformation>0){
        psi <- transformation * stats::plogis(psi)
        tau_uu <- exp(tau_uu)
        tau_vv <- exp(tau_vv)
        tau_uv <- sqrt(tau_uu*tau_vv)*tanh(tau_uv)
        sigma2 <- exp(sigma2)
    }

    ## *** integration
    integration <- match.arg(integration, c("univariate","univariate-fast","bivariate"))
    if(is.matrix(tau_uu)){
        Mtau <- tau_uu
        tau_vv <- Mtau[2,2]
        tau_uv <- Mtau[1,2]
        tau_uu <- Mtau[1,1]
    }else{
        Mtau <- matrix(c(tau_uu,tau_uv,tau_uv,tau_vv), nrow = 2, ncol = 2)
    }
    if((tau_uu*tau_vv - tau_uv^2)<=0){
        if(indiv==FALSE){
            warning("Variance-covariance matrix of the random effects does not seem positive definite. \n")
            return(Inf)
        }else{
            stop("Variance-covariance matrix of the random effects does not seem positive definite. \n")
        }
    }
    w_uu <- tau_vv/(tau_uu*tau_vv - tau_uv^2)
    w_uv <- -tau_uv/(tau_uu*tau_vv - tau_uv^2)
    w_vv <- tau_uu/(tau_uu*tau_vv - tau_uv^2)
    
    ## ** prepare
    n.obs <- length(Y)

    ## *** output
    if(indiv == FALSE){
        out <- 0
    }else{
        out <- data.frame(matrix(NA, nrow = n.obs, ncol = 7, dimnames = list(NULL,c("integral1","error1","integral2","error2","integral","error","logLik"))))  
    }

    ## *** precompute terms + limit of integration
    if(integration == "bivariate"){
        if(is.null(lower)){
            lower <- -6*sqrt(diag(Mtau))
        }else if(length(lower)==1){
            lower <- rep(lower, 2)
        }
        if(is.null(upper)){
            upper <- 6*sqrt(diag(Mtau))
        }else if(length(upper)==1){
            upper <- rep(upper, 2)
        }
    }else{
        normalizing.log <- -log(2*pi)-0.5*log(sigma2*(tau_uu*tau_vv-tau_uv^2))
        normalizing <- 1/(2*pi*sqrt(sigma2*(tau_uu*tau_vv-tau_uv^2)))

        if(integration == "univariate"){
            ## First integral
            term1.factor <- 1/sqrt(w_vv)
            term1A.www2 <- (w_uu - w_uv^2/w_vv)/2
            term1B.mwpsiw <- -w_vv*psi/sqrt(w_vv)

            if(is.null(lower)){
                lower <- -Inf
            }
            if(is.null(upper)){
                upper <- Inf
            }
        }else if(integration == "univariate-fast"){
            ## First integral
            term1.C <- -(Y-beta*t)^2/(2*sigma2) + 0.5 * w_vv * (Y*t - beta * t^2)^2 / (w_vv * t^2 * sigma2 + sigma2^2 * w_uu*w_vv - sigma2^2*w_uv^2)
            term1.D <- (w_vv * t^2 + sigma2 * w_uu * w_vv - sigma2 * w_uv^2) / (2 * sigma2 * w_vv)
            term1.E <- w_vv * (Y*t - beta * t^2) / (w_vv * t^2 + sigma2 * w_uu*w_vv - sigma2*w_uv^2)
            term1.F <- w_vv*psi/sqrt(w_vv) - w_vv*t/sqrt(w_vv)
            term1.G <- -w_uv/sqrt(w_vv)

            term1 <- sqrt(pi/(w_vv*term1.D))* exp(term1.C) * stats::pnorm((term1.F+term1.G*term1.E)/sqrt(1 + 0.5*term1.G^2/term1.D))
            iInt1 <- list(value = NA, abs.error = 0)

            ## Second integral
            term2A.cst <- w_vv + beta^2/sigma2
            term2A.u <- 2*beta/sigma2
            term2A.u2 <- 1/sigma2

            term2B.u2 <- psi/sigma2

            term2Exp.u2 <- psi^2/(2*sigma2) + w_uu/2
        }
    }

    ## ** loop
    for(iId in 1:n.obs){ ## iId <- 1
        iY <- Y[iId]
        iT <- t[iId]

        if(integration == "bivariate"){
            iInt <- cubature::cubintegrate(f = function(x){ ## x <- c(1,1)
                term1 <- stats::dnorm(iY,
                                      mean = (beta+x[1])*iT*(iT<=(psi+x[2])) + (beta+x[1])*(psi+x[2])*(iT>(psi+x[2])),
                                      sd = sqrt(sigma2))
                term2 <- mvtnorm::dmvnorm(x, mean = c(0,0), sigma = Mtau)
                return(term1*term2)
            }, lower = lower, upper = upper)

            if(indiv == FALSE){
                out <- out + log(iInt$integral)
            }else{
                out[iId,c("integral","error","logLik")] <- c(iInt$integral,iInt$error,log(iInt$integral))
            }
            
        }else{
            if(integration == "univariate"){
                
                ## *** first term
                iInt1 <- stats::integrate(f = function(u){ ## u <- 1
                    term1.log <- (iY - (beta+u)*iT)^2/(2*sigma2) + u^2*(w_uu - w_uv^2/w_vv)/2
                    term2 <- (w_vv*(iT-psi)+u*w_uv)/sqrt(w_vv)
                    return( exp(-term1.log) * (1 - stats::pnorm(term2)) / sqrt(w_vv) )
                }, lower = lower, upper = upper)
                
                ## *** second term
                iInt2 <- stats::integrate(f = function(u){ ## u <- 1
                    A <- w_vv + (beta+u)^2/sigma2
                    B <- u*w_uv - (beta+u)*(iY-psi*(beta+u))/sigma2
                    term1.log <- (iY - psi*(beta+u))^2/(2*sigma2) + (u^2*w_uu - B^2/A)/2
                    term2 <- (A*(iT-psi)+B)/sqrt(A)
                    return(exp(-term1.log) * stats::pnorm(term2)/sqrt(A) )
                }, lower = lower, upper = upper)
                
            }else if(integration == "univariate-fast"){
                
                ## *** first term
                iInt1$value <- term1[iId]
                
                ## *** second term
                iTerm2B.cst <- beta^2*psi/sigma2 - beta*iY/sigma2
                iTerm2B.u <- w_uv - iY/sigma2 + 2*psi*beta/sigma2
                
                iTerm2Exp.cst <- (iY^2 - 2*iY*psi*beta + psi^2*beta^2)/(2*sigma2)
                iTerm2Exp.u <- psi*(psi*beta - iY)/sigma2                
 
                ## *** limit of integration
                if(is.null(lower)){
                    ## = -iTerm2Exp.cst - u*iTerm2Exp.u - u^2*term2Exp.u2 + (iTerm2B.cst + iTerm2B.u*u + term2B.u2*u^2)^2/(2*term2A.cst + 2*term2A.u*u + 2*term2A.u2*u^2)
                    ## ~ -iTerm2Exp.cst - u*iTerm2Exp.u - u^2*term2Exp.u2 + (term2B.u2*u^2)^2/(2*term2A.u2*u^2)
                    ## So we would like to solve
                    ## - 10 = -iTerm2Exp.cst - u*iTerm2Exp.u - u^2*(term2Exp.u2 - term2B.u2^2/(2*term2A.u2)) 
                    ## 0 = (iTerm2Exp.cst-10) + u*iTerm2Exp.u + u^2*(term2Exp.u2 - term2B.u2^2/(2*term2A.u2)) 
                    ## solution: -b/(2c) +/- sqrt(b^2-4ac)/(2c) 
                    ## smallest solution: -0.5*|b/c| - sqrt(b^2/4-ac)/|c|
                    iLower <- -0.5*abs(iTerm2Exp.u/(term2Exp.u2 - term2B.u2^2/(2*term2A.u2))) - sqrt(iTerm2Exp.u^2/4 - (iTerm2Exp.cst-10)*(term2Exp.u2 - term2B.u2^2/(2*term2A.u2)))/abs(term2Exp.u2 - term2B.u2^2/(2*term2A.u2))
                    ## -iTerm2Exp.cst - iLower*iTerm2Exp.u - iLower^2*term2Exp.u2 + (term2B.u2*iLower^2)^2/(2*term2A.u2*iLower^2)
                }else{
                    iLower <- lower
                }
                if(is.null(upper)){
                    iUpper <- -iLower
                }else{
                    iUpper <- upper
                }
             
                ## *** integration
                ## cat("id = ",iId," | lower = ", iLower,"; upper = ",iUpper,"\n")
                iInt2 <- try(stats::integrate(f = function(u){ ## u <- -5
                    A <- term2A.cst + term2A.u*u + term2A.u2*u^2
                    sqrtA <- sqrt(A)
                    B <- iTerm2B.cst + iTerm2B.u*u + term2B.u2*u^2
                    I <- exp(-iTerm2Exp.cst - u*iTerm2Exp.u - u^2*term2Exp.u2 + B^2/(2*A)) * stats::pnorm(sqrtA*(iT-psi)+B/sqrtA) / sqrtA
                    ## print(round(rbind(u,I),2))
                    return( I )
                }, lower = iLower, upper = iUpper, stop.on.error = FALSE), silent = TRUE)

                if(inherits(iInt2, "try-error")){
                    iInt2 <- list(value = -Inf, error = Inf)
                }
            }

            if(indiv==FALSE){
                ## print(c(int1 = iInt1$value, int2 = iInt2$value, norm = normalizing.log))
                out <- out + log(iInt1$value+iInt2$value)+normalizing.log
            }else{
                out[iId,c("integral1","error1","integral2","error2","integral","error","logLik")] <- c(iInt1$value*normalizing,
                                                                                                       iInt1$abs.error*normalizing,
                                                                                                       iInt2$value*normalizing,
                                                                                                       iInt2$abs.error*normalizing,
                                                                                                       (iInt1$value+iInt2$value)*normalizing,
                                                                                                       NA,
                                                                                                       log(iInt1$value+iInt2$value)+normalizing.log)
            }
        }
    }

    ## ** export
    return(out)
}



##----------------------------------------------------------------------
### logLik.R ends here
