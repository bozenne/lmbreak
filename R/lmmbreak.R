### lmmbreak.r --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: jul 14 2026 (10:40) 
## Version: 
## Last-Updated: Aug  7 2026 (12:47) 
##           By: Brice Ozenne
##     Update #: 382
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:


## * lmmbreak (documentation)
##' @title Fit a Breakpoint Mixed Model
##' @description Fit a linear mixed model with breakpoints.
##' Only supports a single breakpoint with no intercept, a slope followed by a plateau.
##' @name lmmbreak
##'
##' @param formula a formula where the breakpoint variable appears on the right hand side
##' with an argument pattern specifying the number of breakpoints and possible constrains. See the section details.
##' @param data [data.frame] dataset
##' @param transformation [logical] should the model parameter be transformed to an un-constrained scale for the optimisation?
##' @param cluster [character] variable in the dataset indicating the cluster level.
##' @param start [numeric vector] starting values when estimating the breakpoints.
##' @param se [logical] should standard errors for the fixed effects be output. Obtained via the \code{hessian} argument in \code{stats::optim}.
##' @param control [list] settings for the optimizer: \itemize{
##' \item lower, upper: limit for the domain when performing numerical integration. Passed to \code{stats::integrate}.
##' \item tol: relative convergence tolerance. When reached the optimizer decides that further improvement in the objective function is too small to be worth continuing.
##' Passed to the element \code{reltol} of the \code{control} argument in \code{stats::optim}.
##' }
##' 
##' 
##' @details
##' \strong{formula}: \code{Y~0+bp(X, pattern = "10")} indicates a one breakpoint model with a plateau constrains (one slope).

## * lmmbreak (examples)
##' @examples
##' library(mvtnorm)
##' 
##' #### data generating parameters #### 
##' n.subject <- 50
##' sigma2T <- 0.005
##' betaT <- 1
##' psiT <- 2
##' MtauT <- tcrossprod(c(0.2,0.1)) * matrix(c(1,0.5,0.5,1),2,2)
##' seqTime <- seq(0,4,length.out=25)
##'
##' #### simulated datasaet ####
##'
##' ## simulate
##' set.seed(10)
##' RE <- rmvnorm(n.subject, mean = c(psiT,betaT), sigma = MtauT)
##'
##' ## reshape
##' ls.sim <- lapply(1:n.subject, function(iS){ ## iS <- 1
##'   iSim <- simBreak(c(1, length(seqTime)),
##'   breakpoint = c(min(seqTime),RE[iS,1],max(seqTime)),
##'                 slope = c(RE[iS,2],0), sigma = sqrt(sigma2T),
##'                 rdist.X = seqTime)
##' iSim$id <- iS
##' iSim
##' })
##' df.sim <- do.call(rbind,ls.sim)
##'
##' #### lmm with breakpoint ####
##' \dontrun{
##' system.time(
##' e.lmm <- lmmbreak(Y~0+bp(X), cluster = "id", data = df.sim)
##' )
##' e.lmm$par.original
##' plot(x = RE[,1], y = e.lmm$par.original["psi"] + e.lmm$breakpoint)
##' plot(x = e.lmm$moments$time, y = e.lmm$moments$mu) ## not quite right!!!
##'
##' system.time(
##' e.lmm2 <- lmmbreak(Y~0+bp(X), cluster = "id", data = df.sim, control = list(lower = -1, upper = 1))
##' )
##' e.lmm2$par.original
##' }


## * lmmbreak (code)
##' @export
lmmbreak <- function(formula, data, cluster,
                     start = NULL, transformation = TRUE, se = FALSE,
                     control = NULL){

    ## ** normalize user input
    options <- lmbreak.options()        

    ## *** data
    data <- as.data.frame(data)
    reserved.names <- c("breakpoint","estimate","se","df","lower","upper","sigma")
    if(any(names(data) %in% reserved.names)){
        txt <- names(data[names(data) %in% reserved.names])
        stop("Argument \'data\' contains reserved names: \"",paste0(txt, collapse = "\" \""),"\"\n")
    }
    
    ## *** cluster
    if(!is.character(cluster) || length(cluster)!=1){
        stop("Argument \'cluster\' should be character string of length 1. \n")
    }
    if(cluster %in% names(data) == FALSE){
        stop("Variable defined by argument \'cluster\' not found in argument \'data\'. \n")
    }
    if(cluster %in% all.vars(formula)){
        stop("Argument \'cluster\' cannot take value \"",cluster,"\" as it is a variable used in the mean model. \n")
    }
    if(cluster %in% c("breakpoint","estimate","se","df","lower","upper")){
        stop("Argument \'cluster\' cannot take value \"",cluster,"\" as it is a reserved name. \n")
    }

    ## *** formula
    if(!inherits(formula,"formula")){
        stop("Argument \'formula\' should be or inherit from formula. \n")
    }
    var.response <- all.vars(stats::update(formula,".~0"))
    if(length(var.response)!=1){
        stop("The argument \'formula\' should have exactly a single variable on the left hand side. \n")
    }
    terms.formula <- stats::terms(formula, specials = "bp")

    if(any(all.vars(formula) %in% names(data) == FALSE)){
        stop("Argument \'data\' should contain all variables mentionned in argument \'formula\'. \n",
             "Missing variables: \"",paste0(all.vars(formula)[all.vars(formula) %in% names(data) == FALSE], collapse = "\" \""),"\".\n")
    }

    ## *** find breakpoint variable
    formula.bp <- attr(terms.formula,"specials")$bp
    if(is.null(formula.bp)){
        stop("The argument \'formula\' should contain a single variable on the right hand side indicating the breakpoints. \n",
             "Something like: Y ~ bp(X).")
    }else if(length(formula.bp)!=1){
        stop("The argument \'formula\' currently only supports a single breakpoint variable. \n")
    }
    
    var.bp <- all.vars(attr(terms.formula,"variables")[[formula.bp+1]])
    if(all(all.vars(stats::delete.response(terms.formula)) %in% var.bp)){ ## no covariate
        if(attr(terms.formula,"intercept")==1){
            stop("The argument \'formula\' does not currently support intercept. \n",
                 "Consider using ~0+ to remove the intercept. \n")
        }else{
            terms.nobp <- stats::terms(stats::update(terms.formula, .~0))
        }
    }else{ ## covariates
        stop("The argument \'formula\' does not currently support covariates. \n")
    }

    ## *** find range
    range.bp <- do.call(rbind,tapply(data[[var.bp]],data[[cluster]],range, simplify = FALSE))
    max.bp <- max(range.bp[,2])
    ## range.response <- colMeans(do.call(rbind,tapply(data[[var.response]],data[[cluster]],range, simplify = FALSE)))

    ## *** control
    valid.control.names <- c("tol","lower","upper")
    if(!is.null(control)){

        if(!is.list(control)){
            stop("Argument \'control\' should be a list. \n")
        }
        if(is.null(names(control))){
            stop("Argument \'control\' should be a list with names. \n")
        }
        if(any(names(control) %in% valid.control.names == FALSE)){
            stop("Incorrect names in argument \'control\': \"",paste(setdiff(names(control),valid.control.names),collapse="\", \""),"\". \n",
                 "Valid names: \"",paste(valid.control.names,collapse="\", \""),"\".\n")
        }        
    }
    ## set default when not user-specified
    control[setdiff(valid.control.names,names(control))] <- list(tol = 1e-3, lower = -Inf, upper = Inf)[setdiff(valid.control.names,names(control))]

    ## ** prepare
    ## *** data
    index.NA <- which(is.na(data[[var.response]]) | is.na(data[[var.bp]]))
    if(length(index.NA)>0){
        stop("Dataset contains missing values. \n")
    }
    
    ## *** find pattern
    pattern <- "10"

    ## *** start
    if(!is.null(start)){
        if(is.null(names(start))){
            stop("Argument \'start\' should have names \n")
        }
        if(!is.vector(start) || !is.numeric(start)){
            stop("Argument \'start\' should be a numeric vector \n")
        }
        valid.start <- c("beta","psi","tau_uu","tau_vv","tau_uv","sigma2")
        if(any(names(start) %in% valid.start == FALSE)){
            stop("Incorrect name(s) for argument \'start\': \"",paste(setdiff(names(start),valid.start), collapse = "\", \""),"\". \n",
                 "Valid names: \"",paste(setdiff(valid.start,names(start)), collapse = "\", \""),"\". \n")
        }
    }

    if(is.null(start) || length(start)<6){

        start.mlmbreak <- mlmbreak(formula, data = data, pattern = "10", trace = 0, cluster = cluster)
        iTable <- model.tables(start.mlmbreak)
        iSlope <- iTable[which(iTable$slope!=0),]
        iPlateau <- iTable[which(iTable$slope==0),]

        start.auto <- c(beta = mean(iSlope$slope),
                        psi = mean(iPlateau[[var.bp]]),
                        tau_uu = stats::var(iSlope$slope),
                        tau_vv = stats::var(iPlateau[[var.bp]]),
                        tau_uv = 0,
                        sigma2 = mean(sapply(start.mlmbreak$model, stats::sigma)^2))

        start <- c(start, start.auto[setdiff(names(start.auto),names(start))])
        
    }

    if(transformation){
        start.trans <- c(beta = unname(start["beta"]),
                         psi = unname(stats::qlogis(start["psi"] / max.bp)),
                         tau_uu = unname(log(start["tau_uu"])),
                         tau_uv = unname(atanh(start["tau_uv"]/sqrt(start["tau_uu"]*start["tau_vv"]))),
                         tau_vv = unname(log(start["tau_vv"])),
                         sigma2 = unname(log(start["sigma2"])))
    }else{
        start.trans <- start        
    }
    
    ## .logLik.lmmbreak(Y = data[[var.response]], t = data[[var.bp]],
    ##                  beta = start.trans["beta"], psi = start.trans["psi"],
    ##                  tau_uu = start.trans["tau_uu"],
    ##                  tau_uv = start.trans["tau_uv"],
    ##                  tau_vv = start.trans["tau_vv"],
    ##                  sigma2 = start.trans["sigma2"],
    ##                  indiv = FALSE, transformation = max.bp)

    ## ** estimate model parameters
    res.optim <- stats::optim(
                            par = start.trans,
                            fn = function(theta){
                                iOut <- try(.logLik.lmmbreak(Y = data[[var.response]], t = data[[var.bp]],
                                                             beta = theta["beta"], psi = theta["psi"],
                                                             tau_uu = theta["tau_uu"],
                                                             tau_uv = theta["tau_uv"],
                                                             tau_vv = theta["tau_vv"],
                                                             sigma2 = theta["sigma2"],
                                                             indiv = FALSE, lower = control$lower, upper = control$upper, transformation = transformation*max.bp), silent = TRUE)
                                if(inherits(iOut,"try-error")){
                                    cat("ERROR: ",paste(theta[c("beta","psi","tau_uu","tau_uv","tau_vv","sigma2")], collapse=", "))
                                    return(Inf) ## optim is minimizing
                                }else{
                                    return(-iOut) ## optim is minimizing
                                }
                                
                            }, hessian = se, control = list(reltol = control$tol)
                        )

    if(transformation){
        res.optim$par.original <- c(beta = unname(res.optim$par["beta"]),
                                    psi = unname(max.bp * stats::plogis(res.optim$par["psi"])),
                                    tau_uu = unname(exp(res.optim$par["tau_uu"])),
                                    tau_vv = unname(exp(res.optim$par["tau_vv"])),
                                    tau_uv = unname(sqrt(exp(res.optim$par["tau_uu"])*exp(res.optim$par["tau_vv"]))*tanh(res.optim$par["tau_uv"])),
                                    sigma2 = unname(exp(res.optim$par["sigma2"])))
    }else{
        res.optim$par.original <- res.optim$par
    }

    ## ** estimate random breakpoints
    Utime <- sort(unique(data[[var.bp]]))
    res.optim$moments <- .moments.lmmbreak(time = Utime,
                                           beta = res.optim$par.original["beta"],
                                           psi = res.optim$par.original["psi"],
                                           tau_uu = res.optim$par.original["tau_uu"],
                                           tau_vv = res.optim$par.original["tau_vv"],
                                           tau_uv = res.optim$par.original["tau_uv"],
                                           sigma2 = res.optim$par.original["sigma2"])
    res.optim$moments$time <- Utime

    if(all(table(data[[cluster]])==length(Utime))){
        dataW <- stats::reshape(data[c(cluster,var.response,var.bp)], direction = "wide",
                                idvar = cluster, v.names = var.response, timevar = var.bp)
        residualsW <- sweep(as.matrix(dataW[,-1]), FUN = "-", STATS = res.optim$moments$mu, MARGIN = 2)
        ## browser()
        
        res.optim$breakpoint <- as.vector(res.optim$moments$Omega.vY %*% solve(res.optim$moments$Omega.YY) %*% t(residualsW))

        ## plot(Utime,res.optim$moments$mu)
        ## as.vector(res.optim$moments$Omega.vY %*% solve(res.optim$moments$Omega.YY) %*% (pmin(Utime,2)-res.optim$moments$mu)
    }else{
        Ucluster <- unique(data[[cluster]])
        n.cluster <- length(Ucluster)
        res.optim$breakpoint <- rep(NA, n.cluster)
        for(iId in 1:n.cluster){ ## iId <- 1
            iY <- data[data[[cluster]]==Ucluster[iId],var.response]
            iX <- data[data[[cluster]]==Ucluster[iId],var.bp]
            iIndex.X <- match(iX,Utime)

            res.optim$breakpoint[iId] <- sum(res.optim$moments$Omega.vY[iIndex.X] * (solve(res.optim$moments$Omega.YY[iIndex.X,iIndex.X]) %*% (iY - res.optim$moments$mu[iIndex.X])))
        }
    }
    
    
    

    ## ** export
    return(res.optim)
}


## * moments
##' @description Evaluate the marginal mean and variance of the modeled outcome as well as its covariance with the random breakpoint.
##' @noRd
##' @keywords internal
##' @examples
##'
##' library(mvtnorm)
##'
##' #### data generating mechanism ####
##' beta <- sqrt(2)
##' psi <- 1.5
##' sigma2 <- 1
##' Mtau <- matrix(c(1,0.5,0.5,2),2,2)
##' time <- seq(0,4,by=1)
##' time.std <- (time-psi)/sqrt(tau)
##'
##' #### theoretical moments ####
##' momentsTH <- .moments.lmmbreak(time = time, beta = beta, psi = psi, tau_uu = Mtau, sigma2 = sigma2)
##' 
##' #### simulate data ####
##' ranef.uv <- rmvnorm(1e6, mean = rep(0,2), sigma = Mtau)
##' ranef.u <- ranef.uv[,1]
##' ranef.v <- ranef.uv[,2]
##' MY <- do.call(cbind,lapply(time, function(t){beta*t - beta * pmax(0,t - psi - ranef.v) - ranef.u * pmax(0,t - psi - ranef.v) + rnorm(NROW(uv), sd = sqrt(sigma2))}))
##' 
##' #### evaluate mean ####
##' GS.meanY <- colMeans(MY)
##' rbind(momentsTH$mu, GS.meanY) ## same
##'
##' #### evaluate variance Y ####
##' GS.varY <- var(MY)
##' rbind(diag(momentsTH$Omega.YY), diag(GS.varY)) ## same
##' 
##' GS.varY - momentsTH$Omega.YY
##' 
##' #### evaluate covariance (v,Y) ####
##' GS.covVY <- apply(MY, MARGIN = 2, function(iY){cov(iY,ranef.v)})
##' rbind(momentsTH$Omega.vY, GS.covVY) ## same
##' 
.moments.lmmbreak <- function(time, beta, psi, tau_uu, tau_vv, tau_uv, sigma2){

    ## ** normalize input
    if(is.matrix(tau_uu)){
        tau_vv <- tau_uu[2,2]
        tau_uv <- tau_uu[1,2]
        tau_uu <- tau_uu[1,1]
    }
    time.std <- (time-psi)/sqrt(tau_vv)
    Phi <- stats::pnorm(time.std)
    phi <- stats::dnorm(time.std)
    
    ## ** mean
    mu <- beta*time - (beta*(time - psi) - tau_uv)*Phi - beta * sqrt(tau_vv)*phi

    ## ** covariance
    ## *** (Y,Y)
    Mtime1 <- matrix(time, byrow = TRUE, nrow = length(time), ncol = length(time))
    Mtime2 <- matrix(time, byrow = FALSE, nrow = length(time), ncol = length(time))
    MtimeMin <- matrix(pmin(as.numeric(Mtime1),as.numeric(Mtime2)), nrow = length(time), ncol = length(time))
    MtimeMax <- matrix(pmax(as.numeric(Mtime1),as.numeric(Mtime2)), nrow = length(time), ncol = length(time))

    MPhi1 <- matrix(Phi, byrow = TRUE, nrow = length(time), ncol = length(time))
    MPhi2 <- matrix(Phi, byrow = FALSE, nrow = length(time), ncol = length(time))
    MPhiMin <- matrix(stats::pnorm((MtimeMin-psi)/sqrt(tau_vv)), byrow = FALSE, nrow = length(time), ncol = length(time))
    
    Mphi1 <- matrix(phi, byrow = TRUE, nrow = length(time), ncol = length(time))
    Mphi2 <- matrix(phi, byrow = FALSE, nrow = length(time), ncol = length(time))
    MphiMin <- matrix(stats::dnorm((MtimeMin-psi)/sqrt(tau_vv)), byrow = FALSE, nrow = length(time), ncol = length(time))
    
    omega_YY.mean1 <- (beta*(Mtime1 - psi) - tau_uv)*MPhi1 + beta * sqrt(tau_vv)*Mphi1
    omega_YY.mean2 <- (beta*(Mtime2 - psi) - tau_uv)*MPhi2 + beta * sqrt(tau_vv)*Mphi2

    omega_YY.cov1 <-  ((Mtime1-psi)*(Mtime2-psi)+tau_vv)*MPhiMin+(MtimeMax-psi)*sqrt(tau_vv)*MphiMin
    omega_YY.cov2 <-  -(Mtime1 - psi + Mtime2 - psi) * tau_vv * MPhiMin - 2 * tau_vv^(3/2) * MphiMin
    omega_YY.cov3 <- (tau_vv * (Mtime1 - psi)*(Mtime2 - psi) + 3 * tau_vv^2)*MPhiMin + tau_vv^2*(2*(MtimeMax - psi)/sqrt(tau_vv) - (MtimeMin - psi)/sqrt(tau_vv))*MphiMin
    omega_YY.cov <- (beta^2 + tau_uu  - tau_uv^2/tau_vv) * omega_YY.cov1 + (2*beta*tau_uv/tau_vv) * omega_YY.cov2 + (tau_uv^2/tau_vv^2)*omega_YY.cov3
## browser()
##     omega_YY.covA1 <- (beta^2 + tau_uu  - tau_uv^2/tau_vv)*((Mtime1-psi)*(Mtime2-psi)+tau_vv)
##     omega_YY.covA2 <- (2*beta*tau_uv/tau_vv) * (-(Mtime1 - psi + Mtime2 - psi) * tau_vv)
##     omega_YY.covA3 <- (tau_uv^2/tau_vv^2)*(tau_vv * (Mtime1 - psi)*(Mtime2 - psi) + 3 * tau_vv^2)
##     omega_YY.covA <- omega_YY.covA1 + omega_YY.covA2 + omega_YY.covA3

##     omega_YY.covB1 <- (beta^2 + tau_uu  - tau_uv^2/tau_vv)*(MtimeMax-psi)*sqrt(tau_vv)
##     omega_YY.covB2 <- (2*beta*tau_uv/tau_vv) * (- 2 * tau_vv^(3/2))
##     omega_YY.covB3 <- (tau_uv^2/tau_vv^2)*tau_vv^2*(2*(MtimeMax - psi)/sqrt(tau_vv) - (MtimeMin - psi)/sqrt(tau_vv))
##     omega_YY.covB <- omega_YY.covB1 + omega_YY.covB2 + omega_YY.covB3

##     omega_YY.covA <- (beta^2 + tau_uu  - tau_uv^2/tau_vv)*((Mtime1-psi)*(Mtime2-psi)+tau_vv) + (2*beta*tau_uv/tau_vv) * (-(Mtime1 - psi + Mtime2 - psi) * tau_vv) + (tau_uv^2/tau_vv^2)*(tau_vv * (Mtime1 - psi)*(Mtime2 - psi) + 3 * tau_vv^2)
##     omega_YY.covB <- sqrt(tau_vv)*(beta^2 + tau_uu)*(MtimeMax-psi) + -sqrt(tau_vv)*(4*beta*tau_uv) + tau_uv^2*((MtimeMax - psi)/sqrt(tau_vv) - (MtimeMin - psi)/sqrt(tau_vv))

##     range((MPhiMin * omega_YY.covA + MphiMin * omega_YY.covB) - omega_YY.cov)

    omega_YY <- omega_YY.cov - omega_YY.mean1*omega_YY.mean2 + sigma2*diag(1,length(time))
    
    ## *** (v,Y)
    omega_vY <- -((time-psi)*tau_uv-beta*tau_vv)*Phi - 2*tau_uv*sqrt(tau_vv)*phi

    ## ** export
    return(list(mu = mu,
                Omega.YY = omega_YY,
                Omega.vY = omega_vY))
}


##----------------------------------------------------------------------
### lmmbreak.R ends here
