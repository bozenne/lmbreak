### autoplot.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: Apr  5 2024 (15:33) 
## Version: 
## Last-Updated: sep 10 2026 (17:23) 
##           By: Brice Ozenne
##     Update #: 292
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * autoplot.lmbreak (documentation)
#' @title Graphical Display of the Breakpoint Model
#' @description Display the fitted response value as a function of the breakpoint values
#' @name plot.lmbreak
#'
#' @param object,x [lmbreak] output of \code{\link{lmbreak}}.
#' @param y [lmbreak] another model whose fit is to be compared with the first one.
#' @param breaks [integer or numeric vector] number or vector of points to be used to display the fit.
#' @param extrapolate [logical] should values before the first or beyond the last observation be displayed?
#' @param continuity [logical] should coefficients be extracted from a breakpoint model ensuring continuity (i.e. no Vs terms)?
#' Often not relevant as Vs term should be 0 when proper convergence has been reached.
#' @param breakpoint [logical] should the breakpoints be displayed?
#' @param xlim [numeric vector of length 2] range of displayed values for the x-axis (breakpoint variable).
#' @param ylim [numeric vector of length 2] range of displayed values for the y-axis (response variable).
#' @param color [character vector of length 2 or 3] colors used to display the observations and the model fit.
#' @param size [numeric vector of length 2] size of the points representing the observations and size of the points representing the breakpoints.
#' @param linewidth [numeric] width of the line representing the model fit
#' @param alpha [numeric] transparency of the points representing the observations. Can be set to 0 to hide the observations and only display the fitted broken lines.
#' @param scales [character] argument passed to \code{ggplot2::facet_wrap} when displaying covariate specific model fit.
#' @param title [character] character string to be displayed at the top of the graphical window.
#' @param ... not used. For compatibility with the generic function.
#' 
#' @return A list containing a ggplot2 object (element \code{plot}) and the dataset with the fitted values (element \code{data})
#' 
#' @keywords hplot
#' @export 
autoplot.lmbreak <- function(object, y = NULL, breaks = 25, extrapolate = FALSE, continuity = NULL, breakpoint = TRUE, xlim = NULL, ylim = NULL, 
                             color = grDevices::palette.colors(3), size = c(1.5,2.5), linewidth = 1, alpha = 1, scales = "fixed", title = NULL, ...){

    ## ** extract from model
    breakpoint.value <- stats::coef(object, type = "breakpoint")
    breakpoint.var <- object$args$breakpoint.var
    data <- object$data
    response.var <- object$args$response.var
    Z.var <- object$args$covariate
    cv <- object$opt$cv
    opt.continuity <- object$opt$continuity
    pattern <- object$opt$pattern

    ## ** check user input
    ## *** dots
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** names
    if(any(c(object$args$response.var,object$args$breakpoint.var) %in% "model")){
        stop("The response and breakpoint variable should not be called \"model\". \n",
             "This name is used internally for buidling the graphical display. \n")
    }
    if(any(names(data) %in% "model")){
        stop("The column of argument \'data\' (used when calling lmbreak or mlmbreak) should not be called \"model\". \n",
             "This name is used internally for buidling the graphical display. \n")
    }

    ## *** y
    if(!is.null(y)){
        if(!inherits(y,"lmbreak")){
            stop("Incorrect argument \'y\': should inherit of lmbreak. \n")
        }
        attr(breakpoint.value,"y") <- stats::coef(y,"breakpoint")
        allBreakpoint <- unique(sort(c(breakpoint.value,attr(breakpoint.value,"y"))))
    }else{
        allBreakpoint <- breakpoint.value
    }

    ## *** breaks
    if(!is.numeric(breaks)){
        stop("Incorrect argument \'break\': should be numeric. \n")
    }
    
    ## *** xlim
    if(is.null(xlim)){
        xlim <- range(data[[breakpoint.var]], na.rm = TRUE)        
    }else{
        if(!is.numeric(xlim) || length(xlim)!=2){
            stop("Argument \'xlim\' should be a numeric vector of length 2. \n")
        }
        if(xlim[1]>=xlim[2]){
            stop("The first element of argument \'xlim\' should be strictly smaller than the second. \n")
        }
    }    
    if(extrapolate==FALSE){
        xlim.NNA <- range(data[!is.na(data[[response.var]]),breakpoint.var],na.rm=TRUE)
    }

    ## *** ylim
    if(is.null(ylim) && ("ylim" %in% names(match.call()) == FALSE)){
        ylim <- range(data[[response.var]], na.rm = TRUE)
    }

    ## ** design matrix
    if(all(!is.na(breakpoint.value))){

        if(length(breaks)==1){
            if(breakpoint){
                if(extrapolate){
                    ls.X <- mapply(xxx = c(xlim[1], allBreakpoint),
                                   yyy = c(allBreakpoint-1e-10, xlim[2]),
                                   FUN = function(xxx, yyy){seq(xxx,yyy, length.out = breaks)},
                                   SIMPLIFY = FALSE)
                }else{
                    ls.X <- mapply(xxx = c(xlim.NNA[1], allBreakpoint),
                                   yyy = c(allBreakpoint-1e-10, xlim.NNA[2]),
                                   FUN = function(xxx, yyy){seq(xxx,yyy, length.out = breaks)},
                                   SIMPLIFY = FALSE)
                }
            }else{
                if(extrapolate){
                    ls.X <- list(seq(xlim[1], xlim[2], length.out = breaks))
                }else{
                    ls.X <- list(seq(xlim.NNA[1], xlim.NNA[2], length.out = breaks))
                }
            }
            vec.X <- unlist(ls.X)
        }else{
            if(breakpoint){
                vec.X <- sort(union(breaks, allBreakpoint[allBreakpoint>=min(breaks) & allBreakpoint<=max(breaks)]))
            }else{
                vec.X <- sort(breaks)
            }
        }
        
        if(extrapolate==FALSE){
            vec.X <- vec.X[vec.X>=xlim.NNA[1] & vec.X<=xlim.NNA[2]]
        }
        
        if(length(Z.var)>0){
            newdata <- expand.grid(c(list(vec.X),unique(data[Z.var])))
            names(newdata)[1] <- breakpoint.var
        }else{
            newdata <- data.frame(vec.X)
            names(newdata) <- breakpoint.var
        }
    }

    ## ** fitted values
    if(all(!is.na(breakpoint.value))){
        newdataA <- stats::predict(object, newdata = newdata, keep.newdata = TRUE, continuity = continuity)
        newdataA$breakpoint <- newdataA[[breakpoint.var]] %in% breakpoint.value
        newdataA$model <- "fit"
        if(!is.null(y)){
            if(y$opt$optimizer[1]!=object$opt$optimizer[1]){
                newdataA$model <- paste0(newdataA$model," (",object$opt$optimizer[1],")")
            }else{
                newdataA$model <- paste0(newdataA$model," (1)")
            }
        }
        newdataB <- newdataA[newdataA$breakpoint,,drop=FALSE]    
    }else{
        newdataA <- NULL
    }

    if(!is.null(y) && all(!is.na(attr(breakpoint.value,"y")))){
        newdataA.bis <- stats::predict(y, newdata = newdata, keep.newdata = TRUE, continuity = continuity)
        newdataA.bis$breakpoint <- newdataA.bis[[breakpoint.var]] %in% attr(breakpoint.value,"y")
        if(y$opt$optimizer[1]!=object$opt$optimizer[1]){
            newdataA.bis$model <- paste0("fit (",y$opt$optimizer[1],")")
        }else{
            newdataA.bis$model <- paste0("fit (2)")
        }

        newdataB.bis <- newdataA.bis[newdataA.bis$breakpoint,,drop=FALSE]

        newdataA <- rbind(newdataA, newdataA.bis)
        newdataB <- rbind(newdataB, newdataB.bis)
    }
    
    
    ## ** graphical display
    out <- ggplot2::ggplot()
    out <- out + ggplot2::geom_point(data = cbind(data, model = "observation"), ggplot2::aes(x = .data[[breakpoint.var]], y = .data[[response.var]], color = .data$model), alpha = alpha, size = size[1])
    if(all(!is.na(breakpoint.value))){
        if(breakpoint && !is.na(size[2])){
            out <- out + ggplot2::geom_point(data = newdataB, ggplot2::aes(x = .data[[breakpoint.var]], y = .data$estimate, color = .data$model), size = size[2])
        }
        out <- out + ggplot2::geom_line(data = newdataA, ggplot2::aes(x = .data[[breakpoint.var]], y = .data$estimate, group = .data$model, color = .data$model), linewidth = linewidth)
    }
    out <- out + ggplot2::scale_colour_manual(values = stats::setNames(color[1:(2+!is.null(y))], c("observation",unique(newdataA$model))))
    if(length(Z.var)>0){
        out <- out + ggplot2::facet_wrap(stats::as.formula(paste0("~",paste0(Z.var,collapse="+"))), scales = scales)
    }
    if(!is.null(ylim)){
        out <- out + ggplot2::coord_cartesian(ylim = ylim)
    }else if(alpha<1e-10 && "ylim" %in% names(match.call()) == FALSE){
        out <- out + ggplot2::coord_cartesian(ylim = range(newdataA$estimate))
    }
    if(is.null(title)){
        out <- out + ggplot2::ggtitle(label = paste0("Pattern ",paste(pattern, collapse="")," (convergence: ",cv,", continuity: ",opt.continuity,")"))
    }else if(any(!is.na(title))){
        out <- out + ggplot2::ggtitle(label = title)
    }
    
    ## ** export
    return(list(plot = out,
                data = newdataA))
}


## * autoplot.lmmbreak (documentation)
#' @title Graphical Display of the Breakpoint Mixed Model
#' @description Display the fitted response value as a function of the breakpoint values
#' @name plot.lmmbreak
#'
#' @param object,x [lmbreak] output of \code{\link{lmmbreak}}.
#' @param breaks [integer or numeric vector] number or vector of points to be used to display the fit.
#' @param extrapolate [logical] should values before the first or beyond the last observation be displayed?
#' @param breakpoint [logical] should the breakpoints be displayed?
#' @param xlim [numeric vector of length 2] range of displayed values for the x-axis (breakpoint variable).
#' @param ylim [numeric vector of length 2] range of displayed values for the y-axis (response variable).
#' @param subset [vector] values of the cluster variable for which the trajectories should be displayed. By default show all trajectories.
#' @param color [character vector of length 2 or 3] colors used to display the observations and the model fit.
#' @param size [numeric vector of length 2] size of the points representing the observations and size of the points representing the breakpoints.
#' @param linewidth [numeric] width of the line representing the model fit
#' @param alpha [numeric] transparency of the points representing the observations. Can be set to 0 to hide the observations and only display the fitted broken lines.
#' @param by [character] Variable used to split the plot into subpanels. Argument passed to \code{ggplot2::facet_wrap}.
#' @param scales [character] argument passed to \code{ggplot2::facet_wrap} when displaying covariate specific model fit.
#' @param title [character] character string to be displayed at the top of the graphical window.
#' @param ... not used. For compatibility with the generic function.
#' 
#' @return A list containing a ggplot2 object (element \code{plot}) and the dataset with the fitted values (element \code{data})
#' 
#' @keywords hplot
#' @export 
autoplot.lmmbreak <- function(object, breaks = 25, extrapolate = FALSE, breakpoint = TRUE, xlim = NULL, ylim = NULL, subset = NULL,
                              color = grDevices::palette.colors(3), size = c(1.5,2.5), linewidth = 1, alpha = 1, by = NULL, scales = "fixed", title = NULL, ...){


    ## ** extract from model
    breakpoint.value <- stats::coef(object, type = "breakpoint")
    breakpoint.var <- object$args$breakpoint.var
    data <- object$data
    response.var <- object$args$response.var
    cluster.var <- object$args$cluster.var
    Ucluster <- object$args$cluster
    
    ## ** check user input
    ## *** dots
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** breaks
    if(!is.numeric(breaks)){
        stop("Incorrect argument \'break\': should be numeric. \n")
    }
    
    ## *** xlim
    if(is.null(xlim)){
        xlim <- range(data[[breakpoint.var]], na.rm = TRUE)        
    }else{
        if(!is.numeric(xlim) || length(xlim)!=2){
            stop("Argument \'xlim\' should be a numeric vector of length 2. \n")
        }
        if(xlim[1]>=xlim[2]){
            stop("The first element of argument \'xlim\' should be strictly smaller than the second. \n")
        }
    }    
    if(extrapolate==FALSE){
        xlim.NNA <- range(data[!is.na(data[[response.var]]),breakpoint.var],na.rm=TRUE)
    }

    ## *** ylim
    if(is.null(ylim) && ("ylim" %in% names(match.call()) == FALSE)){
        ylim <- range(data[[response.var]], na.rm = TRUE)
    }

    ## ** fitted values
    Mranef <- coef(object, type = "all")
    df.ranef <- cbind(rownames(Mranef), as.data.frame(Mranef),NA)
    names(df.ranef) <- c(cluster.var,breakpoint.var,"fit","slope",response.var)
    newdata <- stats::predict(object, keep.newdata = TRUE)

    ## normalize
    data[[cluster.var]] <- factor(data[[cluster.var]], Ucluster)
    newdata[[cluster.var]] <- factor(newdata[[cluster.var]], Ucluster)
    df.ranef[[cluster.var]] <- factor(df.ranef[[cluster.var]], Ucluster)
    
    if(!is.null(subset)){
        data <- data[data[[cluster.var]] %in% subset,,drop=FALSE]
        newdata <- newdata[newdata[[cluster.var]] %in% subset,,drop=FALSE]
        df.ranef <- df.ranef[df.ranef[[cluster.var]] %in% subset,,drop=FALSE]
    }
    newdata2 <- rbind(newdata[c(cluster.var,breakpoint.var,"fit",response.var)],
                      df.ranef[c(cluster.var,breakpoint.var,"fit",response.var)])

    ## ** graphical display
    out <- ggplot2::ggplot()

    if(identical(by, cluster.var)){
        out <- out + ggplot2::geom_point(data = cbind(data, model = "observation"), ggplot2::aes(x = .data[[breakpoint.var]], y = .data[[response.var]], color = "observaton"), alpha = alpha, size = size[1])
    }else{
        out <- out + ggplot2::geom_point(data = cbind(data, model = "observation"), ggplot2::aes(x = .data[[breakpoint.var]], y = .data[[response.var]], color = .data[[cluster.var]]), alpha = alpha, size = size[1])
    }
    if(breakpoint && !is.na(size[2])){
        if(identical(by, cluster.var)){
            out <- out + ggplot2::geom_point(data = df.ranef, ggplot2::aes(x = .data[[breakpoint.var]], y = .data[["fit"]], color = "fit"), size = size[2])
        }else{
            out <- out + ggplot2::geom_point(data = df.ranef, ggplot2::aes(x = .data[[breakpoint.var]], y = .data[["fit"]], color = .data[[cluster.var]]), size = size[2])
        }
    }
    if(identical(by, cluster.var)){
        out <- out + ggplot2::geom_line(data = newdata2,
                                        ggplot2::aes(x = .data[[breakpoint.var]], y = .data[["fit"]], group = .data[[cluster.var]], color = "fit"), linewidth = linewidth)
    }else{
        out <- out + ggplot2::geom_line(data = newdata2,
                                        ggplot2::aes(x = .data[[breakpoint.var]], y = .data[["fit"]], group = .data[[cluster.var]], color = .data[[cluster.var]]), linewidth = linewidth)
    }
    
    if(!is.null(by)){
        out <- out + ggplot2::facet_wrap(stats::as.formula(paste0("~",paste0(by,collapse="+"))), scales = scales)
        if(identical(by, cluster.var)){
            out <- out + ggplot2::labs(color = NULL)
        }
    }
    if(!is.null(ylim)){
        out <- out + ggplot2::coord_cartesian(ylim = ylim)
    }else if(alpha<1e-10 && "ylim" %in% names(match.call()) == FALSE){
        out <- out + ggplot2::coord_cartesian(ylim = range(newdata[["fit"]]))
    }
    if(any(!is.na(title))){
        out <- out + ggplot2::ggtitle(label = title)
    }
    
    ## ** export
    return(list(plot = out,
                data = newdata))

}

## * autoplot.mlmbreak (documentation)
#' @title Graphical Display for Multiple Breakpoint Model
#' @description Display the fitted response value for each breapoint model as a function of the breakpoint values
#' @name plot.mlmbreak
#'
#' @param object,x [mlmbreak] output of \code{\link{mlmbreak}}.
#' @param y [mlmbreak] another model whose fit is to be compared with the first one.
#' @param cluster [numeric or character] cluster relative to which the breakpoint model should be displayed.
#' @param breaks [integer or numeric vector] number or vector of points to be used to display the fit.
#' @param extrapolate [logical] should values before the first or beyond the last observation be displayed?
#' @param continuity [logical] should coefficients be extracted from a breakpoint model ensuring continuity (i.e. no Vs terms)?
#' Often not relevant as Vs term should be 0 when proper convergence has been reached.
#' @param breakpoint [logical] should the breakpoints be displayed?
#' @param xlim [numeric vector of length 2] range of displayed values for the x-axis (breakpoint variable).
#' @param ylim [numeric vector of length 2] range of displayed values for the y-axis (response variable).
#' @param color [character vector of length 2 or 3] colors used to display the observations and the model fit.
#' @param size [numeric vector of length 2] size of the points representing the observations and size of the points representing the breakpoints.
#' @param linewidth [numeric] width of the line representing the model fit
#' @param alpha [numeric] transparency of the points representing the observations. Can be set to 0 to hide the observations and only display the fitted broken lines.
#' @param scales [character] argument passed to \code{ggplot2::facet_wrap} when displaying covariate specific model fit.
#' Can be \code{"none"} to display all trajectories on the same plot.
#' @param labeller [character] function used to label each facet. Passed to \code{ggplot2::facet_wrap}.
#' @param subtitle [logical] should the subtitle include information about convergence of the model.
#' @param ... not used. For compatibility with the generic function.
#' 
#' @return A list containing a ggplot2 object (element \code{plot}) and the dataset with the fitted values (element \code{data})
#' 
#' @keywords hplot
#' @export 
autoplot.mlmbreak <- function(object, y = NULL, cluster = NULL, breaks = 25, extrapolate = FALSE, continuity = NULL, breakpoint = TRUE, xlim = NULL, ylim = NULL,
                              color = grDevices::palette.colors(3), size = c(1.5,2.5), linewidth = 1, alpha = 1, scales = "fixed", labeller = "label_both",
                              subtitle = 2, ...){

    ## ** extract from object
    var.cluster <- object$args$cluster
    U.cluster <- object$args$U.cluster
    data <- object$data
    breakpoint.var <- object$args$breakpoint.var
    response.var <- object$args$response.var
    opt <- do.call(rbind,lapply(names(object$opt), function(iC){cbind(iC,object$opt[[iC]])}))
    names(opt)[1] <- object$args$cluster
    rownames(opt) <- NULL

    ## ** normalize user input
    ## *** dots
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** cluster
    if(is.null(cluster)){
        cluster.level <- U.cluster
    }else if(is.numeric(cluster)){
        if(any(cluster %in% 1:length(U.cluster) == FALSE)){
            stop("When a numeric value \'cluster\' should be an integer between 1 and the number of cluster (here ",length(U.cluster),"). \n")
        }else{
            cluster.level <- U.cluster[cluster]
            data <- data[data[[var.cluster]] %in% cluster.level,,drop=FALSE]
        }
    }else if(is.character(cluster) || is.factor(cluster)){
        cluster <- as.character(cluster) 
        if(any(cluster %in% U.cluster == FALSE)){
            stop("When a character or factor value, \'cluster\' should be one of the strings representing the clusters (here \"",utils::head(U.cluster,1),"\", ... \"",utils::tail(U.cluster,1),"\"). \n")
        }else{
            cluster.level <- cluster
            data <- data[data[[var.cluster]] %in% cluster.level,,drop=FALSE]
        }
    }else{
        stop("\'cluster\' should either be indexing the cluster (1 or 2 or ..., i.e. numeric) \n",
             "or the character string identifying the cluster (character or factor).")
    }

    ## *** covariate
    if(length(object$args$covariate)>0){
        stop("Cannot provide a graphical display for mlmbreak object with covariate(s). \n")
    }

    ## *** y
    if(!is.null(y) && !inherits(y,"mlmbreak")){
        stop("Incorrect argument \'y\': should inherit of mlmbreak. \n")
    }

    ## *** scales
    if(is.null(scales) || any(is.na(scales))){
        scales <- "none"
    }
    scales <- match.arg(scales, c("none","fixed","free","free_x","free_y"))
    
    ## *** ylim
    if(is.null(ylim) && ("ylim" %in% names(match.call()) == FALSE)){
        if(scales == "fixed"){
            ylim <- range(data[[response.var]], na.rm = TRUE)
        }else{
            ylim <- NULL
        }
    }
    if(is.null(xlim) && ("xlim" %in% names(match.call()) == FALSE)){
        if(scales == "fixed"){
            xlim <- range(data[[breakpoint.var]], na.rm = TRUE)
        }else{
            xlim <- NULL
        }
    }
    
    ## *** breaks
    if(length(breaks)>1 & is.numeric(breaks) & breakpoint){
        allBreakpoint <- coef(object, "breakpoint")[,"breakpoint"]
        breaks <- sort(union(breaks, allBreakpoint[allBreakpoint>=min(breaks) & allBreakpoint<=max(breaks)]))
    }

    
    ## ** fitted values
    ls.ggdata <- lapply(cluster.level, function(iC){
        if(!is.null(y)){
            iOut <- autoplot(as.lmbreak(object, cluster = iC), y = as.lmbreak(y, cluster = iC), xlim = xlim, breaks = breaks, extrapolate = extrapolate, continuity = continuity, breakpoint = breakpoint)$data
        }else{
            iOut <- autoplot(as.lmbreak(object, cluster = iC), xlim = xlim, breaks = breaks, extrapolate = extrapolate, continuity = continuity, breakpoint = breakpoint)$data
        }
        if(!is.null(iOut)){
            return(cbind(iC,iOut))
        }else{
            return(NULL)
        }        
    })    
    newdataA <- do.call(rbind,ls.ggdata)
    names(newdataA)[1] <- var.cluster

    if(is.null(y) && subtitle>1){
        old2new <- paste0(U.cluster," (cv = ",opt$cv,",",opt$continuity,")")
        newdataA[[var.cluster]] <- factor(newdataA[[var.cluster]], levels = U.cluster, labels = old2new)
        data[[var.cluster]] <- factor(data[[var.cluster]], levels = U.cluster, labels = old2new)
    }else if(is.null(y) && subtitle>0){
        old2new <- paste0(U.cluster," (cv=",as.numeric(opt$cv),")")
        newdataA[[var.cluster]] <- factor(newdataA[[var.cluster]], levels = U.cluster, labels = old2new)
        data[[var.cluster]] <- factor(data[[var.cluster]], levels = U.cluster, labels = old2new)
    }else{
        newdataA[[var.cluster]] <- factor(newdataA[[var.cluster]], levels = U.cluster)
        data[[var.cluster]] <- factor(data[[var.cluster]], levels = U.cluster)
    }
    newdataB <- newdataA[newdataA$breakpoint,,drop=FALSE]

    ## ** graphical display
    out <- ggplot2::ggplot()
    out <- out + ggplot2::geom_point(data = cbind(data, model = "observation"), ggplot2::aes(x = .data[[breakpoint.var]], y = .data[[response.var]], color = .data$model),
                                     alpha = alpha, size = size[1])

    if(breakpoint & !is.na(size[2])){
        out <- out + ggplot2::geom_point(data = newdataB, ggplot2::aes(x = .data[[breakpoint.var]], y = .data$estimate, color = .data$model), size = size[2])
    }
    if(scales == "none"){
        out <- out + ggplot2::geom_line(data = newdataA, ggplot2::aes(x = .data[[breakpoint.var]], y = .data$estimate, color = .data$model, group = .data[[var.cluster]]), linewidth = linewidth)
        out <- out + ggplot2::scale_colour_manual(values = stats::setNames(color[1:(2+!is.null(y))], c("observation",unique(newdataA$model))))
    }else{
        out <- out + ggplot2::geom_line(data = newdataA, ggplot2::aes(x = .data[[breakpoint.var]], y = .data$estimate, color = .data$model), linewidth = linewidth)
        out <- out + ggplot2::scale_colour_manual(values = stats::setNames(color[1:(2+!is.null(y))], c("observation",unique(newdataA$model))))
        out <- out + ggplot2::facet_wrap(stats::as.formula(paste0("~",var.cluster)), scales = scales, labeller = labeller)
    }

    if(!is.null(ylim)){
        out <- out + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
    }else if(alpha<1e-10 && "ylim" %in% names(match.call()) == FALSE){
        out <- out + ggplot2::coord_cartesian(xlim = xlim, ylim = range(newdataA$estimate))
    }
    
    ## ** export
    return(list(plot = out,
                data = newdataA))


}

##----------------------------------------------------------------------
### autoplot.R ends here
