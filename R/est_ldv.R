#' Panel estimators for limited dependent variables
#' 
#' Fit a first-difference, pooled or random-effects model to panel data
#' with a limited dependent variable.
#'
#' For `model = "fd"`, `pldv` minimizes the sum of squared or absolute
#' deviations. For `model = "pooling"` and `model = "random"`,
#' `pldv` uses [maxLik::maxLik()] for maximum likelihood estimation.
#'
#' For `model = "random"`, `pldv` integrates over a normal individual effect
#' with the quadrature rules from `quadLik`. The default is fixed Gauss-Hermite
#' quadrature. Set `adaptive = TRUE` to center the nodes at each individual's
#' posterior mode and scale them with the local curvature.
#'
#' Set `genz.level` to use Genz-Keister quadrature with fixed or adaptive
#' nodes. Some levels have negative weights. If the integral is nonpositive,
#' the optimizer rejects that parameter vector. Check convergence and compare
#' the estimates with a higher-order Gauss-Hermite fit.
#'
#' @aliases pldv
#' @param formula a symbolic description for the model to be
#'     estimated,
#' @param data a `data.frame`,
#' @param subset see `lm`,
#' @param weights see `lm`,
#' @param na.action see `lm`,
#' @param model one of `"fd"`, `"random"`, or `"pooling"`,
#' @param index the indexes, see [pdata.frame()],
#' @param R A positive integer that sets the number of Gauss-Hermite nodes
#'     for `model = "random"`. The default is 20. If you set `genz.level`,
#'     `pldv` ignores `R`.
#' @param adaptive For `model = "random"`, use adaptive quadrature if `TRUE`.
#'     The default is `FALSE`.
#' @param genz.level For `model = "random"`, use a Genz-Keister level from
#'     1 to 16. The default (`NULL`) selects Gauss-Hermite quadrature.
#'     A level specifies a rule, not the number of nodes.
#' @param start a vector of starting values,
#' @param lower the lower bound for the censored/truncated dependent
#'     variable,
#' @param upper the upper bound for the censored/truncated dependent
#'     variable,
#' @param objfun the objective function for the fixed effect model (`model = "fd"`,
#'     irrelevant for other values of the `model` argument ):
#'     one of `"lsq"` for least squares (minimise sum of squares of the residuals) 
#'     and `"lad"` for least absolute deviations (minimise sum of absolute values
#'     of the residuals),
#' @param sample `"cens"` for a censored (tobit-like) sample,
#'     `"trunc"` for a truncated sample,
#' @param \dots further arguments.
#' @return For `model = "fd"`, an object of class `c("plm", "panelmodel")`, for
#'  `model = "random"` and `model = "pooling"` an object of class `c("maxLik", "maxim")`.
#'  
#' @export
#' @useDynLib plm, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom maxLik maxLik
#' @author Yves Croissant
#' @references
#'
#' \insertRef{HONO:92}{plm}
#' 
#' @keywords regression
#' @examples
#' ## as these examples take a bit of time, do not run them automatically
#' \dontrun{
#' data("Donors", package = "pder")
#' library(package = "plm")
#' pDonors <- pdata.frame(x = Donors, index = "id")
#' 
#' # replicate Landry/Lange/List/Price/Rupp (2010), online appendix, table 5a, models A and B
#' modA <- pldv(formula = donation ~ treatment +  prcontr, data = pDonors,
#'             model = "random", method = "bfgs")
#' summary(object = modA)
#' modB <- pldv(formula = donation ~ treatment * prcontr - prcontr, data = pDonors,
#'             model = "random", method = "bfgs")
#' summary(object = modB)
#'
#' # Use adaptive Gauss-Hermite or fixed or adaptive Genz-Keister quadrature.
#' update(object = modA, adaptive = TRUE)
#' update(object = modA, genz.level = 16L)
#' update(object = modA, genz.level = 16L, adaptive = TRUE)
#' }
#' 
# 
# TODO: check if argument method = "bfgs" is needed in example (and why)
#   -> seems strange as it is no direct argument of pldv

pldv <- function(formula, data, subset, weights, na.action,
                 model = c("fd", "random", "pooling"), index = NULL,
                 R = 20, start = NULL, lower = 0, upper = +Inf,
                 objfun = c("lsq", "lad"), sample = c("cens", "trunc"), ...,
                 adaptive = FALSE, genz.level = NULL){
  
## Due to the eval() construct with maxLik::maxLik we import maxLik::maxLik
## and re-export it via NAMESPACE as plm::maxLik with a minimal documentation 
## pointing to the original documentation.
## This way, we can keep the flexibility of eval() [evaluate in parent frame] 
## and can lessen the dependency burden by placing pkg maxLik in 'Imports'
## rather than 'Depends' in DESCRIPTION.
  
    # use the plm interface to compute the model.frame
    sample <- match.arg(sample)
    model <- match.arg(model)
    cl <- match.call()
    mf <- match.call(expand.dots = FALSE)
    mf <- cl
    m <- match(c("formula", "data", "subset", "weights", "na.action", "index"), names(mf), 0)
    mf <- mf[c(1L, m)]
    mf$model <- NA
    mf[[1L]] <- as.name("plm")
    mf <- eval(mf, parent.frame())
    formula <- attr(mf, "formula")
    
    # extract the relevant arguments for maxLik
    maxl <- cl
    m <- match(c("print.level", "ftol", "tol", "reltol",
                 "gradtol", "steptol", "lambdatol", "qrtol",
                 "iterlim", "fixed", "activePar", "method"), names(maxl), 0)
    maxl <- maxl[c(1L, m)]
    maxl[[1L]] <- as.name("maxLik")
    
    # The within model -> Bo Honore (1992)
    if (model == "fd"){
        objfun <- match.arg(objfun)
        # create a data.frame containing y_t and y_{t-1}
        y <- as.character(formula[[2L]])
        y <- mf[[y]]
        ly <- c(NA, y[seq_len(length(y) - 1)])
        id <- as.integer(index(mf, "id"))
        lid <- c(NA, id[seq_len(nrow(mf) - 1)])
        keep <- id == lid
        keep[1L] <- FALSE
        Y <- data.frame(y, ly)
        Y <- Y[keep, , drop = FALSE]
        yt <- Y$y
        ytm1 <- Y$ly
        # create the matrix of first differenced covariates
        X <- model.matrix(mf, model = "fd")
        start <- rep(.1, ncol(X))
        names(start) <- colnames(X)
        if (sample == "trunc"){
            if (objfun == "lad") fm <- function(x) abs(x)
            if (objfun == "lsq") fm <- function(x) x ^ 2
            psi <- function(a1, a2, b){
                fm( (a2 <= b) * a1 + 
                    (b > - a1 & b < a2) * (a2 - a1 - b) + 
                    (a1 <= - b) * a2
                   )
            }
        }
        if (sample == "cens"){
            if (objfun == "lad"){
                psi <- function(a1, a2, b){
                    (a1 <= pmax(0, - b) & a2 <= pmax(0, b)) * 0 +
                        (! (a1 <= pmax(0, - b) & a2 <= pmax(0, b)) ) * abs(a2 - a1 - b)
                }
            }
            if (objfun == "lsq"){
                psi <- function(a1, a2, b){
                    (a2 <= b) * (a1 ^ 2 - 2 * a1 * (a2 - b)) + 
                        (b > - a1 & b < a2) * (a2 - a1 - b) ^ 2 +
                        (a1 <= - b) * (a2 ^ 2 - 2 * a2 * (b + a1))
                }
            }
        }
        BO <- function(param){
            bdx <- as.numeric(X %*% param)
            lnl <- - psi(ytm1, yt, bdx)
            selobs <- (bdx > - ytm1 & bdx < yt)
            if (objfun == "lsq" && sample == "cens"){
                attr(lnl, "gradient") <- -
                    ( (ytm1 > - bdx & yt > bdx) * (- 2 * (yt - ytm1 - bdx)) +
                      (ytm1 > - bdx & yt < bdx) * (  2 * ytm1) +
                      (ytm1 < - bdx & yt > bdx) * (- 2 * yt) ) * X
                attr(lnl, "hessian") <-  - crossprod( (ytm1 > - bdx & yt > bdx) * X)
            }
            lnl
        }
        maxl[c("logLik", "start")] <- list(BO, start)
        result <- eval(maxl, parent.frame())
        if (objfun == "lsq" && sample == "cens"){
            bdx <- as.numeric((crossprod(t(X), coef(result))))
            V4 <- yt ^ 2 * (bdx <= - ytm1) + ytm1 ^ 2 * (yt <= bdx) +
                (yt - ytm1 - bdx) ^ 2 * (bdx > - ytm1 & bdx < yt)
            V4 <- crossprod(X, V4 * X) / length(V4)
            T4 <- crossprod((bdx > - ytm1 & bdx < yt) * X, X) / length(V4)
            solve_T4 <- solve(T4)
            result$vcov <- solve_T4 %*% V4 %*% solve_T4
        }
        if (is.null(result$vcov)) result$vcov <- solve(- result$hessian)
        resid <- yt - as.numeric(crossprod(t(X), coef(result)))
        result <- list(coefficients = coef(result),
                       vcov         = result$vcov,
                       formula      = formula,
                       model        = mf,
                       df.residual  = nrow(X) - ncol(X),
                       residuals    = resid,
                       args         = list(model = "fd", effect = "individual"),
                       call         = cl)
        class(result) <- c("plm", "panelmodel")
    }
    else{ # model != "fd" => cases model = "random" / "pooling"
      
        # old pglm stuff for the pooling and the random model, with
        # update to allow upper and lower bonds
        X <- model.matrix(mf, rhs = 1, model = "pooling", effect = "individual")
        
        if (ncol(X) == 0L) stop("empty model")
        y <- pmodel.response(mf, model = "pooling", effect = "individual")
        id <- attr(mf, "index")[[1L]]
        
        rn <- NULL
        if (model == "random") {
            if (!is.logical(x = adaptive) || length(x = adaptive) != 1L || is.na(x = adaptive))
                stop("'adaptive' must be TRUE or FALSE.")
            valid <- function(x, limit) {
                is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
                    x >= 1 && x <= limit && x == floor(x = x)
            }
            if (is.null(x = genz.level)) {
                if (!valid(x = R, limit = .Machine$integer.max))
                    stop("'R' must be a positive integer.")
                genz.level <- 0L
            } else {
                if (!valid(x = genz.level, limit = 16L))
                    stop("'genz.level' must be an integer from 1 to 16.")
                R <- 1L
            }
            rn <- pldv_rule(y = y, X = X, id = id, lower = lower, upper = upper,
                            nodes = R, level = genz.level, adaptive = adaptive)
        }
        # compute the starting values
        ls <- length(start)
        if (model == "pooling"){
            K <- ncol(X)
            if (! ls %in% c(0, K + 1)) stop("irrelevant length for the start vector")
            if (ls == 0L){
                m <- match(c("formula", "data", "subset", "na.action"), names(cl), 0)
                lmcl <- cl[c(1,m)]
                lmcl[[1L]] <- as.name("lm")
                lmcl <- eval(lmcl, parent.frame()) # eval stats::lm()
                sig2 <- deviance(lmcl) / df.residual(lmcl)
                sigma <- sqrt(sig2)
                start <- c(coef(lmcl), sd.nu = sigma)
            }
        }
        else{ # case model != "pooling" and != "fd" => model ="random"
            if (ls <= 1L){
                startcl <- cl
                startcl$model <- "pooling"
                startcl$method <- "bfgs"
                pglmest <- eval(startcl, parent.frame()) # eval pldv() with updated args
                thestart <- coef(pglmest)
                if (ls == 1L){
                    start <- c(thestart, start)
                }
                else{ 
                   # case ls = 0
                    resid <- y -  as.numeric(tcrossprod(X, t(coef(pglmest)[seq_len(ncol(X))])))
                    eta <- tapply(resid, id, mean)[as.character(id)]
                    nu <- resid - eta
                    start <- c(thestart[seq_len(ncol(X))], sd.nu = sd(nu), sd.eta = sd(eta))
                }
            }
        }
        # The likelihood uses the panel index separately. Drop the pseries
        # attributes once so pooled censoring comparisons use numeric vectors.
        y <- as.numeric(x = y)

        args <- list(param = "start",
                     y = "y", X = "X", id = "id", model = "model",
                     rn = "rn", lower = lower, upper = upper)
        # Preserve the exact censoring bounds, including observation-specific
        # values. Formatting them as R source can change equality comparisons.
        maxl$logLik <- function(start) {
            lnl.tobit(param = start, y = y, X = X, id = id, model = model,
                      rn = rn, lower = lower, upper = upper)
        }
        maxl$start <- start
        result <- eval(maxl, parent.frame())
        result[c('call', 'args', 'model')] <- list(cl, args, data)
    } # end cases model = "random" / "pooling"
    result
}


pldv_rule <- function(y, X, id, lower, upper, nodes, level, adaptive) {
    # Subsetting a pdata.frame can interleave individuals. Group observations
    # for integration and restore their order for maxLik.
    rows <- order(id, method = "radix")
    response <- as.numeric(x = y)
    censor <- rep.int(x = 2L, times = length(x = rows))
    censor[response == lower] <- -1L
    censor[response > lower & response < upper] <- 0L
    censor[response == upper] <- 1L
    # Observation-specific bounds can give equal responses different status.
    keys <- c(list(response, censor), as.list(x = as.data.frame(x = X)))
    type <- collapse::GRP(X = keys, sort = FALSE, return.groups = FALSE,
                          call = FALSE)$group.id
    # Within each individual, equal responses and design rows have the same
    # conditional likelihood at every node, including adaptive nodes.
    groups <- collapse::GRP(X = list(id[rows], type[rows]), sort = FALSE,
                            return.groups = FALSE, call = FALSE)
    restore <- groups$group.id[order(rows, method = "radix")]
    rows <- rows[!duplicated(x = groups$group.id)]
    sizes <- rle(x = as.integer(x = id[rows]))$lengths
    censor <- censor[rows]

    # Fixed nodes also allow reuse across individuals. Store only repeated
    # censored terms and bound the extra space by the largest panel.
    slots <- integer(length = 0L)
    if (!adaptive) {
        type <- type[rows]
        repeated <- unique(x = type[duplicated(x = type) & abs(x = censor) == 1L])
        if (length(x = repeated)) {
            keep <- seq_len(length.out = min(length(x = repeated), max(sizes)))
            slots <- match(x = type, table = repeated[keep], nomatch = 0L)
        }
    }
    list(order = nodes, level = level, adaptive = adaptive, rows = rows,
         restore = restore, counts = groups$group.sizes, sizes = sizes,
         censor = censor, slots = slots)
}


lnl.tobit <- function(param, y, X, id, lower = 0, upper = +Inf, model = "pooling", rn = NULL){
    K <- ncol(x = X)
    sigma <- param[K + 1L]
    if (sigma <= 0) return(NA_real_)
    beta <- param[seq_len(length.out = K)]
    residual <- y - as.numeric(x = X %*% beta)
    if (model == "random") {
        result <- pldv_integrate(residual = residual[rn$rows] / sigma,
                                 censor = rn$censor, counts = rn$counts,
                                 sizes = rn$sizes, slots = rn$slots,
                                 sigma = sigma, eta = param[K + 2L],
                                 order = rn$order, level = rn$level, adaptive = rn$adaptive)
        lnL <- result[[1L]]
        if (is.na(x = lnL)) return(lnL)
        score <- result[[2L]][rn$restore, , drop = FALSE]
        attr(lnL, "gradient") <- unname(obj = cbind(X * score[, 1L], score[, 2:3, drop = FALSE]))
        return(lnL)
    }

    # The pooled model has no individual effect to integrate.
    e <- residual / sigma
    logp <- score <- numeric(length = length(x = y))
    lo <- y == lower
    mid <- y > lower & y < upper
    hi <- y == upper
    logp[lo] <- pnorm(q = e[lo], log.p = TRUE)
    logp[mid] <- dnorm(x = e[mid], log = TRUE) - log(x = sigma)
    logp[hi] <- pnorm(q = e[hi], lower.tail = FALSE, log.p = TRUE)
    score[lo] <- -exp(x = dnorm(x = e[lo], log = TRUE) - logp[lo])
    score[mid] <- e[mid]
    score[hi] <- exp(x = dnorm(x = e[hi], log = TRUE) - logp[hi])
    lnL <- sum(logp)
    attr(lnL, "gradient") <- unname(obj = cbind(X * score, e * score - mid)) / sigma
    lnL
}
