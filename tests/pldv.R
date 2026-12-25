library(package = "plm")

# Use the starting values to test the likelihood independently of convergence.
panel <- data.frame(id = c(1, 1, 3), time = c(1, 2, 1),
                    y = c(0, 0.3, 1), x = c(-1, 1, 0.5))
theta <- c(0.3, 0.2, 1.1, 0.4)
pooled <- pldv(formula = y ~ x, data = panel, model = "pooling", upper = 1,
               start = theta[1:3], method = "bfgs", iterlim = 0)

if (requireNamespace(package = "quadLik", quietly = TRUE)) {
    # Two standard normal nodes at -1 and 1, each with probability 1/2.
    # Average the joint density of the first two observations together.
    reference <- function(par) {
        mu <- par[1] + par[2] * panel$x
        shift <- c(-1, 1) * par[4]
        first <- pnorm(q = 0, mean = mu[1] + shift, sd = par[3]) *
                 dnorm(x = 0.3, mean = mu[2] + shift, sd = par[3])
        second <- pnorm(q = 1, mean = mu[3] + shift, sd = par[3],
                        lower.tail = FALSE)
        log(mean(x = first)) + log(mean(x = second))
    }
    fit <- pldv(formula = y ~ x, data = panel, model = "random", upper = 1,
                R = 2, start = theta, method = "bfgs", iterlim = 0)
    gradient <- vapply(X = seq_along(along.with = theta), FUN = function(j) {
        step <- (seq_along(along.with = theta) == j) * 1e-5
        (reference(par = theta + step) - reference(par = theta - step)) / 2e-5
    }, FUN.VALUE = 0)
    stopifnot(abs(x = fit$maximum - reference(par = theta)) < 1e-12,
              max(abs(x = fit$gradient - gradient)) < 1e-8,
              nrow(x = fit$gradientObs) == nrow(x = panel))

    # One node at zero gives the pooled likelihood and a zero sd.eta score.
    one <- pldv(formula = y ~ x, data = panel, model = "random", upper = 1,
                R = 1, start = theta, method = "bfgs", iterlim = 0)
    stopifnot(abs(x = one$maximum - pooled$maximum) < 1e-12,
              max(abs(x = one$gradient - c(pooled$gradient, 0))) < 1e-12)

    # Both conditional likelihoods underflow on the probability scale.
    long <- data.frame(id = 1, time = 1:100, y = 6)
    tail_fit <- pldv(formula = y ~ 1, data = long, model = "random", R = 2,
                     start = c(0, 1, 1), method = "bfgs", iterlim = 0)
    # The smaller term has relative weight exp(-1200).
    expected <- 100 * dnorm(x = 6, mean = 1, log = TRUE) - log(x = 2)
    stopifnot(abs(x = tail_fit$maximum - expected) < 1e-10,
              all(is.finite(x = tail_fit$gradient)))
}
