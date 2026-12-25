library(package = "plm")

# Use the starting values to test the likelihood independently of convergence.
panel <- data.frame(id = c(1, 1, 3), time = c(1, 2, 1),
                    y = c(0, 0.3, 1), x = c(-1, 1, 0.5))
theta <- c(0.3, 0.2, 1.1, 0.4)
pooled <- pldv(formula = y ~ x, data = panel, model = "pooling", upper = 1,
               start = theta[1:3], method = "bfgs", iterlim = 0)

# Two standard normal nodes at -1 and 1, each with probability 1/2.
# Average the joint density of the first two observations together.
reference <- function(par, nodes, weights) {
    mu <- par[1] + par[2] * panel$x
    shift <- nodes * par[4]
    first <- pnorm(q = 0, mean = mu[1] + shift, sd = par[3]) *
             dnorm(x = 0.3, mean = mu[2] + shift, sd = par[3])
    second <- pnorm(q = 1, mean = mu[3] + shift, sd = par[3],
                    lower.tail = FALSE)
    log(sum(weights * first)) + log(sum(weights * second))
}
fit <- pldv(formula = y ~ x, data = panel, model = "random", upper = 1,
            R = 2, start = theta, method = "bfgs", iterlim = 0)
two <- reference(par = theta, nodes = c(-1, 1), weights = c(1, 1) / 2)
stopifnot(abs(x = fit$maximum - two) < 1e-12,
          nrow(x = fit$gradientObs) == nrow(x = panel))

# Interleaving individuals must preserve the order of the observation scores.
rows <- c(2, 3, 1)
shuffled <- pdata.frame(x = panel)[rows, ]
other <- update(object = fit, data = shuffled)
stopifnot(abs(x = other$maximum - two) < 1e-12,
          max(abs(x = other$gradientObs - fit$gradientObs[rows, ])) < 1e-12)

# GK level 2 coincides with three-node Gauss-Hermite. R is ignored for GK.
three <- reference(par = theta, nodes = sqrt(x = 3) * c(-1, 0, 1),
                   weights = c(1, 4, 1) / 6)
gk <- update(object = fit, genz.level = 2L, R = 0)
stopifnot(abs(x = gk$maximum - three) < 1e-12)

# At low orders, omitting the derivatives of the node locations and scale
# changes the gradient. Compare each component with central differences.
agh <- update(object = fit, adaptive = TRUE)
agk <- update(object = gk, adaptive = TRUE)
stopifnot(abs(x = agh$maximum - fit$maximum) > 1e-4,
          abs(x = agk$maximum - gk$maximum) > 1e-4)
for (model in list(fit, gk, agh, agk)) {
    fn <- model$objectiveFn
    gradient <- vapply(X = seq_along(along.with = theta), FUN = function(j) {
        step <- (seq_along(along.with = theta) == j) * 1e-5
        (fn(start = theta + step) - fn(start = theta - step)) / 2e-5
    }, FUN.VALUE = 0)
    stopifnot(max(abs(x = model$gradient - gradient)) < 1e-8)
}

# Independent integration of the two individuals' likelihoods.
integral <- function(f) {
    log(x = integrate(f = function(z) f(theta[4] * z) * dnorm(x = z),
                      lower = -Inf, upper = Inf, rel.tol = 1e-12)$value)
}
mu <- theta[1] + theta[2] * panel$x
truth <- integral(f = function(b) {
    pnorm(q = 0, mean = mu[1] + b, sd = theta[3]) *
        dnorm(x = 0.3, mean = mu[2] + b, sd = theta[3])
}) + integral(f = function(b) {
    pnorm(q = 1, mean = mu[3] + b, sd = theta[3], lower.tail = FALSE)
})
for (adapt in c(FALSE, TRUE)) {
    gh20 <- update(object = fit, R = 20, adaptive = adapt)
    gk16 <- update(object = fit, genz.level = 16, adaptive = adapt)
    stopifnot(abs(x = gh20$maximum - truth) < 1e-12,
              abs(x = gk16$maximum - truth) < 1e-12)
}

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


# Gaussian data have an exactly normal posterior. One adaptive node suffices.
exact <- dnorm(x = 6, sd = sqrt(x = 1 + 1 / 100), log = TRUE) -
         log(x = 100) / 2 - 99 * log(x = 2 * pi) / 2
for (level in list(NULL, 1L)) {
    adapted <- update(object = tail_fit, R = 1, adaptive = TRUE, genz.level = level)
    stopifnot(abs(x = adapted$maximum - exact) < 1e-10)
}

fails <- function(expr) inherits(x = try(expr = expr, silent = TRUE), what = "try-error")
stopifnot(fails(expr = update(object = fit, R = 0)),
          fails(expr = update(object = fit, adaptive = NA)),
          fails(expr = update(object = fit, genz.level = 0)),
          fails(expr = update(object = fit, genz.level = 2.5)),
          fails(expr = update(object = fit, genz.level = 17)))

# In the far tail, the log density and log probability nearly cancel in
# the inverse Mills ratio. With one observation per individual the marginal
# distribution is normal with variance sd.nu^2 + sd.eta^2.
censored <- data.frame(id = 1:2, time = 1, y = 0)
extreme <- pldv(formula = y ~ 1, data = censored, model = "random",
                adaptive = TRUE, start = c(3000, 1, 1), method = "bfgs", iterlim = 0)
expected <- 2 * pnorm(q = 0, mean = 3000, sd = sqrt(x = 2), log.p = TRUE)
stopifnot(length(x = extreme$maximum) == 1L,
          abs(x = extreme$maximum - expected) < 1e-7,
          all(is.finite(x = extreme$gradient)))

# A zero coefficient on a unique covariate forces a separate calculation
# for each row without changing its predictor.
repeated <- data.frame(id = rep(x = 1:2, times = 5), time = rep(x = 1:5, each = 2),
                       y = c(0, 1, 0, 1, 0.4, 0.6, 0.4, 0, 1, 0),
                       x = c(1, 2, 1, 2, 1, 2, 1, 1, 1, 1), row = 1:10)
for (adapt in c(FALSE, TRUE)) {
    for (level in list(NULL, 10L)) {
        reduced <- pldv(formula = y ~ x, data = repeated, model = "random",
                        upper = 1, start = theta, method = "bfgs", iterlim = 0,
                        adaptive = adapt, genz.level = level, R = 5L)
        full <- update(object = reduced, formula. = y ~ x + row,
                       start = c(theta[1:2], 0, theta[3:4]))
        stopifnot(abs(x = reduced$maximum - full$maximum) < 1e-12,
                  max(abs(x = reduced$gradientObs - full$gradientObs[, -3L])) < 1e-12)
    }
}

# The same response and predictor can be censored on just one of two rows.
bounds <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), y = c(1, 1, 2, 2))
by_row <- pldv(formula = y ~ 1, data = bounds, model = "random", R = 1,
               lower = c(0, 1, 0, 2), start = c(0.5, 1, 0.5),
               method = "bfgs", iterlim = 0)
by_row_pool <- update(object = by_row, model = "pooling", start = c(0.5, 1))
stopifnot(abs(x = by_row$maximum - by_row_pool$maximum) < 1e-12,
          max(abs(x = by_row$gradientObs[, 1:2] - by_row_pool$gradientObs)) < 1e-12)

# A decimal representation of an irrational bound can change y == lower.
bounds$y <- sqrt(x = 2)
at_bound <- update(object = by_row, data = bounds, lower = sqrt(x = 2))
at_bound_pool <- update(object = at_bound, model = "pooling", start = c(0.5, 1))
expected <- 4 * pnorm(q = sqrt(x = 2), mean = 0.5, log.p = TRUE)
stopifnot(abs(x = at_bound_pool$maximum - expected) < 1e-12,
          abs(x = at_bound$maximum - expected) < 1e-12,
          max(abs(x = at_bound$gradientObs[, 1:2] - at_bound_pool$gradientObs)) < 1e-12)
