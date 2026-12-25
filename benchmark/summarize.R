# Summarize paired times. Values greater than one favor the optimized build.
args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(file = args[1L])
keys <- c("sample", "rule", "adaptive", "full")
cases <- split(x = d, f = d[keys], drop = TRUE)
summarize <- function(x) {
    stopifnot(nrow(x = x) == 10L, sum(x$first_worker == 1) == 5L,
              all(x$after > 0), all(x$before > 0), all(x$cpu_after > 0))
    ratio <- x$before / x$after
    data.frame(x[1L, keys], before_ms = median(x = x$before),
               after_ms = median(x = x$after), speedup = median(x = ratio),
               q25 = quantile(x = ratio, probs = 0.25, names = FALSE),
               q75 = quantile(x = ratio, probs = 0.75, names = FALSE),
               wins = sum(ratio > 1), cpu_speedup = median(x = x$cpu_before / x$cpu_after),
               max_error = max(x$max_error))
}
summary <- do.call(what = rbind, args = lapply(X = cases, FUN = summarize))
write.csv(x = summary, row.names = FALSE)
