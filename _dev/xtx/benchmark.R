# Run with Rscript --vanilla benchmark.R <upstream-lib> <branch-lib> <output-dir>.
# Each cell uses a fresh process. Linux VmHWM is read before allocation profiling.
args <- commandArgs(TRUE)
cases <- data.frame(
  case = c("continuous", "factor5", "factor20", "slopes10", "nested20",
           "many_groups", "singleton", "rare", "short", "continuous_1k", "factor5_1k"),
  groups = c(rep(100L, 5), 2000L, 20000L, rep(100L, 4)),
  draws = c(rep(100L, 8), 5L, 1000L, 1000L)
)
preload <- identical(Sys.getenv("PRELOAD_XTX"), "1")
if (length(args) == 3L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  dir.create(args[3], showWarnings = FALSE, recursive = TRUE)
  Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
  rows <- if (preload) c(1L, 3L, 10L, 11L) else seq_len(nrow(cases))
  results <- lapply(rows, function(i) {
    cell <- lapply(1:2, function(j) {
      out <- tempfile()
      status <- system2(file.path(R.home("bin"), "Rscript"),
                        c("--vanilla", shQuote(script), shQuote(args[j]), i, shQuote(out), j))
      stopifnot(status == 0L)
      readRDS(out)
    })
    a <- cell[[1]]
    b <- cell[[2]]
    stopifnot(identical(a$seed, b$seed), isTRUE(all.equal(a$V, b$V, tolerance = 1e-8)))
    row <- data.frame(cases[i, ], p = b$p, path = b$path,
                      base_ms = a$ms, branch_ms = b$ms, speedup = a$ms/b$ms,
                      base_first_ms = a$first, branch_first_ms = b$first,
                      base_peak_MiB = a$peak, branch_peak_MiB = b$peak,
                      base_alloc_MiB = a$alloc, branch_alloc_MiB = b$alloc,
                      max_abs_diff = max(abs(a$V - b$V), na.rm = TRUE))
    print(row)
    row
  })
  file <- if (preload) "preloaded.csv" else "results.csv"
  write.csv(do.call(rbind, results), file.path(args[3], file), row.names = FALSE)
  quit()
}
library(fwb, lib.loc = args[1])
options(xtx.threads = 1L)
if (preload) invisible(loadNamespace("XtX"))
case <- cases[as.integer(args[2]), ]
n <- 20000L
g <- case$groups
id <- rep_len(seq_len(g), n)
set.seed(42)
d <- data.frame(x = rnorm(n), z = rnorm(n), a = rnorm(n), v = rnorm(n),
                y = rnorm(n), w = runif(n, .5, 1.5))
d$f <- factor(switch(case$case,
                     nested20 = (id - 1L) %% 20L,
                     rare = id == 1L, slopes10 = sample.int(10, n, TRUE),
                     factor20 = sample.int(20, n, TRUE), sample.int(5, n, TRUE)))
form <- if (case$case == "slopes10") y ~ x*f + z + a else
  if (grepl("factor|nested|rare", case$case)) y ~ x + z + a + f else y ~ x*z + a*v + x:a
m <- lm(form, d, weights = w)
wt <- if (case$case == "rare") "multinom" else "exp"
run <- function() {
  set.seed(711)
  vcovFWB(m, cluster = id, R = case$draws, wtype = wt)
}
first <- system.time(V <- run())[["elapsed"]] * 1000
seed <- .Random.seed
ms <- median(replicate(3, system.time(run())[["elapsed"]] * 1000))
hwm <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
peak <- as.numeric(strsplit(hwm, "[[:space:]]+")[[1]][2]) / 1024
log <- tempfile()
Rprofmem(log)
invisible(run())
Rprofmem(NULL)
alloc <- sum(as.numeric(sub(" .*", "", grep("^[0-9]+", readLines(log), value = TRUE)))) / 2^20
path <- "QR"
if (args[4] == "2") {
  bf <- fwb:::make.bootfit(m, factor(id), NULL, FALSE, fwb:::make_gen_weights(wt),
                           coef, globalenv())
  if (!is.null(environment(bf)$G)) path <- "grouped"
}
saveRDS(list(V = V, seed = seed, p = length(coef(m)), first = first, ms = ms,
             peak = peak, alloc = alloc, path = path), args[3])
