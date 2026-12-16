# Performance comparison between the original buildScoreCache() function and the refactored one newBuildScoreCache() for the Fixed model, when multi cores are used.
# Bench::mark is used for profiling serial and parallel code
# Run: Rscript scripts/benchmark_speedup.R
# Note: Failing case removed from the computation: child 14, poisson;  parents:     "b1" "g2" "g3" "p1"; function: `/src/irls_poisson_fast.cpp`
#
# If `generate_plot == TRUE` the following plots are also generated:
# - time performance when ncores==1, for increasing valaues of max.parents: (orig - current) / orig * 100 (%)
# - speedup when using mupliple cores with respect to the serial run: serial / parallel (for both original and current version, and for FORK and PSOCK cases)
# - speedup averaged over two experiment repetitions
# - speedup averaged over two experiment repetitions, with respect to always the serial time from the original code version
# Error bars are also estimated, however their estimation might need to be adjusted to the number of iterations, or the number of experiment repetitions.
# Note that systematic uncertainties might be present if the benchmark is not run in a clean computing environment.

rm(list = ls(all.names = TRUE))
gc()
library(abn)
load("data/n_1000_p_16_nodedists_Balanced_s_02_graph1.Rdata")
df <- n_1000_p_16_nodedists_Balanced_s_02_graph1$data[,-c(14)]
mydists <- n_1000_p_16_nodedists_Balanced_s_02_graph1$dists[-c(14)]
generate_plot <- FALSE

results_serial <- bench::press(
  mp = c(2, 3, 4, 5),
  {
    gc()
    bench::mark(
      orig = buildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
                                                     ncores = 1)),
      current = newBuildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
                                                     ncores = 1)),

      iterations = 5)
  }
)
results_serial
saveRDS(results_serial, "plots_netlibBlas_mle_speedup_fixed_serial_iter5.rds")
# results_serial %>%
#          mutate(expression = as.character(attr(results_serial$expression, "description")),
#                 t = map(time, as.numeric))
#  expression    mp      min   median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc
#  <bch:expr> <dbl> <bch:tm> <bch:tm>     <dbl> <bch:byt>    <dbl> <int> <dbl>
#1 orig           2     3.5s     3.5s   0.286     292.5MB   1.14       1     4
#2 current        2    2.35s    2.36s   0.424    142.09MB   0.106      4     1
#3 orig           3      19s   19.39s   0.0518     1.46GB   0.207      5    20
#4 current        3   13.35s   13.46s   0.0742   707.22MB   0.0594     5     4
#5 orig           4    1.16m    1.17m   0.0143     5.24GB   0.214      5    75
#6 current        4   51.45s      52s   0.0193     2.49GB   0.0309     5     8
#7 orig           5    3.14m    3.17m   0.00527   14.27GB   0.112      5   106
#8 current        5    2.44m    2.44m   0.00682    6.85GB   0.0232     5    17
## ℹ 5 more variables: total_time <bch:tm>, result <list>, memory <list>,
##   time <list>, gc <list>


results_parallel <- bench::press(
  mp = c(2, 3, 4, 5),
  ncores = c(2, 3, 4, 5, 6, 7, 8),
  {
    gc()
    bench::mark(
      orig_fork = buildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "FORK")),
      current_fork = newBuildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "FORK")),
      orig_psock = buildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "PSOCK")),
      current_psock = newBuildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "PSOCK")),
      iterations = 5,
    memory = FALSE)
  }
)
results_parallel
saveRDS(results_parallel, "plots_netlibBlas_mle_speedup_fixed_parallel_iter5_mp5.rds")
#> results_parallel %>%
#          mutate(expression = as.character(attr(results_serial$expression, "description")),
#                 t = map(time, as.numeric))
## A tibble: 112 × 15
#   expression       mp ncores      min median `itr/sec` mem_alloc `gc/sec` n_itr
#   <bch:expr>    <dbl>  <dbl> <bch:tm> <bch:>     <dbl> <bch:byt>    <dbl> <int>
# 1 orig_fork         2      2    2.83s  2.85s    0.350         NA   0.233      3
# 2 current_fork      2      2     1.4s   1.4s    0.713         NA   0          5
# 3 orig_psock        2      2    3.81s  3.88s    0.258         NA   0.0646     4
# 4 current_psock     2      2    3.06s  3.09s    0.323         NA   0          5
# 5 orig_fork         3      2    11.8s 11.85s    0.0821        NA   0.0985     5
# 6 current_fork      3      2    7.27s   7.3s    0.120         NA   0.120      5
# 7 orig_psock        3      2   12.08s 12.12s    0.0823        NA   0.0988     5
# 8 current_psock     3      2     8.7s  8.73s    0.114         NA   0.0229     5
# 9 orig_fork         4      2   39.24s 39.73s    0.0252        NA   0.106      5
#10 current_fork      4      2    27.1s  27.2s    0.0368        NA   0.250      5
## ℹ 102 more rows
## ℹ 6 more variables: n_gc <dbl>, total_time <bch:tm>, result <list>,
##   memory <list>, time <list>, gc <list>

results_parallel_more <- bench::press(
  mp = c(6, 7, 8, 9),
  ncores = c(8, 9, 10, 11, 12, 13),
  {
    gc()
    bench::mark(
      orig_fork = buildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "FORK")),
      current_fork = newBuildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "FORK")),
      orig_psock = buildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "PSOCK")),
      current_psock = newBuildScoreCache(data.df = df,
                             data.dists = mydists,
                             method = "mle",
                             max.parents = mp,
                             control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "PSOCK")),
      iterations = 5,
    memory = FALSE)
  }
)
results_parallel_more 


saveRDS(results_parallel_more, "plots_netlibBlas_mle_speedup_fixed_parallel_iter5_mp9.rds")
#> results_parallel_more %>%
#          mutate(expression = as.character(attr(results_serial$expression, "description")),
#                 t = map(time, as.numeric))
## A tibble: 96 × 15
#   expression       mp ncores      min median `itr/sec` mem_alloc `gc/sec` n_itr
#   <bch:expr>    <dbl>  <dbl> <bch:tm> <bch:>     <dbl> <bch:byt>    <dbl> <int>
# 1 orig_fork         6      8    1.14m  1.19m   0.0140         NA   0.332      5
# 2 current_fork      6      8   43.31s 43.48s   0.0230         NA   0.663      5
# 3 orig_psock        6      8    1.13m  1.16m   0.0144         NA   0.302      5
# 4 current_psock     6      8   44.39s 44.44s   0.0225         NA   0.0495     5
# 5 orig_fork         7      8    1.93m  1.98m   0.00847        NA   0.344      5
# 6 current_fork      7      8    1.23m  1.24m   0.0134         NA   0.634      5
# 7 orig_psock        7      8    1.88m  1.93m   0.00862        NA   0.386      5
# 8 current_psock     7      8    1.25m  1.26m   0.0133         NA   0.0504     5
# 9 orig_fork         8      8    2.75m  2.78m   0.00599        NA   0.358      5
#10 current_fork      8      8    1.77m  1.78m   0.00936        NA   0.751      5
## ℹ 86 more rows
## ℹ 6 more variables: n_gc <dbl>, total_time <bch:tm>, result <list>,
##   memory <list>, time <list>, gc <list>



if (generate_plot){
	library(dplyr)
        library(tidyr)
        library(ggplot2)
        
        se <- function(x) sd(x) / sqrt(length(x))
        
        stats <- data.frame(
          mp = results_serial$mp,
          expression = as.character(attr(results_serial$expression, "description")),
          med = vapply(results_serial$time, function(t) median(as.numeric(t)), numeric(1)),
          se  = vapply(results_serial$time, function(t) se(as.numeric(t)), numeric(1))
        )
        
        speedup <- stats %>%
          pivot_wider(names_from = expression, values_from = c(med, se)) %>%
          mutate(
            r_o = se_orig / med_orig,
            r_c = se_current / med_current,
            ratio = med_current / med_orig,
            speedup = (1 - ratio) * 100,
            err = 100 * ratio * (r_o + r_c),
            lo = speedup - err,
            hi = speedup + err
          )
        
        print(select(speedup, mp, speedup, err))
        
        ggplot(speedup, aes(factor(mp), speedup, group = 1)) +
          geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
          geom_line(color = "#1b9e77", linewidth = 0.8) +
          geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, color = "#1b9e77") +
          geom_point(color = "#1b9e77", size = 3) +
          geom_text(aes(label = sprintf("%.1f", speedup)), hjust = -0.4, size = 3.5) +
          scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
          labs(x = "mp", y = "(orig - current) / orig * 100 (%)", title = "Time performance (ncores = 1) - Fixed model") +
          theme_minimal(base_size = 12)
}



if (generate_plot){
	library(dplyr)
        library(ggplot2)
        
        half_range <- function(x) (max(x) - min(x)) / 2
        
        prep <- function(x) {
          t <- lapply(x$time, as.numeric)
          x %>%
            mutate(expression = as.character(attr(expression, "description")),
                   mean_s = vapply(t, mean, numeric(1)),
                   err_s  = vapply(t, half_range, numeric(1)))
        }
        
        serial <- prep(results_serial) %>%
          select(mp, version = expression, serial_s = mean_s, serial_err = err_s)
        
        speedup <- prep(results_parallel) %>%
          mutate(version = sub("_[^_]+$", "", expression),
                 variant = sub("^.*_", "", expression)) %>%
          select(mp, ncores, expression, version, variant,
                 parallel_s = mean_s, parallel_err = err_s) %>%
          left_join(serial, by = c("mp", "version")) %>%
          mutate(
            speedup = serial_s / parallel_s,
            err = speedup * (serial_err / serial_s + parallel_err / parallel_s),
            lo = speedup - err,
            hi = speedup + err
          )
        
        print(select(speedup, mp, ncores, expression, speedup, err))
        
        ggplot(speedup, aes(ncores, speedup, color = version, fill = version,
                            linetype = variant, shape = variant, group = expression)) +
          geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey60") +
          geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, color = NA) +
          geom_line(linewidth = 0.8) +
          geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linetype = "solid") +
          geom_point(size = 2.5) +
          facet_wrap(~ mp, labeller = label_both) +
          scale_x_continuous(breaks = sort(unique(speedup$ncores))) +
          scale_color_manual(values = c(orig = "#7570b3", current = "#1b9e77"),
                             aesthetics = c("color", "fill")) +
          labs(x = "Number of cores", y = "Speedup (serial / parallel)", title = "Speedup - Fixed model",
               color = NULL, fill = NULL, linetype = NULL, shape = NULL) +
          theme_minimal(base_size = 12) +
          theme(legend.position = "bottom")
}


if (generate_plot){
	library(dplyr)
        library(ggplot2)
        
        # serial_runs <- list(results_serial_1, ..., results_serial_5)
        # parallel_runs <- list(results_parallel_1, ..., results_parallel_5)
        
        prep <- function(x, run) {
          data.frame(
            run = run,
            mp = x$mp,
            ncores = if ("ncores" %in% names(x)) x$ncores else NA,
            expression = as.character(attr(x$expression, "description")),
            t_med = vapply(x$time, function(t) median(as.numeric(t)), numeric(1))
          )
        }
        
        serial <- bind_rows(lapply(seq_along(serial_runs), function(i) prep(serial_runs[[i]], i))) %>%
          transmute(run, mp, version = expression, serial_s = t_med)
        
        per_run <- bind_rows(lapply(seq_along(parallel_runs), function(i) prep(parallel_runs[[i]], i))) %>%
          mutate(version = sub("_[^_]+$", "", expression),
                 variant = sub("^.*_", "", expression),
                 parallel_s = t_med) %>%
          select(run, mp, ncores, expression, version, variant, parallel_s) %>%
          left_join(serial, by = c("run", "mp", "version")) %>%
          mutate(speedup = serial_s / parallel_s)
        
        speedup <- per_run %>%
          group_by(mp, ncores, expression, version, variant) %>%
          summarise(n = n(),
                    mean_sp = mean(speedup),
                    lo = min(speedup),
                    hi = max(speedup),
                    .groups = "drop")
        
        ggplot(speedup, aes(ncores, mean_sp, color = version, fill = version,
                            linetype = variant, shape = variant, group = expression)) +
          geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey60") +
          geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, color = NA) +
          geom_line(linewidth = 0.8) +
          geom_point(data = per_run, aes(y = speedup, group = expression),
                     alpha = 0.5, size = 1.5, show.legend = FALSE) +
          geom_point(size = 2.5) +
          facet_wrap(~ mp, labeller = label_both) +
          scale_x_continuous(breaks = sort(unique(speedup$ncores))) +
          scale_color_manual(values = c(orig = "#7570b3", current = "#1b9e77"),
                             aesthetics = c("color", "fill")) +
          labs(x = "Number of cores", y = "Speedup (serial / parallel)", title = "Fixed model - two experiment repetitions",
               color = NULL, fill = NULL, linetype = NULL, shape = NULL,
               caption = "Line: mean of 2 runs; band: min–max; faint points: individual runs") +
          theme_minimal(base_size = 12) +
          theme(legend.position = "bottom")
}

if (generate_plot){
        library(dplyr)
        library(ggplot2)
        
        # serial_runs <- list(results_serial_1, ..., results_serial_5)
        # parallel_runs <- list(results_parallel_1, ..., results_parallel_5)

        prep <- function(x, run) {
          data.frame(
            run = run,
            mp = x$mp,
            ncores = if ("ncores" %in% names(x)) x$ncores else NA,
            expression = as.character(attr(x$expression, "description")),
            t_med = vapply(x$time, function(t) median(as.numeric(t)), numeric(1))
          )
        }
        
        serial <- bind_rows(lapply(seq_along(serial_runs), function(i) prep(serial_runs[[i]], i))) %>%
          filter(expression == "orig") %>%
          transmute(run, mp, serial_orig_s = t_med)
        
        per_run <- bind_rows(lapply(seq_along(parallel_runs), function(i) prep(parallel_runs[[i]], i))) %>%
          mutate(version = sub("_[^_]+$", "", expression),
                 variant = sub("^.*_", "", expression),
                 parallel_s = t_med) %>%
          select(run, mp, ncores, expression, version, variant, parallel_s) %>%
          left_join(serial, by = c("run", "mp")) %>%
          mutate(speedup = serial_orig_s / parallel_s)
        
        speedup <- per_run %>%
          group_by(mp, ncores, expression, version, variant) %>%
          summarise(n = n(),
                    mean_sp = mean(speedup),
                    lo = min(speedup),
                    hi = max(speedup),
                    .groups = "drop")
        
        ggplot(speedup, aes(ncores, mean_sp, color = version, fill = version,
                            linetype = variant, shape = variant, group = expression)) +
          geom_hline(yintercept = 1, linetype = "dotted", color = "grey60") +
          geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, color = NA) +
          geom_line(linewidth = 0.8) +
          geom_point(data = per_run, aes(y = speedup, group = expression),
                     alpha = 0.5, size = 1.5, show.legend = FALSE) +
          geom_point(size = 2.5) +
          facet_wrap(~ mp, labeller = label_both) +
          scale_x_continuous(breaks = sort(unique(speedup$ncores))) +
          scale_color_manual(values = c(orig = "#7570b3", current = "#1b9e77"),
                             aesthetics = c("color", "fill")) +
          labs(x = "Number of cores", y = "Speedup vs orig serial", title = "Speedup on origin serial time - Fixed model - two experiment repetitions",
               color = NULL, fill = NULL, linetype = NULL, shape = NULL,
               caption = "Speedup = orig serial time / parallel time. Line: mean of runs; band: min–max; faint points: individual runs") +
          theme_minimal(base_size = 12) +
          theme(legend.position = "bottom")

}
