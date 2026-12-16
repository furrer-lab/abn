# Performance comparison between the original buildScoreCache() function and the refactored one newBuildScoreCache() for the Fixed model, when multi cores are used.
# Bench::mark is used for profiling serial and parallel code
# Run: Rscript scripts/benchmark_speedup_mixed.R
#
# If `generate_plot == TRUE` the following plots are also generated:
# - time performance when ncores==1, for increasing valaues of max.parents: (orig - current) / orig * 100 (%)
# - speedup when using multiple cores with respect to the serial run: serial / parallel (for both original and current version, and for FORK and PSOCK cases)
# - speedup averaged over two experiment repetitions
# - speedup averaged over two experiment repetitions, with respect to always the serial time from the original code version
# Error bars are also estimated, however their estimation might need to be adjusted to the number of iterations, or the number of experiment repetitions.
# Note that systematic uncertainties might be present if the benchmark is not run in a clean computing environment.

rm(list = ls(all.names = TRUE))
gc()
library(abn)
# Built-in toy data set
str(g2pbcgrp)

# Define the distributions of the variables
dists <- list(G1 = "gaussian",
              P = "poisson",
              B = "binomial",
              C = "multinomial",
              G2 = "gaussian") # group is not among the list of variable distributions

# Ban arcs such that C has only B and P as parents
ban.mat <- matrix(0, nrow = 5, ncol = 5, dimnames = list(names(dists), names(dists)))
ban.mat[4, 1] <- 1
ban.mat[4, 4] <- 1
ban.mat[4, 5] <- 1


results_serial <- bench::press(
  mp = c(2, 3, 4, 5),
  {
    gc()
    bench::mark(
      orig = buildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
                         method = "mle",
                         max.parents = mp),
      current = newBuildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
                         method = "mle",
                         max.parents = mp),
      iterations = 5)
  }
)
results_serial
saveRDS(results_serial, "plots_netlibBlas_mle_speedup_mixed_serial_iter5_mod2.rds")
# > results_serial %>%
#          mutate(expression = as.character(attr(expression, "description")),
#                 t = map(time, as.numeric)) 
## A tibble: 8 × 15
#  expression    mp min        median     `itr/sec` mem_alloc  `gc/sec` n_itr  n_gc total_time result    
#  <chr>      <dbl> <bench_tm> <bench_tm>     <dbl> <bnch_byt>    <dbl> <int> <dbl> <bench_tm> <list>    
#1 orig           2 39.58452   39.68211      0.0250 3552414528    0.965     5   193 200.0117   <abnCache>
#2 current        2 39.29458   39.58340      0.0252 3540335776    0.931     5   185 198.7065   <abnCache>
#3 orig           3 57.69275   58.58763      0.0171 4639813608    0.787     5   230 292.3150   <abnCache>
#4 current        3 57.64872   58.06223      0.0172 4623633320    0.726     5   211 290.6811   <abnCache>
#5 orig           4 63.84831   64.21471      0.0155 4983858664    0.735     5   237 322.6459   <abnCache>
#6 current        4 64.06043   64.76247      0.0155 4966631880    0.685     5   221 322.7945   <abnCache>
#7 orig           5 64.17167   64.44796      0.0154 4983852112    0.800     5   259 323.7848   <abnCache>
#8 current        5 64.15350   64.30665      0.0155 4966630472    0.759     5   245 322.6560   <abnCache>
## ℹ 4 more variables: memory <list>, time <list>, gc <list>, t <list>


results_parallel <- bench::press(
  mp = c(2, 3, 4, 5),
  ncores = c(2, 3, 4, 5, 6, 7, 8),
  {
    gc()
    bench::mark(
      orig_fork = buildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
                         method = "mle",
                         max.parents = mp,
                         control = build.control(method = "mle",
						     ncores = ncores,
                                                     cluster.type = "FORK")),
      current_fork = newBuildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
                         method = "mle",
                         max.parents = mp,
                         control = build.control(method = "mle",
                                                     ncores = ncores,
                                                     cluster.type = "FORK")),
      orig_psock = buildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
                         method = "mle",
                         max.parents = mp,
                         control = build.control(method = "mle",
                                                     ncores = ncores,
                                                     cluster.type = "PSOCK")),
      current_psock = newBuildScoreCache(data.df = g2pbcgrp,
                         data.dists = dists,
                         group.var = "group",
                         dag.banned = ban.mat,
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
saveRDS(results_parallel, "plots_netlibBlas_mle_speedup_mixed_parallel_iter4_mod2.rds")
#> results_parallel %>%
#    mutate(expression = as.character(attr(expression, "description")),
#           t = map(time, as.numeric))
## A tibble: 112 × 16
#   expression     mp ncores min      median   `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time result    
#   <chr>       <dbl>  <dbl> <bench_> <bench_>     <dbl> <bnch_by>    <dbl> <int> <dbl> <bench_tm> <list>    
# 1 orig_fork       2      2 21.04543 21.07144    0.0475 NA         0           5     0 105.3349   <abnCache>
# 2 current_fo…     2      2 21.25173 21.27663    0.0470 NA         0           5     0 106.3914   <abnCache>
# 3 orig_psock      2      2 22.33667 22.35700    0.0447 NA         0           5     0 111.8213   <abnCache>
# 4 current_ps…     2      2 22.47000 22.48988    0.0444 NA         0           5     0 112.4953   <abnCache>
# 5 orig_fork       3      2 32.07090 32.10497    0.0312 NA         0           5     0 160.5013   <abnCache>
# 6 current_fo…     3      2 31.79865 31.83685    0.0314 NA         0           5     0 159.2528   <abnCache>
# 7 orig_psock      3      2 33.20612 33.47709    0.0299 NA         0           5     0 167.3470   <abnCache>
# 8 current_ps…     3      2 32.44136 32.56875    0.0307 NA         0.00767     4     1 130.3786   <abnCache>
# 9 orig_fork       4      2 33.60012 33.66634    0.0297 NA         0           5     0 168.3207   <abnCache>
#10 current_fo…     4      2 35.12922 35.18572    0.0284 NA         0           5     0 175.9545   <abnCache>
## ℹ 102 more rows
## ℹ 4 more variables: memory <list>, time <list>, gc <list>, t <list>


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
          labs(x = "mp", y = "(orig - current) / orig * 100 (%)", title = "Time performance (ncores = 1) - Mixed effect model") +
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
          labs(x = "Number of cores", y = "Speedup (serial / parallel)", title = "Speedup - Mixed effect model",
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
          labs(x = "Number of cores", y = "Speedup (serial / parallel)", title = "Mixed effect model - two experiment repetitions",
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
          labs(x = "Number of cores", y = "Speedup vs orig serial", title = "Speedup on origin serial time - Mixed effect model - two experiment repetitions",
               color = NULL, fill = NULL, linetype = NULL, shape = NULL,
               caption = "Speedup = orig serial time / parallel time. Line: mean of runs; band: min–max; faint points: individual runs") +
          theme_minimal(base_size = 12) +
          theme(legend.position = "bottom")

}

