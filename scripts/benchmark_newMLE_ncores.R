# Performance analysis for the refactored newBuildScoreCache() function when multi cores are used.
# Use syrup library for profiling parallel code 
# Run: Rscript scripts/benchmark_newMLE_ncores.R
# Note: Failing case removed from the computation: child 14, poisson;  parents:     "b1" "g2" "g3" "p1"; function: `/src/irls_poisson_fast.cpp`
rm(list = ls(all.names = TRUE))
gc()

sessionInfo()

## Load the data and specify the parameters
library(abn)
library(purrr)
library(syrup)
library(dplyr)
library(ggplot2)
library(splines)

load("../data/n_1000_p_16_nodedists_Balanced_s_02_graph1.Rdata")
mydf <- n_1000_p_16_nodedists_Balanced_s_02_graph1$data[,-c(14)] #-c(9, 10, 11, 12)] #-c(13,14,15,16)] #-c(14)]
mydists <- n_1000_p_16_nodedists_Balanced_s_02_graph1$dists[-c(14)] #-c(9, 10, 11, 12)] #-c(13,14,15,16)] #-c(14)]

#mydf <- FCV[, -c(13)]
#mydists <- list(FCV = "binomial",
#                FHV_1 = "binomial",
#                C_felis = "binomial",
#                M_felis = "binomial",
#                B_bronchiseptica = "binomial",
#                FeLV = "binomial",
#                FIV = "binomial",
#                Gingivostomatitis = "binomial",
#                URTD = "binomial",
#                Vaccinated = "binomial",
#                Pedigree = "binomial",
#                Outdoor = "binomial",
#                GroupSize = "poisson",
#                Age = "gaussian")


## Benchmarking
maxp <- c(3, 4, 5, 6, 7)
ncores <- c(4, 3, 2, 1)
nreps <- 3

grid <- expand.grid(maxp = maxp, ncores = ncores, rep = seq_len(nreps))
# randomize run order so any session-level drift (memory pressure, background
# load, etc.) isn't confounded with a fixed ncores/maxp sequence
set.seed(1)
grid <- grid[sample(nrow(grid)), ]

run_one <- function(ncores, maxp, rep) {
    print(c(ncores, maxp, rep))
    mem <- syrup({
	    mleMulticoreFORK <- newBuildScoreCache(data.df = mydf,
						   data.dists = mydists,
						   method = "mle",
						   max.parents = maxp,
						   control = build.control(method = "mle",
									   ncores = ncores,
									   cluster.type = "FORK"))
	    invisible(mleMulticoreFORK)
  }, interval = 0.1, peak = FALSE)
  mem <- mem %>%
      mutate(ncores = ncores, maxp = maxp, rep = rep)
  children <- parallel:::children()  # internal, but works
  if (length(children) > 0) {
      parallel:::mckill(children, tools::SIGTERM)
  }
  Sys.sleep(2)
  mem
}

res_syrup <- pmap(grid, run_one) |> list_rbind()

## Save the full combined result -- this is the single source of truth.
## Individual (maxp, ncores, rep) combos can always be pulled back out of it,
## see extract_combo() below, so no per-combo files are written separately.
filename <- paste0("benchtest_maxp", paste(maxp, collapse = "_"),
                    "_ncores", paste(ncores, collapse = "_"),
                    "_nreps", nreps, collapse = "")
saveRDS(res_syrup, paste0(filename, "_mle_current_fork.rds"))

## Helper: pull out a single (maxp, ncores, rep) slice from the combined rds,
## equivalent to what the old per-combo files contained.
extract_combo <- function(res, maxp_val, ncores_val, rep_val = NULL) {
  out <- res %>% filter(maxp == maxp_val, ncores == ncores_val)
  if (!is.null(rep_val)) out <- out %>% filter(rep == rep_val)
  out
}
# example: extract_combo(res_syrup, maxp_val = 3, ncores_val = 2, rep_val = 1)

## Plot results
# Note: if you want to re-generate plots from a saved combined .rds you need
# the same worker_ppid that was active during that run -- see below.
worker_ppid <- ps::ps_pid()
worker_ppid

res_syrup2 <- res_syrup %>%
  filter(ppid == worker_ppid | pid == worker_ppid) %>%
  group_by(maxp, ncores, rep, pid) %>%
  mutate(elapsed = as.numeric(time - min(time, na.rm = TRUE), units = "secs")) %>%
  ungroup() %>%
  filter(!is.na(pct_cpu))

p3 <- res_syrup2 %>%
    ggplot(aes(x = elapsed, y = pct_cpu,
               group = interaction(pid, rep),
               colour = factor(rep))) +
    geom_line(alpha = 0.5) +
    #geom_smooth(mapping = aes(x = elapsed, y = pct_cpu),
    #        inherit.aes = FALSE,
    #        method = "lm",
    #        formula = y ~ ns(x, df = 2),
    #        se = FALSE,
    #        colour = "black", linewidth = 1) +
    facet_grid(maxp ~ ncores, labeller = label_both) +
    labs(x = "Elapsed time (s)", y = "CPU usage (%)", colour = "rep") +
    theme_bw()

## Plot memory information for a single (maxp, ncores, rep) slice
res_mem <- extract_combo(res_syrup, maxp_val = 3, ncores_val = 2, rep_val = 1)
p_mem <- res_mem %>%
  # keep only the parent process and its workers
  filter(ppid == worker_ppid | pid == worker_ppid) %>%
  ggplot() +
  aes(x = id, y = rss, group = pid) +
  geom_line() +
  scale_x_continuous(breaks = 1:max(res_mem$id))

ggsave(paste0(filename, "_newMLE_fork.pdf"), p3, width = 10, height = 6, device = cairo_pdf)

