source("scripts/setup_score_cache_mle.R")
source("scripts/cache_creation_refactoring.R")
source("scripts/forLoopContent_refactoring.R")
require(foreach)
params <- readRDS(file = "tests/testthat/testdata/input_score_cache_mle.RData")
params$max.parents <- unique(params$max.parents)
generate_plot = FALSE

mleparams <- setupScoreCache.mle_orig(data.df = params$data.df,
                                 data.dists = params$data.dists,
                                 adj.vars = params$adj.vars,
                                 cor.vars = params$cor.vars,
                                 dag.banned = params$dag.banned,
                                 dag.retained = params$dag.retained,
                                 max.parents = params$max.parents,
                                 which.nodes = params$which.nodes,
                                 defn.res = params$defn.res,
                                 dry.run = params$dry.run,
                                 verbose = params$verbose,
                                 debugging = params$debugging,
                                 centre = params$centre,
                                 force.method = params$force.method,
                                 group.var = params$group.var,
                                 grouped.vars = params$grouped.vars,
                                 group.ids = params$group.ids,
                                 control = params$control)

cache_orig = computeCache_orig(params$adj.vars, mleparams$nvars, mleparams$data.df,
                               mleparams$data.df.lv, params$max.parents, params$data.dists)

# Check GC status for the original code
#res <- bench::mark(call_forLoopContent_orig(params$adj.vars,mleparams$nvars,mleparams$data.df,
#                                            mleparams$data.df.multi, mleparams$data.df.lvl,
#                                            params$max.parents,params$data.dists,cache_orig,
#                                            params$control,params$verbose))
# Warning message:
#  Some expressions had a GC in every iteration; so filtering is disabled.
# A tibble: 1 × 13
# expression     min median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time result       memory
# <bch:expr>   <bch> <bch:>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm> <list>       <list>
#  1 call_forLoo…   27s    27s    0.0370    1.83GB    0.926     1    25        27s <named list> <Rprofmem>
#  # ℹ 2 more variables: time <list>, gc <list>

######################
# Example of benchmarks: foreach vs R `for` loop, using the original forLoopContent function
# Compare results and performance between: foreach (as in the original code), foreach without "combine" option, R for loop
#
#res <- bench::mark(orig = call_forLoopContent_orig(params$adj.vars,mleparams$nvars,mleparams$data.df,
#                                                   mleparams$data.df.multi, mleparams$data.df.lvl,
#                                                   params$max.parents,
#                                                   params$data.dists,cache_orig,
#                                                   params$control,params$verbose),
#                   foreachrows = call_forLoopContent_foreachrows(params$adj.vars,mleparams$nvars,mleparams$data.df,
#                                                   mleparams$data.df.multi, mleparams$data.df.lvl,
#                                                   params$max.parents,
#                                                   params$data.dists,cache_orig,
#                                                   params$control,params$verbose),
#                   noforeach = call_forLoopContent_noforeach(params$adj.vars,mleparams$nvars,mleparams$data.df,
#                                                   mleparams$data.df.multi, mleparams$data.df.lvl,
#                                                   params$max.parents,
#                                                   params$data.dists,cache_orig,
#                                                   params$control,params$verbose),
#                   iterations = 5)
# A tibble: 2 × 13
#expression     min median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time result       memory
#<bch:expr>   <bch> <bch:>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm> <list>       <list>
#  1 call_forLoo… 26.8s  26.8s    0.0373    1.83GB     1.12     1    30      26.8s <named list> <Rprofmem>
#  2 call_forLoo…   25s    25s    0.0400    1.78GB     1.12     1    28        25s
#
# A tibble: 3 × 13
#expression                                                                                             min median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time result       memory     time       gc
#<bch:expr>                                                                                           <bch> <bch:>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm> <list>       <list>     <list>     <list>
#  1 call_forLoopContent_orig(params$adj.vars, mleparams$nvars, mleparams$data.df, mleparams$data.df.mul… 26.1s  26.4s    0.0377    1.83GB    0.489    50   649      22.1m <named list> <Rprofmem> <bench_tm> <tibble>
#  2 call_forLoopContent_foreachrows(params$adj.vars, mleparams$nvars, mleparams$data.df, mleparams$data… 26.3s  26.4s    0.0361    1.82GB    0.444    50   615      23.1m <named list> <Rprofmem> <bench_tm> <tibble>
#  3 call_forLoopContent_noforeach(params$adj.vars, mleparams$nvars, mleparams$data.df, mleparams$data.d… 24.4s  24.8s    0.0328    1.78GB    0.315    50   480      25.4m <named list> <Rprofmem> <bench_tm> <tibble>

##########
## Benchmark the function call directly with or without matrix preallocation.
#adj.vars = params$adj.vars
#nvars = mleparams$nvar
#data.df = mleparams$data.df
#data.df.multi = mleparams$data.df.multi
#data.df.lvl = mleparams$data.df.lvl
#max.parents = params$max.parents
#data.dists = params$data.dists
#mycache = cache_orig
#control = params$control
#verbose = params$verbose
#row.num <- NULL   # To avoid check comment: 'no visible binding for global variable
#out <- list()
#rows <- length(mycache[["children"]])
#res_test <- bench::mark(
#  only_rcpp = {
#    for (row.num in 1:rows) {
#      forLoopContent(row.num = row.num,
#                     mycache = mycache,
#                     data.dists = data.dists,
#                     data.df.multi = data.df.multi,
#                     adj.vars = NULL, #adj.vars,
#                     data.df = data.df,
#                     data.df.lvl = data.df.lvl,
#                     group.var = NULL, #group.var,
#                     group.ids = NULL, #group.ids,
#                     control = control,
#                     n = nvars,
#                     verbose = FALSE)
#    }
#  },
#  full_for = {
#    res <- matrix(NA_real_, rows, 4)
#    for (row.num in 1:rows) {
#      res[row.num,] <- forLoopContent(row.num = row.num,
#                                      mycache = mycache,
#                                      data.dists = data.dists,
#                                      data.df.multi = data.df.multi,
#                                      adj.vars = NULL, #adj.vars,
#                                      data.df = data.df,
#                                      data.df.lvl = data.df.lvl,
#                                      group.var = NULL, #group.var,
#                                      group.ids = NULL, #group.ids,
#                                      control = control,
#                                      n = nvars,
#                                      verbose = FALSE)
#    }
#  }
#)
#Warning message:
#  Some expressions had a GC in every iteration; so filtering is disabled.
#> res_test
## A tibble: 2 × 13
#expression      min median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time
#<bch:expr> <bch:tm> <bch:>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm>
#  1 only_rcpp     51.8s  51.8s    0.0193    1.78GB    0.521     1    27      51.8s
# 2 full_for      50.3s  50.3s    0.0199    1.78GB    0.517     1    26      50.3s
## ℹ 4 more variables: result <list>, memory <list>, time <list>, gc <list>


######################
# Benchmark the original forLoopContent function against the optimized version (X and Y preallocation)
# Compare results and performance between: the original code, optimized function called within for loop,
# optimized whole function called within a foreach loop

res <- bench::mark( orig = call_forLoopContent_orig(params$adj.vars,mleparams$nvars,mleparams$data.df,
                                                    mleparams$data.df.multi, mleparams$data.df.lvl,
                                                    params$max.parents,params$data.dists,cache_orig,
                                                    params$control,params$verbose),
                    precomputeXY = call_forLoopContent_precomputedXY(params$adj.vars,mleparams$nvars,mleparams$data.df,
                                                                 mleparams$data.df.multi, mleparams$data.df.lvl,
                                                                 params$max.parents,params$data.dists,cache_orig,
                                                                 params$control,params$verbose),
		   ordered = call_forLoopContent_precomputedXY_ordered(params$adj.vars,mleparams$nvars,mleparams$data.df,
                                                                 mleparams$data.df.multi, mleparams$data.df.lvl,
                                                                 params$max.parents,params$data.dists,cache_orig,
                                                                 params$control,params$verbose),
                    iterations = 5)
res
# A tibble: 2 × 13
# expression        min   median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time result            memory                   time       gc
#<bch:expr>   <bch:tm> <bch:tm>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm> <list>            <list>                   <list>     <list>
#  1 orig              25s      25s    0.0400    1.84GB   0.408      5    51      2.08m <named list [14]> <Rprofmem [245,167 × 3]> <bench_tm> <tibble>
#  2 precomputeXY      19s    19.1s    0.0525  911.79MB   0.0839     5     8      1.59m <named list [14]> <Rprofmem [84,834 × 3]>  <bench_tm> <tibble>

# expression      min median `itr/sec` mem_alloc `gc/sec` n_itr  n_gc total_time
#  <bch:expr>   <bch:> <bch:>     <dbl> <bch:byt>    <dbl> <int> <dbl>   <bch:tm>
#1 orig            17s    17s    0.0585    1.83GB    1.31      5   112      1.42m
#2 precomputeXY  12.6s  12.6s    0.0790  893.24MB    0.869     5    55      1.05m
#3 ordered       12.6s  12.6s    0.0793  896.76MB    0.778     5    49      1.05m

if (generate_plot){
	library(ggplot2)
        library(dplyr)
        library(tidyr)

        pal <- scales::brewer_pal(type = "qual", palette = 3)

        d <- lb %>%
            unnest(c(time, gc)) %>%
            mutate(
                expression = as.character(expression),
                time_s = as.numeric(time),
                mem_b  = as.numeric(mem_alloc)
            )

        mem_levels <- sort(unique(d$mem_b))
        d <- d %>%
            mutate(mem = factor(mem_b, levels = mem_levels,
                                labels = scales::label_bytes(accuracy = 0.01)(mem_levels)))

        ggplot(d, aes(mem, time_s, color = expression, fill = expression)) +
            geom_boxplot(alpha = 0.15, outlier.shape = NA,
                         position = position_dodge(0.8), width = 0.7) +
            geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                       alpha = 0.7, size = 2) +
            scale_y_continuous(
                breaks = scales::breaks_pretty(n = 8),
                labels = scales::label_number(suffix = " s", accuracy = 0.1),
                expand = expansion(mult = 0.08)
            ) +
            scale_color_manual(values = pal(max(n_distinct(d$expression), 3)),
                               aesthetics = c("color", "fill")) +
            labs(x = "Memory allocated", y = "Time", color = NULL, fill = NULL) +
            theme_minimal(base_size = 12) +
            theme(legend.position = "bottom")
}



