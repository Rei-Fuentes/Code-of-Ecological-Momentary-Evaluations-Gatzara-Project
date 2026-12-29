# =============================================================================
# 14_power_simulation.R · What difference between programs could we have detected?
# =============================================================================
# What we do here
#   We take the primary model for each process predicting next-day global well-being, set the
#   difference between programs to a range of values, simulate 1,000 datasets per value from the
#   fitted model (same people, days, residual and random-slope variances) and refit it. Power is
#   the share of simulations with p < .05; we report the median across the six processes.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/power_simulation.csv
# Reported in  Method, Sample size and power; Supplementary S4
# =============================================================================
source("scripts/_lagged_functions.R"); library(parallel)
RNGkind("L'Ecuyer-CMRG"); set.seed(SEED); cores <- as.integer(Sys.getenv("N_CORES", "1")); nsim <- 1000
d <- prepare(load_ema()); g <- expand_grid(process = PROCESSES, effect = c(.05, .07, .10, .13, .15))
res <- bind_rows(lapply(seq_len(nrow(g)), function(i) {
  z <- pairs_of(d, "global_wellbeing", g$process[i]) %>% filter(nxt, !is.na(base), !is.na(y1))
  m <- lmer(MAIN, z, control = lmerControl(optimizer = "bobyqa")); b <- fixef(m); b["x0:armCBWT"] <- g$effect[i]
  Y <- simulate(m, nsim = nsim, newparams = list(beta = b, theta = getME(m, "theta"), sigma = sigma(m)), seed = SEED + i)
  hit <- unlist(mclapply(Y, function(y) { r <- suppressWarnings(suppressMessages(refit(m, y))); abs(fixef(r)["x0:armCBWT"] / sqrt(vcov(r)["x0:armCBWT", "x0:armCBWT"])) > 1.984 }, mc.cores = cores))
  tibble(g[i, ], power = mean(hit)) }))
s <- res %>% group_by(effect) %>% summarise(median = median(power), min = min(power), max = max(power)); write_csv(res, "tables/power_simulation.csv"); print(s)
