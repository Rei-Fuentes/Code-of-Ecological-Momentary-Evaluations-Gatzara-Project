# =============================================================================
# 24_network_permutation.R · Do the temporal networks differ between programs?
# =============================================================================
# What we do here
#   Two networks always look different. To know how different they would look by chance, we shuffle
#   the program labels across participants (keeping group sizes), refit both networks each time and
#   compare three statistics: the number of significant connections with |beta| >= 0.05, the global
#   strength, and the largest difference in any single connection. We use this test because the
#   Network Comparison Test is designed for cross-sectional networks, not for multilevel ones.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/network_permutation.csv, tables/network_permutation_raw.csv
# Reported in  Results, Research Question 3
#
# Long run: about an hour and a half with N_CORES=8 (B = 2,000).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(mlVAR); library(parallel) })
set.seed(20260519); B <- as.integer(Sys.getenv("B", "2000")); cores <- as.integer(Sys.getenv("N_CORES", "1"))
vars <- c("hedonic_wellbeing","cognitive_wellbeing","emotional_awareness","compassion","self_compassion",
          "positive_emotion_regulation","gratitude","negative_emotion_regulation","cognitive_reappraisal")
d <- read_csv("data/processed/ema_analysis_ready.csv", show_col_types = FALSE) %>% filter(phase == "intervention") %>%
  arrange(code, date) %>% group_by(code) %>% filter(n() >= 20) %>% ungroup()
ids <- distinct(d, code, arm)
net <- function(x) { m <- suppressMessages(suppressWarnings(mlVAR(as.data.frame(x), vars = vars, idvar = "code", lags = 1,
    estimator = "lmer", temporal = "orthogonal", contemporaneous = "orthogonal", verbose = FALSE)))
  full <- getNet(m, "temporal", nonsig = "show"); sig <- getNet(m, "temporal", nonsig = "hide")
  list(full = full, edges = sum(sig != 0 & abs(sig) >= .05), rank = rank(-rowSums(abs(full)))[["gratitude"]]) }
stat <- function(a) { w <- ids$code[a == "CBWT"]; A <- net(filter(d, code %in% w)); C <- net(filter(d, !code %in% w))
  c(edges_cbwt = A$edges, edges_cbt = C$edges, gs_cbwt = sum(abs(A$full)), gs_cbt = sum(abs(C$full)), max_diff = max(abs(A$full - C$full)), grat_cbwt = A$rank, grat_cbt = C$rank) }
obs <- stat(ids$arm); shuffles <- lapply(seq_len(B), function(i) sample(ids$arm))
n <- do.call(rbind, mclapply(shuffles, function(a) tryCatch(stat(a), error = function(e) rep(NA_real_, 7)), mc.cores = cores))
n <- n[complete.cases(n), ]; write_csv(as.data.frame(n), "tables/network_permutation_raw.csv")
pv <- function(x, o) (1 + sum(x >= o)) / (1 + length(x))
de <- abs(n[, 1] - n[, 2]); dg <- abs(n[, 3] - n[, 4])
res <- tibble(statistic = c("edges", "global strength", "largest edge difference"),
  cbwt = c(obs[1], obs[3], NA), cbt = c(obs[2], obs[4], NA), difference = c(obs[1] - obs[2], obs[3] - obs[4], obs[5]),
  p = c(pv(de, abs(obs[1] - obs[2])), pv(dg, abs(obs[3] - obs[4])), pv(n[, 5], obs[5])),
  null_median = c(median(de), median(dg), median(n[, 5])), null_p95 = c(quantile(de, .95), quantile(dg, .95), quantile(n[, 5], .95)), B = nrow(n))
write_csv(res, "tables/network_permutation.csv"); print(res, width = 200)
cat("Gratitude in both top threes after shuffling:", mean(n[, 6] <= 3 & n[, 7] <= 3), "\n")
