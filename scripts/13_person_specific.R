# =============================================================================
# 13_person_specific.R · One coefficient per person
# =============================================================================
# What we do here
#   Averages can hide people for whom a process does nothing, or the opposite. We estimate the
#   one-day link separately in each participant (Y(t+1) ~ Y(t) + X(t), at least 15 pairs of days),
#   pool the coefficients with a random-effects meta-analysis, and read three things: the pooled
#   link, how much it varies between people (I2 and the 95% prediction interval), and whether the
#   program moderates it. A count of significant pairs in one program against the other is not a
#   test, so we also ask how large that count difference would be by chance, shuffling the program
#   labels 5,000 times.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/person_betas.csv, tables/person_meta.csv, tables/person_permutation.csv,
#         tables/person_thresholds.csv
# Reported in  Results, Research Question 2; Table 3; Tables S7 and S8; Figure 2
# =============================================================================
source("scripts/_lagged_functions.R"); library(parallel)
d <- prepare(load_ema())
b1 <- person_betas(d); b2 <- person_betas(d, formula = y1 ~ y0 + xm, term = "xm", lag2 = TRUE)
bi <- person_betas(d, outcomes = ITEMS_OUT); bt <- person_betas(detrend(d))
write_csv(b1, "tables/person_betas.csv")
m <- bind_rows(pool(b1) %>% mutate(lag = "one day"), pool(b2) %>% mutate(lag = "two days"), pool(bi) %>% mutate(lag = "one day, items"), pool(bt) %>% mutate(lag = "one day, linear trend removed"))
write_csv(m, "tables/person_meta.csv")
print(m %>% select(lag, outcome, process, all_k, all_b, all_lo, all_hi, all_p_fdr, all_I2, all_pi_lo, all_pi_hi, all_pct_pos, cbwt_b, cbwt_p_fdr, cbt_b, cbt_p_fdr, diff_b, diff_lo, diff_hi, diff_p_fdr) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40, width = 300)
dl <- function(y, s) { w <- 1 / s^2; mu <- sum(w * y) / sum(w); q <- sum(w * (y - mu)^2)
  t2 <- max(0, (q - length(y) + 1) / (sum(w) - sum(w^2) / sum(w))); w <- 1 / (s^2 + t2); mu <- sum(w * y) / sum(w); c(mu, 2 * pnorm(-abs(mu * sqrt(sum(w))))) }
count <- function(L, a) { r <- sapply(L, function(q) { g <- a[q$code] == "CBWT"; c(dl(q$beta[g], q$se[g]), dl(q$beta[!g], q$se[!g])) })
  c(sum(p.adjust(r[2, ], "BH") < .05), sum(p.adjust(r[4, ], "BH") < .05), mean(r[1, ]) - mean(r[3, ])) }
set.seed(SEED); B <- 5000; cores <- as.integer(Sys.getenv("N_CORES", "1"))
perm <- bind_rows(lapply(list(`one day` = b1, `two days` = b2), function(b) {
  ids <- distinct(b, code, arm); a0 <- setNames(as.character(ids$arm), ids$code); L <- split(b, paste(b$outcome, b$process)); o <- count(L, a0)
  sh <- lapply(seq_len(B), function(i) setNames(sample(a0), names(a0))); n <- do.call(rbind, mclapply(sh, function(a) count(L, a), mc.cores = cores))
  D <- abs(n[, 1] - n[, 2]); tibble(sig_cbwt = o[1], sig_cbt = o[2], p_count = mean(D >= abs(o[1] - o[2])), null_median = median(D), null_p95 = quantile(D, .95), mean_diff = o[3], p_mean_diff = mean(abs(n[, 3]) >= abs(o[3])), B = B)
}), .id = "lag"); write_csv(perm, "tables/person_permutation.csv"); print(perm, width = 200)
th <- bind_rows(lapply(c(15, 20, 30, 40), function(k) { q <- pool(filter(b1, pairs >= k)); tibble(min_pairs = k, k_cbwt = max(q$cbwt_k), k_cbt = max(q$cbt_k), sig_all = sum(q$all_p_fdr < .05), sig_cbwt = sum(q$cbwt_p_fdr < .05), sig_cbt = sum(q$cbt_p_fdr < .05), sig_diff = sum(q$diff_p_fdr < .05), median_all = median(q$all_b), median_cbwt = median(q$cbwt_b), median_cbt = median(q$cbt_b)) }))
write_csv(th, "tables/person_thresholds.csv"); print(th, width = 200)
pm <- b1 %>% group_by(outcome, code, arm) %>% summarise(m = mean(beta), .groups = "drop")
print(pm %>% group_by(outcome) %>% group_modify(~ { t <- t.test(m ~ arm, .x); tibble(cbt = t$estimate[1], cbwt = t$estimate[2], diff = -(diff(-t$estimate)), lo = -t$conf.int[2], hi = -t$conf.int[1], p = t$p.value, pct_pos = 100 * mean(.x$m > 0), n = nrow(.x)) }), width = 200)
