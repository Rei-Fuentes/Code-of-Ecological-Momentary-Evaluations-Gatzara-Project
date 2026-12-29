# =============================================================================
# 06_daily_change.R · Did daily life change during the programs?
# =============================================================================
# What we do here
#   Associations between processes and well-being say little if nothing changed. We compare each
#   daily rating between the baseline phase and the last two weeks of the intervention (weeks 8
#   and 9) with a multilevel model: value ~ period * arm + (1 + period | participant). We divide
#   the change by the baseline SD of the participants' means, so it reads as Cohen's d. This is
#   descriptive context: the efficacy analyses of the trial are reported separately.
#   The CBT program started somewhat higher, so we also compare the programs adjusting for each
#   person's own baseline mean (final mean ~ baseline mean + arm), in people with both periods.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/daily_change.csv
# Reported in  Results, Changes in daily ratings; Table 2
# =============================================================================
source("scripts/_lagged_functions.R")
x <- load_ema() %>% mutate(period = case_when(phase == "baseline" ~ "pre", intervention_week >= 8 ~ "end")) %>%
  filter(!is.na(period)) %>% mutate(period = factor(period, levels = c("pre", "end")))
res <- bind_rows(lapply(VARS, function(v) {
  x$y <- x[[v]]; x$arm2 <- relevel(x$arm, "CBWT")
  ctl <- lmerControl(optimizer = "bobyqa")
  s1 <- summary(m1 <- lmer(y ~ period * arm + (1 + period | code), x, control = ctl))$coefficients
  s2 <- summary(lmer(y ~ period * arm2 + (1 + period | code), x, control = ctl))$coefficients
  pre <- x %>% filter(period == "pre") %>% group_by(code, arm) %>% summarise(m = mean(y), .groups = "drop"); sdp <- sd(pre$m)
  g <- function(s, r, n) { h <- qt(.975, s[r, "df"]) * s[r, 2]; setNames(tibble(s[r, 1] / sdp, (s[r, 1] - h) / sdp, (s[r, 1] + h) / sdp, s[r, 5]), paste0(n, c("_d", "_lo", "_hi", "_p"))) }
  both <- x %>% group_by(code, arm, period) %>% summarise(m = mean(y), .groups = "drop") %>% pivot_wider(names_from = period, values_from = m) %>% drop_na()
  a <- lm(end ~ pre + arm, both); ca <- confint(a)["armCBWT", ] / sdp
  adj <- tibble(adj_n_cbwt = sum(both$arm == "CBWT"), adj_n_cbt = sum(both$arm == "CBT"), adjusted_d = coef(a)[["armCBWT"]] / sdp, adjusted_lo = ca[1], adjusted_hi = ca[2],
                adjusted_p = summary(a)$coefficients["armCBWT", 4])
  bind_cols(tibble(variable = v, base_cbwt = mean(pre$m[pre$arm == "CBWT"]), base_cbt = mean(pre$m[pre$arm == "CBT"]), sd_base = sdp),
            g(s2, "periodend", "cbwt"), g(s1, "periodend", "cbt"), g(s1, "periodend:armCBWT", "between"), adj)
})) %>% mutate(across(ends_with("_p"), ~ p.adjust(.x, "BH"), .names = "{.col}_fdr"))
write_csv(res, "tables/daily_change.csv"); print(res %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = 220)
comp <- load_ema() %>% filter(phase == "intervention") %>% count(code, arm) %>% mutate(pct = 100 * n / 64)
write_csv(comp %>% group_by(arm) %>% summarise(n = n(), mean = mean(pct), sd = sd(pct), median = median(pct)) %>% mutate(p_diff = t.test(pct ~ arm, comp)$p.value), "tables/ema_compliance.csv")
