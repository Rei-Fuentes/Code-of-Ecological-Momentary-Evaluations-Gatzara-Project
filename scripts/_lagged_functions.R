# =============================================================================
# _lagged_functions.R · Shared functions for the lagged analyses
# =============================================================================
# What we do here
#   Every lagged analysis uses the same building blocks, so we define them once: how we center
#   the daily ratings, how we pair each day with the next one, and how we fit the multilevel
#   model and the person-specific regressions. The other scripts source this file.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(lme4); library(lmerTest); library(metafor)
})
SEED <- 20260519
OUTCOMES  <- c("global_wellbeing", "negative_emotion_regulation")          # primary, secondary
ITEMS_OUT <- c("hedonic_wellbeing", "cognitive_wellbeing")                 # components, supplement
PROCESSES <- c("emotional_awareness", "compassion", "self_compassion",
               "positive_emotion_regulation", "gratitude", "cognitive_reappraisal")
VARS <- c(OUTCOMES, ITEMS_OUT, PROCESSES)
load_ema <- function() read_csv("data/processed/ema_analysis_ready.csv", show_col_types = FALSE) %>%
  mutate(arm = factor(arm, levels = c("CBT", "CBWT"))) %>% arrange(code, date)

# Person-centered intervention-phase data plus each person's baseline mean. The reference
# condition is CBT, so the interaction is the slope in CBWT minus the slope in CBT.
prepare <- function(df, scale = c("center", "z")) {
  scale <- match.arg(scale)
  f <- if (scale == "center") function(x) x - mean(x) else function(x) if (sd(x) > 0) (x - mean(x)) / sd(x) else NA_real_
  base <- df %>% filter(phase == "baseline") %>% group_by(code) %>%
    summarise(across(all_of(VARS), mean, .names = "{.col}_base"), .groups = "drop")
  df %>% filter(phase == "intervention") %>% left_join(base, by = "code") %>% group_by(code) %>%
    mutate(across(all_of(VARS), f, .names = "{.col}_c")) %>% ungroup()
}
# Ratings rose during both programs, so a process and an outcome can be associated because both
# improve over the weeks. detrend() subtracts each person's own linear trend from the centered
# ratings; day_c is the day of the program, centered within person, in units of 30 days.
add_day <- function(d) d %>% group_by(code) %>% mutate(day_c = as.numeric(date - min(date)) / 30, day_c = day_c - mean(day_c)) %>% ungroup()
detrend <- function(d) add_day(d) %>% group_by(code) %>%
  mutate(across(all_of(paste0(VARS, "_c")), ~ if (n() > 2) .x - day_c * sum(.x * day_c) / sum(day_c^2) else .x)) %>% ungroup()
# y0 = Y(t), y1 = Y(t+1), ym = Y(t-1), x0 = X(t), xm = X(t-1); next/prev flag consecutive days.
pairs_of <- function(d, Y, X) d %>% group_by(code) %>%
  mutate(y0 = .data[[paste0(Y, "_c")]], y1 = lead(y0), ym = lag(y0),
         x0 = .data[[paste0(X, "_c")]], xm = lag(x0), base = .data[[paste0(Y, "_base")]],
         prev = as.integer(date - lag(date)) == 1, nxt = as.integer(lead(date) - date) == 1) %>% ungroup()

# One multilevel model; returns the requested coefficient. The outcome is person-centered, so its
# between-person variance is zero by construction and we use a random slope without intercept.
fit_term <- function(formula, data, term) {
  m <- suppressMessages(suppressWarnings(lmer(formula, data, control = lmerControl(optimizer = "bobyqa"))))
  s <- summary(m)$coefficients
  ci <- s[term, 1] + c(-1, 1) * qt(.975, s[term, "df"]) * s[term, 2]
  tibble(b = s[term, 1], se = s[term, 2], lo = ci[1], hi = ci[2], p = s[term, 5],
         singular = isSingular(m), n = n_distinct(data$code), pairs = nrow(data))
}
MAIN <- y1 ~ y0 + x0 * arm + base + (0 + x0 | code)
interaction_grid <- function(d, outcomes = OUTCOMES, formula = MAIN, term = "x0:armCBWT", lag2 = FALSE) {
  g <- expand_grid(outcome = outcomes, process = PROCESSES)
  bind_rows(lapply(seq_len(nrow(g)), function(i) {
    z <- pairs_of(d, g$outcome[i], g$process[i]) %>% filter(nxt, !is.na(base), !is.na(x0), !is.na(y0), !is.na(y1))
    if (lag2) z <- filter(z, prev, !is.na(xm))
    bind_cols(g[i, ], fit_term(formula, z, term))
  })) %>% mutate(p_fdr = p.adjust(p, "BH"))
}
# Person-specific regression Y(t+1) ~ Y(t) + X(t), at least min_pairs usable pairs of days.
person_betas <- function(d, outcomes = OUTCOMES, formula = y1 ~ y0 + x0, term = "x0", min_pairs = 15, lag2 = FALSE) {
  g <- expand_grid(outcome = outcomes, process = PROCESSES)
  bind_rows(lapply(seq_len(nrow(g)), function(i) {
    z <- pairs_of(d, g$outcome[i], g$process[i]) %>% filter(nxt, !is.na(x0), !is.na(y0), !is.na(y1))
    if (lag2) z <- filter(z, prev, !is.na(xm), !is.na(ym))
    z %>% group_by(code, arm) %>% group_modify(~ {
      if (nrow(.x) < min_pairs) return(tibble())
      s <- summary(lm(formula, .x))$coefficients
      if (!term %in% rownames(s)) return(tibble())
      tibble(beta = s[term, 1], se = s[term, 2], pairs = nrow(.x))
    }) %>% ungroup() %>% mutate(outcome = g$outcome[i], process = g$process[i])
  })) %>% filter(se > 0)
}
pool <- function(b) {
  ctl <- list(maxiter = 1000, stepadj = .5)
  one <- function(q) { m <- rma(yi = q$beta, sei = q$se, control = ctl); pr <- predict(m)
    tibble(k = m$k, b = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2, pi_lo = pr$pi.lb, pi_hi = pr$pi.ub, pct_pos = 100 * mean(q$beta > 0)) }
  b %>% group_by(outcome, process) %>% group_modify(~ {
    mod <- rma(yi = .x$beta, sei = .x$se, mods = ~ I(.x$arm == "CBWT"), control = ctl)
    bind_cols(one(.x) %>% rename_with(~ paste0("all_", .x)), one(filter(.x, arm == "CBWT")) %>% rename_with(~ paste0("cbwt_", .x)),
              one(filter(.x, arm == "CBT")) %>% rename_with(~ paste0("cbt_", .x)),
              tibble(diff_b = mod$b[2], diff_lo = mod$ci.lb[2], diff_hi = mod$ci.ub[2], diff_p = mod$pval[2]))
  }) %>% ungroup() %>% mutate(across(c(all_p, cbwt_p, cbt_p, diff_p), ~ p.adjust(.x, "BH"), .names = "{.col}_fdr"))
}
