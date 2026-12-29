# =============================================================================
# 12_lagged_sensitivity.R · Do the answers survive other reasonable choices?
# =============================================================================
# What we do here
#   We refit the twelve condition differences and the average links under the alternatives a
#   reader could prefer, one row per choice:
#     two-day lag (X(t-1) predicting Y(t+1), holding X(t) and Y(t) constant; this was our primary
#       specification in an earlier version of the paper), random intercept instead of random slope,
#     no baseline term, z-scores within person, at least 30 prompts, at least four sessions,
#     no careless prompts, a session-group intercept, Y(t-1) added, and the two well-being items.
#   We also turn the arrow around: does today's outcome predict tomorrow's process?
#
# Input   data/processed/ema_analysis_ready.csv, tables/careless_responses_per_prompt.csv,
#         data/private/attendance_ge4sessions.csv (optional)
# Output  tables/lagged_sensitivity.csv (summary), tables/lagged_sensitivity_full.csv
# Reported in  Results, Research Question 1; Table S6
# =============================================================================
source("scripts/_lagged_functions.R")
e <- load_ema(); d <- prepare(e); half <- function(x) mutate(x, arm = ifelse(arm == "CBWT", .5, -.5))
run <- function(label, data, fi = MAIN, ti = "x0:armCBWT", ta = "x0", lag2 = FALSE, outs = OUTCOMES) bind_rows(
  interaction_grid(data, outs, fi, ti, lag2) %>% mutate(effect = "difference"),
  interaction_grid(half(data), outs, fi, ta, lag2) %>% mutate(effect = "average")) %>% mutate(spec = label)
n_int <- e %>% filter(phase == "intervention") %>% count(code)
flag <- read_csv("tables/careless_responses_per_prompt.csv", show_col_types = FALSE) %>% filter(flag_longstring == 1) %>% select(code, date)
L <- list(
  run("Primary model", d),
  run("Two-day lag", d, y1 ~ y0 + x0 + xm * arm + base + (0 + xm | code), "xm:armCBWT", "xm", TRUE),
  run("Random intercept only", d, y1 ~ y0 + x0 * arm + base + (1 | code)),
  run("Random slopes for process and outcome", d, y1 ~ y0 + x0 * arm + base + (0 + x0 + y0 || code)),
  run("No baseline term", d %>% mutate(base = 0), y1 ~ y0 + x0 * arm + (0 + x0 | code)),
  run("Standardized within person", prepare(e, "z")),
  run("At least 30 prompts", d %>% filter(code %in% n_int$code[n_int$n >= 30])),
  run("Careless prompts removed", prepare(e %>% anti_join(flag, by = c("code", "date")))),
  run("Session-group intercept", d, y1 ~ y0 + x0 * arm + base + (1 | session_group) + (0 + x0 | code)),
  run("Outcome on the previous day added", d, y1 ~ y0 + ym + x0 * arm + base + (0 + x0 | code), lag2 = TRUE),
  run("Linear trend removed within person", detrend(d)),
  run("Day in the program added", add_day(d), y1 ~ y0 + x0 * arm + day_c + base + (0 + x0 + day_c || code)),
  run("Hedonic and cognitive items", d, outs = ITEMS_OUT))
att <- "data/private/attendance_ge4sessions.csv"
if (file.exists(att)) L <- c(L, list(run("At least four sessions", d %>% filter(code %in% read_csv(att, show_col_types = FALSE)$code))))
full <- bind_rows(L); write_csv(full, "tables/lagged_sensitivity_full.csv")
reverse <- function(d, label) bind_rows(lapply(OUTCOMES, function(Y) bind_rows(lapply(PROCESSES, function(X) {
  z <- pairs_of(d, X, Y) %>% filter(nxt, !is.na(base)); z$arm <- ifelse(z$arm == "CBWT", .5, -.5)
  bind_cols(tibble(outcome = Y, process = X), fit_term(MAIN, z, "x0")) })))) %>% mutate(p_fdr = p.adjust(p, "BH"), effect = "average", spec = label)
rev <- bind_rows(reverse(d, "Reverse direction"), reverse(detrend(d), "Reverse direction, linear trend removed"))
base <- full %>% filter(spec == "Primary model") %>% select(effect, outcome, process, b0 = b)
s <- bind_rows(full, rev) %>% left_join(base, by = c("effect", "outcome", "process")) %>% group_by(spec, effect) %>%
  summarise(n = max(n), pairs = max(pairs), sig_fdr = sum(p_fdr < .05), min_p_fdr = min(p_fdr), median_b = median(b), min_b = min(b), max_b = max(b),
            r_primary = if (all(is.na(b0)) || grepl("^Reverse", spec[1])) NA else cor(b, b0), singular = sum(singular), .groups = "drop")
write_csv(s, "tables/lagged_sensitivity.csv"); print(s %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40, width = 200)
