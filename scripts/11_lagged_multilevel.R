# =============================================================================
# 11_lagged_multilevel.R · Do processes predict next-day well-being, and does it depend on the program?
# =============================================================================
# What we do here
#   For each process and outcome we ask whether today's process predicts tomorrow's outcome over
#   and above today's outcome, and whether that link differs between programs:
#     Y(t+1) ~ Y(t) + X(t) * arm + baseline + (0 + X(t) | participant)
#   Ratings are person-centered and only consecutive days enter. X(t) varies in strength across
#   people through a random slope; leaving it out makes the standard errors of the interaction
#   too small. Twelve interactions (six processes, two outcomes) are corrected with the FDR.
#   The average link comes from the same model with the condition coded -0.5/0.5.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/lagged_multilevel.csv
# Reported in  Results, Research Question 1; Table 3
# =============================================================================
source("scripts/_lagged_functions.R")
d <- prepare(load_ema())
inter <- interaction_grid(d) %>% mutate(effect = "difference")
dd <- d %>% mutate(ac = ifelse(arm == "CBWT", .5, -.5))
avg <- interaction_grid(dd, formula = y1 ~ y0 + x0 * ac + base + (0 + x0 | code), term = "x0") %>% mutate(effect = "average")
cbt <- interaction_grid(d, term = "x0") %>% mutate(effect = "slope_cbt")
cbwt <- interaction_grid(d %>% mutate(arm = relevel(arm, "CBWT")), term = "x0") %>% mutate(effect = "slope_cbwt")
res <- bind_rows(inter, avg, cbwt, cbt); write_csv(res, "tables/lagged_multilevel.csv")
print(res %>% select(effect, outcome, process, b, lo, hi, p, p_fdr, n, pairs, singular) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 48, width = 200)
