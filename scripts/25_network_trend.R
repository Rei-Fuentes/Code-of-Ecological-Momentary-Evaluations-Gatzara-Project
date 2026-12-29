# =============================================================================
# 25_network_trend.R · Do the networks depend on the improvement during the programs?
# =============================================================================
# What we do here
#   Ratings rose during both programs, and items that rise together look connected. We subtract each
#   person's linear trend from every item, refit the two networks and count again.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/network_trend.csv
# Reported in  Results, Research Question 3; Supplement S6
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(mlVAR); library(parallel) })
vars <- c("hedonic_wellbeing", "cognitive_wellbeing", "emotional_awareness", "compassion", "self_compassion",
          "positive_emotion_regulation", "gratitude", "negative_emotion_regulation", "cognitive_reappraisal")
d <- read_csv("data/processed/ema_analysis_ready.csv", show_col_types = FALSE) %>% filter(phase == "intervention") %>%
  arrange(code, date) %>% group_by(code) %>% filter(n() >= 20) %>% mutate(day = as.numeric(date - min(date)))
dt <- d %>% mutate(across(all_of(vars), ~ if (sd(.x) > 0) resid(lm(.x ~ day)) + mean(.x) else .x)) %>% ungroup()
one <- function(a, x, trend) {
  m <- suppressWarnings(suppressMessages(mlVAR(as.data.frame(x[x$arm == a, ]), vars = vars, idvar = "code", lags = 1,
       temporal = "orthogonal", contemporaneous = "orthogonal", verbose = FALSE)))
  S <- getNet(m, "temporal", nonsig = "hide", verbose = FALSE); S[abs(S) < .05] <- 0
  F <- getNet(m, "temporal", nonsig = "show", verbose = FALSE); O <- F; diag(O) <- 0
  tibble(arm = a, trend = trend, connections = sum(S != 0), self_links = sum(diag(S) != 0), global_strength = sum(abs(F)),
         gratitude_rank = rank(-rowSums(abs(O)))[["gratitude"]])
}
J <- list(list("CBWT", ungroup(d), "kept"), list("CBT", ungroup(d), "kept"), list("CBWT", dt, "removed"), list("CBT", dt, "removed"))
r <- bind_rows(mclapply(J, function(j) do.call(one, j), mc.cores = min(4, as.integer(Sys.getenv("N_CORES", "1")))))
write_csv(r, "tables/network_trend.csv"); print(r)
