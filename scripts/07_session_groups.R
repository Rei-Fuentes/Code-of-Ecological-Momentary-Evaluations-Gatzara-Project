# =============================================================================
# 07_session_groups.R · How much do the session groups matter?
# =============================================================================
# What we do here
#   People chose a weekday, which formed three groups in each program. We describe each group and
#   estimate how much of the variance in daily ratings belongs to groups and to people:
#   value ~ arm + (1 | session group) + (1 | participant). With six groups this is descriptive.
#
# Input   data/processed/ema_analysis_ready.csv
# Output  tables/session_groups.csv, tables/session_group_variance.csv
# Reported in  Method; Limitations; Table S9
# =============================================================================
source("scripts/_lagged_functions.R")
x <- load_ema() %>% filter(phase == "intervention")
write_csv(x %>% group_by(session_group) %>% summarise(participants = n_distinct(code), ratings = n(), wellbeing_m = mean(global_wellbeing), wellbeing_sd = sd(global_wellbeing),
  regulation_m = mean(negative_emotion_regulation), regulation_sd = sd(negative_emotion_regulation)), "tables/session_groups.csv")
v <- bind_rows(lapply(VARS, function(k) { x$y <- x[[k]]; vc <- as.data.frame(VarCorr(lmer(y ~ arm + (1 | session_group) + (1 | code), x)))
  tibble(variable = k, group = vc$vcov[vc$grp == "session_group"] / sum(vc$vcov), participant = vc$vcov[vc$grp == "code"] / sum(vc$vcov)) }))
write_csv(v, "tables/session_group_variance.csv"); print(v)
