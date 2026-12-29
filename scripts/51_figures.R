# =============================================================================
# 51_figures.R · Figures 2 and 3
# =============================================================================
# What we do here
#   Figure 2 shows the pooled person-specific links with next-day outcomes in each program and in
#   the whole sample. Figure 3 shows the temporal network of each program.
#
# Input   tables/person_meta.csv, tables/mlvar_cbwt.rds, tables/mlvar_cbt.rds
# Output  figures/Figure_2_person_specific_links.(png|pdf), figures/Figure_3_networks.(png|pdf)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(ggplot2); library(qgraph); library(mlVAR) })
dir.create("figures", showWarnings = FALSE)
lab <- c(gratitude = "Gratitude", positive_emotion_regulation = "Savoring", emotional_awareness = "Emotional awareness", self_compassion = "Self-compassion", compassion = "Compassion", cognitive_reappraisal = "Cognitive reappraisal")
m <- read_csv("tables/person_meta.csv", show_col_types = FALSE) %>% filter(lag == "one day")
long <- bind_rows(lapply(c(all = "Both programs", cbwt = "Contemplative", cbt = "CBT"), function(n) { k <- c("Both programs" = "all", Contemplative = "cbwt", CBT = "cbt")[[n]]
  m %>% transmute(outcome, process, group = n, b = .data[[paste0(k, "_b")]], lo = .data[[paste0(k, "_lo")]], hi = .data[[paste0(k, "_hi")]], pl = if (k == "all") all_pi_lo else NA_real_, ph = if (k == "all") all_pi_hi else NA_real_) })) %>%
  mutate(process = factor(lab[process], levels = rev(lab)), group = factor(group, levels = c("CBT", "Contemplative", "Both programs")),
         outcome = factor(outcome, levels = c("global_wellbeing", "negative_emotion_regulation"), labels = c("Next-day well-being", "Next-day regulation of negative emotion")))
pd <- position_dodge(width = .7)
p <- ggplot(long, aes(b, process, color = group, shape = group)) + geom_vline(xintercept = 0, color = "grey55", linetype = 2) +
  geom_linerange(aes(xmin = pl, xmax = ph), position = pd, linewidth = 2.6, alpha = .18, na.rm = TRUE) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = pd, linewidth = .6) + geom_point(position = pd, size = 2.3) + facet_wrap(~outcome) + coord_cartesian(xlim = c(-.18, .3)) +
  scale_color_manual(values = c("Both programs" = "black", Contemplative = "#0072B2", CBT = "#D55E00"), breaks = c("Both programs", "Contemplative", "CBT"), name = NULL) +
  scale_shape_manual(values = c("Both programs" = 18, Contemplative = 16, CBT = 17), breaks = c("Both programs", "Contemplative", "CBT"), name = NULL) +
  labs(x = "Pooled person-specific coefficient (scale points)", y = NULL) + theme_minimal(base_size = 11, base_family = "Helvetica") +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold"), axis.text = element_text(color = "black"), panel.spacing = unit(1.2, "lines"), plot.background = element_rect(fill = "white", color = NA))
ggsave("figures/Figure_2_person_specific_links.png", p, width = 7.5, height = 5, dpi = 600, bg = "white"); ggsave("figures/Figure_2_person_specific_links.pdf", p, width = 7.5, height = 5)
ab <- c("Happy", "Satisf.", "Aware", "Comp.", "Self-c.", "Savor", "Grat.", "Reg.", "Reap.")
draw <- function() { layout(matrix(1:2, 1)); par(family = "Helvetica", oma = c(0, 0, 2.2, 0))
  for (k in list(c("tables/mlvar_cbwt.rds", "Contemplative program (n = 57)"), c("tables/mlvar_cbt.rds", "CBT program (n = 50)"))) {
    M <- getNet(readRDS(k[1]), "temporal", nonsig = "hide"); qgraph(M, labels = ab, layout = "circle", minimum = .05, maximum = .35, posCol = "#0072B2", negCol = "#D55E00", negDashed = TRUE, fade = FALSE,
      vsize = 11, asize = 4, esize = 4, label.cex = .85, label.scale = FALSE, normalize = TRUE, color = ifelse(ab == "Grat.", "#F0E442", "white"), mar = c(9, 9, 9, 9)); mtext(k[2], side = 3, line = .4, outer = TRUE, at = if (grepl("cbwt", k[1])) .25 else .75, cex = .95, font = 2) } }
png("figures/Figure_3_networks.png", width = 4500, height = 2600, res = 600, bg = "white"); draw(); invisible(dev.off())
pdf("figures/Figure_3_networks.pdf", width = 7.5, height = 4.33); draw(); invisible(dev.off())
