# =============================================================================
# 15_specificity.R · Are links stronger for the processes that a program teaches?
# =============================================================================
# What we do here
#   Twelve separate interactions are a weak test of one idea, so we reduce it to a single contrast:
#   the mean difference between programs (contemplative minus CBT) in the five processes that the
#   contemplative program teaches, minus the same difference in reappraisal, which CBT teaches.
#   Positive values mean specificity. We added this contrast after seeing the results, and we
#   repeat it under every specification of script 12.
#   We also ask whether the processes are linked to both outcomes to the same degree, and whether
#   gratitude stands out from the other five. We looked at gratitude because its coefficient was the
#   largest, so we compare its advantage with the one that the largest of six equal links would show
#   by chance (p_largest): the bootstrap estimates, centered on the observed ones, give that null.
#   How: each model is fitted once with lmer. With its variance components held fixed, the fixed
#   effects are generalized least squares, and every participant adds one matrix to the solution.
#   Shuffling the condition (p values) or resampling participants within condition (intervals) is
#   then a matter of adding matrices, which makes 10,000 iterations possible in seconds.
#
# Input   data/processed/ema_analysis_ready.csv, tables/careless_responses_per_prompt.csv,
#         data/private/attendance_ge4sessions.csv (optional)
# Output  tables/specificity_contrast.csv, tables/link_contrasts.csv
# Reported in  Results, Research Question 1; Table S14
# =============================================================================
source("scripts/_lagged_functions.R"); library(parallel)
B <- as.integer(Sys.getenv("B", "10000")); cores <- as.integer(Sys.getenv("N_CORES", "1"))
REAP <- "cognitive_reappraisal"; TAUGHT <- setdiff(PROCESSES, REAP)          # taught in the contemplative program
e <- load_ema(); d <- prepare(e); dz <- prepare(e, "z")

# cov: extra fixed covariates; re: columns with a random effect (independent). x is the process.
parts <- function(d, Y, X, two = FALSE, cov = character(), re = "x") {
  z <- pairs_of(d, Y, X) %>% filter(nxt, !is.na(base), !is.na(x0), !is.na(y0), !is.na(y1))
  if (two) z <- filter(z, prev, !is.na(xm)); if ("ym" %in% cov) z <- filter(z, prev, !is.na(ym), !is.na(xm))
  z <- z %>% mutate(a = ifelse(arm == "CBWT", .5, -.5), x = if (two) xm else x0, one = 1)
  if (two) cov <- c(cov, "x0")
  f <- reformulate(c("y0", "x * a", "base"[any(z$base != 0)], cov, sprintf("(0 + %s | code)", re)), "y1")
  m <- suppressMessages(suppressWarnings(lmer(f, z, control = lmerControl(optimizer = "bobyqa"))))
  vc <- as.data.frame(VarCorr(m)); s2 <- sigma(m)^2; G <- vc$vcov[match(re, vc$var1)]
  XN <- c("one", "y0", "x", "base"[any(z$base != 0)], cov)
  one <- function(q, a) {
    F <- cbind(as.matrix(q[XN]), a, q$x * a); Z <- as.matrix(q[re])
    Vi <- function(M) M / s2 - Z %*% solve(diag(1 / pmax(G, 1e-12), length(G)) + crossprod(Z) / s2, crossprod(Z, M) / s2) / s2
    list(A = crossprod(F, Vi(F)), b = crossprod(F, Vi(cbind(q$y1))))
  }
  S <- split(as.data.frame(z), z$code); g <- function(a) { r <- lapply(S, one, a = a); list(A = sapply(r, `[[`, "A"), b = sapply(r, function(v) v$b)) }
  list(ids = names(S), arm = sapply(S, function(q) as.character(q$arm[1])), cw = g(.5), cb = g(-.5), pairs = nrow(z), ref = fixef(m)[c("x", "x:a")])
}
# Average link and difference between programs, given each person's condition and weight
est <- function(P, isW, w) { u <- w * isW; v <- w * !isW; b <- P$cw$b %*% u + P$cb$b %*% v; k <- length(b)
  solve(matrix(P$cw$A %*% u + P$cb$A %*% v, k), b)[c(3, k)] }
common <- function(L) { ids <- Reduce(intersect, lapply(L, `[[`, "ids"))
  lapply(L, function(q) { j <- match(ids, q$ids); q$arm <- q$arm[j]; for (h in c("cw", "cb")) { q[[h]]$A <- q[[h]]$A[, j]; q[[h]]$b <- q[[h]]$b[, j] }; q }) }
boot_w <- function(isW) tabulate(c(sample(which(isW), replace = TRUE), sample(which(!isW), replace = TRUE)), length(isW))
grid_of <- function(d, outs, ...) { g <- expand_grid(p = PROCESSES, o = outs); setNames(Map(function(o, p) parts(d, o, p, ...), g$o, g$p), paste(g$o, g$p)) }

specificity <- function(label, d, outs = OUTCOMES, ...) {
  L0 <- grid_of(d, outs, ...); L <- common(L0); isW <- unname(L[[1]]$arm == "CBWT"); n <- length(isW)
  ct <- function(isW, w) { D <- matrix(sapply(L, function(q) est(q, isW, w)[2]), ncol = length(outs), byrow = TRUE, dimnames = list(PROCESSES, outs))
    v <- colMeans(D[TAUGHT, , drop = FALSE]) - D[REAP, ]; c(v, mean(v), mean(D[TAUGHT, ]), mean(D[REAP, ])) }
  o <- ct(isW, rep(1, n)); set.seed(SEED)
  pm <- replicate(B, ct(sample(isW), rep(1, n))); bt <- replicate(B, ct(isW, boot_w(isW)))
  tibble(spec = label, n = n, pairs = max(sapply(L0, `[[`, "pairs")), outcome = c(outs, "both", "taught in contemplative", "reappraisal"), estimate = o,
         lo = apply(bt, 1, quantile, .025), hi = apply(bt, 1, quantile, .975), p_perm = (1 + rowSums(abs(pm) >= abs(o))) / (B + 1), B = B,
         max_error_vs_lmer = max(abs(sapply(L0, function(q) est(q, unname(q$arm == "CBWT"), rep(1, length(q$ids))) - q$ref))))
}
n_int <- e %>% filter(phase == "intervention") %>% count(code)
flag <- read_csv("tables/careless_responses_per_prompt.csv", show_col_types = FALSE) %>% filter(flag_longstring == 1) %>% select(code, date)
J <- list(
  function() specificity("Primary model", d),
  function() specificity("Two-day lag", d, two = TRUE),
  function() specificity("Random intercept only", d, re = "one"),
  function() specificity("Random slopes for process and outcome", d, re = c("x", "y0")),
  function() specificity("No baseline term", d %>% mutate(across(ends_with("_base"), ~ ifelse(is.na(.x), NA, 0)))),
  function() specificity("Standardized within person", dz),
  function() specificity("At least 30 prompts", d %>% filter(code %in% n_int$code[n_int$n >= 30])),
  function() specificity("Careless prompts removed", prepare(e %>% anti_join(flag, by = c("code", "date")))),
  function() specificity("Outcome on the previous day added", d, cov = "ym"),
  function() specificity("Linear trend removed within person", detrend(d)),
  function() specificity("Day in the program added", add_day(d), cov = "day_c", re = c("x", "day_c")),
  function() specificity("Hedonic and cognitive items", d, outs = ITEMS_OUT))
att <- "data/private/attendance_ge4sessions.csv"
if (file.exists(att)) J <- c(J, function() specificity("At least four sessions", d %>% filter(code %in% read_csv(att, show_col_types = FALSE)$code)))

# Both outcomes to the same degree? Does gratitude stand out?
links <- function(label, d) {
  L <- common(grid_of(d, OUTCOMES)); isW <- unname(L[[1]]$arm == "CBWT"); n <- length(isW)
  ct <- function(w) { A <- matrix(sapply(L, function(q) est(q, isW, w)[1]), ncol = 2, byrow = TRUE, dimnames = list(PROCESSES, OUTCOMES)); W <- A[, 1]
    c(mean(W), mean(A[, 2]), mean(W) - mean(A[, 2]), W[["gratitude"]] - mean(W[names(W) != "gratitude"])) }
  o <- ct(rep(1, n)); set.seed(SEED); bt <- replicate(B, ct(boot_w(isW)))
  wb <- function(w) sapply(L[paste("global_wellbeing", PROCESSES)], function(q) est(q, isW, w)[1])
  gap <- function(v) max(v) - mean(v[-which.max(v)])
  ow <- wb(rep(1, n)); set.seed(SEED); nul <- apply(replicate(B, wb(boot_w(isW))) - ow, 2, gap)
  tibble(scale = label, n = n, contrast = c("mean link, well-being", "mean link, regulation", "well-being minus regulation", "gratitude minus the other five, well-being"),
         estimate = o, lo = apply(bt, 1, quantile, .025), hi = apply(bt, 1, quantile, .975),
         p_largest = c(NA, NA, NA, (1 + sum(nul >= gap(ow))) / (B + 1)), B = B)
}
J <- c(J, function() links("raw", d), function() links("standardized", dz), function() links("linear trend removed", detrend(d)))
R <- mclapply(J, function(f) f(), mc.cores = cores, mc.preschedule = FALSE)
bad <- sapply(R, inherits, "try-error"); if (any(bad)) stop(R[bad][[1]])
is_link <- sapply(R, function(r) "scale" %in% names(r))
write_csv(bind_rows(R[!is_link]), "tables/specificity_contrast.csv"); write_csv(bind_rows(R[is_link]), "tables/link_contrasts.csv")
print(as.data.frame(bind_rows(R[!is_link]) %>% select(-B) %>% mutate(across(where(is.numeric), ~ signif(round(.x, 4), 3)))))
print(as.data.frame(bind_rows(R[is_link]) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
