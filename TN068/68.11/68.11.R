library(tidyverse)
library(rstatix)
library(ggpubr)

df <- read_csv("TN068/68.11/TN068.11_filtered.csv", name_repair = "universal")

# Trim outlier furthest from mean in SD > threshold, but only if the remaining wells agree (SD <= threshold)
threshold <- 0.5

is_outlier <- function(ct) {
  worst <- which.max(abs(ct - median(ct)))
  trim <- length(ct) >= 3 && sd(ct) > threshold && sd(ct[-worst]) <= threshold
  seq_along(ct) == worst & trim
}

df_flagged <- df |>
  filter(!is.na(CT)) |>
  mutate(outlier = is_outlier(CT), .by = c(Sample.Name, Target.Name, Task))

cat("\n== technical replicates dropped ==\n")
df_flagged |> filter(outlier) |> print(n = Inf)

# Collapse technical reps on the survivors
df <- df_flagged |>
  filter(!outlier) |>
  summarize(mean_ct = mean(CT), sd_ct = sd(CT), .by = c(Sample.Name, Target.Name, Task))

cat("\n== unresolved groups (kept untrimmed — review/re-run) ==\n")
df |> filter(sd_ct > threshold) |> print(n = Inf)

df <- df |> select(-sd_ct)

# dCT vs RNA18S1, ddCT vs mean uninduced dCT
targets <- c("ISG15", "MX1", "IFIT2")
timepoints <- c("uninduced", "24", "48", "72", "96")

df_dd <- df |>
  pivot_wider(names_from = Target.Name, values_from = mean_ct) |>
  mutate(
    Timepoint = factor(as.character(Sample.Name), levels = timepoints),
    across(all_of(targets), ~ .x - RNA18S1, .names = "dct_{col}")
  ) |>
  pivot_longer(starts_with("dct_"), names_to = "Target", values_to = "dct", names_prefix = "dct_") |>
  mutate(Target = factor(Target, levels = targets)) |>
  mutate(ddct = dct - mean(dct[Timepoint == "uninduced"], na.rm = TRUE), .by = Target) |>
  filter(!is.na(ddct))

print(df_dd |> select(Timepoint, Task, Target, dct, ddct) |> arrange(Target, Timepoint, Task), n = Inf)

# Stats on ddCT: ANOVA + Dunnett vs uninduced (Welch + Games-Howell if Levene fails)
cat("\n== assumption checks ==\n")
assumptions <- df_dd |>
  group_by(Target) |>
  group_modify(~ tibble(
    shapiro_p = shapiro.test(residuals(aov(ddct ~ Timepoint, data = .x)))$p.value,
    levene_p = levene_test(.x, ddct ~ Timepoint)$p
  ))
print(assumptions)

set.seed(42)
stats <- df_dd |>
  group_by(Target) |>
  group_modify(~ {
    lev_p <- levene_test(.x, ddct ~ Timepoint)$p
    if (lev_p < 0.05) {
      omni <- welch_anova_test(.x, ddct ~ Timepoint)
      post <- games_howell_test(.x, ddct ~ Timepoint) |>
        filter(group1 == "uninduced" | group2 == "uninduced") |>
        mutate(group2 = if_else(group2 == "uninduced", group1, group2), group1 = "uninduced")
      method <- "Welch ANOVA + Games-Howell"
    } else {
      omni <- anova_test(.x, ddct ~ Timepoint)
      post <- dunnett_test(.x, ddct ~ Timepoint, ref.group = "uninduced")
      method <- "ANOVA + Dunnett"
    }
    cat("\n--", as.character(.y$Target), ":", method, "--\n")
    print(omni)
    post |> select(group1, group2, p.adj, p.adj.signif) |> mutate(method = method)
  }) |>
  ungroup()

cat("\n== post-hoc vs uninduced ==\n")
print(stats, n = Inf)

# Fold change: back-transform mean ddCT, asymmetric SD bars
fc_summary <- df_dd |>
  summarize(mean_ddct = mean(ddct), sd_ddct = sd(ddct), .by = c(Target, Timepoint)) |>
  mutate(fc = 2^-mean_ddct, fc_lo = 2^-(mean_ddct + sd_ddct), fc_hi = 2^-(mean_ddct - sd_ddct))

pts <- df_dd |> mutate(fc = 2^-ddct)

stat_pos <- stats |>
  left_join(fc_summary |> summarize(ymax = max(fc_hi), .by = Target), by = "Target") |>
  mutate(y.position = ymax * 1.15)

p_fc <- fc_summary |>
  ggplot(aes(x = Timepoint, y = fc)) +
  geom_col(width = 0.7, alpha = 0.7, fill = "steelblue") +
  geom_errorbar(aes(ymin = fc_lo, ymax = fc_hi), width = 0.2) +
  geom_jitter(data = pts, width = 0.1, size = 1.5) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  stat_pvalue_manual(stat_pos, x = "group2", label = "p.adj.signif", hide.ns = TRUE) +
  facet_wrap(~Target, scales = "free_y") +
  labs(x = "Timepoint (h)", y = "Fold change vs uninduced (2^-ddCT)") +
  theme_minimal()
ggsave("TN068/68.11/68.11_foldchange_plot.png", p_fc, dpi = 300, height = 4, width = 9)
