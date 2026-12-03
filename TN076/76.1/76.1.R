library(tidyverse)
library(readxl)
library(rstatix)
library(ggpubr)

# Read QuantStudio Results sheets (header row 47); noRT wells are QC only -> dropped
read_run <- function(path, infection) {
  read_excel(path, sheet = "Results", skip = 46, .name_repair = "universal") |>
    filter(!is.na(Sample.Name), !str_detect(Sample.Name, "noRT")) |>
    transmute(infection, Sample.Name, Target.Name, Task,
              CT = suppressWarnings(as.numeric(CT)))  # "Undetermined" -> NA
}

df <- bind_rows(
  read_run("TN076/76.1/TN076_1_mock.xlsx", "mock"),
  read_run("TN076/76.1/TN076_1_infected.xlsx", "infected")
)

# Technical-rep outliers, leave-one-out rule: if SD > threshold, drop a well only if
# exactly one leave-one-out subset has SD <= threshold (otherwise leave untrimmed)
threshold <- 0.5

is_outlier <- function(ct) {
  if (length(ct) < 3 || sd(ct) <= threshold) return(rep(FALSE, length(ct)))
  fixes <- map_lgl(seq_along(ct), \(i) sd(ct[-i]) <= threshold)
  if (sum(fixes) == 1) fixes else rep(FALSE, length(ct))
}

df_flagged <- df |>
  filter(!is.na(CT)) |>
  mutate(outlier = is_outlier(CT), .by = c(infection, Sample.Name, Target.Name, Task))

cat("\n== undetermined wells (excluded) ==\n")
df |> filter(is.na(CT)) |> print(n = Inf)

cat("\n== technical replicates dropped ==\n")
df_flagged |> filter(outlier) |> print(n = Inf)

# Collapse technical reps on the survivors
df_mean <- df_flagged |>
  filter(!outlier) |>
  summarize(mean_ct = mean(CT), sd_ct = sd(CT), n_wells = n(),
            .by = c(infection, Sample.Name, Target.Name, Task))

cat("\n== unresolved groups (kept untrimmed — review/re-run) ==\n")
df_mean |> filter(sd_ct > threshold) |> print(n = Inf)

# A single well, or two wells that disagree, can't be resolved -> NA so that bio rep drops out
df_mean <- df_mean |>
  mutate(mean_ct = if_else(n_wells == 1 | (n_wells == 2 & sd_ct > threshold), NA_real_, mean_ct))

cat("\n== unresolvable groups set to NA ==\n")
df_mean |> filter(is.na(mean_ct)) |> print(n = Inf)

# dCT vs RNA18S1; ddCT vs mean 0uM dCT within each infection status
doses <- c("0uM", "20uM", "35uM", "50uM")

df_dd <- df_mean |>
  select(-sd_ct, -n_wells) |>
  pivot_wider(names_from = Target.Name, values_from = mean_ct) |>
  filter(!is.na(RNA18S1), !is.na(DUSP11)) |>
  mutate(infection = factor(infection, levels = c("mock", "infected")),
         dose = factor(Sample.Name, levels = doses),
         dct = DUSP11 - RNA18S1) |>
  mutate(ddct = dct - mean(dct[dose == "0uM"]), .by = infection)

cat("\n== per-replicate dCT / ddCT ==\n")
df_dd |> select(infection, dose, Task, RNA18S1, DUSP11, dct, ddct) |> arrange(infection, dose, Task) |> print(n = Inf)

# Stats on ddCT, per infection status: ANOVA + Dunnett vs 0uM (Welch + Games-Howell if Levene fails)
cat("\n== assumption checks ==\n")
df_dd |>
  group_by(infection) |>
  group_modify(~ tibble(
    shapiro_p = shapiro.test(residuals(aov(ddct ~ dose, data = .x)))$p.value,
    levene_p = levene_test(.x, ddct ~ dose)$p
  )) |>
  print()

set.seed(42)
stats <- df_dd |>
  group_by(infection) |>
  group_modify(~ {
    lev_p <- levene_test(.x, ddct ~ dose)$p
    if (lev_p < 0.05) {
      omni <- welch_anova_test(.x, ddct ~ dose)
      post <- games_howell_test(.x, ddct ~ dose) |>
        filter(group1 == "0uM" | group2 == "0uM") |>
        mutate(group2 = if_else(group2 == "0uM", group1, group2), group1 = "0uM")
      method <- "Welch ANOVA + Games-Howell"
    } else {
      omni <- anova_test(.x, ddct ~ dose)
      post <- dunnett_test(.x, ddct ~ dose, ref.group = "0uM")
      method <- "ANOVA + Dunnett"
    }
    cat("\n--", as.character(.y$infection), ":", method, "--\n")
    print(omni)
    post |> select(group1, group2, p.adj, p.adj.signif) |> mutate(method = method)
  }) |>
  ungroup()

cat("\n== post-hoc vs 0uM ==\n")
print(stats, n = Inf)

# Fold change: back-transform mean ddCT, asymmetric SD bars
fc_summary <- df_dd |>
  summarize(mean_ddct = mean(ddct), sd_ddct = sd(ddct), n = n(), .by = c(infection, dose)) |>
  mutate(fc = 2^-mean_ddct, fc_lo = 2^-(mean_ddct + sd_ddct), fc_hi = 2^-(mean_ddct - sd_ddct))

cat("\n== fold change summary ==\n")
print(fc_summary |> arrange(infection, dose))

pts <- df_dd |> mutate(fc = 2^-ddct)

stat_pos <- stats |>
  left_join(fc_summary |> select(infection, group2 = dose, fc_hi), by = c("infection", "group2")) |>
  left_join(pts |> summarize(pt_max = max(fc), .by = c(infection, dose)) |> rename(group2 = dose),
            by = c("infection", "group2")) |>
  mutate(y.position = pmax(fc_hi, pt_max) * 1.08)

p_fc <- fc_summary |>
  ggplot(aes(x = dose, y = fc)) +
  geom_col(width = 0.7, alpha = 0.7, fill = "steelblue") +
  geom_errorbar(aes(ymin = fc_lo, ymax = fc_hi), width = 0.2) +
  geom_jitter(data = pts, width = 0.1, height = 0, size = 1.5) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  stat_pvalue_manual(stat_pos, x = "group2", label = "p.adj.signif", hide.ns = FALSE) +
  facet_wrap(~infection) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "DUSP11 expression during U0126 MEK inhibition",
       subtitle = "Normalized to RNA18S1; fold change vs 0 µM within each infection status",
       x = "", y = "Fold change vs 0 µM (2^-ddCT)",
       caption = "76.1") +
  theme_minimal()
ggsave("TN076/76.1/76.1_foldchange_plot.png", p_fc, dpi = 300, height = 4, width = 7)
