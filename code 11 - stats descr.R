## ============================================================
##  Descriptive statistics — figures  (data: d_mod, N = 925 cities)
##  English labels · FULL count distributions (no capping)
## ============================================================
library(tidyverse)
dir.create("figures", showWarnings = FALSE)

vars_m4 <- c("z_theil", "z_moran", "z_exposition_riches", "z_polarisation",
             "log_pop", "log_rev", "taux_pauv_commune",
             "nb_colleges_publics", "dist_college_public_km",
             "nb_prives_5km_autres")

lab <- c(z_theil = "Theil T (z)",
         z_moran = "Moran I (z)",
         z_exposition_riches = "Exposure Pxx (z)",
         z_polarisation = "Polarization W (z)",
         log_pop = "log population",
         log_rev = "log mean income",
         taux_pauv_commune = "Poverty rate (%)",
         nb_colleges_publics = "Public collèges",
         dist_college_public_km = "Dist. to public collège (km)",
         nb_prives_5km_autres = "Private collèges < 5 km, other cities")

N <- nrow(d_mod)

## ---- helper: full integer count distribution (no capping at 5+) ----
plot_count_distrib <- function(data, var, x_lab, fill = "#2c7fb8") {
  v     <- data[[var]]
  moy   <- mean(v, na.rm = TRUE); var_v <- var(v, na.rm = TRUE)
  ratio <- var_v / moy; n0 <- sum(v == 0, na.rm = TRUE)
  n     <- sum(!is.na(v)); vmax <- max(v, na.rm = TRUE)
  distrib <- data %>% filter(!is.na(.data[[var]])) %>%
    count(n = .data[[var]], name = "nb")
  ggplot(distrib, aes(x = n, y = nb)) +
    geom_col(fill = fill, width = 0.8) +
    geom_vline(xintercept = moy, linetype = "dashed", color = "#B4562A", linewidth = 0.6) +
    annotate("text", x = moy + vmax * 0.015, y = max(distrib$nb), vjust = 1,
             label = sprintf("Mean = %.2f", moy), color = "#B4562A",
             hjust = 0, fontface = "bold") +
    annotate("text", x = vmax * 0.98, y = max(distrib$nb), vjust = 1, hjust = 1,
             lineheight = 1.1,
             label = sprintf("Variance = %.2f\nVar / Mean = %.2f\n%.1f%% of zeros\nmax = %d",
                             var_v, ratio, 100 * n0 / n, vmax)) +
    scale_x_continuous(breaks = seq(0, vmax, by = 10)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +  # headroom at top
    labs(x = x_lab, y = "Number of cities",
         subtitle = sprintf("N = %d cities · full distribution (no capping)", n)) +
    theme_classic(base_size = 13)
}

## ---- Fig 1: distribution of y = PRIVATE collèges (full, 0..103) ----
fig1 <- plot_count_distrib(d_mod, "y", "Number of private collèges per city")
ggsave("figures/fig1_distrib_private.png", fig1, width = 9, height = 5, dpi = 300)

## ---- Fig 1b: distribution of PUBLIC collèges (full, 0..127) ----
fig1b <- plot_count_distrib(d_mod, "nb_colleges_publics",
                            "Number of public collèges per city", fill = "#6a994e")
ggsave("figures/fig1b_distrib_public.png", fig1b, width = 9, height = 5, dpi = 300)

## ---- Fig 1c/1d: same distributions on a log1p scale (to see the tail) ----
plot_log_dens <- function(data, var, x_lab, fill = "#2c7fb8") {
  ggplot(data, aes(x = .data[[var]])) +
    geom_histogram(aes(y = after_stat(density)), bins = 40, fill = fill, color = "white") +
    scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 25, 50, 100, 127)) +
    labs(x = paste0(x_lab, " (log1p scale)"), y = "Density",
         title = "Same distribution on a log1p scale — the tail dominates the linear one") +
    theme_classic(base_size = 13)
}
ggsave("figures/fig1c_private_log.png",
       plot_log_dens(d_mod, "y", "Number of private collèges per city"),
       width = 8, height = 5, dpi = 300)
ggsave("figures/fig1d_public_log.png",
       plot_log_dens(d_mod, "nb_colleges_publics", "Number of public collèges per city",
                     fill = "#6a994e"),
       width = 8, height = 5, dpi = 300)

## ---- Fig 1e: private AND public distributions on the same plot (counts) ----
df_both <- d_mod %>%
  select(y, nb_colleges_publics) %>%
  pivot_longer(everything(), names_to = "type", values_to = "k") %>%
  mutate(type = ifelse(type == "y", "Private collèges", "Public collèges")) %>%
  filter(!is.na(k)) %>%
  count(type, k, name = "nb")

cols <- c("Private collèges" = "#2c7fb8", "Public collèges" = "#6a994e")  # blue / green

# per-distribution stats for the top-right annotation (weighted by city counts)
stats_both <- df_both %>% group_by(type) %>%
  summarise(n = sum(nb), m = sum(k * nb) / n, v = sum((k - m)^2 * nb) / n,
            vmax = max(k), .groups = "drop") %>%
  mutate(label = sprintf("%s: mean = %.2f, var = %.2f, max = %d", type, m, v, vmax))

ymax    <- max(df_both$nb)
lab_pos <- stats_both %>%
  mutate(x = 130,
         y = ymax * (1 - 0.14 * (match(type, names(cols)) - 1)))  # stacked lines, top-right

fig1e <- ggplot(df_both, aes(x = k, y = nb, fill = type)) +
  geom_col(position = "dodge", width = 0.9, alpha = 0.9) +
  geom_vline(data = stats_both, aes(xintercept = m, color = type),
             linetype = "dashed", linewidth = 0.7) +
  geom_text(data = lab_pos, aes(x = x, y = y, label = label, color = type),
            hjust = 1, vjust = 1, fontface = "bold", size = 3.6, show.legend = FALSE) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols) +
  scale_x_continuous(breaks = seq(0, 130, by = 20)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +   # headroom for the 2 text lines
  labs(x = "Number of collèges per city", y = "Number of cities",
       fill = NULL, color = NULL,
       title = "Private vs public collèges per city (N = 925, full distributions)") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top")
ggsave("figures/fig1e_both_distrib.png", fig1e, width = 10, height = 5.5, dpi = 300)


## ---- Fig 2: histograms of the four indices (raw units) ----
raw4 <- c(theil_revenu = "Theil T", moran_I_rev = "Moran I",
          exposition_riches = "Exposure Pxx", polarisation = "Polarization W")

df_idx <- d_mod %>% select(all_of(names(raw4))) %>%
  pivot_longer(everything(), names_to = "index", values_to = "value") %>%
  mutate(index = factor(raw4[index], levels = unname(raw4)))

fig2 <- ggplot(df_idx, aes(x = value)) +
  geom_histogram(bins = 40, fill = "#2c7fb8", color = "white") +
  geom_vline(data = df_idx %>% group_by(index) %>% summarise(m = mean(value)),
             aes(xintercept = m), linetype = "dashed", color = "#B4562A") +
  facet_wrap(~ index, scales = "free", ncol = 2) +
  labs(x = NULL, y = "Number of cities",
       title = "The four segregation indices (raw units, N = 925)") +
  theme_classic(base_size = 12)
ggsave("figures/fig2_indices.png", fig2, width = 9, height = 7, dpi = 300)

## ---- Fig 3: correlation matrix of the M4 variables (ggplot only) ----
cm  <- cor(d_mod[, vars_m4], use = "complete.obs")
tst <- cm * sqrt((N - 2) / (1 - cm^2))
pm  <- 2 * pt(-abs(tst), df = N - 2)

to_long <- function(M, val) as.data.frame(M) %>% rownames_to_column("v1") %>%
  pivot_longer(-v1, names_to = "v2", values_to = val)

cor_df <- to_long(cm, "r") %>% left_join(to_long(pm, "p"), by = c("v1", "v2")) %>%
  mutate(star = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ ""),
         v1 = factor(lab[v1], levels = unname(lab[vars_m4])),
         v2 = factor(lab[v2], levels = unname(lab[vars_m4])))

fig3 <- cor_df %>% filter(as.integer(v1) <= as.integer(v2)) %>%
  ggplot(aes(x = v2, y = v1, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f%s", r, star)), size = 3.1) +
  scale_fill_gradient2(low = "#B4562A", mid = "white", high = "#2c7fb8",
                       limits = c(-1, 1), midpoint = 0, name = "r") +
  scale_x_discrete(position = "top") +
  labs(title = sprintf("Correlation matrix of the M4 variables (N = %d)", N),
       subtitle = "* p<0.05  ** p<0.01  *** p<0.001", x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 0))
ggsave("figures/fig3_corr_M4.png", fig3, width = 10, height = 8, dpi = 300)

## ---- Fig 3b: zoom on the block of the four z indices ----
vars_z <- c("z_theil", "z_moran", "z_exposition_riches", "z_polarisation")
cor_z <- to_long(cor(d_mod[, vars_z], use = "complete.obs"), "r") %>%
  mutate(v1 = factor(lab[v1], levels = unname(lab[vars_z])),
         v2 = factor(lab[v2], levels = unname(lab[vars_z])))
fig3b <- cor_z %>% filter(as.integer(v1) <= as.integer(v2)) %>%
  ggplot(aes(x = v2, y = v1, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 4) +
  scale_fill_gradient2(low = "#B4562A", mid = "white", high = "#2c7fb8",
                       limits = c(-1, 1), name = "r") +
  scale_x_discrete(position = "top") +
  labs(title = "Zoom: correlations between the four segregation indices (z-scores)",
       x = NULL, y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 0))
ggsave("figures/fig3b_corr_z.png", fig3b, width = 6.5, height = 5.5, dpi = 300)

## ---- Fig 4: y vs each segregation index (sqrt scale) ----
df_sc <- d_mod %>% select(y, all_of(vars_z)) %>%
  pivot_longer(-y, names_to = "var", values_to = "z") %>%
  mutate(var = factor(lab[var], levels = unname(lab[vars_z])))

fig4 <- ggplot(df_sc, aes(x = z, y = y)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "loess", color = "#B4562A") +
  scale_y_sqrt() +
  facet_wrap(~ var, ncol = 2) +
  labs(x = "Index (z-score)", y = "Number of private collèges (sqrt scale)",
       title = "y vs the four segregation indices") +
  theme_classic(base_size = 12)
ggsave("figures/fig4_y_vs_z.png", fig4, width = 9, height = 8, dpi = 300)

## ---- Fig 5 (optional): pairs plot of the four z indices ----
# library(GGally)
# ggsave("figures/fig5_ggpairs_z.png",
#        ggpairs(d_mod, columns = vars_z, columnLabels = lab[vars_z],
#                upper = list(continuous = wrap("cor", size = 4)),
#                lower = list(continuous = wrap("points", alpha = 0.3))),
#        width = 9, height = 9, dpi = 300)

## ---- Fig 6 (optional): mean y by region-academy ----
fig6 <- d_mod %>% group_by(region_acad) %>%
  summarise(n = n(), y_mean = mean(y), .groups = "drop") %>%
  ggplot(aes(x = reorder(region_acad, y_mean), y = y_mean)) +
  geom_col(fill = "#2c7fb8") +
  geom_text(aes(label = sprintf("%.1f (n=%d)", y_mean, n)), hjust = -0.15, size = 3) +
  coord_flip() +
  labs(x = NULL, y = "Mean number of private collèges per city",
       title = "Motivates the region-academy fixed effects (M4)") +
  theme_classic(base_size = 11)
ggsave("figures/fig6_y_by_region.png", fig6, width = 8, height = 6, dpi = 300)