# =====================================================================
# CODE 2d - FIGURE OF THE 4 INDICATORS FOR RENNES (35238)
# Layout: 2 SPATIAL indicators on top, 2 DISTRIBUTIONAL ones below
# =====================================================================

library(arrow)
library(dplyr)
library(ggplot2)
library(spdep)
library(patchwork)

# ---------------------------------------------------------------------
# 0. PARAMETERS (identical to Code 2 / Code 2c)
# ---------------------------------------------------------------------
candidats <- c(
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    dirname(rstudioapi::getActiveDocumentContext()$path),
  getwd()
)
DOSSIER <- candidats[file.exists(file.path(candidats, "data_eco", "eco_dept_35.parquet"))][1]
if (is.na(DOSSIER)) DOSSIER <- getwd()

CODE_VILLE  <- "35238"
DIST_VOISIN <- 285
K_KNN       <- 4
NSIM        <- 499
SEUIL_RICHE <- 0.75

set.seed(2025)

# ---------------------------------------------------------------------
# 1. DATA: 200m grid cells of Rennes
# ---------------------------------------------------------------------
rennes <- read_parquet(file.path(DOSSIER, "data_eco", "eco_dept_35.parquet")) %>%
  filter(substr(as.character(lcog_geo), 1, 5) == CODE_VILLE) %>%
  filter(is.finite(revenu_moyen), is.finite(ind), ind > 0,
         !is.na(x_l93), !is.na(y_l93)) %>%
  mutate(revenu_moyen = as.numeric(revenu_moyen),
         ind = as.numeric(ind))

stopifnot(nrow(rennes) >= 30)
coords <- cbind(rennes$x_l93, rennes$y_l93)

# Thème commun compact pour éviter les superpositions
theme_compact <- theme(
  plot.title    = element_text(face = "bold", size = 10, margin = margin(b = 2)),
  plot.subtitle = element_text(size = 8.5, color = "grey30", margin = margin(b = 5)),
  plot.margin   = margin(6, 8, 6, 8)
)

# ---------------------------------------------------------------------
# 2. SPATIAL INDICATOR 1: MORAN'S I
# ---------------------------------------------------------------------
nb <- dnearneigh(coords, d1 = 0, d2 = DIST_VOISIN)
card0 <- card(nb)
if (any(card0 == 0)) {
  kk   <- min(K_KNN, nrow(coords) - 1)
  knnb <- as.list(knn2nb(knearneigh(coords, k = kk)))
  nbl  <- as.list(nb)
  for (j in which(card0 == 0)) nbl[[j]] <- knnb[[j]]
  nb <- structure(nbl, class = "nb",
                  region.id = attr(nb, "region.id"), sym = attr(nb, "sym"))
}
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

mi <- moran.mc(rennes$revenu_moyen, lw, nsim = NSIM, zero.policy = TRUE)
moran_I <- unname(mi$statistic)
moran_p <- mi$p.value

z    <- as.numeric(scale(rennes$revenu_moyen))
wz   <- lag.listw(lw, z, zero.policy = TRUE) # Corrigé (était 'nwz')
quad <- ifelse(wz >= 0,
               ifelse(z >= 0, "HH", "LH"),
               ifelse(z >= 0, "HL", "LL"))
rennes$quadrant <- factor(quad, levels = c("HH", "LL", "HL", "LH"))

p_moran <- ggplot(rennes, aes(x = x_l93, y = y_l93, fill = quadrant)) +
  geom_tile(width = 200, height = 200, color = NA) +
  scale_fill_manual(
    values = c("HH" = "#d7301f", "LL" = "#225ea8", "HL" = "#fcbba1", "LH" = "#c6dbef"),
    labels = c("HH" = "HH (rich)", "LL" = "LL (poor)", "HL" = "HL", "LH" = "LH")
  ) +
  coord_equal() +
  labs(title = "Moran's I",
       subtitle = sprintf("I = %.3f — 285m + kNN(%d)", moran_I, K_KNN),
       fill = NULL) +
  theme_void() +
  theme_compact +
  theme(
    legend.position   = "bottom",
    legend.text       = element_text(size = 8),
    legend.key.size   = unit(0.35, "cm"),
    legend.margin     = margin(t = 2, b = 0)
  )

# ---------------------------------------------------------------------
# 3. SPATIAL INDICATOR 2: EXPOSURE Pxx
# ---------------------------------------------------------------------
nb_expo <- dnearneigh(coords, d1 = 0, d2 = DIST_VOISIN)

seuil       <- quantile(rennes$revenu_moyen, SEUIL_RICHE, na.rm = TRUE)
pop_riche   <- ifelse(rennes$revenu_moyen >= seuil, rennes$ind, 0)
total_riche <- sum(pop_riche)

prop_riche_voisin <- sapply(seq_along(nb_expo), function(i) {
  voisins <- c(i, nb_expo[[i]])
  sum(pop_riche[voisins]) / sum(rennes$ind[voisins])
})
rennes$prop_riche_voisin <- prop_riche_voisin
rennes$riche <- rennes$revenu_moyen >= seuil

Pxx <- sum((pop_riche / total_riche) * prop_riche_voisin, na.rm = TRUE)

p_expo <- ggplot(rennes, aes(x = x_l93, y = y_l93)) +
  geom_tile(data = filter(rennes, !riche), fill = "grey88",
            width = 200, height = 200, color = NA) +
  geom_tile(data = filter(rennes, riche), aes(fill = prop_riche_voisin),
            width = 200, height = 200, color = NA) +
  scale_fill_gradient(
    low = "#fee0d2", high = "#a50f15", limits = c(0, 1),
    name = "Rich share:",
    guide = guide_colorbar(barwidth = 7, barheight = 0.4, title.vjust = 0.8)
  ) +
  coord_equal() +
  labs(title = "Exposure to the rich Pxx",
       subtitle = sprintf("Pxx = %.3f — top 25%% income, closed 285m", Pxx)) +
  theme_void() +
  theme_compact +
  theme(
    legend.position = "bottom",
    legend.title    = element_text(size = 8),
    legend.text     = element_text(size = 7.5),
    legend.margin   = margin(t = 2, b = 0)
  )

# ---------------------------------------------------------------------
# 4. DISTRIBUTIONAL INDICATORS: THEIL + SKEWNESS
# ---------------------------------------------------------------------
weighted_median <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  if (length(x) == 0) return(NA_real_)
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= 0.5)[1]]
}

weighted_theil <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & x > 0 & w > 0
  x <- x[ok]; w <- w[ok]
  if (length(x) < 2) return(NA_real_)
  w <- w / sum(w)
  rel <- x / sum(w * x)
  sum(w * rel * log(rel))
}

# --- 4a. Theil T + weighted Lorenz curve ---
T <- weighted_theil(rennes$revenu_moyen, rennes$ind)

o <- order(rennes$revenu_moyen)
lorenz <- data.frame(
  pop_cum = cumsum(rennes$ind[o]) / sum(rennes$ind),
  rev_cum = cumsum(rennes$ind[o] * rennes$revenu_moyen[o]) / sum(rennes$ind * rennes$revenu_moyen)
)

p_theil <- ggplot(lorenz, aes(x = pop_cum, y = rev_cum)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(color = "#225ea8", linewidth = 1) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Theil T",
       subtitle = sprintf("T = %.4f — overall income dispersion", T),
       x = "Cumulative share of population", y = "Cumulative share of income") +
  theme_minimal(base_size = 9) +
  theme_compact +
  theme(axis.title = element_text(size = 8.5))

# --- 4b. Skewness W = |mean - median| / SD ---
moy  <- sum(rennes$revenu_moyen * rennes$ind) / sum(rennes$ind)
med  <- weighted_median(rennes$revenu_moyen, rennes$ind)
sd_p <- sqrt(sum(rennes$ind * (rennes$revenu_moyen - moy)^2) / sum(rennes$ind))
W    <- abs(moy - med) / sd_p

# Positionnement automatique des étiquettes pour éviter qu'elles se croisent
moy_a_droite <- moy >= med

p_skew <- ggplot(rennes, aes(x = revenu_moyen, weight = ind)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "#74c476", color = "white", alpha = 0.85) +
  geom_density(color = "#00441b", linewidth = 0.9) +
  geom_vline(xintercept = moy, color = "#d7301f", linetype = "dashed", linewidth = 0.9) +
  geom_vline(xintercept = med, color = "#225ea8", linetype = "dotdash", linewidth = 0.9) +
  annotate("text", x = moy, y = Inf, label = sprintf("mean = %.0f €", moy),
           hjust = ifelse(moy_a_droite, -0.08, 1.08), vjust = 1.4,
           color = "#d7301f", size = 2.8, fontface = "bold") +
  annotate("text", x = med, y = Inf, label = sprintf("median = %.0f €", med),
           hjust = ifelse(moy_a_droite, 1.08, -0.08), vjust = 1.4,
           color = "#225ea8", size = 2.8, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) + # Marge en haut pour le texte
  labs(title = "Skewness W",
       subtitle = sprintf("W = %.3f — asymmetry of income distribution", W),
       x = "Mean income per grid cell (€)", y = "Density (weighted)") +
  theme_minimal(base_size = 9) +
  theme_compact +
  theme(axis.title = element_text(size = 8.5))

# ---------------------------------------------------------------------
# 5. ASSEMBLY: 2 SPATIAL ON TOP, 2 DISTRIBUTIONAL BELOW
# ---------------------------------------------------------------------
fig <- (p_moran + p_expo) / (p_theil + p_skew) +
  plot_layout(heights = c(1.05, 0.85)) +
  plot_annotation(
    title = "Rennes : spatial vs. distributional inequality indicators",
    subtitle = sprintf("%d Filosofi 200m grid cells", nrow(rennes)),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 12, margin = margin(b = 2)),
      plot.subtitle = element_text(size = 9.5, color = "grey30", margin = margin(b = 6)),
      plot.margin   = margin(8, 8, 8, 8)
    )
  )

print(fig)

ggsave(file.path(DOSSIER, "fig_rennes_4_indicateurs.png"),
       fig, width = 12, height = 9.5, dpi = 200, bg = "white")

print(sprintf("Moran I = %.4f (p = %.4f) | Pxx = %.4f | Theil T = %.4f | Skewness W = %.4f",
              moran_I, moran_p, Pxx, T, W))