# =====================================================================
# CODE 2d - 3 INDICATEURS DE SÉGRÉGATION SPATIALE POUR RENNES (35238)
# Mise en page : 2 graphiques en haut, 1 en bas (patchwork)
#
#   Haut gauche  : Moran's I   -> carte des quadrants LISA (Code 2)
#   Haut droite  : Exposition Pxx -> carreaux riches colorés selon la
#                  part de riches dans leur voisinage (Code 2c)
#   Bas          : Polarisation Wolfson W -> distribution pondérée
#                  des revenus des carreaux (Code 2c)
#
# Calculs strictement identiques à :
#   - Code 2  : voisinage_commune() (dnearneigh 285m + kNN K_KNN=4),
#               moran.mc(nsim=499, seed 2025), quadrants au signe de z/lag
#   - Code 2c : exposition_riches_spatial() (dnearneigh 285m SANS kNN,
#               voisinage fermé, seuil top 25%), indice_polarisation()
#
# Entrée  : data_eco/eco_dept_35.parquet (carreaux Filosofi 200m)
# Sortie  : fig_rennes_3_indicateurs.png
# =====================================================================

library(arrow)
library(dplyr)
library(ggplot2)
library(spdep)
library(patchwork)

# ---------------------------------------------------------------------
# 0. PARAMÈTRES (identiques au Code 2 / Code 2c)
# ---------------------------------------------------------------------
# Dossier du projet : on prend le dossier du script s'il contient
# data_eco/, sinon le dossier courant (utile en ligne de commande).
candidats <- c(
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    dirname(rstudioapi::getActiveDocumentContext()$path),
  getwd()
)
DOSSIER <- candidats[file.exists(file.path(candidats, "data_eco", "eco_dept_35.parquet"))][1]
if (is.na(DOSSIER)) DOSSIER <- getwd()

CODE_VILLE  <- "35238"   # Rennes (code INSEE de la commune ; 35001 n'existe pas)
DIST_VOISIN <- 285       # m : couvre les 8 voisins d'un carreau 200m
K_KNN       <- 4         # voisins kNN pour carreaux isolés (Code 2)
NSIM        <- 499       # permutations pour le Moran global (Code 2)
SEUIL_RICHE <- 0.75      # top 25% du revenu communal = "riche" (Code 2c)

set.seed(2025)

# ---------------------------------------------------------------------
# 1. DONNÉES : carreaux 200m de Rennes
# ---------------------------------------------------------------------
rennes <- read_parquet(file.path(DOSSIER, "data_eco", "eco_dept_35.parquet")) %>%
  filter(substr(as.character(lcog_geo), 1, 5) == CODE_VILLE) %>%
  filter(is.finite(revenu_moyen), is.finite(ind), ind > 0,
         !is.na(x_l93), !is.na(y_l93)) %>%
  mutate(revenu_moyen = as.numeric(revenu_moyen),
         ind = as.numeric(ind))

stopifnot(nrow(rennes) >= 30)
coords <- cbind(rennes$x_l93, rennes$y_l93)

# ---------------------------------------------------------------------
# 2. INDICATEUR 1 : MORAN'S I — calcul identique au Code 2
# ---------------------------------------------------------------------
# voisinage_commune() repris tel quel du Code 2 (dnearneigh + kNN K_KNN=4)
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

# Moran global : moran.mc comme dans lisa_variable() du Code 2
mi <- moran.mc(rennes$revenu_moyen, lw, nsim = NSIM, zero.policy = TRUE)
moran_I <- unname(mi$statistic)
moran_p <- mi$p.value

# Quadrants LISA : définition exacte de lisa_variable() (signe de z et du lag)
z     <- as.numeric(scale(rennes$revenu_moyen))
wz    <- lag.listw(lw, z, zero.policy = TRUE)
quad  <- ifelse(wz >= 0,
                ifelse(z >= 0, "HH", "LH"),
                ifelse(z >= 0, "HL", "LL"))
rennes$quadrant <- factor(quad, levels = c("HH", "LL", "HL", "LH"))

p_moran <- ggplot(rennes, aes(x = x_l93, y = y_l93, fill = quadrant)) +
  geom_tile(width = 200, height = 200, color = NA) +
  scale_fill_manual(values = c("HH" = "#d7301f", "LL" = "#225ea8",
                               "HL" = "#fcbba1", "LH" = "#c6dbef"),
                    labels = c("HH" = "HH (riche/riche)", "LL" = "LL (pauvre/pauvre)",
                               "HL" = "HL", "LH" = "LH")) +
  coord_equal() +
  labs(title = "Moran's I : quadrants spatiaux du revenu",
       subtitle = sprintf("I = %.3f (p = %.4f, %d permutations) - voisinage 285m + kNN(%d)",
                          moran_I, moran_p, NSIM, K_KNN),
       fill = "Quadrant (Code 2)") +
  theme_void() +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 11))

# ---------------------------------------------------------------------
# 3. INDICATEUR 2 : EXPOSITION Pxx — calcul identique au Code 2c
#    exposition_riches_spatial() : dnearneigh 285m SANS kNN, voisinage fermé
# ---------------------------------------------------------------------
nb_expo <- dnearneigh(coords, d1 = 0, d2 = DIST_VOISIN)  # comme Code 2c

seuil       <- quantile(rennes$revenu_moyen, SEUIL_RICHE, na.rm = TRUE)
pop_riche   <- ifelse(rennes$revenu_moyen >= seuil, rennes$ind, 0)
total_riche <- sum(pop_riche)

prop_riche_voisin <- sapply(seq_along(nb_expo), function(i) {
  voisins <- c(i, nb_expo[[i]])   # voisinage fermé (inclut le carreau lui-même)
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
  scale_fill_gradient(low = "#fee0d2", high = "#a50f15", limits = c(0, 1),
                      name = "Part de riches dans le voisinage") +
  coord_equal() +
  labs(title = "Exposition spatiale aux riches Pxx (Massey & Denton)",
       subtitle = sprintf("Pxx = %.3f - top 25%% de revenu, voisinage fermé 285m",
                          Pxx)) +
  theme_void() +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 11))

# ---------------------------------------------------------------------
# 4. INDICATEUR 3 : POLARISATION WOLFSON — identique au Code 2c
#    indice_polarisation() : médiane/moyenne/écart-type pondérés par ind
# ---------------------------------------------------------------------
weighted_median <- function(x, w) {   # repris du Code 2c
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  if (length(x) == 0) return(NA_real_)
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= 0.5)[1]]
}
moy  <- sum(rennes$revenu_moyen * rennes$ind) / sum(rennes$ind)
med  <- weighted_median(rennes$revenu_moyen, rennes$ind)
sd_p <- sqrt(sum(rennes$ind * (rennes$revenu_moyen - moy)^2) / sum(rennes$ind))
W    <- abs(moy - med) / sd_p

p_pol <- ggplot(rennes, aes(x = revenu_moyen, weight = ind)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "#74c476", color = "white", alpha = 0.85) +
  geom_density(color = "#00441b", linewidth = 1) +
  geom_vline(xintercept = moy, color = "#d7301f", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = med, color = "#225ea8", linetype = "dotdash", linewidth = 1) +
  annotate("text", x = moy, y = Inf, label = sprintf("moyenne = %.0f €", moy),
           hjust = -0.05, vjust = 1.5, color = "#d7301f", size = 3.5) +
  annotate("text", x = med, y = Inf, label = sprintf("médiane = %.0f €", med),
           hjust = 1.05, vjust = 3, color = "#225ea8", size = 3.5) +
  labs(title = "Polarisation (Wolfson) : distribution pondérée des revenus des carreaux",
       subtitle = sprintf("W = |moyenne - médiane| / écart-type = %.3f", W),
       x = "Revenu moyen du carreau (€)", y = "Densité (pondérée par la population)") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 11))

# ---------------------------------------------------------------------
# 5. ASSEMBLAGE : 2 EN HAUT, 1 EN BAS
# ---------------------------------------------------------------------
fig <- (p_moran + p_expo) / p_pol +
  plot_layout(heights = c(1, 0.8)) +
  plot_annotation(
    title = "Rennes (35238) - les 3 indicateurs de ségrégation spatiale",
    subtitle = sprintf("%d carreaux 200m Filosofi - mêmes définitions que Code 2 / Code 2c",
                       nrow(rennes)),
    theme = theme(plot.title = element_text(face = "bold", size = 14))
  )

ggsave(file.path(DOSSIER, "fig_rennes_3_indicateurs.png"),
       fig, width = 11, height = 9, dpi = 200, bg = "white")

print(sprintf("Moran I = %.4f (p = %.4f) | Pxx = %.4f | Wolfson W = %.4f",
              moran_I, moran_p, Pxx, W))
