# =====================================================================
# DOUBLE CARTE : FE région-académique (M4)  vs  part du privé (3e)
# Prérequis : script carte exécuté (carte_pub, part_academie, norm_acad, DOSSIER_OUT)
#             + modeles_comptage.rds dans DOSSIER_OUT
# =====================================================================
library(patchwork)

source("code 4b - comptage colleges.R", encoding = "UTF-8")
source("carte part college privé par académie.R", encoding = "UTF-8")

colours <- c("#fbf3e4", "#f5cf9b", "#e8896a", "#c2465a", "#6e1d4f", "#2b0f3a")
pal <- c("#fbf3e4", "#f5cf9b", "#e8896a", "#c2465a", "#6e1d4f", "#2b0f3a")

# ---------------------------------------------------------------------
# 6. Extraction des FE région-académique du Poisson M4
# ---------------------------------------------------------------------
charg <- readRDS(file.path(DOSSIER_OUT, "modeles_comptage.rds"))
m_p  <- charg$modeles$Poisson

cf       <- coef(m_p)
fe_names <- grep("^region_acad", names(cf), value = TRUE)
fe <- data.frame(code = sub("^region_acad", "", fe_names),
                 fe   = unname(cf[fe_names]))
# les codes sont des noms normalisés avec underscores -> on enlève les "_"
# pour retomber dans le format de norm_acad() ("ile_de_france" -> "iledefrance")
fe$region_n <- gsub("_", "", fe$code)
cat("FE extraits :", nrow(fe), "\n"); print(fe)

# les 13 régions académiques (format norm_acad) ; celle absente des FE = référence (FE = 0)
all_reg <- gsub("_", "", c("auvergne_rhone_alpes","bourgogne_franche_comte","bretagne",
                           "centre_val_de_loire","corse","grand_est","hauts_de_france",
                           "ile_de_france","normandie","nouvelle_aquitaine","occitanie",
                           "pays_de_la_loire","provence_alpes_cote_azur"))
ref_reg <- setdiff(all_reg, fe$region_n)   # ici : "auvergnerhonealpes"
cat("Région de référence (FE = 0) :", ref_reg, "\n")

acad_to_reg <- c(
  aixmarseille = "provence_alpes_cote_azur", nice = "provence_alpes_cote_azur",
  clermontferrand = "auvergne_rhone_alpes", grenoble = "auvergne_rhone_alpes", lyon = "auvergne_rhone_alpes",
  besancon = "bourgogne_franche_comte", dijon = "bourgogne_franche_comte",
  rennes = "bretagne", orleanstours = "centre_val_de_loire", corse = "corse",
  nancymetz = "grand_est", reims = "grand_est", strasbourg = "grand_est",
  amiens = "hauts_de_france", lille = "hauts_de_france",
  paris = "ile_de_france", creteil = "ile_de_france", versailles = "ile_de_france",
  normandie = "normandie",
  bordeaux = "nouvelle_aquitaine", limoges = "nouvelle_aquitaine", poitiers = "nouvelle_aquitaine",
  montpellier = "occitanie", toulouse = "occitanie", nantes = "pays_de_la_loire")

carte_fe <- carte_pub %>%
  mutate(region_acad = gsub("_", "", unname(acad_to_reg[academie]))) %>%  # même manip que fe$region_n
  left_join(fe, by = c("region_acad" = "region_n"))

carte_fe$fe[is.na(carte_fe$fe) & carte_fe$region_acad == ref_reg] <- 0

# diagnostic : plus aucune académie en NA (hors vraie erreur de mapping)
print(carte_fe %>% st_drop_geometry() %>% filter(is.na(fe)) %>% select(academie, region_acad))
print(carte_fe %>% st_drop_geometry() %>% select(academie, region_acad, fe) %>% arrange(region_acad))


cat("Académies sans mapping région :", sum(is.na(carte_fe$region_acad)), "\n")
# la région de référence a un FE = 0 par construction
carte_fe$fe[is.na(carte_fe$fe) & carte_fe$region_acad == ref_reg] <- 0
# (les NA restants = vrai souci de mapping -> gris)

# ---------------------------------------------------------------------
# 7. Les deux cartes côte à côte, même dégradé
# ---------------------------------------------------------------------
base_map <- function(sf_obj, fill_var, titre, legende) {
  ggplot(sf_obj) +
    geom_sf(aes(fill = .data[[fill_var]]), color = "white", linewidth = 0.2) +
    coord_sf(xlim = c(80000, 1300000), ylim = c(6040000, 7120000),   # xlim élargi pour inclure la Corse
             expand = FALSE, datum = NA) +
    scale_fill_gradientn(colours = pal, na.value = "grey90", name = legende) +
    labs(title = titre) +
    theme_void(base_family = "sans") +
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.key.width = unit(1.4, "cm"), legend.key.height = unit(0.25, "cm"),
          legend.title = element_text(size = 9, hjust = 0.5),
          legend.text  = element_text(size = 8),
          plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          plot.margin = margin(4, 4, 4, 4))
}

p_fe <- base_map(carte_fe, "fe",
                 "Region-academy fixed effects (M4, Poisson)",
                 "FE (log-count scale)")
# option : limites symétriques pour les FE +/- :
# m <- max(abs(carte_fe$fe), na.rm = TRUE)
# p_fe <- base_map(carte_fe, "fe", "...", "FE") +
#   scale_fill_gradientn(colours = colours, limits = c(-m, m), na.value = "grey90")

p_part <- base_map(carte_pub, "part_prive_contrat",
                   "Share of 3e students in a private collège",
                   "Share private (%)")

combo <- p_fe + p_part + plot_layout(ncol = 2)
ggsave(file.path(DOSSIER_OUT, "cartes_FE_vs_partprive.png"), combo,
       width = 14, height = 6.8, dpi = 300)
cat("Export :", file.path(DOSSIER_OUT, "cartes_FE_vs_partprive.png"), "\n")