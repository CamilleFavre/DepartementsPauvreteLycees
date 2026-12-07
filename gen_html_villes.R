# =====================================================================
# gen_html_villes.R — génère UN SEUL fichier HTML autonome : villes_M4.html
#   - Exclut proprement les arrondissements PLM sans double compte des carreaux
#   - Corrige les noms manquants des communes nouvelles (49069, 69152, 93059)
#   - Style inspiré des planches analytiques de Rennes (4 graphiques dédiés)
#   - Explorateur complet des villes, 5 modèles et waterfall β·x.
# =====================================================================
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
library(dplyr)
library(jsonlite)

os_name <- Sys.info()[["sysname"]]
if (os_name == "Windows") {
  DOSSIER_OUT <- "C:/Users/camil/Documents/DepartementsPauvreteLycees"
} else if (os_name == "Darwin") {
  DOSSIER_OUT <- "/Users/camillefavre/DepartementsPauvreteLycees"
} else stop("OS non pris en charge.")
DOSSIER_ECO <- file.path(DOSSIER_OUT, "data_eco")

# Détection et agrégation PLM (Paris, Lyon, Marseille)
is_arrondissement <- function(code) {
  grepl("^(751(0[1-9]|1[0-9]|20)|6938[1-9]|132(0[1-9]|1[0-6]))$", as.character(code))
}

map_plm <- function(code) {
  dplyr::case_when(
    grepl("^751(0[1-9]|1[0-9]|20)$", code) ~ "75056",
    grepl("^6938[1-9]$", code)             ~ "69123",
    grepl("^132(0[1-9]|1[0-6])$", code)    ~ "13055",
    TRUE ~ code)
}

# ---------- 1. Villes + modèles ----------
charg   <- readRDS(file.path(DOSSIER_OUT, "modeles_comptage.rds"))
d_mod   <- charg$d_mod
modeles <- charg$modeles

# Exclure d'éventuels arrondissements restés dans d_mod
keep_idx <- which(!is_arrondissement(d_mod$code_insee))
cat("N total =", nrow(d_mod), "| N retenu (hors arrondissements) =", length(keep_idx),
    "| modèles :", paste(names(modeles), collapse = ", "), "\n")

# ---------- 2. Prédictions E[y] par modèle ----------
pred_glm    <- function(m) tryCatch(predict(m, type = "response"), error = function(e) NULL)
pred_hurdle <- function(m) tryCatch(predict(m, type = "response"), error = function(e) {
  pi <- tryCatch(predict(m, type = "zero"),  error = function(e) NULL)
  mu <- tryCatch(predict(m, type = "count"), error = function(e) NULL)
  if (is.null(pi) || is.null(mu)) return(NULL)
  f0 <- if (identical(as.character(m$dist), "poisson")) exp(-mu) else
    if (!is.null(m$theta)) (1 + mu / m$theta)^(-m$theta) else 0
  (1 - pi) * mu / (1 - f0)
})
pred_zinb   <- function(m) tryCatch(predict(m, type = "response"), error = function(e) {
  pi <- tryCatch(predict(m, type = "zero"),  error = function(e) NULL)
  mu <- tryCatch(predict(m, type = "count"), error = function(e) NULL)
  if (is.null(pi) || is.null(mu)) NULL else (1 - pi) * mu
})

P <- list()
P$pois        <- if (!is.null(modeles$Poisson))     pred_glm(modeles$Poisson)
P$nb2         <- if (!is.null(modeles$NB2))         pred_glm(modeles$NB2)
P$hurdle_pois <- if (!is.null(modeles$Hurdle_Pois)) pred_hurdle(modeles$Hurdle_Pois)
P$hurdle_nb   <- if (!is.null(modeles$Hurdle_NB))   pred_hurdle(modeles$Hurdle_NB)
P$zinb        <- if (!is.null(modeles$ZINB))        pred_zinb(modeles$ZINB)
for (k in names(P)) if (!is.null(P[[k]])) P[[k]] <- as.numeric(P[[k]])

# ---------- 2b. Coefficients pour le waterfall β·x ----------
named_list <- function(v) { l <- as.list(v); names(l) <- names(v); l }
coefs <- list(pois_count = named_list(coef(modeles$Poisson)))
if (!is.null(modeles$Hurdle_Pois)) {
  hc  <- coef(modeles$Hurdle_Pois)
  cnt <- hc[grepl("^count_", names(hc))]; names(cnt) <- sub("^count_", "", names(cnt))
  zer <- hc[grepl("^zero_",  names(hc))]; names(zer) <- sub("^zero_",  "", names(zer))
  coefs$hurdle_count <- named_list(cnt)
  coefs$hurdle_zero  <- named_list(zer)
}
xvars <- c("z_theil", "z_moran", "z_exposition_riches", "z_polarisation",
           "log_pop", "log_rev", "taux_pauv_commune", "nb_colleges_publics",
           "dist_college_public_km", "nb_prives_5km_autres")

# ---------- 3. Indicateurs bruts + percentiles (calculés sur keep_idx) ----------
raw_cols <- list(t = "theil_revenu", m = "moran_I_rev",
                 e = "exposition_riches", w = "polarisation")
for (k in names(raw_cols)) if (!raw_cols[[k]] %in% names(d_mod))
  raw_cols[[k]] <- paste0("z_", switch(k, t = "theil", m = "moran",
                                       e = "exposition_riches", w = "polarisation"))

dists <- list(); ind_list <- list()
for (k in names(raw_cols)) {
  v_all <- as.numeric(d_mod[[raw_cols[[k]]]])
  v_ref <- v_all[keep_idx]
  dists[[k]] <- sort(v_ref[is.finite(v_ref)])
  pct <- sapply(v_all, function(x) 100 * mean(v_ref <= x, na.rm = TRUE))
  ind_list[[k]] <- lapply(seq_along(v_all), function(i)
    list(v = if (is.finite(v_all[i])) round(v_all[i], 4) else NULL,
         p = round(pct[i], 1)))
}

# ---------- 4. Carreaux Filosofi 200 m (SANS double compte des arrondissements) ----------
files <- list.files(DOSSIER_ECO, pattern = "eco_dept_.*[.]parquet$", full.names = TRUE)
cat("Fichiers eco_dept trouvés :", length(files), "\n")
car <- do.call(rbind, lapply(files, function(f) {
  x <- arrow::read_parquet(f)
  cols <- intersect(c("lcog_geo", "code", "x_l93", "y_l93", "ind", "revenu_moyen"), names(x))
  x <- x[, cols, drop = FALSE]
  x$code_brut <- if ("code" %in% names(x)) as.character(x$code) else substr(as.character(x$lcog_geo), 1, 5)
  x
}))

# Si la commune globale (75056, 69123, 13055) est déjà présente dans le parquet,
# on supprime les lignes d'arrondissements pour éviter de doubler les carreaux.
has_paris     <- "75056" %in% car$code_brut
has_lyon      <- "69123" %in% car$code_brut
has_marseille <- "13055" %in% car$code_brut

car <- car %>%
  filter(
    !(has_paris     & grepl("^751(0[1-9]|1[0-9]|20)$", code_brut)),
    !(has_lyon      & grepl("^6938[1-9]$", code_brut)),
    !(has_marseille & grepl("^132(0[1-9]|1[0-6])$", code_brut))
  ) %>%
  mutate(code_insee = map_plm(code_brut))

bad <- unique(car$code_insee[is_arrondissement(car$code_insee)])
if (length(bad) > 0) stop("Arrondissements non agrégés restants : ", paste(bad, collapse = ", "))

valid_codes <- as.character(d_mod$code_insee[keep_idx])
car <- car[car$code_insee %in% valid_codes & car$ind > 0 &
             !is.na(car$x_l93) & !is.na(car$y_l93), ]

# Dédoublonnage strict par carreau et commune
if ("lcog_geo" %in% names(car)) {
  car <- car %>% distinct(code_insee, lcog_geo, .keep_all = TRUE)
} else {
  car <- car %>% distinct(code_insee, x_l93, y_l93, .keep_all = TRUE)
}

cat("Carreaux retenus (ind > 0, dédoublonnés) :", nrow(car), "\n")
cat("  dont Paris 75056 :", sum(car$code_insee == "75056"),
    "| Lyon 69123 :", sum(car$code_insee == "69123"),
    "| Marseille 13055 :", sum(car$code_insee == "13055"), "\n")

# Déciles nationaux
cuts <- quantile(car$revenu_moyen, probs = seq(0.1, 0.9, by = 0.1), na.rm = TRUE)
car$rq <- ifelse(is.na(car$revenu_moyen), -1L,
                 findInterval(car$revenu_moyen, cuts, rightmost.closed = TRUE))
rev_stats <- list(min = round(min(car$revenu_moyen, na.rm = TRUE)),
                  med = round(median(car$revenu_moyen, na.rm = TRUE)),
                  max = round(max(car$revenu_moyen, na.rm = TRUE)))

# Coordonnées relatives + quartile riche intra-ville (top 25% pour P_xx)
car <- car %>%
  group_by(code_insee) %>%
  mutate(
    dx      = as.integer(round((x_l93 - min(x_l93)) / 200)),
    dy      = as.integer(round((y_l93 - min(y_l93)) / 200)),
    q75_loc = quantile(revenu_moyen, probs = 0.75, na.rm = TRUE),
    rich    = as.integer(!is.na(revenu_moyen) & revenu_moyen >= q75_loc)
  ) %>%
  ungroup()

cells_by <- split(car, car$code_insee)

mk_cells <- function(g) {
  if (is.null(g) || nrow(g) == 0) return(list())
  lapply(seq_len(nrow(g)), function(i)
    c(g$dx[i], g$dy[i], g$rq[i],
      if (is.finite(g$revenu_moyen[i])) round(g$revenu_moyen[i]) else NA_real_,
      round(g$ind[i]),
      g$rich[i]))
}

# ---------- 5. Assemblage JSON (uniquement sur keep_idx) ----------
fix_nom <- c(
  "49069" = "Chemillé-en-Anjou",
  "69152" = "Oullins-Pierre-Bénite",
  "93059" = "Pierrefitte-sur-Seine"
)

cities <- lapply(keep_idx, function(i) {
  ci <- as.character(d_mod$code_insee[i])
  nom_val <- as.character(d_mod$nom_commune[i])
  if (is.na(nom_val) || trimws(nom_val) == "" || trimws(nom_val) == ci) {
    if (ci %in% names(fix_nom)) nom_val <- fix_nom[[ci]]
  }
  
  xrow <- as.list(d_mod[i, xvars]); names(xrow) <- xvars
  for (k in names(xrow)) xrow[[k]] <- round(as.numeric(xrow[[k]]), 4)
  xrow$reg <- as.character(d_mod$region_acad[i])
  
  list(c    = ci,
       n    = nom_val,
       dep  = as.character(d_mod$dept[i]),
       aca  = as.character(d_mod$academie[i]),
       reg  = as.character(d_mod$region_acad[i]),
       pop  = round(d_mod$pop_totale[i]),
       y    = as.integer(d_mod$y[i]),
       preds = list(pois        = if (!is.null(P$pois))        round(P$pois[i], 3)        else NULL,
                    nb2         = if (!is.null(P$nb2))         round(P$nb2[i], 3)         else NULL,
                    hurdle_pois = if (!is.null(P$hurdle_pois)) round(P$hurdle_pois[i], 3) else NULL,
                    hurdle_nb   = if (!is.null(P$hurdle_nb))   round(P$hurdle_nb[i], 3)   else NULL,
                    zinb        = if (!is.null(P$zinb))        round(P$zinb[i], 3)        else NULL),
       ind  = list(t = ind_list$t[[i]], m = ind_list$m[[i]],
                   e = ind_list$e[[i]], w = ind_list$w[[i]]),
       ctrl = list(lp = round(d_mod$log_pop[i], 3), lr = round(d_mod$log_rev[i], 3),
                   tp = round(d_mod$taux_pauv_commune[i], 2),
                   np = round(d_mod$nb_colleges_publics[i], 1),
                   dp = round(d_mod$dist_college_public_km[i], 3),
                   p5 = round(d_mod$nb_prives_5km_autres[i], 1)),
       x    = xrow,
       cells = mk_cells(cells_by[[ci]]))
})
cities <- cities[order(sapply(cities, `[[`, "n"))]

DATA <- list(
  models = list(list(k = "pois",        l = "Poisson M4"),
                list(k = "nb2",         l = "NB2"),
                list(k = "hurdle_pois", l = "Hurdle-Poisson"),
                list(k = "hurdle_nb",   l = "Hurdle-NB"),
                list(k = "zinb",        l = "ZINB")),
  coefs  = coefs,
  rev    = rev_stats,
  dists  = dists,
  cities = cities
)
json <- toJSON(DATA, auto_unbox = TRUE, digits = 6, na = "null")
cat("Taille JSON :", round(nchar(json) / 1e6, 2), "Mo\n")

# ---------- 6. Injection dans le template ----------
tpl  <- paste(readLines(file.path("template_villes.html"), warn = FALSE), collapse = "\n")
parts <- strsplit(tpl, "/*__DATA__*/null", fixed = TRUE)[[1]]
stopifnot(length(parts) == 2)
html <- paste0(parts[1], json, parts[2])
out  <- file.path(DOSSIER_OUT, "villes_M4.html")
writeLines(html, out, useBytes = TRUE)
cat("Fichier écrit :", out, "(", round(file.size(out) / 1e6, 2), "Mo )\n")