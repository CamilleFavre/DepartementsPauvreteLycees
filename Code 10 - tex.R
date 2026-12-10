# =====================================================================
# CODE 9 v5 - LATEX TABLES FOR THE .TEX (console output only)
# Run AFTER Code 4b v3 (modeles_comptage.rds, N=925 cities) and Code 7 v2 (code7.rds)
#
# v5 changes: English comments/section titles; footnotes reduced to essentials.
# Tables produced: tab:desc, tab:m4, tab:feM4, tab:stab, tab:ic,
#                  tab:pred, tab:predpol, tab:ame, tab:inference_robust,
#                  tab:spatial, tab:cv, tab:ct
# Copy each block between the "% ====" markers into your .tex, compile 2x.
# =====================================================================
library(arrow); library(dplyr); library(tidyr); library(sandwich)
library(lmtest); library(AER)
set.seed(2026)

os_name <- Sys.info()[["sysname"]]
if (os_name == "Windows") {
  DOSSIER_OUT <- "C:/Users/camil/Documents/DepartementsPauvreteLycees"
} else if (os_name == "Darwin") {
  DOSSIER_OUT <- "/Users/camillefavre/DepartementsPauvreteLycees"
} else stop("OS not supported.")

charg <- readRDS(file.path(DOSSIER_OUT, "modeles_comptage.rds"))
c7    <- tryCatch(readRDS(file.path(DOSSIER_OUT, "code7.rds")), error = function(e) NULL)
ck4   <- tryCatch(readRDS(file.path(DOSSIER_OUT, "code7_4_spatial.rds")), error = function(e) NULL)

d_mod <- charg$d_mod; modeles <- charg$modeles; formules <- charg$formules
tab_stab <- charg$tab_stab; tab_freq <- charg$tab_freq
m_p <- modeles$Poisson
vars_stab <- if (!is.null(charg$vars_stab)) charg$vars_stab else
  c("z_theil", "z_moran", "z_exposition_riches", "z_polarisation")
cat("N =", nrow(d_mod), "| vars_stab :", paste(vars_stab, collapse = ", "), "\n")
if (nrow(d_mod) != 925) cat("!! WARNING: rds not at city level (expected N=925) — rerun patched 4b first.\n")

H <- function(t) cat("\n\n############################################################\n## ", t,
                     "\n############################################################\n", sep = "")
section <- function(t, code) { H(t); tryCatch(code, error = function(e)
  cat("!! SECTION ERROR :", conditionMessage(e), "\n")) }

# ---------- LaTeX helpers ----------
esc  <- function(x) { x <- as.character(x)
x <- gsub("%", "\\\\%", x); x <- gsub("&", "\\\\&", x); x <- gsub("_", "\\\\_", x); x }
f0 <- function(x) ifelse(is.na(x), "--", sprintf("%.0f", x))
f1 <- function(x) ifelse(is.na(x), "--", sprintf("%.1f", x))
f2 <- function(x) ifelse(is.na(x), "--", sprintf("%.2f", x))
f3 <- function(x) ifelse(is.na(x), "--", sprintf("%.3f", x))
f4 <- function(x) ifelse(is.na(x), "--", sprintf("%.4f", x))
fmtp  <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "$<0.001$", sprintf("%.3f", p)))
stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                                                                          ifelse(p < 0.05, "*", ""))))

tex_tab <- function(df, col.names, align, cap, lab, note = NULL) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  cat("\n% ============================================================\n% TABLE : ", cap,
      "\n% ============================================================\n", sep = "")
  cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
  cat("  \\caption{", cap, "}\n  \\label{", lab, "}\n", sep = "")
  cat("  \\begin{tabular}{", align, "}\n    \\toprule\n", sep = "")
  cat("    ", paste(col.names, collapse = " & "), " \\\\\n", sep = "")
  cat("    \\midrule\n")
  for (i in seq_len(nrow(df)))
    cat("    ", paste(as.character(unlist(df[i, ], use.names = FALSE)), collapse = " & "), " \\\\\n", sep = "")
  cat("    \\bottomrule\n")
  if (!is.null(note))
    cat("    \\multicolumn{", ncol(df), "}{l}{\\footnotesize ", note, "} \\\\\n", sep = "")
  cat("  \\end{tabular}\n\\end{table}\n")
  cat("\n% -- quick check (text) --\n"); print(df, row.names = FALSE)
}

lab_z <- c(y = "$y$",
           z_theil = "$z_{\\text{Theil}}$", z_moran = "$z_{\\text{Moran}}$",
           z_exposition_riches = "$z_{\\text{expo}}$", z_getis_ord_riches = "$z_{\\text{Getis}}$",
           z_polarisation = "$z_{\\text{pol}}$", z_part_pop_top10 = "$z_{\\text{top10}}$",
           z_segregation_multidim = "$z_{\\text{multi}}$", z_entropie_diversite = "$z_{\\text{entropie}}$",
           z_diversite_binaire = "$z_{\\text{div}}$",
           log_pop = "$\\log pop$", log_rev = "$\\log rev$",
           taux_pauv_commune = "$\\text{tauxPauv}$", nb_colleges_publics = "$\\text{nbPub}$",
           dist_college_public_km = "$\\text{distPub}$", nb_prives_5km_autres = "$\\text{priv5km}$")
var_label <- function(v) {
  v <- as.character(v); out <- rep(NA_character_, length(v))
  hit <- v %in% names(lab_z); out[hit] <- unname(lab_z[v[hit]])
  r <- v[!hit]
  out[!hit] <- ifelse(r == "(Intercept)", "$\\beta_0$ (intercept)",
                      ifelse(startsWith(r, "region_acad"),
                             paste0("\\textit{FE ", esc(sub("^region_acad", "", r)), "}"), esc(r)))
  out
}

mods <- intersect(c("M0","M1","M2","M3","M3b","M4"), names(formules))

# ================= TABLE : descriptive statistics (raw units) ====================
section("TABLE - Descriptive statistics (raw units)", {
  raw_map <- c(z_theil = "theil_revenu", z_moran = "moran_I_rev",
               z_exposition_riches = "exposition_riches", z_polarisation = "polarisation")
  raw_lab <- c(theil_revenu = "Theil $T_c$", moran_I_rev = "Moran $I_c$",
               exposition_riches = "Exposure $P_{xx,c}$", polarisation = "Skewness $W_c$")

  vars_m4  <- setdiff(all.vars(formules$M4), c("y", "region_acad"))
  vars_raw <- unname(ifelse(vars_m4 %in% names(raw_map), raw_map[vars_m4], vars_m4))
  lab_desc <- unname(ifelse(vars_m4 %in% names(raw_map), raw_lab[raw_map[vars_m4]],
                            var_label(vars_m4)))
  miss <- !vars_raw %in% names(d_mod)
  if (any(miss)) {
    vars_raw[miss] <- vars_m4[miss]; lab_desc[miss] <- var_label(vars_m4[miss])
    cat("!! raw columns missing, keeping z for:", paste(vars_m4[miss], collapse = ", "), "\n")
  }
  chk <- sapply(names(raw_map), function(z)
    isTRUE(all.equal(as.numeric(scale(d_mod[[raw_map[z]]])), d_mod[[z]], tolerance = 1e-6)))
  if (!all(chk)) cat("!! z != scale(raw) for:", paste(names(chk)[!chk], collapse = ", "), "\n")

  vars_raw <- c("y", vars_raw); lab_desc <- c("$y$ (nb private collèges)", lab_desc)

  desc <- data.frame(Variable = lab_desc,
                     Mean = f2(sapply(d_mod[vars_raw], mean, na.rm = TRUE)),
                     SD   = f2(sapply(d_mod[vars_raw], sd,   na.rm = TRUE)),
                     Min  = f2(sapply(d_mod[vars_raw], min,  na.rm = TRUE)),
                     Median = f2(sapply(d_mod[vars_raw], median, na.rm = TRUE)),
                     Max  = f2(sapply(d_mod[vars_raw], max,  na.rm = TRUE)), stringsAsFactors = FALSE)
  tex_tab(desc, c("Variable", "Mean", "SD", "Min", "Median", "Max"), "lrrrrr",
          "Descriptive statistics (raw units, before centering and scaling)", "tab:desc",
          note = paste0("N = ", nrow(d_mod), " cities. Indices enter models M0--M4 as z-scores (coefficients per +1 SD)."))
})

# ================= TABLES : M4 coefficients + FE ==================================
section("TABLES - M4 coefficients (cluster SE, IRR, CI95) and FE", {
  V_cl <- vcovCL(m_p, cluster = d_mod$dept, type = "HC1")
  ct_p <- coeftest(m_p, vcov. = V_cl)
  ct_num <- data.frame(Variable = rownames(ct_p), beta = ct_p[,1], se = ct_p[,2],
                       z = ct_p[,3], p = ct_p[,4], irr = exp(ct_p[,1]),
                       icb = exp(ct_p[,1] - 1.96*ct_p[,2]), ich = exp(ct_p[,1] + 1.96*ct_p[,2]))
  fmt_coef <- function(d) data.frame(Variable = var_label(d$Variable), `$\\beta$` = f4(d$beta),
                                     SE = f4(d$se), z = f2(d$z), p = fmtp(d$p), IRR = f3(d$irr),
                                     `IC95 (IRR)` = paste0("$[", f3(d$icb), " ; ", f3(d$ich), "]$"), stringsAsFactors = FALSE)
  m3  <- glm(formules$M3, family = poisson, data = d_mod)
  lrt <- anova(m3, m_p, test = "Chisq")
  lr_stat <- lrt$Deviance[2]; lr_df <- lrt$Df[2]; lr_p <- lrt[["Pr(>Chi)"]][2]
  note5 <- paste0("Cluster-robust SE, clustered by department (HC1, G = 96), N = ", nrow(d_mod),
                  ". FE LRT (M3 vs M4): $\\chi^2(", lr_df, ") = ", f1(lr_stat), "$, p ", fmtp(lr_p), ".")
  hf <- ct_num[!grepl("^region_acad", ct_num$Variable), ]
  fe <- ct_num[ grepl("^region_acad", ct_num$Variable), ]; fe <- fe[order(-fe$irr), ]
  tex_tab(fmt_coef(hf), c("Variable","$\\beta$","SE","z","p","IRR","IC95 (IRR)"), "lrrrrrr",
          "Poisson M4 : coefficients (excluding region fixed effects)", "tab:m4", note = note5)
  tex_tab(fmt_coef(fe), c("Variable","$\\beta$","SE","z","p","IRR","IC95 (IRR)"), "lrrrrrr",
          "Poisson M4 : region fixed effects (sorted by decreasing IRR)", "tab:feM4",
          note = "Reference region (Auvergne-Rhône-Alpes) absorbed by the intercept; Corsica merged with PACA.")
})

# ================= TABLE : stability M0 -> M4 ====================================
section("TABLE - Stability of segregation coefficients", {
  mods_stab <- intersect(mods, unique(tab_stab$modele))
  stab_w <- data.frame(Variable = var_label(vars_stab), stringsAsFactors = FALSE)
  for (m in mods_stab) {
    sel <- tab_stab$modele == m
    cf <- tab_stab$coef[sel][match(vars_stab, tab_stab$variable[sel])]
    pp <- tab_stab$p[sel][match(vars_stab, tab_stab$variable[sel])]
    stab_w[[m]] <- ifelse(is.na(cf), "--", paste0(f4(cf), stars(pp)))
  }
  get_stab <- function(m, v) { sel <- tab_stab$modele == m & tab_stab$variable == v
  if (!any(sel)) return(NA_real_) else tab_stab$coef[sel][1] }
  note7 <- paste0("*** p<0.001, ** p<0.01, * p<0.05. N = ", nrow(d_mod), " cities.")
  tex_tab(stab_w, c("Variable", mods_stab), paste0("l", strrep("c", length(mods_stab))),
          "Segregation coefficients across specifications", "tab:stab", note = note7)
})

# ================= TABLE : AIC / BIC + predicted zeros ===========================
section("TABLE - Model comparison", {
  aics <- sapply(modeles, AIC)
  nb2_deg <- !is.null(modeles$NB2) && (is.null(modeles$NB2$theta) || !is.finite(modeles$NB2$theta) || modeles$NB2$theta > 1e6)
  zinb_sing <- !is.null(modeles$ZINB) && any(is.na(coef(modeles$ZINB)))
  aics_ok <- aics; if (nb2_deg && "NB2" %in% names(aics_ok)) aics_ok["NB2"] <- NA_real_
  best <- names(which.min(aics_ok))
  tf0 <- as.data.frame(tab_freq)
  if (!"y" %in% names(tf0)) tf0 <- data.frame(y = rownames(tab_freq), tf0)
  row0 <- which(as.numeric(tf0$y) == 0)[1]
  pred0 <- sapply(names(modeles), function(m) if (m %in% names(tf0)) f1(tf0[[m]][row0]) else "--")
  ta <- data.frame(Model = esc(names(modeles)), AIC = f1(aics),
                   BIC = f1(sapply(modeles, BIC)), logLik = f1(sapply(modeles, logLik)),
                   `Predicted zeros` = pred0, stringsAsFactors = FALSE)
  note8 <- paste0(
    if (nb2_deg) "NB2 degenerate (theta -> inf): discarded. " else "",
    if (zinb_sing) "ZINB numerically singular: discarded. " else "",
    "Observed zeros: 362 (39.1\\%).")
  tex_tab(ta, c("Model", "AIC", "BIC", "logLik", "Predicted zeros"), "lrrrr",
          "Information criteria (AIC / BIC) and predicted zeros", "tab:ic", note = note8)
})

# ---------- TABLE : predictions at quantiles of Moran's I (M4) ----------
section("TABLE - Predictions at quantiles of Moran's I (M4)", {
  vars_ctrl <- c("z_theil","z_exposition_riches","z_polarisation","log_pop","log_rev",
                 "taux_pauv_commune","nb_colleges_publics","dist_college_public_km","nb_prives_5km_autres")
  nd  <- as.data.frame(t(sapply(d_mod[, vars_ctrl], median)))
  nd$region_acad <- factor(levels(d_mod$region_acad)[1], levels = levels(d_mod$region_acad))
  zm  <- quantile(d_mod$z_moran, c(0, .25, .5, .75, 1), na.rm = TRUE)
  ndg <- nd[rep(1, length(zm)), ]; ndg$z_moran <- zm

  pred_pois   <- predict(m_p, newdata = ndg, type = "response")
  pred_hurdle <- predict(modeles$Hurdle_Pois, newdata = ndg, type = "response")

  h    <- modeles$Hurdle_Pois
  co   <- coef(h)
  bz   <- co[grepl("^zero_", names(co))]; names(bz) <- sub("^zero_", "", names(bz))
  xv   <- setdiff(all.vars(formules$M4), "y")
  Xndg <- model.matrix(reformulate(xv), data = ndg)
  pred_pos <- plogis(as.vector(Xndg %*% bz[colnames(Xndg)]))

  raw_I <- mean(d_mod$moran_I_rev) + sd(d_mod$moran_I_rev) * zm

  cat("\n% ============================================================\n% TABLE : predictions at quantiles of Moran I (M4)\n% ============================================================\n")
  cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
  cat("  \\caption{Predicted number of private collèges at quantiles of Moran's $I$ (controls at their median, region-academy FE at the reference level).}\n")
  cat("  \\label{tab:pred}\n  \\begin{tabular}{lrrrr}\n    \\toprule\n")
  cat("    Moran $I$ (z) & raw $I$ & $\\widehat{E[y]}$ Poisson & $\\widehat{E[y]}$ Hurdle & $\\widehat{P}(y>0)$ \\\\\\\\\n")
  cat("    \\midrule\n")
  for (k in seq_along(zm))
    cat(sprintf("    %.2f & %.2f & %.2f & %.2f & %.3f \\\\\\\\\n",
                zm[k], raw_I[k], pred_pois[k], pred_hurdle[k], pred_pos[k]))
  cat("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n")
})

# ---------- TABLE : predictions at quantiles of W (M4) ----------
section("TABLE - Predictions at quantiles of W (M4)", {
  vars_ctrl <- c("z_theil","z_moran","z_exposition_riches","log_pop","log_rev",
                 "taux_pauv_commune","nb_colleges_publics","dist_college_public_km",
                 "nb_prives_5km_autres")
  nd  <- as.data.frame(t(sapply(d_mod[, vars_ctrl], median)))
  nd$region_acad <- factor(levels(d_mod$region_acad)[1], levels = levels(d_mod$region_acad))
  zw  <- quantile(d_mod$z_polarisation, c(0, .25, .5, .75, 1), na.rm = TRUE)
  ndg <- nd[rep(1, length(zw)), ]; ndg$z_polarisation <- zw

  pred_pois   <- predict(m_p, newdata = ndg, type = "response")
  pred_hurdle <- predict(modeles$Hurdle_Pois, newdata = ndg, type = "response")

  h    <- modeles$Hurdle_Pois
  co   <- coef(h)
  bz   <- co[grepl("^zero_", names(co))]; names(bz) <- sub("^zero_", "", names(bz))
  xv   <- setdiff(all.vars(formules$M4), "y")
  Xndg <- model.matrix(reformulate(xv), data = ndg)
  pred_pos <- plogis(as.vector(Xndg %*% bz[colnames(Xndg)]))

  raw_W <- mean(d_mod$polarisation) + sd(d_mod$polarisation) * zw

  cat("\n% ============================================================\n% TABLE : predictions at quantiles of W (M4)\n% ============================================================\n")
  cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
  cat("  \\caption{Predicted number of private collèges at quantiles of the skewness index $W$ (controls at their median, region-academy FE at the reference level).}\n")
  cat("  \\label{tab:predpol}\n  \\begin{tabular}{lrrrr}\n    \\toprule\n")
  cat("    Skew. $W$ (z) & raw $W$ & $\\widehat{E[y]}$ Poisson & $\\widehat{E[y]}$ Hurdle & $\\widehat{P}(y>0)$ \\\\\\\\\n")
  cat("    \\midrule\n")
  for (k in seq_along(zw))
    cat(sprintf("    %.2f & %.2f & %.2f & %.2f & %.3f \\\\\\\\\n",
                zw[k], raw_W[k], pred_pois[k], pred_hurdle[k], pred_pos[k]))
  cat("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n")
})

# ================= TABLE : AME (4 indices, incl. z_moran) ========================
section("TABLE - AME of segregation indices (M4)", {
  ame_num <- function(m, data, var, h = 0.01) {
    d1 <- data; d0 <- data
    d1[[var]] <- d1[[var]] + h/2; d0[[var]] <- d0[[var]] - h/2
    mean((predict(m, d1, type = "response") - predict(m, d0, type = "response"))/h) }
  vars_ame <- intersect(vars_stab, all.vars(formules$M4))
  tame <- data.frame(Variable = var_label(vars_ame),
                     AME = f4(sapply(vars_ame, ame_num, m = m_p, data = d_mod)), stringsAsFactors = FALSE)
  tex_tab(tame, c("Variable", "AME"), "lr",
          "Average marginal effects, Poisson M4 (finite difference h = 0.01)", "tab:ame",
          note = "AME in number of private collèges per city, per +1 SD (z-score).")
})

# ============ TABLE : inference robustness (Moran & Theil in M4) =================
section("TABLE - Inference robustness (M4): SE and p of the 4 segregation indices by clustering scheme", {
  bloc <- d_mod$bloc
  if (is.null(bloc) && !is.null(c7) && !is.null(c7$bloc)) bloc <- c7$bloc
  if (is.null(bloc) && !is.null(ck4$bloc)) bloc <- ck4$bloc
  if (is.null(bloc)) stop("k-means blocks not found (d_mod$bloc / c7$bloc / ck4$bloc)")
  
  grab <- function(V) {
    ct <- tryCatch(coeftest(m_p, vcov. = V), error = function(e) NULL)
    if (is.null(ct) || any(!vars_stab %in% rownames(ct))) return(NULL)
    data.frame(variable = vars_stab, se = unname(ct[vars_stab, 2]), p = unname(ct[vars_stab, 4]))
  }
  schemes <- list(
    list(label = "iid",                   V = vcov(m_p),                                    G = nrow(d_mod)),
    list(label = "department",            V = vcovCL(m_p, cluster = d_mod$dept, type = "HC1"),       G = nlevels(droplevels(factor(d_mod$dept)))),
    list(label = "region-academy",        V = vcovCL(m_p, cluster = d_mod$region_acad, type = "HC1"), G = nlevels(droplevels(factor(d_mod$region_acad)))),
    list(label = "spatial blocks (k=10)", V = vcovCL(m_p, cluster = bloc, type = "HC1"),             G = nlevels(droplevels(factor(bloc))))
  )
  V_conley <- tryCatch(readRDS(file.path(DOSSIER_OUT, "conley_vcov_m4.rds")), error = function(e) NULL)
  if (!is.null(V_conley)) schemes[[length(schemes) + 1]] <- list(label = "Conley HAC (200 km)", V = V_conley, G = NA_real_)
  
  rob <- do.call(rbind, lapply(schemes, function(s) {
    g <- grab(s$V)
    if (is.null(g)) return(NULL)
    data.frame(Clustering = s$label, G = s$G, variable = g$variable, se = g$se, p = g$p)
  }))
  
  grp <- c(z_theil = "Theil $T$ (z)", z_moran = "Moran $I$ (z)",
           z_exposition_riches = "$P_{xx}$ (z)", z_polarisation = "Skew $W$ (z)")
  stopifnot(all(vars_stab %in% names(grp)))
  
  out <- data.frame(Clustering = unique(rob$Clustering),
                    G = rob$G[!duplicated(rob$Clustering)], stringsAsFactors = FALSE)
  for (v in vars_stab) {
    sel <- rob$variable == v
    out[[paste0("SE_", v)]] <- f4(rob$se[sel])
    out[[paste0("p_",  v)]] <- paste0(fmtp(rob$p[sel]), stars(rob$p[sel]))
  }
  
  cat("\n% ============================================================\n% TABLE : inference robustness (M4), 4 indices\n% ============================================================\n")
  cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
  cat("  \\caption{Robustness of the inference: SE and p-values of the four segregation indices in M4 under alternative clustering schemes. Coefficients are invariant to the variance estimator.}\n")
  cat("  \\label{tab:inference_robust}\n  \\begin{tabular}{lrrrrrrrrr}\n    \\toprule\n")
  cat("    Clustering & $G$ & ",
      paste(sapply(vars_stab, function(v) paste0("\\multicolumn{2}{c}{", grp[[v]], "}")), collapse = " & "),
      " \\\\\n", sep = "")
  cat("    \\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8} \\cmidrule(lr){9-10}\n")
  cat("    & & SE & p & SE & p & SE & p & SE & p \\\\\n")
  cat("    \\midrule\n")
  for (i in seq_len(nrow(out)))
    cat("    ", paste(as.character(unlist(out[i, ], use.names = FALSE)), collapse = " & "), " \\\\\n", sep = "")
  cat("    \\bottomrule\n")
  cat("    \\multicolumn{10}{l}{\\footnotesize HC1 cluster-robust SE. N = ", nrow(d_mod), " cities.} \\\\\n", sep = "")
  cat("  \\end{tabular}\n\\end{table}\n")
  cat("\n% -- quick check (text) --\n"); print(rob, row.names = FALSE, digits = 4)
})

# ================= TABLE : residual Moran + SAR rho (2 weight matrices) ===========
section("TABLE - Spatial: residual Moran I (Poisson & Hurdle) and SAR rho", {
  pick <- function(a, b) if (!is.null(a)) a else if (!is.null(b)) b else NULL
  moran_idw   <- pick(if (!is.null(c7)) c7$moran_idw else NULL,   ck4$moran_idw)
  m_sar_idw   <- pick(if (!is.null(c7)) c7$m_sar_idw else NULL,   ck4$m_sar_idw)
  sar_rho_idw <- pick(if (!is.null(c7)) c7$sar_rho_idw else NULL, ck4$sar_rho_idw)
  mh_knn      <- pick(if (!is.null(c7)) c7$moran_h_knn else NULL, ck4$moran_h_knn)
  mh_idw      <- pick(if (!is.null(c7)) c7$moran_h_idw else NULL, ck4$moran_h_idw)
  has_idw <- !is.null(moran_idw)

  get_rho <- function(m_sar, sar_rho) {
    if (!is.null(sar_rho) && all(c("rho", "p") %in% names(sar_rho)))
      return(c(rho = unname(sar_rho["rho"]), p = unname(sar_rho["p"])))
    if (is.null(m_sar)) return(c(rho = NA_real_, p = NA_real_))
    cf <- coef(m_sar)
    i <- grep("^rho$", names(cf)); if (!length(i)) i <- grep("rho", names(cf))
    if (!length(i)) return(c(rho = NA_real_, p = NA_real_))
    rho_v <- unname(cf[i[1]])
    V <- tryCatch(vcov(m_sar), error = function(e) NULL)
    se <- NA_real_
    if (!is.null(V)) {
      j <- grep("^rho$", rownames(V)); if (!length(j)) j <- grep("rho", rownames(V))
      if (length(j)) se <- sqrt(V[j[1], j[1]])
    }
    p <- if (is.finite(se) && se > 0) 2 * pnorm(-abs(rho_v / se)) else NA_real_
    c(rho = rho_v, p = p)
  }
  r_knn <- get_rho(if (!is.null(c7)) c7$m_sar else NULL, if (!is.null(c7)) c7$sar_rho else NULL)
  r_idw <- if (has_idw) get_rho(m_sar_idw, sar_rho_idw) else c(rho = NA_real_, p = NA_real_)

  w_idw <- if (has_idw) "1/d, $\\leq$ 200 km, W" else "--"
  mor <- data.frame(
    Indicator = c("Moran $I$, Poisson M4 residuals", "Moran $I$, Poisson M4 residuals",
                  "Moran $I$, Hurdle M4 residuals", "Moran $I$, Hurdle M4 residuals",
                  "$\\rho$ SAR (lagsarlm)", "$\\rho$ SAR (lagsarlm)"),
    Weights = c("8-NN, W", w_idw, "8-NN, W", w_idw, "8-NN, W", w_idw),
    Value = c(f4(c7$moran$estimate[1]),
              if (has_idw) f4(moran_idw$estimate[1]) else "--",
              if (!is.null(mh_knn)) f4(mh_knn$estimate[1]) else "--",
              if (has_idw && !is.null(mh_idw)) f4(mh_idw$estimate[1]) else "--",
              f4(r_knn["rho"]),
              if (has_idw) f4(r_idw["rho"]) else "--"),
    p = c(fmtp(c7$moran$p.value),
          if (has_idw) fmtp(moran_idw$p.value) else "--",
          if (!is.null(mh_knn)) fmtp(mh_knn$p.value) else "--",
          if (has_idw && !is.null(mh_idw)) fmtp(mh_idw$p.value) else "--",
          fmtp(r_knn["p"]),
          if (has_idw) fmtp(r_idw["p"]) else "--"),
    stringsAsFactors = FALSE)

  tex_tab(mor, c("Indicator", "Weights $w_{ij}$", "Value", "p"), "llrr",
          "Residual spatial autocorrelation (Moran) and SAR, 2 weight matrices", "tab:spatial")
})

# ================= TABLE : block CV vs random CV ==================================
section("TABLE - Block CV vs random CV", {
  cv <- c7$tab_cv
  gcol <- function(nm) if (nm %in% names(cv)) cv[[nm]] else rep(NA_real_, nrow(cv))
  has_w   <- "mse_ponderee" %in% names(cv)
  has_mae <- "mae" %in% names(cv)

  cv2 <- data.frame(
    Model    = cv$modele,
    Split    = cv$decoupage,
    MSE      = f3(cv$mse),
    MSE_pond = if (has_w) f3(gcol("mse_ponderee")) else "--",
    MAE      = if (has_mae) f3(gcol("mae")) else "--",
    skill    = if ("skill_vs_naive" %in% names(cv)) f3(gcol("skill_vs_naive")) else "--",
    stringsAsFactors = FALSE)

  tex_tab(cv2, c("Model", "Split", "MSE", "MSE pooled", "MAE", "skill"), "llrrrr",
          "Cross-validation with spatial blocks vs random folds (Poisson and Hurdle)", "tab:cv")
})

# ================= TABLE CT : Cameron-Trivedi (grouped) ==========================
section("TABLE CT - Cameron-Trivedi (grouped)", {
  ct_rob <- if (!is.null(c7) && !is.null(c7$ct_rob)) c7$ct_rob else
    tryCatch(readRDS(file.path(DOSSIER_OUT, "ct_rob.rds")), error = function(e) NULL)
  if (is.null(ct_rob)) stop("ct_rob not found")
  rownames(ct_rob) <- NULL
  is_nb2 <- grepl("NB2", ct_rob$trafo)

  cl_levels <- c("iid", "dept", "region_acad", "bloc")
  cl_lab <- c(iid = "iid", dept = "department", region_acad = "region-academy",
              bloc = "spatial blocks (k=10)")
  get1 <- function(cl, nb2, field) {
    if (cl == "iid") return(ct_rob[[field]][is_nb2 == nb2][1])
    sel <- ct_rob$cluster == cl & is_nb2 == nb2
    if (!any(sel)) return(NA_real_)
    ct_rob[[field]][sel][1]
  }
  fld <- function(cl) if (cl == "iid") c("z_iid", "p_iid") else c("z_cl", "p_cl")
  wide <- do.call(rbind, lapply(cl_levels, function(cl) {
    f <- fld(cl)
    data.frame(Clustering = cl_lab[[cl]],
               G      = if (cl == "iid") nrow(d_mod) else get1(cl, TRUE, "G"),
               z_nb2  = get1(cl, TRUE,  f[1]), p_nb2  = get1(cl, TRUE,  f[2]),
               z_nb1  = get1(cl, FALSE, f[1]), p_nb1  = get1(cl, FALSE, f[2]))
  }))

  cat("\n% ============================================================\n% TABLE CT (grouped)\n% ============================================================\n")
  cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
  cat("  \\caption{Cameron--Trivedi dispersion test on the Poisson M4 (N = ", nrow(d_mod), ").}\n", sep = "")
  cat("  \\label{tab:ct}\n  \\begin{tabular}{lrrrrr}\n    \\toprule\n")
  cat("    Clustering & $G$ & \\multicolumn{2}{c}{NB2: $g(\\mu)=\\mu^2$} & \\multicolumn{2}{c}{NB1: $g(\\mu)=\\mu$} \\\\\n")
  cat("    \\cmidrule(lr){3-4} \\cmidrule(lr){5-6}\n")
  cat("    & & $z$ & $p$ & $z$ & $p$ \\\\\n")
  cat("    \\midrule\n")
  for (i in seq_len(nrow(wide))) {
    r <- wide[i, ]
    cat("    ", r$Clustering, " & ", f0(r$G), " & ",
        f3(r$z_nb2), " & ", fmtp(r$p_nb2), stars(r$p_nb2), " & ",
        f3(r$z_nb1), " & ", fmtp(r$p_nb1), stars(r$p_nb1), " \\\\\n", sep = "")
  }
  cat("    \\bottomrule\n")
  cat("    \\multicolumn{6}{l}{\\footnotesize HC1 cluster-robust SE. N = ", nrow(d_mod), " cities.} \\\\\n", sep = "")
  cat("  \\end{tabular}\n\\end{table}\n")
  cat("\n% -- quick check (text) --\n"); print(wide, row.names = FALSE, digits = 3)
  
  
#Sensibilité et seuil de correlation geo
  
  # ============ TABLE : correlogram of M4 residuals by distance band ==============
  section("TABLE - Correlogram (M4 residuals, Moran I by distance band)", {
    ck4b <- tryCatch(readRDS(file.path(DOSSIER_OUT, "code7_4b_cv_sensibilite.rds")),
                     error = function(e) NULL)
    corr <- if (!is.null(ck4b) && !is.null(ck4b$corr)) ck4b$corr else {
      f <- file.path(DOSSIER_OUT, "tab_correlogramme.csv")
      if (!file.exists(f)) stop("run Code 7 v2 section 4b first")
      read.csv(f)
    }
    RANGE_KM <- if (!is.null(ck4b) && !is.null(ck4b$RANGE_KM)) ck4b$RANGE_KM else NA
    
    pfmt <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "$<0.001$",
                                                      ifelse(p > 0.99, "$>0.99$", sprintf("%.3f", p))))
    
    band_lab <- paste0(corr$d1, "--", corr$d2, " km")
    col_I   <- f4(corr$I);  col_p  <- paste0(pfmt(corr$p),  stars(corr$p))
    col_IsP <- f4(corr$I_sP); col_psP <- paste0(pfmt(corr$p_sP), stars(corr$p_sP))
    
    sig <- !is.na(corr$p) & corr$p < 0.05
    last_sig <- if (any(sig)) max(which(sig)) else 0L
    
    cat("\n% ============================================================\n")
    cat("% TABLE : Correlogram of the M4 residuals\n% ============================================================\n")
    cat("\\begin{table}[htbp]\n  \\centering\n  \\small\n")
    cat("  \\caption{Correlogram of the M4 residuals: Moran's $I$ by distance band. Positive and significant up to 200 km, non-significant beyond.}\n")
    cat("  \\label{tab:correlogram}\n  \\begin{tabular}{lrrrrr}\n    \\toprule\n")
    cat("    Distance band & Moran $I$ & p & Moran $I$ (excl. Paris) & p (excl. Paris) & \\\\\n")
    cat("    \\midrule\n")
    for (k in seq_len(nrow(corr))) {
      cat("    ", band_lab[k], " & ", col_I[k], " & ", col_p[k], " & ",
          col_IsP[k], " & ", col_psP[k], " \\\\\n", sep = "")
      if (k == last_sig) cat("    \\midrule\n")   # separates significant range from the rest
    }
    cat("    \\bottomrule\n")
    cat("    \\multicolumn{6}{l}{\\footnotesize Pearson residuals of the Poisson M4 (without FE); permutation test, 199 permutations. ",
        "N = ", nrow(d_mod), " cities.", if (!is.na(RANGE_KM)) paste0(" Retained range: ", RANGE_KM, " km.") else "", "} \\\\\n", sep = "")
    cat("  \\end{tabular}\n\\end{table}\n")
  })