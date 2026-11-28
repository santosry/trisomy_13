# Figuras no padrao visual Cell Press (rotulos em portugues, somente PNG)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(forcats)
  library(scales); library(ragg); library(purrr)
})
source("R/00_config.R"); source("R/utils.R")

outdir <- "outputs/figures/cellpress"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---- paleta e tema Cell Press ----
cp <- c(
  blue   = "#3C5488",
  red    = "#E64B35",
  teal   = "#00A087",
  sky    = "#4DBBD5",
  lilac  = "#8491B4",
  peach  = "#F39B7F",
  grey   = "#4D4D4D"
)

theme_cellpress <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line         = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks.length = unit(1.5, "pt"),
      axis.text         = element_text(size = 6.5, colour = "black"),
      axis.title        = element_text(size = 7, colour = "black"),
      plot.title        = element_text(size = 8, face = "bold", hjust = 0, margin = margin(b = 1)),
      plot.subtitle     = element_text(size = 6.5, colour = "grey30", hjust = 0, margin = margin(b = 4)),
      plot.tag          = element_text(size = 10, face = "bold", hjust = 0, vjust = 1),
      plot.tag.position = "topleft",
      legend.title      = element_blank(),
      legend.text       = element_text(size = 6.5),
      legend.key.size   = unit(8, "pt"),
      legend.position   = "top",
      legend.justification = "left",
      legend.margin     = margin(0, 0, 0, 0),
      panel.grid        = element_blank(),
      plot.margin       = margin(10, 5, 4, 4)
    )
}

save_png <- function(p, name, width_mm, height_mm) {
  ggsave(
    file.path(outdir, paste0(name, ".png")), p,
    width = width_mm / 25.4, height = height_mm / 25.4,
    dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# ---- dados ----
sim  <- readRDS("data/processed/sim_q91.rds")
sina <- readRDS("data/processed/sinasc_q91.rds")
sim_p  <- sim %>% filter(patau_under)
sina_p <- sina %>% filter(patau)

# ============================================================
# A. Fenotipos e condicoes clinicas (SIM, causas multiplas)
# ============================================================
cnt <- c(
  "Cardiopatias congênitas (Q20–Q28)" =
    sum(sim_p[["Cardiopatias congênitas (Q20-Q28)"]], na.rm = TRUE),
  "Sepse (A41/P36)" =
    sum(sim_p[["Sepse (A41)"]] | sim_p[["Sepse neonatal (P36)"]], na.rm = TRUE),
  "Malformações múltiplas/síndromes (Q85–Q89)" =
    sum(sim_p[["Síndromes/malformações múltiplas (Q85-Q89)"]], na.rm = TRUE),
  "Malformações do SNC (Q00–Q07)" =
    sum(sim_p[["Malformações do SNC (Q00-Q07)"]], na.rm = TRUE),
  "Prematuridade (P07)" =
    sum(sim_p[["Prematuridade (P07)"]], na.rm = TRUE),
  "Insuficiência respiratória (J96)" =
    sum(sim_p[["Insuficiência respiratória (J96)"]], na.rm = TRUE),
  "Malformações osteomusculares (Q65–Q79)" =
    sum(sim_p[["Malformações osteomusculares (Q65-Q79)"]], na.rm = TRUE),
  "Pneumonia (J12–J18)" =
    sum(sim_p[["Pneumonia (J12-J18)"]], na.rm = TRUE),
  "Fenda labial/palatal (Q35–Q37)" =
    sum(sim_p[["Fenda labial/palatal (Q35-Q37)"]], na.rm = TRUE),
  "Choque (R57)" =
    sum(sim_p[["Choque (R57)"]], na.rm = TRUE),
  "Malformações urinárias (Q60–Q64)" =
    sum(sim_p[["Malformações urinárias (Q60-Q64)"]], na.rm = TRUE),
  "Outras anomalias cromossômicas (Q90–Q99)" =
    sum(sim_p[["Outras anomalias cromossômicas (Q90-Q99)"]], na.rm = TRUE)
)

N_sim <- nrow(sim_p)
dfA <- tibble(fenotipo = names(cnt), n = as.integer(cnt), N = N_sim) %>%
  mutate(
    pct = 100 * n / N,
    li  = map2_dbl(n, N, ~ 100 * ci_wilson(.x, .y)[1]),
    ls  = map2_dbl(n, N, ~ 100 * ci_wilson(.x, .y)[2]),
    grupo = ifelse(
      fenotipo %in% c(
        "Cardiopatias congênitas (Q20–Q28)",
        "Malformações múltiplas/síndromes (Q85–Q89)",
        "Malformações do SNC (Q00–Q07)",
        "Malformações osteomusculares (Q65–Q79)",
        "Fenda labial/palatal (Q35–Q37)",
        "Malformações urinárias (Q60–Q64)",
        "Outras anomalias cromossômicas (Q90–Q99)"),
      "Anomalias congênitas", "Condições clínicas"),
    fenotipo = fct_reorder(fenotipo, pct)
  )

pA <- ggplot(dfA, aes(x = pct, y = fenotipo, colour = grupo)) +
  geom_linerange(aes(xmin = li, xmax = ls), linewidth = 0.4, colour = "grey35") +
  geom_point(size = 2.1) +
  geom_text(aes(x = ls + 1.8, label = sprintf("%.1f%% (n=%d)", pct, n)),
            hjust = 0, size = 2.0, colour = "black") +
  scale_colour_manual(values = c("Anomalias congênitas" = cp[["blue"]],
                                 "Condições clínicas" = cp[["red"]])) +
  scale_x_continuous(limits = c(0, max(dfA$ls) + 23),
                     breaks = seq(0, 60, 10),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(
    x = "Óbitos com menção (%)", y = NULL,
    title = "Fenótipos e condições clínicas em óbitos por síndrome de Patau",
    subtitle = sprintf("SIM, Sudeste do Brasil, 2020–2024; n = %d; causas múltiplas", N_sim),
    tag = "D"
  ) +
  theme_cellpress() +
  theme(legend.position = "top",
        plot.margin = margin(10, 20, 4, 4))

# ============================================================
# B. Subtipos de Patau (SINASC)
# ============================================================
dfB <- sina_p %>%
  count(cid, tipo) %>%
  mutate(
    pct = 100 * n / sum(n),
    label = recode(cid,
      Q914 = "T13, não-disjunção meiótica",
      Q915 = "T13, mosaicismo",
      Q916 = "T13, translocação",
      Q917 = "T13, não especificada"),
    label = fct_reorder(label, n)
  )

pB <- ggplot(dfB, aes(x = label, y = n, fill = cid)) +
  geom_col(width = 0.68, colour = NA) +
  geom_text(aes(y = n, label = sprintf("%d (%.1f%%)", n, pct)),
            hjust = 0, size = 2.1, nudge_y = 1.2) +
  scale_fill_manual(values = c(Q914 = cp[["red"]], Q915 = cp[["sky"]],
                               Q916 = cp[["teal"]], Q917 = cp[["blue"]]), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +
  coord_flip() +
  labs(
    x = NULL, y = "Nascidos vivos",
    title = "Subtipos da síndrome de Patau em nascidos vivos",
    subtitle = sprintf("SINASC, Sudeste do Brasil, 2020–2024; n = %d", nrow(sina_p)),
    tag = "B"
  ) +
  theme_cellpress()

# ============================================================
# C. Idade materna (SINASC)
# ============================================================
mae <- sina_p %>% filter(!is.na(idade_mae))
med <- median(mae$idade_mae)

pC <- ggplot(mae, aes(x = idade_mae)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = cp[["blue"]],
                 colour = NA, alpha = 0.92) +
  geom_vline(xintercept = med, linetype = "dashed",
             colour = cp[["red"]], linewidth = 0.45) +
  annotate("text", x = med - 1.1, y = Inf, label = sprintf("Mediana %.0f anos", med),
           hjust = 1, vjust = 1.4, size = 2.2, colour = cp[["red"]]) +
  scale_x_continuous(breaks = seq(15, 45, 5)) +
  coord_cartesian(xlim = c(15, 49)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(
    x = "Idade materna (anos)", y = "Nascidos vivos",
    title = "Idade materna em nascimentos com Patau",
    subtitle = sprintf("SINASC, Sudeste do Brasil, 2020–2024; n = %d", nrow(mae)),
    tag = "C"
  ) +
  theme_cellpress() +
  theme(plot.margin = margin(10, 8, 4, 4))

# ============================================================
# D. Idade ao obito (SIM)
# ============================================================
age_map <- c(
  "Neonatal precoce (0-6d)" = "Neonatal precoce (0–6 d)",
  "Neonatal tardio (7-27d)" = "Neonatal tardio (7–27 d)",
  "Pós-neonatal (28-364d)"  = "Pós-neonatal (28–364 d)",
  "1-4 anos"                = "1–4 anos",
  "5+ anos"                 = "5+ anos",
  "Fetal"                   = "Fetal"
)

dfD <- sim_p %>%
  mutate(faixa_pt = recode(as.character(faixa_idade), !!!age_map)) %>%
  count(faixa_pt) %>%
  filter(n > 0) %>%
  mutate(
    pct = 100 * n / sum(n),
    faixa_pt = factor(faixa_pt,
      levels = rev(c("Neonatal precoce (0–6 d)", "Neonatal tardio (7–27 d)",
                     "Pós-neonatal (28–364 d)", "1–4 anos", "5+ anos", "Fetal")))
  )

pD <- ggplot(dfD, aes(x = faixa_pt, y = n)) +
  geom_col(fill = cp[["red"]], width = 0.68, colour = NA) +
  geom_text(aes(y = n, label = sprintf("%d (%.1f%%)", n, pct)),
            hjust = 0, size = 2.1, nudge_y = 2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  coord_flip() +
  labs(
    x = NULL, y = "Óbitos",
    title = "Idade ao óbito em casos de síndrome de Patau",
    subtitle = sprintf("SIM, Sudeste do Brasil, 2020–2024; n = %d; causa básica", N_sim),
    tag = "E"
  ) +
  theme_cellpress()

# ---- salvar somente PNG ----
save_png(pA, "figD_sim_fenotipos_cellpress", 170, 90)
save_png(pB, "figB_sinasc_subtipos_cellpress", 114, 70)
save_png(pC, "figC_sinasc_idade_materna_cellpress", 85, 70)
save_png(pD, "figE_sim_faixa_idade_cellpress", 114, 70)

cat("Figuras Cell Press (PNG, português) salvas em:", outdir, "\n")
