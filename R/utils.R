suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(ggplot2)
  library(readr); library(lubridate); library(forcats); library(scales)
})

clean_cid <- function(x) {
  x <- toupper(as.character(x))
  x <- gsub("[^A-Z0-9]", "", x)
  x[!nzchar(x) | x %in% c("0000","000","9999")] <- NA_character_
  x
}
is_patau <- function(x) clean_cid(x) %in% PATAU
is_edwards <- function(x) clean_cid(x) %in% EDWARDS
is_q91 <- function(x) grepl("^Q91", clean_cid(x))

ci_poisson <- function(x, n) {
  if (is.na(n) || n <= 0) return(c(NA, NA))
  c(qgamma(0.025, x + 0.5) / n, qgamma(0.975, x + 0.5) / n)
}
ci_wilson <- function(x, n) {
  if (is.na(n) || n <= 0) return(c(NA, NA))
  p <- x/n; z <- qnorm(0.975)
  den <- 1 + z^2/n
  c((p + z^2/(2*n) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/den,
    (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/den)
}
fmt_pct <- function(x, d = 1) {
  y <- sprintf(paste0("%.", d, "f"), 100*x)
  y[is.na(x)] <- "-"
  y <- sub("\\.", ",", y)
  ifelse(y == "-", y, paste0(y, "%"))
}
fmt_num <- function(x, d = 0) {
  y <- sprintf(paste0("%.", d, "f"), x)
  y[is.na(x)] <- "-"
  y <- sub("\\.", ",", y)
  y
}

# Rotulos dos subtipos
lab_cid <- c(
  Q910="T18 não-disjunção meiótica", Q911="T18 mosaicismo",
  Q912="T18 translocação", Q913="T18 não especificada",
  Q914="T13 não-disjunção meiótica", Q915="T13 mosaicismo",
  Q916="T13 translocação", Q917="T13 não especificada"
)

# Grupos fenotipicos por bloco CID-10 (para causas multiplas)
pheno_groups <- list(
  "Malformações do SNC (Q00-Q07)" = "Q0[0-7]",
  "Malformações de olho/face/pescoço (Q10-Q18)" = "Q1[0-8]",
  "Cardiopatias congênitas (Q20-Q28)" = "Q2[0-8]",
  "Malformações respiratórias (Q30-Q34)" = "Q3[0-4]",
  "Fenda labial/palatal (Q35-Q37)" = "Q3[5-7]",
  "Malformações digestivas (Q38-Q45)" = "Q(3[8-9]|4[0-5])",
  "Malformações genitais (Q50-Q56)" = "Q5[0-6]",
  "Malformações urinárias (Q60-Q64)" = "Q6[0-4]",
  "Malformações osteomusculares (Q65-Q79)" = "Q(6[5-9]|7[0-9])",
  "Malformações de pele/anexos (Q80-Q84)" = "Q8[0-4]",
  "Síndromes/malformações múltiplas (Q85-Q89)" = "Q8[5-9]",
  "Outras anomalias cromossômicas (Q90-Q99)" = "Q9[0-9]"
)
pheno_specific <- c(
  "Comunicação interventricular (Q21.0)"="Q210",
  "Comunicação interatrial (Q21.1)"="Q211",
  "Defeito septo atrioventricular (Q21.2)"="Q212",
  "Tetralogia de Fallot (Q21.3)"="Q213",
  "Transposição das grandes artérias (Q20.3)"="Q203",
  "Tronco arterial comum (Q20.0)"="Q200",
  "Pulmão único (Q33.3)"="Q333",
  "Holoprosencefalia (Q04.2)"="Q042",
  "Espinha bífida (Q05)"="^Q05",
  "Fenda palatina (Q35)"="^Q35",
  "Fenda labial (Q36)"="^Q36",
  "Polidactilia (Q69)"="^Q69",
  "Sindactilia (Q70)"="^Q70",
  "Hérnia diafragmática (Q79.0)"="Q790",
  "Onfalocele (Q79.2)"="Q792",
  "Gastrosquise (Q79.3)"="Q793",
  "Agenesia renal (Q60.0-Q60.2)"="^Q60",
  "Rim policístico (Q61)"="^Q61",
  "Hidronefrose (Q62.0)"="Q620",
  "Hipospadia (Q54)"="^Q54",
  "Pé torto congênito (Q66.0)"="Q660",
  "Luxação congênita do quadril (Q65)"="^Q65",
  "Acondroplasia (Q77.4)"="Q774",
  "Osteogênese imperfeita (Q78.0)"="Q780",
  "Síndrome de Potter (Q60.6)"="Q606"
)

# Condicoes clinicas nao-malformativas frequentes em obitos (SIM)
clinical_specific <- c(
  "Prematuridade (P07)"="^P07",
  "Baixo peso para idade gestacional (P05)"="^P05",
  "Desconforto respiratório do RN (P22)"="^P22",
  "Taquipneia transitória (P22.1)"="P221",
  "Sepse neonatal (P36)"="^P36",
  "Hemorragia intraventricular (P52)"="^P52",
  "Enterocolite necrosante (P77)"="^P77",
  "Icterícia neonatal (P59)"="^P59",
  "Pneumonia (J12-J18)"="^J1[2-8]",
  "Insuficiência respiratória (J96)"="^J96",
  "Sepse (A41)"="^A41",
  "Choque (R57)"="^R57",
  "Insuficiência renal aguda (N17)"="^N17",
  "Parada cardíaca (I46)"="^I46"
)
