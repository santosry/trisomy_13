source("R/00_config.R")
suppressPackageStartupMessages({library(microdatasus); library(dplyr); library(tidyr); library(stringr); library(purrr)})
source("R/utils.R")

read_cache <- function(sistema) {
  fs <- list.files(dirs[[paste0("cache_", sistema)]], pattern="\\.rds$", full.names=TRUE)
  if (!length(fs)) return(tibble())
  bind_rows(lapply(fs, readRDS))
}

manifest <- bind_rows(lapply(list.files("data", pattern="^manifest_.*csv$", full.names=TRUE),
                             read_csv, show_col_types=FALSE)) %>%
  filter(status=="ok") %>% distinct(sistema, uf, ano, mes, .keep_all=TRUE)

# ---------- SINASC ----------
s_raw <- read_cache("sinasc")
if (nrow(s_raw)) {
  s_raw <- s_raw %>% filter(ano %in% anos_sinasc)
  peso_raw <- as.numeric(s_raw$PESO)
  s <- process_sinasc(s_raw, municipality_data=FALSE)
  s <- s %>% mutate(
    uf = factor(uf, levels=ufs), ano = as.integer(ano),
    cid = clean_cid(CODANOMAL),
    patau = cid %in% PATAU,
    edwards = cid %in% EDWARDS,
    tipo = factor(ifelse(patau, lab_cid[cid], NA), levels=unname(lab_cid[PATAU])),
    idade_mae = as.numeric(as.character(IDADEMAE)),
    faixa_mae = cut(idade_mae, c(-Inf,19,24,29,34,39,Inf),
                    labels=c("<20","20-24","25-29","30-34","35-39","40+")),
    escolaridade = ESCMAE,
    raca_mae = RACACORMAE,
    peso_g = peso_raw,
    baixo_peso = peso_g < 2500,
    muito_baixo_peso = peso_g < 1500,
    sem_gest = as.numeric(SEMAGESTAC),
    prematuro = factor(ifelse(!is.na(sem_gest), sem_gest < 37,
                       as.character(GESTACAO) %in% c("Menos de 22 semanas","22 a 27 semanas","28 a 31 semanas","32 a 36 semanas")), levels=c(FALSE,TRUE), labels=c("Não","Sim")),
    apgar5_baixo = as.numeric(APGAR5) < 7,
    sexo = SEXO, parto = PARTO, gravidez = GRAVIDEZ,
    consultas = CONSULTAS,
    num_gest = as.numeric(QTDGESTANT),
    parto_vaginal = as.character(PARTO)=="Vaginal"
  )
  saveRDS(s, "data/processed/sinasc_q91.rds")
  # denominadores
  den <- manifest %>% filter(sistema=="sinasc") %>% group_by(uf, ano) %>%
    summarise(nascidos = sum(n_total), .groups="drop")
  write_csv(den, "data/processed/denominador_sinasc.csv")
  cat("SINASC:", nrow(s), "Q91;", sum(s$patau, na.rm=TRUE), "Patau\n")
}

# ---------- SIM ----------
m_raw <- read_cache("sim")
if (nrow(m_raw)) {
  m_raw <- m_raw %>% filter(ano %in% anos_sim)
  m <- process_sim(m_raw, municipality_data=FALSE)
  m$.id <- seq_len(nrow(m))
  cause_cols <- intersect(c("CAUSABAS","LINHAA","LINHAB","LINHAC","LINHAD","LINHAII","CAUSABAS_O"), names(m))
  m <- m %>% mutate(
    uf = factor(uf, levels=ufs), ano = as.integer(ano),
    cid_under = clean_cid(CAUSABAS),
    patau_under = cid_under %in% PATAU,
    edwards_under = cid_under %in% EDWARDS,
    patau_any = apply(m[cause_cols], 1, function(z) any(clean_cid(z) %in% PATAU)),
    idade_dias = coalesce(as.numeric(IDADEminutos)/1440, as.numeric(IDADEhoras)/24, as.numeric(IDADEdias),
                          as.numeric(IDADEmeses)*30.4375, as.numeric(IDADEanos)*365.25),
    faixa_idade = case_when(
      as.character(TIPOBITO)=="Fetal" ~ "Fetal",
      is.na(idade_dias) ~ "Ignorado",
      idade_dias < 7 ~ "Neonatal precoce (0-6d)",
      idade_dias < 28 ~ "Neonatal tardio (7-27d)",
      idade_dias < 365.25 ~ "Pós-neonatal (28-364d)",
      idade_dias < 5*365.25 ~ "1-4 anos",
      TRUE ~ "5+ anos"),
    faixa_idade = factor(faixa_idade, levels=c("Fetal","Neonatal precoce (0-6d)",
      "Neonatal tardio (7-27d)","Pós-neonatal (28-364d)","1-4 anos","5+ anos","Ignorado")),
    peso_g = as.numeric(PESO),
    faixa_peso = cut(peso_g, c(-Inf,999,1499,2499,3999,Inf),
                     labels=c("<1000g","1000-1499g","1500-2499g","2500-3999g","4000g+")),
    sem_gest = if ("SEMAGESTAC" %in% names(m)) as.numeric(SEMAGESTAC) else NA_real_,
    faixa_gest = ifelse(!is.na(sem_gest),
                        as.character(cut(sem_gest, c(-Inf,27,31,36,41,Inf),
                                         labels=c("<28s","28-31s","32-36s","37-41s","42s+"))),
                        as.character(GESTACAO)),
    tipo_under = factor(ifelse(patau_under, lab_cid[cid_under], NA), levels=unname(lab_cid[PATAU])),
    assistencia = ASSISTMED, cirurgia = CIRURGIA, necropsia = NECROPSIA,
    local_obito = LOCOCOR
  )
  # causas longas
  long <- m %>% mutate(.id=row_number()) %>% select(.id, all_of(cause_cols)) %>%
    pivot_longer(-.id, values_to="cid") %>% mutate(cid=clean_cid(cid)) %>%
    filter(!is.na(cid)) %>% distinct(.id, cid)
  # remove Q91 para fenotipos "outros"
  lf <- long %>% filter(!is_q91(cid))
  for (g in names(pheno_groups)) lf[[g]] <- str_detect(lf$cid, pheno_groups[[g]])
  for (g in names(pheno_specific)) lf[[g]] <- str_detect(lf$cid, pheno_specific[[g]])
  for (g in names(clinical_specific)) lf[[g]] <- str_detect(lf$cid, clinical_specific[[g]])
  flag_cols <- c(names(pheno_groups), names(pheno_specific), names(clinical_specific))
  flags <- lf %>% group_by(.id) %>% summarise(across(all_of(flag_cols), any), .groups="drop")
  m <- m %>% left_join(flags, by=".id")
  for (v in flag_cols) m[[v]][is.na(m[[v]])] <- FALSE
  m$pheno_any <- rowSums(m[, names(pheno_groups), drop=FALSE], na.rm=TRUE) > 0
  saveRDS(m, "data/processed/sim_q91.rds")
  saveRDS(long, "data/processed/sim_causas_longas.rds")
  cat("SIM:", nrow(m), "Q91;", sum(m$patau_under, na.rm=TRUE), "Patau como causa básica;",
      sum(m$patau_any, na.rm=TRUE), "Patau em qualquer linha\n")
}

# ---------- SIH ----------
h_raw <- read_cache("sih")
if (nrow(h_raw)) {
  h_raw <- h_raw %>% filter(ano %in% anos_sih)
  h <- process_sih(h_raw, information_system="SIH-RD", municipality_data=FALSE)
  h$.id <- seq_len(nrow(h))
  dc <- intersect(c("DIAG_PRINC","DIAG_SECUN", paste0("DIAGSEC",1:9)), names(h))
  h <- h %>% mutate(
    uf = factor(uf, levels=ufs), ano=as.integer(ano), mes=as.integer(mes),
    diag_princ = clean_cid(DIAG_PRINC),
    patau_princ = diag_princ %in% PATAU,
    patau_any = apply(h[dc], 1, function(z) any(clean_cid(z) %in% PATAU)),
    idade_dias = case_when(
      COD_IDADE=="Dias" ~ as.numeric(IDADE),
      COD_IDADE=="Meses" ~ as.numeric(IDADE)*30.4375,
      COD_IDADE=="Anos" ~ as.numeric(IDADE)*365.25,
      COD_IDADE=="Centena de anos (100 + idade)" ~ (100+as.numeric(IDADE))*365.25,
      TRUE ~ NA_real_),
    faixa_idade = case_when(
      is.na(idade_dias) ~ "Ignorado", idade_dias < 28 ~ "<28 dias",
      idade_dias < 365.25 ~ "28-364 dias", idade_dias < 5*365.25 ~ "1-4 anos",
      idade_dias < 18*365.25 ~ "5-17 anos", TRUE ~ "18+ anos"),
    faixa_idade = factor(faixa_idade, levels=c("<28 dias","28-364 dias","1-4 anos","5-17 anos","18+ anos","Ignorado")),
    uti = !is.na(UTI_MES_TO) & UTI_MES_TO > 0,
    obito = as.character(MORTE)=="Sim",
    custo = as.numeric(VAL_TOT),
    permanencia = as.numeric(DIAS_PERM),
    eletivo = as.character(CAR_INT)=="Eletivo",
    raca = RACA_COR, sexo = SEXO
  )
  longh <- h %>% mutate(.id=row_number()) %>% select(.id, all_of(dc)) %>%
    pivot_longer(-.id, values_to="cid") %>% mutate(cid=clean_cid(cid)) %>%
    filter(!is.na(cid), !is_q91(cid)) %>% distinct(.id, cid)
  for (g in names(pheno_groups)) longh[[g]] <- str_detect(longh$cid, pheno_groups[[g]])
  for (g in names(pheno_specific)) longh[[g]] <- str_detect(longh$cid, pheno_specific[[g]])
  flag_cols <- c(names(pheno_groups), names(pheno_specific))
  flagsh <- longh %>% group_by(.id) %>% summarise(across(all_of(flag_cols), any), .groups="drop")
  h <- h %>% left_join(flagsh, by=".id")
  for (v in flag_cols) h[[v]][is.na(h[[v]])] <- FALSE
  saveRDS(h, "data/processed/sih_q91.rds")
  saveRDS(longh, "data/processed/sih_diag_longos.rds")
  cat("SIH:", nrow(h), "Q91;", sum(h$patau_princ, na.rm=TRUE), "Patau como diagnóstico principal\n")
}
cat("PROCESSAMENTO CONCLUIDO\n")
