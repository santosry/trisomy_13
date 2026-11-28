source("R/00_config.R"); source("R/utils.R")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr); library(forcats); library(scales); library(stringr); library(purrr)})

dir.create(dirs$tables, showWarnings=FALSE, recursive=TRUE)
dir.create(dirs$figures, showWarnings=FALSE, recursive=TRUE)
theme_set(theme_minimal(base_size=11))

save_tab <- function(x, nome) {
  x <- x %>% mutate(across(where(is.numeric), ~ if (is.integer(.x)) .x else round(.x, 3)))
  write_csv(x, file.path(dirs$tables, paste0(nome, ".csv")))
}
pct <- function(k,n) ifelse(n>0, k/n, NA_real_)

# ===================== SINASC =====================
if (file.exists("data/processed/sinasc_q91.rds")) {
  s <- readRDS("data/processed/sinasc_q91.rds")
  den <- read_csv("data/processed/denominador_sinasc.csv", show_col_types=FALSE) %>% filter(ano %in% anos_sinasc)
  sp <- s %>% filter(patau)
  cnt <- sp %>% count(uf, ano, name="patau_n")
  prev <- den %>% left_join(cnt, by=c("uf","ano")) %>% mutate(
    patau_n = replace_na(patau_n, 0L),
    taxa_10k = patau_n/nascidos*10000,
    li = map2_dbl(patau_n, nascidos, ~ci_poisson(.x,.y)[1]*10000),
    ls = map2_dbl(patau_n, nascidos, ~ci_poisson(.x,.y)[2]*10000)
  )
  save_tab(prev, "sinasc_prevalencia_uf_ano")

  # subtipos
  sub <- sp %>% count(cid, tipo, uf) %>% group_by(uf) %>% mutate(pct=100*n/sum(n)) %>% ungroup()
  save_tab(sub, "sinasc_subtipos_uf")
  sub_geral <- sp %>% count(cid, tipo) %>% mutate(pct=100*n/sum(n))
  save_tab(sub_geral, "sinasc_subtipos_geral")

  # caracteristicas
  desc <- function(df, var, label) {
    x <- df[[var]]
    if (is.numeric(x)) {
      tibble(variavel=label, categoria="mediana (IQR)",
             n=sum(!is.na(x)), valor=as.character(sprintf("%.1f (%.1f-%.1f)", median(x,na.rm=TRUE),
                                             quantile(x,.25,na.rm=TRUE), quantile(x,.75,na.rm=TRUE))))
    } else {
      t <- table(x, useNA="no")
      if (!length(t)) return(tibble(variavel=label, categoria=NA_character_, n=0L, valor=NA_character_))
      tibble(variavel=label, categoria=names(t), n=as.integer(t), valor=as.character(fmt_pct(as.integer(t)/sum(t))))
    }
  }
  carac <- bind_rows(
    desc(sp,"idade_mae","Idade materna (anos)"),
    desc(sp,"faixa_mae","Faixa etária materna"),
    desc(sp,"escolaridade","Escolaridade materna"),
    desc(sp,"raca_mae","Raça/cor materna"),
    desc(sp,"sem_gest","Idade gestacional (semanas)"),
    desc(sp,"prematuro","Prematuridade"),
    desc(sp,"peso_g","Peso ao nascer (g)"),
    desc(sp,"baixo_peso","Baixo peso (<2500 g)"),
    desc(sp,"muito_baixo_peso","Muito baixo peso (<1500 g)"),
    desc(sp,"sexo","Sexo do recém-nascido"),
    desc(sp,"parto","Tipo de parto"),
    desc(sp,"gravidez","Tipo de gravidez"),
    desc(sp,"apgar5_baixo","APGAR 5 min < 7"),
    desc(sp,"consultas","Consultas pré-natais"),
    desc(sp,"num_gest","Número de gestações")
  )
  save_tab(carac, "sinasc_caracteristicas")

  # figuras
  g1 <- ggplot(prev, aes(ano, taxa_10k, color=uf)) + geom_line(linewidth=.8) + geom_point(size=1.6) +
    scale_x_continuous(breaks=pretty_breaks()) + labs(x="Ano do nascimento", y="Casos por 10.000 nascidos vivos",
    title="Prevalência ao nascer de Patau (Q91.4-Q91.7)", color="UF") + theme(legend.position="bottom")
  ggsave(file.path(dirs$figures,"sinasc_prevalencia.png"), g1, width=8, height=4.5, dpi=300)

  g2 <- ggplot(sub_geral, aes(fct_reorder(tipo,n), n, fill=tipo)) + geom_col(show.legend=FALSE) +
    coord_flip() + labs(x=NULL, y="Nascidos vivos", title="Subtipos de Patau no SINASC (2020-2024)")
  ggsave(file.path(dirs$figures,"sinasc_subtipos.png"), g2, width=8, height=4, dpi=300)

  g3 <- ggplot(sp %>% filter(!is.na(idade_mae)), aes(idade_mae)) + geom_histogram(binwidth=1, fill="#2c7fb8", color="white") +
    labs(x="Idade materna (anos)", y="Nascidos vivos", title="Idade materna nos casos de Patau")
  ggsave(file.path(dirs$figures,"sinasc_idade_materna.png"), g3, width=7, height=4, dpi=300)
}

# ===================== SIM =====================
if (file.exists("data/processed/sim_q91.rds")) {
  m <- readRDS("data/processed/sim_q91.rds")
  den <- read_csv("data/processed/denominador_sinasc.csv", show_col_types=FALSE) %>% filter(ano %in% anos_sinasc)
  mp <- m %>% filter(patau_under)

  # contagens e mortalidade
  cnt <- mp %>% filter(as.character(TIPOBITO)!="Fetal") %>% count(uf, ano, name="obitos")
  mort <- den %>% left_join(cnt, by=c("uf","ano")) %>% mutate(
    obitos=replace_na(obitos,0L), taxa_100k=obitos/nascidos*1e5,
    li=map2_dbl(obitos,nascidos,~ci_poisson(.x,.y)[1]*1e5),
    ls=map2_dbl(obitos,nascidos,~ci_poisson(.x,.y)[2]*1e5))
  save_tab(mort, "sim_mortalidade_uf_ano")

  tab_idade <- mp %>% count(faixa_idade) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_idade, "sim_faixa_idade")
  tab_tipo <- mp %>% count(tipo_under) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_tipo, "sim_subtipos")
  tab_local <- mp %>% count(local_obito) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_local, "sim_local_obito")
  tab_clin <- bind_rows(
    mp %>% count(assistencia) %>% transmute(categoria=assistencia, n, variavel="Assistência médica"),
    mp %>% count(cirurgia) %>% transmute(categoria=cirurgia, n, variavel="Cirurgia"),
    mp %>% count(necropsia) %>% transmute(categoria=necropsia, n, variavel="Necropsia")
  ) %>% group_by(variavel) %>% mutate(pct=100*n/sum(n)) %>% ungroup()
  save_tab(tab_clin, "sim_dados_clinicos")

  # fenomenos: grupos e especificos
  flag_groups <- names(pheno_groups); flag_spec <- names(pheno_specific); flag_clin <- names(clinical_specific)
  res <- tibble()
  for (v in c(flag_groups, flag_spec, flag_clin)) {
    if (!v %in% names(mp)) next
    k <- sum(mp[[v]], na.rm=TRUE); n_total <- nrow(mp); ci <- ci_wilson(k,n_total)
    res <- bind_rows(res, tibble(fenotipo=v, n=k, N=n_total, pct=100*k/n_total, li=100*ci[1], ls=100*ci[2]))
  }
  res <- res %>% arrange(desc(n))
  save_tab(res, "sim_fenotipos")
  write_csv(res %>% filter(fenotipo %in% flag_groups | fenotipo %in% flag_clin) %>% slice_max(n, n=20),
            file.path(dirs$tables,"sim_fenotipos_top.csv"))

  g4 <- ggplot(mp %>% count(faixa_idade) %>% filter(n>0), aes(fct_reorder(faixa_idade,n), n)) + geom_col(fill="#d95f0e") +
    coord_flip() + labs(x=NULL,y="Óbitos",title="Idade ao óbito nos casos de Patau (causa básica)")
  ggsave(file.path(dirs$figures,"sim_faixa_idade.png"), g4, width=8, height=4, dpi=300)

  top <- res %>% filter(fenotipo %in% flag_groups) %>% slice_max(n, n=12)
  g5 <- ggplot(top, aes(fct_reorder(fenotipo,n), n)) + geom_col(fill="#756bb1") + coord_flip() +
    labs(x=NULL,y="Óbitos com menção",title="Fenótipos/malformações associadas (SIM, causas múltiplas)")
  ggsave(file.path(dirs$figures,"sim_fenotipos.png"), g5, width=9, height=5, dpi=300)
}

# ===================== SIH =====================
if (file.exists("data/processed/sih_q91.rds")) {
  h <- readRDS("data/processed/sih_q91.rds")
  hp <- h %>% filter(patau_any)
  resumo <- hp %>% summarise(
    internacoes=n(), pacientes_aih=n_distinct(N_AIH), obitos=sum(obito,na.rm=TRUE),
    uti=sum(uti,na.rm=TRUE), permanencia_mediana=median(permanencia,na.rm=TRUE),
    custo_mediano=median(custo,na.rm=TRUE), custo_total=sum(custo,na.rm=TRUE))
  save_tab(resumo, "sih_resumo")
  tab_princ <- hp %>% count(patau_princ) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_princ, "sih_patau_principal_secundario")
  tab_idade_h <- hp %>% count(faixa_idade) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_idade_h, "sih_faixa_idade")
  tab_sexo <- hp %>% count(sexo) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_sexo, "sih_sexo")
  tab_raca <- hp %>% count(raca) %>% mutate(pct=100*n/sum(n))
  save_tab(tab_raca, "sih_raca")

  flag_groups <- names(pheno_groups); flag_spec <- names(pheno_specific)
  res <- tibble()
  for (v in c(flag_groups, flag_spec)) {
    if (!v %in% names(hp)) next
    k <- sum(hp[[v]], na.rm=TRUE); n_total <- nrow(hp); ci <- ci_wilson(k,n_total)
    res <- bind_rows(res, tibble(fenotipo=v,n=k,N=n_total,pct=100*k/n_total,li=100*ci[1],ls=100*ci[2]))
  }
  res <- res %>% arrange(desc(n)); save_tab(res, "sih_fenotipos")

  # procedimentos
  data(sigtab, package="microdatasus")
  proc <- hp %>% mutate(PROC_REA=as.character(PROC_REA)) %>% left_join(sigtab, by=c("PROC_REA"="COD")) %>%
    count(nome_proced, sort=TRUE) %>% slice_head(n=20)
  save_tab(proc, "sih_procedimentos_top")

  g6 <- ggplot(res %>% filter(fenotipo %in% flag_groups) %>% slice_max(n,n=12), aes(fct_reorder(fenotipo,n), n)) +
    geom_col(fill="#31a354") + coord_flip() + labs(x=NULL,y="Internações com menção",title="Fenótipos em internações por Patau (SIH)")
  ggsave(file.path(dirs$figures,"sih_fenotipos.png"), g6, width=9, height=5, dpi=300)
  g7 <- ggplot(proc, aes(fct_reorder(str_trunc(nome_proced,50),n), n)) + geom_col(fill="#3182bd") + coord_flip() +
    labs(x=NULL,y="AIHs",title="Procedimentos mais frequentes (SIH)")
  ggsave(file.path(dirs$figures,"sih_procedimentos.png"), g7, width=9, height=6, dpi=300)
}

cat("ANALISE CONCLUIDA\n")
