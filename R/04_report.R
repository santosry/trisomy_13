suppressPackageStartupMessages({library(dplyr); library(readr); library(knitr)})
source("R/00_config.R")
t <- function(f) read_csv(file.path("outputs/tables", f), show_col_types=FALSE)
L <- c("# Síndrome de Patau no Sudeste — relatório descritivo\n",
       paste0("Gerado em ", format(Sys.time(), "%d/%m/%Y %H:%M"), ".\n"),
       "Definição de caso: CID-10 **Q91.4–Q91.7** (T13). Q91.0–Q91.3 são Edwards (T18) e foram excluídos.\n",
       "Fontes: SINASC, SIM e SIH/SUS, estados SP, RJ, MG e ES. Análises separadas (sem linkage).\n")

if (file.exists("outputs/tables/sinasc_prevalencia_uf_ano.csv")) {
  prev <- t("sinasc_prevalencia_uf_ano.csv"); sub <- t("sinasc_subtipos_geral.csv"); car <- t("sinasc_caracteristicas.csv")
  L <- c(L, "\n## 1. Nascidos vivos (SINASC)\n",
    sprintf("- Casos de Patau: **%d** nascidos vivos; %s nascidos vivos no denominador.\n", sum(prev$patau_n), format(sum(prev$nascidos), big.mark=".")),
    sprintf("- Prevalência global: **%.2f por 10.000** nascidos vivos (variação municipal/estadual conforme tabela).\n", sum(prev$patau_n)/sum(prev$nascidos)*1e4),
    "\n### Subtipos\n", paste(kable(sub, digits=1, format="markdown"), collapse="\n"),
    "\n### Características maternas e do recém-nascido\n", paste(kable(car, format="markdown"), collapse="\n"))
}
if (file.exists("outputs/tables/sim_fenotipos.csv")) {
  sf <- t("sim_subtipos.csv"); fi <- t("sim_faixa_idade.csv"); fen <- t("sim_fenotipos.csv"); cli <- t("sim_dados_clinicos.csv")
  top <- fen %>% filter(grepl("(", fenotipo, fixed=TRUE)) %>% slice_max(n, n=12)
  L <- c(L, "\n## 2. Óbitos (SIM)\n",
    sprintf("- Óbitos com Patau como causa básica: **%d**.\n", sum(sf$n)),
    sprintf("\n- Comparação: o SINASC registrou %d nascidos vivos com Patau, enquanto o SIM registrou %d óbitos. A diferença reflete o sub-registro de anomalias no SINASC e a ausência de linkage entre as fontes.\n", if (exists("prev")) sum(prev$patau_n) else NA_integer_, sum(sf$n)),
    "\n### Subtipos (causa básica)\n", paste(kable(sf, digits=1, format="markdown"), collapse="\n"),
    "\n### Idade ao óbito\n", paste(kable(fi, digits=1, format="markdown"), collapse="\n"),
    "\n### Fenótipos e condições associadas (causas múltiplas)\n", paste(kable(top, digits=1, format="markdown"), collapse="\n"),
    "\n### Dados clínicos\n", paste(kable(cli, digits=1, format="markdown"), collapse="\n"))
}
if (file.exists("outputs/tables/sih_resumo.csv")) {
  sr <- t("sih_resumo.csv"); sh <- t("sih_fenotipos.csv"); pr <- t("sih_procedimentos_top.csv")
  if (sum(sr$internacoes) >= 20) {
    L <- c(L, "\n## 3. Internações (SIH/SUS)\n",
      paste(kable(sr, digits=1, format="markdown"), collapse="\n"),
      "\n### Fenótipos (diagnósticos secundários)\n", paste(kable(sh %>% filter(n>0) %>% slice_max(n,n=15), digits=1, format="markdown"), collapse="\n"),
      "\n### Procedimentos mais frequentes\n", paste(kable(pr, format="markdown"), collapse="\n"))
  } else {
    L <- c(L, "\n## 3. Internações (SIH/SUS)\n",
      sprintf("- Download de SIH ainda **parcial** (%d internação/ões com Patau). Os resultados serão gerados quando o download estiver completo; execute `Rscript R/01_download_state.R <UF>` para retomar.\n", sum(sr$internacoes)))
  }
}
L <- c(L, "\n## Limitações\n",
  "1. SINASC registra **apenas um** código de anomalia e sub-registra malformações; a prevalência ao nascer é subestimada.\n",
  "2. SIM e SIH dependem da codificação hospitalar; Q91.7 (não especificada) concentra os casos.\n",
  "3. SIH é hospitalar e a mesma criança pode ter várias AIHs; não é denominador populacional.\n",
  "4. Não há linkage nominal entre os três sistemas.\n",
  "5. SIH cobre apenas os anos baixados (ver `R/00_config.R`); aumente `anos_sih` para ampliar.\n")
writeLines(L, "outputs/RELATORIO.md", useBytes=TRUE)
cat("Relatorio gerado: outputs/RELATORIO.md\n")
