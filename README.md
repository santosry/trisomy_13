# Síndrome de Patau (Trissomia do 13) no Sudeste — microdatasus

Estudo descritivo dos casos de **Síndrome de Patau (CID-10 Q91.4–Q91.7)** no Sudeste
(SP, RJ, MG, ES) usando microdados do DATASUS via pacote `microdatasus` (v3.0.0).

## Definição de caso
- **Patau:** Q91.4 (não-disjunção meiótica), Q91.5 (mosaicismo), Q91.6 (translocação), Q91.7 (não especificada).
- **Atenção:** Q91.0–Q91.3 são **Síndrome de Edwards (T18)**, não Patau. Os scripts salvam todos os Q91 e filtram Patau na análise.
- **SINASC:** `CODANOMAL` Q91.4–Q91.7 (nascidos vivos, 2020–2024).
- **SIM:** Patau como causa básica (`CAUSABAS`) ou em qualquer linha do atestado (`LINHAA`–`LINHAD`, `LINHAII`), 2020–2024.
- **SIH:** Patau como diagnóstico principal ou secundário (`DIAG_PRINC`, `DIAG_SECUN`, `DIAGSEC1`–`DIAGSEC9`), 2025.

## Fontes e o que cada uma fornece
| Sistema | Unidade | Dados clínicos/fenotípicos |
|---|---|---|
| SINASC | nascido vivo | um código de anomalia (`CODANOMAL`), peso, idade gestacional, APGAR, sexo, parto, dados maternos |
| SIM | óbito | causas múltiplas (até 6 linhas), idade ao óbito, peso, gestação, parto, assistência, cirurgia, necropsia |
| SIH | internação/AIH | diagnóstico principal + até 9 diagnósticos secundários, procedimentos, UTI, permanência, custo, óbito |

## Como rodar
Os downloads são retomáveis: arquivos já em `data/cache_*` são pulados. Para baixar por UF:
```bash
Rscript R/01_download_state.R SP   # repita para RJ, MG, ES
```
Ou tudo de uma vez:
```r
# 1) baixar e filtrar (retomável; já existe cache, pula)
source("R/01_download.R")
# 2) processar e analisar
source("run_all.R")
```
Ou, no terminal:
```bash
Rscript R/01_download.R
Rscript run_all.R
```

## Estrutura
- `R/00_config.R`: UFs, anos, códigos CID, variáveis do SIH.
- `R/01_download.R`: download via `fetch_datasus()`, filtro Q91 e cache em `data/cache_*`.
- `R/02_build_cohorts.R`: aplica `process_sinasc()`, `process_sim()` e `process_sih()`, cria fenótipos e salva em `data/processed`.
- `R/03_analysis.R`: tabelas (`outputs/tables`) e figuras (`outputs/figures`).
- `data/manifest_downloads.csv`: totais por arquivo (denominadores do SINASC e conferência).

## Principais limitações
1. **SINASC sub-registra anomalias congênitas** e aceita **apenas um** código por nascido vivo; a prevalência ao nascer é provavelmente subestimada.
2. **SIM/SIH** dependem da codificação hospitalar; Q91.7 (não especificada) costuma concentrar os casos.
3. SIH é **hospitalar**, não populacional; a mesma criança pode ter várias AIHs.
4. Causas múltiplas do SIM refletem o preenchimento da declaração de óbito, não um protocolo de fenotipagem.
5. Não há linkage nominal entre SINASC, SIM e SIH; os bancos são analisados separadamente.

## Saídas esperadas
- `outputs/tables/sinasc_prevalencia_uf_ano.csv`
- `outputs/tables/sinasc_caracteristicas.csv`
- `outputs/tables/sim_fenotipos.csv`
- `outputs/tables/sih_fenotipos.csv`
- `outputs/tables/sih_procedimentos_top.csv`
- `outputs/figures/*.png`

## Figuras no padrão Cell Press

`R/05_figures_cellpress.R` e os scripts Python em `scripts/` geram as figuras
padronizadas em `outputs/figures/cellpress/` (apenas **PNG 600 dpi**, fundo branco):

- `figA_clinvar_ideograma_chr13_cellpress` — ideograma do chr13 e CNVs (ClinVar)
- `figB_sinasc_subtipos_cellpress` — subtipos de Patau (SINASC)
- `figC_sinasc_idade_materna_cellpress` — idade materna (SINASC)
- `figD_sim_fenotipos_cellpress` — fenótipos e condições clínicas (SIM)
- `figE_sim_faixa_idade_cellpress` — idade ao óbito (SIM)

Padrão: Arial, 7 pt, eixos finos, sem grade, paleta qualitativa inspirada em NPG/Cell Press,
barras/intervalos com IC 95% e rótulos com n e %. Os textos das figuras estão em **português**.

Observação: os rótulos de painel **A–E** seguem a ordem dos arquivos acima. Se a ordem no
artigo for outra, altere o argumento `tag` em `R/05_figures_cellpress.R` e nos scripts Python.

## Dados e reprodutibilidade

- `data/cache_*`: recortes Q91 já baixados (SINASC, SIM e SIH), usados para retomar downloads.
- `data/processed/`: coortes processadas e denominadores do SINASC.
- `data/reference/`: citobandas GRCh38 do chr13 e cadeia de liftover hg19→hg38.
- `data/manifest_*.csv`: totais por arquivo e contagens Q91 (conferência/denominadores).
- `patau_syndrome.tsv` e `trissomy_13.tsv`: exportações do ClinVar usadas na figura A.

Pré-requisitos: R ≥ 4.1 com `microdatasus`, `dplyr`, `ggplot2`, `ragg`, `knitr` e
`readr`; Python ≥ 3.9 com `pandas` e `matplotlib` (scripts ClinVar).
