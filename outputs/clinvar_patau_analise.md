# Síndrome de Patau (trissomia do 13): análise dos registros ClinVar

Arquivos analisados: `patau_syndrome.tsv` (2 registros) e `trissomy_13.tsv` (17 registros) → **19 registros ClinVar**.  
Script: `scripts/clinvar_chr13_coverage_ideogram.py`  
Figura: `outputs/figures/cellpress/figA_clinvar_ideograma_chr13_cellpress.png`

## 1. Panorama dos registros

| Aspecto | Distribuição |
|---|---|
| Tipo de variante | ganho de cópia 13 (68,4%); perda de cópia 2 (10,5%); SNV 2 (10,5%); deleção 1 (5,3%); indel 1 (5,3%) |
| Classificação germinativa | patogênica 12 (63,2%); VUS 5 (26,3%); conflitante 1 (5,3%); provavelmente benigna 1 (5,3%) |
| Cromossomo | chr13 7 (36,8%); chr11 3; chr22 2; chr2 2; chr6, chr8, chr20, chr21 e chrX 1 cada |
| Revisão | 18/19 sem critérios de assertividade ou com classificação conflitante |

**Achado central:** embora a busca seja por Patau/trissomia 13, **apenas 7 dos 19 registros (37%) envolvem o cromossomo 13**. Os demais são achados secundários ou diagnósticos diferenciais (SNVs em *SCN1A* e *CHD7*, deleção em *KMT2A*, CNVs em 11q, 22q, 2p, 6q, 20q, 21q e Xq). Isso mostra que resultados de busca no ClinVar não devem ser interpretados como “variantes da síndrome de Patau”.

## 2. Cromossomo 13: o que os CNVs mostram

Os 6 CNVs de 13q com coordenadas são **todos ganhos de cópia** (duplicações), sendo 5 patogênicos e 1 VUS:

- 3 duplicações cobrem quase todo o braço q (13q11–q34 ou 13q12.11–q34): ~334–2.033 genes.
- 2 duplicações da metade distal: 13q22.1–q34 (123 genes) e **13q32.3–q34 (69 genes)**.
- 1 VUS: duplicação isolada de 13q12.12 (60 genes).
- Há ainda um rearranjo terminal complexo 13q34 (`NC_000013.10:g.114819939_qterdelins...`), patogênico, sem intervalo simples.

**Região recorrente:** 13q32.3–q34, presente em todos os CNVs que alcançam q34, onde está o gene **ZIC2** (13q32.3), associado a holoprosencefalia — um dos fenótipos clássicos da trissomia 13. Duplicações extensas de 13q produzem um fenótipo de **trissomia 13 parcial**, com gravidade relacionada ao segmento duplicado.

## 3. Aspectos genéticos relevantes para a apresentação

- **Mecanismo mais comum:** trissomia livre do cromossomo 13 por não-disjunção meiótica (geralmente materna), sem um gene único causal; o efeito é de **dosagem gênica** em toda a região 13q.
- **Formas estruturais:** translocação robertsoniana (frequentemente `rob(13;14)`) e mosaicismo explicam uma minoria dos casos; nessas formas o risco de recorrência é maior, o que justifica cariótipo dos pais.
- **Regiões críticas:** 13q14, 13q32–q34 e genes como *ZIC2* aparecem associados a anomalias específicas (defeitos de linha média/holoprosencefalia, malformações cardíacas e renais).
- **Limitação do ClinVar:** ele cataloga variantes submetidas, não casos de Patau. A trissomia livre não é representada como variante; os CNVs aqui correspondem a **duplicações/trissomias parciais** ou a achados de pacientes com fenótipos sobrepostos. Portanto, a ausência de variantes em 13q não exclui Patau, e a presença de um CNV em outro cromossomo não a confirma.

## 4. Legenda sugerida para a figura

**figA_clinvar_ideograma_chr13_cellpress.png:** Ideograma do cromossomo 13 (citobandas GRCh38) com as trilhas das duplicações patogênicas (n = 5) e da VUS (n = 1). A faixa laranja corresponde à região mínima compartilhada pelos CNVs patogênicos (13q32.3–q34) e a linha tracejada marca *ZIC2*. Os quatro registros originalmente em GRCh37 foram convertidos para GRCh38 por liftover.
