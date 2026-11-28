# --- Configuracao do estudo Patau (Q91.4-Q91.7) ---
ufs <- c("SP", "RJ", "MG", "ES")
anos_sinasc <- 2020:2024
anos_sim    <- 2020:2024
anos_sih    <- 2025               # SIH e mensal; aumente se quiser mais anos
meses_sih   <- 1:12

PATAU   <- c("Q914", "Q915", "Q916", "Q917")
EDWARDS <- c("Q910", "Q911", "Q912", "Q913")
Q91     <- c(EDWARDS, PATAU)

dirs <- list(
  cache_sinasc = "data/cache_sinasc",
  cache_sim    = "data/cache_sim",
  cache_sih    = "data/cache_sih",
  processed    = "data/processed",
  tables       = "outputs/tables",
  figures      = "outputs/figures",
  logs         = "logs"
)
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# vars do SIH (existem em 2024-2025)
sih_vars <- c(
  "ANO_CMPT","MES_CMPT","UF_ZI","N_AIH","IDENT","MUNIC_RES","NASC","SEXO",
  "UTI_MES_TO","MARCA_UTI","UTI_INT_TO","DIAR_ACOM","QT_DIARIAS",
  "PROC_SOLIC","PROC_REA","VAL_SH","VAL_SP","VAL_SADT","VAL_RN","VAL_ACOMP","VAL_ORTP",
  "VAL_SANGUE","VAL_SADTSR","VAL_TRANSP","VAL_OBSANG","VAL_PED1AC","VAL_TOT","VAL_UTI","US_TOT",
  "DT_INTER","DT_SAIDA","DIAG_PRINC","DIAG_SECUN","COBRANCA","NATUREZA","NAT_JUR","GESTAO",
  "MUNIC_MOV","COD_IDADE","IDADE","DIAS_PERM","MORTE","NACIONAL","NUM_PROC","CAR_INT",
  "CNES","CID_ASSO","CID_MORTE","COMPLEX","RACA_COR","ETNIA",
  paste0("DIAGSEC",1:9), paste0("TPDISEC",1:9)
)
