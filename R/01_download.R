source("R/00_config.R")
suppressPackageStartupMessages(library(microdatasus))
source("R/utils.R")

manifest_file <- "data/manifest_downloads.csv"
if (!file.exists(manifest_file)) {
  write_csv(tibble(sistema=character(), uf=character(), ano=integer(), mes=integer(),
                   n_total=integer(), n_q91=integer(), status=character()), manifest_file)
}

fetch_retry <- function(..., tries = 3) {
  for (i in seq_len(tries)) {
    out <- tryCatch(fetch_datasus(..., quiet = TRUE), error = function(e) e)
    if (!inherits(out, "error")) return(out)
    message("  erro (tentativa ", i, "): ", conditionMessage(out))
    Sys.sleep(4)
  }
  stop(out)
}

log_msg <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

save_cache <- function(sistema, uf, ano, mes, q, n_total) {
  dir <- dirs[[paste0("cache_", sistema)]]
  fn <- if (sistema == "sih") sprintf("%s/%s_%d_%02d.rds", dir, uf, ano, mes) else sprintf("%s/%s_%d.rds", dir, uf, ano)
  q$uf <- uf; q$ano <- as.integer(ano); q$n_total <- as.integer(n_total)
  if (sistema == "sih") q$mes <- as.integer(mes) else q$mes <- NA_integer_
  saveRDS(q, fn)
  readr::write_csv(tibble(sistema=sistema, uf=uf, ano=as.integer(ano), mes=as.integer(ifelse(sistema=="sih",mes,NA)),
                          n_total=as.integer(n_total), n_q91=nrow(q), status="ok"), manifest_file, append=TRUE)
  log_msg(sprintf("  salvo %s: %d Q91 de %d registros", basename(fn), nrow(q), n_total))
}

# ---------- SINASC ----------
for (uf in ufs) for (ano in anos_sinasc) {
  fn <- sprintf("%s/%s_%d.rds", dirs$cache_sinasc, uf, ano)
  if (file.exists(fn)) { log_msg("SINASC ", uf, " ", ano, " ja existe"); next }
  log_msg("SINASC ", uf, " ", ano, " ...")
  d <- tryCatch(fetch_retry(year_start=ano, year_end=ano, uf=uf, information_system="SINASC"), error=function(e) e)
  if (inherits(d, "error")) { log_msg("  FALHOU: ", conditionMessage(d)); next }
  names(d) <- toupper(names(d))
  n_total <- nrow(d)
  q <- d[is_q91(d$CODANOMAL), , drop=FALSE]
  save_cache("sinasc", uf, ano, NA, q, n_total)
  rm(d, q); gc()
}

# ---------- SIM ----------
for (uf in ufs) for (ano in anos_sim) {
  fn <- sprintf("%s/%s_%d.rds", dirs$cache_sim, uf, ano)
  if (file.exists(fn)) { log_msg("SIM ", uf, " ", ano, " ja existe"); next }
  log_msg("SIM ", uf, " ", ano, " ...")
  d <- tryCatch(fetch_retry(year_start=ano, year_end=ano, uf=uf, information_system="SIM-DO"), error=function(e) e)
  if (inherits(d, "error")) { log_msg("  FALHOU: ", conditionMessage(d)); next }
  names(d) <- toupper(names(d))
  n_total <- nrow(d)
  cc <- intersect(c("CAUSABAS","LINHAA","LINHAB","LINHAC","LINHAD","LINHAII","CAUSABAS_O"), names(d))
  sel <- rep(FALSE, nrow(d)); for (v in cc) sel <- sel | is_q91(d[[v]])
  q <- d[sel, , drop=FALSE]
  save_cache("sim", uf, ano, NA, q, n_total)
  rm(d, q); gc()
}

# ---------- SIH ----------
for (uf in ufs) for (ano in anos_sih) for (mes in meses_sih) {
  fn <- sprintf("%s/%s_%d_%02d.rds", dirs$cache_sih, uf, ano, mes)
  if (file.exists(fn)) { log_msg("SIH ", uf, " ", ano, "-", mes, " ja existe"); next }
  log_msg("SIH ", uf, " ", ano, "-", mes, " ...")
  d <- tryCatch(fetch_retry(year_start=ano, month_start=mes, year_end=ano, month_end=mes,
                            uf=uf, information_system="SIH-RD", vars=sih_vars), error=function(e) e)
  if (inherits(d, "error")) { log_msg("  FALHOU: ", conditionMessage(d)); next }
  names(d) <- toupper(names(d))
  n_total <- nrow(d)
  dc <- intersect(c("DIAG_PRINC","DIAG_SECUN", paste0("DIAGSEC",1:9)), names(d))
  sel <- rep(FALSE, nrow(d)); for (v in dc) sel <- sel | is_q91(d[[v]])
  q <- d[sel, , drop=FALSE]
  save_cache("sih", uf, ano, mes, q, n_total)
  rm(d, q); gc()
}
log_msg("DOWNLOADS FINALIZADOS")
