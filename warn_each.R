source("R/05_figures_cellpress.R")
for (nm in c("pA","pB","pC","pD")) {
  cat("=====", nm, "\n")
  withCallingHandlers(
    ggsave(tempfile(fileext=".png"), get(nm), width=4, height=3, dpi=300, device=ragg::agg_png, bg="white"),
    warning=function(w) {cat("WARN:", conditionMessage(w), "\n"); invokeRestart("muffleWarning")}
  )
}
