source("R/05_figures_cellpress.R")
for (nm in c("pA","pB","pC","pD")) {
  cat("=====", nm, "\n")
  p <- get(nm)
  withCallingHandlers({b <- ggplot_build(p)}, warning=function(w) cat("WARN:", conditionMessage(w), "\n"))
  cat("layers:", length(b$data), " rows:", sapply(b$data, nrow), "\n")
}
print(dfB)
