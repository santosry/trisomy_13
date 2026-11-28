source("R/05_figures_cellpress.R")
print(dfA %>% select(fenotipo,n,N,pct,li,ls,grupo) %>% arrange(desc(pct)))
