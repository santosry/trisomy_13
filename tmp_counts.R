source("R/00_config.R"); source("R/utils.R")
m <- readRDS("data/processed/sim_q91.rds"); mp <- m[m$patau_under,]
g <- names(pheno_groups); cl <- names(clinical_specific)
res <- data.frame(fenotipo=c(g,cl), n=NA, N=nrow(mp))
for (v in c(g,cl)) res$n[res$fenotipo==v] <- sum(mp[[v]],na.rm=TRUE)
res$pct <- 100*res$n/res$N
print(res[order(-res$n),], row.names=FALSE)
cat("Sepse qualquer:", sum(mp[["Sepse (A41)"]] | mp[["Sepse neonatal (P36)"]]), "\n")
cat("Cardiopatia + SNC overlap:", sum(mp[["Cardiopatias congênitas (Q20-Q28)"]] & mp[["Malformações do SNC (Q00-Q07)"]]), "\n")
