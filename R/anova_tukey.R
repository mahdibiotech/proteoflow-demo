#!/usr/bin/env Rscript
# Recoupement indépendant des statistiques Python : aov + TukeyHSD par protéine.
# Usage : Rscript R/anova_tukey.R results/demo/matrix_processed_log2.csv data/synthetic/samples.tsv Control results/demo/r_crosscheck.csv
# NB : script NON exécuté dans l'environnement de développement (R indisponible) ; à valider avant usage.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: anova_tukey.R <matrix.csv> <samples.tsv> <reference> <out.csv>")
mat <- read.csv(args[1], row.names = 1, check.names = FALSE)
md  <- read.delim(args[2], stringsAsFactors = FALSE)
ref <- args[3]
stopifnot(all(colnames(mat) %in% md$sample), ref %in% md$condition)
cond <- factor(md$condition[match(colnames(mat), md$sample)])
cond <- relevel(cond, ref = ref)

res <- lapply(rownames(mat), function(p) {
  d <- data.frame(y = as.numeric(mat[p, ]), g = cond)
  fit <- aov(y ~ g, data = d)
  anova_p <- summary(fit)[[1]][["Pr(>F)"]][1]
  tk <- TukeyHSD(fit)$g
  keep <- grepl(paste0("-", ref, "$"), rownames(tk))
  data.frame(protein = p, contrast = sub(paste0("-", ref, "$"), paste0("_vs_", ref), rownames(tk)[keep]),
             log2FC = tk[keep, "diff"], tukey_p = tk[keep, "p adj"], anova_p = anova_p)
})
out <- do.call(rbind, res)
out$anova_q <- ave(out$anova_p, out$contrast, FUN = function(x) p.adjust(x, method = "BH"))
write.csv(out, args[4], row.names = FALSE)
message("Écrit : ", args[4])
