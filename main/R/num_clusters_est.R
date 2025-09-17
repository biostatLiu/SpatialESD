
######################### Estimation of the number of clusters
library(BayesSpace)
library(Seurat)
library(SingleCellExperiment)
sce <- qTune(sce, seq(2, 15), burn.in=10, nrep=100)
qPlot <- function (sce, qs = seq(2, 15), force.retune = FALSE, ...) 
{
  if (!("q.logliks" %in% names(attributes(sce))) || force.retune) {
    sce <- qTune(sce, qs, ...)
  }
  logliks <- attr(sce, "q.logliks")
  qplot <- ggplot(data = logliks, aes_(x = ~q, y = ~(-loglik))) + 
    geom_line() + geom_point() + xlab("Number of clusters (q)") + 
    ylab("Negative log likelihood") + labs(title = "Negative log-likelihood plot of OC") + 
    theme_bw()
  qplot
}

qPlot(sce)

