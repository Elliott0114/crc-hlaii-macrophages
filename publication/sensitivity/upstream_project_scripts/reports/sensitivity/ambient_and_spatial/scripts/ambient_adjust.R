# Work on author-called libraries, using an independently obtained empirical soup profile.
# Run with project Rscript and a single sample work directory as the argument.
args <- commandArgs(trailingOnly=TRUE)
d <- normalizePath(args[1])
out <- dirname(dirname(dirname(d)))
library(Matrix)
library(ggplot2)
for (f in list.files(file.path(out,"public_sources","SoupX"),pattern="[.]R$", full.names=TRUE)) source(f)
bg <- read.delim(file.path(d,"soup.tsv"),check.names=FALSE,na.strings=character())
cells <- read.delim(file.path(d,"cells.tsv"),check.names=FALSE)
excluded <- readLines(file.path(dirname(d),"excluded.txt"))
read_int <- function(name) {
    f <- file.path(d,name)
    readBin(f,"integer",n=file.size(f)/4,size=4,endian="little")
}
y <- sparseMatrix(i=read_int("i.bin"),p=read_int("p.bin"),x=as.numeric(read_int("x.bin")),
                  dims=c(nrow(bg),nrow(cells)),index1=FALSE,dimnames=list(bg$gene,cells$barcode))
selected <- which(cells$frozen==1)
g <- intersect(excluded,bg$gene)
write_counts <- function(mat,name) {
    data <- data.frame(barcode=cells$barcode[selected],total_umi=colSums(mat[,selected,drop=FALSE]),
                       t(as.matrix(mat[g,selected,drop=FALSE])),check.names=FALSE)
    old <- options(digits=17)
    write.table(data,file.path(d,paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    options(old)
}
write_counts(y,"uncorrected")
# Supplying a precomputed soup profile is a supported entry point. No universal empty-droplet matrix is passed.
sc <- SoupChannel(tod=y,toc=y,calcSoupProfile=FALSE)
sc <- setSoupProfile(sc,data.frame(row.names=bg$gene,est=bg$background_UMI/sum(bg$background_UMI),counts=bg$background_UMI))
cl <- setNames(as.character(cells$cluster),cells$barcode)
sc <- setClusters(sc,cl)
mrk <- quickMarkers(sc$toc,sc$metaData$clusters,N=Inf)
mrk <- mrk[!mrk$gene %in% excluded & mrk$tfidf>1,,drop=FALSE]
mrk <- mrk[order(mrk$gene,-mrk$tfidf),]
mrk <- mrk[!duplicated(mrk$gene),]
mrk <- mrk[order(-mrk$tfidf),]
stopifnot(!any(mrk$gene %in% excluded))
sc <- autoEstCont(sc,topMarkers=mrk,doPlot=FALSE,verbose=FALSE)
fit <- sc$fit$dd
stopifnot(!any(as.character(fit$gene) %in% excluded),length(unique(sc$metaData$rho))==1)
u <- adjustCounts(sc,method="subtraction",roundToInt=FALSE,verbose=0)
write_counts(u,"soupx_fractional")
# SoupX adjustCounts' own integer-rounding operation, applied to the same nonzero values.
set.seed(42)
u@x <- floor(u@x)+rbinom(length(u@x),1,u@x-floor(u@x))
write_counts(u,"soupx_integer")
r <- data.frame(sample=basename(d),rho=unique(sc$metaData$rho),passing_estimates=sum(fit$useEst),
                distinct_soup_markers=length(unique(fit$gene[fit$useEst])),frozen_cells=length(selected),
                called_cells=nrow(cells),R_version=as.character(getRversion()),Matrix=as.character(packageVersion("Matrix")))
write.table(r,file.path(d,"fit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
