mode=commandArgs(TRUE)[1]
p=c("statmod")
if(mode=="production")p=c(p,read.delim("manifests/dreamlet_packages.tsv")$package)
if(mode=="external")p=c(p,"data.table","nlme")
cat(R.version.string,"\n")
for(n in p){
 if(!requireNamespace(n,quietly=TRUE))stop(paste("Missing R package",n))
 cat(n,as.character(packageVersion(n)),"\n")
}

if(mode=="production"){
 d=read.delim("manifests/dreamlet_packages.tsv")
 for(k in seq_len(nrow(d))) stopifnot(packageVersion(d$package[k])==package_version(d$version[k]))
}
