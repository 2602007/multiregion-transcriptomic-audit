options(digits=16,warn=1)
.libPaths(c(normalizePath("Rlib"),.libPaths()))
source("code/design.R")
pkg=c("dreamlet","variancePartition","SingleCellExperiment","edgeR","lme4","BiocParallel","limma","SummarizedExperiment","S4Vectors","lmerTest")
avail=vapply(pkg,requireNamespace,logical(1),quietly=TRUE)
export(data.frame(package=pkg,available=avail,version=vapply(pkg,function(x)if(avail[x])as.character(packageVersion(x))else NA_character_,character(1))),"logs/packages.tsv")
if(any(!avail))stop(paste("BLOCKED | missing",paste(pkg[!avail],collapse=", ")))
suppressPackageStartupMessages({library(SingleCellExperiment);library(dreamlet);library(BiocParallel)})
print(sessionInfo())
dir.create('fits',showWarnings=FALSE)
parobj=SerialParam()
set.seed(6401)
run_one=function(a,v){
 # A single assay per class, each column is an eligible donor-region row.
 sce=SingleCellExperiment(assays=list(target=a$y),colData=S4Vectors::DataFrame(a$meta))
 int_colData(sce)$n_cells=lapply(seq_along(a$nuc),function(j)matrix(a$nuc[j],1,dimnames=list(colnames(sce)[j],"target")))
 metadata(sce)$aggr_means=data.frame(cell="target",key=colnames(sce))
 metadata(sce)$agg_pars=list(assay="counts",by=c("cell","key"),fun="sum",scaled=FALSE)
 stopifnot(identical(colnames(sce),rownames(a$meta)),all(dreamlet::cellCounts(sce)[,"target"]==a$nuc))
 proc=dreamlet::processAssays(sce,a$form,min.cells=1,min.count=0,min.total.count=0,min.samples=1,min.prop=0,
  normalize.method="none",isCounts=TRUE,span=.5,lib.size=a$lib,quiet=FALSE,BPPARAM=parobj)
 el=proc[["target"]]
 stopifnot(!is.null(el$E),identical(colnames(el$E),colnames(a$y)),all(rownames(el$E)%in%rownames(a$y)),nrow(el$E)>=0.99*nrow(a$y),all(is.finite(el$weights)),all(el$weights>0))
 # Catch silently recomputed panel library sizes or a response-scale change.
 ref=log2(sweep(a$y[rownames(el$E),,drop=FALSE]+.5,2,a$lib+1,"/")*1e6)
 err=max(abs(ref-el$E))
 if(!is.finite(err)||err>1e-6)stop("Unexpected logCPM or full-library denominator. Inspect installed method before proceeding.")
 res=dreamlet::dreamlet(proc,a$form,min.cells=1,quiet=FALSE,use.eBayes=TRUE,BPPARAM=parobj)
 fit=res[["target"]]
 stopifnot("z"%in%colnames(fit$coefficients),ncol(fit$coefficients)==v$rank,
           !is.null(fit$s2.post),!is.null(fit$p.value))
 b=fit$coefficients[,"z"]*log(2)
 se=fit$stdev.unscaled[,"z"]*sqrt(fit$s2.post)*log(2)
 p=fit$p.value[,"z"]
 stopifnot(max(abs(fit$t[,"z"]-b/se),na.rm=TRUE)<1e-6)
 stopifnot(!is.null(names(b)),!anyDuplicated(names(b)),length(b)==length(p),length(p)==length(se))
 j=match(rownames(a$y),names(b))
 ans=data.frame(gene=rownames(a$y),cell=v$cell,axis=v$axis,model=v$model,beta=unname(b[j]),se=unname(se[j]),p=unname(p[j]),logCPM_max_error=err)
 ans$valid=with(ans,is.finite(beta)&is.finite(se)&se>0&is.finite(p)&p>=0&p<=1)
 stopifnot(any(ans$valid))
 ans
}
res=list()
# Run strata in independent local processes, no socket cluster. Serial within a stratum.
dataList=setNames(lapply(unique(spec$cell),getdata),unique(spec$cell))
task=function(i){
 v=spec[i,];cl=v$cell; a=setup(dataList[[cl]],i);path=sprintf("fits/%02d.tsv",i)
 cat("Stage",i,cl,v$axis,v$model,format(Sys.time()),"\n")
 if(!file.exists(path)){
   val=run_one(a,v)
   export(val,paste0(path,'.partial'))
   stopifnot(file.rename(paste0(path,'.partial'),path))
 }
 val=readtab(path)
 stopifnot(all(val$cell==cl),all(val$axis==v$axis),all(val$model==v$model),identical(val$gene,rownames(a$y)),all(val$logCPM_max_error<=1e-6))
 cat("Validated",i,sum(val$valid),format(Sys.time()),"\n")
 TRUE
}
workers=as.integer(Sys.getenv('DREAMLET_CORES','1'))
idx=order(match(spec$model,c("B","M1","M3","M4","M2")))
status=parallel::mclapply(idx,function(i) tryCatch(task(i),error=function(e){message("ERROR ",i," ",conditionMessage(e)); FALSE}),mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(status,isTRUE,logical(1))))
res=lapply(seq_len(nrow(spec)),function(i)readtab(sprintf("fits/%02d.tsv",i)))
allfits=do.call(rbind,res)
stopifnot(nrow(allfits)==38914*5,!anyDuplicated(allfits[c('cell','gene','axis','model')]))
export(allfits,"results/Dreamlet_estimates.tsv")
cat("DREAMLET FITS COMPLETE\n")
