txt=readLines('code/bench.R')
eval(parse(text=txt[seq_len(grep('^timer=',txt))]))
body(fast)=parse(text=gsub('nlminb','BFGS',paste(deparse(body(fast)),collapse='\n')))[[1]]
work=function(j){
 r=draw[(j+1)%/%2,];nm=axes[2-j%%2]
 a=design(r$cell,r$gene,nm);t=timer()
 f=tryCatch(fast(a),error=function(e)list(valid='error',k=NA,grad=NA,conv=FALSE))
 data.frame(r,axis=nm,seconds=timer()-t,k=f$k,status=f$valid,conv=f$conv,grad=f$grad,
 beta=if(f$valid=='OK')f$beta else NA,SE=if(f$valid=='OK')f$SE else NA)
}
jobs=seq_len(nrow(draw)*2)
set.seed(20261225+lo);jobs=sample(jobs)
t0=timer()
ans=parallel::mclapply(jobs,work,mc.cores=as.integer(Sys.getenv('WORKERS','4')),mc.set.seed=FALSE)
elapsed=timer()-t0;stopifnot(all(sapply(ans,is.data.frame)))
tab=do.call(rbind,ans);tab$wall_sec=elapsed
write.table(tab,sprintf("results/fast_%03d_%03d.tsv",lo,hi),sep="\t",row.names=FALSE,quote=FALSE)
print(table(tab$status));print(c(wall=elapsed,fast=mean(tab$seconds)))
