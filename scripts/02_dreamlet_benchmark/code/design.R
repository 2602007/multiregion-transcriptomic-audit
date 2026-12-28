readtab=function(path) read.delim(path,check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
export=function(x,path)write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
baseDir="../sea/"
spec=readtab("results/design.tsv")
cmp=readtab(paste0(baseDir,"results/comparisons.tsv"))
cmp$strict=as.logical(cmp$strict)
regions=c("AnG","DFC","HIP","LEC","MEC","MTG")
core=c("DFC","MEC","MTG")
getdata=function(cl){
 d=readtab(paste0("inputs/",cl,".tsv"));rownames(d)=d$key
 y=readtab(paste0("inputs/",cl,"_Y.tsv"));rownames(y)=y$gene;y$gene=NULL;y=as.matrix(y)
 stopifnot(!anyDuplicated(d[c('id','region')]),!anyDuplicated(rownames(y)),all(colnames(y)==rownames(d)),all(y>=0),all(d$nuc>=50),all(d$lib>=colSums(y)))
 list(d=d,y=y)
}
setup=function(dat,i){
 v=spec[i,];d=dat$d;r=d$region%in%core
 ok=d$id%in%names(which(table(d$id[r])==3))
 sel=switch(v$model,M1=rep(TRUE,nrow(d)),B=rep(TRUE,nrow(d)),M2=r,M3=r&ok,M4=ok)
 d=d[sel,];reg=factor(d$region,levels=if(v$model%in%c("M2","M3"))core else regions)
 u=!duplicated(d$id)
 m=data.frame(id=factor(d$id),z=d[[v$axis]],age=as.numeric((d$age-mean(d$age[u]))/sd(d$age[u])),sex=d$sex,pmi=as.numeric((d$pmi-mean(d$pmi[u]))/sd(d$pmi[u])),reg=reg,tech=d$multi-ave(d$multi,reg),row.names=d$key)
 coreterms=c("z","age","sex","pmi","reg","tech")
 if(v$model=='B'){
   for(k in regions[-1])m[[paste0("diff",k)]]=m$z*((reg==k)-1/6)
   coreterms=c(coreterms,paste0("diff",regions[-1]))
 }
 X=model.matrix(reformulate(coreterms),m)
 stopifnot(nrow(X)==v$rows,nlevels(m$id)==v$donors,ncol(X)==v$rank,qr(X)$rank==ncol(X),nrow(dat$y)==v$eligible)
 list(y=dat$y[,sel,drop=FALSE],meta=m,X=X,lib=d$lib,nuc=d$nuc,form=as.formula(paste("~",paste(c(coreterms,"(1|id)"),collapse=" + "))))
}
