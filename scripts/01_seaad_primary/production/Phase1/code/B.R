source("audit_toolkit/nb2.R");source("audit_toolkit/models.R");source("audit_toolkit/deep.R")
options(digits=16,contrasts=c("contr.treatment","contr.poly"))
args=commandArgs(TRUE);cl=args[1];pilot=length(args)>1&&args[2]=='test'
path=if(pilot)'logs/testB' else 'logs/B'
dir.create(path,showWarnings=FALSE,recursive=T)
d=read.delim(file('stdin'),check.names=FALSE)
axes=c('CPS_Global_ABeta','CPS_Global_pTau')
stopifnot(all(d$cell==cl))
sel=read.delim(if(pilot)'logs/testsel.tsv' else 'results/selected.tsv')
sel=sel[sel$cell==cl,]
mask=audit_masks(d)
sets=mask$sets
dc=d[sets$M2,]
writeT=function(a,p){
 t=paste0(p,'.part');write.table(a,t,sep='\t',quote=FALSE,row.names=FALSE)
 stopifnot(file.rename(t,p))
}
# Diagnostics of the shared random deletion design.
if(!pilot){
 bal=do.call(rbind,lapply(axes,function(ax){
  once=!duplicated(d$id);v=d[[ax]][once];ids=d$id[once]
  do.call(rbind,lapply(0:100,function(i){
   chosen=if(i==0)unique(d$id[sets$M3]) else mask$draws[[i]]
   k=ids%in%chosen
   data.frame(cell=cl,axis=ax,draw=i,n=sum(k),rows_core=sum(dc$id%in%chosen),rows_full=sum(d$id%in%chosen),
     smd=audit_smd(v,k),mean=mean(v[k]),sd=sd(v[k]),upper=quantile(v[k],.9,names=F),
     top=sum(v[k]>=quantile(v,.9,names=F)))
  }))
 }))
 writeT(bal,file.path(path,paste0(cl,'_balance.tsv')))
}
pack=function(v,prefix)setNames(as.list(v),paste0(prefix,names(v)))
lrt=function(u,b,k){
 ok=u$status=='OK'&&b$status=='OK'&&u$ll>=b$ll-1e-5
 c(df=k,stat=if(ok)max(0,2*(u$ll-b$ll))else NA,p=if(ok)pchisq(max(0,2*(u$ll-b$ll)),k,lower.tail=F)else NA)
}
work=function(g){
 sub=sel[sel$gene==g,]
 file=file.path(path,paste0(cl,'_',g,'.rds'))
 if(file.exists(file))return(TRUE)
 d$y=d[[g]]
 dv=audit_design(d,axes[1],axes[2],'dual');dual=audit_fast(dv)
 res=list()
 for(j in 1:nrow(sub)){
  key=sub[j,];ax=key$axis
  designs=lapply(sets,function(k)audit_design(d[k,],ax))
  a=designs$M1
  base=lapply(designs,audit_fast)
  b=base$M1
  stopifnot(b$status=='OK',abs(b$beta-key$beta)<1e-6,abs(b$se-key$se)<1e-6)
  ld=audit_delete(a,b,mask$ids)
  lc=audit_lodo(ld,b,key$cutoff)
  score=d[[ax]][match(mask$ids,d$id)]
  high=score>=quantile(score,.90)
  shift=sign(b$beta)*(b$beta-ld[,'beta'])/b$se
  lc=c(lc,tail_mean_shift=mean(shift[high],na.rm=T),other_mean_shift=mean(shift[!high],na.rm=T),peak_in_tail=if(any(is.finite(shift)))as.numeric(high[which.max(abs(shift))])else NA_real_)
  no8=if('cut8'%in%names(key)&&is.finite(key$cut8))audit_lodo(ld,b,key$cut8)['support'] else NA_real_
  rand1=audit_random(a,b,mask$draws)
  rand2=audit_random(designs$M2,base$M2,mask$draws)
  t3=audit_tail(rand2,base$M2,base$M3);t4=audit_tail(rand1,b,base$M4)
  ix=audit_design(d,ax,type='interaction');inter=audit_fast(ix)
  curve=audit_fast(audit_design(d,ax,type='curve'))
  sl=do.call(rbind,lapply(levels(a$region),function(r){
   L=rep(0,ncol(ix$X));L[2]=1
   if(r!=levels(a$region)[1]){
    k=grep(paste0('region',r,'$'),colnames(ix$X))
    k=k[k>ncol(a$X)];stopifnot(length(k)==1)
    L[k]=1
   }
   beta=se=NA_real_
   if(inter$status=='OK'){
    beta=sum(inter$coef*L);se=sqrt(drop(t(L)%*%inter$cov%*%L))
   }
   data.frame(gene=g,cell=cl,axis=ax,region=r,beta=beta,se=se,p=2*pnorm(-abs(beta/se)))
  }))
  db=ds=NA_real_
  if(dual$status=='OK'){db=unname(dual$coef[ax]);ds=sqrt(diag(dual$cov)[which(colnames(dv$X)==ax)])}
  sm=data.frame(gene=g,cell=cl,axis=ax,
    support_no8=unname(no8),pack(lc,'ld_'),pack(t3,'m3_'),pack(t4,'m4_'),
    inter_status=inter$status,pack(lrt(inter,b,ncol(ix$X)-ncol(a$X)),'inter_'),
    curve_status=curve$status,pack(lrt(curve,b,1),'curve_'),
    dual_status=dual$status,dual_beta=db,dual_se=ds,dual_p=2*pnorm(-abs(db/ds)),check.names=F)
  # retain aggregate deletion diagnostics, never per-donor coefficients
  rd=data.frame(gene=g,cell=cl,axis=ax,draw=seq_len(nrow(rand1)),bcore=rand2[,1],score=rand2[,2],ball=rand1[,1],sall=rand1[,2])
  res[[j]]=list(summary=sm,slopes=sl,random=rd)
 }
 saveRDS(res,paste0(file,'.part'));stopifnot(file.rename(paste0(file,'.part'),file));TRUE
}
genes=unique(sel$gene)
splitjobs=split(genes,ceiling(seq_along(genes)/20))
for(job in splitjobs){
 v=parallel::mclapply(job,work,mc.cores=4,mc.set.seed=FALSE)
 if(!all(vapply(v,isTRUE,logical(1))))stop('B worker failed: ',paste(v[!vapply(v,isTRUE,logical(1))],collapse=';'))
 cat(as.character(Sys.time()),cl,job[1],length(job),'done\n')
}
if(length(genes)){
 out=unlist(lapply(genes,function(g)readRDS(file.path(path,paste0(cl,'_',g,'.rds')))),recursive=FALSE)
 for(nm in c('summary','slopes','random'))writeT(do.call(rbind,lapply(out,'[[',nm)),file.path(path,paste0(cl,'_',nm,'.tsv')))
}
