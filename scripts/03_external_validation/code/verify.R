suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
rd=function(path) fread(paste0(path,'.tsv'),na.strings="NA")
d=rd('private/d')
ct=c('Dorsolateral Prefrontal Cortex','Middle Temporal Gyrus','Hippocampus')
four=c(ct,'Parahippocampal Gyrus')
dd=unique(d,by='id')
for(x in c('nft_sum','plaque_mean','age')){
 stopifnot(max(abs((d[[x]]-mean(dd[[x]]))/sd(dd[[x]])-d[[paste0(x,'_z')]]))<1e-10)
}
# Independently parse donor columns and original platform probes.
folder='../admission/'
map=rd(paste0(folder,'results/MSBB_probe_map'))[platform=='GPL96']
genes=rd('results/genes')[n_probes>0]
stopifnot(nrow(genes)==3104,uniqueN(map$gene)==3104,!anyDuplicated(map$probe))
con=gzfile(paste0(folder,'geo-files/GSE84422-GPL96_series_matrix.txt.gz'),'rt')
while(!startsWith(readLines(con,1),'!series_matrix_table_begin')){}
splitrow=function(x) strsplit(x,'\t',fixed=T)[[1]]
hdr=gsub('"','',splitrow(readLines(con,1))[-1])
ix=match(d$gsm,hdr);stopifnot(!anyNA(ix))
Y=matrix(0,nrow(d),nrow(genes));colnames(Y)=genes$gene
counts=integer(ncol(Y))
repeat{
 z=readLines(con,500)
 if(!length(z))break
 key=gsub('"','',sub('\t.*','',z))
 f=match(key,map$probe)
 for(i in which(!is.na(f))){
   g=match(map$gene[f[i]],genes$gene)
   Y[,g]=Y[,g]+as.numeric(splitrow(z[i])[-1])[ix]
   counts[g]=counts[g]+1L
 }
}
close(con)
stopifnot(all(counts==genes$n_probes),all(is.finite(Y)))
Y=sweep(Y,2,counts,'/')
cat('PASS | GPL96 rebuilt from original series, n=',length(Y),'\n')
# Independent direct REML via donor-block inverse and determinant lemma, no spectral algorithm.
solveR=function(id,x,y){
 z=as.integer(factor(id));v=tabulate(z);a=cbind(x,y);p=ncol(x);n=nrow(x);K=crossprod(a);b=rowsum(a,z)
 calc=function(h,return_fit=FALSE){
  M=K-crossprod(b,b*as.numeric(h/(1+v*h)))
  V=M[1:p,1:p];c=M[1:p,p+1];b1=solve(V,c)
  ss=(M[p+1,p+1]-sum(c*b1))/(n-p)
  if(return_fit)return(list(b=b1,v=solve(V)*ss,h=h))
  sum(log1p(h*v))+as.numeric(determinant(V,logarithm=TRUE)$modulus)+(n-p)*log(ss)
 }
 a1=optimize(function(q)calc(expm1(q)),c(0,log(1e4)),tol=1e-10)
 h=if(calc(0)<=a1$objective+1e-10)0 else expm1(a1$minimum)
 calc(h,TRUE)
}
checks=list()
one=function(t,g,ax,name,ref,dn,del=NA){
 age=t$age_z;v=t[[paste0(ax,'_z')]];R=model.matrix(~factor(t$region)-1);r=ncol(R);lev=levels(factor(t$region))
 int=name=='Int'
 X=if(int)cbind(age,R,R*v) else cbind(age,R,v)
 sol=solveR(t$id,X,Y[t$r_ix,g])
 if(int){
  A=colMeans(R);B=rep(1/r,r);C=as.numeric(lev%in%ct)/3
  L=cbind(matrix(0,5,r+1),rbind(A,B,C,B-A,C-B));tags=c('A','B','C','B_A','C_B')
 }else{L=matrix(as.numeric(1:ncol(X)==ncol(X)),1);tags=name}
 for(k in seq_along(tags)){
  tg=tags[k]
  orig=if(is.na(del))ref[[tg]] else ref$beta
  os=if(is.na(del))ref[[paste0(tg,'_se')]] else ref$se
  checks[[length(checks)+1]]<<-data.table(design=dn,axis=ax,gene=g,model=tg,beta_error=abs(drop(L[k,]%*%sol$b)-orig),SE_error=abs(sqrt(drop(L[k,]%*%sol$v%*%L[k,]))-os))
 }
}
d[,r_ix:=.I]
set.seed(65004)
for(dn in c("A","B")){
 t=if(dn=='A') d[region%in%four] else d
 b=t[region%in%ct];who=b[,.N,by=id][N==3]$id
 sets=list(M1=t,M2=b,M3=b[id%in%who],M4=t[id%in%who],Int=t,M1c=t[id%in%b$id])
 z=rd(paste0('results/MSBB_',dn,'_estimates'))
 for(tag in c('M1','M2','M3','M4','A','B','C','B_A','C_B')){
  p=2*pnorm(-abs(z[[tag]]/z[[paste0(tag,'_se')]]))
  stopifnot(max(abs(p.adjust(p,'BH')-z[[paste0(tag,'_q')]]))<1e-10)
 }
 for(ax in c('nft_sum','plaque_mean')){
  u=z[axis==ax]
  inds=unique(c(sample(nrow(u),26),which.min(u$M1_lambda),which.max(u$Int_lambda),which.max(abs(u$B_A)),which.min(abs(u$M1_q-.05)),which.min(u$B_A_se)))
  for(i in inds)for(tag in names(sets))one(sets[[tag]],u$gene[i],ax,tag,u[i],dn)
 }
 chk=rd('private/check_lodo')[design==dn]
 for(i in 1:nrow(chk))one(t[id!=chk$omitted[i]],chk$gene[i],chk$axis[i],'LODO',chk[i],dn,chk$omitted[i])
 cat("PASS | all BH decisions and independent fits",dn,"\n")
}
a=rbindlist(checks)
fwrite(a,'results/R_numerical_checks.tsv',sep='\t')
print(a[,.(N=.N,beta=max(beta_error),SE=max(SE_error)),by=model])
stopifnot(max(a$beta_error)<1e-6,max(a$SE_error)<1e-6)
cat('PASS | R REML',nrow(a),'contrasts; max absolute beta and SE errors',max(a$beta_error),max(a$SE_error),'\n')
