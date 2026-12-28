suppressPackageStartupMessages(library(nlme))
source('code/verify.R')
out=list()
for(dn in c('A','B')){
 rows=if(dn=='A') d[region%in%four] else d
 z=rd(paste0('results/MSBB_',dn,'_estimates'))
 for(ax in c('nft_sum','plaque_mean')){
  s=z[axis==ax]
  for(i in unique(c(which.min(s$M1_q),which.min(abs(s$M1_q-.05)),which.max(abs(s$B_A)),which.min(s$M1_lambda),which.max(s$M1_lambda),which.min(s$Int_lambda),sample(nrow(s),5)))){
   h=s[i];j=rows$r_ix;g=h$gene
   dat=data.frame(y=Y[j,g],region=factor(rows$region),age=rows$age_z,x=rows[[paste0(ax,'_z')]],donor=factor(rows$id))
   fit=function(f){
    a=try(lme(f,random=~1|donor,data=dat,method='REML',control=lmeControl(msMaxIter=400,msMaxEval=1000,apVar=FALSE)),silent=TRUE)
    if(inherits(a,'try-error')){
     cat('nlminb boundary fallback',dn,ax,g,'\n')
     return(lme(f,random=~1|donor,data=dat,method='REML',control=lmeControl(msMaxIter=500,tolerance=1e-7,msTol=1e-7,opt='optim',apVar=FALSE)))
    }
    a
   }
   a=fit(y~region+age+x)
   b=fit(y~0+region+age+region:x)
   inds=grep(':x$',names(fixef(b)));A=as.numeric(prop.table(table(dat$region)));B=rep(1/length(A),length(A))
   L=rbind(A,B,B-A)
   be=c(fixef(a)['x'],L%*%fixef(b)[inds])
   se=c(sqrt(vcov(a)['x','x']),sqrt(diag(L%*%vcov(b)[inds,inds]%*%t(L))))
   out[[length(out)+1]]=data.table(design=dn,axis=ax,gene=g,term=c('M1','A','B','B_A'),beta_error=abs(be-c(h$M1,h$A,h$B,h$B_A)),se_error=abs(se-c(h$M1_se,h$A_se,h$B_se,h$B_A_se)),variance_ratio=as.numeric(c(h$M1_lambda,rep(h$Int_lambda,3))))
  }
 }
}
a=rbindlist(out)
fwrite(a,'results/nlme_checks.tsv',sep='\t')
print(a[,.(N=.N,beta=max(beta_error),SE=max(se_error)),by=term])
print(a[order(-se_error)][1:3])
stopifnot(max(a$beta_error)<1e-5,max(a$se_error)<1e-5)
cat('PASS | nlme independent fits, contrasts',nrow(a),'maximum errors',max(a$beta_error),max(a$se_error),'\n')
