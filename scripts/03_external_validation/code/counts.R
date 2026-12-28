suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
rd=function(n)fread(paste0('results/',n,'.tsv'),na.strings='NA')
res=rd('restriction');decision=rd('decisions');th=rd('thresholds');bs=rd('bootstrap_summary');ps=rd('platform_audit')
stopifnot(sum(ps$tissues)==1053,sum(ps$GPL96)==951,sum(ps$GPL97)==951,sum(ps$GPL570)==102)
a=rd("Table_S1_reconciliation");stopifnot(sum(a$GEO_ids)==118,sum(a$Table_S1)==125,a[Braak_9_is_missing==6,S1_only]==5,a[Braak_9_is_missing==9,GEO_ids]==1)
for(dn in c('A','B')){
 e=rd(paste0('MSBB_',dn,'_estimates'))
 u=e[M1_q<.05]
 cutoff=max(u$M1_p)
 ll=rbindlist(lapply(c('nft_sum','plaque_mean'),function(ax){
  dat=read.delim(gzfile(paste0('private/LODO_',dn,'_',ax,'.tsv.gz')),na.strings='NA',stringsAsFactors=FALSE)
  as.data.table(dat)
 }))
 stopifnot(nrow(ll)==nrow(u)*ifelse(dn=='A',87,107),!anyNA(ll))
 ll=merge(ll,u[,.(gene,axis,M1)],by=c('gene','axis'))
 v=ll[,.(r=min(abs(beta/M1)),strict=all(beta*M1>0 & p<=cutoff)),by=.(gene,axis)]
 u=merge(u,v,by=c('gene','axis'))
 for(ax in c('both','nft_sum','plaque_mean')){
  bb=rd(paste0('bootstrap_',dn,'_',ax))[status=='ok']
  f=bs[design==dn & axis==ax]
  stopifnot(nrow(bb)==f$valid,all(abs((bb$region-bb$lodo)/bb$tests-bb$diff)<1e-12),max(abs(quantile(bb$diff,c(.025,.5,.975))-c(f$low,f$median,f$high)))<1e-10)
  for(st in c('all','M1','strict')){
   y=switch(st,all=e,M1=u,strict=u[strict==TRUE])
   if(ax!='both')y=y[axis==ax]
   if(st!='all'){
    s=res[design==dn & axis==ax & stage==st]
    a=abs(y$M3/y$M1)<.7;b=abs(y$M4/y$M1)<.7;c=abs(y$M3/y$M2)<.7
    stopifnot(nrow(y)==s$N,sum(a|b)==s$union,sum(a&b)==s$intersect,sum(c|b)==s$same_union,sum((a|b)&(c|b))==s$shared,sum(y$r<.7)==s$LODO,sum(y$M3_q>=.05|y$M4_q>=.05)==s$BH_loss)
    t=th[design==dn & axis==ax & stage==st]
    for(j in seq_len(nrow(t))){
     tt=t$threshold[j]
     stopifnot(sum(y$r<tt)==t$LODO[j],sum(pmin(abs(y$M3/y$M1),abs(y$M4/y$M1))<tt)==t$union[j])
    }
   }
   t=decision[design==dn & axis==ax & stage==st]
   for(j in seq_len(nrow(t))){
    k=t$ref[j];l=t$target[j]
    flag=function(k)if(t$mode[j]=='fixed')y[[paste0(k,'_p')]]<=cutoff else y[[paste0(k,'_q')]]<.05
    rr=abs(y[[l]]/y[[k]])
    stopifnot(sum(xor(flag(k),flag(l)))==t$changed[j],sum(flag(k)&!flag(l))==t$lost[j],sum(rr<.7)==t$down[j],sum(rr>1.3)==t$up[j])
   }
  }
 }
 cat('PASS | independently reconstructed strict LODO, thresholds, events, fixed and refitted BH switches, bootstrap percentiles:',dn,nrow(ll),'LODO records\n')
}
