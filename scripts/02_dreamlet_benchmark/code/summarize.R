source('code/design.R')
v=readtab('results/Dreamlet_estimates.tsv')
ref=readtab('../ref/stage_A.tsv')
ref=subset(ref,family=="main")
keys=c("gene","cell","axis")
stopifnot(nrow(v)==194570,!anyDuplicated(v[c(keys,'model')]),nrow(ref)==155656)
specs=list();hits=list()
for(k in c("M1","M2","M3","M4","B")){
 d=v[v$model==k,];stopifnot(nrow(d)==38914)
 x=merge(cmp,d[c(keys,'beta','se','p','valid')],by=keys,suffixes=c('','_d'))
 stopifnot(nrow(x)==4525)
 if(k=="B"){
  x$ref=x$beta;x$refse=x$se;x$refp=x$p
 }else{
  r=ref[ref$model==k,c(keys,'beta','se','p')]
  names(r)[4:6]=c('ref','refse','refp')
  x=merge(x,r,by=keys)
 }
 stopifnot(nrow(x)==4525)
 for(stage in c('discoveries','strict'))for(cl in c('all',unique(cmp$cell)))for(ax in c('both',unique(cmp$axis))){
  u=x[(stage=='discoveries'|x$strict)&(ax=='both'|x$axis==ax)&(cl=='all'|x$cell==cl),]
  r=is.finite(u$ref)&is.finite(u$refse)&is.finite(u$refp)
  t=u[r&u$valid,]
  if(nrow(t)<2)stop("Too few joint estimates")
  specs[[length(specs)+1]]=data.frame(model=k,stage=stage,cell=cl,axis=ax,total=nrow(u),nb_failed=sum(!r),dreamlet_failed=sum(!u$valid),joint=nrow(t),rho=cor(t$ref,t$beta_d,method='spearman'),median_abs_delta=median(abs(t$beta_d-t$ref)),sign_flips=sum(t$ref*t$beta_d<0),median_SE_ratio=median(t$se_d/t$refse),median_normal_width_nb=median(2*qnorm(.975)*t$refse),median_normal_width_dl=median(2*qnorm(.975)*t$se_d),nb_only=sum(t$refp<=t$cutoff&t$p_d>t$cutoff),dl_only=sum(t$refp>t$cutoff&t$p_d<=t$cutoff))
 }
 hits[[k]]=x
}
w=cmp[cmp$strict,c(keys,'idx','M1_beta','M3_beta','M4_beta','status','beta')]
for(k in names(hits)){
 d=hits[[k]];j=match(w$idx,d$idx)
 w[[paste0('DL_',k)]]=ifelse(d$valid[j],d$beta_d[j],NA_real_)
}
w$nb_event=with(w,abs(M3_beta)<.7*abs(M1_beta)|abs(M4_beta)<.7*abs(M1_beta))
w$dl_event=with(w,abs(DL_M3)<.7*abs(DL_M1)|abs(DL_M4)<.7*abs(DL_M1))
w$dl_event[!is.finite(w$DL_M1)|w$DL_M1==0]=NA
w$dl_ratio=abs(w$DL_B/w$DL_M1)
w$nb_ratio=abs(w$beta/w$M1_beta)
ok=complete.cases(w[c('M1_beta','M3_beta','M4_beta','DL_M1','DL_M3','DL_M4')])&w$DL_M1!=0
w$joint_restriction=ok
ok2=is.finite(w$dl_ratio)&is.finite(w$nb_ratio)
w$joint_shift=ok2
stopifnot(nrow(w)==2821,sum(w$nb_event,na.rm=T)==467)
export(do.call(rbind,specs),'results/Dreamlet_summary.tsv')
export(w,'results/Dreamlet_strict.tsv')
export(data.frame(strict=nrow(w),joint_restriction=sum(ok),nb=sum(w$nb_event[ok]),dl=sum(w$dl_event[ok]),both=sum(w$nb_event[ok]&w$dl_event[ok]),joint_shift=sum(ok2),nb_lower=sum(w$nb_ratio[ok2]<.7),nb_higher=sum(w$nb_ratio[ok2]>1.3),dl_lower=sum(w$dl_ratio[ok2]<.7),dl_higher=sum(w$dl_ratio[ok2]>1.3)),'results/Dreamlet_decisions.tsv')
print(subset(do.call(rbind,specs),stage=='strict'&cell=='all'&axis=='both'))
