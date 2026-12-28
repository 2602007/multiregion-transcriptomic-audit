source('code/design.R')
d=readtab('results/Dreamlet_estimates.tsv')
qc=readtab('results/Dreamlet_fit_QC.tsv')
np=readtab('results/Dreamlet_paired.tsv')
g=readtab('results/Dreamlet_GLRX3.tsv')
f=readtab('results/Dreamlet_unselected_M1.tsv')
keys=c('cell','gene','axis')
stopifnot(nrow(qc)==50,nrow(np)==126,nrow(g)==5,nrow(f)==6)
for(i in seq_len(nrow(spec))){
 v=spec[i,];w=qc[qc$cell==v$cell&qc$axis==v$axis&qc$model==v$model,]
 z=readtab(sprintf('fits/%02d.tsv',i));a=d[d$cell==v$cell&d$axis==v$axis&d$model==v$model,]
 stopifnot(nrow(w)==1,w$n==v$eligible,w$valid==sum(z$valid),w$failed==sum(!z$valid),max(z$logCPM_max_error)<=1e-6,isTRUE(all.equal(a,z,check.attributes=FALSE,tolerance=1e-12)))
}
ref=readtab('../ref/stage_A.tsv')
m=merge(subset(ref,family=='main'&model=='M1'),subset(d,model=='M1'),by=keys)
for(i in 1:nrow(f)){
 y=f[i,];r=m[y$cell=='all'|m$cell==y$cell,]
 t=subset(r,status=='OK'&valid)
 stopifnot(nrow(r)==y$n,nrow(t)==y$joint,sum(t$beta.x*t$beta.y<0)==y$flips,
 abs(cor(t$beta.x,t$beta.y,method='spearman')-y$rho)<1e-10,abs(median(abs(t$beta.x-t$beta.y))-y$mad)<1e-10,abs(median(t$se.y/t$se.x)-y$median_se_ratio)<1e-10)
}
s=readtab('results/Dreamlet_strict.tsv')
x=merge(s,cmp[c(keys,'M2_beta')],by=keys)
check=function(y,tag){
 m=function(key)if(tag=='DL')y[[paste0('DL_',key)]]else if(key=='B')y$beta else y[[paste0(key,'_beta')]]
 denom=abs(m('M1'));denom[denom==0]=NA
 a=abs(m('M2'))/denom;b=abs(m('M3'))/denom;c=abs(m('M4'))/denom;d=abs(m('B'))/denom
 out=data.frame(M2=a,M3=b,M4=c,restriction=pmin(b,c),B_lower=d,B_higher=d,B_either=d)
 out
}
for(i in 1:nrow(np)){
 v=np[i,];u=v$stratum
 q=x[u=='all'|x$axis==u|x$cell==u|paste(x$cell,x$axis,sep=' / ')==u,]
 a=check(q,'NB')[[v$event]];b=check(q,'DL')[[v$event]]
 sel=is.finite(a)&is.finite(b)
 flag=function(y)switch(v$event,B_higher=y>1.3,B_either=(y>1.3|y<.7),y<.7)
 l=flag(a[sel]);r=flag(b[sel])
 stopifnot(v$strict==nrow(q),v$joint==sum(sel),v$nb==sum(l),v$dl==sum(r),v$both==sum(l&r),v$neither==sum(!l&!r),v$nb_only==sum(l&!r),v$dl_only==sum(!l&r),abs(v$median_abs_ratio_gap-median(abs(a[sel]-b[sel])))<1e-11)
}
h=subset(d,gene=='GLRX3'&cell=='Oli'&axis=='CPS_Global_pTau')
stopifnot(all(h$valid),identical(h$model,g$model),max(abs(g$beta-h$beta))<1e-11,max(abs(g$retained-abs(h$beta/h$beta[h$model=='M1'])))<1e-11,all(as.logical(g$support)==(h$p<=cmp$cutoff[1])),all(as.logical(g$valid)==h$valid),max(abs(g$p-h$p))<1e-12,max(abs(g$fixed_cutoff-cmp$cutoff[1]))<1e-12)
cat('PASS | 50 original stratum outputs,',nrow(d),'slots,',sum(d$valid),'valid | logCPM max error',max(d$logCPM_max_error),'| 126 paired event rows + 6 unscreened summaries + 5 GLRX3 rows\n')
