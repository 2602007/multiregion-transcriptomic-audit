source("code/design.R")
K=c('gene','axis','cell')
z=cmp[cmp$strict&cmp$status==0,]
for(k in c("M1","B")){
 x=do.call(rbind,lapply(which(spec$model==k),function(i)readtab(sprintf('fits/%02d.tsv',i))))
 z=merge(z,setNames(x[x$valid,c(K,'beta','p')],c(K,paste0('DL_',k),paste0('DL_',k,'_p'))),by=K)
}
z$r_N=abs(z$beta/z$M1_beta);z$r_D=abs(z$DL_B/z$DL_M1)
z$factor_B=abs(z$DL_B/z$beta);z$factor_M1=abs(z$DL_M1/z$M1_beta)
z$M1_abs=abs(z$DL_M1)
lab=function(r)ifelse(r<.7,'lower',ifelse(r>1.3,'higher','within'))
z$group=paste(lab(z$r_N),lab(z$r_D),sep='_')
d=readtab('results/Dreamlet_shift_details.tsv')
w=merge(z,d,by=K)
stopifnot(nrow(w)==nrow(z),all(w$group.x==w$group.y),!anyDuplicated(d[K]))
for(i in c('factor_B','factor_M1','r_N','r_D','M1_abs','M1_beta','DL_M1','beta','DL_B','DL_M1_p','median_umi'))stopifnot(max(abs(w[[paste0(i,'.x')]]-w[[paste0(i,'.y')]]))<1e-9)
x=readtab('results/Dreamlet_shift_summary.tsv')
for(i in seq_len(nrow(x))){
 r=x[i,];g=r$group
 y=if(g=='all')z else if(startsWith(g,'higher_DL_only'))subset(z,group=='within_higher'& (paste0('higher_DL_only / ',cell)==g|paste0('higher_DL_only / ',axis)==g)) else subset(z,group==g)
 a=abs(y$DL_M1)<abs(y$M1_beta);b=abs(y$DL_B)>abs(y$beta)
 stopifnot(nrow(y)==r$n,sum(a)==r$smaller_den,sum(b)==r$larger_num,sum(a&b)==r$both_changes,sum(y$DL_M1_p<=y$cutoff)==r$M1_support,abs(min(y$M1_abs)-r$M1_abs_min)<1e-12,sum(y$DL_M1*y$DL_B<0)==r$flip_within_DL,sum(y$DL_M1*y$M1_beta<0)==r$flip_cross_M1,sum(abs(y$DL_M1)<.01)==r$below_0_01)
 for(k in c('factor_B','factor_M1','r_N','r_D','M1_abs','median_umi'))stopifnot(abs(median(y[[k]])-r[[paste0(k,'_med')]])<1e-10)
}
cat('PASS | paired B/M1 decomposition,',nrow(z),'records,',nrow(x),'summary rows, full 3-by-3 classifications | post hoc descriptive only\n')
