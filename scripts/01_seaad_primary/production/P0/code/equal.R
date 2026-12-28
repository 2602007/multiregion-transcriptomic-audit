options(digits=16)
for(u in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',u,'.R'))
a=read.delim('results/locked.tsv')
classes=unique(a$cell)
D=setNames(lapply(classes,function(c)read.delim(paste0('private/',c,'.tsv'))),classes)
one=function(i){
 k=a[i,];d=D[[k$cell]]
 d$y=d[[paste0('g',i-1)]]
 m=regions_for_audit(d)
 run=function(t){
  h=audit_design(d[m[[t]],],k$axis,type='interaction')
  f=audit_fast(h)
  if(f$status!='OK')return(data.frame(model=t,status=f$status,beta=NA_real_,se=NA_real_,DFC=NA_real_,MEC=NA_real_,MTG=NA_real_))
  jj=grep(':',names(f$coef),fixed=TRUE);stopifnot(length(jj)==2,all(levels(h$region)==c('DFC','MEC','MTG')))
  w=rep(0,length(f$coef));w[2]=1;w[jj]=1/3
  b=unname(f$coef[2]+c(0,f$coef[jj]))
  data.frame(model=t,status='OK',beta=mean(b),se=sqrt(drop(crossprod(w,f$cov%*%w))),DFC=b[1],MEC=b[2],MTG=b[3])
 }
 data.frame(k[rep(1,2),1:5],rbind(run('M2'),run('M3')))
}
res=list()
for(i in seq(1,nrow(a),by=300)){
 res[[length(res)+1]]=do.call(rbind,parallel::mclapply(i:min(nrow(a),i+299),one,mc.cores=2))
 cat(i,'done\n')
}
g=do.call(rbind,res)
print(table(g$status))
write.table(g,'results/nb_equal.tsv',row.names=FALSE,quote=FALSE,sep='\t')
