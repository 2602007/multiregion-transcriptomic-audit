options(digits=16)
for(f in c('nb2','models'))source(paste0('../v0.5_methods_audit/audit_toolkit/',f,'.R'))
a=read.delim('results/estimates.tsv',check.names=FALSE)
a$strict=as.logical(a$strict)
set.seed(6122606)
k=unlist(lapply(split(seq_len(nrow(a)),list(a$cell,a$axis)),function(i){
 h=i[a$status[i]==0];z=h[a$strict[h]]
 c(sample(z,12),sample(h,5),head(h[order(-a$inflation[h])],3),head(z[order(a$ratio[z])],2),head(z[order(-a$ratio[z])],2))
}))
k=sort(unique(c(k,which(a$status!=0 | a$max_zero>.25 | a$ratio<.7 | a$ratio>1.3))))
ds=setNames(lapply(unique(a$cell),function(c)read.delim(paste0('private/',c,'.tsv'))),unique(a$cell))
one=function(i){
 d=ds[[a$cell[i]]];d$y=d[[paste0('y',a$idx[i])]]
 h=audit_design(d,a$axis[i],type='interaction');f=audit_fast(h)
 r=levels(h$region)
 v=rep(NA_real_,44)
 if(f$status=='OK'){
 J=grep(':',names(f$coef),fixed=TRUE)
 T=matrix(0,6,length(f$coef));T[,2]=1;T[2:6,J]=diag(5)
 slope=T%*%f$coef;V=T%*%f$cov%*%t(T)
 L=colMeans(T)
 v=c(drop(L%*%f$coef),sqrt(drop(L%*%f$cov%*%L)),slope,as.vector(V))
 }
 names(v)=c('Rbeta','Rse',r,as.vector(outer(r,r,paste,sep='_')))
 data.frame(a[i,c('idx','gene','cell','axis','strict','status','beta','se')],Rstatus=f$status,Rphi=f$phi,Rsigma=f$sigma,Rgrad=f$grad,as.list(v),check.names=FALSE)
}
x=do.call(rbind,parallel::mclapply(k,one,mc.cores=5))
write.table(x,'results/R_check.tsv',sep='\t',quote=FALSE,row.names=FALSE)
print(table(x$status,x$Rstatus));print(table(x$cell,x$axis))
print(x[x$status!=0|x$Rstatus!='OK',1:12])
for(j in c('beta','se')){
 v=abs(x[[j]]-x[[paste0('R',j)]])
 print(max(v,na.rm=TRUE));print(x[which.max(v),1:14])
}
print(sessionInfo())
