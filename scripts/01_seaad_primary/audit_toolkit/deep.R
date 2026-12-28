# Routines for one cell class, measurements grouped by donor.
audit_smd=function(x,keep) {
 a=x[keep & !is.na(x)]; b=x[!keep & !is.na(x)]
 if(min(length(a),length(b))<2)return(NA_real_)
 (mean(a)-mean(b))/sqrt((var(a)+var(b))/2)
}
audit_masks=function(d,core=c('DFC','MEC','MTG'),draws=100,seed=20261225){
 sets=regions_for_audit(d,core)
 ids=sort(unique(d$id))
 stopifnot(setequal(ids,d$id[sets$M2]))
 n=length(unique(d$id[sets$M3]))
 set.seed(seed)
 list(sets=sets,ids=ids,draws=replicate(draws,sample(ids,n,replace=FALSE),simplify=FALSE))
}
# All linear columns retained. Reusing full-sample reference coding changes only
# nuisance parameters (intercept and regional intercepts), never the target slope.
cut_design=function(a,k){
 list(X=a$X[k,,drop=FALSE],off=a$off[k],id=a$id[k],region=a$region[k],y=a$y[k])
}
# Start near the parent solution. Fall back to the cold optimizer on any diagnostic.
audit_refit=function(a,parent,warm=TRUE){
 bad=function(b)list(status=b,beta=NA_real_,se=NA_real_,p=NA_real_)
 if(length(unique(a$id))<50||sum(table(a$id)>=2)<20||min(table(a$region))<10)return(bad('coverage'))
 if(qr(a$X,tol=1e-9)$rank<ncol(a$X))return(bad('rank'))
 if(sum(a$y)==0)return(bad('all_zero'))
 if(warm && parent$status=='OK'){
  u=tryCatch({
   p=ncol(a$X);k=parent$k
   f=engine(a$X,a$y,a$off,a$id,k)
   th=c(as.numeric(parent$coef),log(parent$phi),log(parent$sigma))
   for(i in seq_len(9)){
    z=f(th,TRUE)
    if(max(abs(z$g))<=1e-5)break
    step=drop(solve(z$H,z$g))
    if(max(abs(step))>1||any(!is.finite(step))||sum(z$g*step)<=0)stop('step')
    th=th-step
   }
   z=f(th,TRUE)
   if(max(abs(z$g))>1e-5||validate_fit(0,max(abs(z$g)),exp(th[p+2]),exp(th[p+1]),z$H)!='OK')stop('diagnostic')
   hi=engine(a$X,a$y,a$off,a$id,k+8)(th,TRUE)
   se=spread(z$H)
   if(abs(hi$f-z$f)>1e-5||max(abs(hi$g-z$g))>1e-4||!all(is.finite(se))||max(abs(spread(hi$H)[1:p]-se[1:p]))>1e-5)stop('integration')
   list(status='OK',beta=th[2],se=se[2],p=2*pnorm(-abs(th[2]/se[2])))
  },error=function(e)NULL)
  if(!is.null(u)){u$solver='warm';return(u)}
 }
 u=audit_fast(a);u$solver='cold';u
}
audit_delete=function(a,base,ids,warm=TRUE){
 stopifnot(setequal(ids,a$id))
 t(vapply(ids,function(i){
  b=audit_refit(cut_design(a,a$id!=i),base,warm)
  c(beta=unname(b$beta),se=unname(b$se),p=unname(b$p),cold=as.numeric(identical(b$solver,'cold')))
 },numeric(4)))
}
audit_lodo=function(x,base,cutoff,coordinated=84){
 ok=is.finite(x[,'p']);same=(sign(x[,'beta'])==sign(base$beta))&ok
 hits=sum(same & x[,'p']<=cutoff)
 c(actual=nrow(x),valid=sum(ok),failed=sum(!ok),unchanged=coordinated-nrow(x),support=hits,
 coordinated_support=hits+(coordinated-nrow(x))*as.integer(base$p<=cutoff),
 all_pass=as.integer(hits==nrow(x)),atleast80=as.integer(hits>=80),flips=sum(ok&!same),
 min_b=if(any(ok))min(x[ok,'beta'])else NA,max_b=if(any(ok))max(x[ok,'beta'])else NA,
 max_shift_se=if(any(ok))max(abs(x[ok,'beta']-base$beta))/base$se else NA)
}
audit_random=function(a,base,draws,warm=TRUE){
 t(vapply(draws,function(ids){
  u=audit_refit(cut_design(a,a$id%in%ids),base,warm)
  c(beta=unname(u$beta),se=unname(u$se),p=unname(u$p),cold=as.numeric(identical(u$solver,'cold')))
 },numeric(4)))
}
audit_tail=function(v,base,target,minvalid=.9){
 ok=is.finite(v[,'beta']);b=base$beta
 att=sign(b)*(b-target$beta);null=sign(b)*(b-v[ok,'beta'])
 n=sum(ok);usable=n>=minvalid*nrow(v)&&is.finite(att)&&is.finite(b)&&b!=0
 q=if(n>0 && is.finite(b))quantile(null,c(.025,.5,.975),names=FALSE)else rep(NA_real_,3)
 c(valid=n,observed=att,null_lo=q[1],null_med=q[2],null_hi=q[3],
   tail=if(usable)(1+sum(null>=att))/(1+n)else NA_real_)
}
audit_plot=function(r,filename){
 stopifnot(all(c('M1','M3','M4')%in%names(r)))
 pdf(filename,width=8,height=4)
 on.exit(dev.off())
 par(mfrow=c(1,2),mar=c(4,4,2,1))
 for(m in c('M3','M4')){
  plot(r$M1,r[[m]],pch=16,col='#256678',xlab='M1 log rate slope',ylab=paste(m,'log rate slope'))
  abline(0,1,col='#B75030',lty=2)
 }
}
