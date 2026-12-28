# Required columns: id,region,age,sex,pmi,lib,multi,y and globally standardized scores.
regions_for_audit=function(d,core=c('DFC','MEC','MTG')){
 stopifnot(!anyDuplicated(d[c('id','region')]),all(core%in%d$region))
 m=d$region%in%core;cnt=table(d$id[m])
 ok=d$id%in%names(cnt)[cnt==length(core)]
 list(M1=rep(TRUE,nrow(d)),M2=m,M3=m&ok,M4=ok)
}
audit_design=function(d,axis,other=NULL,type='main'){
 d$region=factor(as.character(d$region))
 d$sex=factor(d$sex)
 once=!duplicated(d$id)
 for(k in c('age','pmi'))d[[k]]=(d[[k]]-mean(d[[k]][once]))/sd(d[[k]][once])
 d$tech=d$multi-ave(d$multi,d$region)
 vars=c(axis,'age','sex','pmi','region','tech')
 if(type=='dual')vars=c(vars,other)
 if(type=='interaction')vars=c(vars,paste0(axis,':region'))
 if(type=='curve')vars=c(vars,paste0('I(',axis,'^2)'))
 X=model.matrix(reformulate(vars),d)
 stopifnot(nrow(X)==nrow(d),colnames(X)[2]==axis,all(is.finite(X)),all(d$lib>0))
 list(X=X,id=d$id,off=log(d$lib),y=d$y,region=d$region)
}
audit_fast=function(a){
 fail=function(b)list(status=b,beta=NA_real_,se=NA_real_,p=NA_real_,ll=NA_real_,sigma=NA_real_,phi=NA_real_,grad=NA_real_,k=NA_integer_)
 X=a$X;p=ncol(X)
 if(sum(a$y)==0)return(fail('all_zero'))
 if(qr(X,tol=1e-9)$rank<p)return(fail('rank'))
 if(length(unique(a$id))<50 || sum(table(a$id)>=2)<20 || min(table(a$region))<10)return(fail('coverage'))
 for(k in c(9L,17L)){
  res=tryCatch({
   D=precon(X,a$id)
   f=engine(X,a$y,a$off,a$id,k)
   o=fit2(a,f,D,'BFGS',if(k==9)'A' else 'B',TRUE)
   z=f(o$th,TRUE);sd=exp(o$th[p+2]);phi=exp(o$th[p+1])
   b=validate_fit(o$exit,max(abs(z$g)),sd,phi,z$H)
   if(b=='OK'){
    se=spread(z$H)
    v=engine(X,a$y,a$off,a$id,k+8L)(o$th,TRUE)
    if(!all(is.finite(se))||any(se<=0)||abs(v$f-z$f)>1e-5||max(abs(v$g-z$g))>1e-4||max(abs(spread(v$H)[1:p]-se[1:p]))>1e-5)b='quadrature'
   }
   if(b!='OK')fail(b) else list(status='OK',beta=o$th[2],se=se[2],p=2*pnorm(-abs(o$th[2]/se[2])),ll=-z$f,sigma=sd,phi=phi,grad=max(abs(z$g)),k=k,coef=setNames(o$th[1:p],colnames(X)),cov=solve(z$H)[1:p,1:p,drop=F])
  },error=function(e)fail(paste0('error_',substr(gsub('[\t\n]',' ',conditionMessage(e)),1,80))))
  if(res$status=='OK')break
 }
 res
}
audit_four=function(d,axis,core=c('DFC','MEC','MTG')){
 sets=regions_for_audit(d,core)
 lapply(sets,function(m)audit_fast(audit_design(d[m,],axis)))
}
