# Input vectors must span the full planned family, including failed slots as NA.
family_bh <- function(p, alpha=.05) {
 stopifnot(length(p)>0,alpha>0,alpha<1,all(is.na(p)|(is.finite(p)&p>=0&p<=1)))
 q <- p.adjust(p,"BH",n=length(p))
 list(q=q,cutoff=if(any(q<alpha,na.rm=TRUE)) max(p[which(q<alpha)]) else NA_real_)
}
# Distinguish attenuation, loss of corrected support and inestimable results.
restricted_results <- function(beta, restricted, p, q, cutoff, ratio=.70, alpha=.05) {
 stopifnot(length(unique(lengths(list(beta,restricted,p,q))))==1,all(is.finite(beta)&beta!=0),
           length(cutoff)==1,is.finite(cutoff),ratio>0)
 ok <- is.finite(restricted)&is.finite(p)&is.finite(q)
 same <- sign(beta)==sign(restricted)
 r <- abs(restricted/beta)
 reason <- ifelse(!ok,"indeterminate",ifelse(!same,"sign change",
          ifelse(q<alpha,"retained",ifelse(p<=cutoff,"BH only","fails both"))))
 data.frame(ratio=ifelse(ok,r,NA_real_),attenuation=ifelse(ok,r<ratio,NA),
            lost=ifelse(ok,reason!="retained",NA),reason)
}
# Arrays are associations by synchronized draw. Missing fits cannot trigger events.
sync_count <- function(b, strict, core, full, observed_core, observed_full, ratio=.70, complete=FALSE) {
 stopifnot(is.matrix(core),identical(dim(core),dim(full)),ncol(core)>0,
           all(lengths(list(b,strict,observed_core,observed_full))==nrow(core)),
           all(is.finite(b)&b!=0),!anyNA(strict))
 ok <- is.finite(core)&is.finite(full)
 certain <- is.finite(observed_core)&is.finite(observed_full)&rowSums(!ok)==0
 use <- as.logical(strict)&(!complete|certain)
 event <- function(a,z) use & ((is.finite(a)&abs(a)<ratio*abs(b))|(is.finite(z)&abs(z)<ratio*abs(b)))
 obs <- sum(event(observed_core,observed_full))
 null <- colSums(event(core,full))
 list(eligible=sum(use),complete=sum(certain&use),observed=obs,draws=null,
      tail=(1+sum(null>=obs))/(1+length(null)))
}
