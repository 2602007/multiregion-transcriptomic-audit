# Source nb2.R and models.R first. Scores must already be standardized.
equal_region <- function(d, axis, expected=c("AnG","DFC","HIP","LEC","MEC","MTG")) {
 stopifnot(!anyDuplicated(d[c("id","region")]), !anyDuplicated(expected),
           length(expected)>1L, setequal(unique(as.character(d$region)),expected))
 h <- audit_design(d,axis,type="interaction")
 fit <- audit_fast(h)
 if (fit$status!="OK") return(fit)
 r <- levels(h$region)
 j <- grep(":",names(fit$coef),fixed=TRUE)
 stopifnot(length(j)==length(r)-1L, all(endsWith(names(fit$coef)[j],paste0("region",r[-1]))))
 T <- matrix(0,length(r),length(fit$coef),dimnames=list(r,names(fit$coef)))
 T[,2] <- 1
 T[-1,j] <- diag(length(j))
 b <- drop(T%*%fit$coef)
 V <- T%*%fit$cov%*%t(T)
 se <- sqrt(mean(V))
 stopifnot(is.finite(se),se>0)
 list(status="OK",slopes=b,covariance=V,beta=mean(b),se=se,
      ci=mean(b)+qnorm(c(.025,.975))*se,p=2*pnorm(-abs(mean(b)/se)),sigma=fit$sigma,phi=fit$phi)
}
