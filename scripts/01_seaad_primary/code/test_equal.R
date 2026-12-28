# Run from the software root. No study files or network needed.
for(nm in c("nb2","models","equal_region","joint_masks"))
  source(file.path("audit_toolkit",paste0(nm,".R")))
stopifnot(requireNamespace("statmod",quietly=TRUE))
cat(R.version.string,"|",R.version$platform,"| statmod",as.character(packageVersion("statmod")),"\n")
set.seed(114)
regions <- c("AnG","DFC","HIP","LEC","MEC","MTG")
v <- data.frame(id=1:84,age=rnorm(84,83,6),sex=sample(c("Female","Male"),84,TRUE),
                pmi=runif(84,2,15),z=as.numeric(scale(rnorm(84))),latent=rnorm(84,0,.16))
x <- merge(expand.grid(id=v$id,region=regions),v,by="id")
x <- subset(x,!(region=="DFC"&z>1.1)&!(region%in%c("AnG","HIP","LEC")&id%%2==0))
x$multi <- runif(nrow(x))
x$lib <- round(runif(nrow(x),8e5,2e6))
x$y <- rnbinom(nrow(x),size=25,mu=x$lib*1e-4*exp(x$latent+ifelse(x$region=="HIP",.19,.08)*x$z))
fit <- equal_region(x,"z")
stopifnot(fit$status=="OK")
b <- fit$slopes
V <- fit$covariance
w <- rep(1/6,6)
u <- as.numeric(rownames(V)%in%c("DFC","MEC","MTG"))/3
stopifnot(sum(u)==1,max(abs(V-t(V)))<1e-9)
W <- rbind(B=w,C=u,C_minus_B=u-w)
theta <- drop(W%*%b)
se <- sqrt(diag(W%*%V%*%t(W)))
stopifnot(abs(theta[1]-fit$beta)<1e-10,abs(se[1]-fit$se)<1e-10,all(se>0),
          abs(se[3]^2-(se[1]^2+se[2]^2-2*drop(u%*%V%*%w)))<1e-10)
eligible <- matrix(TRUE,84,5)
eligible[84,4] <- FALSE
complete <- eligible
complete[1:10,1:2] <- FALSE
complete[6:14,3:5] <- FALSE
m <- joint_masks(eligible,complete,n_draws=999L)
stopifnot(all(m[1,,]==complete),any(m[2,,]!=complete))
for(i in seq_len(dim(m)[1]))stopifnot(all(m[i,,]<=eligible),all(crossprod(m[i,,])==crossprod(complete)))
cat("Synthetic only | donors",nrow(v),"rows",nrow(x),"\n")
for(j in 1:3)cat(sprintf("%s beta %.9f SE %.9f\n",names(theta)[j],theta[j],se[j]))
stopifnot(file.exists("code/expected.tsv"))
{
 e <- read.delim("code/expected.tsv")
 stopifnot(identical(as.character(e$contrast),names(theta)),max(abs(theta-e$beta),abs(se-e$se))<1e-6)
 cat("Numeric reference PASS | tolerance 1e-6\n")
}
cat("PASS | synthetic B, C, C minus B, covariance and 999 joint masks\n")
