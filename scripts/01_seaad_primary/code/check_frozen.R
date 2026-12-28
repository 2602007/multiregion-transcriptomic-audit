# Independent read-back of two post hoc tabulations and the C vs B margin.
# No model calls or random draws. Paths relative to the package root.
rd <- function(path) read.delim(path,stringsAsFactors=FALSE,na.strings="NA",check.names=FALSE)
d <- subset(rd("source_data/V5_deep.tsv"), family=="main")
r <- rd("results/comparisons.tsv")
r$strict <- as.logical(r$strict)
stopifnot(!anyDuplicated(d[c("gene","cell","axis")]), !anyDuplicated(r$idx))
d <- merge(d,r[c("gene","cell","axis","idx","strict","status","beta")],by=c("gene","cell","axis"))
stopifnot(nrow(d)==4525,all(d$strict==(d$ld_support==d$ld_actual)))
# Compare extrema directly with the absolute boundary. Keep the common support.
e <- subset(d,ld_actual==ld_valid & ld_failed==0 & ld_flips==0 & is.finite(M3_beta) & is.finite(M4_beta))
sg <- with(e, abs(ld_min_b/M1_beta)<.7 | abs(ld_max_b/M1_beta)<.7)
rg <- with(e, pmin(abs(M3_beta/M1_beta),abs(M4_beta/M1_beta))<.7)
x <- subset(d,strict)
m <- with(x,abs(M3_beta/M1_beta)<.7)
n <- with(x,abs(M4_beta/M1_beta)<.7)
u <- (m|n)%in%TRUE
b <- with(x, abs(beta/M1_beta))
lo <- x$status==0 & b<.70
hi <- x$status==0 & b>1.30
got <- c(relaxed=nrow(e),single=sum(sg),regional_relaxed=sum(rg),both_relaxed=sum(sg&rg),
 strict=nrow(x),M3=sum(m,na.rm=TRUE),M4=sum(n,na.rm=TRUE),intersect=sum(m&n,na.rm=TRUE),
 union=sum(u),unresolved=sum(is.na(m|n)),validB=sum(x$status==0),shift=sum(lo|hi),
 union_valid=sum(u & x$status==0),overlap=sum(u & (lo|hi)),overlap_down=sum(u&lo),overlap_up=sum(u&hi))
ref <- rd("supplement/posthoc.tsv")
stopifnot(identical(names(ref),names(got)), all(got==unlist(ref)), all(got==c(4519,9,852,5,2821,440,131,104,467,1,2820,23,467,11,0,11)))
print(got)
f <- rd("supplement/posthoc_flags.tsv")
f[names(got)] <- lapply(f[names(got)],as.logical)
for(col in names(got))stopifnot(sum(f[[col]])==got[col])
stopifnot(setequal(e$idx[sg],f$idx[f$single]),setequal(e$idx[rg],f$idx[f$regional_relaxed]),
 setequal(x$idx[u],f$idx[f$union]),setequal(x$idx[u&(lo|hi)],f$idx[f$overlap]))
a <- rd("supplement/contrast_109.tsv")
stopifnot(nrow(a)==109, sum(a$delta_L>0 | a$delta_U<0)==97, sum(a$margin_L>0)==0)
cat("PASS | frozen tables only | counts, joint membership and 109 / 97 / 0\n")
