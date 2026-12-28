# Inputs: complete and eligible are logical donor x class matrices in the same order.
# FALSE outside class eligibility. Returns observed and draw masks (draw x donor x class).
joint_masks <- function(eligible, complete, n_draws=999L, seed=6122601L) {
 stopifnot(is.matrix(eligible),is.logical(eligible),is.logical(complete),
           identical(dim(eligible),dim(complete)),identical(dimnames(eligible),dimnames(complete)),
           !anyNA(eligible),!anyNA(complete),all(!complete | eligible),n_draws>=1)
 pat <- function(z) apply(z,1,paste,collapse='.')
 blocks <- split(seq_len(nrow(eligible)), pat(eligible))
 ans <- array(FALSE,dim=c(n_draws+1L,dim(eligible)))
 ans[1,,] <- complete
 set.seed(seed)
 for(j in seq_len(n_draws)){
  src <- seq_len(nrow(eligible))
  for(i in blocks) src[i] <- i[sample.int(length(i))]
  ans[j+1,,] <- complete[src,,drop=FALSE]
 }
 ans
}
