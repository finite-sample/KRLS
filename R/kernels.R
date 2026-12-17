## Kernel evaluation shared by krls() (training kernel) and
## predict.krls() (test-by-training kernel). Keeping the definitions in
## one place ensures predictions use the kernel the model was fit with.

## Kernels accepted by krls(whichkernel = ).
.krls_kernels <- c("gaussian", "linear", "poly2", "poly3", "poly4")

## Polynomial-family kernel between the rows of X1 and the rows of X2.
## X2 = NULL gives the symmetric kernel of X1 with itself.
.poly_kernel <- function(X1, X2 = NULL, whichkernel) {
  G <- tcrossprod(X1, X2)
  switch(whichkernel,
         linear = G,
         poly2  = (G + 1)^2,
         poly3  = (G + 1)^3,
         poly4  = (G + 1)^4,
         stop("No valid Kernel specified"))
}

## Kernel between the rows of newX and the rows of anchors, n_new x n_anchor.
.cross_kernel <- function(newX, anchors, whichkernel, sigma) {
  if (whichkernel == "gaussian") {
    # gausskernel() goes through dist(), which rescales distances over the
    # non-missing dimensions when newX has missing values.
    nn <- nrow(newX)
    matrix(gausskernel(rbind(newX, anchors),
                       sigma = sigma)[1:nn, (nn + 1):(nn + nrow(anchors))],
           nrow = nn, byrow = FALSE)
  } else {
    unname(.poly_kernel(newX, anchors, whichkernel))
  }
}

## Kernel used by a fitted krls object. Fits from KRLS < 1.7-2 did not
## record it, so for those it is recovered by matching the stored kernel
## matrix against each supported kernel. X_anchor is the training X in
## kernel space.
.fit_kernel <- function(object, X_anchor) {
  if (!is.null(object$whichkernel)) return(object$whichkernel)
  # Nystrom fits are always Gaussian. Without a stored K there is nothing
  # to match against, so keep the historical Gaussian default.
  if (!is.null(object$landmarks) || is.null(object$K)) return("gaussian")

  idx   <- seq_len(min(50L, nrow(X_anchor)))
  K_ref <- unname(object$K[idx, idx, drop = FALSE])
  X_ref <- X_anchor[idx, , drop = FALSE]
  for (kern in .krls_kernels) {
    K_try <- .cross_kernel(X_ref, X_ref, kern, object$sigma)
    if (isTRUE(all.equal(K_try, K_ref, tolerance = 1e-6,
                         check.attributes = FALSE))) return(kern)
  }
  stop("cannot determine which kernel this krls object was fit with; ",
       "please refit with the current version of KRLS")
}

## Sum of squared leave-one-out errors in squared outcome units. Fits from
## KRLS < 1.7-2 (recognizable by the missing whichkernel field) stored the
## standardized sum times sd(y) rather than var(y).
.loo_sse <- function(object) {
  if (is.null(object$Looe)) return(NA_real_)
  sse <- as.numeric(object$Looe)
  if (is.null(object$whichkernel)) sse <- sse * stats::sd(as.numeric(object$y))
  sse
}
