#' Calculate the Poisson rate from the conditional mean of a zero-truncated Poisson distribution
#'
#' Invert rho = lambda/(1 - exp(-lambda)), where rho is expected litter size
#' conditional on breeding and lambda is the rate of the untruncated Poisson
#' distribution. For small values of rho - 1, use a series expansion to avoid
#' numerical cancellation. Otherwise, use Newton iteration (max. 20 iterations).
#'
#' @param rho.excess numeric scalar. Expected conditional litter size minus 1
#' (positive).
#'
#' @return numeric scalar. Rate of the untruncated Poisson distribution.
#' @export
#'
#' @examples

calculateLambdaRho <- nimble::nimbleFunction(
  run = function(rho.excess = double(0)){
    returnType(double(0))

    # Series expansion for small values of rho - 1 (avoid numerical cancellation)
    if(rho.excess < 0.01){
      return(rho.excess*(2 + rho.excess*(-2/3 + rho.excess*(4/9 + rho.excess*(-44/135 + rho.excess*104/405)))))
    }

    # Newton iteration for the positive solution of lambda = rho*(1 - exp(-lambda))
    rho <- 1 + rho.excess
    lambda <- 2*rho.excess
    if(lambda > rho){lambda <- rho}
    for(i in 1:20){
      exp.lambda <- exp(-lambda)
      step <- (lambda - rho*(1 - exp.lambda))/(1 - rho*exp.lambda)
      lambda <- lambda - step
      if(abs(step) < 1e-12*lambda){
        return(lambda)
      }
    }
    return(lambda)
  }
)
