#' Standardize immigration parameters in posterior samples from different model versions
#'
#' @param MCMC.samples an mcmc.list or matrix containing posterior samples.
#' @param imm.version character string identifying the parameterization of
#' immigration: "standardized" (default), "truncnormal_legacy",
#' "lognormal_legacy", or "normal_legacy" (original 2021 IPM).
#'
#' @details Convert avgImm and sigma.Imm to the mean and SD of the annual
#' immigration intensity on its natural scale, by posterior draw. For earlier
#' truncated Normal and lognormal models, retain the original distribution
#' parameters as loc.Imm and scale.Imm, or meanlog.Imm and sdlog.Imm, respectively.
#' The parameters of the original untruncated Normal model are already on the
#' natural scale and are retained unchanged, but pertain to a distribution
#' that can generate negative immigration intensities.
#'
#' @return a posterior sample matrix with standardized immigration parameters.
#' @export
#'
#' @examples

standardizeParams_Imm <- function(MCMC.samples, imm.version = "standardized"){
  
  ## Check input argument
  if(length(imm.version) != 1 || !(imm.version %in% c("standardized", "truncnormal_legacy",
                                                     "lognormal_legacy", "normal_legacy"))){
    stop("Unsupported immigration parameterization.")
  }
  
  ## Convert posterior samples to matrix
  samples <- as.matrix(MCMC.samples)
  imm.names <- c("avgImm", "sigma.Imm")
  
  # No immigration parameters in independent vital rate models
  if(!any(imm.names %in% colnames(samples))){return(samples)}
  if(!all(imm.names %in% colnames(samples))){
    stop("Both avgImm and sigma.Imm are required for immigration comparisons.")
  }
  if(any(!is.finite(samples[, imm.names, drop = FALSE])) ||
     any(samples[, "avgImm"] < 0 | samples[, "sigma.Imm"] < 0)){
    stop("Invalid immigration distribution parameters.")
  }
  
  ## Earlier truncated Normal parameterization
  if(imm.version == "truncnormal_legacy"){
    if(any(c("loc.Imm", "scale.Imm") %in% colnames(samples))){
      stop("The truncated Normal parameters appear to have been standardized already.")
    }
    loc.Imm <- samples[, "avgImm"]
    scale.Imm <- samples[, "sigma.Imm"]
    if(any(scale.Imm <= 0)){stop("scale.Imm must be positive.")}
    
    z.Imm <- loc.Imm/scale.Imm
    mills.Imm <- dnorm(z.Imm)/pnorm(z.Imm)
    samples[, "avgImm"] <- loc.Imm + scale.Imm*mills.Imm
    samples[, "sigma.Imm"] <- scale.Imm*sqrt(1 - z.Imm*mills.Imm - mills.Imm^2)
    samples <- cbind(samples, loc.Imm, scale.Imm)
  }
  
  ## Earlier lognormal parameterization
  if(imm.version == "lognormal_legacy"){
    if(any(c("loc.Imm", "scale.Imm", "meanlog.Imm", "sdlog.Imm") %in% colnames(samples))){
      stop("Specify the immigration parameterization of the unmodified legacy fit.")
    }
    if(any(samples[, "avgImm"] <= 0)){stop("The lognormal median must be positive.")}
    meanlog.Imm <- log(samples[, "avgImm"])
    sdlog.Imm <- samples[, "sigma.Imm"]
    
    samples[, "avgImm"] <- exp(meanlog.Imm + sdlog.Imm^2/2)
    samples[, "sigma.Imm"] <- samples[, "avgImm"]*sqrt(expm1(sdlog.Imm^2))
    samples <- cbind(samples, meanlog.Imm, sdlog.Imm)
  }
  
  if(any(!is.finite(samples[, imm.names, drop = FALSE]))){
    stop("Non-finite immigration moments after standardization.")
  }
  
  return(samples)
}
