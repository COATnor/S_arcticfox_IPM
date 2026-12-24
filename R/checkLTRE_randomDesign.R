#' Check approximation quality of a random design transient LTRE
#'
#' @param LTRE_results a list of results from runLTRE_randomDesign().
#' @param paramSamples a list of posterior samples from extractParamSamples().
#' @param Amax integer. Number of age classes.
#' @param Tmax integer. Number of years in the analysis.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param plot logical. If TRUE, saves diagnostic scatterplots in the "Plots" folder.
#' @param save logical. If TRUE, saves posterior summaries as .csv files.
#' @param returnSamples logical. If TRUE, also returns the sample-wise diagnostics.
#'
#' @details The temporal variance of realized population growth is compared with
#' that of deterministic growth projected from the posterior vital rates, age
#' structure and immigration, and with the sum of LTRE contributions. The
#' projection using absolute immigration represents the IPM's demographic
#' expectation; for perRecruit, a second projection reveals the discrepancy
#' introduced by the recruitment-based immigration parameterization.
#'
#' Sample-wise variance ratios separate the projection discrepancy
#' (Projected/Realized), parameterization discrepancy (Projected_LTRE/Projected,
#' perRecruit only) and Taylor approximation (Explained/Projected_LTRE, or
#' Explained/Projected when equivalent). Ratios close to 1 indicate agreement;
#' ratios above/below 1 indicate over-/underestimation. Explained/Realized
#' assesses overall agreement but is not an explained fraction bounded by 1.
#' Temporal correlations assess agreement of realized and projected annual
#' growth within each posterior sample. Differences between realized and
#' projected growth may reflect demographic stochasticity, not LTRE error.
#'
#' @return a list with posterior summaries of variances, variance ratios and
#' temporal correlations (median and credible interval), optionally including
#' the corresponding sample-wise quantities. Ratios/correlations with zero denominators are
#' undefined (NA); summaries report the number of finite draws used.
#' @export
#'
#' @examples

checkLTRE_randomDesign <- function(LTRE_results, paramSamples, Amax, Tmax,
                                    CI = 0.95, plot = FALSE, save = FALSE, returnSamples = FALSE){
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Extract immigration parameterization and posterior samples
  Immigration <- LTRE_results$Immigration
  if(length(Immigration) != 1 || !(Immigration %in% c("perCapita", "absolute", "perRecruit"))){
    stop("LTRE results lack valid immigration parameterization information.")
  }
  p <- paramSamples$t
  nosamples <- nrow(p$lambda)
  if(!is.matrix(p$lambda) || Amax < 2 || Tmax < 3 || ncol(p$lambda) != Tmax-1 ||
     !identical(dim(p$n), c(as.integer(nosamples), as.integer(Amax), as.integer(Tmax)))){
    stop("Posterior sample dimensions do not match Amax and Tmax.")
  }
  if(!identical(dim(p$N_tot), c(as.integer(nosamples), as.integer(Tmax))) ||
     any(!is.finite(p$N_tot[, 1:(Tmax-1)])) || any(p$N_tot[, 1:(Tmax-1)] <= 0)){
    stop("Total population sizes must be finite and positive at the start of each growth interval.")
  }
  
  ## Calculate projected growth for each posterior sample and growth interval
  lambda_Imm <- lambda_LTRE <- matrix(NA, nrow = nosamples, ncol = Tmax-1)
  a.next <- pmin(2:(Amax+1), Amax)
  
  for(t in 1:(Tmax-1)){
    S <- matrix(p$S[, , t], nrow = nosamples, ncol = Amax)
    n <- matrix(p$n[, , t], nrow = nosamples, ncol = Amax)
    F <- 0.5*matrix(p$Psi[, a.next, t+1], nrow = nosamples, ncol = Amax)*
      matrix(p$rho[, a.next, t+1], nrow = nosamples, ncol = Amax)*p$S0[, t+1]
    
    surv <- rowSums(S*n)
    recr <- rowSums(S*n*F)
    
    lambda_Imm[, t] <- surv + recr + p$Imm[, t+1]/p$N_tot[, t]
    lambda_LTRE[, t] <- switch(Immigration,
                                absolute = lambda_Imm[, t],
                                perCapita = surv + recr + p$immPC[, t+1],
                                perRecruit = surv + recr*(1 + p$immPR[, t+1]))
  }
  
  if(any(!is.finite(p$lambda)) || any(!is.finite(lambda_Imm)) || any(!is.finite(lambda_LTRE))){
    stop("Non-finite realized or projected population growth. Check posterior samples.")
  }
  if(Immigration == "perCapita" &&
     !isTRUE(all.equal(lambda_Imm, lambda_LTRE, check.attributes = FALSE))){
    stop("Absolute and per-capita immigration projections do not agree.")
  }
  
  ## Compare temporal variances across growth intervals for each posterior draw
  var.check <- data.frame(Realized = matrixStats::rowVars(p$lambda),
                           Projected = matrixStats::rowVars(lambda_Imm))
  if(Immigration == "perRecruit"){
    var.check$Projected_LTRE <- matrixStats::rowVars(lambda_LTRE)
  }
  ## Check correspondence between LTRE results and parameter samples
  V <- LTRE_results$contList$other$tempvar_lambda
  explained <- LTRE_results$contList$other$total.contSum
  if(!isTRUE(all.equal(V, var.check$Realized, check.attributes = FALSE)) ||
     length(explained) != nosamples || any(!is.finite(explained))){
    stop("Random LTRE results do not match posterior samples.")
  }
  var.check$Explained <- explained
  
  ## Check sum of contributions (exclude duplicate age-group summaries)
  cont <- LTRE_results$contList$cont
  cont <- cont[!grepl("_(sum|adult)$", names(cont))]
  if(!length(cont) || anyDuplicated(names(cont)) || any(lengths(cont) != nosamples) ||
     !isTRUE(all.equal(Reduce("+", cont), var.check$Explained, check.attributes = FALSE))){
    stop("Individual LTRE contributions do not sum to total.contSum.")
  }
  
  ## Calculate sample-wise variance ratios (undefined if reference variance is zero)
  ratio <- function(x, y){
    r <- rep(NA, length(y))
    r[y > 0] <- x[y > 0]/y[y > 0]
    return(r)
  }
  
  ratio.check <- data.frame(Projected_vs_Realized = ratio(var.check$Projected, var.check$Realized))
  if(Immigration == "perRecruit"){
    ratio.check$Projected_LTRE_vs_Projected <- ratio(var.check$Projected_LTRE, var.check$Projected)
    ratio.check$Explained_vs_Projected_LTRE <- ratio(var.check$Explained, var.check$Projected_LTRE)
  }else{
    ratio.check$Explained_vs_Projected <- ratio(var.check$Explained, var.check$Projected)
  }
  ratio.check$Explained_vs_Realized <- ratio(var.check$Explained, var.check$Realized)
  
  ## Calculate temporal correlation between realized and projected growth per draw
  cor.check <- data.frame(Projected_vs_Realized = sapply(1:nosamples, function(i){
    if(var.check$Realized[i] > 0 & var.check$Projected[i] > 0){
      cor(p$lambda[i, ], lambda_Imm[i, ])
    }else{NA_real_}
  }))
  if(Immigration == "perRecruit"){
    cor.check$Projected_LTRE_vs_Realized <- sapply(1:nosamples, function(i){
      if(var.check$Realized[i] > 0 & var.check$Projected_LTRE[i] > 0){
        cor(p$lambda[i, ], lambda_LTRE[i, ])
      }else{NA_real_}
    })
  }
  
  ## Summarize posterior distributions
  summarize <- function(x){
    results <- data.frame()
    for(v in names(x)){
      values <- x[[v]][is.finite(x[[v]])]
      quantiles <- if(length(values)){quantile(values, probs = probs)}else{rep(NA, 3)}
      results <- rbind(results, data.frame(Quantity = v, lCI = unname(quantiles[1]),
                                            median = unname(quantiles[2]), uCI = unname(quantiles[3]),
                                            n.valid = length(values)))
    }
    return(results)
  }
  
  var.summary <- summarize(var.check)
  ratio.summary <- summarize(ratio.check)
  cor.summary <- summarize(cor.check)
  
  ## Optional: plot agreement of temporal variances across posterior draws
  file.suffix <- ifelse(Immigration == "perRecruit", "", paste0("_", Immigration))
  if(plot){
    if(!dir.exists("Plots")){dir.create("Plots")}
    pdf(paste0("Plots/RandomLTRE_check", file.suffix, ".pdf"), width = 10, height = 5)
    par(mfrow = c(1, 2))
    V.proj <- if(Immigration == "perRecruit"){var.check$Projected_LTRE}else{var.check$Projected}
    # Use common limits for x and y in each comparison
    lim <- range(c(0, var.check$Realized, var.check$Explained))
    graphics::plot(var.check$Realized, var.check$Explained, xlim = lim, ylim = lim,
         xlab = "Temporal variance in realized growth", ylab = "Sum of LTRE contributions",
         asp = 1, pch = 1, cex = 0.4)
    abline(0, 1, col = "red")
    lim <- range(c(0, V.proj, var.check$Explained))
    graphics::plot(V.proj, var.check$Explained, xlim = lim, ylim = lim,
         xlab = "Temporal variance in projected growth", ylab = "Sum of LTRE contributions",
         asp = 1, pch = 1, cex = 0.4)
    abline(0, 1, col = "red")
    dev.off()
  }
  
  ## Save (optional) and return results
  if(save){
    write.csv(var.summary, paste0("RandomLTRE_check_variance", file.suffix, ".csv"), row.names = FALSE)
    write.csv(ratio.summary, paste0("RandomLTRE_check_ratios", file.suffix, ".csv"), row.names = FALSE)
    write.csv(cor.summary, paste0("RandomLTRE_check_correlations", file.suffix, ".csv"), row.names = FALSE)
  }
  
  results <- list(var.summary = var.summary,
                   ratio.summary = ratio.summary,
                   cor.summary = cor.summary,
                   Immigration = Immigration)
  if(returnSamples){
    results$samples <- list(variance = var.check, ratios = ratio.check, correlations = cor.check)
  }
  return(results)
}
