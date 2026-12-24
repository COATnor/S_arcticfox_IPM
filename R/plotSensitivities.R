#' Plots transient sensitivites and elasticities
#'
#' @param sensitivities a list of lists containing posterior samples for transient 
#' sensitivities and elasticities for all vital rate parameters as well as
#' population structure (n) and population sizes per age class (N). 
#' @param Amax integer. Number of age classes. 
#' @param PopStructure logical. Whether to plot population proportions (TRUE) or numbers (FALSE).
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param AgeSpecificMortality logical. Whether to plot all age classes instead of juveniles and adults.
#'
#' @return a character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotSensitivities <- function(sensitivities, Amax, PopStructure = TRUE, CI = 0.95, AgeSpecificMortality = FALSE){
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Specify immigration parameter and label
  Immigration <- sensitivities$Immigration
  imm.param <- switch(Immigration, perRecruit = "immPR", absolute = "Imm", perCapita = "immPC")
  imm.label <- switch(Immigration, perRecruit = "Immigration per recruit", absolute = "Immigration", perCapita = "Immigration per capita")
  size.panel <- Immigration == "absolute" & PopStructure
  file.suffix <- ifelse(Immigration == "perRecruit", "", paste0("_", Immigration))
  
  ## Specify population structure/size and age labels
  pop.param <- ifelse(PopStructure, "n", "N")
  pop.label <- ifelse(PopStructure, "Population structure", "Population size")
  age.labels <- c(0:(Amax-2), paste0(Amax-1, "+"))
  mort.idx <- if(AgeSpecificMortality){1:Amax}else{c(1, Amax+1)}
  mort.labels <- if(AgeSpecificMortality){age.labels}else{c("j", "a")}
  
  ## Calculate posterior credible intervals for plotting
  CI_summary <- function(x){
    q <- unname(quantile(x, probs = probs))
    data.frame(ymin = q[1], y = q[2], ymax = q[3])
  }
  
  ## Create plot folder if not present
  if(!dir.exists("Plots")){dir.create("Plots")}
  
  for(i in 1:2){
    
    ## Select relevant part of data
    params <- sensitivities[[i]]$samples
    
    ## Drop pre-fix for generalising
    names(params) <- stringr::str_split_fixed(names(params), pattern = "_", n = 2)[,2]
    
    ## Extract number of samples
    nosamples <- dim(params[[1]])[1]
    
    #--------------------------#
    # Assemble summarised data #
    #--------------------------#
    
    sum.data <- data.frame(
      type = rep(c("Annual survival", "Harvest mortality", "Natural mortality",
                   "Pregnancy rate", "Fetus number",
                   "Denning survival", "Denning mortality",
                   imm.label, pop.label), each = nosamples),
      estimate = c(rowSums(params$S), rowSums(params$mH), rowSums(params$mO),
                   rowSums(params$Psi), rowSums(params$rho),
                   params$S0, params$m0,
                   params[[imm.param]], rowSums(params[[pop.param]]))
      
    )
    
    if(size.panel){
      sum.data <- rbind(sum.data, data.frame(type = "Population size", estimate = params$N_tot))
    }
    
    ## Re-order factor levels
    typeList <- c("Annual survival", "Harvest mortality", "Natural mortality",
                                                      "Pregnancy rate", "Fetus number",
                                                      "Denning survival", "Denning mortality",
                                                      imm.label, pop.label)
    if(size.panel){typeList <- c(typeList, "Population size")}
    sum.data$type <- factor(sum.data$type, levels = typeList)
    
    
    #----------------------------#
    # Assemble age-specific data #
    #----------------------------#
    
    ## Bind all data into a data frame
    age.data <- data.frame(rlist::list.cbind(params[names(params) != "N_tot"]))
    
    ## Change column names
    colnames(age.data) <- c(
      paste0("S_", 1:Amax), paste0("mH_", 1:Amax), paste0("mO_", 1:Amax),
      paste0("Psi_", 1:Amax), paste0("rho_", 1:Amax),
      "S0", "m0", 
      imm.param, paste0("n_", 1:Amax), paste0("N_", 1:Amax)
    )
    
    ## Sum adult survival and mortality samples before plotting
    if(!AgeSpecificMortality){
      for(param in c("S", "mH", "mO")){
        age.data[, paste0(param, "_", Amax+1)] <- rowSums(params[[param]][, 2:Amax, drop = FALSE])
      }
    }
    
    ## Convert to longitudinal format
    age.data <- reshape2::melt(age.data)
    
    ## Remove unnecessary data
    age.data <- age.data %>%
      dplyr::filter(!(variable %in% c("Psi_1", "rho_1", paste0(ifelse(PopStructure, "N_", "n_"), 1:Amax)))) %>%
      dplyr::rename(Parameter = variable, 
                    Estimate = value)
    
    
    #---------------------------------#
    # Plot sensitivities/elasticities #
    #---------------------------------#
    
    ## Plot colors
    temp.colors <- paletteer::paletteer_c("grDevices::Temps", 6)
    plot.colors <- c("#047993FF", "#005F94FF", temp.colors[1:3], rep(temp.colors[4], 2), temp.colors[5:6])
    
    plot.colors.sum <- plot.colors
    if(size.panel){plot.colors.sum <- c(plot.colors.sum, "grey50")}
    
    ## Summed estimates for all parameters
    addline_format <- function(x,...){
      gsub('\\s','\n',x)
    }
    
    p.sum <- ggplot(sum.data, aes(x = type, y = estimate, group = type)) + 
      geom_violin(aes(fill = type, color = type), alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_fill_manual(values = plot.colors.sum) + 
      scale_color_manual(values = plot.colors.sum) + 
      scale_x_discrete(labels = addline_format(typeList)) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    
    
    ## Survival panel
    p.S <- ggplot(subset(age.data, Parameter %in% paste0("S_", mort.idx)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[1], color = plot.colors[1], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0("S_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(S[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.S
    
    ## Harvest mortality panel
    p.mH <- ggplot(subset(age.data, Parameter %in% paste0("mH_", mort.idx)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[2], color = plot.colors[2], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0("mH_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^H)))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    
    ## Natural mortality panel
    p.mO <- ggplot(subset(age.data, Parameter %in% paste0("mO_", mort.idx)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[3], color = plot.colors[3], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0("mO_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^O)))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    
    ## Pregnancy rate panel
    p.Psi <- ggplot(subset(age.data, Parameter %in% paste0("Psi_", 1:Amax)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[4], color = plot.colors[4], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0("Psi_", 2:Amax), labels = as.expression(lapply(age.labels[2:Amax], function(a) bquote(Psi[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    
    ## Fetus number panel
    p.rho <- ggplot(subset(age.data, Parameter %in% paste0("rho_", 1:Amax)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[5], color = plot.colors[5], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0("rho_", 2:Amax), labels = as.expression(lapply(age.labels[2:Amax], function(a) bquote(rho[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    
    
    ## Population structure panel
    p.n <- ggplot(subset(age.data, Parameter %in% paste0(pop.param, "_", 1:Amax)), aes(x = Parameter, y = Estimate, group = Parameter)) + 
      geom_violin(fill = plot.colors[length(plot.colors)], color = plot.colors[length(plot.colors)], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      ylab(ifelse(i == 1, "Sensitivity", "Elasticity")) + 
      xlab('') + 
      scale_x_discrete(limits = paste0(pop.param, "_", 1:Amax), labels = as.expression(lapply(age.labels, function(a) bquote(.(as.name(pop.param))[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.n
    
    ## Combine panels and save to pdf
    pdf(paste0("Plots/", ifelse(i == 1, "Sensitivities", "Elasticities"), file.suffix, "_sum.pdf"), width = 10, height = 6)
    print(
      p.sum
    )
    dev.off()
    
    ## Absolute elasticities summed across age classes
    if(i == 2){
      pdf(paste0("Plots/Elasticities", file.suffix, "_abs_sum.pdf"), width = 10, height = 6)
      print(
        p.sum %+% dplyr::mutate(sum.data, estimate = abs(estimate)) + ylab("Absolute elasticity")
      )
      dev.off()
    }
    
    pdf(paste0("Plots/", ifelse(i == 1, "Sensitivities", "Elasticities"), file.suffix, "_age.pdf"), width = 7, height = 8)
    print(
      (p.mH + labs(tag = 'a)') | p.mO + labs(tag = 'b)')) / (p.S + labs(tag = 'c)')| p.Psi + labs(tag = 'd)')) / (p.rho  + labs(tag = 'e)')| p.n + labs(tag = 'f)'))
    )
    dev.off()
    
  }  
  
  ## Return list of plots
  plotList <- c(paste0("Plots/", c("Sensitivities", "Elasticities"), file.suffix, "_sum.pdf"),
                paste0("Plots/", c("Sensitivities", "Elasticities"), file.suffix, "_age.pdf"),
                paste0("Plots/Elasticities", file.suffix, "_abs_sum.pdf"))
  
  return(plotList)
  
}
