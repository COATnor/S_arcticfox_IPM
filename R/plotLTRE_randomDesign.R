#' Plots results from a random design transient LTRE
#'
#' @param LTRE_results a list of lists containing results of a random design
#' transient LTRE.
#' @param Amax integer. Number of age classes. 
#' @param HazardRates logical. If TRUE (default), plots results of an LTRE with 
#' mortality hazard rates, else (FALSE) of an LTRE with survival probabilities. 
#' @param PopStructure logical. If TRUE (default), plots results of an LTRE with 
#' population proportions (n), else (FALSE) of an LTRE with age-specific population numbers (N).
#' @param y.lim numeric vector. Optional limits for the summed violin plot.
#' @param AgeSpecificMortality logical. Whether to plot all age classes instead of juveniles and adults.
#'
#' @return a character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotLTRE_randomDesign <- function(LTRE_results, Amax, HazardRates = TRUE, PopStructure = TRUE, AgeSpecificMortality = FALSE, y.lim = NULL){
  
  ## Specify immigration parameter and label
  Immigration <- LTRE_results$Immigration
  imm.param <- switch(Immigration, perRecruit = "immPR", absolute = "Imm", perCapita = "immPC")
  imm.label <- switch(Immigration, perRecruit = "Immigration per recruit", absolute = "Immigration", perCapita = "Immigration per capita")
  size.panel <- Immigration == "absolute" & PopStructure
  file.suffix <- ifelse(Immigration == "perRecruit", "", paste0("_", Immigration))
  
  ## Specify age labels
  age.labels <- c(0:(Amax-2), paste0(Amax-1, "+"))
  mort.idx <- if(AgeSpecificMortality){1:Amax}else{c(1, "adult")}
  mort.labels <- if(AgeSpecificMortality){age.labels}else{c("j", "a")}
  
  ## Create plot folder if not present
  if(!dir.exists("Plots")){dir.create("Plots")}
  
  #-------------#
  # Format data #
  #-------------#
  
  ## Select relevant part of data
  contData <- LTRE_results$contData
  
  ## Extract number of samples
  nosamples <- length(LTRE_results$contList$cont[[1]])
  
  ## Split off and format summed data
  contData_sum <- contData %>%
    dplyr::filter(Variable %in% c("S_sum", "mH_sum", "mO_sum",
                                  "Psi_sum", "rho_sum",
                                  "S0", "m0", imm.param, "N_tot", 
                                  "n_sum", "N_sum")) %>%
    dplyr::mutate(type = dplyr::case_when(Variable == "S_sum" ~ "Annual survival",
                                          Variable == "mH_sum" ~ "Harvest mortality",
                                          Variable == "mO_sum" ~ "Natural mortality",
                                          Variable == "Psi_sum" ~ "Pregnancy rate",
                                          Variable == "rho_sum" ~ "Fetus number",
                                          Variable == "S0" ~ "Denning survival",
                                          Variable == "m0" ~ "Denning mortality",
                                          Variable == imm.param ~ imm.label,
                                          Variable == "N_tot" ~ "Population size",
                                          Variable == "n_sum" ~ "Population structure",
                                          Variable == "N_sum" ~ "Population size"))
  
  ## Make ordered list of present parameter types
  if(HazardRates){
    typeList <- c("Harvest mortality", "Natural mortality",
                  "Pregnancy rate", "Fetus number",
                  "Denning mortality", imm.label)
  }else{
    typeList <- c("Annual survival", 
                  "Pregnancy rate", "Fetus number",
                  "Denning survival", imm.label)
  }
  
  if(PopStructure){
    typeList <- c(typeList, "Population structure")
    if(size.panel){typeList <- c(typeList, "Population size")}
  }else{
    typeList <- c(typeList, "Population size")
  }
  
  ## Re-order factor levels
  contData_sum$type <- factor(contData_sum$type, levels = typeList)
  
  
  #-----------------------------------#
  # Plot contributions - Violin plots #
  #-----------------------------------#
  
  ## Plot colors
  temp.colors <- paletteer::paletteer_c("grDevices::Temps", 6)
  
  if(HazardRates){
    plot.colors <- c("#005F94FF", temp.colors)
  }else{
    plot.colors <- c("#047993FF", temp.colors[2:6])
  }
  
  plot.colors.sum <- plot.colors
  if(size.panel){plot.colors.sum <- c(plot.colors.sum, "grey50")}
  
  col.offset <- ifelse(HazardRates, 1, 0)
  
  ## Summed estimates for all parameters
  addline_format <- function(x,...){
    gsub('\\s','\n',x)
  }
  
  p.sum <- ggplot(contData_sum, aes(x = type, y = Contribution, group = type)) + 
    geom_violin(aes(fill = type, color = type), alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
    geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
    ylab("Contribution") + 
    xlab('') + 
    scale_fill_manual(values = plot.colors.sum) + 
    scale_color_manual(values = plot.colors.sum) + 
    scale_x_discrete(labels = addline_format(typeList)) + 
    coord_cartesian(ylim = y.lim) + 
    theme_bw() + 
    theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
  
  p.sum
  
  if(!HazardRates){
    ## Survival panel
    p.S <- ggplot(subset(contData, Variable %in% paste0("S_", mort.idx)), aes(x = Variable, y = Contribution, group = Variable)) + 
      geom_violin(fill = plot.colors[1], color = plot.colors[1], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab("Contribution") + 
      xlab('') + 
      scale_x_discrete(breaks = paste0("S_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(S[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.S
  }else{
    ## Harvest mortality panel
    p.mH <- ggplot(subset(contData, Variable %in% paste0("mH_", mort.idx)), aes(x = Variable, y = Contribution, group = Variable)) + 
      geom_violin(fill = plot.colors[1], color = plot.colors[1], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab("Contribution") + 
      xlab('') + 
      scale_x_discrete(breaks = paste0("mH_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^H)))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.mH
    
    ## Natural mortality panel
    p.mO <- ggplot(subset(contData, Variable %in% paste0("mO_", mort.idx)), aes(x = Variable, y = Contribution, group = Variable)) + 
      geom_violin(fill = plot.colors[2], color = plot.colors[2], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab("Contribution") + 
      xlab('') + 
      scale_x_discrete(breaks = paste0("mO_", mort.idx), labels = as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^O)))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.mO
  }
  
  
  ## Pregnancy rate panel
  p.Psi <- ggplot(subset(contData, Variable %in% paste0("Psi_", 2:Amax)), aes(x = Variable, y = Contribution, group = Variable)) + 
    geom_violin(fill = plot.colors[2+col.offset], color = plot.colors[2+col.offset], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
    geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
    ylab("Contribution") + 
    xlab('') + 
    scale_x_discrete(breaks = paste0("Psi_", 2:Amax), labels = as.expression(lapply(age.labels[2:Amax], function(a) bquote(Psi[.(a)])))) + 
    theme_bw() + 
    theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
  p.Psi
  
  ## Fetus number panel
  p.rho <- ggplot(subset(contData, Variable %in% paste0("rho_", 2:Amax)), aes(x = Variable, y = Contribution, group = Variable)) + 
    geom_violin(fill = plot.colors[3+col.offset], color = plot.colors[3+col.offset], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
    geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
    ylab("Contribution") + 
    xlab('') + 
    scale_x_discrete(breaks = paste0("rho_", 2:Amax), labels = as.expression(lapply(age.labels[2:Amax], function(a) bquote(rho[.(a)])))) + 
    theme_bw() + 
    theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
  p.rho
  
  ## Population structure panel
  if(PopStructure){
    p.n <- ggplot(subset(contData, Variable %in% paste0("n_", 1:Amax)), aes(x = Variable, y = Contribution, group = Variable)) + 
      geom_violin(fill = plot.colors[length(plot.colors)], color = plot.colors[length(plot.colors)], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab("Contribution") + 
      xlab('') + 
      scale_x_discrete(breaks = paste0("n_", 1:Amax), labels = as.expression(lapply(age.labels, function(a) bquote(n[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.n
  }else{
    p.n <- ggplot(subset(contData, Variable %in% paste0("N_", 1:Amax)), aes(x = Variable, y = Contribution, group = Variable)) + 
      geom_violin(fill = plot.colors[length(plot.colors)], color = plot.colors[length(plot.colors)], alpha = 0.5, scale = 'width', draw_quantiles = 0.5) + 
      geom_hline(yintercept = 0, color = "grey70", linetype = "dashed") + 
      ylab("Contribution") + 
      xlab('') + 
      scale_x_discrete(breaks = paste0("N_", 1:Amax), labels = as.expression(lapply(age.labels, function(a) bquote(N[.(a)])))) + 
      theme_bw() + 
      theme(legend.position = 'none', panel.grid = element_blank(), axis.text.x = element_text(size = 12), axis.title = element_text(size = 12))
    p.n
  }

  
  ## Combine panels and save to pdf
  pdf(paste0("Plots/RandomLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_sum.pdf"), width = 10, height = 6)
  print(
    p.sum
  )
  dev.off()
  
  if(HazardRates){
    
    pdf(paste0("Plots/RandomLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_age.pdf"), width = 7, height = 8)
    print(
      (p.mH + labs(tag = 'a)') | p.mO + labs(tag = 'b)')) / (p.Psi + labs(tag = 'c)')| p.rho + labs(tag = 'd)')) / (p.n  + labs(tag = 'e)') | plot_spacer())
    )
    dev.off()
  
  }else{
    pdf(paste0("Plots/RandomLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_age.pdf"), width = 7, height = 6)
    print(
      (p.S + labs(tag = 'a)')| p.Psi + labs(tag = 'b)')) / (p.rho  + labs(tag = 'c)')| p.n + labs(tag = 'd)'))
    )
    dev.off()
  }
  
  ## Return list of plots
  plotList <- c(paste0("Plots/RandomLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_sum.pdf"),
                paste0("Plots/RandomLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_age.pdf"))
  
  return(plotList)

}