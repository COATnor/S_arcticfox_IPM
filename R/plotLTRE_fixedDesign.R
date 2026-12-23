#' Plots results from a fixed design transient LTRE
#'
#' @param LTRE_results a list of lists containing results of a fixeddesign
#' transient LTRE.
#' @param Amax integer. Number of age classes. 
#' @param Tmax integer. Number of years in the analysis.
#' @param minYear integer. First year in the analysis.
#' @param HazardRates logical. If TRUE (default), plots results of an LTRE with 
#' mortality hazard rates, else (FALSE) of an LTRE with survival probabilities. 
#' @param PopStructure logical. If TRUE (default), plots results of an LTRE with 
#' population proportions (n), else (FALSE) of an LTRE with age-specific population numbers (N).
#' @param AgeSpecificMortality logical. Whether to plot all age classes instead of juveniles and adults.
#'
#' @return a character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotLTRE_fixedDesign <- function(LTRE_results, Amax, Tmax, minYear, HazardRates = TRUE, PopStructure = TRUE, AgeSpecificMortality = FALSE){
  
  ## Specify immigration parameter and label
  Immigration <- LTRE_results$Immigration
  if(is.null(Immigration)){
    stop("LTRE results lack immigration parameterization information. Rerun the fixed design LTRE.")
  }
  if(!identical(HazardRates, LTRE_results$HazardRates) || !identical(PopStructure, LTRE_results$PopStructure)){
    stop("Plot options do not match those of the fixed design LTRE.")
  }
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
  contData <- LTRE_results$contData_summary
  
  
  ## Add years
  contData <- contData %>%
    dplyr::mutate(y1 = t1 + minYear - 1,
                  y2 = t2 + minYear - 1)
  
  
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
  
  contData$Variable <- factor(contData$Variable, levels = c(paste0("S_", 1:Amax), paste0("mH_", 1:Amax), paste0("mO_", 1:Amax),
                                                            "S_adult", "mH_adult", "mO_adult",
                                                            paste0("Psi_", 1:Amax), paste0("rho_", 1:Amax), 
                                                            "S0", "m0", imm.param, "N_tot", paste0("n_", 1:Amax), paste0("N_", 1:Amax),
                                                            "S_sum", "mH_sum", "mO_sum", "Psi_sum", "rho_sum", "n_sum", "N_sum"))
  
  contData_sum$Variable <- factor(contData_sum$Variable, levels = c("S_sum", "mH_sum", "mO_sum", 
                                                                    "Psi_sum", "rho_sum", "S0", "m0",
                                                                    imm.param, "N_tot", "n_sum", "N_sum"))
  
  #---------------------------------------------#
  # Plot contributions - Stacked bar/line plots #
  #---------------------------------------------#
  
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
  
  
  ## Barplots for summed contributions
  p.bar <- ggplot(contData_sum, aes(x = y1, y = median, group = type)) + 
    geom_bar(aes(fill = type, color = type), stat = 'identity', position = 'stack') + 
    ylab("Contribution") + 
    xlab("Year") +
    scale_fill_manual(values = plot.colors.sum) + 
    scale_color_manual(values = plot.colors.sum)  + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    geom_hline(yintercept = 0, linetype = 'dotted') + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5)) 
  
  pdf(paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_Bars.pdf"), height = 5, width = 8.3)
  print(p.bar)
  dev.off()
  
  
  ## Scaled barplot for absolute summed contributions
  p.bar.sc <- ggplot(contData_sum, aes(x = y1, y = abs(median), group = type)) + 
    geom_bar(aes(fill = type, color = type), stat = 'identity', position = 'fill') + 
    ylab("Absolute contribution") + 
    xlab("Year") +
    scale_fill_manual(values = plot.colors.sum) + 
    scale_color_manual(values = plot.colors.sum)  + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5)) 
  
  pdf(paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_ScaledBars.pdf"), height = 5, width = 8.3)
  print(p.bar.sc)
  dev.off()
  
  
  ## Stacked lineplot for absolute summed contributions
  p.stacklines.sc <- ggplot(contData_sum, aes(x = y1, y = abs(median), group = type)) + 
    geom_area(aes(fill = type, color = type), stat = 'identity', position = 'fill') + 
    ylab("Absolute contribution") + 
    xlab("Year") +
    scale_fill_manual(values = plot.colors.sum) + 
    scale_color_manual(values = plot.colors.sum)  + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5)) 
  
  pdf(paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_StackedLines.pdf"), height = 5, width = 8.3)
  print(p.stacklines.sc)
  dev.off()
  
  
  ## Stacked lineplots for age-specific parameters
  
  if(!HazardRates){

    # Survival probability
    S.params <- paste0("S_", mort.idx)
    S.labels <- as.expression(lapply(mort.labels, function(a) bquote(S[.(a)])))
    S.colors <- alpha(plot.colors[1], seq(1, 0.2, length.out = Amax))[1:length(mort.idx)]
    
    p.stacklines.S <- ggplot(subset(contData, Variable %in% S.params), aes(x = y1, y = abs(median), group = Variable)) + 
      geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
      ylab('Absolute contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = S.colors, labels = S.labels) + 
      scale_color_manual(values = S.colors, labels = S.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  }else{
    
    # Harvest mortality
    mH.params <- paste0("mH_", mort.idx)
    mH.labels <- as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^H)))
    mH.colors <- alpha(plot.colors[1], seq(1, 0.2, length.out = Amax))[1:length(mort.idx)]
    
    p.stacklines.mH <- ggplot(subset(contData, Variable %in% mH.params), aes(x = y1, y = abs(median), group = Variable)) + 
      geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
      ylab('Absolute contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = mH.colors, labels = mH.labels) + 
      scale_color_manual(values = mH.colors, labels = mH.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

    # Natural mortality
    mO.params <- paste0("mO_", mort.idx)
    mO.labels <- as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^O)))
    mO.colors <- alpha(plot.colors[2], seq(1, 0.2, length.out = Amax))[1:length(mort.idx)]
    
    p.stacklines.mO <- ggplot(subset(contData, Variable %in% mO.params), aes(x = y1, y = abs(median), group = Variable)) + 
      geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
      ylab('Absolute contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = mO.colors, labels = mO.labels) + 
      scale_color_manual(values = mO.colors, labels = mO.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))
  }

  # Pregnancy rate
  Psi.params <- paste0("Psi_", 2:Amax)
  Psi.labels <- as.expression(lapply(age.labels[2:Amax], function(a) bquote(Psi[.(a)])))
  Psi.colors <- alpha(plot.colors[2+col.offset], seq(1, 0.2, length.out = Amax))[2:Amax]
  
  p.stacklines.Psi <- ggplot(subset(contData, Variable %in% Psi.params), aes(x = y1, y = abs(median), group = Variable)) + 
    geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
    ylab('Absolute contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = Psi.colors, labels = Psi.labels) + 
    scale_color_manual(values = Psi.colors, labels = Psi.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  # Fetus number
  rho.params <- paste0("rho_", 2:Amax)
  rho.labels <- as.expression(lapply(age.labels[2:Amax], function(a) bquote(rho[.(a)])))
  rho.colors <- alpha(plot.colors[3+col.offset], seq(1, 0.2, length.out = Amax))[2:Amax]
  
  p.stacklines.rho <- ggplot(subset(contData, Variable %in% rho.params), aes(x = y1, y = abs(median), group = Variable)) + 
    geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
    ylab('Absolute contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = rho.colors, labels = rho.labels) + 
    scale_color_manual(values = rho.colors, labels = rho.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  # Population structure
  if(PopStructure){
    n.params <- paste0("n_", 1:Amax)
    n.labels <- as.expression(lapply(age.labels, function(a) bquote(n[.(a)])))
  }else{
    n.params <- paste0("N_", 1:Amax)
    n.labels <- as.expression(lapply(age.labels, function(a) bquote(N[.(a)])))
  }
  n.colors <- c(plot.colors[length(plot.colors)], alpha(plot.colors[length(plot.colors)], 0.8), alpha(plot.colors[length(plot.colors)], 0.6), alpha(plot.colors[length(plot.colors)], 0.4), alpha(plot.colors[length(plot.colors)], 0.2))
  
  p.stacklines.n <- ggplot(subset(contData, Variable %in% n.params), aes(x = y1, y = abs(median), group = Variable)) + 
    geom_area(aes(fill = Variable), color = NA, stat = 'identity', position = 'fill') + 
    ylab('Absolute contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = n.colors, labels = n.labels) + 
    scale_color_manual(values = n.colors, labels = n.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  # Plot separate panels together
  if(HazardRates){
    pdf(paste0("Plots/FixedLTRE_MHR", file.suffix, "_StackedLines_Groups.pdf"), width = 7, height = 10)
    print(p.stacklines.mH / p.stacklines.mO / p.stacklines.Psi / p.stacklines.rho / p.stacklines.n)
    dev.off()
  }else{
    pdf(paste0("Plots/FixedLTRE_SP", file.suffix, "_StackedLines_Groups.pdf"), width = 7, height = 10)
    print(p.stacklines.S / p.stacklines.Psi / p.stacklines.rho / p.stacklines.n / plot_spacer())
    dev.off()
  }

  
  #------------------------------------------#
  # Plot contributions - Line & ribbon plots #
  #------------------------------------------#
  
  
  ## Line & ribbon plot for absolute summed contributions
  p.ribbon <- ggplot(contData_sum, aes(x = y1, y = median, group = type)) + 
    geom_line(aes(color = type)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = type), alpha = 0.3) +
    ylab("Contribution") + 
    xlab("Year") +
    scale_fill_manual(values = plot.colors.sum) + 
    scale_color_manual(values = plot.colors.sum)  + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1))+1) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5)) 
  
  pdf(paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_Ribbon.pdf"), height = 5, width = 8.3)
  print(p.ribbon)
  dev.off()
  
  
  ## Line & ribbon plots for age-specific parameters
  
  col.offset <- ifelse(HazardRates, 1, 0)
  
  if(!HazardRates){
    
    # Survival probability
    S.params <- paste0("S_", mort.idx)
    S.labels <- as.expression(lapply(mort.labels, function(a) bquote(S[.(a)])))
    S.colors <- plot.colors[1:length(mort.idx)]
    
    p.ribbon.S <- ggplot(subset(contData, Variable %in% S.params), aes(x = y1, y = median, group = Variable)) + 
      geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
      ylab('Contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = S.colors, labels = S.labels) + 
      scale_color_manual(values = S.colors, labels = S.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  }else{
    
    # Harvest mortality
    mH.params <- paste0("mH_", mort.idx)
    mH.labels <- as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^H)))
    mH.colors <- plot.colors[1:length(mort.idx)]
    
    p.ribbon.mH <- ggplot(subset(contData, Variable %in% mH.params), aes(x = y1, y = median, group = Variable)) + 
      geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
      ylab('Contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = mH.colors, labels = mH.labels) + 
      scale_color_manual(values = mH.colors, labels = mH.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

    # Natural mortality
    mO.params <- paste0("mO_", mort.idx)
    mO.labels <- as.expression(lapply(mort.labels, function(a) bquote(m[.(a)]^O)))
    mO.colors <- plot.colors[1:length(mort.idx)]
    
    p.ribbon.mO <- ggplot(subset(contData, Variable %in% mO.params), aes(x = y1, y = median, group = Variable)) + 
      geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
      ylab('Contribution') + 
      xlab("Year") + 
      scale_fill_manual(values = mO.colors, labels = mO.labels) + 
      scale_color_manual(values = mO.colors, labels = mO.labels) + 
      scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
      theme_bw() + 
      theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  }
  
  # Pregnancy rate
  Psi.params <- paste0("Psi_", 2:Amax)
  Psi.labels <- as.expression(lapply(age.labels[2:Amax], function(a) bquote(Psi[.(a)])))
  Psi.colors <- plot.colors[2:Amax]
  
  p.ribbon.Psi <- ggplot(subset(contData, Variable %in% Psi.params), aes(x = y1, y = median, group = Variable)) + 
    geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
    ylab('Contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = Psi.colors, labels = Psi.labels) + 
    scale_color_manual(values = Psi.colors, labels = Psi.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  # Fetus number
  rho.params <- paste0("rho_", 2:Amax)
  rho.labels <- as.expression(lapply(age.labels[2:Amax], function(a) bquote(rho[.(a)])))
  rho.colors <- plot.colors[2:Amax]
  
  p.ribbon.rho <- ggplot(subset(contData, Variable %in% rho.params), aes(x = y1, y = median, group = Variable)) + 
    geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
    ylab('Contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = rho.colors, labels = rho.labels) + 
    scale_color_manual(values = rho.colors, labels = rho.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  # Population structure
  if(PopStructure){
    n.params <- paste0("n_", 1:Amax)
    n.labels <- as.expression(lapply(age.labels, function(a) bquote(n[.(a)])))
  }else{
    n.params <- paste0("N_", 1:Amax)
    n.labels <- as.expression(lapply(age.labels, function(a) bquote(N[.(a)])))
  }
  n.colors <- plot.colors[1:Amax]
  
  p.ribbon.n <- ggplot(subset(contData, Variable %in% n.params), aes(x = y1, y = median, group = Variable)) + 
    geom_line(aes(color = Variable)) + geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Variable), alpha = 0.3) +
    ylab('Contribution') + 
    xlab("Year") + 
    scale_fill_manual(values = n.colors, labels = n.labels) + 
    scale_color_manual(values = n.colors, labels = n.labels) + 
    scale_x_continuous(breaks = c(minYear:max(contData_sum$y1)), labels = c(minYear:max(contData_sum$y1)+1)) + 
    theme_bw() + 
    theme(legend.title = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))

  
  # Plot separate panels together
  if(HazardRates){
    pdf(paste0("Plots/FixedLTRE_MHR", file.suffix, "_Ribbon_Groups.pdf"), width = 7, height = 10)
    print(p.ribbon.mH / p.ribbon.mO / p.ribbon.Psi / p.ribbon.rho / p.ribbon.n)
    dev.off()
  }else{
    pdf(paste0("Plots/FixedLTRE_SP", file.suffix, "_Ribbon_Groups.pdf"), width = 7, height = 10)
    print(p.ribbon.S / p.ribbon.Psi / p.ribbon.rho / p.ribbon.n / plot_spacer())
    dev.off()
  }
  
  ## Return list of plots
  plotList <- c(paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_Bars.pdf"),
                paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_ScaledBars.pdf"),
                paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_StackedLines.pdf"),
                paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_StackedLines_Groups.pdf"),
                paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_Ribbon.pdf"),
                paste0("Plots/FixedLTRE_", ifelse(HazardRates, "MHR", "SP"), file.suffix, "_Ribbon_Groups.pdf"))
  
  return(plotList)
  
}