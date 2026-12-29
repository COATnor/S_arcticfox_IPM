#' Plot vital rate and population-level estimated from IPM
#'
#' @param post.data a list containing raw and summarized posterior samples from
#' the fitted IPM. Output of processPosteriorSamples().
#' @param nim.data a list containing the input data for the model. 
#' @param nim.constants a list containing the input constants for the model. 
#' @param Amax integer. Number of age classes. 
#' @param Tmax integer. Number of years in the analysis.
#' @param minYear integer. First year in the analysis. 
#' @param logN logical. If TRUE, plots population-level quantities (total and
#' breeding population sizes, numbers of local recruits and immigrants) on the
#' log- instead of natural scale. This makes sense with simulated scenarios. 
#'
#' @return character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotIPM_basicOutputs <- function(post.data, nim.data, nim.constants,
                                 Amax, Tmax, minYear, logN = FALSE){
  

  ## Unpack posterior sample data objects
  results <- post.data$sampleData
  results.sum <- post.data$sampleSummaryData
  results.pp <- post.data$sampleSummaryData_pp
    
  ## Optional: convert population-level quantities to log scale
  if(logN){
    suppressWarnings(
      results.sum <- results.sum %>%
        dplyr::mutate(median = dplyr::case_when(!(ParamName %in% c("N.tot", "B.tot", "R.tot", "Imm")) ~ median,
                                                median > 0 ~ log(median),
                                                TRUE ~ 0),
                      lCI = dplyr::case_when(!(ParamName %in% c("N.tot", "B.tot", "R.tot", "Imm")) ~ lCI,
                                             lCI > 0 ~ log(lCI),
                                             TRUE ~ 0),
                      uCI = dplyr::case_when(!(ParamName %in% c("N.tot", "B.tot", "R.tot", "Imm")) ~ uCI,
                                             uCI > 0 ~ log(uCI),
                                             TRUE ~ 0))
    )
  }
  
  ## Define plot colors
  plot.colors.param <- c("#047993FF", "#005F94FF", paletteer::paletteer_c("grDevices::Temps", 6))
  plot.colors.age <- paletteer::paletteer_dynamic("cartography::harmo.pal", Amax)
  plot.colors.lifestage <- viridis::viridis(7)[c(1,5)]
  
  #-------------------------------------------#
  # Visualizations of posterior distributions #
  #-------------------------------------------#
  
  ## Age-specific survival and mortality
  
  # Survival panel
  S.labs <- c("Annual survival")
  names(S.labs) <- c("Mu.S")
  
  p.S_age <- results %>% 
    dplyr::filter(ParamName == "Mu.S") %>%
    dplyr::filter(Age %in% c(0, 1)) %>%
    dplyr::mutate(Age = ifelse(Age == 0, "Juvenile", "Adult (1+)")) %>%
    ggplot(aes(x = Value, group = Age)) + 
    #geom_density(aes(y = after_stat(scaled), color = Age, fill = Age), alpha = 0.5) + 
    geom_density(aes(color = Age, fill = Age), alpha = 0.3) + 
    scale_color_manual(values = plot.colors.lifestage) + 
    scale_fill_manual(values = plot.colors.lifestage) + 
    ylab("Density") +
    facet_wrap(~ ParamName, ncol = 1, scales = "free_y", labeller = labeller(ParamName = S.labs)) + 
    theme_bw() + theme(panel.grid = element_blank(), axis.title.x = element_blank(), legend.position = "none")
  
  # Mortality panel
  m.labs <- c("Harvest mortality", "Natural mortality")
  names(m.labs) <- c("Mu.mH", "Mu.mO")
  
  p.m_age <- results %>% 
    dplyr::filter(ParamName %in% c("Mu.mH", "Mu.mO") & Value < 2) %>%
    dplyr::filter(Age %in% c(0, 1)) %>%
    dplyr::mutate(Age = ifelse(Age == 0, "Juvenile", "Adult (1+)")) %>%
    dplyr::mutate(ParamName = factor(ParamName, levels = c("Mu.mO", "Mu.mH"))) %>%
    ggplot(aes(x = Value, group = Age)) + 
    #geom_density(aes(y = after_stat(scaled), color = Age, fill = Age), alpha = 0.5) + 
    geom_density(aes(color = Age, fill = Age), alpha = 0.3) + 
    scale_color_manual(values = plot.colors.lifestage) + 
    scale_fill_manual(values = plot.colors.lifestage) + 
    facet_wrap(~ ParamName, ncol = 1, scales = "free_y", labeller = labeller(ParamName = m.labs)) + 
    theme_bw() + theme(panel.grid = element_blank(), axis.title = element_blank())
  
  # Combined panel
  pdf("Plots/ParamAvg_Survival&Mortality.pdf", width = 8, height = 5)
  print(p.S_age | p.m_age) + plot_layout(ncol = 2, widths = c(1, 2)) 
  dev.off()
  
  ## Other vital rates
  o.labs <- c("Pregnancy rate", "Fetus number", "Denning survival", "Immigration rate")
  names(o.labs) <- c("Mu.Psi", "Mu.rho", "Mu.S0", "Mu.immPC")
  
  imm.ltypes <- c("Per capita" = "dashed", "Per local" = "solid", "Other" = "solid")
  
  p.o_age <- results %>% 
    dplyr::filter(ParamName %in% c("Mu.Psi", "Mu.rho", "Mu.S0", "Mu.immPC", "Mu.immPL")) %>%
    dplyr::filter(Age != 0 | is.na(Age)) %>%
    dplyr::mutate(ImmRate = dplyr::case_when(ParamName == "Mu.immPC" ~ "Per capita",
                                            ParamName == "Mu.immPL" ~ "Per local",
                                            TRUE ~ "Other"),
                  ParamName = ifelse(ParamName == "Mu.immPL", "Mu.immPC", ParamName),
                  ParamName = factor(ParamName, levels = c("Mu.Psi", "Mu.rho", "Mu.S0", "Mu.immPC"))) %>%
    ggplot(aes(x = Value, group = Age)) + 
    geom_density(data = function(d){dplyr::filter(d, ImmRate == "Other")},
                 aes(color = Age, fill = Age), alpha = 0.5) + 
    geom_density(data = function(d){dplyr::filter(d, ImmRate != "Other")},
                 aes(color = Age, fill = Age, group = ImmRate, linetype = ImmRate), alpha = 0.5,
                 key_glyph = "path", show.legend = c(colour = FALSE, fill = FALSE, linetype = TRUE)) +
    scale_color_manual(values = plot.colors.age[2:5]) + 
    scale_fill_manual(values = plot.colors.age[2:5]) + 
    scale_linetype_manual(values = imm.ltypes, breaks = c("Per capita", "Per local"), name = NULL) +
    guides(color = guide_legend(order = 1), fill = guide_legend(order = 1),
           linetype = guide_legend(order = 2, override.aes = list(alpha = 1))) +
    facet_wrap(~ ParamName, ncol = 2, scales = "free", labeller = labeller(ParamName = o.labs)) + 
    theme_bw() + theme(panel.grid = element_blank(), axis.title = element_blank(),
                       legend.box = "vertical")
  
  pdf("Plots/ParamAvg_Reproduction&Immigration.pdf", width = 6, height = 4)
  print(p.o_age) 
  dev.off()
  
  
  #---------------------------------------#
  # Visualizations of posterior summaries #
  #---------------------------------------#
  
  ## Total population size (+ harvest count)
  
  # Population size panel
  p.N_time <- results.sum %>%
    dplyr::filter(ParamName == "N.tot" & Year <= minYear+Tmax & Year >= minYear) %>%
    ggplot(aes(x = Year)) + 
    geom_line(aes(y = median), color = "#5C566B") + 
    geom_ribbon(aes(ymin = lCI, ymax = uCI), fill = "#5C566B", alpha = 0.5) + 
    geom_label(label="Period                               ", x=2006.1,y=800,label.padding = unit(0.55, "lines"), # Rectangle size around label
               label.size = NA, color = "black",fill="white", size = 4)+
    geom_label(label="June (post-breeding census)", x=2006.1,y=740,label.padding = unit(0.55, "lines"), # Rectangle size around label
               label.size = NA, color = "black",fill="white", size = 3.5)+
    scale_x_continuous(limits = c(minYear, minYear+Tmax), breaks = c(minYear:(minYear+Tmax)), labels = c(minYear:(minYear+Tmax))) + 
    ylab("Population size (females)") + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                       axis.text.x = element_text(angle = 45, vjust = 0.5))
  
  # Harvest count panel
  p.H_time <- data.frame(Hcount = colSums(nim.data$C)/(nim.constants$pAgeSex*nim.constants$pLoc), 
                         Year = as.integer(sub("[-_].*", "", colnames(nim.data$C)))) %>%
    dplyr::mutate(Year_offset = Year + 0.5) %>% 
    ggplot(aes(x = Year_offset, y = Hcount)) +
    geom_bar(stat = "identity", position = "dodge", fill = viridis::viridis(3)[2]) + 
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax)), labels = c(minYear:(minYear+Tmax))) + 
    ylab("# Harvested (females)") + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), 
                       axis.text.x = element_blank(), axis.title.x = element_blank())

  # Combined panel
  pdf("Plots/ParamTime_PopSize.pdf", width = 9, height = 6)
  print(p.H_time / p.N_time + plot_layout(heights = c(0.4, 1))) 
  dev.off()

  
  ## Population structure (entire vs. breeding only)
  
  # Total population panel
  p.n_time <- results.pp %>%
    dplyr::filter(ParamName == "N" & Year < minYear+Tmax) %>%
    ggplot(aes(x = Year, y = median, group = Age)) + 
    geom_area(aes(fill = Age)) + 
    ggtitle("a) Population composition") +
    scale_fill_manual(values = plot.colors.age) + 
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax-1)), labels = c(minYear:(minYear+Tmax-1))) + 
    ylab("Proportion/age class (females)") + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), 
                       axis.text.x = element_text(angle = 45, vjust = 0.5),
                       axis.title.x = element_blank())
  
  # Breeding population panel
  p.b_time <- results.pp %>%
    dplyr::filter(ParamName == "B" & Year < minYear+Tmax & Age != "0") %>%
    ggplot(aes(x = Year, y = median, group = Age)) + 
    geom_area(aes(fill = Age)) + 
    ggtitle("b) Breeding population composition") + 
    scale_fill_manual(values = plot.colors.age[2:5]) + 
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax-1)), labels = c(minYear:(minYear+Tmax-1))) + 
    ylab("Proportion/age class (females)") + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), axis.text.x = element_text(angle = 45, vjust = 0.5))
  
  # Combined panel
  pdf("Plots/ParamTime_PopStructure.pdf", width = 7, height = 6)
  print(p.n_time / p.b_time) 
  dev.off()
  
  ## Local recruits vs. immigrants
  p.RvsImm_time <- results.sum %>%
    dplyr::filter(ParamName %in% c("R.tot", "Imm") & Year < minYear+Tmax & Year > minYear) %>%
    ggplot(aes(x = Year, group = ParamName)) + 
    geom_line(aes(y = median, color = ParamName)) + 
    geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = ParamName), alpha = 0.5) + 
    scale_color_manual(name = "Origin", labels = c("Immigrants", "Local Recruits"), values = c("#E79069FF", "#5DBE85FF")) +
    scale_fill_manual(name = "Origin", labels = c("Immigrants", "Local Recruits"), values = c("#E79069FF", "#5DBE85FF")) +
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax-1)), labels = c(minYear:(minYear+Tmax-1))) + 
    ylab("Number of females") + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), 
                       axis.text.x = element_text(angle = 45, vjust = 0.5))
  
  pdf("Plots/ParamTime_RecruitsVSImmigrants.pdf", width = 8, height = 4)
  print(p.RvsImm_time) 
  dev.off()
  
  
  ## Survival and mortality rates over time
  results.sum.SM <- results.sum %>%
    dplyr::filter(ParamName %in% c("S", "mH", "mO") & Year <= minYear+Tmax) %>%
    dplyr::mutate(ParamName = factor(ParamName, levels = c("S", "mH", "mO")))
  
  SM.labs <- c("Annual survival", "Harvest mortality", "Natural mortality")
  
  names(SM.labs) <- c("S", "mH", "mO")
  
  p.SM_time <- results.sum.SM %>%
    dplyr::mutate(Age = ifelse(Age == 0, "Juvenile", "Adult (1+)")) %>%
    ggplot(aes(x = Year, group = Age)) + 
    geom_line(aes(y = median, color = Age)) + 
    geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Age), alpha = 0.3) + 
    scale_color_manual(values = plot.colors.lifestage) +
    scale_fill_manual(values = plot.colors.lifestage) +
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax-1)), labels = c(minYear:(minYear+Tmax-1))) + 
    ylab("Estimate") + 
    facet_wrap(~ ParamName, ncol = 1, scales = "free_y", labeller = labeller(ParamName = SM.labs)) + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), 
                       axis.text.x = element_text(angle = 45, vjust = 0.5), 
                       legend.position = "inside",
                       legend.position.inside = c(0.93, 0.63),
                       legend.justification = c(1, 1),
                       legend.background = element_rect(fill = "white", colour = NA))
  
  
  pdf("Plots/ParamTime_Survival&Mortality.pdf", width = 7, height = 7)
  print(p.SM_time) 
  dev.off()
  
  ## Reproductive and immigration rates over time
  results.sum.VR <- results.sum %>%
    dplyr::filter(ParamName %in% c("Psi", "rho", "m0t", "immPC", "immPL") & Year <= minYear+Tmax & Age %in% c(NA, 2)) %>%
    dplyr::mutate(ImmRate = dplyr::case_when(ParamName == "immPC" ~ "Per capita",
                                            ParamName == "immPL" ~ "Per local",
                                            TRUE ~ "Other"),
                  ParamName = ifelse(ParamName == "immPL", "immPC", ParamName),
                  ParamName = factor(ParamName, levels = c("Psi", "m0t", "rho", "immPC"))) %>%
    dplyr::filter(!(ParamName == "mHs" & Year == minYear))
  
  VR.labs <- c("Pregnancy rate (2 year old)", "Fetus number (2 year old)", "Denning mortality",
               "Immigration rate")
  names(VR.labs) <- c("Psi", "rho", "m0t", "immPC")
  VR.cols <- plot.colors.param[4:7]
  
  
  p.VRs_time <- results.sum.VR %>%
    ggplot(aes(x = Year, group = interaction(ParamName, ImmRate))) + 
    geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = ParamName), alpha = 0.5) + 
    geom_line(aes(y = median, color = ParamName, linetype = ImmRate)) + 
    scale_color_manual(values = VR.cols) +
    scale_fill_manual(values = VR.cols) +
    scale_linetype_manual(values = imm.ltypes, breaks = c("Per capita", "Per local"), name = NULL) +
    guides(color = "none", fill = "none", linetype = guide_legend(nrow = 1)) +
    scale_x_continuous(breaks = c(minYear:(minYear+Tmax-1)), labels = c(minYear:(minYear+Tmax-1))) + 
    ylab("Estimate") + 
    facet_wrap(~ ParamName, ncol = 1, scales = "free_y", labeller = labeller(ParamName = VR.labs)) + 
    theme_bw() + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), 
                       axis.text.x = element_text(angle = 45, vjust = 0.5),
                       legend.position = "inside", legend.position.inside = c(0.98, 0.23),
                       legend.justification = c(1, 1), legend.direction = "horizontal",
                       legend.background = element_blank(), legend.key = element_blank())
  
  
  pdf("Plots/ParamTime_Reproduction&Immigration.pdf", width = 7, height = 7)
  print(p.VRs_time) 
  dev.off()
  
  ## Return list of plots
  plotList <- c("Plots/ParamAvg_Survival&Mortality.pdf",
                "Plots/ParamAvg_Reproduction&Immigration.pdf",
                "Plots/ParamTime_PopSize.pdf",
                "Plots/ParamTime_PopStructure.pdf",
                "Plots/ParamTime_RecruitsVSImmigrants.pdf",
                "Plots/ParamTime_Survival&Mortality.pdf",
                "Plots/ParamTime_Reproduction&Immigration.pdf")
  
  return(plotList)
}
