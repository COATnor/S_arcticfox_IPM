#' Reformat carcass data to make Age-at-harvest matrix & P1var (nr of embryos/scars) & P2var (breeding or not breeding)
#'
#' @param Amax  integer. Number of age classes to consider in analyses.
#' @param minYear  integer. First year to consider in analyses.
#' @param maxYear  integer. Last year to consider in analyses.
#' @param area_selection a vector of study-area sub-area names to consider in the analyses. Currently, only "Advent-/Sassendalen" is supported.
#' @param carcass.dataset.raw list containing data frame with carcass examination
#' data downloaded from COAT data portal.
#'
#' @return a list containing the age-at-harvest matrix and dataframes with embryo count (P1var) and placental scar presence-absence (P2var) data.
#' @export
#'
#' @examples


reformatData_carcass <- function (Amax, minYear, maxYear,
                                  area_selection, carcass.data.raw) {
  
  #---------------------------#
  # CONSOLIDATION & FILTERING #
  #---------------------------#
  
  ## Rename columns in COAT dataset
  carcass.data <- carcass.data.raw[[1]] %>%
    dplyr::rename(Trapseason = t_hunting_season,
                  Life_stage = v_life_stage,
                  Tooth = v_age_tooth,
                  Sex = v_sex,
                  Core_area = sn_core_area,
                  Placental_scar = v_nb_placental_scars)
  
  ## Check for and drop any entries with unknown trapping season
  if(any(is.na(carcass.data$Trapseason))){
    numberNA <- length(which(is.na(carcass.data$Trapseason)))
    carcass.data <- subset(carcass.data, !is.na(Trapseason))
    message(paste0("Dropped ", numberNA, " entries with missing trapping season."))
  }
  
  ## Subset data to time period of interest
  carcass.data <- carcass.data %>%
    dplyr::mutate(seasonStart_yr = as.numeric(stringr::str_split_i(Trapseason, pattern = "_", i = 1)),
                  seasonEnd_yr = as.numeric(stringr::str_split_i(Trapseason, pattern = "_", i = 2))) %>%
    dplyr::filter(seasonStart_yr >= minYear & seasonEnd_yr <= maxYear)
  
  ## Add integer trapping session
  carcass.data <- carcass.data %>%
    dplyr::mutate(Session = seasonStart_yr - minYear + 1)
  
  ## Consolidate age (class) information
  carcass.data <- carcass.data %>%
    dplyr::mutate(
      
      # Assign age = 1 to individuals noted as juveniles or with baby teeth
      Age = dplyr::case_when(Life_stage == "juvenile" & is.na(Tooth) ~ 1,
                             Tooth == 0 ~ 1,
                             TRUE ~ Tooth),
      
      ## Collapse ages 5 and up into one age class
      AgeClass = ifelse(Age >= Amax, Amax, Age)
    )
  
  ## Drop males
  carcass.dataF <- carcass.data %>%
    dplyr::filter(Sex == "female")
  
  ## Subset to relevant area(s) for AaH data
  if(area_selection == "Advent-/Sassendalen"){
    carcass.dataF_sub <- subset(carcass.dataF, Core_area == 1)
  }else{
    stop("Invalid area_selection provided. 
         For now, the code only handles 'Advent-/Sassendalen'.
         Option to include de Geerdalen and Ny-Ålesund/Kongsfjorden are under development.")
  }
  
  
  #---------------------#
  # AGE-AT-HARVEST DATA #
  #---------------------#

  ## Build age-at-harvest matrix
  AaH.mat <- carcass.dataF_sub %>%
    dplyr::filter(!is.na(AgeClass)) %>%
    dplyr::group_by(AgeClass, seasonStart_yr) %>%
    dplyr::count() %>%
    tidyr::pivot_wider(names_from = seasonStart_yr, values_from = n, values_fill = 0) %>%
    dplyr::ungroup() %>%
    dplyr::select(-AgeClass) %>%
    as.matrix()
  
  dimnames(AaH.mat)[[1]] <- 1:Amax
  dimnames(AaH.mat)[[2]] <- unique(carcass.dataF$Trapseason)

  
  ## Calculate annual proportions of carcasses with assigned area
  carcass.data$MissingData <- ifelse(is.na(carcass.data$Core_area), 1, 0)
  pLoc <- unname(table(carcass.data$Session, carcass.data$MissingData, useNA = 'ifany')[,1]/rowSums(table(carcass.data$Session, carcass.data$MissingData, useNA = 'ifany')))
  
  ## Calculate annual proportions of core area carcasses that were sexed and aged
  carcass.core <- subset(carcass.data, Core_area == 1)
  carcass.core$MissingData <- ifelse(is.na(carcass.core$Sex) | is.na(carcass.core$AgeClass), 1, 0)
  pAgeSex <- unname(table(carcass.core$Session, carcass.core$MissingData, useNA = 'ifany')[,1]/rowSums(table(carcass.core$Session, carcass.core$MissingData, useNA = 'ifany')))
  
  
  #---------------------#
  # PLACENTAL SCAR DATA #
  #---------------------#
  
  ## Filter data
  placScar.data <- carcass.dataF %>%
    
    # Subset to drop entries with missing placental scar or age info
    dplyr::filter(!is.na(Placental_scar) & !is.na(Age)) %>%
    
    # Drop all individuals in age class 1 (juveniles that should not have placental scars)
    # dplyr::filter(Age > 1) %>%
    
    # Remove any entries of age class 1 individuals recorded with > 0 placental scars (not possible)
    dplyr::filter(!(AgeClass == 1 & Placental_scar > 0)) %>%
    
    # Make binary reproduction variable
    dplyr::mutate(Rep = ifelse(Placental_scar > 0, 1, 0))
  
  ## Select relevant columns for #placental scars dataset (P1)
  P1.data <- placScar.data %>%
    dplyr::filter(Placental_scar > 0) %>%
    dplyr::select(Placental_scar, AgeClass, Session, Core_area) %>%
    dplyr::rename(P1 = Placental_scar, 
                  P1_age = AgeClass,
                  P1_year = Session,
                  P1_core = Core_area)
  
  ## Select relevant columns for reproduction yes/no dataset (P2)
  P2.data <- placScar.data %>%
    dplyr::select(Rep, AgeClass, Session, Core_area) %>%
    dplyr::rename(P2 = Rep, 
                  P2_age = AgeClass,
                  P2_year = Session,
                  P2_core = Core_area)
  
  
  #-----------#
  # COLLATION #
  #-----------#
  
  ## Combine data
  carcassData <- list(AaH.mat = AaH.mat,
                      pLoc = pLoc,
                      pAgeSex = pAgeSex,
                      P1.data = P1.data,
                      P2.data = P2.data)
  
  ## Return data
  return(carcassData)
}
