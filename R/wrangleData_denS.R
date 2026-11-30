#' Format and collate den survey data
#'
#' @param denS.data.raw list containing data frame with den survey data
#' downloaded from COAT data portal.
#' @param minYear integer. The first year to consider in the analyses. 
#' @param maxYear integer. The last year to consider in the analyses.'
#' 
#' @return a list containing vector-format data on numbers of monitored and 
#' occupied dens, as well as observed numbers of pups across years. 
#' @export
#'
#' @examples
#' 
wrangleData_denS <- function(denS.data.raw, minYear, maxYear){
  
  ## Identify core area and main dens
  denData <- denS.data.raw[[1]] %>%
    dplyr::mutate(
      CoreArea = ifelse(sn_subregion == "nordenskioldland", 1, 0),
      MainDen = ifelse(v_den_type %in% c("natal", "natal_secondary"), 1, 0)
    )
  
  ## Remove non-core area and secondary dens
  denS <- denData %>%
    dplyr::filter(CoreArea == 1 & MainDen == 1)
  
  ## Data are already longitudinal; retain and rename relevant columns
  denS2 <- denS %>%
    dplyr::transmute(
      ID = as.character(sn_site),
      Year = t_year,
      NoPups = v_cubs
    ) %>%
    dplyr::arrange(Year, ID)
  
  ## Check that each retained den-year combination is unique
  if (anyDuplicated(denS2[c("ID", "Year")]) > 0) {
    stop("Duplicate den-year combinations in filtered den survey data.",
         call. = FALSE)
  }
  
  ## Add info on breeding activity and monitoring
  denS2 <- denS2 %>%
    dplyr::mutate(Year = as.numeric(as.character(Year)),
                  Breeding = ifelse(is.na(NoPups), NA, ifelse(NoPups > 0, 1, 0)),
                  Monitoring = ifelse(is.na(NoPups), 0, 1))

  ## Remove the year with missing data (1996) and subset to relevant time period
  denS2 <- denS2 %>%
    dplyr::filter(Year != 1996) %>%
    dplyr::filter(between(Year, minYear, maxYear))
  
  ## Calculate yearly summaries (no. of dens monitored, no. of dens occupied, mean no. of pups observed)
  denS_sum <- denS2 %>%
    dplyr::group_by(Year) %>%
    dplyr::summarise(TotMon = sum(Monitoring, na.rm = TRUE),
                     NoOcc = sum(Breeding, na.rm = TRUE),
                     MeanNoPups = mean(NoPups, na.rm = TRUE))
  
  ## Check for missing years in the analysis period
  missing_years <- setdiff(seq(minYear, maxYear), denS_sum$Year)
  
  if (length(missing_years) > 0) {
    warning(
      paste0(
        "Den survey data missing for the following year(s): ",
        paste(missing_years, collapse = ", "),
        ". NoOcc and NoMon set to 0 for these years."
      ),
      call. = FALSE
    )
  }
  
  ## Ensure that all years in the analysis period are represented
  denS_sum <- denS_sum %>%
    tidyr::complete(
      Year = seq(minYear, maxYear),
      fill = list(TotMon = 0, NoOcc = 0)
    ) %>%
    dplyr::arrange(Year)
  
  ## Collate data on number of pups observed
  denS_pups <- denS2 %>%
    dplyr::filter(NoPups > 0) %>%
    dplyr::mutate(time = Year - minYear + 1)
  
  
  ## Return data
  return(list(TmaxD = nrow(denS_sum),
              NoOcc = denS_sum$NoOcc, 
              NoMon = denS_sum$TotMon, 
              NoPups = denS_pups$NoPups, 
              DS_year = denS_pups$time, 
              X3 = nrow(denS_pups),
              k.Dens = length(unique(denS$sn_site))))
  
}