#' Write NIMBLE code for independent arctic fox vital rate models
#'
#' @return an R call object specifying the model structure for the red fox IPM. 
#' @export
#'
#' @examples

writeCode_arcticfoxIMs <- function(){
  
  ## Check that the NIMBLE helper function is loaded
  stopifnot(is.function(calculateLambdaRho))
  
  arcticfox.code <- nimbleCode({
    
    
    ###############################
    #### PLACENTAL SCAR MODULE ####
    ###############################
    
    ### Parameters:
    # rho = expected number of placental scars (fetuses) conditional on breeding
    # lambda.rho = rate of the underlying untruncated Poisson distribution
    # a.eff1 = log-linear age effect on rho - 1
    
    # Psi = pregnancy rate
    # par.a = pregnancy rate of old females
    # par.b = slope of age effect on logit(Psi)
    # par.c = age when Psi = a/2
    # betaRC.Psi = effect of reindeer carcass availability on pregnancy rate
    
    ## Data:
    # P1 = individual placental scar counts (positive counts only)
    # P1_age = individual ages associated with P1
    
    # P2 = individual presence/absence of placental scars
    # P2_age = individual ages associated with P2
    
    
    ### Likelihood (litter size)
    
    for(x in 1:X1){
      P1[x] ~ T(dpois(lambda.rho[P1_age[x], P1_year[x]]), 1, )
    }
    
    ### Likelihood (pregnancy rate)
    
    for(x in 1:X2){
      P2[x] ~ dbern(Psi[P2_age[x],P2_year[x]])
    }
    
    #===============================================================================================
    
    
    ##############################
    #### MARK-RECOVERY MODULE ####
    ##############################
    
    ### Parameters
    # S = annual survival
    # alpha = annual proportion dying from hunting (relative to all other causes)
    # h = annual probability of dying from hunting = (S-1)*alpha
    
    ### Data
    # y = matrix of capture histories
    # z = matrix of known states
    
    ### Likelihood
    
    for(i in 1:nind){
      
      # Latent state at first capture
      z[i, first[i]] <- 1
      
      for(t in (first[i]+1):n.occasions){
        
        # State process
        z[i, t] ~ dbern(S[lifestage[i, t-1], t-1]*z[i, t-1])
        
        # Observation process
        y[i, t] ~ dbern(alpha[lifestage[i, t-1], t-1]*(z[i, t-1]-z[i, t])) # alpha is used here because we assume that the reporting rate is 1
      }
    }
    
    #===============================================================================================
    
    
    ###########################
    #### DEN SURVEY MODULE ####
    ###########################
    
    ### Parameters:
    # meanLS: Average annual litter size (males and females)
    
    ### Data:
    # NoPups: Number of pups (males and females) observed per den

    ### Likelihood (Number of pups)

    for(x in 1:X3){
      NoPups[x] ~ dpois(S0[DS_year[x]]*mean(rho[2:Amax, DS_year[x]]))
    }

    
    
    #===============================================================================================
    
    
    ################################
    #### PRIORS AND CONSTRAINTS ####
    ################################
    
    ## Survival and mortality
    
    for(t in 1:(Tmax-1)){ 
      
      # Harvest mortality hazard rate
      log(mH[1:Amax, t]) <- log(Mu.mH[1:Amax]) + betaHP.mH*HPeriod[t] + epsilon.mH[t]
      
      # Other (natural) mortality hazard rate
      log(mO[1:Amax, t]) <- log(Mu.mO[1:Amax]) + betaY.mO*(t-12) + betaRC.mO*RdCarcass[t+1] + betaG.mO*Juv[1:Amax]*GooseRep[t] + betaSI.mO*SeaIceIsfj[t+1] + epsilon.mO[t]
      
      # Survival probability
      S[1:Amax, t] <- exp(-(mH[1:Amax, t] + mO[1:Amax,t]))
      
      # Proportion winter harvest mortality
      alpha[1:Amax, t] <- mH[1:Amax, t]/(mH[1:Amax, t] + mO[1:Amax, t])
      
      # Winter harvest rate
      h[1:Amax, t] <- (1-S[1:Amax, t])*alpha[1:Amax, t]
    }
    
    # Median mortality hazard rates
    
    for(a in 1:2){
      Mu.mH[a] ~ dunif(0.01, 3)
      Mu.mO[a] ~ dunif(0.01, 3)
    }
    
    Mu.mH[3:Amax] <- Mu.mH[2]
    Mu.mO[3:Amax] <- Mu.mO[2]
    
    
    # Covariate effects
    betaHP.mH ~ dunif(-5, 5)
    betaY.mO ~ dunif(-5, 5)
    betaRC.mO ~ dunif(-5, 5)
    betaG.mO ~ dunif(-5, 5)  
    betaSI.mO ~ dunif(-5, 5)
    
    
    #---------------------------------------------------------------------------------------------
    
    
    ## Pregnancy rate
    
    for(t in 1:Tmax){

      logit(eta[1:Amax, t]) <- par.b*(par.c - (1:Amax)) + betaY.Psi*(t-12) + betaRC.Psi*RdCarcass[t] +  betaSI.Psi*SeaIceIsfj[t] + epsilon.Psi[t]
      Psi[1:Amax,t] <- par.a*eta[1:Amax,t] 
    }
    
    par.a ~ dunif(0.5, 1)
    par.b ~ dunif(-5, 5)
    par.c ~ dunif(1, 5)
    
    betaRC.Psi ~ dunif(-5, 5) 
    betaY.Psi ~ dunif(-5, 5)
    betaSI.Psi ~ dunif(-5, 5)
    
    
    #---------------------------------------------------------------------------------------------
    
    
    ## Litter size
    
    for(t in 1:Tmax){
      
      log(rho.excess[1:Amax, t]) <- log(mean.rho-1) + a.eff1*(1:Amax) + betaY.rho*(t-12) + betaSI.rho*SeaIceIsfj[t] + betaRC.rho*RdCarcass[t] + epsilon.rho[t]
      rho[1:Amax, t] <- 1 + rho.excess[1:Amax, t]
      for(a in 1:Amax){
        lambda.rho[a, t] <- calculateLambdaRho(rho.excess[a, t])
      }
    }
    
    mean.rho ~ dunif(1, maxPups)
    a.eff1 ~ dnorm(0, 1)
    
    betaSI.rho ~ dunif(-5, 5)
    betaRC.rho ~ dunif(-5, 5)
    betaY.rho ~ dunif(-5, 5)
    
    #---------------------------------------------------------------------------------------------  
    
    
    ## Denning survival
    
    for(t in 1:Tmax){
      S0[t] <- exp(-m0t[t])
      log(m0t[t]) <- log(-log(Mu.S0)) + betaY.m0*(t-12) + betaRC.m0*RdCarcass[t] + betaSI.m0*SeaIceIsfj[t] + epsilon.m0[t]
    }
    
    Mu.S0 ~ dunif(0, 1)
    
    betaRC.m0 ~ dunif(-5, 5)
    betaSI.m0 ~ dunif(-5, 5)
    betaY.m0 ~ dunif(-5, 5)
    
    #---------------------------------------------------------------------------------------------
    
    
    ## Random year variation
    for(t in 1:(Tmax-1)){  
      epsilon.mH[t] ~ dnorm(0, sd = sigma.mH)
      epsilon.mO[t] ~ dnorm(0, sd = sigma.mO)
    }
    
    for(t in 1:Tmax){
      epsilon.Psi[t] ~ dnorm(0, sd = sigma.Psi)
      epsilon.rho[t] ~ dnorm(0, sd = sigma.rho) 
      epsilon.m0[t] ~ dnorm(0, sd = sigma.m0)
    }
    
    sigma.mH ~ dunif(0, 5)
    sigma.mO ~ dunif(0, 5)
    sigma.Psi ~ dunif(0, 5)
    sigma.rho ~ dunif(0, 5)
    sigma.m0 ~ dunif(0, 5)

    
    #===============================================================================================
    
    
    
    ##############################
    #### COVARIATE IMPUTATION ####
    ##############################

    for(t in 1:Tmax){
      RdCarcass[t] ~ dnorm(0, sd = 1)
      GooseRep[t] ~ dnorm(0, sd = 1)
      SeaIceIsfj[t] ~ dnorm(0, sd = 1)
      
    }
    
  })
  
  
  return(arcticfox.code)
}

