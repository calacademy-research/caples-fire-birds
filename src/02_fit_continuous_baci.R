# 02_fit_continuous_baci.R: fits the continuous-severity BACI multi-species occupancy model in JAGS.
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))

# Libraries ---------------------------------------------------------------

library(tidyverse)
library(chron)
library(lubridate)
library(data.table)
library(reshape2)
library(jagsUI)
library(coda)


#source("caples_functions.R")

# Read in data ------------------------------------------------------------

dir.create("output/models", showWarnings = FALSE, recursive = TRUE)
dir.create("output/log",    showWarnings = FALSE, recursive = TRUE)
MODEL_FILE <- "output/models/BACI_ContinuousCI_DerivedQuants.txt"

source("src/01_load_inputs.R")   # rebuilds `data` (and companions) from input/pointcount/*.csv

# Write model in JAGS

cat("
    model {
    # i = species
    # j = site
    # k = visit
    # t = year

    omega ~ dunif(0,1)
    
    # Priors for species-specific effects in occupancy and detection

    for (i in 1:nspec) {

        b0[i] ~ dnorm(mu.b0, tau.b0) # global (species-level) intercept
        
        bSeasonBA[i] ~ dnorm(mu.BA, tau.BA)
     #  bCI[i] ~ dnorm(mu.CI, tau.CI) # for binary Control-Impact
        bSev[i] ~ dnorm(mu.Sev, tau.Sev) # for continuous control-impact
        bBACI[i] ~ dnorm(mu.BACI, tau.BACI)
        
        a0[i] ~ dnorm(mu.a0, tau.a0)
        aTime[i] ~ dnorm(mu.aT, tau.aT)
        aDate[i] ~ dnorm(mu.aD, tau.aD)
    }
    
    # OCCURRENCE hyperpriors
    mu.b0 ~ dnorm(0, 0.01) 
    tau.b0 <- pow(sd.b0, -2)
    sd.b0 ~ dunif(0, 4)
    
    mu.BA ~ dnorm(0, 0.01)
    tau.BA <- pow(sd.BA, -2)
    sd.BA ~ dunif(0, 4)
    
    mu.Sev ~ dnorm(0, 0.01)
    tau.Sev <- pow(sd.Sev, -2)
    sd.Sev ~ dunif(0, 4)
    
    mu.BACI ~ dnorm(0, 0.01)
    tau.BACI <- pow(sd.BACI, -2)
    sd.BACI ~ dunif(0, 4)

  # Random Effect for year
  for (t in 1:nyear) {
    gamma[t] ~ dnorm(0, tau.gamma)
   }
   tau.gamma <- pow(sd.gamma, -2)
   sd.gamma ~ dunif(0, 5) 
   
      # Random effect for site
   for (i in 1:nspec) {
      for (j in 1:nsite) {
        eps[i,j] ~ dnorm(0, tau.eps[i])
      }
      tau.eps[i] <- pow(sd.eps[i], -2)
      sd.eps[i] ~ dunif(0, 5) 
    }

    # DETECTION hyperpriors
    mu.a0 ~ dnorm(0, 0.01)
    tau.a0 <- pow(sd.a0, -2)
    sd.a0 ~ dunif(0, 2)

    mu.aT ~ dnorm(0, 0.1)
    tau.aT <- pow(sd.aT, -2)
    sd.aT ~ dunif(0, 2)

    mu.aD ~ dnorm(0, 0.1)
    tau.aD <- pow(sd.aD, -2)
    sd.aD ~ dunif(0, 2)
    
# MODEL

    for (i in 1:nspec) {
    
      for (j in 1:nsite) {

        for (t in 1:nyear) {

          logit(psi[j,t,i]) <- b0[i] + bSeasonBA[i]*BA[j,t] + bSev[i]*Sev[j] + bBACI[i]*BA[j,t]*Sev[j] + eps[i,j] + gamma[t]
          z[j,t,i] ~ dbern(psi[j,t,i])

          for (k in 1:nsurvey) {

            logit(p[j,k,t,i]) <- a0[i] + aTime[i]*Time[j,k,t] + aDate[i]*Date[j,k,t]
            mu.p[j,k,t,i] <- p[j,k,t,i] * z[j,t,i]
            y[j,k,t,i] ~ dbern(mu.p[j,k,t,i])
            
            # --- PPCs  ---
            y_new[j,k,t,i] ~ dbern(mu.p[j,k,t,i]) # predict new data

            # calculate Freeman-Tukey discrepancy between observed and predicted data
            ft_obs[j,k,t,i] <- pow(sqrt(y[j,k,t,i]) - sqrt(mu.p[j,k,t,i]), 2) * y_mask[j,k,t,i]
            ft_sim[j,k,t,i] <- pow(sqrt(y_new[j,k,t,i]) - sqrt(mu.p[j,k,t,i]), 2) * y_mask[j,k,t,i]
            # --- END PPCs ---
            
                } #k
            } #t
        } #j
        
        # species-specific F-T residuals
      species_fit_obs[i] <- sum(ft_obs[1:nsite, 1:nsurvey, 1:nyear, i])
      species_fit_sim[i] <- sum(ft_sim[1:nsite, 1:nsurvey, 1:nyear, i])
      bp_species[i] <- step(species_fit_sim[i] - species_fit_obs[i])
      
    } #i
    
  # Global Fit
  fit_obs <- sum(ft_obs[1:nsite, 1:nsurvey, 1:nyear, 1:nspec])
  fit_sim <- sum(ft_sim[1:nsite, 1:nsurvey, 1:nyear, 1:nspec])
  bp_global <- step(fit_sim - fit_obs)

  # Initialize Study-Level Richness Accumulators
  Richness_Before_z <- 0
  Richness_After_z <- 0

  ##### DERIVED QUANTITIES #####
  
  ### change in occupancy across fire severity gradient ###
  
gamma_BA0 <- (gamma[1] + gamma[2]) / 2 # before years random effect
gamma_BA1 <- (gamma[3] + gamma[4]) / 2 # after years random effect

  for (i in 1:nspec) {
    for (k in 1:length(sevPred)) {
      eta_Before[i, k] <- b0[i] + bSev[i] * sevPred[k] + gamma_BA0
      psi_Before[i, k] <- exp(eta_Before[i, k]) / (1 + exp(eta_Before[i, k]))

       eta_After[i, k] <- (b0[i] + bSeasonBA[i]) + (bSev[i] + bBACI[i]) * sevPred[k] + gamma_BA1
       psi_After[i, k] <- exp(eta_After[i, k]) / (1 + exp(eta_After[i, k]))

       # Total Change (After - Before) at Severity level k
      Delta_psi[i, k] <- psi_After[i, k] - psi_Before[i, k]
     }
  # Control_Change still uses the first element (Severity = 0)
  Control_Change[i] <- Delta_psi[i, 1] 
  
  ### change in occupied points across years (N_occ_z) ###
    # Sums z across all sites (j) for species (i) in year (t)
    
    for (t in 1:nyear) {
      NOcc_z[i, t] <- sum(z[, t, i]) 
    }
    
   ### change in NOcc Before-After Fire ###
    
    # Sum Nocc over the entire BEFORE period (Years 1 and 2)
    Sum_Nocc_Before[i] <- sum(NOcc_z[i, 1:2])
    
    # Sum Nocc over the entire AFTER period (Years 3 and 4)
    Sum_Nocc_After[i] <- sum(NOcc_z[i, 3:4])
    
    # Calculate the average annual Nocc for each period
    Avg_Nocc_Before[i] <- Sum_Nocc_Before[i] / 2
    Avg_Nocc_After[i] <- Sum_Nocc_After[i] / 2
    
    # Formal Statistical Contrast: Difference in Average Annual Nocc
    Delta_Nocc_Avg[i] <- Avg_Nocc_After[i] - Avg_Nocc_Before[i]
    
  } # End of species loop (i)

 ### Annual Richness Totals ####

 # POINT-level richness

  for (t in 1:nyear) {
      for (j in 1:nsite) {
          NSite[j, t] <- sum(z[j, t, ]) # Sum across all species (i)
      }
  }

  for (j in 1:nsite) {
      Avg_Richness_Site_Before[j] <- (NSite[j, 1] + NSite[j, 2]) / 2
      Avg_Richness_Site_After[j]  <- (NSite[j, 3] + NSite[j, 4]) / 2
      Delta_Richness_Site[j] <- Avg_Richness_Site_After[j] - Avg_Richness_Site_Before[j]
  }
  
 # STUDY-level richness
 
 for (t in 1:nyear) {
      for (i in 1:nspec) {
          spp_counter[i, t] <- step(NOcc_z[i, t] - 1)
      }
      Richness_study_t[t] <- sum(spp_counter[, t])
  }

    } # end of model loop
    ", file = MODEL_FILE)

# params + run ------------------------------------------------------------

params <- c(
  # 1. Community-Level Hyperparameters
  #"mu.b0", "mu.BA", "mu.CI", 
  "mu.BACI", "mu.Sev",
  #"sd.b0", "sd.BA", "sd.CI", 
  "sd.BACI", "sd.Sev",
  #"sd.a0", "sd.aT", "sd.aD", "sd.gamma",
  "gamma", "sd.gamma",
  
  # 2. Species-Specific Effects 
  "b0", "bSeasonBA", "bSev", "bBACI",
  "a0", #"aTime", "aDate",
  "eps","sd.eps", # sd for random site effect
  
  # 3. Goodness-of-Fit / PPCs
  "fit_obs", "fit_sim", "bp_global", "bp_species",
  
  # 4. Derived Quantities: Occupancy & Treatment Effects
  "psi_Before", "psi_After", "Delta_psi", "Control_Change", 
  
  # 5. Derived Quantities: Number of Occupied Sites
  "NOcc_z", "Sum_Nocc_Before", "Sum_Nocc_After", 
  "Avg_Nocc_Before", "Avg_Nocc_After", "Delta_Nocc_Avg",
  
  # 6. Derived Quantities: Richness
  "NSite",
  "Delta_Richness_Site", "Avg_Richness_Site_Before", "Avg_Richness_Site_After",
   "Richness_study_t"
)

# initial values

zst <- apply(data$y, c(1, 3, 4), max, na.rm = TRUE)

inits <- function() {
  list(z = zst)
} # these are initial values for jags to start looking for estimates

# MCMC settings
# settings of the published run
ni <- 100000
nt <- 10
nb <- 20000   # the published run discarded 20,000
nc <- 3

# Quick test: run `QUICK_TEST <- TRUE` before sourcing to check that the data load and the model compiles and runs
# (minutes, not hours). Outputs are written with a test_ prefix, so the full run is never overwritten.
QUICK_TEST <- exists("QUICK_TEST") && isTRUE(QUICK_TEST)
if (QUICK_TEST) { ni <- 600; nt <- 1; nb <- 100; nc <- 3 }
OUT_TAG <- if (QUICK_TEST) "test_" else ""

set.seed(42)


Continuous_BACI <- jags(data = data, model.file = MODEL_FILE, inits = inits, parameters.to.save = params, n.chains = nc, n.iter = ni, n.burnin = nb, n.thin = nt,
                     parallel = TRUE, n.cores = nc)

total_time <- Continuous_BACI$mcmc.info$elapsed.mins
print(paste("The model took", round(total_time, 2), "minutes to run."))

pp.check(Continuous_BACI, observed = 'fit_obs', simulated = 'fit_sim')

# Plot all species p-values
if (interactive()) {
plot(Continuous_BACI$mean$bp_species, ylim=c(0,1), 
     pch=16, xlab="Species Index", ylab="P-value")
abline(h=c(0.05, 0.95), col="red", lty=2) # Thresholds for "poor" fit
}

# save JAGS output object (LARGE; 7.2GB)
save(Continuous_BACI, file = paste0("output/models/", OUT_TAG, "Continuous_BACI_Output.RData"))

# save a log of the run settings
writeLines(c(paste("elapsed_min", round(total_time, 2)), paste("ni", ni), paste("nb", nb), paste("nt", nt), paste("nc", nc),
             paste("cores", nc), paste("machine", Sys.info()[["nodename"]], Sys.info()[["sysname"]], Sys.info()[["machine"]])),
           paste0("output/log/", OUT_TAG, "02_run.txt"))
writeLines(capture.output(sessionInfo()), paste0("output/log/", OUT_TAG, "sessionInfo.txt"))
