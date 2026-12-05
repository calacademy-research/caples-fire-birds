# 06_fit_categorical_baci.R
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))
for (d in c("figures", "tables", "models", "log")) dir.create(file.path("output", d), recursive = TRUE, showWarnings = FALSE)   # a fresh copy has no output/

# Libraries ---------------------------------------------------------------

library(tidyverse)
library(chron)
library(lubridate)
library(data.table)
library(reshape2)
library(jagsUI)
library(coda)


source("src/01_load_inputs.R")   # rebuilds `data` (and companions) from input/pointcount/*.csv

# Read in data ------------------------------------------------------------


# Write model in JAGS

cat("
    model {
    # i = species
    # j = site
    # k = visit
    # t = year

  #  omega ~ dunif(0,1)
    
    # Priors for species-specific effects in occupancy and detection

    for (i in 1:nspec) {

        b0[i] ~ dnorm(mu.b0, tau.b0) # global (species-level) intercept
        
        bSeasonBA[i] ~ dnorm(mu.BA, tau.BA)
        bCI[i] ~ dnorm(mu.CI, tau.CI) # for binary control-impact
        bSev[i] ~ dnorm(mu.Sev, tau.Sev) # for dose of impact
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
    
    mu.CI ~ dnorm(0, 0.01)
    tau.CI <- pow(sd.CI, -2)
    sd.CI ~ dunif(0, 4)
    
    mu.BACI ~ dnorm(0, 0.01)
    tau.BACI <- pow(sd.BACI, -2)
    sd.BACI ~ dunif(0, 4)
    
    mu.Sev ~ dnorm(0, 0.01)
    tau.Sev <- pow(sd.Sev, -2)
    sd.Sev ~ dunif(0, 4)

  # Random effect for year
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
    

    for (i in 1:nspec) {
    
      for (j in 1:nsite) {

        for (t in 1:nyear) {

          logit(psi[j,t,i]) <- b0[i] + bSeasonBA[i]*BA[j,t] + bCI[i]*CI[j] + bBACI[i]*BA[j,t]*CI[j] + bSev[i]*BA[j,t]*CI[j]*Sev[j] + eps[i,j] + gamma[t]
          z[j,t,i] ~ dbern(psi[j,t,i])

          for (k in 1:nsurvey) {

            logit(p[j,k,t,i]) <- a0[i] + aTime[i]*Time[j,k,t] + aDate[i]*Date[j,k,t]
            mu.p[j,k,t,i] <- p[j,k,t,i] * z[j,t,i]
            y[j,k,t,i] ~ dbern(mu.p[j,k,t,i])
            
      ### species-level PPCs ###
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
  


  ##### DERIVED QUANTITIES #####
  # average year random effects for calculating derived quantities
  gamma_BA0 <- (gamma[1] + gamma[2]) / 2
  gamma_BA1 <- (gamma[3] + gamma[4]) / 2 

  # Initialize Study-Level Richness Accumulators
  Richness_Before_z <- 0
  Richness_After_z <- 0

for (i in 1:nspec) {
    
    ### Estimate of change at unburned sites ###
    
    # Before (BA = 0, CI = 0)
    eta_Control_Before[i] <- b0[i] + gamma_BA0
    psi_Control_Before[i] <- exp(eta_Control_Before[i]) / (1 + exp(eta_Control_Before[i]))

    # After (BA = 1, CI = 0)
    eta_Control_After[i] <- b0[i] + bSeasonBA[i] + gamma_BA1
    psi_Control_After[i] <- exp(eta_Control_After[i]) / (1 + exp(eta_Control_After[i]))

    Control_Change[i] <- psi_Control_After[i] - psi_Control_Before[i] 

    ### Estimate of post-fire occupancy across severity gradient ###
    
    for (k in 1:length(sevPred)) {
      
      # Before (BA = 0, CI = 1) (bSeasonBA, bBACI, and bSev zero out)
      eta_Impact_Before[i, k] <- b0[i] + bCI[i] + gamma_BA0
      psi_Impact_Before[i, k] <- exp(eta_Impact_Before[i, k]) / (1 + exp(eta_Impact_Before[i, k]))

      # After (BA = 1, CI = 1) (all terms evaluated)
      eta_Impact_After[i, k] <- b0[i] + bSeasonBA[i] + bCI[i] + bBACI[i] + bSev[i] * sevPred[k] + gamma_BA1
      psi_Impact_After[i, k] <- exp(eta_Impact_After[i, k]) / (1 + exp(eta_Impact_After[i, k]))

      # Total Change (After - Before) at Impact sites at Severity level k
      Delta_psi_Impact[i, k] <- psi_Impact_After[i, k] - psi_Impact_Before[i, k]
    }

    ### Number of occupied points for each species x year (NOcc) ###
    
    for (t in 1:nyear) {
      NOcc_z[i, t] <- sum(z[, t, i]) 
    }
    
    ### NOcc Before-After ###
    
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

##### richness derived quantities

  for (t in 1:nyear) {
      
      for (j in 1:nsite) {
          Richness_site_z[j, t] <- sum(z[j, t, ]) # Sum across all species (i)
      }
  }
  
  # Sum up the annual point richness across ALL sites and ALL years
  Sum_Point_Richness_Before <- sum(Richness_site_z[, 1:2])
  Sum_Point_Richness_After <- sum(Richness_site_z[, 3:4])
  
  N_Total_Obs_Before <- nsite * 2
  N_Total_Obs_After <- nsite * 2
  
  Avg_Richness_Before_Point <- Sum_Point_Richness_Before / N_Total_Obs_Before
  Avg_Richness_After_Point <- Sum_Point_Richness_After / N_Total_Obs_After
  
  Delta_Richness_Avg_Point <- Avg_Richness_After_Point - Avg_Richness_Before_Point

    } # end of model loop
    ", file="output/models/BACI_CategoricalCI_DerivedQuants.txt")

# params + run ------------------------------------------------------------
params <- c(
  # 1. Community-Level Hyperparameters
  #"mu.b0", "mu.BA", "mu.CI", 
  "mu.BACI", "mu.Sev",
  #"sd.b0", "sd.BA", "sd.CI", 
  "sd.BACI", "sd.Sev",
  #"sd.a0", "sd.aT", "sd.aD", "sd.gamma",
  "gamma", "sd.gamma",
  "eps", "sd.eps",
  
  # 3. Species-Specific Effects 
  "b0", "bSeasonBA", "bCI", "bBACI", "bSev",
  "a0", #"aTime", "aDate",
  
  # 4. Goodness-of-Fit / PPCs
  "fit_obs", "fit_sim", "bp_global", "bp_species",
  
  # 5. Derived Quantities: Occupancy & Treatment Effects
  "Control_Change", "psi_Impact_Before",
  "psi_Impact_After", # estimate of psi across severity gradient AFTER fire only
  
  # 6. Derived Quantities: Number of Occupied Sites
  "NOcc_z", "Sum_Nocc_Before", "Sum_Nocc_After", 
  "Avg_Nocc_Before", "Avg_Nocc_After", "Delta_Nocc_Avg",
  
  # 7. Derived Quantities: Richness
  "Richness_site_z", 
  "Avg_Richness_Before_Point", "Avg_Richness_After_Point", 
 "Delta_Richness_Avg_Point"
)

# initial values

zst <- apply(data$y, c(1, 3, 4), max, na.rm = TRUE)

inits <- function() {
  list(z = zst)
} # these are initial values for jags to start looking for estimates

# MCMC settings

ni <- 100000
nt <- 10
nb <- 20000   # same settings as the continuous model (02)
nc <- 3

# Quick test: run `QUICK_TEST <- TRUE` before sourcing (minutes, not hours); outputs are written with a test_ prefix.
QUICK_TEST <- exists("QUICK_TEST") && isTRUE(QUICK_TEST)
if (QUICK_TEST) { ni <- 600; nt <- 1; nb <- 100; nc <- 3 }
OUT_TAG <- if (QUICK_TEST) "test_" else ""

# trial run settings
# ni = 5000
# nt = 1
# nb = 1000
# nc = 3

# MAKE SURE the model.file matches the model filename you specified above!

set.seed(42)   # same seed as 02, so a rerun gives the same draws
Cat_BACI <- jags(data = data, model.file ="output/models/BACI_CategoricalCI_DerivedQuants.txt", inits = inits, parameters.to.save = params, n.chains = nc, n.iter = ni, n.burnin = nb, n.thin = nt,
                     parallel = TRUE, n.cores = nc)

total_time <- Cat_BACI$mcmc.info$elapsed.mins
print(paste("The model took", round(total_time, 2), "minutes to run."))

pp.check(Cat_BACI, observed = 'fit_obs', simulated = 'fit_sim')

# Plot all species p-values
if (interactive()) {
plot(Cat_BACI$mean$bp_species, ylim=c(0,1), 
     pch=16, xlab="Species Index", ylab="P-value")
abline(h=c(0.05, 0.95), col="red", lty=2) # Thresholds for "poor" fit
}


save(Cat_BACI, file = paste0("output/models/", OUT_TAG, "Categorical_BACI_Output.RData"))
writeLines(c(paste("elapsed_min", round(total_time, 2)), paste("ni", ni), paste("nb", nb), paste("nt", nt), paste("nc", nc),
             paste("cores", nc), paste("machine", Sys.info()[["nodename"]], Sys.info()[["sysname"]], Sys.info()[["machine"]])),
           paste0("output/log/", OUT_TAG, "06_run.txt"))
