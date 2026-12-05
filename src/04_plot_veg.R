# 04_plot_veg.R
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))
for (d in c("figures", "tables", "models", "log")) dir.create(file.path("output", d), recursive = TRUE, showWarnings = FALSE)   # a fresh copy has no output/
if (!interactive()) pdf(NULL)   # under Rscript, plots printed to screen would otherwise be written to Rplots.pdf in the package root

library(tidyverse)
library(ggpubr)
library(sjPlot)
library(nlme)
library(emmeans)
# If glmmTMB warns "package version mismatch ... TMB", rebuild it against your TMB: install.packages("glmmTMB", type = "source")  (needs a C++ compiler)
library(glmmTMB)
library(ggeffects)
library(DHARMa)
library(broom.mixed)
library(flextable)
library(officer)

sevCol <- c("#80b280", "#80ff80", "#fdff80", "#ff8080")

caples_theme <- theme_pubclean() +
  theme(legend.position = "bottom", 
        axis.title.x=element_blank(),
        axis.title.y=element_text(size=10),
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA),
        strip.background =element_rect(fill = NA),
        strip.text = element_text(size = 10),
        plot.title = element_text(size=10)) 

plotveg <- read_csv("input/caples_plotveg.csv")

plotveg$CapSevC <- factor(plotveg$CapSevC, levels = c("Unburned", "Low", "Mod", "High")) # these are severity classes determined on the ground at the plot level, they don't always match the 4ha satellite measurements but they are what we will use in this analysis
plotveg$BA <- factor(plotveg$BA, levels = c("Pre-Caples", "Post-Caples"))


# SPECIFY MODELS ----------------------------------------------------------

# First, live trees and snags of different size classes
# Units = trees/hectare, extrapolated in the field from stem counts within plot

# trees -------------------------------------------------------------------

trees3 <- plotveg %>% mutate(SmTree = TPHLess20.3, MedTree = TPH20.3to40.6 + TPH40.6to61.0, LgTree = TPH61.0to78.7 + TPHMore78.7, TotalTPH=TPH) %>% select(avian_point, BA, CapSevC, Caples_Severity, TotalTPH, SmTree, MedTree, LgTree) %>% pivot_longer(5:8, names_to = "SizeClass", values_to = "TPH_size") %>% filter(SizeClass != "TotalTPH")

trees3$SizeClass <- factor(trees3$SizeClass, levels=c("TotalTPH", "SmTree", "MedTree", "LgTree"))
trees3$SizeClassLabs <- factor(ifelse(trees3$SizeClass=="TotalTPH", "All trees", ifelse(trees3$SizeClass=="SmTree", "Small trees", ifelse(trees3$SizeClass=="MedTree", "Medium trees", "Large trees"))), levels = c("All trees3","Small trees","Medium trees", "Large trees"))

treewide <- trees3 %>% dplyr::select(-SizeClassLabs) %>% pivot_wider(names_from = SizeClass, values_from = TPH_size)

smTree.mod <- glmmTMB(round(SmTree) ~ BA * CapSevC + (1 | avian_point), 
                      data = treewide, 
                      family = nbinom2(link="log"))
summary(smTree.mod) # there is complete separation in the highest value of CapSevC (all "after" values are 0), causing an identifiability issue 

prior_setup <- data.frame(
  prior = "normal(0, 3)",
  class = "beta" # Applies to fixed effects
)
smTree.mod <- glmmTMB(round(SmTree) ~ BA * CapSevC + (1 | avian_point), 
                      data = treewide, 
                      family = nbinom1(link="log"),
                      priors = prior_setup)
summary(smTree.mod) 

medTree.mod <- glmmTMB(round(MedTree) ~ BA * CapSevC + (1 | avian_point), 
                      data = treewide, 
                      family = nbinom1(link="log"),
                      priors = prior_setup)

lgTree.mod <- glmmTMB(round(LgTree) ~ BA * CapSevC + (1 | avian_point),
                       data = treewide, 
                       family = nbinom1(link="log"),
                      priors = prior_setup)


# snags -------------------------------------------------------------------

snagdat.wide <- plotveg %>% select(avian_point, BA, CapSevC, Caples_Severity, SnagsPH, SnagsPHLess20.3, SnagsPH20.3to40.6, SnagsPH40.6to61.0, SnagsPH61.0to78.7, SnagsPHMore78.7) 
snagdat.wide$CapSevC <- factor(snagdat.wide$CapSevC, levels=c("Unburned", "Low", "Mod", "High"))

snag2 <- snagdat.wide %>% mutate(SmSnag = SnagsPHLess20.3, MedSnag = SnagsPH20.3to40.6 + SnagsPH40.6to61.0, LgSnag = SnagsPH61.0to78.7 + SnagsPHMore78.7, TotalSnags=SnagsPH) %>% select(avian_point, BA, CapSevC, Caples_Severity, TotalSnags, SmSnag, MedSnag, LgSnag) %>% pivot_longer(5:8, names_to = "SizeClass", values_to = "SnagPH_size") %>% filter(SizeClass != "TotalSnags")

snag2$SizeClass <- factor(snag2$SizeClass, levels=c("TotalSnags", "SmSnag", "MedSnag", "LgSnag"))
snagwide <- snag2 %>% pivot_wider(names_from = SizeClass, values_from = SnagPH_size)


smSnag.mod <- glmmTMB(round(SmSnag) ~ BA * CapSevC + (1 | avian_point), 
                      data = snagwide, 
                      family = nbinom1(link="log"),
                      priors = prior_setup)


summary(smSnag.mod) # much more stable

medSnag.mod <- glmmTMB(round(MedSnag) ~ BA * CapSevC + (1 | avian_point), 
                       data = snagwide, 
                       family = nbinom1(link="log"),
                       priors = prior_setup)
summary(medSnag.mod)

lgSnag.mod <- glmmTMB(round(LgSnag) ~ BA * CapSevC + (1 | avian_point),
                      data = snagwide, 
                      family = nbinom1(link="log"),
                      priors = prior_setup)
summary(smSnag.mod)
summary(medSnag.mod)
summary(lgSnag.mod)


# canopy cover, shrubs, CWD ------------------------------------------------------------

cancov.mod <- glmmTMB(data=plotveg, TotTreeP ~ BA*CapSevC + (1|avian_point), family = ordbeta(link = "logit"))
summary(cancov.mod)

plotveg$TotLiveShrubP <- plotveg$TotLiveShrubC/100
shrub.mod <- glmmTMB(TotLiveShrubP ~ BA*CapSevC + (1|avian_point), data=plotveg, family = ordbeta(link = "logit"))
summary(shrub.mod)

# distribution for models = Tweedie (accommodates non-integer continuous variables that cannot go below 0)
# citation: Smyth, G. K., & Verbyla, A. P. (1999). Adjusted likelihood methods for modelling dispersion in generalized linear models. Environmetrics, 10(6), 695-709.
cwd.mod <- glmmTMB(CWDvol_ha_all ~ BA*CapSevC + (1|avian_point), data=plotveg, tweedie(link = "log"))
summary(cwd.mod)

smTree.pred <- ggpredict(smTree.mod, terms = c("CapSevC", "BA"))
medTree.pred <- ggpredict(medTree.mod, terms = c("CapSevC", "BA"))
lgTree.pred <- ggpredict(lgTree.mod, terms = c("CapSevC", "BA"))

smSnag.pred <- ggpredict(smSnag.mod, terms = c("CapSevC", "BA"))
medSnag.pred <- ggpredict(medSnag.mod, terms = c("CapSevC", "BA"))
lgSnag.pred <- ggpredict(lgSnag.mod, terms = c("CapSevC", "BA"))

cc.pred <- ggpredict(cancov.mod, terms = c("CapSevC", "BA"), bias_correction = T)
shrub.pred <- ggpredict(shrub.mod, terms = c("CapSevC", "BA"))
cwd.pred <- ggpredict(cwd.mod, terms = c("CapSevC", "BA"))


# PLOTS -------------------------------------------------------------------

# tree plots --------------------------------------------------------------

summary(smTree.mod) # print these to obtain p values for interactions

smTree.plot <- 
  ggplot() +
  geom_jitter(data = treewide, aes(x = CapSevC, y = SmTree, fill = CapSevC, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = smTree.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = smTree.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 750, label = c("ns", "*", "*", "*"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -69.6), label = c("p = 0.283", "p = 0.001", "p < 0.001", "p < 0.001")) +
  labs(y="Stems/ha", title = "a) Small Trees (DBH >7.6-20.3cm)") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 

summary(medTree.mod)
medTree.plot <- 
  ggplot() +
  geom_jitter(data = treewide, aes(x = CapSevC, y = MedTree, fill = CapSevC, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = medTree.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = medTree.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 625, label = c("ns", "ns", "*", "*"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -48.8), label = c("p = 0.805", "p = 0.368", "p = 0.053", "p < 0.001")) +
  labs(y="Stems/ha", title = "c) Medium Trees (DBH >20.3-61cm)") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 

summary(lgTree.mod)
lgTree.plot <- 
  ggplot() +
  geom_jitter(data = treewide, aes(x = CapSevC, y = LgTree, fill = CapSevC, group=BA), shape=21, color="black", alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = lgTree.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = lgTree.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 190, label = c("ns", "ns", "ns", "ns"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -13.6), label = c("p = 0.856", "p = 0.960", "p = 0.556", "p = 0.305")) +
  labs(y="Stems/ha", title = "e) Large Trees (DBH >61cm)") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 


smTree.plot
medTree.plot
lgTree.plot


# snag plots --------------------------------------------------------------


summary(smSnag.mod) # print these to obtain p values for interactions

smSnag.plot <- 
ggplot() +
  geom_jitter(data = snagwide, aes(x = CapSevC, y = SmSnag, fill = CapSevC, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = smSnag.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = smSnag.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 450, label = c("ns", "*", "*", "ns"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -40), label = c("p = 0.368", "p = 0.049", "p = 0.018", "p = 0.189")) +
  labs(y="Stems/ha", title = "b) Small Snags") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 

summary(medSnag.mod)
medSnag.plot <- 
  ggplot() +
  geom_jitter(data = snagwide, aes(x = CapSevC, y = MedSnag, fill = CapSevC, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = medSnag.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = medSnag.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 280, label = c("ns", "ns", "ns", "*"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -40), label = c("p = 0.429", "p = 0.229", "p = 0.126", "p = 0.008")) +
  labs(y="Stems/ha", title = "d) Medium Snags") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 

summary(lgSnag.mod)
lgSnag.plot <- 
  ggplot() +
  geom_jitter(data = snagwide, aes(x = CapSevC, y = LgSnag, fill = CapSevC, group=BA), shape=21, color="black", alpha=0.5,
              position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.5, dodge.width = 0.6)) +
  geom_point(data = lgSnag.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = lgSnag.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 80, label = c("ns", "ns", "ns", "ns"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -8), label = c("p = 0.624", "p = 0.206", "p = 0.784", "p = 0.288")) +
  labs(y="Stems/ha", title = "f) Large Snags") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) 

medSnag.plot
smSnag.plot
lgSnag.plot


# cover plots -------------------------------------------------------------

summary(cancov.mod) # print these to obtain p values for interactions

ccPlot <- 
  ggplot() +
  geom_point(data = plotveg, aes(x = CapSevC, y = TotTreeP, fill = CapSevC, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = cc.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = cc.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 0.8, label = c("*", "*", "ns", "*"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -0.08), label = c("p < 0.001", "0.041", "p = 0.824", "p < 0.001")) +
  labs(y="", title = "g) Total Canopy Cover (%)") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol) #+
#  scale_y_continuous(limits=c(-0.08,1))

summary(shrub.mod)

shrubPlot <- 
  ggplot() +
  geom_point(data = plotveg, aes(x = CapSevC, y = TotLiveShrubP, fill = CapSevC, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = shrub.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = shrub.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 0.7, label = c("ns", "ns", "*", "ns"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -0.06), label = c("p = 0.178", "p = 0.254", "p = 0.004", "p = 0.423")) +
  labs(y="", title = "h) Total Shrub Cover (%)") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)# +
 # scale_y_continuous(limits=c(0,0.75))

summary(cwd.mod)
cwdPlot <- 
  ggplot() +
  caples_theme +
  geom_point(data = plotveg, aes(x = CapSevC, y = CWDvol_ha_all, fill = CapSevC, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = cwd.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = cwd.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 850, label = c("ns", "*", "*", "*"),
               tip.length = 0.01) +
  # geom_text(aes(x=c("Unburned", "Low", "Mod", "High"), y = -80), label = c("0.129", "0.014", "0.009", "0.024"), size = 2) +
  labs(y="", title = "i) CWD Volume (m³/ha)") +   # the values are cubic metres per hectare
  guides(color="none", fill="none") +
  scale_fill_manual(values=sevCol) +
  scale_y_continuous(limits=c(0,1400))   #  y-lim increased


# combine plots -----------------------------------------------------------
treesall <- ggarrange(smTree.plot, medTree.plot, lgTree.plot,
                      nrow = 3, common.legend = T,
                      legend = "none")
sall <- ggarrange(smSnag.plot, medSnag.plot, lgSnag.plot,
                  nrow=3, common.legend = T,
                  legend = "none")

trees_snags <- ggarrange(treesall, sall,
                         ncol=2, common.legend = T)

ccPlot
shrubs_cwd <- ggarrange(shrubPlot, cwdPlot, ncol = 2)

allTrees <- ggarrange(trees_snags, ccPlot, ncol=1, heights=c(2,.7))

allPlot <- ggarrange(allTrees, shrubs_cwd, ncol=1, heights=c(4,1,1))
allPlot
ggsave("output/figures/Fig_2_AllPlotLevel_Veg_20261201.tif", plot = allPlot,
       width=18, height=22, units="cm", dpi=600, compression = "lzw")


# MODEL DIAGNOSTICS -------------------------------------------------------

# summary tables
tabS1 <- tab_model(smTree.mod, medTree.mod, lgTree.mod, 
          dv.labels = c("Small Trees", "Medium Trees", "Large Trees"), transform = NULL,
          show.se = T,
          show.ci=F,
          show.aic = F,
          show.dev = T,
          show.r2 = T,
          title = "Table S1. BACI model output assessing the effect of fire severity (CBI class) on tree cover (stems/ha) of three size classes. Outputs are on the link scale. A significant interaction effect (BA[after]*CBI[i]) indicates a significant difference in that tree size class before and after fire for CBI severity class i. See Figure 2 and main text for size class definitions.")
writeLines(tabS1$page.complete, "output/tables/Table_S1_Forest_Structure_Trees.html")

tabS2 <- tab_model(smSnag.mod, medSnag.mod, lgSnag.mod, 
          dv.labels = c("Small Snags", "Medium Snags", "Large Snags"), 
         transform = NULL, 
          show.se = T,
          show.ci=F,
          show.aic = F,
          show.dev = T,
          show.r2 = T,
          title = "Table S2. BACI model output assessing the effect of fire severity (CBI class) on snag counts (stems/ha) of three size classes. Outputs are on the link scale. A significant interaction effect (BA[after]*CBI[i]) indicates a significant difference in that tree size class before and after fire for CBI severity class i. See Figure 2 and main text for size class definitions.")
writeLines(tabS2$page.complete, "output/tables/Table_S2_Forest_Structure_Snags.html")

tabS3 <- tab_model(cancov.mod, shrub.mod, cwd.mod, 
          dv.labels = c("Canopy Cover", "Shrub Cover", "CWD"), transform=NULL,
          show.se = T,
          show.ci=F,
          show.aic = F,
          show.dev = F,
          show.r2 = T,
          title = "Table S3. BACI model output assessing the effect of fire severity (CBI class) on cover of trees, shrubs, and volume of coarse woody debris (CWD). Outputs are on the link scale. A significant interaction effect (BA[after]*CBI[i]) indicates a significant difference in that tree size class before and after fire for CBI severity class i. See Figure 2 and main text for size class definitions.")
writeLines(tabS3$page.complete, "output/tables/Table_S3_Forest_Structure_Covers.html")

# change summaries --------------------------------------------------------
em_means <- emmeans(shrub.mod, ~ BA | CapSevC, type = "response")
change_summary <- data.frame(em_means) %>%
  # Select only the columns we need to avoid confusion
  select(CapSevC, BA, response, SE) %>%
  # Move 'B' and 'A' into their own columns
  pivot_wider(names_from = BA, values_from = c(response, SE)) %>%
  # Calculate the changes
  mutate(
    # Absolute Change (Percentage Points)
    abs_change_pts = (`response_Post-Caples` - `response_Pre-Caples`) * 100,
    rel_pct_change = ((`response_Post-Caples` - `response_Pre-Caples`) / `response_Pre-Caples`) * 100,
    
    # Propagated Error (Approximate SE for the difference)
    diff_se = sqrt(`SE_Post-Caples`^2 + `SE_Pre-Caples`^2) * 100
  )
