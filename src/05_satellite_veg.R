# 05_satellite_veg.R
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
        panel.background = element_rect(fill="white"),
        strip.text = element_text(size = 10),
        plot.title = element_text(size=12))
# glms with BACI structure to test before/after for each CBI clas
# plots for each variable
wide <- read_csv("input/satellite_veg_tidy_for_analysis.csv")
wideTree <- read_csv("input/satellite_veg_lgtree_tidy_for_analysis.csv")
head(wide)

wide$CBI <- factor(ifelse(wide$CBI==1, "Unburned", 
                               ifelse(wide$CBI==2, "Low", 
                                      ifelse(wide$CBI==3, "Mod", "High"))), levels = c("Unburned", "Low", "Mod", "High")) 


wideTree$CBI <- factor(ifelse(wideTree$CBI==1, "Unburned", 
                                   ifelse(wideTree$CBI==2, "Low", 
                                          ifelse(wideTree$CBI==3, "Mod", "High"))), levels = c("Unburned", "Low", "Mod", "High")) 

# wide$CBI <- factor(wide$CBI, ordered = T)   # off, so Tables S4 and S5 show Low/Mod/High terms (an ordered factor gives linear/quadratic/cubic)
# wideTree$CBI <- factor(wideTree$CBI, ordered = T)   # off, as the line above

wide$BA <- factor(wide$BA, levels=c("before", "after"))
wideTree$BA <- factor(wideTree$BA, levels=c("before", "after"))
# model code
wide$CoverP <- wide$CanopyCover/100
wideTree$LargeTreeP <- wideTree$LargeTree/100
#COVER

summary(baci.cov.glm.beta <- glmmTMB(CoverP ~ BA*CBI + (1|avian_point), data=wide, family=ordbeta(link="logit")))

# TREE HEIGHT
summary(baci.Ht.glm <- glmmTMB(CanopyHeight ~ BA*CBI + (1|avian_point), data=wide))

# LG TREES
summary(baci.tree.glm <- glmmTMB(LargeTreeP ~  BA*CBI + (1|avian_point), data=wideTree, family = ordbeta()))
# write tables to file
tabS4 <- tab_model(baci.cov.glm.beta, baci.tree.glm, 
          transform = "plogis",
          show.intercept = F,
          string.est = "Odds Ratio",
          string.ci = "95% CI",
          show.se = T,
          show.ci = F,
          show.aic = F,
          show.dev = F, 
          show.r2 = T,
          dv.labels = c("Canopy Cover (%)","Large Trees (%)"),
          title = "Table S4. BACI model output assessing the effect of fire severity (CBI class) on forest structural components Canopy Cover (%) and Large Tree Cover (%). A significant interaction effect (BA[after]*CBI[i]) indicates a significant difference in the forest structural measure before and after fire for CBI class i. Odds Ratios (OR) represent changes in the odds of the response variable changing in response to the treatment: ORs < 1 represent a reduction in the odds that the variable increased.")
writeLines(tabS4$page.complete, "output/tables/Table_S4_SatVeg_CC_LgTree.html")

# ladder fuels and canopy base height
summary(baci.Ladder.glm <- glmmTMB(LadderFuelDensity ~ BA*CBI + (1|avian_point), data=wide))

summary(baci.Base.glm <- glmmTMB(CanopyBaseHeight ~ BA*CBI + (1|avian_point), data=wide))


tabS5 <- tab_model(baci.Ht.glm, baci.Base.glm, baci.Ladder.glm, 
          show.intercept = F,
          show.se = T,
          show.ci = F,
          show.aic = F,
          show.dev = T, 
          show.r2 = T,
          dv.labels = c("Canopy Height (m)", "Canopy Base Height (m)", "Ladder Fuel Density"),
          title = "Table S5. BACI model output assessing the effect of fire severity (CBI class) on Canopy Height (m) and fuels characteristics Canopy Base Height (m) and Ladder Fuel Density. A significant interaction effect (BA[after]*CBI[i]) indicates a significant difference in the forest structural measure before and after fire for CBI class i.")
writeLines(tabS5$page.complete, "output/tables/Table_S5_SatVeg_Ht_BaseHt_Ladder.html")

# PLOTS -------------------------------------------------------------------

# generate predictions

canopy.pred <- ggpredict(baci.cov.glm.beta, terms = c("CBI", "BA"))
height.pred <- ggpredict(baci.Ht.glm, terms = c("CBI", "BA"))
largetree.pred <- ggpredict(baci.tree.glm, terms = c("CBI", "BA"))

baseht.pred <- ggpredict(baci.Base.glm, terms = c("CBI", "BA"))
ladder.pred <- ggpredict(baci.Ladder.glm, terms = c("CBI", "BA"))


summary(baci.cov.glm.beta) # print these to obtain p values for interactions

canopy.pred

canopy.plot <- 
  ggplot() +
  geom_point(data = wide, aes(x = CBI, y = CoverP, fill = CBI, group=BA), shape=21, alpha=0.5,
              position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = canopy.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = canopy.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 0.6, label = c("*", "*", "*", "*"),
               tip.length = 0.01) +
  labs(y="% cover", title = "a) Total Canopy Cover") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)

summary(baci.Ht.glm)
ht.plot <- 
  ggplot() +
  geom_point(data = wide, aes(x = CBI, y = CanopyHeight, fill = CBI, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = height.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = height.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 19, label = c("*", "*", "*", "*"),
               tip.length = 0.01) +
  labs(y="mean height (m)", title = "b) Canopy Height") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)

summary(baci.tree.glm)
ltree.plot <- 
  ggplot() +
  geom_point(data = wideTree, aes(x = CBI, y = LargeTreeP, fill = CBI, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = largetree.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = largetree.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 0.5, label = c("*", "*", "*", "*"),
               tip.length = 0.01) +
  labs(y="% cover", title = "c) Large Tree Cover") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)

summary(baci.Base.glm)
baseht.plot <- 
  ggplot() +
  geom_point(data = wide, aes(x = CBI, y = CanopyBaseHeight, fill = CBI, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = baseht.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = baseht.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 3.5, label = c("*", "*", "*", "*"),
               tip.length = 0.01) +
  labs(y="mean height (m)", title = "d) Canopy Base Height") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)

summary(baci.Ladder.glm)

ladder.plot <- 
  ggplot() +
  geom_point(data = wide, aes(x = CBI, y = LadderFuelDensity, fill = CBI, group=BA), shape=21, alpha=0.5,
             position = position_jitterdodge(jitter.height = 0, dodge.width = 0.6)) +
  geom_point(data = ladder.pred, aes(x = x, y = predicted, group = group), 
             size = 2, position = position_dodge(width = 0.6)) +
  geom_errorbar(data = ladder.pred,  aes(x = x, ymin = conf.low, ymax = conf.high, group = group), 
                width = 0.2, position = position_dodge(width = 0.6)) +
  geom_bracket(xmin = c("Unburned", "Low", "Mod", "High"), xmax = c("Unburned", "Low", "Mod", "High"),
               y.position = 22, label = c("*", "*", "*", "*"),
               tip.length = 0.01) +
  labs(y="ladder fuel density (%)", title = "e) Ladder Fuel Density") +
  guides(color="none", fill="none") +
  caples_theme +
  scale_fill_manual(values=sevCol)

sat4 <- ggarrange(ht.plot, ltree.plot, baseht.plot, ladder.plot, ncol=2, nrow=2)

allsat <- ggarrange(canopy.plot, sat4, nrow=2, heights = c(1,2))
allsat

ggsave(plot=allsat, "output/figures/Fig_3_AllSat_Veg_20261201.tif", 
       width=18, height=22, units="cm", dpi=600, compression = "lzw")


# change summaries --------------------------------------------------------



em_means <- emmeans(baci.tree.glm, ~ BA | CBI, type = "response")
change_summary <- data.frame(em_means) %>%
  # Select only the columns we need to avoid confusion
  select(CBI, BA, response, SE) %>%
  # Move 'B' and 'A' into their own columns
  pivot_wider(names_from = BA, values_from = c(response, SE)) %>%
  # Calculate the changes
  mutate(abs_change_pts = (`response_after` - `response_before`) * 100, 
         rel_pct_change = ((`response_after` - `response_before`) / `response_before`) * 100,
    # Propagated Error (Approximate SE for the difference)
    diff_se = sqrt(`SE_after`^2 + `SE_before`^2) * 100
  )

# for meter variables
em_means <- emmeans(baci.Ladder.glm, ~ BA | CBI, type = "response")
change_summary <- data.frame(em_means) %>%
  # Select only the columns we need to avoid confusion
  select(CBI, BA, emmean, SE) %>%
  # Move 'B' and 'A' into their own columns
  pivot_wider(names_from = BA, values_from = c(emmean, SE)) %>%
  # Calculate the changes
  mutate(abs_change = (`emmean_after` - `emmean_before`),
         rel_change = ((`emmean_after` - `emmean_before`) / `emmean_before`) *100
  )

