# 03_results_continuous_baci.R: paper figures and tables from the fitted model.
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))

# create directory structure for outputs
for (d in c("figures", "tables", "models", "log")) dir.create(file.path("output", d), recursive = TRUE, showWarnings = FALSE)   # a fresh copy has no output/
if (!interactive()) pdf(NULL)   # under Rscript, plots printed to screen would otherwise be written to Rplots.pdf in the package root


# Libraries ---------------------------------------------------------------

library(ggridges)
library(tidyverse)
library(ggpubr)
library(sjPlot)
library(nlme)
library(emmeans)
library(glmmTMB)
library(ggeffects)
library(DHARMa)
library(broom.mixed)
library(flextable)
library(officer)
library(reshape2)   # melt(); was only available when 02 or 06 had run in the same session


# Load data ---------------------------------------------------------------
source("src/01_load_inputs.R")
# Quick test: run `QUICK_TEST <- TRUE` before sourcing to read the test_ model object written by 02 in its quick test.
# Figures and tables are then written with a test_ prefix; they are not the paper's results.
QUICK_TEST <- exists("QUICK_TEST") && isTRUE(QUICK_TEST)
OUT_TAG <- if (QUICK_TEST) "test_" else ""
load(paste0("output/models/", OUT_TAG, "Continuous_BACI_Output.RData"))

tb <- as.data.frame(Continuous_BACI$summary)   # all rows; how many depends on which parameters are saved
tb$overlap0 <- as.factor(tb$overlap0)
# Select summary rows by parameter name, not by position: positions shift with sevPred length and the monitored set.
# jagsUI flattens arrays column-major, so for par[i, k] the first index (species) varies fastest.
par_rows <- function(p) tb[rownames(tb) == p | startsWith(rownames(tb), paste0(p, "[")), , drop = FALSE]

nrow(Continuous_BACI$summary)

# MCMC chains -------------------------------------------------------------

# plot(Continuous_BACI, parameter = "b0")   # interactive traceplot

# sd.eps ------------------------------------------------------------------

# the sd on site-level effects 

sd.eps <- par_rows("sd.eps")
ggplot(sd.eps, aes(x = reorder(spp, -mean), y = mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkred", size = 0.8) +
  geom_pointrange(aes(ymin = `2.5%`, ymax = `97.5%`), color = "steelblue", size = 0.4) +
  labs(x = "species", 
       y = "sd",
       title = "standard deviation of site-level random effect") +
  #  coord_flip() + # Makes 50 names easily readable on the vertical axis
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle=90))

# alpha0 (det prob) -------------------------------------------------------

alpha0 <- par_rows("a0")
alpha0$spp <- spp

alpha0$`5%` <- apply(Continuous_BACI$sims.list$a0, 2, quantile, prob = 0.05)
alpha0$`95%` <- apply(Continuous_BACI$sims.list$a0, 2, quantile, prob = 0.95)
alpha0$`10%` <- apply(Continuous_BACI$sims.list$a0, 2, quantile, prob = 0.10)
alpha0$`90%` <- apply(Continuous_BACI$sims.list$a0, 2, quantile, prob = 0.90)

alpha0$mean_p  <- plogis(alpha0$mean)
alpha0$lower_p <- plogis(alpha0$`2.5%`)
alpha0$upper_p <- plogis(alpha0$`97.5%`)

ggplot(alpha0, aes(x = reorder(spp, -mean_p), y = mean_p)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkred", size = 0.8) +
  geom_pointrange(aes(ymin = lower_p, ymax = upper_p), color = "steelblue", size = 0.4) +
  labs(x = "species", 
       y = "detection probability intercept (logit-scale)",
       title = "species' detection probability") +
  #  coord_flip() + # Makes 50 names easily readable on the vertical axis
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle=90))

# beta0 -------------------------------------------------------------------

beta0 <- par_rows("b0")
# hist(beta0$n.eff, breaks=54)   # interactive diagnostic

beta0$spp <- spp
beta0$`5%` <- apply(Continuous_BACI$sims.list$b0, 2, quantile, prob = 0.05)
beta0$`95%` <- apply(Continuous_BACI$sims.list$b0, 2, quantile, prob = 0.95)
beta0$`10%` <- apply(Continuous_BACI$sims.list$b0, 2, quantile, prob = 0.10)
beta0$`90%` <- apply(Continuous_BACI$sims.list$b0, 2, quantile, prob = 0.90)


ggplot(beta0) +
  geom_point(aes(x=reorder(spp, mean), y=mean)) +
  geom_errorbar(aes(x = reorder(spp, mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, mean), ymin = `10%`, ymax = `90%`)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  labs(x="bird species", y="baseline occupancy") +
  coord_flip()


# bBACI  ------------------------------------------------------------------


fire.fx <- par_rows("bBACI")
fire.fx$spp <- spp

fire.fx$`5%` <- apply(Continuous_BACI$sims.list$bBACI, 2, quantile, prob = 0.05)
fire.fx$`95%` <- apply(Continuous_BACI$sims.list$bBACI, 2, quantile, prob = 0.95)
fire.fx$`10%` <- apply(Continuous_BACI$sims.list$bBACI, 2, quantile, prob = 0.10)
fire.fx$`90%` <- apply(Continuous_BACI$sims.list$bBACI, 2, quantile, prob = 0.90)

# add functional guilds
guilds <- read_csv("input/CaplesGuildsRevised.csv")
guilds <- guilds %>% filter(birdCode_fk %in% spp)

fire.fx <- fire.fx %>% left_join(guilds, by=c("spp"="birdCode_fk"))

# create a dataframe that categorizes by strong and marginal effects
bBACI_classification <- fire.fx %>%
  rename(bBACI_LCI_95 = `2.5%`, bBACI_UCI_95 = `97.5%`, bBACI_LCI_80 = `10%`, bBACI_UCI_80 = `90%`) %>% # Ensure 95% CIs are named
  mutate(BACI_Group = case_when(
    bBACI_LCI_95 > 0 ~ "+++ (95% BCI)",
    bBACI_UCI_95 < 0 ~ "--- (95% BCI)",
    bBACI_LCI_80 > 0 ~ "+ (80% BCI)",
    bBACI_UCI_80 < 0 ~ "- (80% BCI)",
    TRUE ~ "Neutral"
  ),
  BACI_Group = factor(BACI_Group, levels = c(
    "+++ (95% BCI)", 
    "+ (80% BCI)", 
    "Neutral",
    "- (80% BCI)",
    "--- (95% BCI)"
  ))
  )  %>%
  dplyr::select(spp, family, nest_loc_edit, fora_sub_1, BACI_Group)

fire.fx <- fire.fx %>% left_join(bBACI_classification)

fire_cols <- c("#D55E00", "#FFB000", "#999999", "#55BBEE", "#0077BB")

#function to bold specific strings
bold_specific <- function(judgestring, applystring) {
  ifelse(judgestring != "Neutral", paste0("bold(", applystring, ")"), applystring)
}

bBACI_classification$spp_label <- bold_specific(bBACI_classification$BACI_Group, bBACI_classification$spp)

# plot for comparison with categorical BACI
comp_plot_mine <-
ggplot(fire.fx) +
  geom_point(aes(x=reorder(spp, -mean), y=mean, color=BACI_Group)) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, color=BACI_Group, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  scale_color_manual(values = fire_cols) +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
  #  legend.position = "none",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  guides(linetype="none") +
  labs(x="bird species", y="bBACI (2-way interaction)", title = "Continuous BACI") +
  coord_flip()
saveRDS(comp_plot_mine, paste0("output/models/", OUT_TAG, "comp_plot_mine.rds"))   # continuous-model panel of Figure S2, read by 07


f2 <- fire.fx %>% filter(nest_loc_edit !="Cliff", nest_loc_edit!="Bank") %>%
  mutate(nest_loc_edit=factor(nest_loc_edit, levels=c("Upper Canopy", "Lower Canopy", "Cavity1", "Cavity2", "Shrub", "Ground")))
f2$overlap0 <- factor(f2$overlap0)
#f2$evidence <- ifelse(f2$`10%` > 0 | f2$`90%` < 0, "effect", "no effect")

firenest <- ggplot(f2) +
 # geom_rect(data = nest_cols, fill="white",# aes(fill = nest_loc_edit),
  #          xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) + #, alpha = 0.3) +
  geom_point(aes(x = reorder(spp, -mean), y = mean, color=BACI_Group)) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4, color=BACI_Group)) +
  geom_linerange(size = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +
  geom_hline(yintercept = 0) +
  labs(y = "estimate of BACI parameter", x = "species code", title="Nesting Guilds", color="Response to \nburn severity") +   # two lines, as in the foraging panel, so the shared legend fits
  scale_color_manual(values = fire_cols) +
  scale_linetype_manual(values=c("0"=1,"1"=2)) +
  facet_grid(rows = vars(nest_loc_edit), scales = "free_y", space= "free_y") +
  theme_pubclean() +
  theme(panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black")) +
  guides(linetype="none") +
   # legend.position = "none") +
  #  scale_linetype_manual(values=c("0"=1,"1"=2)) +
  coord_flip()
firenest

f3 <- fire.fx %>% filter(fora_sub_1 != "Water") %>% 
  mutate(fora_sub_1=factor(fora_sub_1, levels = c("Air", "Bark", "Foliage", "Ground"))) 

f3$evidence <- ifelse(f3$`10%` > 0 | f3$`90%` < 0, "effect", "no effect")

fireforage <- ggplot(f3) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, color=BACI_Group, width=0.5)) +
  geom_linerange(size = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +
  geom_point(aes(x = reorder(spp, -mean), y = mean, color=BACI_Group)) +
  geom_hline(yintercept = 0) +
  labs(y = "estimate of BACI parameter", x = "species code", title="Foraging Guilds", color="Response to \nburn severity") +
  scale_color_manual(values = fire_cols) +
  scale_linetype_manual(values=c("0"=1,"1"=2)) +
  facet_grid(rows = vars(fora_sub_1), scales = "free_y", space= "free_y") +
  theme_pubclean() +
  theme(axis.title.y=element_blank(),
        panel.border = element_rect(fill = NA),
        strip.background =element_rect(fill = NA,colour = "black")) +
      #  legend.position = "none") +
  guides(linetype="none") +
  coord_flip()

forg <- f3 %>% left_join(bBACI_classification) %>% group_by(fora_sub_1)  %>% summarise(nspec = n_distinct(spp), strongpos = n_distinct(spp[BACI_Group=="+++ (95% BCI)"]), weakpos = n_distinct(spp[BACI_Group=="+ (80% BCI)"]), weakneg = n_distinct(spp[BACI_Group=="- (80% BCI)"]), strongneg = n_distinct(spp[BACI_Group=="--- (95% BCI)"]), neutral= n_distinct(spp[BACI_Group=="Neutral"])) %>% dplyr::rename(guild=fora_sub_1) %>% mutate(guild=as.character(guild))
forg$guildtype <- "Foraging"

nest <- f3 %>% left_join(bBACI_classification) %>% group_by(nest_loc_edit) %>% summarise(nspec = n_distinct(spp), strongpos = n_distinct(spp[BACI_Group=="+++ (95% BCI)"]), weakpos = n_distinct(spp[BACI_Group=="+ (80% BCI)"]), weakneg = n_distinct(spp[BACI_Group=="- (80% BCI)"]), strongneg = n_distinct(spp[BACI_Group=="--- (95% BCI)"]), neutral= n_distinct(spp[BACI_Group=="Neutral"])) %>% dplyr::rename(guild=nest_loc_edit)
nest$guildtype <- "Nesting"

guildtab <- rbind(forg, nest) %>% select(guildtype, guild, nspec, strongpos, weakpos, neutral, weakneg, strongneg) %>% arrange(guildtype)
write.table(guildtab, sep = ",", file=paste0("output/tables/", OUT_TAG, "MSOM_BACI_guildtable_9580.csv"))

ggsave(plot = fireforage, filename = paste0("output/figures/", OUT_TAG, "fire_foragingguild_20260515.png"),width = 6, height = 7, units = "in", dpi = 300)

#ggsave(plot = firenest, filename = "output/figures/fire_nestingguild_20241108.png",width = 6, height = 7, units = "in", dpi = 300)
baciboth <- ggarrange(firenest, fireforage, ncol=2, common.legend = T, legend = "bottom")

ggsave(plot=baciboth, filename = paste0("output/figures/", OUT_TAG, "Fig_5_BACI_functionalguilds_20260710.tif"), 
       width = 18, height = 22, units = "cm", dpi = 600, compression = "lzw")

# Before-After ------------------------------------------------------------


before.after <- par_rows("bSeasonBA")
before.after$spp <- spp

before.after$`5%` <- apply(Continuous_BACI$sims.list$bSeasonBA, 2, quantile, prob = 0.05)
before.after$`95%` <- apply(Continuous_BACI$sims.list$bSeasonBA, 2, quantile, prob = 0.95)
before.after$`10%` <- apply(Continuous_BACI$sims.list$bSeasonBA, 2, quantile, prob = 0.10)
before.after$`90%` <- apply(Continuous_BACI$sims.list$bSeasonBA, 2, quantile, prob = 0.90)


ggplot(before.after) +
  geom_point(aes(x=reorder(spp, mean), y=mean)) +
  geom_errorbar(aes(x = reorder(spp, mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, mean), ymin = `10%`, ymax = `90%`)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  labs(x="bird species", y="Before-After")

# really looks like a completely uninformative parameter

# SiteTreat (Continuous) -------------------------------------------

site.treat2 <- par_rows("bSev")
site.treat2$spp <- spp

site.treat2$`5%` <- apply(Continuous_BACI$sims.list$bSev, 2, quantile, prob = 0.05)
site.treat2$`95%` <- apply(Continuous_BACI$sims.list$bSev, 2, quantile, prob = 0.95)
site.treat2$`10%` <- apply(Continuous_BACI$sims.list$bSev, 2, quantile, prob = 0.10)
site.treat2$`90%` <- apply(Continuous_BACI$sims.list$bSev, 2, quantile, prob = 0.90)

site.treat2 %>% filter(overlap0==0) %>%
ggplot() +
  geom_point(aes(x=reorder(spp, -mean), y=mean)) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  labs(x="bird species", y="Control-Impact")

# it looks like some species' occupancies were higher at locations that ended up being controls, and others were higher at locations that ended up burning 
# 

# Before and After predicted occupancy ------------------------------------

psi.before <- par_rows("psi_Before")
psi.before$spp <- rep(spp, times = n_distinct(data$sevPred))


psi.after <- par_rows("psi_After")
psi.after$spp <- rep(spp, times = n_distinct(data$sevPred))

psi.before$Period <- "Before"
psi.after$Period <- "After"

psi.before$Severity <- rep(data$sevPred, each = data$nspec)
psi.after$Severity <- rep(data$sevPred, each = data$nspec)


psi.before <- left_join(psi.before, bBACI_classification)
psi.after <- left_join(psi.after, bBACI_classification)

fire.fx.means <- fire.fx %>% select(spp, sevmean = mean)

psi.before <- left_join(psi.before, fire.fx.means)
psi.after <- left_join(psi.after, fire.fx.means)


psi.ba <- bind_rows(psi.before, psi.after) 
psi.ba$Period <- factor(psi.ba$Period, levels=c("Before", "After"))
# data-deficient species?
dd.spp <- unique(psi.ba$spp[psi.ba$n.eff<400])
lowdet.spp <- unique(psi.ba$spp[plogis(alpha0$mean) < 0.1])

allspp_sevcurves <- 
  ggplot(psi.ba, aes(x = Severity, y = mean, group = Period)) +
  geom_vline(xintercept = c(0.1,1.25,2.25), linetype = "dashed", color = "gray80") +
  geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`, fill = Period), 
              alpha = 0.5) +
  geom_line(aes(color = Period, linetype = Period), linewidth = 1) +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Burn Severity (CBI)", breaks = c(0.1,1.25,2.25)) +
  scale_color_manual(values = c("Before" = "darkgreen", "After" = "black")) + 
  scale_fill_manual(values = c("Before" = "darkgreen", "After" = "gray30")) +
  scale_linetype_manual(values = c("Before" = "dashed", "After" = "solid")) +
  labs(color = "Time Period", fill = "Time Period") +
  facet_wrap(~reorder(spp_label, as.numeric(BACI_Group), FUN = min), labeller = label_parsed, ncol=6) +
  theme_pubclean() +
  theme(legend.position = NULL,
        strip.background = element_rect(fill = "white", colour = "black"))

ggsave(plot = allspp_sevcurves, filename = paste0("output/figures/", OUT_TAG, "AllSpecies_PredictedOccupancySeverity_20260710.tif"),
       width=18, height = 22, units="cm", dpi=600, compression = "lzw")

ba.negs <- 
  ggplot() + 
  geom_vline(xintercept = c(0.1,1.25,2.25), linetype = "dashed", color = "gray80") +
  geom_ribbon(data = psi.before[!psi.before$spp %in% lowdet.spp & psi.before$BACI_Group=="--- (95% BCI)" | psi.before$BACI_Group=="- (80% BCI)",], 
              aes(x = Severity, ymin = `2.5%`, ymax = `97.5%`), fill = "gray50", alpha = 0.5) +
  geom_line(data = psi.before[!psi.before$spp %in% lowdet.spp & psi.before$BACI_Group=="--- (95% BCI)" | psi.before$BACI_Group=="- (80% BCI)",], 
            aes(x = Severity, y = mean), linetype = "dashed", linewidth = 1) +
  geom_ribbon(data = psi.after[!psi.after$spp %in% lowdet.spp & psi.after$BACI_Group=="--- (95% BCI)" | psi.after$BACI_Group=="- (80% BCI)",], 
              aes(x = Severity, ymin = `2.5%`, ymax = `97.5%`, fill = BACI_Group), alpha = 0.5) +
  geom_line(data = psi.after[!psi.after$spp %in% lowdet.spp & psi.after$BACI_Group=="--- (95% BCI)" | psi.after$BACI_Group=="- (80% BCI)",], 
            aes(x = Severity, y = mean, color = BACI_Group), linewidth = 1) +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Burn Severity (CBI)", breaks = c(0.1,1.25,2.25)) +
  scale_color_manual(values = c("#55BBEE", "#0077BB")) + 
  scale_fill_manual(values = c("#55BBEE", "#0077BB")) +
  scale_linetype_manual(values = c("Before" = "dashed", "After" = "solid")) +
  labs(title = "Bird species negatively associated with burn severity", fill = "estimate of BACI parameter", color="estimate of BACI parameter") +
  facet_wrap(~reorder(spp, -sevmean), ncol=5) +
  theme_pubclean() +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "white", colour = "black")) +
  guides(linetype="none")

ba.pos <- 
ggplot() + 
  geom_vline(xintercept = c(0.1,1.25,2.25), linetype = "dashed", color = "gray80") +
  geom_ribbon(data = psi.before[!psi.before$spp %in% lowdet.spp & psi.before$BACI_Group=="+++ (95% BCI)" | psi.before$BACI_Group=="+ (80% BCI)",], 
              aes(x = Severity, ymin = `2.5%`, ymax = `97.5%`), fill = "gray50", alpha = 0.5) +
  geom_line(data = psi.before[!psi.before$spp %in% lowdet.spp & psi.before$BACI_Group=="+++ (95% BCI)" | psi.before$BACI_Group=="+ (80% BCI)",], 
            aes(x = Severity, y = mean), linetype = "dashed", linewidth = 1) +
  geom_ribbon(data = psi.after[!psi.after$spp %in% lowdet.spp & psi.after$BACI_Group=="+++ (95% BCI)" | psi.after$BACI_Group=="+ (80% BCI)",], 
              aes(x = Severity, ymin = `2.5%`, ymax = `97.5%`, fill = BACI_Group), alpha = 0.5) +
  geom_line(data = psi.after[!psi.after$spp %in% lowdet.spp & psi.after$BACI_Group=="+++ (95% BCI)" | psi.after$BACI_Group=="+ (80% BCI)",], 
            aes(x = Severity, y = mean, color = BACI_Group), linewidth = 1) +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Burn Severity (CBI)", breaks = c(0.1,1.25,2.25)) +
  scale_color_manual(values = c("#D55E00", "#FFB000")) + 
  scale_fill_manual(values = c("#D55E00", "#FFB000")) +
  scale_linetype_manual(values = c("Before" = "dashed", "After" = "solid")) +
  labs(title = "Bird species positively associated with burn severity", fill = "estimate of BACI parameter", color="estimate of BACI parameter") +
  facet_wrap(~reorder(spp, -sevmean),ncol=5) +
  theme_pubclean() +
  theme(legend.position = "bottom", axis.title.x = element_blank(), 
        strip.background = element_rect(fill = "white", colour = "black")) +
  guides(linetype="none")


resilient <- 
psi.ba %>% filter(spp == "ANHU" | spp == "STJA" | spp =="MOCH" | spp =="BHGR" | spp == "ORJU") %>% 
  ggplot() + 
  geom_vline(xintercept = c(0.1,1.25,2.25), linetype = "dashed", color = "gray80") +
  geom_ribbon(aes(x = Severity, ymin = `2.5%`, ymax = `97.5%`, fill = Period), 
              alpha = 0.5) +
  geom_line(aes(x = Severity, y = mean, group = Period, color = Period, linetype = Period), linewidth = 1) +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Burn Severity (CBI)", breaks = c(0.1,1.25,2.25)) +
  scale_color_manual(values = c("Before" = "darkgreen", "After" = "black")) + 
  scale_fill_manual(values = c("Before" = "darkgreen", "After" = "gray30")) +
  scale_linetype_manual(values = c("Before" = "dashed", "After" = "solid")) +
  labs(title = "neutral to severity", color = "Time Period", fill = "Time Period") +
  facet_wrap(~reorder(spp, as.numeric(BACI_Group), FUN = min), ncol=5) +
  theme_pubclean() +
  theme(legend.position = "bottom", axis.title.x = element_blank(),
        strip.background = element_rect(fill = "white", colour = "black")) +
  guides(linetype="none")

posneg <- 
ggarrange(ba.pos, ba.negs, ncol=1, heights = c(1.3,1))
ggsave(plot = posneg, file=paste0("output/figures/", OUT_TAG, "Fig_6_sevcurves_posneg80_only_BACIcolors.png"), width = 6, height = 7, units = "in")


#unburned only
ggplot(psi.ba[psi.ba$BACI_Group!="Neutral" & psi.ba$Severity==0,], aes(x = Period, y = mean)) +
  geom_errorbar(aes(ymin = `2.5%`, ymax = `97.5%`, color = Period), width=0.2) +
  geom_point() +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_color_manual(values = c("Before" = "#4477AA", "After" = "#CC6677")) + 
  labs(color = "Time Period", fill = "Time Period") +
  facet_wrap(~ spp, ncol = 5) +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "gray90"),
        panel.grid.minor = element_blank())

prefer_highsev95 <-
ggplot(psi.ba[psi.ba$BACI_Group=="+++ (95% BCI)" ,], aes(x = Severity, y = mean, group = Period)) +
  geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`, fill = Period), 
              alpha = 0.2, 
              color = NA) +
  geom_line(aes(color = Period), linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Fire Severity") +
  scale_color_manual(values = c("Before" = "gray50", "After" = "darkorange")) + 
  scale_fill_manual(values = c("Before" = "gray50", "After" = "darkorange")) +
  labs(title = "Positively responding to fire severity", color = "Time Period", fill = "Time Period") +
  facet_wrap(~ spp, ncol = 5) +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "gray90"),
        panel.grid.minor = element_blank())

prefer_unb <- 
ggplot(psi.ba[psi.ba$BACI_Group=="--- (95% BCI)" | psi.ba$BACI_Group=="- (80% BCI)",], aes(x = Severity, y = mean, group = Period)) +
  geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`, fill = Period), 
              alpha = 0.2, 
              color = NA) +
  geom_line(aes(color = Period), linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  scale_y_continuous(name = "Predicted Occupancy Probability (ψ)", limits = c(0, 1)) +
  scale_x_continuous(name = "Fire Severity") +
  scale_color_manual(values = c("Before" = "darkgreen", "After" = "darkorange")) + 
  scale_fill_manual(values = c("Before" = "darkgreen", "After" = "darkorange")) +
  labs(title = "negatively responding to fire severity", color = "Time Period", fill = "Time Period") +
  facet_wrap(~ spp, ncol = 5) +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "gray90"),
        panel.grid.minor = element_blank())


# delta_psi ---------------------------------------------------------------
# first in unburned plots
# control change is the first element of "delta_change", which is the difference in predicted occupancy after - before at each predicted value of severity
delta.control <- par_rows("Control_Change")
delta.control$spp <- spp

delta.control$`10%` <- apply(Continuous_BACI$sims.list$Control_Change, 2, quantile, prob = 0.10)   # for the 80% bars of Figure S4
delta.control$`90%` <- apply(Continuous_BACI$sims.list$Control_Change, 2, quantile, prob = 0.90)

delta.control <- left_join(delta.control, bBACI_classification)

# Figure S4
control_change_plot <-
delta.control %>% filter(overlap0==0) %>%
ggplot() +
  geom_point(aes(x=reorder(spp, mean), y=mean, color=BACI_Group)) +
  geom_errorbar(aes(x = reorder(spp, mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4, color=BACI_Group)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +   # 80% interval
  geom_hline(yintercept = 0) +
  scale_color_manual(values = setNames(fire_cols, levels(delta.control$BACI_Group))) +   # colours matched to response classes by name
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "bottom",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  guides(linetype="none") +
  labs(x="species code", y=expression("\u0394(\u03C8) in unburned areas"), color="Burn Severity \nRelationship")
ggsave(plot = control_change_plot, filename = paste0("output/figures/", OUT_TAG, "Fig_S4_ControlChange_UnburnedOccupancy.png"), width = 18, height = 12, units = "cm", dpi = 600)   # Figure S4


delta.psi <- par_rows("Delta_psi")
delta.psi$spp <- rep(spp, times = n_distinct(data$sevPred))
delta.psi$Severity <- rep(data$sevPred, each = data$nspec)
delta.psi <- left_join(delta.psi, bBACI_classification)

ggplot(delta.psi[delta.psi$BACI_Group!="Neutral",], aes(x = Severity, y = mean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`, fill=BACI_Group), 
              alpha = 0.2) +
  geom_line(aes(color=BACI_Group),linewidth = 1) +
  scale_y_continuous(name = "CHANGE in Predicted Occupancy Probability (ψ)") +
  scale_x_continuous(name = "Fire Severity") +
  scale_color_manual(values = c("#90005D", "#EA99C0", "#94C96E", "#315D00")) +
  scale_fill_manual(values = c("#90005D", "#EA99C0", "#94C96E", "#315D00")) +
  labs(title = "Response to fire severity") +
  facet_wrap(~reorder(spp, as.numeric(BACI_Group), FUN = min), ncol = 4) +
  theme_bw() +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "gray90"),
        panel.grid.minor = element_blank())

# NOcc --------------------------------------------------------------------
#tb[16645,]
Annual_NOcc <- par_rows("NOcc_z")
Annual_NOcc$spp <- rep(spp, times=4)
Annual_NOcc$year <- rep(c(2018, 2019, 2020, 2021), each=data$nspec)


Annual_NOcc$`5%` <- c(apply(Continuous_BACI$sims.list$NOcc_z, c(2,3), quantile, prob = 0.05))
Annual_NOcc$`95%` <- c(apply(Continuous_BACI$sims.list$NOcc_z, c(2,3), quantile, prob = 0.95))
Annual_NOcc$`10%` <- c(apply(Continuous_BACI$sims.list$NOcc_z, c(2,3), quantile, prob = 0.10))
Annual_NOcc$`90%` <- c(apply(Continuous_BACI$sims.list$NOcc_z, c(2,3), quantile, prob = 0.90))

nocc2 <- left_join(Annual_NOcc, bBACI_classification)

nocc_plot <- 
nocc2 %>% 
ggplot() +
  geom_errorbar(aes(x=year, ymin=`2.5%`, ymax=`97.5%`, color=BACI_Group, group=spp), width = 0.4) +
  geom_line(aes(x=year, y=mean, group=spp, color=BACI_Group)) +
  geom_linerange(aes(x=year, ymin=`10%`, ymax=`90%`, color= BACI_Group, group=spp), size=2) +
  geom_point(aes(x=year, y= mean), size=1) +
  theme_pubclean() + 
  labs(x="year", y="finite-sample psi", color="BACI effect") +
  scale_color_manual(values = fire_cols) +
 # scale_colour_gradient2(low = "darkblue", midpoint=0, mid="darkgrey", high = "darkorange") +
  facet_wrap(~reorder(spp, as.numeric(BACI_Group), FUN = min), ncol=6) +
  theme(legend.position = "bottom",
        #  legend.spacing = unit(0, 'cm'),
        legend.direction = "horizontal",
        axis.text.x = element_text(angle = 50, hjust = .7),
        strip.text = element_text(color = "black", face = "bold"),
        strip.background = element_rect(color="black", fill="white")) +
  guides(color = guide_legend(nrow = 2))

ggsave(plot = nocc_plot, filename = paste0("output/figures/", OUT_TAG, "Fig_S3_AllSpecies_NOcc_byYear_20260723.png"),
       width=18, height = 22, units="cm", dpi=600)


# change in occupancy
delta_NOcc <- par_rows("Delta_Nocc_Avg")

delta_NOcc$spp <- spp

delta_NOcc$`5%` <- apply(Continuous_BACI$sims.list$Delta_Nocc_Avg, 2, quantile, prob = 0.05)
delta_NOcc$`95%` <- apply(Continuous_BACI$sims.list$Delta_Nocc_Avg, 2, quantile, prob = 0.95)
delta_NOcc$`10%` <- apply(Continuous_BACI$sims.list$Delta_Nocc_Avg, 2, quantile, prob = 0.10)
delta_NOcc$`90%` <- apply(Continuous_BACI$sims.list$Delta_Nocc_Avg, 2, quantile, prob = 0.90)

delta_NOcc <- left_join(delta_NOcc, bBACI_classification)

# high-confidence predictions

delta_nocc_plot <-
ggplot(delta_NOcc[delta_NOcc$`10%` > 0 | delta_NOcc$`90%` < 0,]) +
  geom_point(aes(x=reorder(spp, mean), y=mean, color=BACI_Group)) +
  geom_errorbar(aes(x = reorder(spp, mean), ymin = `2.5%`, ymax = `97.5%`, color=BACI_Group, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "bottom",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  guides(linetype="none") +
  scale_color_manual(values = fire_cols) +
  labs(x="species code", y=expression("\u0394 NOcc posterior mean +/- 95% (80%) BCI"), color="Response to \nBurn Severity")

ggsave(plot = delta_nocc_plot, filename = paste0("output/figures/", OUT_TAG, "Fig_7_DeltaNOcc_BCI80_20260710.tif"),
       width=18, height = 12, units="cm", dpi=600, compression = "lzw")

# all predictions
ggplot(delta_NOcc) +
  geom_point(aes(x=reorder(spp, mean), y=mean)) +
  geom_errorbar(aes(x = reorder(spp, mean), ymin = `2.5%`, ymax = `97.5%`, linetype=overlap0, width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, mean), ymin = `5%`, ymax = `95%`)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(#axis.title.x=element_blank(),
    panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
    legend.position = "none",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  labs(x="bird species", y="Change in Finite-Sample Occupancy after Caples Fire") 


# Richness ----------------------------------------------------------------

Annual_PointRich <- par_rows("NSite")
Annual_PointRich$point <- rep(rownames(data$y), times = 4)
Annual_PointRich$year <- rep(c(2018, 2019, 2020, 2021), each=data$nsite)

Annual_PointRich$`5%` <- c(apply(Continuous_BACI$sims.list$NSite, c(2,3), quantile, prob = 0.05))
Annual_PointRich$`95%` <- c(apply(Continuous_BACI$sims.list$NSite, c(2,3), quantile, prob = 0.95))
Annual_PointRich$`10%` <- c(apply(Continuous_BACI$sims.list$NSite, c(2,3), quantile, prob = 0.10))
Annual_PointRich$`90%` <- c(apply(Continuous_BACI$sims.list$NSite, c(2,3), quantile, prob = 0.90))

Annual_PointRich$CBIbin <- rep(as.factor(data$CBIbin),4)
Annual_PointRich$CBI <- rep(data$CBI,4)
Annual_PointRich$Burned <- ifelse(Annual_PointRich$CBIbin=="0", "0", "1")
Annual_PointRich$BA <- ifelse(Annual_PointRich$year==2018 | Annual_PointRich$year==2019, "0", "1")

rich <- Annual_PointRich # summary table

rich_array <- Continuous_BACI$sims.list$NSite # extract posterior samples

# 2. Create vectors of your actual labels
# Replace these with your actual site names and years
my_sites <- as.numeric(rownames(data$y)) 
my_years <- 2018:2021 

#make sure dims match the specifications in the JAGS code (iteration then site then year)
dimnames(rich_array) <- list(Dim1=NULL, Dim2=my_sites, Dim3=my_years)

richness_summary <- melt(Continuous_BACI$sims.list$NSite)

rich_summ  <- richness_summary %>%
  mutate(point = my_sites[Var2], year = my_years[Var3]) %>%
# Var1 is each MCMC iteration
  rename(Iteration = Var1, value = value)

# consistent with rich above
rich_point <- rich_summ %>%
  mutate(Year_Label = as.numeric(as.character(year))) %>% 
  group_by(point, year) %>%
  summarise(
    Mean = mean(value),
    Median = median(value),
    Lower_95 = quantile(value, 0.025),
    Upper_95 = quantile(value, 0.975),
    .groups = 'drop') %>% left_join(cbis, by=c("point"="avian_point")) %>% 
  mutate(period = ifelse(year <= 2019, "Pre", "Post")) 


rich_point$burnclass <- NA

rich_point %>% filter(year=="2018") %>% group_by(CBIbin) %>% summarise(n=n())

rich_point$burnclass[rich_point$CBIbin==1] <- "Unburned (n=36)"
rich_point$burnclass[rich_point$CBIbin==2] <- "Low (n=29)"
rich_point$burnclass[rich_point$CBIbin==3] <- "Mod (n=12)"
rich_point$burnclass[rich_point$CBIbin==4] <- "High (n=4)"

rich_point$burnclass <- factor(rich_point$burnclass, levels = c("Unburned (n=36)", "Low (n=29)", "Mod (n=12)", "High (n=4)"))


# by severity only 
#sevCol <- c("darkgreen", "#F0E442", "#E69F00", "#D55E00")
sevCol <- c("#80b280", "#80ff80", "#fdff80", "#ff8080")

cbi_rich_plot <- 
  ggplot(rich_point) +
  geom_point(aes(x = as.numeric(year), y = Mean, color = burnclass)) +
  geom_line(aes(x = as.numeric(year), y = Mean, group=point, color = burnclass)) +
  geom_linerange( aes(x = as.numeric(year), ymin = Lower_95, ymax = Upper_95, color = burnclass)) +
  geom_vline(aes(xintercept =2019.5), linetype=2)  +
  geom_boxplot(aes(x=as.numeric(year), y = Mean, group=year), color="black", alpha=0.4) +
  facet_wrap(~burnclass, ncol=2, nrow = 2) +
  labs(y = "per-point species richness", x = "year", title = "a) Point-level bird species richness", color = "CBI") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 50, hjust=1),
        strip.background =element_rect(fill = "white"),
        legend.position = "bottom") +
  scale_x_continuous(breaks = c(2018, 2019, 2020, 2021)) +
  scale_color_manual(values=sevCol) +
  guides(color = guide_legend(nrow = 2))

yearsummary <- rich %>% group_by(year) %>% summarize(groupmean = mean(mean), median = median(mean), groupsd = sd(mean), groupse = groupsd/sqrt(n()))

richBAplot <- ggplot() +
  geom_density_ridges(data = rich, jittered_points = TRUE,
                      position = position_points_jitter(width = 0.05, height = 0),
                      point_shape = '|', point_size = 3, point_alpha = 1, alpha = 0.7,
                      aes(x = mean, y = year, group=year, alpha=0.6, fill = BA, scale=2)) +
  geom_text(data = yearsummary, aes(x = groupmean, y = year+0.8, label = round(groupmean,1)) ) +
  geom_text(data = yearsummary, aes(x = 30, y = year+0.2, label = year)) +
  theme_classic() + 
  scale_fill_manual(values=c("darkgreen", "gray50"), labels = c("before", "after")) +
#  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0.01, 0.1)) +
  theme(legend.position = "bottom") +
  labs(x = "per-point richness", y="year", fill = "Time Period", title="b) Study-level bird species richness") +
  guides(size = "none")

bothrich <- ggarrange(cbi_rich_plot, richBAplot,
                      ncol=2, common.legend = F, legend = "bottom")

ggsave(plot = bothrich, filename = paste0("output/figures/", OUT_TAG, "Fig_4_BirdRichnessFig_20260714.tif"), width = 18, height = 12, units = "cm", dpi = 600, compression = "lzw")

ggsave(plot = bothrich, filename = paste0("output/figures/", OUT_TAG, "Fig_4_BirdRichnessFig_20260714_PNG.png"), width = 18, height = 12, units = "cm", dpi = 300)

# differenced posteriors for richness -------------------------------------
# rich_summ: per-iteration point richness draws in long form (iteration x point x year), from NSite[j, t].
NSite_sims <- Continuous_BACI$sims.list$NSite                       # iterations x nsite x nyear
dimnames(NSite_sims) <- list(seq_len(dim(NSite_sims)[1]), rownames(data$y), c(2018, 2019, 2020, 2021))   # iteration index must be named, or as.data.frame.table labels it A, B, C ...
rich_summ <- as.data.frame.table(NSite_sims, responseName = "value", stringsAsFactors = FALSE)
names(rich_summ)[1:3] <- c("Iteration", "point", "year")
rich_summ$Iteration <- as.integer(rich_summ$Iteration)
rich_summ$point <- as.numeric(rich_summ$point)
rich_summ$year  <- as.integer(rich_summ$year)

baci_diffs <- rich_summ %>%
  left_join(cbis, by = c("point"="avian_point")) %>% 
  mutate(Period = case_when(year %in% c(2018, 2019) ~ "Before", year %in% c(2020, 2021) ~ "After")) %>%
  group_by(Iteration, point, CBIbin, Period) %>%
  summarise(mean_richness = mean(value), .groups = "drop") %>%
  pivot_wider(names_from = Period, values_from = mean_richness) %>%
  mutate(delta = After - Before)

# group data by POINT to compute the posterior probability that the point increased in richness
point_impact <- baci_diffs %>%
  group_by(CBIbin, point) %>% 
  summarise(avg_delta = mean(delta), 
            median_delta = median(delta),
            lower_ci = quantile(delta, 0.025),
            upper_ci = quantile(delta, 0.975),
            prob_increase = mean(delta > 0) ) 

# how many points showed a probable increase in richness?
bin_summary <- baci_diffs %>%
  group_by(CBIbin) %>%
  summarise(avg_delta = mean(delta), 
            median_delta = median(delta),
            lower_ci = quantile(delta, 0.025),
            upper_ci = quantile(delta, 0.975),
            prob_increase = mean(delta > 0) ) 


site_prb <- baci_diffs %>% 
  group_by(CBIbin, point) %>%
  summarise(Prob_Increase = mean(delta > 0),.groups = "drop") %>%
  mutate(Did_Increase = if_else(Prob_Increase >= 0.95, 1, 0))

bin_proportion_summary <- site_prb %>%
  group_by(CBIbin) %>%
  summarize(
    Total_Sites_In_Bin = n(),
    Sites_That_Increased = sum(Did_Increase),
    # The final proportion
    Prop_Sites_Increased = mean(Did_Increase),
    # Expressed as a percentage for easier reading
    Pct_Sites_Increased = mean(Did_Increase) * 100,
    .groups = "drop"
  )

print(bin_proportion_summary)

# Table 3: one row per CBI class
severity_impact <- bin_summary %>%
  left_join(bin_proportion_summary, by = "CBIbin") %>%
  transmute(`CBI class` = CBIbin, `Number of points` = Total_Sites_In_Bin,
            `Mean change in richness` = round(avg_delta, 2),
            `2.5% quantile` = lower_ci, `97.5% quantile` = upper_ci,
            `Posterior probability of increase` = round(prob_increase, 3),
            `Proportion of points increasing` = round(Prop_Sites_Increased, 3))
print(severity_impact)
write.csv(severity_impact, paste0("output/tables/", OUT_TAG, "Table_3_richness_shift_by_CBI.csv"), row.names = FALSE)
save_as_docx(flextable(severity_impact), path = paste0("output/tables/", OUT_TAG, "Table_3_DiffPosteriorRichness_Jul14.docx"))

# Table 2 --------------------------------------------------------------------


AOUcodes <- read.csv("input/IBP-AOS-list25-66supp.csv")   # read.csv: the IBP file has ragged rows (missing trailing commas); read_csv warns

#nocc %>% filter(Rhat > 1.01) # all but CHSP, SOGR, and AMDI in 1 year have Rhat > 1.01... pretty good
nocc2 <- Annual_NOcc %>% left_join(AOUcodes, by=c("spp"="SPEC")) %>% 
  dplyr::select(-SP, -CONF, -SPEC6, -CONF6) %>% 
  left_join(guilds, by=c("spp"="birdCode_fk")) %>% 
  #  filter(nest_loc_edit !="Cliff", nest_loc_edit!="Bank") %>%
  transform(nest_loc_edit=factor(nest_loc_edit, levels=c("Upper Canopy", "Lower Canopy", "Cavity1", "Cavity2", "Shrub", "Ground")))
nocc2$BA <- ifelse(nocc2$year==2018 | nocc2$year==2019, "Before", "After")

# Table 2: points per species per year (any distance, flyovers excluded), from input/species_points_by_year.csv.
# These counts come from the point-count records, not from the `history` object in the model inputs.
AOS <- read.csv("input/IBP-AOS-list25-66supp.csv")
table1 <- read.csv("input/species_points_by_year.csv", check.names = FALSE) %>%
  left_join(AOS, by = c("birdCode_fk" = "SPEC")) %>%
  dplyr::select(birdCode_fk, COMMONNAME, SCINAME, `2018`, `2019`, `2020`, `2021`)

table1$inMSOM <- ifelse(table1$birdCode_fk %in% spp, 1, 0)

# check for missing species names 
# Codes not in the IBP list (project-specific codes, subspecies, superseded codes): keep as used; list them in README "Species code exceptions".
code_exceptions <- table1$birdCode_fk[is.na(table1$COMMONNAME)]
write.csv(data.frame(birdCode_fk = code_exceptions), "output/log/03_species_code_exceptions.csv", row.names = FALSE)
print(code_exceptions)

# Names for the four codes retired after the 63rd AOS supplement (2022), as printed in Table 2; without this they are NA in the output.
retired <- data.frame(birdCode_fk = c("HOWR", "NOGO", "PSFL", "WAVI"),
                      COMMONNAME  = c("House Wren", "Northern Goshawk", "Pacific-slope Flycatcher", "Warbling Vireo"),
                      SCINAME     = c("Troglodytes aedon", "Accipiter gentilis", "Empidonax difficilis", "Vireo gilvus"))
i <- match(table1$birdCode_fk, retired$birdCode_fk)
table1$COMMONNAME[!is.na(i)] <- retired$COMMONNAME[i[!is.na(i)]]
table1$SCINAME[!is.na(i)]    <- retired$SCINAME[i[!is.na(i)]]

head(bBACI_classification)

bBACI_classification$firecat <- ifelse(bBACI_classification$BACI_Group=="+++ (95% BCI)", "+++", ifelse(bBACI_classification$BACI_Group=="+ (80% BCI)", "+", ifelse(bBACI_classification$BACI_Group=="--- (95% BCI)", "---", ifelse(bBACI_classification$BACI_Group=="- (80% BCI)", "-", ifelse(bBACI_classification$BACI_Group=="Neutral", "o", "n/a")))))


table2 <- left_join(table1, bBACI_classification, by=c("birdCode_fk" = "spp") ) %>% dplyr::select(birdCode_fk, COMMONNAME, SCINAME, `2018`, `2019`, `2020`, `2021`, inMSOM, firecat)
table2$firecat[is.na(table2$firecat)] <- "n/a"
write.csv(table2, paste0("output/tables/", OUT_TAG, "Table_2_species_points_by_year.csv"), row.names = FALSE)

# table of effects [ extraneous; not a paper product ]

summary.df <- alpha0 %>% select(aou4 = spp, a0_est = mean, a0_lower = `2.5%`, a0_upper = `97.5%`, alpha0_overlap = overlap0)

# before-after
summary.df$ba_est <- before.after$mean
summary.df$ba_lower = before.after$`2.5%`
summary.df$ba_upper <- before.after$`97.5%`
summary.df$ba_overlap = before.after$overlap0

# site-treat (here, prefire severity)
summary.df$ci_est <- site.treat2$mean
summary.df$ci_lower = site.treat2$`2.5%`
summary.df$ci_upper <- site.treat2$`97.5%`
summary.df$ci_overlap = site.treat2$overlap0

# "interaction term"
summary.df$baci_est <- fire.fx$mean
summary.df$baci_lower = fire.fx$`2.5%`
summary.df$baci_upper <- fire.fx$`97.5%`
summary.df$baci_overlap = fire.fx$overlap0



write.csv(summary.df, paste0("output/tables/", OUT_TAG, "TrueBACI_Jul20_summarytab.csv"))

# A full run clears any files left by the quick test (names starting with test_).
if (!QUICK_TEST) unlink(list.files("output", pattern = "^test_", recursive = TRUE, full.names = TRUE))
