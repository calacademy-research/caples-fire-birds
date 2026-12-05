# 07_results_categorical_baci.R
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))
for (d in c("figures", "tables", "models", "log")) dir.create(file.path("output", d), recursive = TRUE, showWarnings = FALSE)   # a fresh copy has no output/
if (!interactive()) pdf(NULL)   # under Rscript, plots printed to screen would otherwise be written to Rplots.pdf in the package root

# Categorical BACI Results

source("src/01_load_inputs.R")   # spp
# Quick test: run `QUICK_TEST <- TRUE` before sourcing to read the test_ model object from 06; figures are written with a test_ prefix.
QUICK_TEST <- exists("QUICK_TEST") && isTRUE(QUICK_TEST)
OUT_TAG <- if (QUICK_TEST) "test_" else ""
load(paste0("output/models/", OUT_TAG, "Categorical_BACI_Output.RData"))

nrow(Cat_BACI$summary)

tb1 <- as.data.frame(Cat_BACI$summary[1:12112,])
# Summary rows are selected by parameter name, not by position (as in 03): positions depend on sevPred length and the monitored set.
par_rows <- function(p) tb1[rownames(tb1) == p | startsWith(rownames(tb1), paste0(p, "[")), , drop = FALSE]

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



# sd.epsilon (site random effects for each species) -----------------------

sd.eps <- par_rows("sd.eps")
sd.eps$spp <- spp

ggplot(sd.eps, aes(x = reorder(spp, -mean), y = mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkred", size = 0.8) +
  geom_pointrange(aes(ymin = `2.5%`, ymax = `97.5%`), color = "steelblue", size = 0.4) +
  labs(x = "species", 
       y = "site-level random effects",
       title = "species-specific values for site-level random effect") +
  #  coord_flip() + # Makes 50 names easily readable on the vertical axis
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle=90))

# they all have significant variance (suggesting lots of spatial heterogeneity not captured by the parameters on psi in my model)

# detection probability (a0) ----------------------------------------------

alpha0 <- par_rows("a0")
alpha0$spp <- spp

alpha0$`5%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.05)
alpha0$`95%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.95)
alpha0$`10%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.10)
alpha0$`90%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.90)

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


# Control - Impact  -------------------------------------------------------

site.treat <- par_rows("bCI")
site.treat$spp <- spp

site.treat$`5%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.05)
site.treat$`95%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.95)
site.treat$`10%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.10)
site.treat$`90%` <- apply(Cat_BACI$sims.list$bCI, 2, quantile, prob = 0.90)

site.treat %>% filter(overlap0==0) %>%
  
ggplot(aes(x = reorder(spp, -mean), y = mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 0.8) +
  geom_pointrange(aes(ymin = `2.5%`, ymax = `97.5%`), color = "steelblue", size = 0.4) +
  labs(x = "species", 
       y = "bCI parameter",
       title = "Control-Impact contrast") +
 # coord_flip() + 
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle=90))


# BACI contrast (bBACI) ---------------------------------------------------

cat_baci <- par_rows("bBACI")
cat_baci$spp <- spp

cat_baci$`5%` <- apply(Cat_BACI$sims.list$bBACI, 2, quantile, prob = 0.05)
cat_baci$`95%` <- apply(Cat_BACI$sims.list$bBACI, 2, quantile, prob = 0.95)
cat_baci$`10%` <- apply(Cat_BACI$sims.list$bBACI, 2, quantile, prob = 0.10)
cat_baci$`90%` <- apply(Cat_BACI$sims.list$bBACI, 2, quantile, prob = 0.90)


# 2. Plot the BACI contrasts
cat_baci_plot <- 
ggplot(cat_baci, aes(x = reorder(spp, -mean), y = mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 0.8) +
  geom_pointrange(aes(ymin = `2.5%`, ymax = `97.5%`), color = "steelblue", size = 0.4) +
  geom_linerange(aes(ymin = `10%`, ymax = `90%`), linewidth=1, color="steelblue") +
  labs(x = "Species", 
       y = "categorical bBACI (logit-scale)",
       title = "Categorical BACI Contrast (BA x CI)") +
  coord_flip() + 
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6))

ggsave(plot = cat_baci_plot, filename = paste0("output/figures/", OUT_TAG, "Fig_S1_CategoricalBACI_CIestimate.tif"), compression = "lzw",
       width=18, height = 22, units="cm", dpi=600)
#ggsave(plot = nocc_plot, filename = "output/figures/AllSpecies_NOcc_byYear.tif",
 #      width=18, height = 22, units="cm", dpi=600)
# SEVERITY

sev <- par_rows("bSev")
sev$spp <- spp

sev$`5%` <- apply(Cat_BACI$sims.list$bSev, 2, quantile, prob = 0.05)
sev$`95%` <- apply(Cat_BACI$sims.list$bSev, 2, quantile, prob = 0.95)
sev$`10%` <- apply(Cat_BACI$sims.list$bSev, 2, quantile, prob = 0.10)
sev$`90%` <- apply(Cat_BACI$sims.list$bSev, 2, quantile, prob = 0.90)
fire_cols <- c("#D55E00", "#FFB000", "#999999", "#55BBEE", "#0077BB")
#fire_cols <- c("#90005D", "#EA99C0", "gray50", "#94C96E", "#315D00")
sev2 <- sev %>% mutate(BACI_Group = case_when(
      `2.5%` > 0 ~ "+++ (95% BCI)",
      `97.5%` < 0 ~ "--- (95% BCI)",
      `10%` > 0 ~ "+ (80% BCI)",
      `90%` < 0 ~ "- (80% BCI)",
      TRUE ~ "Neutral"
    ),
    BACI_Group = factor(BACI_Group, levels = c(
      "+++ (95% BCI)", 
      "+ (80% BCI)", 
      "Neutral",
      "- (80% BCI)",
      "--- (95% BCI)"
    ))
  ) 
comp_plot_rev <-
  ggplot(sev2) +
  geom_point(aes(x=reorder(spp, -mean), y=mean, color=BACI_Group)) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, linetype=as.factor(overlap0), width=0.4, color=BACI_Group)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`, color=BACI_Group)) +
  geom_hline(yintercept = 0) +
  theme_pubclean() +
  theme(panel.border = element_rect(fill = NA),
    strip.background =element_rect(fill = NA,colour = "black"),
   # legend.position = "left",
    axis.text.x = element_text(angle = 75, hjust=1)) +
  guides(linetype="none") +
  scale_color_manual(values = fire_cols) +
  labs(x="bird species", y="bSev (3-way interaction)", title = "Categorical BACI", color="Response to \nFire Severity") +
  coord_flip()

ggplot(sev2, aes(x = reorder(spp, -mean), y = mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.6, size = 0.8) +
  geom_errorbar(aes(x = reorder(spp, -mean), ymin = `2.5%`, ymax = `97.5%`, linetype=as.factor(overlap0), width=0.4)) +
  geom_linerange(linewidth = 1, aes(x = reorder(spp, -mean), ymin = `10%`, ymax = `90%`)) +
  labs(x = "Species", 
       y = "Severity Effect Size (bSev, logit scale)",
       title = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 6, angle = 90)) +
  coord_flip()

sev$spp[sev$mean < 0 & sev$overlap0==0]
sev$spp[sev$mean > 0 & sev$overlap0==0]

sev$spp[sev$mean > 0 & sev$`10%` > 0]
sev$spp[sev$mean < 0 & sev$`90%` < 0]
# using 80% BCI: 7 neg, 11 +
# using 95% BCI: 4 neg, 6 +

comp_plot_mine <- readRDS(paste0("output/models/", OUT_TAG, "comp_plot_mine.rds"))   # continuous-model panel, built and saved by 03
baci_compare_plot2 <-
  ggarrange(comp_plot_rev, comp_plot_mine, common.legend = T, legend = "top")

ggsave(plot = baci_compare_plot2, filename = paste0("output/figures/", OUT_TAG, "Fig_S2_TwoModelComparison_SevParam2.tif"), compression = "lzw",
       width=18, height = 22, units="cm", dpi=600)

# A full run clears any files left by the quick test (names starting with test_).
if (!QUICK_TEST) unlink(list.files("output", pattern = "^test_", recursive = TRUE, full.names = TRUE))
