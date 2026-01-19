################################################################################
###             Preliminary TUMmesa2 analysis for GfÖ conference             ###
################################################################################

# read in biomass data:
dat_bm <- readr::read_tsv("TUMmesa2_ShootBiomass_Pot.txt", col_types = "nfffffffffnnn")

lm1 <- glmmTMB(data = dat_bm, bm~Aprop*flood*drought*poll+(1|PotID))
summary(lm1)

res.lm1 <- simulateResiduals(lm1)
plot(res.lm1)
testDispersion(res.lm1)
testUniformity(res.lm1)
testQuantiles(res.lm1)


ggplot(data = dat_bm, aes(x = drought, y = (bm), fill = flood))+
  geom_boxplot()+
  scale_fill_manual(values =c( "khaki3", "lightskyblue3"), labels = flood.labs)+
  facet_wrap(~poll, labeller = as_labeller(poll.labs))+
  theme_bw()+
  scale_x_discrete(name = "Drought")+
  theme(legend.justification.top = "left", legend.position = c(0.9,0.91),
        legend.title = element_blank(), legend.text = element_text(size = 11),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 11, color = "black"))+
  labs(y = expression(paste("Aboveground Biomass (g)")))

ggplot(data = dat_bm, aes(y = bm, x = Aprop, color = poll))+
  geom_point()+
  geom_smooth(method = "lm")
emmeans(lm1, pairwise~drought*poll)


################################################################################
###                         Greenhouse Experiment 2024                       ###
###                 Second season of TUMmesa Experiment 2023                 ###
###               First try for analysis, data exploration etc.              ###
################################################################################


# -------------------------------------------------------------------------
# Step 0: Prepare session (libraries, wd, read in data etc.) --------------
# -------------------------------------------------------------------------

# at session start: ----
# session language settings:
Sys.setenv(LANG="en")

# libraries:
library(tidyverse)     # for better readable code using pipe operators et al.
library(inspectdf)     # for inspection of general parameters of a dataframe
library(janitor)       # for inspection and manipulation of data
library(rstatix)       # for pipe-friendly basic statistical tests
library(viridis)       # for use of viridis color palettes (& creating color maps)
library(ggpubr)        # for adjusting & customizing plots (from ggplot2)
library(multcompView)  # for compact letter display (visualization of pairwise comparisons)
library(car)           # for levene.test etc. (customize base.r statstical tests)
library(emmeans)       # for estimated marginal means (easier 3-way anova & other models)
library(multcomp)      # for simultaneous tests & confidence intervals in different types of lms
library(lme4)          # for linear mixed effects models
library(glmmTMB)       # for generalized linear mixed models (with template model builder)
library(outliers)      # for automated detection of statistical outliers
library(sjPlot)        # for better readable data output?
library(DHARMa)        # for better model critique via residual diagnostics
library(ggeffects)     # for easy plotting of marginal/ conditional effects and predicted values
library(effects)       # for nice and easy plots of effect size
library(gridExtra)     # for arranging multiple plots on one page
library(patchwork)     # for arranging multiple plots automatically in a nice way
library(rcompanion)    # for estimated R squared values of GLMMs

# working directory:
setwd("Y:/Documents/PhD/TUMmesa 2/Data")

# Datasets: ----

dat1 <- readr::read_tsv("TUMmesa2_Group_weight.txt", col_types = "nfffffffffnnnnnnnnnn")

dat2 <- readr::read_tsv("TUMmesa2_Treat_mean.txt", col_types = "nfffffffffnnnn")

# Labels: ----
flood.labs <- c("continuous","flooding")
names(flood.labs) <- c("0","1")
heat.labs <- c("ambient","heat waves")
names(heat.labs) <- c("0","1")
poll.labs <- c("clear","polluted")
names(poll.labs) <- c("0","1")


# -------------------------------------------------------------------------
# Step 1: Data exploration ------------------------------------------------
# -------------------------------------------------------------------------

## 1.1: Outliers ----

# biomass per pot
ggplot(data = dat1, aes(x=treat, y=bm, colour = com))+
  geom_point()+
  ggtitle("biomass per pot~ treatment+ community")
ggplot(data = dat1, aes(x=com, y=bm, colour = treat))+
  geom_point()+
  ggtitle("biomass per pot~ community + treatment")

# biomass per treatment
ggplot(data = dat2, aes(x=treat, y=bmm, colour = com))+
  geom_point()+
  ggtitle("biomass per pot~ treatment+ community")
ggplot(data = dat2, aes(x=com, y=bmm, colour = treat))+
  geom_point()+
  ggtitle("biomass per pot~ community + treatment")

## 1.2: Homogenity of variance (not done yet, will be covered in model validation) ----

## 1.3: Normality (not really expected, group differences are tested) ----

## 1.4: Zero Trouble (will be tested once species/ groups are tested) ----

## 1.5: Collinearity (we don't have that many predictors) ----

## 1.6: Relationships (will be the main part of the analysis, so not here) ----

## 1.7: Interactions (might come into play once we include winter biomass) ----

## 1.8: Independence (not that relevant in our dataset, but check winter biomass) ----

# -------------------------------------------------------------------------
# Step 2: Data analyses ---------------------------------------------------
# -------------------------------------------------------------------------

## 2.0: Biomass per pot ----

### 2.0.1: full model ----

bmp1 <- glmmTMB(data = dat1, bm ~ flood * drought * poll * Aprop + (1|PotID),
                contrasts = list(drought = "contr.treatment", 
                                 flood = "contr.treatment", 
                                 poll = "contr.treatment"))
res.bmp1 <- simulateResiduals(bmp1)
plot(res.bmp1)
testDispersion(res.bmp1)
testUniformity(res.bmp1)
testQuantiles(res.bmp1)
plot_model(bmp1)

Anova(bmp1,type = "3", singular.ok = T)
    # drought, poll, flood:drought, drought:poll, poll:Aprop je *
    # mit PotID same
summary(bmp1)
emmeans(bmp1, pairwise~drought) # p < 0.001, drought +
emmeans(bmp1, pairwise~poll) # p = 0.0043, poll +
emmeans(bmp1, pairwise~flood:drought) # if flood > drought +, if drought > flood +, flood+drough + against control
emmeans(bmp1, pairwise~drought:poll) # control lower than everything else
ggplot(data = dat1, aes(y = bm, x = Aprop, color = poll))+
  geom_point()+
  geom_smooth(method = "lm") # no really obvious interaction



# Visualizations
ggplot(data = dat1, aes(x = drought, y = (bm), fill = flood))+
  geom_boxplot()+
  scale_fill_manual(values =c( "khaki3", "lightskyblue3"), labels = flood.labs)+
  facet_wrap(~poll, labeller = as_labeller(poll.labs))+
  theme_bw()+
  scale_x_discrete(name = "Drought")+
  theme(legend.justification.top = "left", legend.position = c(0.9,0.91),
        legend.title = element_blank(), legend.text = element_text(size = 11),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 11, color = "black"))+
  labs(y = expression(paste("Aboveground Biomass (g)")))

ggplot(data = dat1, aes(x = drought, y = (bm), fill = flood))+
  geom_boxplot()+
  scale_fill_manual(values =c( "khaki3", "lightskyblue3"), labels = flood.labs)+
  theme_bw()+
  scale_x_discrete(name = "Drought")+
  theme(legend.justification.top = "left", legend.position = c(0.1,0.91),
        legend.title = element_blank(), legend.text = element_text(size = 11),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 11, color = "black"))+
  labs(y = expression(paste("Aboveground Biomass (g)")))

ggplot(data = dat1, aes(x = drought, y = (bm), fill = poll))+
  geom_boxplot()+
  scale_fill_manual(values =c( "royalblue2", "salmon2"), labels = poll.labs)+
  theme_bw()+
  scale_x_discrete(name = "Drought")+
  theme(legend.justification.top = "left", legend.position = c(0.1,0.91),
        legend.title = element_blank(), legend.text = element_text(size = 11),
        strip.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 11, color = "black"))+
  labs(y = expression(paste("Aboveground Biomass (g)")))


# Just to try: Individual models per treatments/ community

bmp2 <- glmmTMB(data = dat1, bm ~ flood * drought * poll + (1|PotID) + (1|Aprop),
                contrasts = list(drought = "contr.treatment", 
                                 flood = "contr.treatment", 
                                 poll = "contr.treatment"))
res.bmp2 <- simulateResiduals(bmp2)
plot(res.bmp2)
testDispersion(res.bmp2)
testUniformity(res.bmp2)
testQuantiles(res.bmp2)
plot_model(bmp2)

Anova(bmp2,type = "3", singular.ok = T)
    # stronger results: flood**, flood:drought***, flood:poll***, flood:drought:poll **
summary(bmp2)


ggplot(data = dat1, aes(x=Aprop, y= bm))+
  geom_point()+
  geom_smooth(method = "lm")

bmp3<- glmmTMB(data = dat1, bm~(Aprop) + I(Aprop^2) + (1|treat) + (1|PotID))
Anova(bmp3, type = "3", singular.ok = T)

ggplot(data = dat1, aes(x=Aprop, y= bm))+
  geom_point()+
  geom_smooth(method = "lm")


bmt1 <- lm(data = dat2, bmm ~ flood * drought * poll * Aprop,
                contrasts = list(drought = "contr.treatment", 
                                 flood = "contr.treatment", 
                                 poll = "contr.treatment"))
res.bmt1 <- simulateResiduals(bmp1)
plot(res.bmt1)
testDispersion(res.bmt1)
testUniformity(res.bmt1)
testQuantiles(res.bmt1)
plot_model(bmt1)

Anova(bmt1,type = "3", singular.ok = T)
