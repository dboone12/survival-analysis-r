# Load in environment -----------------------------------------------------
library(tidymodels)
library(survival)
library(survminer)
library(ggplot2)
library(skimr)
library(car)
library(naniar)
library(DataExplorer)
library(GGally)
library(janitor)
library(ggridges)
library(forcats)

BNCT <- read.csv("~/Desktop/Coursework/EPIB 653/HW's/hw8/BNCT.csv")

skim(BNCT)

View(BNCT)


# BNCT model --------------------------------------------------------------
BNCT$group2 <- ifelse(BNCT$group == 2, 1, 0)

BNCT$group3 <- ifelse(BNCT$group == 3, 1, 0)

cox_BNCT <- coxph(Surv(time, indicator) ~ group2 + group3 + tt(group2) + tt(group3), tt = function(x, t, ...) x * log(t), data = BNCT, ties = "breslow")
summary(cox_BNCT)

#group 2 p value 0.215
#group 3 p value 0.140
# tt group 2 p value 0.232
# tt group 3 p value 0.145

Anova(cox_BNCT)
#tt group2 p value 0.2319
#tt group 3 p value 0.1448

#the p values are not significant, there is not enough evidence to reject the null hypothesis that the proportional hazard assumption has been violated. 



# BNCT plots --------------------------------------------------------------
km_BNCT <- survfit(Surv(time, indicator) ~ group, data = BNCT)

BNCT_km_plot <- ggsurvplot(km_BNCT, data = BNCT,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           ggtheme = theme_minimal(), palette = c("#0072B2", "#D55E00", "#009E73"))


BNCT_km_plot

#PH model without tt and plot
BNCT_clean <- BNCT[, c("time", "indicator", "group")]
BNCT_clean$group <- as.factor(BNCT_clean$group)

cox_BNCT_forest <- coxph(Surv(time, indicator) ~ group, 
                         data = BNCT_clean, 
                         ties = "breslow")

ggforest(cox_BNCT_forest, data = BNCT_clean)
