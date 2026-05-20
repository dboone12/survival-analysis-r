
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

tongue <- read.csv("~/Desktop/Coursework/EPIB 653/HW's/hw8/tongue.csv")
skim(tongue)
View(tongue)


# 9.1 a -------------------------------------------------------------------

cox_tongue <- coxph(Surv(time, indicator) ~ group + tt(group), tt = function(x, t, ...) x * log(t), data = tongue, ties = "breslow")

summary(cox_tongue)

#the tt p value is 0.469, the p value is not significant and we do not reject the null hypothesis meaning there is not enough evidence to suggest that the proportional hazard assumption has been violated.


# tongue plots ------------------------------------------------------------

km_tongue <- survfit(Surv(time, indicator) ~ group, data = tongue)

tongue_km_plot <- ggsurvplot(km_tongue, data = tongue,
                             pval = TRUE,
                             conf.int = TRUE,
                             risk.table = TRUE,
                             ggtheme = theme_minimal(), palette = c("#0072B2", "#D55E00"))

tongue_km_plot