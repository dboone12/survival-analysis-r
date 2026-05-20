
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


# read in the data set ----------------------------------------------------
burn <- read.csv("~/Desktop/Coursework/EPIB 653/HW's/hw8/burn1.csv")
skim(burn)


# 8.9 a -------------------------------------------------------------------
#burn <- burn %>% rename()

cox_z1 <- coxph(Surv(time, infection) ~ z1, data = burn, ties = "breslow")

summary(cox_z1)

#at the 0.05 level, we fail to reject the null hypothesis and conclude there is insufficient evidence that the time to staph infection differs between disinfectant groups.

#at 0.1 level there is marginal significance, suggesting a possible difference. 


# 8.9 b -------------------------------------------------------------------

cox_z1_z4 <- coxph(Surv(time, infection) ~ z1 + z4, data = burn, ties = "breslow")

summary(cox_z1_z4)

#the z1 p value in the second model that holds z4 as a constant is less significant than the z1 model alone p value, this suggests that as the burn size increases the treatment is less effective. neither p value was significant but the effect is worth mentioning. 


# 8.9 c -------------------------------------------------------------------
cox_z1_z2_z3_z4_z11 <- coxph(Surv(time, infection) ~ z1 + z2 + z3 + z4 + as.factor(z11), data = burn, ties = "breslow")

summary(cox_z1_z2_z3_z4_z11)

#the z1 p value is now significant. meaning that there is enough evidence to reject the null hypothesis that the time to infection distributions are the same when these covariates are included in the model. we can learn from this that these additional variables were acting as confounders, controlling for them reveals the true treatment effect better. 


# 8.9 d -------------------------------------------------------------------
cox_z1_z2 <- coxph(Surv(time, infection) ~ z1 + z2, data = burn, ties = "breslow")
summary(cox_z1_z2)

cox_z1_z3 <- coxph(Surv(time, infection) ~ z1 + z3, data = burn, ties = "breslow")
summary(cox_z1_z3)

cox_z1_z4 <- coxph(Surv(time, infection) ~ z1 + z4, data = burn, ties = "breslow")
summary(cox_z1_z4)

cox_z1_z11 <- coxph(Surv(time, infection) ~ z1 + as.factor(z11), data = burn, ties = "breslow")
summary(cox_z1_z11)

#need to use the overall p value for z11 since it has multiple levels

anova(cox_z1, cox_z1_z11)

#z2 p value 0.0966
#z3 p value 0.0327
#z4 p value 0.3143
#z11 p value 0.05429

#z3 is the most significant, so the full model becomes z1 + z3 then we evaluate each p value

cox_z1_z3_z2 <- coxph(Surv(time, infection) ~ z1 + z3 + z2, data = burn, ties = "breslow")
summary(cox_z1_z3_z2)

cox_z1_z3_z4 <- coxph(Surv(time, infection) ~ z1 + z3 + z4, data = burn, ties = "breslow")
summary(cox_z1_z3_z4)

cox_z1_z3_z11 <- coxph(Surv(time, infection) ~ z1 + z3 + as.factor(z11), data = burn, ties = "breslow")
anova(cox_z1_z3, cox_z1_z3_z11)

#z2 p value 0.1050
#z4 p value 0.5144
#z11 p value 0.04728

#the next most significant covariate is z11

#the full model now has z11

cox_z1_z3_z11_z2 <- coxph(Surv(time, infection) ~ z1+ z3 + as.factor(z11) + z2, data = burn, ties = "breslow")
summary(cox_z1_z3_z11_z2)

cox_z1_z3_z11_z4 <- coxph(Surv(time, infection) ~ z1+ z3 + as.factor(z11) + z4, data = burn, ties = "breslow")
summary(cox_z1_z3_z11_z4)

#z2 p value 0.1642
#z4 p value 0.4269
#neither p value is significant, z2 is close. the final model therefore includes: z1, z3, z11

summary(cox_z1_z3_z11)
#z1 p value 0.0437
#there is enough evidence to reject the null hypothesis that the distribution times are the same at 0.05 level, z1 only becomes significant when adjusting for race and type of burn, these covariates were acting as confounders and were masking the true effect. 


# plots for burn1 ---------------------------------------------------------
View(burn)
km_burn <- survfit(Surv(time, infection) ~ z1, data = burn)

burn_km_plot <- ggsurvplot(km_burn, data = burn,
                           pval = TRUE,
                           conf.int = TRUE,
                           risk.table = TRUE,
                           ggtheme = theme_minimal(), palette = c("#0072B2", "#D55E00"), title = "Time to Stah Infection by Treatment Group")

burn_km_plot

#PH plot
#Schoenfeld resioduals for PH assumption
ph_test <- cox.zph(cox_z1_z3_z11)
ph_test

ggcoxzph(ph_test)

#the Schoenfeld residual test for z11 is marginally significant suggesting that the PH assumption could be violated for this variable. The plot for z11 illustrates several outliers early. 

#stratified cox model to remove z11 effect
cox_burn_strata <- coxph(Surv(time, infection) ~ z1 + z3 + strata(z11), 
                         data = burn, 
                         ties = "breslow")

cox_burn_strata
#z1 is no longer significant when z11 is given its own baseline hazard, suggesting that there is interaction between z1 and z11. how z11 is modeled effects the significance of treatment

#the next step would be to test an interaction between z1 and z11