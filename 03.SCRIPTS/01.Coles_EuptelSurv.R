library(dplyr)
library(lubridate)
library(tidyverse)
library(survival)

data <- read.csv("01.RAWDATA/CleanData.csv")

glimpse(data)
###Note that data have been transformed. Survival analysis
###considers a value of 1 to indicate that an event, i.e., death, occurred. So 1
###here indicates death, and a 0 indicates survival. If a tag had been recorded as dead but
###stems were subsequently observed, the death was deleted and marked as survival instead at
###that previous event.

#making all columns except Tag.Number numeric
data <- data %>%
  mutate_at(vars(2:30), as.numeric)

#remove pots that were empty at planting and never reemerged from analysis
data <- data %>% filter(!Stems0 == 1)

#Adding a status column - whether death was observed or not
data <- data %>% mutate(status = case_when(
  Stems0 == 1 |
  Stems125 == 1 | 
    Stems246 == 1 |
    Stems499 == 1 | 
    Stems573 == 1 | 
    Stems610 == 1  ~ 1, TRUE ~ 0))

#Adding a time of death or censorship column
data <- data %>% mutate(Time = case_when(
  Stems125 == 1 ~ 125, 
  Stems246 == 1 ~ 246,
  Stems499 == 1 ~ 499,
  Stems573 == 1 ~ 573,
  Stems610 == 1 ~ 610,
  Stems678 == 1 ~ 678,
  Stems874 == 1 ~ 874,
  TRUE ~ 874))

#Adding a column for whether plant was observed reproductive at each event
data <- data %>% mutate(Repr1 = case_when(
  Flwrs125 > 0 |
    Fruits125 > 0 ~ "Y", T ~ "N"),
  Repr2 = case_when(
    Flwrs246 > 0|
      Fruits246> 0 ~ "Y", T ~ "N"),
  Repr3 = case_when(
    Flwrs499 > 0 |
    Fruits499 > 0 
  ~ "Y", T ~ "N"),
Repr4 = case_when(
  Flwrs573 > 0|
    Fruits573> 0 ~ "Y", T ~ "N"),
Repr5 = case_when(
  Flwrs610 > 0 |
    Fruits610 > 0 ~ "Y", T ~ "N"),
Repr6 = case_when(
  Flwrs678 > 0|
    Fruits678> 0 ~ "Y", T ~ "N"),
Repr7 = case_when(
  Flwrs874 > 0 |
    Fruits874 > 0 ~ "Y", T ~ "N"))

#code for whether plant was ever observed reproductive at any event
data <- data %>% mutate(Flwr = case_when(
  Repr1 == "Y" |
    Repr2 == "Y" |
    Repr3 == "Y" |
    Repr4 == "Y" |
    Repr5 == "Y" |
    Repr6 == "Y" |
    Repr7 == "Y" ~ "Y", T ~ "N"
))

##########################################################################  
##########################################################################

# Load required packages
library(survminer)
library(ggsurvfit)
library(gtsummary)
library(car)
library(knitr)

#creating the survival object, to be used as a response in models
Surv(data$Time, data$status)

#create survival curves
s1 <- survfit(Surv(Time, status) ~ 1, data = data)
str(s1)

#plotting survival curve
survfit2(Surv(Time, status) ~ 1, data = data) %>% 
  ggsurvfit() +
  labs(
    x = "Time in days",
    y = "Overall survival probability"
  )+ ylim(0, 1)+
  add_confidence_interval()+
  add_risktable()

#estimating percentage that survived to 200 days
summary(survfit(Surv(Time, status) ~ 1, data = data), times = 200) #93%

#estimating percentage that survived to 500 days
summary(survfit(Surv(Time, status) ~ 1, data = data), times = 499) #88%

##Comparing Survival between Groups - Reproductive
survdiff(Surv(Time, status) ~ Flwr, data = data) #reproductive plants less likely 
                                                 #to experience death but no longer 
                                                 #significant after removing empty pots

##Comparing Survival between Groups - Dist
survdiff(Surv(Time, status) ~ Dist, data = data) #no significant difference after removing empty pots

##Comparing Survival between Groups - Slope
survdiff(Surv(Time, status) ~ Sposition, data = data) #significant difference: outplants on steeper slopes 
                                                      #had less mortality than expected 

#Fitting a regression model
# Cox Proportional Hazards regression model
fit1 <- coxph(Surv(Time, status) ~ Sposition, data = data)
print(fit1)
Anova(fit1)

# This first model has the following Warning: 
# In coxph.fit(X, Y, istrat, offset, init, control, weights = weights,  :
# Loglik converged before variable  1,2 ; coefficient may be infinite. 

# Check the coefficient vector to see which variables exploded
coef(fit1)

# Look for massive positive/negative values or huge standard errors
summary(fit1)




fit2 <- coxph(Surv(Time, status) ~ Flwr, data = data) 
summary(fit2)
Anova(fit2)#0.19



##table of results
broom::tidy(
  coxph(Surv(Time, status) ~ Sposition, data = data), 
  exp = TRUE
) %>% 
  kable()

#is assumption of proportional hazards violated?
mv_fit <- coxph(Surv(Time, status) ~ Sposition, data = data)
cz <- cox.zph(mv_fit)
print(cz) #no
plot(cz)

mv_fit2 <- coxph(Surv(Time, status) ~ Flwr, data = data)
cz2 <- cox.zph(mv_fit2)
print(cz2) #it does not violate assumption
plot(cz2)


survfit2(Surv(Time, status) ~ Sposition, data = data) |> 
  ggsurvfit(linetype_aes = F,linewidth = 1, show.legend=F) +
  scale_ggsurvfit()+
  add_confidence_interval()+
  labs(x = "Time (in days)")+
  theme(legend.position = "right",
        legend.key = element_rect(fill = "white", colour = "black"),
        legend.title = element_text(face = "bold"))+
  labs(fill = "X") +
  scale_fill_discrete(labels=c("Min slope", "Med slope", "High slope"))

LegendTitle = "Reproductive Status"
survfit2(Surv(Time, status) ~ Flwr, data = data) |> 
  ggsurvfit(linetype_aes = F,linewidth = 1, show.legend=F) +
  scale_ggsurvfit()+
  add_confidence_interval()+
  labs(x = "Time (in days)")+
  theme(legend.position = "right",
        legend.key = element_rect(fill = "white", colour = "black"),
        legend.title = element_text(face = "bold"))+
  labs(fill = "Reproductive") +
  scale_fill_discrete(labels=c("No", "Yes"))


ggplot(data = data, aes(x = as.factor(Sposition),  fill = as.factor(status))) + 
  geom_bar(color="black")+
  labs(x = "Slope", fill = "Status") +
  scale_fill_manual(values = c("palegreen", "darkgreen"), labels = c("Alive", "Dead"))+
  theme_classic()

#looking at percent mortality overall
data %>% group_by(status) %>% summarise(count = n())
36/41 #88% survival
5/41 #12% mortality after removing pots with nothing in them

#looking at percent mortality by reproductive status
data %>% group_by(Flwr, status) %>% summarise(count = n())
#Flwr  status count
#<chr>  <dbl> <int>
#  1 N          0    18
#2 N          1     4
#3 Y          0    18
#4 Y          1     1

#Flwr  status count after removing pots with nothing in them at planting
#<chr>  <dbl> <int>
#  1 N          0    18
#2 N          1     6
#3 Y          0    17
6/(6+18) #25% mortality for nonreproductives vs
0/17 #0% for reproductive

########################## Possible GLMM Structure ##############################

# Note: Survival would be 0/1 (binomial)

library(glmmTMB)

# Fit the Binary GLMM
model_survival <- glmmTMB(
  Survival ~ DistToWater + Time + (1 | PlantID) + (1 | Site),
  data = plant_data,
  family = binomial(link = "logit")
)

# View model summary
summary(model_survival)

model_single_site <- glmmTMB(
  Survival ~ DistToWater + Time + (1 | PlantID),
  data = plant_data,
  family = binomial(link = "logit")
)
