################################################################################

###     Script Creator: Ashlynn N. Smith - University of Florida             ###
###     Script Purpose: Analyze Euphorbia telepioides outplanting data       ###
###     Project Collaborators: Kelly Coles - Atlanta Botanical Garden        ###
###                            Kelly Mandello - Cordgrass Consulting         ###
###     Project Funding:                                                     ###

################################################################################

# Install Packages 
install.packages("glmmTMB")
install.packages("DHARMa") # for checking model fit 
install.packages("car")

# Load Packages 
library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(car)

## Call in Data 
Data <- read_csv("01.RAWDATA/FullData_ABG.csv")

## Step 1: Remove rows where stems never emerged 

stem_columns <- c(
  "Stems_at_Planting", "Stems125", "Stems246", 
  "Stems499", "Stems573", "Stems610", 
  "Stems678", "Stems874", "Stems974"
)

Data2 <- Data %>%
     filter(rowSums(across(all_of(stem_columns)), na.rm = TRUE) > 0)     

## Step 2: Remove the "%" from vegetation cover columns & name that number numeric

Data2 <- Data2 %>%
    mutate(
    across(c(WoodyCover974, HerbCover974, GramCover974), 
           ~ as.numeric(str_remove(., "%")))
  )

## Step 3: Link each data type (stems / flowers / fruit) to a specific monitoring event 
##         Then convert the data frame into a long format 

# 1. Clean base data and fix cover columns / drop unnamed columns
df_base <- Data2 %>%
  select(-starts_with("Unnamed")) %>%
  mutate(
    across(c(WoodyCover974, HerbCover974, GramCover974), 
           ~ as.numeric(str_remove(., "%")))
  )

# Extract and reshape each monitoring period into a uniform structure, 
# then bind them together row-wise (bind_rows).

# --- Monitoring 1 ---
m1 <- df_base %>%
  select(Tag_Number, Monitoring_Date_1, Stems125) %>%
  rename(Monitoring_Date = Monitoring_Date_1, Stems = Stems125) %>%
  mutate(Flowers = NA_real_, Flowering_Stems = NA_real_, Fruits = NA_real_, Fruiting_Stems = NA_real_)

# --- Monitoring 2 ---
m2 <- df_base %>%
  select(Tag_Number, `Monitoring _Date_2`, Stems246, `Number flowers_M2`, `Number flowering stems_M2`, `Number fruits_M2`, `Number fruiting stems_M2`) %>%
  rename(Monitoring_Date = `Monitoring _Date_2`, Stems = Stems246, 
         Flowers = `Number flowers_M2`, Flowering_Stems = `Number flowering stems_M2`, 
         Fruits = `Number fruits_M2`, Fruiting_Stems = `Number fruiting stems_M2`)

# --- Monitoring 3 ---
m3 <- df_base %>%
  select(Tag_Number, Monitoring_Date_3, Stems499, `Number flowers_M3`, `Number flowering stems_M3`, `Number fruits_M3`, `Number fruiting stems_M3`) %>%
  rename(Monitoring_Date = Monitoring_Date_3, Stems = Stems499, 
         Flowers = `Number flowers_M3`, Flowering_Stems = `Number flowering stems_M3`, 
         Fruits = `Number fruits_M3`, Fruiting_Stems = `Number fruiting stems_M3`)

# --- Monitoring 4 ---
m4 <- df_base %>%
  select(Tag_Number, Monitoring_Date_4, Stems573, Flwrs573, FlwrStems573, Fruits573) %>%
  rename(Monitoring_Date = Monitoring_Date_4, Stems = Stems573, Flowers = Flwrs573, Flowering_Stems = FlwrStems573, Fruits = Fruits573) %>%
  mutate(Fruiting_Stems = NA_real_)

# --- Monitoring 5 ---
m5 <- df_base %>%
  select(Tag_Number, Monitoring_Date_5, Stems610, Flwrs610, FlwrStems610, Fruits610) %>%
  rename(Monitoring_Date = Monitoring_Date_5, Stems = Stems610, Flowers = Flwrs610, Flowering_Stems = FlwrStems610, Fruits = Fruits610) %>%
  mutate(Fruiting_Stems = NA_real_)

# --- Monitoring 6 ---
m6 <- df_base %>%
  select(Tag_Number, Monitoring_Date_6, Stems678, Flwrs678, FlwrStems678, Fruits678) %>%
  rename(Monitoring_Date = Monitoring_Date_6, Stems = Stems678, Flowers = Flwrs678, Flowering_Stems = FlwrStems678, Fruits = Fruits678) %>%
  mutate(Fruiting_Stems = NA_real_)

# --- Monitoring 7 ---
m7 <- df_base %>%
  select(Tag_Number, Monitoring_Date_7, Stems874, Flwrs874, FlwrStems874, Fruits874) %>%
  rename(Monitoring_Date = Monitoring_Date_7, Stems = Stems874, Flowers = Flwrs874, Flowering_Stems = FlwrStems874, Fruits = Fruits874) %>%
  mutate(Fruiting_Stems = NA_real_)

# --- Monitoring 8 ---
m8 <- df_base %>%
  select(Tag_Number, Monitoring_Date_8, Stems974, Flwrs974, FlwrStems974, Fruits974) %>%
  rename(Monitoring_Date = Monitoring_Date_8, Stems = Stems974, Flowers = Flwrs974, Flowering_Stems = FlwrStems974, Fruits = Fruits974) %>%
  mutate(Fruiting_Stems = NA_real_)

# Combine all monitoring periods and format Date into Month_Year
df_long_monitoring <- bind_rows(m1, m2, m3, m4, m5, m6, m7, m8) %>%
  mutate(
    Date_parsed = mdy(Monitoring_Date),
    Month_Year = format(Date_parsed, "%b_%Y") # e.g., Apr_2024, Aug_2024
  ) %>%
  select(-Date_parsed)

# Join back with static plant-level characteristics (Lat, Long, Soil, etc.)
static_plant_data <- df_base %>%
  select(Tag_Number, Planting_Date, Old_Tag, WoodyCover974, HerbCover974, GramCover974, 
         SoilMoisture974, SoilTemp974, Lat, Long, Dist_to_wetland_meters)

df_final_long <- static_plant_data %>%
  left_join(df_long_monitoring, by = "Tag_Number") %>%
  # Filter out rows where stems never emerged (based on your previous step)
  filter(!is.na(Stems))

# Preview the new tidy long dataset
head(df_final_long)

### Now I want to try a couple of things with the data without dredging for information or results 
### I noticed that in a lot of cases, there is a decline in the number of stems from monitoring 
### in April to monitoring in Aug. Based on what I know about this species, it does go dormant and the 
### drop in stems from one season to the next could be related to this rather than the overall survival 
### To account for this, I am going to include the Spring (April - collected) data only then begin 
### analysis on the emergence of stems 

Spring_Only <- df_final_long %>%
  filter(str_starts(Month_Year, "Apr"))

# The code below creates a new factor column called "Time" and it has 3 levels 
# Levels = Initial, 1-Year Post, and 2-Years Post 

Spring_Only <- Spring_Only %>%
  mutate(
    Time = case_when(
      Month_Year == "Apr_2024" ~ "Initial",
      Month_Year == "Apr_2025" ~ "1-Year Post",
      Month_Year == "Apr_2026" ~ "2-Years Post",
      TRUE ~ NA_character_ # fallback if any other unexpected value appears
    ),
    # Optional: Convert Time to an ordered factor for correct plotting/analysis order
    Time = factor(Time, levels = c("Initial", "1-Year Post", "2-Years Post"))
  )

### Because the initial time point is the time of outplanting and there were 
### no treatments applied to the plants at that time, this point in time reflects 
### the baseline of the number of stems. What we are REALLY concerned with is 
### how stem emergence changed from year to year depending on where those plants 
### were outplanted (how far from water and what the cover of vegetation was around them) 

### So to answer this question, I am going to create a new data column called "Change" 
### that will account for the change from the initial number of stems to the number of stems 
### at each monitoring event. IMPORTANT! The change being calculated at BOTH time points 
### reflects the difference between the initial and that time point, not the difference between 
### Initial to Year 1 then Year 1 to Year 2. 

Spring_Only <- Spring_Only %>%
  group_by(Tag_Number) %>%
  # Create a baseline helper column for each plant representing its "Initial" (Apr_2024) stem count
  mutate(
    Initial_Stems = Stems[Time == "Initial"],
    
    # Calculate the change relative to Initial for each time point
    Change = Stems - Initial_Stems
  ) %>%
  ungroup() %>%
  # Clean up the temporary helper column if desired
  select(-Initial_Stems)

# Preview the updated dataset
head(Spring_Only)

write_csv(Spring_Only, "02.CLEANDATA/Spring_Only.csv")

############################# STATS ############################################

# Set 'Time' as an ordered or standard factor, and reference level is set correctly
Spring_Only_2 <- Spring_Only %>%
  mutate(
    Time = factor(Time, levels = c("Initial", "1-Year Post", "2-Years Post")),
    # Scaling continuous predictors helps model convergence and interpret effect sizes 
    Dist_scaled = scale(Dist_to_wetland_meters),
    Woody_scaled = scale(WoodyCover974)
  )

################################# Model 1 ######################################

model_change <- glmmTMB(
  Change ~ Time * (Dist_scaled + Woody_scaled) + (1 | Tag_Number),
  data = Spring_Only_2,
  family = gaussian() # or gaussian(link = "identity")
)

# View model summary, coefficients, and p-values
summary(model_change)

# 4. Check model diagnostics using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model_change, plot = TRUE)
testResiduals(simulationOutput)

# 5. Test overall significance of fixed effects
Anova(model_change, type = "III")

# Now look at the residuals for the model 
plot(simulateResiduals(model_change))
hist(simulateResiduals(model_change)) ## histogram should be flat
qqPlot(resid(model_change))  ## residuals should line up pretty closely to the blue line
hist(residuals(model_change))

################################## Model 2 - Test all Veg Covers ################

# Set 'Time' as an ordered or standard factor, and reference level is set correctly
Spring_Only_3 <- Spring_Only %>%
  mutate(
    Time = factor(Time, levels = c("Initial", "1-Year Post", "2-Years Post")),
    # Scaling continuous predictors helps model convergence and interpret effect sizes 
    Dist_scaled = scale(Dist_to_wetland_meters),
    Woody_scaled = scale(WoodyCover974),
    Forb_Scaled = scale(HerbCover974),
    Gram_Scaled = scale(GramCover974)
  )

model_change2 <- glmmTMB(
  Change ~ Time * (Dist_scaled + Woody_scaled + Forb_Scaled + Gram_Scaled) + (1 | Tag_Number),
  data = Spring_Only_3,
  family = gaussian() # or gaussian(link = "identity")
)

# View model summary, coefficients, and p-values
summary(model_change2)

# 4. Check model diagnostics using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model_change2, plot = TRUE)
testResiduals(simulationOutput)

# 5. Test overall significance of fixed effects
Anova(model_change2, type = "III")

# Now look at the residuals for the model 
plot(simulateResiduals(model_change2))
hist(simulateResiduals(model_change2)) ## histogram should be flat
qqPlot(resid(model_change2))  ## residuals should line up pretty closely to the blue line
hist(residuals(model_change2))

########################## Model 3 - Test all veg cover combined ###############

# First I am going to create a new column in the dataset called TotalVeg and it 
# is a sum of all of the vegetation cover recorded at the functional group level 

Spring_Only_4 <- Spring_Only %>%
  mutate(
    TotalVeg = WoodyCover974 + HerbCover974 + GramCover974
  )

# Now I can model the data with the new column 

Spring_Only_5 <- Spring_Only_4 %>%
  mutate(
    Time = factor(Time, levels = c("Initial", "1-Year Post", "2-Years Post")),
    # Scaling continuous predictors helps model convergence and interpret effect sizes 
    Dist_scaled = scale(Dist_to_wetland_meters),
    TotalVeg_scaled = scale(WoodyCover974)
  )

model_change3 <- glmmTMB(
  Change ~ Time * (Dist_scaled + TotalVeg_scaled) + (1 | Tag_Number),
  data = Spring_Only_5,
  family = gaussian() # or gaussian(link = "identity")
)

# View model summary, coefficients, and p-values
summary(model_change3)

#################################################################################

###  New Approach: I am going to model survival as a binomial and see if
###                survival was influenced by distance to water or vegcover 

################################################################################

# The long version of the dataset created above should work for this 

# Parse dates and extract the year 
df_annual_survival <- df_final_long %>%
  mutate(
    Date_parsed = mdy(Monitoring_Date),
    Year = year(Date_parsed)
  ) %>%
  filter(!is.na(Tag_Number), !is.na(Year)) %>%
  
# Group by plant tag and year to determine annual survival
  group_by(Tag_Number, Year) %>%
  summarize(
    survival = if_else(any(Stems > 0, na.rm = TRUE), "Y", "N"),
    .groups = "drop"
  )

# Extract static plant characteristics (cover percentages, distance, coordinates, etc.)
static_plant_data <- Data %>%
  select(-starts_with("Unnamed")) %>%
  mutate(
    across(c(WoodyCover974, HerbCover974, GramCover974), 
           ~ as.numeric(str_remove(., "%")))
  ) %>%
  select(Tag_Number, Planting_Date, Old_Tag, WoodyCover974, HerbCover974, GramCover974, 
         SoilMoisture974, SoilTemp974, Lat, Long, Dist_to_wetland_meters)

# Join the static environmental traits with the annual survival table
df_annual_final <- df_annual_survival %>%
  left_join(static_plant_data, by = "Tag_Number")

# Preview the final dataset
head(df_annual_final)

# Export to CSV 
write_csv(df_annual_final, "02.CLEANDATA/AnnualSurvival.csv")

################# Model 1 ######################################################
## Call in Data 
AnnualSurvival <- read_csv("02.CLEANDATA/AnnualSurvival.csv")

# Note: I ran this based on just 2026 survival data but also on 2025 and 2026 
#       survival data - no change in significance. 

# 1. Prepare the dataset (Exclude 2024, create binary survival, and scale predictors)
survival_analysis_df <- AnnualSurvival %>%
  filter(Year != 2025 | Year != 2024) %>% # wait, filter out 2024:
  #filter(Year != 2024) %>%
  mutate(
    # Convert survival to 0/1 for binomial modeling (1 = survived, 0 = died/no emergence)
    survival_bin = if_else(survival == "Y", 1, 0),
    
    # Treat Year as a factor (comparing 2026 relative to 2025)
    Year_f = as.factor(Year),
    
    # Scale continuous predictors for numerical stability and comparable effect sizes
    Dist_scaled = scale(Dist_to_wetland_meters),
    Woody_scaled = scale(WoodyCover974)
    # Note: If you also want to include TotalVeg from the previous step, you can scale that too:
    # TotalVeg_scaled = scale(TotalVeg)
  )

# 2. Fit the Binomial GLMM
# Using family = binomial(link = "logit") for binary survival data
model_survival <- glmmTMB(
  survival_bin ~ Dist_scaled + Woody_scaled + (1 | Tag_Number),
  data = survival_analysis_df,
  family = binomial(link = "logit")
)

# 3. View model summary and coefficients
summary(model_survival)

# 4. Test overall significance of fixed effects (Type III Wald chi-square tests)
Anova(model_survival, type = "III")


















