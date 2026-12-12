
# ==================================================
# Exploring Factors Associated With Depression 
# Severity Symptoms Main Analysis
# NHANES 2021-2023
# ==================================================

# 1. Load libraries
# --------------------------------------------------

install.packages(c("haven", "dplyr", "tidyr"))

library(haven)
library(dplyr)
library(tidyr)


# 2. Load datasets
# --------------------------------------------------

bmx = read_xpt("BMX_L.xpt")
demo = read_xpt("DEMO_L.xpt")
dpq = read_xpt("DPQ_L.xpt")
ocq = read_xpt("OCQ_L.xpt")
paq = read_xpt("PAQ_L.xpt")
slq = read_xpt("SLQ_L.xpt")


# 3. Merge datasets using SEQN
# --------------------------------------------------

nhanes = demo %>%
  left_join(dpq, by = "SEQN") %>%
  left_join(bmx, by = "SEQN") %>%
  left_join(ocq, by = "SEQN") %>%
  left_join(paq, by = "SEQN") %>%
  left_join(slq, by = "SEQN")

head(nhanes)
dim(nhanes)


# 4. Restrict to adults aged 20 and older
# --------------------------------------------------

nhanes = filter(nhanes, RIDAGEYR >= 20)

dim(nhanes)


# 5. Select variables
# --------------------------------------------------

nhanes_clean = select(
  nhanes,
  SEQN,
  RIDAGEYR,
  RIAGENDR,
  RIDRETH3,
  DMDHHSIZ,
  INDFMPIR,
  DMDEDUC2,
  DMDMARTZ,
  OCD150,
  BMXBMI,
  SLD012,
  PAD790Q,
  PAD810Q,
  PAD790U,
  PAD800,
  PAD810U,
  PAD820,
  WTMEC2YR,
  SDMVSTRA,
  SDMVPSU,
  DPQ010:DPQ090
)

dim(nhanes_clean)


# Check duplicates and missing values

anyDuplicated(nhanes_clean$SEQN)

sort(colMeans(is.na(nhanes_clean)) * 100,
     decreasing = TRUE)


# Calculate overall depression score from 9 questions
# Each question is scored from 0 to 3
# 7 = Refused, 9 = Don't know

dpq = select(nhanes_clean, DPQ010:DPQ090)

dpq[dpq == 7 | dpq == 9] = NA

nhanes_clean$dpq_score = rowSums(dpq, na.rm = FALSE)

summary(nhanes_clean$dpq_score)

# Count participants with complete PHQ-9 scores
sum(!is.na(nhanes_clean$dpq_score))


# 8. Clean categorical variables
# --------------------------------------------------

nhanes_clean$DMDEDUC2[
  nhanes_clean$DMDEDUC2 %in% c(7, 9)
] = NA

nhanes_clean$DMDMARTZ[
  nhanes_clean$DMDMARTZ %in% c(77, 99)
] = NA

nhanes_clean$OCD150[
  nhanes_clean$OCD150 %in% c(7, 9)
] = NA

# Physical activity
# --------------------------------------------------

# Convert activity frequency, unit, and duration
# into weekly physical activity minutes.

weekly = function(freq, unit, duration) {
  freq[freq %in% c(7777, 9999)] = NA
  duration[duration %in% c(7777, 9999)] = NA
  
  freq_weekly = case_when(
    unit == "D" ~ freq * 7,
    unit == "W" ~ freq,
    unit == "M" ~ freq * 12 / 52,
    unit == "Y" ~ freq / 52,
    TRUE ~ NA_real_
  )
  
  minutes_weekly = freq_weekly * duration
  minutes_weekly[!is.na(freq) & freq == 0] = 0
  
  return(minutes_weekly)
}

# Calculate moderate physical activity per week
nhanes_clean$moderate_weekly = weekly(
  nhanes_clean$PAD790Q,
  nhanes_clean$PAD790U,
  nhanes_clean$PAD800
)

# Calculate vigorous physical activity per week
nhanes_clean$vigorous_weekly = weekly(
  nhanes_clean$PAD810Q,
  nhanes_clean$PAD810U,
  nhanes_clean$PAD820
)


# Calculate total physical activity per week
nhanes_clean$activity_weekly =
  nhanes_clean$moderate_weekly +
  nhanes_clean$vigorous_weekly


# Check physical activity results
summary(nhanes_clean$activity_weekly)
sum(is.na(nhanes_clean$activity_weekly))


# View original values and calculated results
View(
  nhanes_clean %>%
    select(
      SEQN,
      PAD790Q,
      PAD790U,
      PAD800,
      moderate_weekly,
      PAD810Q,
      PAD810U,
      PAD820,
      vigorous_weekly,
      activity_weekly
    )
)

# Check unusually high physical activity values
# --------------------------------------------------

# Count participants with more than 2000 minutes/week
sum(nhanes_clean$activity_weekly > 2000, na.rm = TRUE)

# Examine participants with unusually high activity
nhanes_clean %>%
  filter(activity_weekly > 2000) %>%
  select(
    SEQN,
    PAD790Q,
    PAD790U,
    PAD800,
    moderate_weekly,
    PAD810Q,
    PAD810U,
    PAD820,
    vigorous_weekly,
    activity_weekly
  ) %>%
  arrange(desc(activity_weekly)) %>%
  print(n = 30)

# 9. Check complete observations
# --------------------------------------------------

ind_var = c(
  "dpq_score",
  "RIDAGEYR",
  "RIAGENDR",
  "RIDRETH3",
  "INDFMPIR",
  "DMDEDUC2",
  "DMDMARTZ",
  "DMDHHSIZ",
  "BMXBMI",
  "SLD012",
  "activity_weekly",
  "OCD150"
)

# Count complete observations
sum(complete.cases(nhanes_clean[, ind_var]))


# 10. Create complete-case dataset
# --------------------------------------------------

nhanes_complete = nhanes_clean[
  complete.cases(nhanes_clean[, ind_var]),
]

# Check final dataset
dim(nhanes_complete)
head(nhanes_complete)

# Confirm no missing values in selected variables
colSums(is.na(nhanes_complete[, ind_var]))


# 11. Convert categorical variables into factors
# --------------------------------------------------

nhanes_complete = nhanes_complete %>%
  mutate(
    sex = factor(RIAGENDR),
    race = factor(RIDRETH3),
    education = factor(DMDEDUC2),
    marital = factor(DMDMARTZ),
    employment = factor(OCD150)
  )

# Check variable types
str(nhanes_complete[, c(
  "sex",
  "race",
  "education",
  "marital",
  "employment"
)])

# 12. Final preprocessing checks
# --------------------------------------------------

# Check sample size
dim(nhanes_complete)

# Check missing values for all selected variables
colSums(is.na(nhanes_complete[, ind_var]))

# Check duplicate participant IDs
anyDuplicated(nhanes_complete$SEQN)

# Check PHQ-9 score range
range(nhanes_complete$dpq_score)

# Check survey design variables
summary(nhanes_complete$WTMEC2YR)

sum(is.na(nhanes_complete$WTMEC2YR))
sum(nhanes_complete$WTMEC2YR <= 0, na.rm = TRUE)

sum(is.na(nhanes_complete$SDMVSTRA))
sum(is.na(nhanes_complete$SDMVPSU))

# 13. Define NHANES survey design
# --------------------------------------------------

install.packages("survey")
library(survey)

# Identify participants with complete data
nhanes_clean$complete_analysis =
  complete.cases(nhanes_clean[, ind_var])

# Define survey design using adult dataset
nhanes_design = svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest = TRUE,
  data = nhanes_clean
)

# Select complete cases for analysis
analysis_design = subset(
  nhanes_design,
  complete_analysis
)

# Check number of participants
nrow(analysis_design$variables)

# 14. Exploratory Data Analysis
# --------------------------------------------------

# Summary of PHQ-9 scores
summary(nhanes_complete$dpq_score)

# Survey-weighted mean PHQ-9 score
svymean(~dpq_score, design = analysis_design)

# Survey-weighted PHQ-9 mean and 95% confidence interval
confint(svymean(~dpq_score, design = analysis_design))

# Distribution of PHQ-9 scores
hist(
  nhanes_complete$dpq_score,
  breaks = seq(-0.5, 27.5, by = 1),
  main = "Distribution of PHQ-9 Scores",
  xlab = "PHQ-9 Score",
  ylab = "Number of Participants",
  col = "lightblue"
)

# 15. EDA: Numerical Predictors
# --------------------------------------------------

# Unweighted descriptive statistics
summary(nhanes_complete[, c(
  "RIDAGEYR",
  "INDFMPIR",
  "BMXBMI",
  "SLD012",
  "DMDHHSIZ",
  "activity_weekly"
)])

# Survey-weighted means
svymean(
  ~RIDAGEYR + INDFMPIR + BMXBMI +
    SLD012 + DMDHHSIZ + activity_weekly,
  design = analysis_design,
  na.rm = TRUE
)

# Correlations among numerical predictors and PHQ-9
cor(
  nhanes_complete[, c(
    "dpq_score",
    "RIDAGEYR",
    "INDFMPIR",
    "BMXBMI",
    "SLD012",
    "DMDHHSIZ",
    "activity_weekly"
  )]
)

# 16. EDA: Categorical Predictors
# --------------------------------------------------
analysis_design = update(
  analysis_design,
  sex = factor(RIAGENDR),
  race = factor(RIDRETH3),
  education = factor(DMDEDUC2),
  marital = factor(DMDMARTZ),
  employment = factor(OCD150)
)
# Survey-weighted proportions
svymean(~sex, design = analysis_design)
svymean(~race, design = analysis_design)
svymean(~education, design = analysis_design)
svymean(~marital, design = analysis_design)
svymean(~employment, design = analysis_design)

# Survey-weighted mean PHQ-9 score by category
svyby(~dpq_score, ~sex,
      analysis_design, svymean)

svyby(~dpq_score, ~race,
      analysis_design, svymean)

svyby(~dpq_score, ~education,
      analysis_design, svymean)

svyby(~dpq_score, ~marital,
      analysis_design, svymean)

svyby(~dpq_score, ~employment,
      analysis_design, svymean)


# Which of the 11 selected characteristics are associated with PHQ-9 scores 
# after adjusting for the other characteristics?

library(survey)
# Fit regression model using all 11 predictors
initial_model = svyglm(
  dpq_score ~
    RIDAGEYR +
    sex +
    race +
    INDFMPIR +
    education +
    marital +
    BMXBMI +
    SLD012 +
    activity_weekly +
    employment +
    DMDHHSIZ,
  design = analysis_design
)

# Display regression coefficients, standard errors,
# t-statistics, and p-values
summary(initial_model)

# Display 95% confidence intervals
confint(initial_model)

# Number of participants included
nobs(initial_model)

# 17. Finalize survey design
# --------------------------------------------------

library(survey)

# Identify complete adult participants
nhanes$complete_analysis = nhanes$SEQN %in%
  nhanes_complete$SEQN

# Define survey design before subsetting
full_design = svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest = TRUE,
  data = nhanes
)

# Restrict to complete adult observations
analysis_design = subset(
  full_design,
  complete_analysis
)

# Add cleaned outcome and predictor variables
analysis_design$variables$dpq_score =
  nhanes_complete$dpq_score[
    match(
      analysis_design$variables$SEQN,
      nhanes_complete$SEQN
    )
  ]

analysis_design = update(
  analysis_design,
  sex = factor(RIAGENDR),
  race = factor(RIDRETH3),
  education = factor(DMDEDUC2),
  marital = factor(DMDMARTZ),
  employment = factor(OCD150)
)

# Add calculated weekly activity by participant ID
analysis_design$variables$activity_weekly =
  nhanes_complete$activity_weekly[
    match(
      analysis_design$variables$SEQN,
      nhanes_complete$SEQN
    )
  ]

# Verify
nrow(analysis_design$variables)
df_d = degf(analysis_design) 

# 18. Initial survey-weighted regression
# --------------------------------------------------

initial_model = svyglm(
  dpq_score ~
    RIDAGEYR + sex + race +
    INDFMPIR + education + marital +
    BMXBMI + SLD012 + activity_weekly +
    employment + DMDHHSIZ,
  design = analysis_design
)

# Calculate 95% confidence intervals
df = degf(analysis_design)

estimates = coef(initial_model)
standard_errors = SE(initial_model)

critical_value = qt(0.975, df = df)

lower = estimates - critical_value * standard_errors
upper = estimates + critical_value * standard_errors

# Create regression results table
results = data.frame(
  Estimate = estimates,
  SE = standard_errors,
  Lower_95CI = lower,
  Upper_95CI = upper
)

round(results, 4)

summary(initial_model, df.resid = degf(analysis_design))

# 18.1 Overall Model Fit
# --------------------------------------------------

# Weighted R-squared
r_squared = 1 -
  sum(weights(initial_model, type = "prior") *
        residuals(initial_model, type = "response")^2) /
  sum(weights(initial_model, type = "prior") *
        (model.response(model.frame(initial_model)) -
           weighted.mean(
             model.response(model.frame(initial_model)),
             weights(initial_model, type = "prior")
           ))^2)

# Adjusted R-squared
n = nobs(initial_model)
p = length(coef(initial_model)) - 1

adjusted_r_squared = 1 -
  (1 - r_squared) * (n - 1) / (n - p - 1)

# Display results
cat("Weighted R-squared:", round(r_squared, 4), "\n")
cat("Adjusted R-squared:", round(adjusted_r_squared, 4), "\n")


# 19. Regression Diagnostics
# --------------------------------------------------

fitted_values = fitted(initial_model)
residual_values = residuals(initial_model, type = "response")

# Simple 2D scatterplot
plot(
  fitted_values,
  residual_values,
  main = "Residuals vs. Fitted Values",
  xlab = "Fitted PHQ-9 Score",
  ylab = "Residuals",
  pch = 16,
  cex = 0.4,
  col = "black"
)

abline(h = 0, col = "red", lwd = 2)

#Q-Q Plot
qqnorm(residual_values,
       main = "Normal Q-Q Plot of Residuals",
       pch = 16, cex = 0.4)

qqline(residual_values, col = "red", lwd = 2)

# 20. Multicollinearity Diagnostics
# --------------------------------------------------

library(car)

# Fit an ordinary linear model for VIF diagnostics only
vif_model = lm(
  dpq_score ~
    RIDAGEYR + sex + race +
    INDFMPIR + education + marital +
    BMXBMI + SLD012 + activity_weekly +
    employment + DMDHHSIZ,
  data = analysis_design$variables
)

# Calculate VIF
vif(vif_model)


# 21. Model Refinement
# --------------------------------------------------

# Create log-transformed physical activity
analysis_design = update(
  analysis_design,
  log_activity = log1p(activity_weekly)
)

# Fit refined regression model
log_model = svyglm(
  dpq_score ~
    RIDAGEYR + sex + race +
    INDFMPIR + education + marital +
    BMXBMI + SLD012 + log_activity +
    employment + DMDHHSIZ,
  design = analysis_design
)

# Display regression results
summary(log_model, df.resid = degf(analysis_design))

# 21.2 Model Refinement: Quadratic Sleep
# --------------------------------------------------

sleep_model = svyglm(
  dpq_score ~
    RIDAGEYR + sex + race +
    INDFMPIR + education + marital +
    BMXBMI + SLD012 + I(SLD012^2) +
    log_activity + employment + DMDHHSIZ,
  design = analysis_design
)

# Regression results
summary(sleep_model, df.resid = degf(analysis_design))

# Test whether the quadratic sleep term contributes
regTermTest(sleep_model, ~I(SLD012^2), df = df_d)

# 21.3 Model Comparison
# --------------------------------------------------

# Function to calculate weighted R-squared
model_fit = function(model) {
  
  w = weights(model, type = "prior")
  y = model$y
  y_hat = fitted(model)
  
  r2 = 1 -
    sum(w * (y - y_hat)^2) /
    sum(w * (y - weighted.mean(y, w))^2)
  
  n = nobs(model)
  p = length(coef(model)) - 1
  
  adj_r2 = 1 -
    (1 - r2) * (n - 1) / (n - p - 1)
  
  return(c(
    R_squared = r2,
    Adjusted_R_squared = adj_r2
  ))
}

# Compare the three regression models
comparison = rbind(
  Initial = model_fit(initial_model),
  Log_Activity = model_fit(log_model),
  Quadratic_Sleep = model_fit(sleep_model)
)

# Display results
round(comparison, 4)

# 21. 4 Testing if log transformed physical activity makes better fit 
# --------------------------------------------------

# Quadratic sleep + original physical activity
sleep_original_model = svyglm(
  dpq_score ~
    RIDAGEYR + sex + race +
    INDFMPIR + education + marital +
    BMXBMI +
    SLD012 + I(SLD012^2) +
    activity_weekly +
    employment + DMDHHSIZ,
  design = analysis_design
)

# Compare weighted R-squared
activity_comparison = rbind(
  Original_Activity = model_fit(sleep_original_model),
  Log_Activity = model_fit(sleep_model)
)

plot(nhanes_complete$RIDAGEYR, nhanes_complete$dpq_score,
     xlab = "Age (Years)", ylab = "PHQ-9 Score",
     main = "Age vs. PHQ-9", pch = 16, cex = 0.4, col = "gray")

lines(lowess(nhanes_complete$RIDAGEYR, nhanes_complete$dpq_score),
      col = "red", lwd = 2)

# 22.1 Joint Wald Tests for Each Characteristic
# --------------------------------------------------

df_d = degf(analysis_design)

terms = c("RIDAGEYR","sex","race","INDFMPIR","education","marital",
          "BMXBMI","log_activity","employment","DMDHHSIZ")

for (v in terms) {
  cat("\n", v, "\n")
  print(regTermTest(sleep_model, as.formula(paste0("~", v)), df = df_d))
}

cat("\n Sleep (linear + quadratic)\n")
print(regTermTest(sleep_model, ~ SLD012 + I(SLD012^2), df = df_d))

# 22. Final Model Coefficients
# --------------------------------------------------
summary(sleep_model, df.resid = degf(analysis_design))

# 22.1 Final Regression Results Table
# --------------------------------------------------

df = degf(analysis_design)

estimates = coef(sleep_model)
standard_errors = SE(sleep_model)

t_values = estimates / standard_errors

p_values = 2 * pt(
  -abs(t_values),
  df = df
)

critical_value = qt(0.975, df = df)

lower = estimates - critical_value * standard_errors
upper = estimates + critical_value * standard_errors

final_results = data.frame(
  Estimate = estimates,
  SE = standard_errors,
  Lower_95CI = lower,
  Upper_95CI = upper,
  P_value = p_values
)

round(final_results, 4)

# 27 Missing-data assessment
# --------------------------------------------------

library(survey)
library(ggplot2)

dir.create("analysis_figures", showWarnings = FALSE)

# Missingness among eligible adults
missing_pct = colMeans(
  is.na(nhanes_clean[, ind_var])
) * 100

missing_table = data.frame(
  variable = names(missing_pct),
  missing_percent = as.numeric(missing_pct)
)

missing_table = missing_table[
  order(-missing_table$missing_percent),
]

print(missing_table, row.names = FALSE)

# Figure: Missingness by model variable
p_missing = ggplot(
  missing_table,
  aes(
    x = reorder(variable, missing_percent),
    y = missing_percent
  )
) +
  geom_col(fill = "#397F91", width = 0.7) +
  coord_flip() +
  labs(
    title = "Missingness Across Analysis Variables",
    subtitle = "Eligible NHANES adults aged 20+",
    x = NULL,
    y = "Participants with missing data (%)"
  ) +
  theme_minimal(base_size = 13)

print(p_missing)

ggsave(
  "analysis_figures/missingness_by_variable.png",
  p_missing,
  width = 9,
  height = 6,
  dpi = 300
)

