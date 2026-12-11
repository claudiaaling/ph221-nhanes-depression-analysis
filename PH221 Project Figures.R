# ==================================================
# Exploring Factors Associated With Depression 
# Severity Symptoms Figures
# NHANES 2021-2023
# ==================================================
library(haven)
library(dplyr)
library(survey)
library(ggplot2)

# Save figures
output_dir <- "PH221_final_figures"
dir.create(output_dir, showWarnings = FALSE)

save_figure <- function(plot, filename, width = 11, height = 7) {
  print(plot)
  ggsave(file.path(output_dir, filename),
         plot, width = width, height = height, dpi = 300, bg = "white")
}

# 1. Load and merge datasets
# --------------------------------------------------

demo <- read_xpt("DEMO_L.xpt")
dpq  <- read_xpt("DPQ_L.xpt")
bmx  <- read_xpt("BMX_L.xpt")
ocq  <- read_xpt("OCQ_L.xpt")
paq  <- read_xpt("PAQ_L.xpt")
slq  <- read_xpt("SLQ_L.xpt")

nhanes <- demo %>%
  left_join(dpq, by = "SEQN") %>%
  left_join(bmx, by = "SEQN") %>%
  left_join(ocq, by = "SEQN") %>%
  left_join(paq, by = "SEQN") %>%
  left_join(slq, by = "SEQN") %>%
  filter(RIDAGEYR >= 20)

# 2. Select variables and calculate PHQ-9 score
# --------------------------------------------------

nhanes_clean <- nhanes %>%
  select(
    SEQN, RIDAGEYR, RIAGENDR, RIDRETH3,
    DMDHHSIZ, INDFMPIR, DMDEDUC2, DMDMARTZ,
    OCD150, BMXBMI, SLD012,
    PAD790Q, PAD790U, PAD800,
    PAD810Q, PAD810U, PAD820,
    WTMEC2YR, SDMVSTRA, SDMVPSU,
    DPQ010:DPQ090
  )

phq_items <- nhanes_clean %>%
  select(DPQ010:DPQ090) %>%
  mutate(across(everything(), ~replace(.x, .x %in% c(7, 9), NA)))

nhanes_clean$dpq_score <- rowSums(phq_items, na.rm = FALSE)

# Clean missing category responses
nhanes_clean <- nhanes_clean %>%
  mutate(
    DMDEDUC2 = replace(DMDEDUC2, DMDEDUC2 %in% c(7, 9), NA),
    DMDMARTZ = replace(DMDMARTZ, DMDMARTZ %in% c(77, 99), NA),
    OCD150 = replace(OCD150, OCD150 %in% c(7, 9), NA)
  )

# 3. Calculate weekly physical activity
# --------------------------------------------------

weekly <- function(freq, unit, duration) {
  freq[freq %in% c(7777, 9999)] <- NA
  duration[duration %in% c(7777, 9999)] <- NA
  
  freq_weekly <- case_when(
    unit == "D" ~ freq * 7,
    unit == "W" ~ freq,
    unit == "M" ~ freq * 12 / 52,
    unit == "Y" ~ freq / 52,
    TRUE ~ NA_real_
  )
  
  minutes <- freq_weekly * duration
  minutes[!is.na(freq) & freq == 0] <- 0
  minutes
}

nhanes_clean <- nhanes_clean %>%
  mutate(
    moderate_weekly = weekly(PAD790Q, PAD790U, PAD800),
    vigorous_weekly = weekly(PAD810Q, PAD810U, PAD820),
    activity_weekly = moderate_weekly + vigorous_weekly
  )

# 4. Select complete cases
# --------------------------------------------------

ind_var <- c(
  "dpq_score", "RIDAGEYR", "RIAGENDR", "RIDRETH3",
  "INDFMPIR", "DMDEDUC2", "DMDMARTZ", "DMDHHSIZ",
  "BMXBMI", "SLD012", "activity_weekly", "OCD150"
)

nhanes_clean$complete_analysis <-
  complete.cases(nhanes_clean[, ind_var])

nhanes_complete <- nhanes_clean %>%
  filter(complete_analysis) %>%
  mutate(
    sex = factor(RIAGENDR),
    race = relevel(factor(RIDRETH3), ref = "3"),
    education = factor(DMDEDUC2),
    marital = factor(DMDMARTZ),
    employment = factor(OCD150),
    log_activity = log1p(activity_weekly)
  )

cat("Final sample size:", nrow(nhanes_complete), "\n")

# 5. Define NHANES survey design
# --------------------------------------------------

nhanes_design <- svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest = TRUE,
  data = nhanes_clean
)

analysis_design <- subset(nhanes_design, complete_analysis)

# Add cleaned variables to the design
ix <- match(analysis_design$variables$SEQN, nhanes_complete$SEQN)

for (v in c("dpq_score", "sex", "race", "education",
            "marital", "employment", "activity_weekly",
            "log_activity")) {
  analysis_design$variables[[v]] <- nhanes_complete[[v]][ix]
}

# 6. Fit multiple linear regression models
# --------------------------------------------------

# Model 1: Original predictors
form1 <- dpq_score ~ RIDAGEYR + sex + race + INDFMPIR +
  education + marital + BMXBMI + SLD012 +
  activity_weekly + employment + DMDHHSIZ

# Model 2: Log-transformed physical activity
form2 <- update(form1, . ~ . - activity_weekly + log_activity)

# Model 3: Quadratic sleep duration
form3 <- update(form2, . ~ . + I(SLD012^2))

initial_model <- svyglm(form1, design = analysis_design)
log_model <- svyglm(form2, design = analysis_design)
sleep_model <- svyglm(form3, design = analysis_design)

summary(sleep_model, df.resid = degf(analysis_design))

# 7. Survey-weighted correlation heatmap
# --------------------------------------------------

num_vars <- c(
  "dpq_score", "RIDAGEYR", "INDFMPIR",
  "BMXBMI", "SLD012", "log_activity", "DMDHHSIZ"
)

labels <- c(
  "PHQ-9", "Age", "Income / poverty",
  "BMI", "Sleep", "Log activity", "Household size"
)

# Survey-weighted Pearson correlations
R <- cov2cor(as.matrix(
  svyvar(reformulate(num_vars), analysis_design)
))

dimnames(R) <- list(labels, labels)

cor_df <- as.data.frame(as.table(R))
names(cor_df) <- c("row", "column", "r")

cor_df$row <- factor(cor_df$row, levels = rev(labels))
cor_df$column <- factor(cor_df$column, levels = labels)

p_cor <- ggplot(cor_df, aes(column, row, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3.5) +
  scale_fill_gradient2(
    low = "#C17250",
    mid = "white",
    high = "#187F84",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_equal() +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(
    title = "Relationships among numerical predictors",
    subtitle = "Survey-weighted Pearson correlations | complete-case adults aged 20+",
    x = NULL,
    y = NULL,
    fill = "Weighted r"
  )

save_figure(p_cor, "01_weighted_correlation_heatmap.png")

# 8. Survey-weighted mean PHQ-9 by categorical predictor (95% CIs)
# --------------------------------------------------
category_vars <- c(
  sex = "Sex",
  race = "Race / Ethnicity",
  education = "Education",
  marital = "Marital Status",
  employment = "Employment Status"
)

# Labels for the NHANES categorical variables
category_labels <- list(
  sex = c(
    "1" = "Male",
    "2" = "Female"
  ),
  race = c(
    "1" = "Mexican American",
    "2" = "Other Hispanic",
    "3" = "Non-Hispanic White",
    "4" = "Non-Hispanic Black",
    "6" = "Non-Hispanic Asian",
    "7" = "Other / Multiracial"
  ),
  education = c(
    "1" = "Less than 9th grade",
    "2" = "9th–11th grade",
    "3" = "High school / GED",
    "4" = "Some college / AA",
    "5" = "College graduate or above"
  ),
  marital = c(
    "1" = "Married / Partnered",
    "2" = "Widowed / Divorced / Separated",
    "3" = "Never married"
  ),
  employment = c(
    "1" = "Working",
    "2" = "Has job, not at work",
    "3" = "Looking for work",
    "4" = "Not working"
  )
)

# Calculate survey-weighted means and confidence intervals
get_group_means <- function(variable, title) {
  
  z <- svyby(
    ~dpq_score,
    as.formula(paste0("~", variable)),
    analysis_design,
    svymean,
    vartype = "se",
    na.rm = TRUE,
    drop.empty.groups = TRUE
  )
  
  code <- as.character(z[[variable]])
  labels <- unname(category_labels[[variable]][code])
  
  if (anyNA(labels)) {
    stop(
      "Unexpected category for ", variable, ": ",
      paste(code[is.na(labels)], collapse = ", ")
    )
  }
  
  means <- as.numeric(coef(z))
  errors <- as.numeric(SE(z))
  critical <- qt(0.975, df = degf(analysis_design))
  
  data.frame(
    variable = title,
    group = labels,
    mean = means,
    se = errors,
    low = means - critical * errors,
    high = means + critical * errors,
    order = match(
      code,
      names(category_labels[[variable]])
    )
  )
}

# Combine all categorical results
group_df <- do.call(
  rbind,
  Map(
    get_group_means,
    names(category_vars),
    unname(category_vars)
  )
)

write.csv(
  group_df,
  file.path(output_dir, "02_categorical_weighted_means.csv"),
  row.names = FALSE
)

# Preserve category ordering
group_df$variable <- factor(
  group_df$variable,
  levels = unname(category_vars)
)

group_df <- group_df[
  order(group_df$variable, group_df$order),
]

group_df$key <- paste(
  group_df$variable,
  group_df$group,
  sep = " :: "
)

group_df$key <- factor(
  group_df$key,
  levels = rev(unique(group_df$key))
)

# Create plot
p_groups <- ggplot(
  group_df,
  aes(y = key, x = mean)
) +
  geom_errorbar(
    aes(xmin = low, xmax = high),
    orientation = "y",
    width = 0.16,
    color = "#6198A5",
    linewidth = 0.65
  ) +
  geom_point(
    size = 2.8,
    color = "#13748B"
  ) +
  facet_grid(
    variable ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_y_discrete(
    labels = function(x) sub("^.* :: ", "", x)
  ) +
  scale_x_continuous(breaks = 3:7) +
  coord_cartesian(xlim = c(2.3, 7.1)) +
  labs(
    title = "PHQ-9 Scores Across Categorical Predictors",
    subtitle = "NHANES 2021–2023 | Survey-weighted subgroup means",
    x = "Mean PHQ-9 Score (95% CI)",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 19
    ),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 12
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing.y = unit(0.55, "lines"),
    axis.text.y = element_text(size = 10),
    plot.margin = margin(15, 18, 12, 18)
  )

print(p_groups)

# Save figure
save_figure(
  p_groups,
  "02_categorical_group_means_95CI.png",
  13,
  9.7
)

# 9. Adjusted Associations: Numerical and Categorical Predictors
# --------------------------------------------------

# Model 3 coefficients and survey-based 95% confidence intervals
b <- coef(sleep_model)
se <- SE(sleep_model)
df <- degf(analysis_design)
tcrit <- qt(0.975, df)

results <- data.frame(
  term = names(b),
  estimate = as.numeric(b),
  lower = as.numeric(b - tcrit * se),
  upper = as.numeric(b + tcrit * se),
  p = 2 * pt(-abs(b / se), df)
)

# Function to create forest plots
forest_plot <- function(data, title) {
  data$label <- factor(data$label, levels = rev(data$label))
  
  ggplot(data, aes(x = estimate, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "grey60") +
    geom_errorbar(
      aes(xmin = lower, xmax = upper),
      orientation = "y",
      width = 0.15,
      color = "#187F84"
    ) +
    geom_point(size = 2.5, color = "#187F84") +
    theme_minimal(base_size = 12) +
    labs(
      title = title,
      x = "Adjusted PHQ-9 difference (95% CI)",
      y = NULL
    ) +
    theme(panel.grid.major.y = element_blank())
}

# 15a. Numerical forest plot
# --------------------------------------------------

num <- data.frame(
  term = c("RIDAGEYR", "INDFMPIR", "BMXBMI",
           "log_activity", "DMDHHSIZ"),
  label = c(
    "Age (per 10 years)",
    "Income-to-poverty ratio (per 1 unit)",
    "BMI (per 5 units)",
    "Physical activity (per doubling)",
    "Household size (per person)"
  ),
  multiplier = c(10, 1, 5, log(2), 1)
)

num <- merge(num, results, by = "term", sort = FALSE)
num <- num[match(c("RIDAGEYR", "INDFMPIR", "BMXBMI",
                   "log_activity", "DMDHHSIZ"), num$term), ]

for (v in c("estimate", "lower", "upper")) {
  num[[v]] <- num[[v]] * num$multiplier
}

num$label <- paste0(
  num$label, "\n",
  sprintf("%+.2f [%.2f, %.2f]", num$estimate, num$lower, num$upper),
  ", p ", ifelse(num$p < .001, "< 0.001",
                 paste0("= ", sprintf("%.3f", num$p)))
)

p_num <- forest_plot(
  num,
  "Adjusted associations: numerical predictors"
)

print(p_num)
save_figure(p_num, "03A_numerical_forest.png", 12, 6)


# 9b. Categorical forest plot
# --------------------------------------------------

# Race reference: Non-Hispanic White
# Other references: Male, <9th grade,
# Married/partnered, Working

cat_labels <- c(
  sex2 = "Female vs Male",
  race1 = "Mexican American vs NH White",
  race2 = "Other Hispanic vs NH White",
  race4 = "NH Black vs NH White",
  race6 = "NH Asian vs NH White",
  race7 = "Other/Multiracial vs NH White",
  education2 = "9th-11th grade vs <9th grade",
  education3 = "HS/GED vs <9th grade",
  education4 = "Some college/AA vs <9th grade",
  education5 = "College graduate vs <9th grade",
  marital2 = "Widowed/divorced/separated vs Married",
  marital3 = "Never married vs Married",
  employment2 = "Job, not at work vs Working",
  employment3 = "Looking for work vs Working",
  employment4 = "Not working vs Working"
)

cat_df <- results[match(names(cat_labels), results$term), ]
cat_df$label <- unname(cat_labels)

cat_df$group <- rep(
  c("Sex", "Race / Ethnicity", "Education",
    "Marital Status", "Employment Status"),
  times = c(1, 5, 4, 2, 3)
)

# Joint p-values shown in your final report
cat_df$group <- factor(
  cat_df$group,
  levels = c("Sex", "Race / Ethnicity", "Education",
             "Marital Status", "Employment Status"),
  labels = c(
    "Sex (joint p < 0.001)",
    "Race / Ethnicity (joint p = 0.016)",
    "Education (joint p = 0.935)",
    "Marital Status (joint p = 0.007)",
    "Employment Status (joint p < 0.001)"
  )
)

cat_df$label <- factor(
  cat_df$label,
  levels = rev(cat_df$label)
)

# Create labels showing estimates and 95% CIs
cat_df$ci_label <- sprintf(
  "%.2f [%.2f, %.2f]",
  cat_df$estimate,
  cat_df$lower,
  cat_df$upper
)

p_cat <- ggplot(cat_df, aes(y = label)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey60"
  ) +
  geom_segment(
    aes(x = lower, xend = upper, yend = label),
    color = "#187F84",
    linewidth = 0.8
  ) +
  geom_point(
    aes(x = estimate),
    color = "#187F84",
    size = 2.5
  ) +
  geom_text(
    aes(x = upper, label = ci_label),
    hjust = -0.15,
    size = 3.1,
    color = "#183247"
  ) +
  facet_grid(
    group ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.08, 0.50))
  ) +
  labs(
    title = "Adjusted associations: categorical predictors",
    subtitle = "Model 3 | Survey-weighted regression | 95% CIs",
    x = "Adjusted PHQ-9 difference (95% CI)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y = element_text(angle = 0, face = "bold")
  )

print(p_cat)

save_figure(p_cat, "03B_categorical_forest.png", 15, 10)

# 10. Adjusted sleep duration curve for Model 3
# --------------------------------------------------
# Set everyone's sleep to each value and average fitted outcomes over the
# observed covariate mix using survey weights (regression standardization).

sleep_grid <- seq(5, 11, by = 0.1)
w <- weights(analysis_design)

# Predict PHQ-9 at each sleep duration
sleep_mean <- sapply(sleep_grid, function(h) {
  data <- analysis_design$variables
  data$SLD012 <- h
  
  weighted.mean(
    predict(sleep_model, newdata = data, type = "response"),
    w
  )
})

# Calculate minimum of the quadratic curve
b <- coef(sleep_model)
minimum <- -b["SLD012"] / (2 * b["I(SLD012^2)"])

# Plot
sleep_curve <- data.frame(
  hours = sleep_grid,
  predicted = sleep_mean
)

p_sleep <- ggplot(sleep_curve, aes(hours, predicted)) +
  geom_line(color = "#187F84", linewidth = 1.3) +
  geom_vline(xintercept = minimum, linetype = "dashed",
             color = "#C17250") +
  theme_minimal(base_size = 13) +
  labs(
    title = "Adjusted quadratic relationship with sleep duration",
    subtitle = paste("Minimum at approximately", round(minimum, 2), "hours"),
    x = "Sleep duration (hours)",
    y = "Adjusted mean PHQ-9 score"
  )

save_figure(p_sleep, "04_adjusted_sleep_curve.png", 11, 6)

# 11. Cross-validation: Compare Models 1, 2, and 3 
# --------------------------------------------------
# repeated 5-fold cross-validation (3 repeats)

set.seed(221)
d <- nhanes_complete
id <- sample(nrow(d), floor(0.8 * nrow(d)))

train <- d[id, ]
test <- d[-id, ]

models <- list(
  "Model 1" = form1,
  "Model 2" = form2,
  "Model 3" = form3
)

# Prediction accuracy using sampling weights
performance <- function(y, pred, w) {
  error <- y - pred
  
  c(
    RMSE = sqrt(weighted.mean(error^2, w)),
    MAE = weighted.mean(abs(error), w),
    R2 = 1 - sum(w * error^2) /
      sum(w * (y - weighted.mean(y, w))^2)
  )
}

# Same folds for all models
set.seed(222)
folds <- replicate(3, sample(rep(1:5, length.out = nrow(train))))

# Function to evaluate any regression model
cross_validate <- function(formula) {
  results <- data.frame()
  
  for (r in 1:3) {
    for (k in 1:5) {
      valid <- folds[, r] == k
      
      fit <- lm(formula, data = train[!valid, ],
                weights = WTMEC2YR)
      
      pred <- predict(fit, newdata = train[valid, ])
      
      scores <- performance(
        train$dpq_score[valid],
        pred,
        train$WTMEC2YR[valid]
      )
      
      results <- rbind(results, data.frame(
        repeat_id = r, fold = k,
        RMSE = scores["RMSE"],
        MAE = scores["MAE"],
        R2 = scores["R2"]
      ))
    }
  }
  
  results
}

# Compare models
cv <- do.call(rbind, lapply(names(models), function(name) {
  data.frame(model = name, cross_validate(models[[name]]))
}))

cv_table <- aggregate(cbind(RMSE, MAE, R2) ~ model, cv, mean)
print(cv_table)

write.csv(cv_table,
          file.path(output_dir, "05_cv_model_comparison.csv"),
          row.names = FALSE)

p_cv <- ggplot(cv_table, aes(reorder(model, RMSE), RMSE)) +
  geom_col(fill = "#187F84") +
  coord_flip() +
  theme_minimal() +
  labs(
    title = "Cross-validation comparison: Models 1–3",
    x = NULL,
    y = "Mean weighted CV RMSE"
  )

save_figure(p_cv, "05_cv_model_comparison.png", 10, 5)

# Evaluate Model 3 on the held-out test set
fit <- lm(form3, data = train, weights = WTMEC2YR)

test_results <- performance(
  test$dpq_score,
  predict(fit, newdata = test),
  test$WTMEC2YR
)

print(test_results)


# 12. Predictor Contribution: Drop-One Analysis
# --------------------------------------------------

predictors <- list(
  "Age" = "RIDAGEYR",
  "Sex" = "sex",
  "Race / ethnicity" = "race",
  "Income-to-poverty ratio" = "INDFMPIR",
  "Education" = "education",
  "Marital status" = "marital",
  "BMI" = "BMXBMI",
  "Sleep duration" = c("SLD012", "I(SLD012^2)"),
  "Physical activity" = "log_activity",
  "Employment" = "employment",
  "Household size" = "DMDHHSIZ"
)

# Full Model 3 cross-validation error
full_cv <- cross_validate(form3)$RMSE

# Remove one predictor at a time
drop_results <- lapply(names(predictors), function(name) {
  
  remaining <- setdiff(
    attr(terms(form3), "term.labels"),
    predictors[[name]]
  )
  
  reduced_formula <- reformulate(
    remaining, response = "dpq_score"
  )
  
  reduced_cv <- cross_validate(reduced_formula)$RMSE
  
  data.frame(
    predictor = name,
    delta = mean(reduced_cv - full_cv)
  )
})

drop_summary <- do.call(rbind, drop_results)
drop_summary <- drop_summary[order(-drop_summary$delta), ]

print(drop_summary)

write.csv(drop_summary,
          file.path(output_dir, "06_drop_one_CV_RMSE.csv"),
          row.names = FALSE)

p_drop <- ggplot(
  drop_summary,
  aes(reorder(predictor, delta), delta)
) +
  geom_col(fill = "#187F84") +
  geom_hline(yintercept = 0, color = "grey50") +
  coord_flip() +
  theme_minimal() +
  labs(
    title = "Predictor contribution to PHQ-9 prediction",
    x = NULL,
    y = "Change in CV RMSE when predictor is removed"
  )

save_figure(p_drop, "06_drop_one_predictor_CV_RMSE.png", 11, 7)


# 13. Model 3 Regression Diagnostics
# --------------------------------------------------

diagnostics <- data.frame(
  fitted = fitted(sleep_model),
  residual = residuals(sleep_model, type = "response")
)

# Residuals vs fitted
p_resid <- ggplot(diagnostics, aes(fitted, residual)) +
  geom_point(alpha = 0.2, size = 0.8, color = "#187F84") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_minimal() +
  labs(
    title = "Model 3: Residuals vs Fitted",
    x = "Fitted PHQ-9 Score",
    y = "Residuals"
  )

save_figure(p_resid, "07A_model3_residuals.png", 10, 6)

# Normal Q-Q plot
p_qq <- ggplot(diagnostics, aes(sample = residual)) +
  stat_qq(alpha = 0.25, color = "#187F84") +
  stat_qq_line(color = "#C17250") +
  theme_minimal() +
  labs(
    title = "Model 3: Normal Q-Q Plot",
    x = "Theoretical Quantiles",
    y = "Sample Quantiles"
  )

save_figure(p_qq, "07B_model3_QQ_plot.png", 10, 6)
