# =====================================================
# 0. Libraries 
# =====================================================
required_packages <- c(
  "tidyverse", "zoo", "lubridate", "BVAR",
  "forecast", "glmnet"
)

# Install automatically if missing
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

library(tidyverse)
library(zoo)
library(lubridate)
library(BVAR) 
library(forecast)
library(glmnet)

setwd("~/Documents/College/Project_Econometrics")

# =====================================================
# 1. Load data
# =====================================================
data_path <- "Data/2025-10-MD.csv"
fred <- read.csv(data_path)

# =====================================================
# 2. Extract t-codes (first row, drop sasdate)
# =====================================================
tcode_raw <- fred[1, -1]
names(tcode_raw) <- names(fred)[-1]

# =====================================================
# 3. Remove the t-code row AND the last incomplete row
# =====================================================
fred <- fred[-1, ]
fred <- fred[-nrow(fred), ]

# =====================================================
# 4. Convert date column
# =====================================================
fred$sasdate <- mdy(fred$sasdate)

# =====================================================
# 5. Convert all numeric columns
# =====================================================
fred[, -1] <- lapply(fred[, -1], \(x) as.numeric(as.character(x)))

# =====================================================
# 6. Plot CPI inflation 
# =====================================================

fred %>%
  arrange(sasdate) %>%
  mutate(infl = 100 * (CPIAUCSL / lag(CPIAUCSL) - 1)) %>%
  ggplot(aes(sasdate, infl)) +
  geom_line() +
  labs(
    title = "US CPI Inflation (Monthly % Change)",
    x = "Year", y = "Inflation (%)"
  ) +
  theme_minimal()

# =====================================================
# 6. Compute missing share for each variable
# =====================================================
na_frac <- sapply(fred %>% select(-sasdate), \(x) mean(is.na(x)))

# =====================================================
# 7. Select variables with < threshold missing OR target var
# =====================================================
threshold  <- 0.13
target_var <- "CPIAUCSL"

keep_vars <- names(na_frac)[
  (na_frac <= threshold) |
    (names(na_frac) == target_var)
]

# =====================================================
# 8. Subset dataset including date
# =====================================================
fred_clean <- fred %>%
  select(sasdate, all_of(keep_vars))

# =====================================================
# 9. Subset and align t-code vector with kept variables
# =====================================================
tcode <- tcode_raw[keep_vars]
tcode <- as.numeric(tcode)
names(tcode) <- keep_vars

# =====================================================
# 10. Prepare series for transformation
# =====================================================
fred_series <- fred_clean %>% select(-sasdate)

# =====================================================
# 11. Apply FRED-MD transformations
# =====================================================
fred_transformed <- fred_transform(
  data  = fred_series,
  type  = "fred_md",
  codes = tcode,
  na.rm = TRUE
)

cat("✔ Transformation complete. New dimensions:",
    nrow(fred_transformed), "x", ncol(fred_transformed), "\n")

# =====================================================
# 12. Insert Date (align transformed data with dates)
# =====================================================
fred_transformed <- cbind(
  sasdate = fred_clean$sasdate[(nrow(fred_clean) - nrow(fred_transformed) + 1):nrow(fred_clean)],
  fred_transformed
)

# =====================================================
# 13. Construct target variable y_t (CPI inflation)
#     Using RAW CPI (NOT transformed CPI)
# =====================================================
fred_model <- fred_clean %>%
  arrange(sasdate) %>%
  mutate(
    infl = 100 * (log(CPIAUCSL) - log(lag(CPIAUCSL)))
  ) %>%
  drop_na(infl)

# Align with transformed dataset dates
fred_model <- fred_model %>%
  filter(sasdate >= min(fred_transformed$sasdate))

# =====================================================
# 14. Build predictor matrix (remove all CPI variables)
# =====================================================
predictors <- fred_transformed %>%
  select(-sasdate) %>%
  select(-starts_with("CPI"))

# Final modeling dataset
model_df <- tibble(
  sasdate = fred_model$sasdate,
  y = fred_model$infl
) %>%
  bind_cols(predictors) %>%
  drop_na()

cat("Model dataset:", nrow(model_df), "rows,", ncol(model_df), "columns\n")

# =====================================================
# 15. Helper functions: RMSE, MAE, DM test
# =====================================================
rmse <- function(actual, forecast) {
  sqrt(mean((actual - forecast)^2, na.rm = TRUE))
}

mae <- function(actual, forecast) {
  mean(abs(actual - forecast), na.rm = TRUE)
}

# Simple Diebold–Mariano test for 1-step-ahead forecasts (squared error loss)
dm_test <- function(e_model, e_benchmark) {
  # e_* are forecast errors (actual - forecast)
  d <- e_benchmark^2 - e_model^2   # positive d => model better than benchmark
  d_bar <- mean(d)
  n <- length(d)
  sd_d <- sd(d)
  dm_stat <- d_bar / (sd_d / sqrt(n))
  p_value <- 2 * (1 - pnorm(abs(dm_stat)))
  list(statistic = dm_stat, p_value = p_value)
}

# =====================================================
# 16. Set up Out-of-Sample (OOS) period starting Jan 2000
#     Expanding window, 1-step-ahead forecasts
# =====================================================
oos_start_date <- as.Date("2000-01-01")
oos_start_idx  <- which(model_df$sasdate >= oos_start_date)[1]

if (is.na(oos_start_idx) || oos_start_idx <= 1) {
  stop("OOS start index is invalid. Check dates in model_df$sasdate.")
}

n <- nrow(model_df)
y <- model_df$y
X <- as.matrix(model_df %>% select(-sasdate, -y))

n_oos <- n - oos_start_idx + 1

# Initialize forecast vectors
fc_rw        <- rep(NA_real_, n_oos)
fc_mean      <- rep(NA_real_, n_oos)
fc_ar1       <- rep(NA_real_, n_oos)
fc_arp       <- rep(NA_real_, n_oos)
fc_adapt_en  <- rep(NA_real_, n_oos)

dates_oos    <- model_df$sasdate[oos_start_idx:n]
actual_y     <- y[oos_start_idx:n]

set.seed(123)  # for reproducible CV splits within glmnet

# =====================================================
# 17. Expanding-window forecasting loop (OOS)
# =====================================================
for (i in seq_len(n_oos)) {
  
  t_idx <- oos_start_idx + i - 1  # index of the forecasted observation
  train_idx <- 1:(t_idx - 1)      # use all data up to t-1
  
  y_train <- y[train_idx]
  X_train <- X[train_idx, , drop = FALSE]
  X_new   <- X[t_idx, , drop = FALSE]
  
  # -------------------------------
  # 17.1 Random Walk: forecast y_t as y_{t-1}
  # -------------------------------
  fc_rw[i] <- y[t_idx - 1]
  
  # -------------------------------
  # 17.2 Mean Model: mean of past inflation
  # -------------------------------
  fc_mean[i] <- mean(y_train, na.rm = TRUE)
  
  # -------------------------------
  # 17.3 AR(1) model
  # -------------------------------
  ar1_model <- Arima(y_train, order = c(1, 0, 0))
  fc_ar1[i] <- forecast(ar1_model, h = 1)$mean[1]
  
  # -------------------------------
  # 17.4 AR(p) selected by AIC (no seasonality)
  # -------------------------------
  arp_model <- auto.arima(y_train, seasonal = FALSE)
  fc_arp[i] <- forecast(arp_model, h = 1)$mean[1]
  
  # -------------------------------
  # 17.5 Adaptive Elastic Net
  #      Step 1: Initial Lasso to get weights
  #      Step 2: Elastic Net with penalty factors
  # -------------------------------
  
  # Step 1: initial Lasso with CV
  init_cv <- cv.glmnet(
    X_train, y_train,
    alpha = 1,
    standardize = TRUE
  )
  beta_init <- as.numeric(coef(init_cv, s = "lambda.min"))[-1]  # drop intercept
  
  # Avoid division by zero
  weights <- 1 / (abs(beta_init) + 1e-6)
  
  # Step 2: Adaptive Elastic Net (alpha = 0.5)
  adaptive_cv <- cv.glmnet(
    X_train, y_train,
    alpha = 0.5,
    penalty.factor = weights,
    standardize = TRUE
  )
  
  fc_adapt_en[i] <- as.numeric(
    predict(adaptive_cv, s = "lambda.min", newx = X_new)
  )
  
  if (i %% 50 == 0) {
    cat("... generated OOS forecasts for", i, "months\n")
  }
}

cat("✔ Out-of-sample forecasting complete. OOS observations:", n_oos, "\n")

# =====================================================
# 18. Forecast accuracy: RMSE & MAE
# =====================================================
results_oos <- tibble(
  Model = c("Random Walk", "Mean", "AR(1)", "AR(p)", "Adaptive Elastic Net"),
  RMSE  = c(
    rmse(actual_y, fc_rw),
    rmse(actual_y, fc_mean),
    rmse(actual_y, fc_ar1),
    rmse(actual_y, fc_arp),
    rmse(actual_y, fc_adapt_en)
  ),
  MAE   = c(
    mae(actual_y, fc_rw),
    mae(actual_y, fc_mean),
    mae(actual_y, fc_ar1),
    mae(actual_y, fc_arp),
    mae(actual_y, fc_adapt_en)
  )
)

cat("\n=== Out-of-Sample Forecast Performance (Jan 2000 onwards) ===\n")
print(results_oos %>% arrange(RMSE))

# =====================================================
# 19. Diebold–Mariano tests vs Adaptive Elastic Net
#     (positive statistic => Adaptive EN better than benchmark)
# =====================================================
err_adapt <- actual_y - fc_adapt_en
err_rw    <- actual_y - fc_rw
err_ar1   <- actual_y - fc_ar1
err_arp   <- actual_y - fc_arp
err_mean  <- actual_y - fc_mean

dm_rw   <- dm_test(err_adapt, err_rw)
dm_ar1  <- dm_test(err_adapt, err_ar1)
dm_arp  <- dm_test(err_adapt, err_arp)
dm_mean <- dm_test(err_adapt, err_mean)

cat("\n=== Diebold–Mariano tests (Adaptive EN vs Benchmark, squared error loss) ===\n")
cat("Adaptive EN vs Random Walk:  DM stat =", round(dm_rw$statistic, 3),
    " p-value =", round(dm_rw$p_value, 4), "\n")
cat("Adaptive EN vs Mean Model:   DM stat =", round(dm_mean$statistic, 3),
    " p-value =", round(dm_mean$p_value, 4), "\n")
cat("Adaptive EN vs AR(1):        DM stat =", round(dm_ar1$statistic, 3),
    " p-value =", round(dm_ar1$p_value, 4), "\n")
cat("Adaptive EN vs AR(p):        DM stat =", round(dm_arp$statistic, 3),
    " p-value =", round(dm_arp$p_value, 4), "\n")

# =====================================================
# 20. Plot: Actual vs Adaptive Elastic Net Forecast (OOS)
# =====================================================
plot_df <- tibble(
  sasdate   = dates_oos,
  actual    = actual_y,
  adaptive  = fc_adapt_en,
  mean_model     = fc_mean,
  ar_1     = fc_ar1,
  ar_p      = fc_arp,
  rw        = fc_rw
)

ggplot(plot_df, aes(x = sasdate)) +
  geom_line(aes(y = actual), linewidth = 1, alpha = 0.9) +
  geom_line(aes(y = adaptive), , color = "blue" , linetype = "dashed") +
  labs(
    title = "US CPI Inflation: Actual vs Adaptive Elastic Net Forecast",
    x = "Date",
    y = "Monthly CPI inflation (log difference × 100)",
    caption = "Out-of-sample 1-step-ahead forecasts, expanding window starting Jan 2000"
  ) +
  theme_minimal()

# =====================================================
# 21. Plot: Actual vs Random walk
# =====================================================

ggplot(plot_df, aes(x = sasdate)) +
  geom_line(aes(y = actual), linewidth = 1, alpha = 0.9) +
  geom_line(aes(y = rw), , color = "red" , linetype = "dashed") +
  labs(
    title = "US CPI Inflation: Actual vs Random walk Forecast",
    x = "Date",
    y = "Monthly CPI inflation (log difference × 100)",
    caption = "Out-of-sample 1-step-ahead forecasts, expanding window starting Jan 2000"
  ) +
  theme_minimal()
# =====================================================
# 21. Plot: Actual vs Mean Model
# =====================================================

ggplot(plot_df, aes(x = sasdate)) +
  geom_line(aes(y = actual), linewidth = 1, alpha = 0.9) +
  geom_line(aes(y = mean_model), , color = "red" , linetype = "dashed") +
  labs(
    title = "US CPI Inflation: Actual vs Mean model Forecast",
    x = "Date",
    y = "Monthly CPI inflation (log difference × 100)",
    caption = "Out-of-sample 1-step-ahead forecasts, expanding window starting Jan 2000"
  ) +
  theme_minimal()

# =====================================================
# 21. Plot: Actual vs AR1 Model
# =====================================================

ggplot(plot_df, aes(x = sasdate)) +
  geom_line(aes(y = actual), linewidth = 1, alpha = 0.9) +
  geom_line(aes(y = ar_1), , color = "red" , linetype = "dashed") +
  labs(
    title = "US CPI Inflation: Actual vs AR1 Forecast",
    x = "Date",
    y = "Monthly CPI inflation (log difference × 100)",
    caption = "Out-of-sample 1-step-ahead forecasts, expanding window starting Jan 2000"
  ) +
  theme_minimal()

# =====================================================
# 21. Plot: Actual vs AR(p) Model
# =====================================================

ggplot(plot_df, aes(x = sasdate)) +
  geom_line(aes(y = actual), linewidth = 1, alpha = 0.9) +
  geom_line(aes(y = ar_p), , color = "red" , linetype = "dashed") +
  labs(
    title = "US CPI Inflation: Actual vs AR(p) Forecast",
    x = "Date",
    y = "Monthly CPI inflation (log difference × 100)",
    caption = "Out-of-sample 1-step-ahead forecasts, expanding window starting Jan 2000"
  ) +
  theme_minimal()


