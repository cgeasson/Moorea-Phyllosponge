# Load libraries
library(ggplot2)

# 1. Prepare Data (NPP as 'x', P:R as 'y')
sponge_data <- data.frame(
  PR_ratio = c(3.39, 3.09, 3.41, 4.83, 2.97, 2.22, 3.92),
  P_ug = c(11.78, 6.09, 6.09, 4.75, 9.13, 7.69, 4.22)
)

# 2. Build the Models
model_linear <- lm(PR_ratio ~ P_ug, data = sponge_data)
model_poly   <- lm(PR_ratio ~ poly(P_ug, 2), data = sponge_data)
model_log    <- lm(PR_ratio ~ log(P_ug), data = sponge_data)
summary(model_linear)
summary(model_poly)
summary(model_log)

# 3. Create the Visualization
ggplot(sponge_data, aes(x = P_ug, y = PR_ratio)) +
  geom_point(size = 3) +
  # Linear Trendline (Red)
  geom_smooth(method = "lm", formula = y ~ x, color = "red", se = FALSE, aes(fill = "Linear")) +
  # Polynomial Trendline (Blue)
  geom_smooth(method = "lm", formula = y ~ poly(x, 2), color = "blue", se = FALSE, aes(fill = "Polynomial")) +
  # Logarithmic Trendline (Green)
  geom_smooth(method = "lm", formula = y ~ log(x), color = "green", se = FALSE, aes(fill = "Logarithmic")) +
  labs(
    title = "Predicting P:R Ratio from NPP ",
    x = "PNPP (umol O2 h-1 g sponge-1)",
    y = "P:R Ratio",
    subtitle = "Comparing Linear (Red), Polynomial (Blue), and Logarithmic (Green) fits"
  ) +
  theme_minimal()

# 4. How to Predict
# Example: Predict the P:R ratio for a Phosphorus value of 200 ug - individual values
new_data <- data.frame(P_ug = 9.9)

prediction_linear <- predict(model_linear, new_data)
prediction_poly   <- predict(model_poly, new_data)
prediction_log <- predict(model_log, new_data)

cat("Predicted P:R for 9.9ug (Linear):", prediction_linear, "\n")
cat("Predicted P:R for 9.9ug (Polynomial):", prediction_poly, "\n")
cat("Predicted P:R for 9.9ug (Polynomial):", prediction_log, "\n")

summary(model_linear)
summary(model_poly)
summary(model_log)

# 3. Get prediction with a 95% Prediction Interval
# This tells you the range where a single new sponge sample would likely fall
pred_pi <- predict(model_linear, new_data, interval = "prediction", level = 0.95)
pred_pi
# 4. Get prediction with a 95% Confidence Interval
# This tells you the range where the true average P:R ratio lies
pred_ci <- predict(model_linear, new_data, interval = "confidence", level = 0.95)

# 5. Extract Standard Error
pred_se <- predict(model_linear, new_data, se.fit = TRUE)

# Print results
print("--- Prediction Interval (Individual Sample Uncertainty) ---")
print(pred_pi)

print("--- Confidence Interval (Average Relationship Uncertainty) ---")
print(pred_ci)

print("--- Standard Error of the Fit ---")
print(pred_se$se.fit)



# Load libraries
library(ggplot2)

# 1. Original Data - From Cheshire and Wilkinson 1991
# 1. Original Data
sponge_data <- data.frame(
  PR_ratio = c(3.39, 3.09, 3.41, 4.83, 2.97, 2.22, 3.92),
  P_ug = c(11.78, 6.09, 6.09, 4.75, 9.13, 7.69, 4.22)
)

# 2. Build the Models 
# Changed P_umol to P_ug to match the data frame column name
model_linear <- lm(PR_ratio ~ P_ug, data = sponge_data)
model_poly   <- lm(PR_ratio ~ poly(P_ug, 2), data = sponge_data)
model_log    <- lm(PR_ratio ~ log(P_ug), data = sponge_data)

# 3. Define multiple NPP values for prediction
predict_values <- c(11.24, 7.32, 9.79) 

# Generate predictions
# Note: newdata MUST contain the column name used in the model (P_ug)
raw_preds <- predict(model_poly, 
                     newdata = data.frame(P_ug = predict_values), 
                     se.fit = TRUE)

# View results
print(raw_preds$fit)

# Organize into a data frame for plotting
multi_preds_df <- data.frame(
  P_ug = predict_values,
  PR_ratio = raw_preds$fit,
  se = raw_preds$se.fit
)

# 4. Create the Graph
ggplot(sponge_data, aes(x = P_ug, y = PR_ratio)) +
  # Original data points
  geom_point(alpha = 0.5, size = 3) +
  
  # The Quadratic Trendline
  geom_smooth(method = "lm", formula = y ~ poly(x, 2), 
              color = "blue", se = FALSE, linewidth = 0.5) +
  
  # Multiple Predicted Points (Red Diamonds)
  geom_point(data = multi_preds_df, color = "red", size = 4, shape = 18) +
  
  # Error Bars for all predicted points
  geom_errorbar(data = multi_preds_df, 
                aes(ymin = PR_ratio - se, ymax = PR_ratio + se), 
                width = .25, color = "red", linewidth = 0.8) +
  
  # Label the predicted points specifically
  geom_text(data = multi_preds_df, 
            aes(label = round(PR_ratio, 2)), 
            vjust = -8, color = "black", fontface = "bold") +
  
  labs(
    title = "Sponge P:R Ratio Predictions",
    subtitle = "Blue line = Quadratic Fit | Red points = Predictions (±1 SE)",
    x = "NPP: ug O2 hr-1 g sponge-1",
    y = "P:R Ratio"
  ) +
  theme_minimal()

#######################################
# 2. Fit the Linear Model
# PR_ratio predicted by P_ug
#model_linear <- lm(PR_ratio ~ P_ug, data = sponge_data)

# 3. Define the Phosphorus values you want to predict
#predict_values <- c(175, 250, 325) 

# Generate predictions and Standard Error (se.fit)
raw_preds.l <- predict(model_linear, 
                     newdata = data.frame(P_ug = predict_values), 
                     se.fit = TRUE)

# Organize into a data frame for the plot
multi_preds_df.l <- data.frame(
  P_ug = predict_values,
  PR_ratio = raw_preds.l$fit,
  se = raw_preds.l$se.fit
)

# 4. Create the Graph
ggplot(sponge_data, aes(x = P_ug, y = PR_ratio)) +
  # Original sponge data
  geom_point(alpha = 0.5, size = 3) +
  
  # Linear Trendline (formula = y ~ x)
  geom_smooth(method = "lm", formula = y ~ x, 
              color = "darkred", se = FALSE, linewidth = 0.5) +
  
  # Predicted Points (Blue Diamonds this time to distinguish from the line)
  geom_point(data = multi_preds_df.l, color = "blue", size = 4, shape = 18) +
  
  # Error Bars (±1 SE)
  geom_errorbar(data = multi_preds_df.l, 
                aes(ymin = PR_ratio - se, ymax = PR_ratio + se), 
                width = .25, color = "blue", linewidth = 0.5) +
  
  # Add value labels
  geom_text(data = multi_preds_df.l, 
            aes(label = round(PR_ratio, 2)), 
            vjust = -1.5, color = "blue", fontface = "bold") +
  
  labs(
    title = "Sponge P:R Ratio Predictions",
    subtitle = "Blue line = Quadratic Fit | Red points = Predictions (±1 SE)",
    x = "NPP: ug O2 hr-1 g sponge-1",
    y = "P:R Ratio"
  ) +
  theme_minimal()
