library(ggplot2)

# 1. Original Training Data
sponge_data <- data.frame(
  PR_ratio = c(3.39, 3.09, 3.41, 4.83, 2.97, 2.22, 3.92),
  P_ug = c(11.78, 6.09, 6.09, 4.75, 9.13, 7.69, 4.22)
)

# 2. Build the Polynomial Model
model_poly <- lm(PR_ratio ~ poly(P_ug, 2), data = sponge_data)
summary(model_poly)
model_linear <- lm(PR_ratio ~ P_ug, data = sponge_data)
summary(model_linear)
# 3. Your 26 NPP measurements
predict_values <- c(9.624135146, 8.715652141, 10.16948875, 12.69158382, 12.69158382,
                    6.940357073, 10.51116094, 6.156015613, 10.60919565, 9.934358996,
                    6.57931201, 6.738140872, 9.550733496, 5.845707252, 5.845707252,
                    5.720052298, 9.68979708, 6.000200095, 10.06088151, 10.06088151,
                    9.511375541, 15.98068754, 10.65867523, 15.89433337, 8.207818873,
                    9.580878015) 

group_labels <- c("Bay","Bay","Bay","Bay","Bay","Bay","Bay","Bay","Bay","ICR",
                  "ICR","ICR","ICR","ICR","ICR","ICR","ICR","ICR","Motu","Motu",
                  "Motu","Motu","Motu","Motu","Motu","Motu")

# Generate predictions
raw_preds <- predict(model_poly, 
                     newdata = data.frame(P_ug = predict_values), 
                     se.fit = TRUE)

# Individual predictions dataframe
multi_preds_df <- data.frame(
  P_ug = predict_values,
  PR_ratio = raw_preds$fit,
  se = raw_preds$se.fit,
  Group = group_labels
)

# Get mean P_ug per group
group_summary <- data.frame(
  Group = aggregate(P_ug ~ Group, data = multi_preds_df, FUN = mean)$Group,
  mean_P_ug = aggregate(P_ug ~ Group, data = multi_preds_df, FUN = mean)$P_ug
)

# Predict PR_ratio directly from mean P_ug (so points lie on the curve)
group_summary$mean_PR <- predict(model_poly, 
                                 newdata = data.frame(P_ug = group_summary$mean_P_ug))

# SE is now the SE of the individual P_ug values mapped through the curve
# Use the spread of individual predictions around the group mean prediction
group_summary$se_PR <- aggregate(PR_ratio ~ Group, data = multi_preds_df,
                                 FUN = function(x) sd(x)/sqrt(length(x)))$PR_ratio

# 4. Create the Graph
ggplot(sponge_data, aes(x = P_ug, y = PR_ratio)) +
  # A. THE ORIGINAL 1991 DATA (Black Circles)
  geom_point(size = 3, color = "black", shape = 17) + # Hollow circle for clarity
  # Original Study Trendline
  geom_smooth(method = "lm", formula = y ~ poly(x, 2), 
              color = "black", se = FALSE, linewidth = 0.5, linetype = "dashed") +
  
  # A. RAW PREDICTIONS (Individual samples)
  geom_errorbar(data = multi_preds_df, 
                aes(ymin = PR_ratio - se, ymax = PR_ratio + se, color = Group), 
                width = 0.1, alpha = 0.7) +
  geom_point(data = multi_preds_df, aes(color = Group), 
             size = 3, shape = 18, alpha = 0.7) +
  
  # B. GROUP MEANS (The Summary Points)
  geom_errorbar(data = group_summary, 
                aes(x = mean_P_ug, y = mean_PR, 
                    ymin = mean_PR - se_PR, ymax = mean_PR + se_PR, color = Group), 
                width = 0.2, linewidth = 1) + # Thicker bars for means
  geom_point(data = group_summary, 
             aes(x = mean_P_ug, y = mean_PR, color = Group), 
             size = 3, shape = 15) + # Large square for the Mean
  
  # C. LABELS (Updated to show only mean values)
  geom_text(data = group_summary, 
            aes(x = mean_P_ug, y = mean_PR, label = round(mean_PR, 2)), 
            vjust = -2, fontface = "bold", color = "black") +
  
  labs(
    title = "Sponge P:R Ratio: Mean Site Predictions",
    subtitle = "Large Squares = Group Mean ± SE | Small Diamonds = Individual Samples",
    x = expression(paste("NPP (", mu, "mol ", O[2], " ", hr^{-1}, " ", g^{-1}, ")")),
    y = "P:R Ratio",
    color = "Sample Group"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
