### Analysis of non-microbiome data


library(vegan)
library(FSA)

dat<-read.csv("Supp_Table_5.csv", header=T)


head(dat)
## Checking for normality and assessing differences
## Chlorophyll a
shapiro_results.chla <- tapply(dat$chl.a, dat$Site, shapiro.test)
print(shapiro_results.chla)
chla.aov<-aov(dat$chl.a~dat$Site)
summary(chla.aov)
TukeyHSD(chla.aov)

## delta 15N
shapiro_results.d15N <- tapply(dat$d15N, dat$Site, shapiro.test)
print(shapiro_results.d15N)
d15N.aov<-aov(dat$d15N~dat$Site)
summary(d15N.aov)
TukeyHSD(d15N.aov)

## delta 13C
shapiro_results.d13C <- tapply(dat$d13C, dat$Site, shapiro.test)
print(shapiro_results.d13C)
d13C.aov<-aov(dat$d13C~dat$Site)
summary(d13C.aov)
TukeyHSD(d13C.aov)

## Net primary productivity corrected by sponge dry weight
shapiro_results.NPP <- tapply(dat$NPP.Dry.Weight, dat$Site, shapiro.test)
print(shapiro_results.NPP) # 2 of 3 groups not normal - proceed with non-parametric test
kruskal.test(dat$NPP.Dry.Weight~dat$Site)
# Dunn's Test for posthoc analysis
dunn_results.NPP <- dunnTest(NPP.Dry.Weight ~ Site, 
                         data = dat, 
                         method = "bh") # "bh" is the Benjamini-Hochberg adjustment
print(dunn_results.NPP)

## Net photosynthetic carbon fixation per gram of sponge
shapiro_results.PnetC <- tapply(dat$PnetC_g_sponge, dat$Site, shapiro.test)
print(shapiro_results.PnetC)
kruskal.test(dat$PnetC_g_sponge~dat$Site)
# Dunn's Test for posthoc analysis
dunn_results.Pnet <- dunnTest(PnetC_g_sponge ~ Site, 
                         data = dat, 
                         method = "bh") # "bh" is the Benjamini-Hochberg adjustment
print(dunn_results.Pnet)


## so this is exactly the same as NPP.
aggregate(x = dat$PnetC_g_sponge, by = list(dat$Site), FUN = mean, na.rm = TRUE)
aggregate(x = dat$PnetC_g_sponge, by = list(dat$Site), FUN = sd, na.rm = TRUE)


## plots

library(ggplot2)

ggplot(dat, aes(x = Site, y = NPP.Dry.Weight, fill = Site)) +
  stat_summary(geom = "bar", fun.data = mean_se, color = "black") + # Bar heights are means, calculated internally
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) + # Error bars are mean +/- SE
  scale_fill_viridis_d(option = "E", begin = 0.1, end = 0.8) +
  labs(x = "Site", y = "Net Primary Productivity per gram sponge") +
  theme_minimal()

ggplot(dat, aes(x = Site, y = PnetC_g_sponge, fill = Site)) +
  stat_summary(geom = "bar", fun.data = mean_se, color = "black") + # Bar heights are means, calculated internally
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) + # Error bars are mean +/- SE
  scale_fill_viridis_d(option = "E", begin = 0.1, end = 0.8) +
  labs(x = "Site", y = expression(paste(mu, "mol C ", g^-1, " ", h^-1))) +
  theme_minimal()

ggplot(dat, aes(x = Site, y = chl.a, fill = Site)) +
  stat_summary(geom = "bar", fun.data = mean_se, color = "black") + # Bar heights are means, calculated internally
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) + # Error bars are mean +/- SE
  scale_fill_viridis_d(option = "E", begin = 0.1, end = 0.8) +
  labs(x = "Site", y = "Milligrams of Chlorophyll a per gram of sponge") +
  theme_minimal()

ggplot(dat, aes(x = Site, y = d15N, fill = Site)) +
  stat_summary(geom = "bar", fun.data = mean_se, color = "black") + # Bar heights are means, calculated internally
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) + # Error bars are mean +/- SE
  scale_fill_viridis_d(option = "E", begin = 0.1, end = 0.8) +
  labs(x = "Site", y = "delta 15N") +
  theme_minimal()

ggplot(dat, aes(x = Site, y = d13C, fill = Site)) +
  stat_summary(geom = "bar", fun.data = mean_se, color = "black") + # Bar heights are means, calculated internally
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) + # Error bars are mean +/- SE
  scale_fill_viridis_d(option = "E", begin = 0.1, end = 0.8) +
  labs(x = "Site", y = "delta 13C") +
  theme_minimal()

## least squares regression model
NPP_15N<-lm(dat$NPP.Dry.Weight~dat$d15N)
print(NPP_15N)
summary(NPP_15N)
NPP_13C<-lm(dat$NPP.Dry.Weight~dat$d13C)
print(NPP_13C)
summary(NPP_13C)
NPP_chla<-lm(dat$NPP.Dry.Weight~dat$chl.a)
print(NPP_chla)
summary(NPP_chla)
d13C_15N<-lm(dat$d13C~dat$d15N)
print(d13C_15N)
summary(d13C_15N)

library(ggplot2)
library(patchwork) # For combining the plots into one figure

# A helper function to save you from writing the same code 4 times
create_regression_plot <- function(data, x_var, y_var, x_label, y_label, color_hex) {
  ggplot(data, aes_string(x = x_var, y = y_var)) +
    geom_smooth(method = "lm", color = "black", linewidth = 0.8, fill = "gray90") +
    geom_point(color = color_hex, size = 3, alpha = 0.7) +
    labs(x = x_label, y = y_label) +
    theme_classic() +
    theme(
      axis.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "gray95")
    )
}

# 1. NPP vs d15N
p1 <- create_regression_plot(dat, "d15N", "NPP.Dry.Weight", 
                             expression(delta^{15}*N), "NPP (Dry Weight)", "#2c7bb6")

# 2. NPP vs d13C
p2 <- create_regression_plot(dat, "d13C", "NPP.Dry.Weight", 
                             expression(delta^{13}*C), "NPP (Dry Weight)", "#d7191c")

# 3. NPP vs Chl-a
p3 <- create_regression_plot(dat, "chl.a", "NPP.Dry.Weight", 
                             "Chlorophyll-a", "NPP (Dry Weight)", "#1a9641")

# 4. d13C vs d15N
p4 <- create_regression_plot(dat, "d15N", "d13C", 
                             expression(delta^{15}*N), expression(delta^{13}*C), "#fdae61")

# Combine them into a 2x2 grid
(p1 | p2) / (p3 | p4) + 
  plot_annotation(title = 'Drivers of Sponge Net Primary Productivity',
                  subtitle = 'Least Squares Regression Analysis',
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

## another way with R2
library(ggplot2)
library(ggpubr)
library(gridExtra)

# Helper function using the standard R2 (rr.label)
create_r2_plot <- function(data, x_var, y_var, x_label, y_label, color_hex) {
  ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    geom_smooth(method = "lm", color = "black", linewidth = 0.8, fill = "gray90") +
    geom_point(color = color_hex, size = 3, alpha = 0.7) +
    
    # Standard R2 is 'rr.label'
    stat_cor(aes(label = paste(after_stat(rr.label), 
                               after_stat(p.label), 
                               sep = "~`,`~")), 
             label.x.npc = "left", label.y.npc = "top") + 
    
    labs(x = x_label, y = y_label) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"))
}

# Generate the 4 plots
p1 <- create_r2_plot(dat, "d15N", "NPP.Dry.Weight", expression(delta^{15}*N), "NPP (Dry Weight)", "#2c7bb6")
p2 <- create_r2_plot(dat, "d13C", "NPP.Dry.Weight", expression(delta^{13}*C), "NPP (Dry Weight)", "#d7191c")
p3 <- create_r2_plot(dat, "chl.a", "NPP.Dry.Weight", "Chlorophyll-a", "NPP (Dry Weight)", "#1a9641")
p4 <- create_r2_plot(dat, "d15N", "d13C", expression(delta^{15}*N), expression(delta^{13}*C), "#fdae61")

# Arrange the final figure
grid.arrange(p1, p2, p3, p4, ncol = 2)
