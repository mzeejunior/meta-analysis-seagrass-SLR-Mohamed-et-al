install.packages("Metrics")

library(dplyr)
library(ggplot2)
library(ggpubr)
library(lubridate)
library(ggsci)
library(RColorBrewer)
library(viridisLite)
library(viridis)
library(lattice)
library(car)
library(tidyverse)
library(gridExtra)
library(esc)
library(car)
library(multcomp)
library(metafor)
library(patchwork)
library(mgcv)
library(ggbeeswarm)
library(broom)
library(purrr)
library(FSA)  # For dunnTest function
library(emmeans)
library(Metrics)

data<-read.table("data.csv",header=T,sep=",")
attach(data)

 
#### filter data to remove seasonal variability
filtered_data <- data %>%
  filter(!Variability %in% c('seasonal'))  ### variability %in% c('seasonal') creates a logical vector that is TRUE for rows where variability is seasonal. the !negates the vector seasonal 

###summary statistics
group_summary <- filtered_data %>%
  group_by(Treatment) %>%
  summarise(
    mean_pH = mean(Mean.pH, na.rm = TRUE),
    count_pH = sum(!is.na(Mean.pH)),  # Count non-missing pH values
    mean_range_pH = mean(pH.Range, na.rm = TRUE),
    count_pH_range = sum(!is.na(pH.Range)),
    sd_pH = sd(Mean.pH, na.rm = TRUE),
    sd_range_pH = sd(pH.Range, na.rm = TRUE),
    
    mean_DO = mean(mean.DO.mg.l, na.rm = TRUE),
    count_DO = sum(!is.na(mean.DO.mg.l)),  # Count non-missing DO values
    mean_range_DO = mean(DO.range.mg.l, na.rm = TRUE),
    count_DO_range = sum(!is.na(DO.range.mg.l)),
    sd_DO = sd(mean.DO.mg.l, na.rm = TRUE),
    sd_range_DO = sd(DO.range.mg.l, na.rm = TRUE)
  )
print(group_summary) ####view summary statistics

write.csv(group_summary, "filtered_group_summary_statistics.csv", row.names = FALSE)

# Test for normality of each variable
shapiro.test(filtered_data$Mean.pH)  ###### data is not normal as p<0.05 
shapiro.test(filtered_data$mean.DO.mg.l) ###### data is normal as p>0.05 p=0.769


###checking difference in pH for the treatments
kruskal.test(Mean.pH ~ Treatment, data = filtered_data) #####p < 0.05, suggests that there is a significant difference in mean pH among at least one of the treatment groups.

# Run post-hoc Dunn's test with Bonferroni correction
dunnTest(Mean.pH ~ Treatment, data = filtered_data, method = "bonferroni") ### pH in Seagrass is significantly different compared to unvegetated areas (p = 0.0087); Other vegetated habitats do not significantly differ from seagrass or unvegetated areas.

### ANCOVA test with pH, DO and Treatment -want to check if DO influences pH including interaction term
v<-lm(Mean.pH~mean.DO.mg.l*Treatment, data = filtered_data)
summary(v)
anova(v)  #### anova table from the model - model is good and showing significance effect of DO on pH as well as habitat type (Treatment) in influencing pH-average pH changes with habitat


# Re-running ANCOVA without interaction as it was not significant
v2 <- lm(Mean.pH ~ mean.DO.mg.l + Treatment, data = filtered_data)

# Display results
summary(v2)
anova(v2)

plot(v2,1) ### diagnostic residual plot
plot(v2,2)

####post-hoc test for the the three treatments
posthoc <- emmeans(v2, pairwise ~ Treatment, adjust = "tukey")
summary(posthoc)

anova(v2, v)  # Tests if interaction terms significantly improve fit

##### checking for difference in mean DO for the different treatments
d = aov(mean.DO.mg.l ~ Treatment, data = filtered_data) 
anova(d)

###### Scatter plot (Figure 4)
scatterplot<- ggplot(filtered_data, aes(x=mean.DO.mg.l, y=Mean.pH, shape=Treatment, color = Treatment,)) +
  geom_point(size=2)+
  labs(title="(A) Mean pH plotted against mean DO",
       x="DO concentration mg/L", y = "pH")+
  scale_x_continuous(
    minor_breaks = waiver() # Automatically determine minor breaks
  ) +
  scale_y_continuous(
    minor_breaks = waiver() # Automatically determine minor breaks
  ) +
  theme_classic()+
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE)+
  theme(
    plot.title = element_text(size = 20, hjust = 0.5), # Center title and increase size
    axis.title.x = element_text(size = 15),           # Increase x-axis title font size
    axis.title.y = element_text(size = 15),           # Increase y-axis title font size
    axis.text.x = element_text(size = 12),            # Increase x-axis text font size
    axis.text.y = element_text(size = 12),            # Increase y-axis text font size
    legend.title = element_text(size = 15),            # Increase legend title font size
    legend.text = element_text(size = 12),              # Increase legend text font size
    text = element_text(size = 10, face = "plain", color = "black"),
    axis.text = element_text(color = "black"),
    panel.grid.minor = element_line(color = "gray80", size = 0.5)# make minor grid lines visible
  )

scatterplot  #### scatterplot for pH against DO per treatment

ggsave("pH plotted against DO with grids.png", height = 5, width = 10, dpi = 900)


##### Clean the data by removing outliers
remove_outliers <- function(df, colname) {
  Q1 <- quantile(df[[colname]], 0.25, na.rm = TRUE)
  Q3 <- quantile(df[[colname]], 0.75, na.rm = TRUE)
  IQR <- Q3 - Q1
  df <- df %>% filter(df[[colname]] >= (Q1 - 1.5 * IQR) & df[[colname]] <= (Q3 + 1.5 * IQR))
  return(df)
}

# Remove outliers from 'pH range'
no_outliers_pH_data <- remove_outliers(filtered_data, 'pH.Range')

# Remove outliers from 'DO range'
no_outliers_DO_data <- remove_outliers(filtered_data, 'DO.range.mg.l')


####check normality of the pH range and DO range data
shapiro.test(no_outliers_pH_data$pH.Range)  ###### data is not normal as p<0.05  
shapiro.test(no_outliers_DO_data$DO.range.mg.l) ###### data is not normal as p<0.05 


###summary statistics
group_summary <- no_outliers_DO_data %>%
  group_by(Treatment) %>%
  summarise(
    mean_DO = mean(mean.DO.mg.l, na.rm = TRUE),
    count_DO = sum(!is.na(mean.DO.mg.l)),  # Count non-missing DO values
    mean_range_DO = mean(DO.range.mg.l, na.rm = TRUE),
    count_DO_range = sum(!is.na(DO.range.mg.l)),
    sd_DO = sd(mean.DO.mg.l, na.rm = TRUE),
    sd_range_DO = sd(DO.range.mg.l, na.rm = TRUE)
  )
print(group_summary)


###checking difference in pH range and DO range for the treatments
kruskal.test(pH.Range ~ Treatment, data = no_outliers_pH_data) #### there is a significance different in pH range between the treatments as p<0.05, p=0.015
kruskal.test(DO.range.mg.l ~ Treatment, data = no_outliers_DO_data) #### no significance difference

#####checking for the difference in pH range between the groups using a post-hoc Tukey test
k<-aov(pH.Range ~ Treatment, data = no_outliers_pH_data)
TukeyHSD(k)

dunnTest(pH.Range ~ Treatment, data = no_outliers_pH_data, method = "bonferroni") 

# Create the beeswarm plot for pH range (figure 4b)
dotplot_pH <- no_outliers_pH_data %>% 
  ggplot(aes(x = Treatment, y = pH.Range)) +
  ggbeeswarm::geom_quasirandom(
    shape = 21, color = "white", 
    alpha = 0.8, size = 3,
    aes(fill = Treatment)
  ) +
  scale_color_discrete(name = "Treatment") +
  scale_y_continuous(breaks = seq(0, 1.6, by = 0.2),  # Major ticks
                     minor_breaks = seq(0, 2, by=0.1) #secondary ticks
  )+
  labs(x = "Treatment",
       y = "pH range")+
  theme_classic() +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5), # Center title and increase size
    axis.title.x = element_text(size = 10),           # Increase x-axis title font size
    axis.title.y = element_text(size = 10),           # Increase y-axis title font size
    axis.text.x = element_text(size = 9),            # Increase x-axis text font size
    axis.text.y = element_text(size = 9),
    text = element_text(size = 12, face = "plain", color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "none",
    panel.grid.minor = element_line(color = "gray80", size = 0.3)
  ) +
  ggtitle("(B) pH range between the groups")

dotplot_pH

# Create the beeswarm plot for DO range (figure 4c)
dotplot_DO <- no_outliers_DO_data %>% 
  ggplot(aes(x = Treatment, y = DO.range.mg.l)) +
  ggbeeswarm::geom_quasirandom(
    shape = 21, color = "white", 
    alpha = 0.8, size = 3,
    aes(fill = Treatment)
  ) +
  scale_color_discrete(name = "Treatment") +
  scale_y_continuous(breaks = seq(0, 20, by = 4),  # Major ticks 
                     minor_breaks = seq(0, 20, by=2) #secondary ticks
  )+
  labs(x = "Treatment",
       y = "DO range mg/l")+
  theme_classic() +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5), # Center title and increase size
    axis.title.x = element_text(size = 10),           # Increase x-axis title font size
    axis.title.y = element_text(size = 10),           # Increase y-axis title font size
    axis.text.x = element_text(size = 9),            # Increase x-axis text font size
    axis.text.y = element_text(size = 9),
    text = element_text(size = 12, face = "plain", color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "none",
    panel.grid.minor = element_line(color = "gray80", size = 0.3)
  ) +
  ggtitle("(C) DO range between the groups")

dotplot_DO

scatterplot / (dotplot_pH | dotplot_DO) ### combined plot


ggsave("combined plots_with grids.png", height = 8, width = 10) ### plot saved.


####effect size analysis
filtered_data %>%
  group_by(Treatment) %>%
  summarise(pH = mean(Mean.pH, na.rm = TRUE))

filtered_data %>%
  group_by(Treatment) %>%
  summarise(pH = sd(Mean.pH, na.rm = TRUE))


non_na_count <- filtered_data %>%                                   # Count non-NA values by group
  group_by(Treatment) %>%
  dplyr::summarize(non_na = sum(!is.na(Mean.pH)))
non_na_count      

esc_mean_sd(grp1m = 8.11, grp2m = 8.0, 
            grp1sd = 0.3, grp2sd = 0.19, 
            grp1n = 99, grp2n = 34,)  # cohen's D effect size between seagrass and unvegetated sites

esc_mean_sd(grp1m = 8.11, grp2m = 7.99, 
            grp1sd = 0.3, grp2sd = 0.24, 
            grp1n = 99, grp2n = 19,)  # cohen's D effect size between seagrass and other vegetated habitat sites

esc_mean_sd(grp1m = 8.0, grp2m = 7.99, 
            grp1sd = 0.19, grp2sd = 0.24, 
            grp1n = 34, grp2n = 19,)  # cohen's D effect size between unvegetated and other habitat sites


###H+ analysis 
# Remove outliers from 'percentage H elevation'
no_outliers_H_elevation_data <- remove_outliers(filtered_data, 'percentage.H.elevation')

# Remove outliers from 'percentage H reduction'
no_outliers_H_reduction_data <- remove_outliers(filtered_data, 'percentage.H.reduction')


no_outliers_H_elevation_data %>%
  group_by(Treatment) %>%
  summarise(H = mean(percentage.H.elevation, na.rm = TRUE))

no_outliers_H_reduction_data %>%
  group_by(Treatment) %>%
  summarise(H = mean(percentage.H.reduction, na.rm = TRUE))

shapiro.test(no_outliers_H_elevation_data$percentage.H.elevation)
shapiro.test(no_outliers_H_reduction_data$percentage.H.reduction)

kruskal.test(percentage.H.elevation~Treatment, data=no_outliers_H_elevation_data)
kruskal.test(percentage.H.reduction~Treatment, data = no_outliers_H_reduction_data)

dunnTest(percentage.H.reduction ~ Treatment, data = no_outliers_H_reduction_data, method = "bonferroni")

###violin plot (Figure 6)
# Custom color assignment (swapping seagrass and other vegetated habitat colors)
custom_colors <- c("seagrass" = "#66c2a5",  
                   "other vegetated habitat" = "#fc8d62",  
                   "unvegetated" = "#8da0cb")  

# Violin plot with correctly applied title and y-axis label
p <- ggplot(no_outliers_H_reduction_data, aes(x = Treatment, y = percentage.H.reduction, fill = Treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, width = 0.8) +  
  geom_boxplot(width = 0.15, color = "black", alpha = 0.7, outlier.shape = NA) +  
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +  
  theme_minimal() +  
  scale_fill_manual(values = custom_colors) +  # Apply swapped colors
  scale_y_continuous(limits = c(-100, 50)) +  # Keep y-axis scale from -100 to 50
  labs(
    title = "Daytime %H⁺ Reduction Across Treatments",  # Ensure title appears
    x = "Treatment",  
    y = "Percentage H⁺ Reduction (%)"  # Ensure y-axis label appears
  ) +  
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14, color = "black"),  # Ensure title appears
    axis.title.y = element_text(face = "bold", size = 12, color = "black"),  # Ensure y-axis label appears
    axis.title.x = element_text(face = "bold", size = 12, color = "black"),  # Ensure x-axis label appears
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black")
  )  

# Force the plot to render
print(p)

# Save the plot as a PNG file
ggsave("H_reduction_violin_plot.png", p, width = 8, height = 6, dpi = 300)


####analysis for DO

filtered_data %>%
  group_by(Treatment) %>%
  summarise(DO = mean(mean.DO.mg.l, na.rm = TRUE))

filtered_data %>%
  group_by(Treatment) %>%
  summarise(DO = sd(mean.DO.mg.l, na.rm = TRUE))


non_na_count2 <- filtered_data %>%                                   # Count non-NA values by group
  group_by(Treatment) %>%
  dplyr::summarize(non_na = sum(!is.na(mean.DO.mg.l)))
non_na_count2   

esc_mean_sd(grp1m = 7.73, grp2m = 7.6, 
            grp1sd = 1.12, grp2sd = 1.48, 
            grp1n = 31, grp2n = 101)              #####cohen d for DO between unvegetated sites and seagrass

esc_mean_sd(grp1m = 8.28, grp2m = 7.6, 
            grp1sd = 1.39, grp2sd = 1.48, 
            grp1n = 13, grp2n = 101)           #####cohen d for DO between other vegetated sites and seagrass

##### counting values under the Min Do column to check how many fall under 2mg/l, between 2-4mg/l and above 4mg/l
# Create a new column for the min DO category
Min_DO_catogirised_data <- filtered_data %>%
  mutate(min_DO_category = case_when(
    !is.na(min.DO) & min.DO < 2 ~ "<2",
    !is.na(min.DO) & min.DO >= 2 & min.DO <= 4 ~ "2-4",
    !is.na(min.DO) & min.DO > 4 ~ ">4",
    TRUE ~ "NA"
  ))

# Save the data frame to a CSV file
write.csv(Min_DO_catogirised_data, "do categorosed data.csv", row.names = FALSE)

# Count occurrences of each class in min_DO_category
min_DO_counts <- Min_DO_catogirised_data %>%
  group_by(Treatment, min_DO_category) %>%
  summarize(count = n(), .groups = 'drop')


# View the counts
print(min_DO_counts)

# Remove rows with NA in mean.pH or mean.DO.mg.l or Temperature or Salinity for multiple regression analysis
data_clean <- na.omit(data[, c("Mean.pH", "mean.DO.mg.l", "Temperature.mean","Salinity.mean", "Treatment")])

leveneTest(filtered_data$mean.DO.mg.l, data$Treatment)

filtered_data$Temperature.mean <- as.numeric(filtered_data$Temperature.mean)

##### Fit a multiple regression model with DO, Temp and Salinity as independent variables
x<- model <- lm(Mean.pH ~ mean.DO.mg.l + Temperature.mean + Salinity.mean, data = filtered_data)

# Display the summary of the model
summary(model)

#####Model with interaction terms
x1<-model<-lm(Mean.pH ~ mean.DO.mg.l * Temperature.mean + Salinity.mean, data = filtered_data)

summary(model)

###Quadratic effects
x2<-model<-lm(Mean.pH ~ mean.DO.mg.l + I(mean.DO.mg.l^2) + Temperature.mean + I(Temperature.mean^2) + Salinity.mean, 
              data = filtered_data)
summary(model)

###GAM model
x3<-model<-gam(Mean.pH ~ s(mean.DO.mg.l) + s(Temperature.mean) + s(Salinity.mean), 
               data = filtered_data)
summary(model)

plot(model, pages=1)
plot(model, pages = 1, scheme = 1)
plot(model, pages = 1, scheme = 2, shade = TRUE, all.terms = TRUE)

summary(x)$adj.r.squared  # Linear model
summary(x2)$adj.r.squared  # Quadratic model
summary(x3)$r.sq  # GAM model best model explaining 41% of variance in pH

AIC(x, x2, x3) ### GAM has lowest AIC (16.00) -provides best fit

# 1. Residual Plots
par(mfrow = c(2, 2))  # Arrange plots in a 2x2 grid
plot(x, which = 1)  # Linear Model Residuals
plot(x2, which = 1) # Quadratic Model Residuals
gam.check(x3)       # GAM Model Residuals

filtered_data_clean <- filtered_data[!is.na(filtered_data$Mean.pH), ]

filtered_data_clean <- model.frame(x)  # Extracts only rows used in `x`

length(filtered_data_clean$Mean.pH)  
length(predict(x))  
length(predict(x2))  
length(predict(x3))  

rmse_linear <- rmse(filtered_data_clean$Mean.pH, predict(x))
rmse_quadratic <- rmse(filtered_data_clean$Mean.pH, predict(x2))
rmse_gam <- rmse(filtered_data_clean$Mean.pH, predict(x3)) 

# Print RMSE values
rmse_linear
rmse_quadratic
rmse_gam

# Check residuals, QQ plots, and concurvity (collinearity)
gam.check(x3)  # Runs diagnostic plots for the GAM model

# Plot smooth functions of predictors
plot(x3, pages = 1, shade = TRUE, scale = 0)  # Single page smooth term plots


##### multiple regression for DO as dependent variable and treatment, temperature and salinity as independent variables.

#linear model
g<-model_do <- lm(mean.DO.mg.l~Treatment + Temperature.mean + Salinity.mean, data = filtered_data)

# Display the summary of the DO model
summary(model_do)

###GAM model
do_model <- gam(mean.DO.mg.l ~ s(Temperature.mean) + s(Salinity.mean) + Treatment, 
                data = filtered_data)
summary(do_model)
plot(do_model)

#plotting residuals
par(mfrow = c(1,1))  # Reset to a single plot layout
gam.check(do_model)

plot(residuals(do_model))

qqnorm(residuals(do_model))
qqline(residuals(do_model), col = "red")

##### including light as an independent variable for pH

# Remove rows with NA in mean.pH or mean.DO.mg.l or Temperature or Salinity or light
data_clean1 <- na.omit(data[, c("Mean.pH", "mean.DO.mg.l", "Temperature.mean","Salinity.mean", "light.umol.m.s")])

##### Fit a multiple regression model with DO, Temp and Salinity as independent variables
c<- model <- lm(Mean.pH ~ mean.DO.mg.l + Temperature.mean + Salinity.mean +light.umol.m.s, data = data_clean1)

summary(c)


