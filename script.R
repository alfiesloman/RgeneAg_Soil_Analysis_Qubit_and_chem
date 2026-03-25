#Load Packages
library(ggplot2)
library(tidyverse)
library(lme4)
library(sjPlot)
library(performance)
library(see)
library(emmeans)
library(readxl)

################################################################################
####################### RegenAG QC #############################################
################################################################################

regen_qc <- read.csv("C:/Users/as3243/Downloads/RgenenAG_16s - QC.csv")

clean_data <- regen_qc[regen_qc$Treatment != "-", ]
clean_data$Treatment_group <- sub("_R.*", "", clean_data$Treatment)

qubit_raw_plot <- ggplot(clean_data, aes(x = Treatment_group, y = qubit_conc)) +
  geom_boxplot(outlier.shape = NA, fill = "grey85") +
  geom_jitter(width = 0.15, size = 2.5, colour = "black") +
  theme_classic() +
  labs(
    x = "Treatment",
    y = "Qubit concentration"
  )

# Save as a high-quality PNG
ggsave(
  filename = "plots/qubit_concentration_boxplot.png",
  plot = qubit_raw_plot,
  width = 8,
  height = 6,
  dpi = 300
)

clean_data %>%
  group_by(Treatment_group) %>%
  summarise(
    mean = mean(qubit_conc),
    sd = sd(qubit_conc),
    CV = sd/mean * 100
  )

cv_data <- clean_data %>%
  group_by(Treatment_group) %>%
  summarise(
    mean_qubit = mean(qubit_conc, na.rm = TRUE),
    sd_qubit = sd(qubit_conc, na.rm = TRUE),
    CV = (sd_qubit / mean_qubit) * 100
  )


ggplot(cv_data, aes(x = Treatment_group, y = CV)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_classic() +
  labs(
    x = "Treatment",
    y = "Coefficient of variation (%)",
    title = "Replicate variability across treatments"
  )


################################################################################
########## Mixed effect model for RegenAg ######################################
################################################################################

# Create seperate columns for Block and Treatment
clean_data <- clean_data %>%
  mutate(
    Block =substr(Treatment_group, 1, 1),
    Treat_ID = substr(Treatment_group, 2,2)
  )

# Running the Mixed-effect model
# treat treat_id as a fixed effect and block as a random effect
# (1|Block) allows each block to have its own random intercept
model <- lmer(qubit_conc ~ Treat_ID + (1 | Block), data = clean_data)

library(broom.mixed)
LMM_tidy <- tidy(model)
write.csv(LMM_tidy, file = "stats_tests/LMM_treat_dna_tidy.csv", row.names = FALSE)

# Check the summary
LMM_treat_dna <- summary(model)
# Extract just the coefficients table
LMM_df <- as.data.frame(coef(summary(model)))

write.csv(LMM_df,
          file = "stats_tests/LMM_treat_dna.csv",
          row.names = TRUE) # Set to TRUE to keep the variable names!
# Generate the coefficient plot
dna_model_plot <- plot_model(model,
           type = "est",
           show.values = TRUE,
           value.offset = .3,
           title = "Effect of Treatments on DNA Concentration (Adjusted for Block)")

ggsave(
  filename = "plots/dna_model_plot.png",
  plot = dna_model_plot,
  width = 8,
  height = 6,
  dpi = 300
)

plot(model, main = "Residuals vs Fitted")
qqnorm(residuals(model))
qqline(residuals(model), col = "red")

# Calculate Estimated Marginal Means for Treatments
emm <- emmeans(model, "Treat_ID")

# Run the pairwise comparison (Tukey adjustment)
tukey_treat_dna <- pairs(emm, adjust = "tukey")
write.csv(as.data.frame(tukey_treat_dna),
          file = "stats_tests/tukey_pairwise_comparisons_dna.csv",
          row.names = FALSE)
################################################################################
###### Soil Chemical Analysis ##################################################
################################################################################
BD <- read_excel("C:/Users/as3243/Downloads/RA.Plots_Soil_data_UoY_Alfie_15.12.25.xlsx", sheet = 2)
LOI <- read_excel("C:/Users/as3243/Downloads/RA.Plots_Soil_data_UoY_Alfie_15.12.25.xlsx", sheet = 3)
pH <- read_excel("C:/Users/as3243/Downloads/RA.Plots_Soil_data_UoY_Alfie_15.12.25.xlsx", sheet = 4)
SM <- read_excel("C:/Users/as3243/Downloads/RA.Plots_Soil_data_UoY_Alfie_15.12.25.xlsx", sheet = 5)
Texture <- read_excel("C:/Users/as3243/Downloads/RA.Plots_Soil_data_UoY_Alfie_15.12.25.xlsx", sheet = 6)


################################################################################
###################### LOI #####################################################
################################################################################
# The data is structured so B1 is geographically B1 not tr1 so need to fix that
# Create a map for the trial layout
# Create the ground-truth map based on your image
layout_map <- data.frame(
  Block = c(rep("A", 7), rep("B", 7), rep("C", 7)),
  Plot = c(1,2,3,4,5,6,7,      # Block A: Plot 1 is T1, Plot 2 is T2...
           1,2,3,4,5,6,7,      # Block B: Plot 1 is T1, Plot 2 is T2... (Wait, see below)
           1,2,3,4,5,6,7),
  # Fill in the TRUE treatment for that specific plot number in that block
  Treatment = c(1,2,3,4,5,6,7, # Block A treatments
                2,1,5,6,4,7,3, # Block B treatments (Plot 1 is T2, Plot 2 is T1, etc)
                3,4,6,2,7,1,5) # Block C treatments (Plot 1 is T3, Plot 2 is T4, etc)
)

# Join this with the LOI data
clean_loi <- LOI %>%
  left_join(layout_map, by = c("Block", "Plot"))

model_loi <- lmer(`Loss on ignition @ 550°C, %` ~ as.factor(Treatment) + Depth + (1 | Block/Plot),
                  data = clean_loi)

ggplot(clean_loi, aes(x = as.factor(Treatment), y = `Loss on ignition @ 550°C, %`, color = Depth)) +
  geom_boxplot() +
  facet_wrap(~Block) +
  theme_minimal()

clean_loi_filtered <- clean_loi %>%
  filter(`Loss on ignition @ 550°C, %` <= 10)

# Run the model on the filtered data
model_loi_clean <- lmer(`Loss on ignition @ 550°C, %` ~ as.factor(Treatment) * Depth + (1 | Block/Plot),
                        data = clean_loi_filtered)

plot_model(model_loi_clean, type = "re")

# Check the new diagnostic plots
plot(model_loi_clean)
qqnorm(residuals(model_loi_clean))
qqline(residuals(model_loi_clean), col = "red")

# Compare treatments at each depth
emm_loi <- emmeans(model_loi_clean, ~ Treatment | Depth)
pairs(emm_loi, adjust = "tukey")

# Plot the estimated effects
plot(emm_loi) +
  theme_bw() +
  labs(title = "Model Estimated LOI by Treatment and Depth")

################################################################################
####################### pH #####################################################
################################################################################
clean_ph <- pH %>%
  left_join(layout_map, by =c("Block", "Plot"))

# Model for pH
model_ph <- lmer(`pH (CaCl2)` ~ as.factor(Treatment) + (1| Block/Plot),
                 data = clean_ph)

model_ph <- lmer(`pH (H2O)` ~ as.factor(Treatment) + (1| Block/Plot),
                 data = clean_ph)
# Get the summary to see the coefficients
summary(model_ph)

################################################################################
library(ggplot2)
library(patchwork)

# 1. DNA Plot
plot_dna <- ggplot(clean_data, aes(x = Treat_ID, y = qubit_conc)) +
  stat_summary(fun = mean, geom = "bar", fill = "skyblue", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  theme_classic() + labs(y = "DNA Yield", x = "")

# 2. LOI Plot (Carbon)
plot_loi <- ggplot(clean_loi_filtered, aes(x = as.factor(Treatment), y = `Loss on ignition @ 550°C, %`)) +
  stat_summary(fun = mean, geom = "bar", fill = "seagreen", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  theme_classic() + labs(y = "LOI (%)", x = "")

# 3. pH Plot
plot_ph <- ggplot(clean_ph, aes(x = as.factor(Treatment), y = `pH (CaCl2)`)) +
  stat_summary(fun = mean, geom = "bar", fill = "goldenrod", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  theme_classic() + labs(y = "pH (CaCl2)", x = "Treatment")

# Combine them using patchwork
(plot_dna /plot_loi / plot_ph) + plot_annotation(tag_levels = 'A')
