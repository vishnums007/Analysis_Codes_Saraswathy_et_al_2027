library(tidyverse)
library(ggplot2)

# 1. LOAD AND CLEAN DATA
# ----------------------
df <- read_csv("Quantification_summary.csv")

clean_data <- df %>%
  # Select only Label and IntDen columns
  select(Label, matches("^IntDen\\d+$")) %>%
  
  # Reshape: "Wide" (columns) to "Long" (rows)
  pivot_longer(
    cols = matches("^IntDen\\d+$"),
    names_to = "Neuron_ID",
    values_to = "Intensity"
  ) %>%
  
  # Create Pairing ID
  mutate(
    # Extract Channel (C1 or C3)
    Channel = str_extract(Label, "^C\\d+"),
    # Create a unique ID for the Image/Fish (Remove C1/C3 prefix)
    Image_Pair_ID = str_remove(Label, "^C\\d+-")
  ) %>%
  
  # Reshape: Pivot "Wider" to get C1 and C3 side-by-side for each neuron
  pivot_wider(
    id_cols = c(Image_Pair_ID, Neuron_ID),
    names_from = Channel,
    values_from = Intensity
  ) %>%
  
  # Filter out empty ROIs (Zeros)
  filter(C1 > 0 & C3 > 0)

write.csv(clean_data,"graph_data.csv")
# 2. RUN STATISTICS (Pearson Correlation)
# ---------------------------------------
stats_result <- cor.test(clean_data$C1, clean_data$C3, method = "pearson")

# Extract values for the plot label
r_value <- round(stats_result$estimate, 4)
p_value <- signif(stats_result$p.value, 4) # Use scientific notation if very small
n_count <- nrow(clean_data)

# Print stats to console to verify
print(paste("Pearson R:", r_value))
print(paste("P-value:", p_value))


# 3. GENERATE PLOT
# ----------------
ggplot(clean_data, aes(x = C1, y = C3)) +
  # A. The Points (Colored by Fish/Image Pair)
  geom_point(aes(color = Image_Pair_ID), size = 2, alpha = 0.6) +
  
  # B. The Regression Line (Global Population)
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
  
  # C. Add Stats directly to the plot text
  annotate("text",
           x = min(clean_data$C1),
           y = max(clean_data$C3),
           label = paste0("R = ", r_value, "\nP < 0.0001\nn = ", n_count),
           hjust = 0, vjust = 1, size = 5, fontface = "bold") +
  
  # D. Formatting
  theme_bw() +
  labs(
    title = "Correlation of HCR1 vs HCR2 Expression",
    subtitle = "Statistics based on global neuronal population",
    x = "Intensity (HCR1)",
    y = "Intensity (HCR2)",
    color = "Image / Fish ID"
  ) +
  # Clean up legend (optional, hides it if filenames are too long)
  theme(legend.position = "none")

ggsave("Intensity_correlation.pdf", width = 8, height = 6)
