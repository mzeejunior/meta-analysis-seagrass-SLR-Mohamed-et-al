# Install seacarb if not already installed
if (!requireNamespace("seacarb", quietly = TRUE)) {
  install.packages("seacarb")
}

# Load the seacarb package
library(seacarb)

# Sample data (replace with your actual dataset)
data <- data.frame(
  pH_NBS = c(8.02, 8.04, 7.88, 8.05, 7.98, 7.88, 8.03, 8.06, 8.02, 8.2, 7.92),
  Temperature_C = c(26.04, 26.01, 25.99, 15.81, 15.88, 15.77, 26.4, 23.4, 26.4, 28.99, 29.04),
  Salinity_ppt = c(37.79, 37.77, 37.47, 37.43, 37.09, 36.92, 40, 39, 40, 37.7, 37.6)
)

# Convert pH from NBS to the Seawater Scale
data$pH_SWS <- pHnbs2sws(pH = data$pH_NBS, T = data$Temperature_C, S = data$Salinity_ppt)

# Convert from the Seawater Scale to the Total Scale
data$pH_Total <- pHconv(flag = 1, pH = data$pH_SWS, T = data$Temperature_C, S = data$Salinity_ppt)

# View the updated dataset
print(data)

# Save the results to a CSV file (optional)
write.csv(data, "pH_converted.csv", row.names = FALSE)

data2 <- data.frame(
  pH_NBS = c(8.09, 8.19, 8.4, 8.15),
  Temperature_C = c(26.04, 23.04, 28.99, 29.04),
  Salinity_ppt = c(40, 39,  37.7, 37.6)
)

# Convert pH from NBS to the Seawater Scale
data2$pH_SWS <- pHnbs2sws(pH = data2$pH_NBS, T = data2$Temperature_C, S = data2$Salinity_ppt)

# Convert from the Seawater Scale to the Total Scale
data2$pH_Total <- pHconv(flag = 1, pH = data2$pH_SWS, T = data2$Temperature_C, S = data2$Salinity_ppt)

# View the updated dataset
print(data2)