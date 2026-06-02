# ------------------------------------------------------------------------------
# 1. Setup & Data Preparation
# ------------------------------------------------------------------------------
# Load Required Packages
if(!require("corrplot")) install.packages("corrplot")
if(!require("robustX")) install.packages("robustX") # For BACON (mvBACON)
if(!require("psych")) install.packages("psych")     # For pairwise panels
library(corrplot)
library(robustX)
library(psych)

# Load dataset
wine <- read.csv("winequality-red.csv", sep = ";")

# Remove quality column for multivariate analysis
wine_num <- wine[, -12]

# Scale data (Crucial first step for both PCA and MDS) for standardization
wine_scaled <- scale(wine_num)
n <- nrow(wine_scaled)
p <- ncol(wine_scaled)

# ------------------------------------------------------------------------------
# 2. Exploratory Data Analysis (EDA) 
# ------------------------------------------------------------------------------
# Correlation heatmap
dev.new()
cor_matrix <- cor(wine_scaled)
corrplot(cor_matrix, method = "color", title = "Correlation Matrix Heatmap", mar = c(0,0,2,0))

# Pairwise Scatterplot Matrix
dev.new()
pairs.panels(wine_scaled, method = "pearson", hist.col = "#00AFBB", 
             density = TRUE, ellipses = TRUE, main = "Scatterplot Matrix: Red Wine Features")

# ------------------------------------------------------------------------------
# 3. Outlier Detection (BACON Method)
# ------------------------------------------------------------------------------
# Identify outliers to prepare "Clean" datasets for later comparisons in MDS & PCA
bacon_out <- mvBACON(wine_scaled, collect = 4) 
is_outlier <- !bacon_out$subset
outliers_count <- sum(is_outlier)
wine_clean <- wine_scaled[bacon_out$subset, ] # "Nature's Way" data

cat("\n--- Outlier Detection Summary ---\n")
cat("Total observations:", n, "\n")
cat("Number of BACON outliers detected:", outliers_count, "(", round(100*outliers_count/n, 2), "%)\n")
cat("Size of clean subset:", nrow(wine_clean), "\n\n")

# ------------------------------------------------------------------------------
# 4. Multidimensional Scaling (MDS)
# ------------------------------------------------------------------------------

# A. Apply the MDS method (Full Data)
d_full <- dist(wine_scaled, method = "euclidean") 
mds_full <- cmdscale(d_full, eig = TRUE)        

# B. Interpret Results: Criterion 1 - Positive Eigenvalues
eigenvalues_mds <- mds_full$eig
pos_eig <- eigenvalues_mds[eigenvalues_mds > 1e-10] # Keep only positive eigenvalues

dev.new()
plot(pos_eig, type="b", pch=19, main="MDS Eigenvalues (Scree-like Plot)", 
     xlab="Dimension", ylab="Eigenvalue", col="blue")
abline(h=0, col="red", lty=2)

# C. Interpret Results: Criterion 2 - Goodness of Representation (P_m)
pm_values <- cumsum(pos_eig) / sum(pos_eig)
m_retained <- which(pm_values >= 0.8)[1] # Choose first m reaching 80%

dev.new()
plot(pm_values, type="b", pch=19, main="Goodness of MDS Representation (Pm)", 
     xlab="Number of Dimensions (m)", ylab="Pm", col="darkgreen")
abline(h=0.8, col="blue", lty=2)

# D. MDS on Clean Data (For Final Comparison)
d_clean <- dist(wine_clean, method = "euclidean")
mds_clean <- cmdscale(d_clean, eig = TRUE)

# ------------------------------------------------------------------------------
# 5. Principal Component Analysis (PCA)
# ------------------------------------------------------------------------------

# A. Classical PCA (Full Data)
pc_classic <- princomp(wine_scaled, cor = TRUE)

# Calculate eigenvalues and variance proportions
eigenvalues_pca <- pc_classic$sdev^2
prop_var_pca <- eigenvalues_pca / sum(eigenvalues_pca)
cum_prop_pca <- cumsum(prop_var_pca)

# PCA Graphical Outputs
dev.new()
plot(pc_classic, main = "Scree Plot (Classical PCA)")

dev.new()
plot(eigenvalues_pca, type = "b", main = "Scree Plot: Eigenvalues", 
     xlab = "Component Number", ylab = "Eigenvalue", pch = 19, col = "blue")
abline(h = 1, col = "red", lty = 2, lwd = 2)

dev.new()
biplot(pc_classic, main = "Biplot: Scores and Loadings (Classical PCA)", col = c("gray50", "red"))    

# B. Robust PCA (Using BACON Covariance)
cov_rob <- bacon_out$cov # Extract robust covariance from BACON
d_inv <- diag(cov_rob)^-0.5
D_mat <- diag(d_inv)
R_robust <- D_mat %*% cov_rob %*% D_mat
pc_robust <- princomp(wine_scaled, covmat = R_robust)

# Calculate robust eigenvalues and cumulative variance
eigenvalues_robust <- pc_robust$sdev^2
prop_var_robust <- eigenvalues_robust / sum(eigenvalues_robust)
cum_prop_robust <- cumsum(prop_var_robust)

# C. Clean PCA (Outliers Removed)
pc_clean <- princomp(wine_clean, cor = TRUE)

# Calculate clean eigenvalues and cumulative variance
eigenvalues_clean <- pc_clean$sdev^2
prop_var_clean <- eigenvalues_clean / sum(eigenvalues_clean)
cum_prop_clean <- cumsum(prop_var_clean)

# Visual Comparison: Side-by-Side Scree Plots
dev.new()
par(mfrow = c(1, 3))
plot(pc_classic, main = "Classical PCA\n(Full Data)", col = "steelblue")
plot(pc_robust, main = "Robust PCA\n(BACON Covariance)", col = "darkgreen")
plot(pc_clean, main = "Clean PCA\n(Outliers Removed)", col = "coral")
par(mfrow = c(1, 1))

# ------------------------------------------------------------------------------
# 6. Conclusion: Comparing PCA and MDS 
# ------------------------------------------------------------------------------

# Step A: Calculate 'm' and Variances

# 1. Classical PCA (Full Data) thresholds
m_pca_full_kaiser <- sum(eigenvalues_pca >= 1)
var_pca_full_kaiser <- cum_prop_pca[m_pca_full_kaiser]
m_pca_full_80 <- which(cum_prop_pca >= 0.80)[1]
var_pca_full_80 <- cum_prop_pca[m_pca_full_80]

# 2. Robust PCA thresholds
m_pca_rob_kaiser <- sum(eigenvalues_robust >= 1)
var_pca_rob_kaiser <- cum_prop_robust[m_pca_rob_kaiser]

# 3. Clean PCA thresholds
m_pca_clean_kaiser <- sum(eigenvalues_clean >= 1)
var_pca_clean_kaiser <- cum_prop_clean[m_pca_clean_kaiser]
m_pca_clean_80 <- which(cum_prop_clean >= 0.80)[1]
var_pca_clean_80 <- cum_prop_clean[m_pca_clean_80]

# 4. MDS (Full Data) thresholds
m_mds_full_80 <- m_retained 
pm_mds_full_80 <- pm_values[m_mds_full_80]

# 5. MDS (Clean Data) thresholds
pos_eig_clean <- mds_clean$eig[mds_clean$eig > 1e-10]
pm_values_clean <- cumsum(pos_eig_clean) / sum(pos_eig_clean)
m_mds_clean_80 <- which(pm_values_clean >= 0.80)[1]
pm_mds_clean_80 <- pm_values_clean[m_mds_clean_80]

# Step B: Formatting Helper Functions
fmt_pct <- function(x) paste0(format(round(x * 100, 2), nsmall = 2), "%")
fmt_pm <- function(x) paste0("P_m = ", format(round(x, 4), nsmall = 4))
fmt_pct_pm <- function(x) paste0(format(round(x * 100, 2), nsmall = 2), "% (Pm)")
fmt_pct_cum <- function(x) paste0(format(round(x * 100, 2), nsmall = 2), "% (cum.)")

# Numerical Comparison
numerical_comparison_table <- data.frame(
  `Method` = c("MDS \u2014 Full Data", "MDS \u2014 Clean Data", "PCA \u2014 Full Data",
               "PCA \u2014 Clean Data", "PCA Classical (Kaiser)", "PCA Clean (Kaiser)"),
  `Dimension/Components (m)` = c(m_mds_full_80, m_mds_clean_80, m_pca_full_80,
                                 m_pca_clean_80, m_pca_full_kaiser, m_pca_clean_kaiser),
  `Variability Explained` = c(fmt_pct_pm(pm_mds_full_80), fmt_pct_pm(pm_mds_clean_80), 
                              fmt_pct_cum(var_pca_full_80), fmt_pct_cum(var_pca_clean_80), 
                              fmt_pct_cum(var_pca_full_kaiser), fmt_pct_cum(var_pca_clean_kaiser)),
  `Threshold Met` = c("Pm \u2265 0.80", "Pm \u2265 0.80", "\u2265 80% var", "\u2265 80% var",
                      "Eigenvalue \u2265 1", "Eigenvalue \u2265 1"),
  check.names = FALSE
)

cat("\n--- Numerical Comparison ---\n")
print(numerical_comparison_table)

# Final Summary Table
final_summary_table <- data.frame(
  `Method & Dataset` = c("Classical PCA (Full)", "Classical PCA (Full)", "Robust PCA", 
                         "Clean PCA", "Clean PCA", "MDS (Full Data)", "MDS (Clean Data)"),
  `Criterion` = c("Kaiser (\u03BB \u2265 1)", "80% variance", "Kaiser (\u03BB \u2265 1)",
                  "Kaiser (\u03BB \u2265 1)", "80% variance", "P_m \u2265 0.80", "P_m \u2265 0.80"),
  `m Retained` = c(m_pca_full_kaiser, m_pca_full_80, m_pca_rob_kaiser, 
                   m_pca_clean_kaiser, m_pca_clean_80, m_mds_full_80, m_mds_clean_80),
  `Variance / p_m Explained` = c(fmt_pct(var_pca_full_kaiser), fmt_pct(var_pca_full_80), 
                                 fmt_pct(var_pca_rob_kaiser), fmt_pct(var_pca_clean_kaiser), 
                                 fmt_pct(var_pca_clean_80), fmt_pm(pm_mds_full_80), 
                                 fmt_pm(pm_mds_clean_80)),
  check.names = FALSE
)

cat("\n--- Final Summary Table ---\n")
print(final_summary_table)