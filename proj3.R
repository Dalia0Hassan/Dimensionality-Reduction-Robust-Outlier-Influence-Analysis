# PCA analysis on The Red Wine Quality Dataset
# Dalia Hassan(90023756) - Jessie Michael(900223358)
### **Dataset:** Red Wine Quality Dataset
### **Source:** UCI Machine Learning Repository
#========================================================

# Load Required Packages
if(!require("corrplot")) install.packages("corrplot")
if(!require("robustX")) install.packages("robustX") # For BACON (mvBACON)
if(!require("psych")) install.packages("psych")     # For pairwise panels
library(corrplot)
library(robustX)
library(psych)

# load dataset
wine <- read.csv("winequality-red.csv", sep = ";")
head(wine)
str(wine)
# Summary statistics
summary(wine)

# Remove quality column for PCA
wine_num <- wine[, -12]
# Check dimensions after removing quality column
dim(wine_num)

# count missing values
colSums(is.na(wine_num))

# scale data
wine_scaled <- scale(wine_num)
n <- nrow(wine_scaled)
p <- ncol(wine_scaled)

# check singularity (result: not singular)
cov_matrix <- cov(wine_scaled)
det(cov_matrix)
qr(cov_matrix)$rank
ncol(cov_matrix)

# Correlation heatmap
windows()
cor_matrix <- cor(wine_scaled)
cor_matrix
corrplot(cor_matrix, method = "color", 
         title = "Correlation Matrix Heatmap",
         mar = c(0,0,2,0))

#============== Pairwise Scatterplot Matrix ==============
# Shows: correlations, distributions, density curves, confidence ellipses
windows()
pairs.panels(wine_scaled, 
             method = "pearson", 
             hist.col = "#00AFBB",
             density = TRUE, 
             ellipses = TRUE, 
             main = "Scatterplot Matrix: Red Wine Features")

#====== Apply Classical PCA ( using full data including outliers)======
pc_classic <- princomp(wine_scaled, cor = TRUE)

#===== Numerical Outputs for Classical PCA=====
 
# Calculate eigenvalues and variance proportions
eigenvalues <- pc_classic$sdev^2
prop_var <- eigenvalues / sum(eigenvalues)
cum_prop <- cumsum(prop_var)
 
# Comprehensive summary table
summary_table <- data.frame(
  Component = paste0("PC", 1:p),
  Eigenvalue = round(eigenvalues, 3),
  Std_Dev = round(pc_classic$sdev, 3),
  Proportion = round(prop_var, 4),
  Cumulative = round(cum_prop, 4)
)
 
print(summary_table)

#======= Graphical Outputs for Classical PCA =======
 
# Scree plot (variance per component)
windows()
plot(pc_classic, main = "Scree Plot (Classical PCA)")

# Alternative scree plot with eigenvalues
windows()
plot(eigenvalues, 
     type = "b",
     main = "Scree Plot: Eigenvalues",
     xlab = "Component Number",
     ylab = "Eigenvalue",
     pch = 19,
     col = "blue")
abline(h = 1, col = "red", lty = 2, lwd = 2)


# Biplot (scores and loadings together)
windows()
biplot(pc_classic, 
       main = "Biplot: Scores and Loadings (Classical PCA)",
       col = c("gray50", "red"))    

# ==== decide on number of components ====

# --- Criterion 1: the first rule choose m such that (Eigenvalues >= 1) ---

m <- sum(eigenvalues >= 1)
cat("Components with eigenvalue >= 1:", m, "\n")
cat("These components:", paste(paste0("PC", 1:m), collapse = ", "), "\n")
cat("Eigenvalues:", paste(round(eigenvalues[1:m], 3), collapse = ", "), "\n\n")
cat(" Decision : first Rule suggests", m, "components\n")

# --- Criterion 2: Scree Plot (Elbow Method) ---
# we examine the scree plot for the 'elbow' point where variance drops off

 
# --- Criterion 3: cumulative proportion of explained variance ---
m_80 <- which(cum_prop >= 0.80)[1]
m_85 <- which(cum_prop >= 0.85)[1]
m_90 <- which(cum_prop >= 0.90)[1]
m_95 <- which(cum_prop >= 0.95)[1]
 
cat("Components needed for 80% variance:", m_80, 
    "(", round(cum_prop[m_80]*100, 2), "%)\n")
cat("Components needed for 85% variance:", m_85, 
    "(", round(cum_prop[m_85]*100, 2), "%)\n")
cat("Components needed for 90% variance:", m_90, 
    "(", round(cum_prop[m_90]*100, 2), "%)\n")
cat("Components needed for 95% variance:", m_95, 
    "(", round(cum_prop[m_95]*100, 2), "%)\n\n")

cat(" Decision : 85% variance requires", m_85, "components\n")
# The limit of 0.95 should be adjusted to match the cumulative proportion of variability we decided to use

cat("Based on the three criteria:\n")
cat(" Decision : Recommended choice:", m, "components\n")
cat("  (retains", round(cum_prop[m]*100, 2), "% of total variance)\n\n")

#====== interpretation of PCA results  ======

cat("\n\n--- 4c: Covariance of PC Scores ---\n\n")
# Covariance of PC scores should be diagonal 
#Diagonal elements = variance of each PC (eigenvalues)
#Off-diagonal elements should be ≈ 0 (orthogonality)
 
cov_scores <- cov(pc_classic$scores)
print(round(cov_scores, 6))
 
cat("\nDiagonal elements (PC variances):\n")
print(round(diag(cov_scores), 4))
#These should match eigenvalues
print(round(eigenvalues, 4))

difference <- max(abs(diag(cov_scores) - eigenvalues))
cat("\nMaximum difference:", formatC(difference, format = "e", digits = 2), "\n")
if(difference < 0.009) {
  cat("Covariance diagonal matches eigenvalues\n")
} else {
  cat("Covariance diagonal does NOT match eigenvalues\n")
}


# Check for orthogonality (Code from Slide 8.16))
v_check = pc_classic$sdev^2
sv_check = sum(v_check)
cs_check = cumsum(v_check) / sv_check
m_ortho = length(cs_check[cs_check < 0.85]) # Adjusted limit

if(m_ortho > 1) {
  windows()
  pairs(pc_classic$scores[, 1:m_ortho],
        main = paste("Orthogonality Check: First", m_ortho, "PCs"))
}

retained_cor <- cor(pc_classic$scores[, 1:m])
cat("Correlation matrix of retained PCs:\n")
print(round(retained_cor, 6))
 
retained_cov <- cov(pc_classic$scores[, 1:m])
cat("\nCovariance matrix of retained PCs:\n")
print(round(retained_cov, 4))
 
cat("Retained components maintain orthogonality\n")
cat("They explain", round(cum_prop[m]*100, 2), "% of total variance\n\n")



# ================ Outlier Detection using BACON ================
bacon_out <- mvBACON(wine_scaled, collect = 4) 
is_outlier <- !bacon_out$subset
outliers_count <- sum(is_outlier)
wine_clean <- wine_scaled[bacon_out$subset, ] 

cat("  Total observations:", n, "\n")
cat("Number of BACON outliers detected:", outliers_count, "(", 
    round(100*outliers_count/n, 2), "%)\n")
cat("Size of clean subset:", nrow(wine_clean), "\n")
cat("  Clean subset percentage:", round(100*nrow(wine_clean)/n, 2), "%\n\n")
dim(wine_clean) 



# ================ Robust PCA using BACON clean scaled data ================
cov_rob <- bacon_out$cov # # Extract robust covariance from BACON
# # Convert to robust correlation matrix
d_inv <- diag(cov_rob)^-0.5
D_mat <- diag(d_inv)
R_robust <- D_mat %*% cov_rob %*% D_mat
# Apply PCA using robust correlation matrix
pc_robust <- princomp(wine_scaled, covmat = R_robust)

#--- Robust PCA Summary ---
eigenvalues_robust <- pc_robust$sdev^2
prop_var_robust <- eigenvalues_robust / sum(eigenvalues_robust)
cum_prop_robust <- cumsum(prop_var_robust)
 
summary_robust <- data.frame(
  Component = paste0("PC", 1:p),
  Eigenvalue = round(eigenvalues_robust, 3),
  Proportion = round(prop_var_robust, 4),
  Cumulative = round(cum_prop_robust, 4)
)
print(summary_robust)
 
# ============== Classical PCA on dataset with outliers removed =============

pc_clean <- princomp(wine_clean, cor = TRUE)

eigenvalues_clean <- pc_clean$sdev^2
prop_var_clean <- eigenvalues_clean / sum(eigenvalues_clean)
cum_prop_clean <- cumsum(prop_var_clean)
 
summary_clean <- data.frame(
  Component = paste0("PC", 1:p),
  Eigenvalue = round(eigenvalues_clean, 3),
  Proportion = round(prop_var_clean, 4),
  Cumulative = round(cum_prop_clean, 4)
)
print(summary_clean)



# ======== Compare classical PCA vs robust PCA vs clean classical PCA ===========

# variance proportions table for all three methods
comparison_table <- data.frame(
  Component = paste0("PC", 1:p),
  Classical = round(prop_var, 4),
  Robust = round(prop_var_robust, 4),
  Clean = round(prop_var_clean, 4),
  Diff_Class_Robust = round(abs(prop_var - prop_var_robust), 4),
  Diff_Class_Clean = round(abs(prop_var - prop_var_clean), 4)
)
print(comparison_table)

# --- effect of outliers ---

# Identify most affected components
max_diff_idx <- which.max(comparison_table$Diff_Class_Robust)
cat("Most affected component:", comparison_table$Component[max_diff_idx], "\n")
cat("  Classical proportion:", comparison_table$Classical[max_diff_idx], "\n")
cat("  Robust proportion:", comparison_table$Robust[max_diff_idx], "\n")
cat("  Difference:", comparison_table$Diff_Class_Robust[max_diff_idx], "\n\n")
 
# Compare first PC variance
cat("  Classical:", round(prop_var[1]*100, 2), "%\n")
cat("  Robust:", round(prop_var_robust[1]*100, 2), "%\n")
cat("  Clean:", round(prop_var_clean[1]*100, 2), "%\n")
cat("  Outlier impact:", round((prop_var[1] - prop_var_robust[1])*100, 2), "percentage points\n\n")

# --- Visual Comparison: Side-by-Side Scree Plots ---
#  side-by-side scree plots for all three methods
windows()
par(mfrow = c(1, 3))
plot(pc_classic, 
     main = "Classical PCA\n(Full Data)",
     col = "steelblue")
plot(pc_robust, 
     main = "Robust PCA\n(BACON Covariance)",
     col = "darkgreen")
plot(pc_clean, 
     main = "Clean PCA\n(Outliers Removed)",
     col = "coral")
par(mfrow = c(1, 1))



# --- Loadings Comparison ---
cat("Classical PCA Loadings:\n")
print(loadings(pc_classic)[, 1:min(3, m)])
cat("\nRobust PCA Loadings:\n")
print(loadings(pc_robust)[, 1:min(3, m)])
cat("\nClean PCA Loadings:\n")
print(loadings(pc_clean)[, 1:min(3, m)])

# --- Scores Comparison ---
cat("Classical PCA Sample Scores:\n")
print(head(pc_classic$scores))
cat("Robust PCA Sample Scores:\n")
print(head(pc_robust$scores))
cat("Clean PCA Sample Scores:\n")
print(head(pc_clean$scores))

