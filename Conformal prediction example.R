# ==============================================================================
# STEP 0: LIBRARIES & SETUP
# ==============================================================================
# Install packages if you don't have them: install.packages("fda")
install.packages("fda")
library(fda)
library(MASS) # For Kernel Density Estimation (kde2d)

set.seed(42) # Reproducibility

# ==============================================================================
# STEP 1: GENERATE FICTITIOUS DATA (20 Curves)
# ==============================================================================
# Imagine these are 20 recordings of a "Whistle" or "Squat"
n_obs <- 20
time_points <- seq(0, 1, length.out = 100)

# Generate parameters for 20 curves (Amplitude and Phase shift variation)
# This simulates the natural variability of human movement/sound
amplitudes <- rnorm(n_obs, mean = 2, sd = 0.5) 
phases     <- rnorm(n_obs, mean = 0, sd = 0.2)

# Create the matrix of raw data (Rows = Time, Cols = Observations)
raw_data <- matrix(NA, nrow = 100, ncol = n_obs)
for(i in 1:n_obs) {
  # Function: A * sin(2*pi*t + phase) + noise
  raw_data[, i] <- amplitudes[i] * sin(2 * pi * time_points + phases[i]) + 
    rnorm(100, sd = 0.05)
}

# Generate 1 "Anomalous" Curve (Outlier) to test the band
# Anomaly: Higher frequency (different shape)
outlier_curve <- 1.5 * sin(4 * pi * time_points) + rnorm(100, sd = 0.05)
raw_data <- cbind(raw_data, outlier_curve) # Add as column 21

# ==============================================================================
# STEP 2: FDA SMOOTHING (From Discrete Points to Functions)
# ==============================================================================
# Create a B-Spline Basis
basis <- create.bspline.basis(rangeval = c(0, 1), nbasis = 10)

# Convert raw data to Functional Data Object (fd)
# This removes noise and makes them "math functions"
fd_obj <- smooth.basis(time_points, raw_data, basis)$fd

# ==============================================================================
# STEP 3: SPLIT DATA (Inductive Conformal Prediction)
# ==============================================================================
# Algorithm 2 requires splitting data
n_total <- n_obs # 20
n_train <- 10    # Use 10 to learn the shape (PCA + Density)
n_calib <- 10    # Use 10 to calibrate the band width (Alpha)

# Indices
idx_train <- 1:n_train
idx_calib <- (n_train + 1):n_total
# Index 21 is our test outlier

# ==============================================================================
# STEP 4: FUNCTIONAL PCA (Dimensionality Reduction) - FIXED & ROBUST
# ==============================================================================
# Perform PCA on the Training Data ONLY
pca_res <- pca.fd(fd_obj[idx_train], nharm = 2) 

# Extract the Harmonics (Eigenfunctions) and Mean Function
harmonics  <- pca_res$harmonics
mean_train <- pca_res$meanfd

# 1. Get Scores for Training Data (pca.fd already computed these)
scores_train <- pca_res$scores

# 2. Get Scores for Calibration Data (Robust Method)
# Invece di fare (Calib - Mean), facciamo: Proiezione(Calib) - Proiezione(Mean)
# Questo evita l'errore "non-conformable arrays"
raw_scores_calib <- inprod(fd_obj[idx_calib], harmonics) # Matrice N x 2
mean_scores      <- inprod(mean_train, harmonics)        # Vettore 1 x 2

# Sottraiamo la media da ogni riga usando 'sweep'
scores_calib <- sweep(raw_scores_calib, 2, mean_scores, "-")

# 3. Get Scores for Test/Outlier Data
# Stessa logica per l'outlier
raw_scores_test <- inprod(fd_obj[21], harmonics)
scores_test     <- sweep(raw_scores_test, 2, mean_scores, "-")

# Visual Check
plot(scores_train, col="blue", pch=19, xlim=c(-4,4), ylim=c(-4,4), 
     main="Step 4: Curves mapped to 2D PCA Space", xlab="PC1", ylab="PC2")
points(scores_calib, col="green", pch=19)
points(scores_test, col="red", pch=4, lwd=3)
legend("topright", legend=c("Train", "Calib", "Outlier"), 
       col=c("blue", "green", "red"), pch=c(19,19,4))
# ==============================================================================
# STEP 5: CONFORMAL PREDICTION (The "Weirdness" Score)
# ==============================================================================
# A. Estimate Density (f_hat) on TRAINING scores
# We use Kernel Density Estimation (KDE)
kde_model <- kde2d(scores_train[,1], scores_train[,2], n = 50, 
                   lims = c(-5, 5, -5, 5))

# Function to interpolate density at any given coordinate (x, y)
get_density <- function(x, y, kde) {
  # Find closest grid point
  ix <- findInterval(x, kde$x)
  iy <- findInterval(y, kde$y)
  kde$z[cbind(ix, iy)]
}

# B. Calculate "Conformity Scores" for CALIBRATION set
# Score = Density value (Lower density = More weird)
calib_densities <- numeric(n_calib)
for(i in 1:n_calib) {
  calib_densities[i] <- get_density(scores_calib[i,1], scores_calib[i,2], kde_model)
}

# C. Find Threshold (Lambda)
# We want 90% coverage (Alpha = 0.1)
alpha <- 0.1
# Formula from Algorithm 2: Sort scores, find the one at floor((n+1)*alpha)
# Note: Since Score = Density, "Small" score means outlier. 
# We want to exclude the bottom 10%.
lambda <- sort(calib_densities)[ceiling((n_calib + 1) * alpha)] 

print(paste("Density Threshold (Lambda):", lambda))

# ==============================================================================
# STEP 6: INVERSION (Building the Prediction Band)
# ==============================================================================
# A. Find the Contour Line in 2D space corresponding to Lambda
contour_lines <- contourLines(kde_model$x, kde_model$y, kde_model$z, 
                              levels = lambda)

# Extract coordinates of the "Safe Zone" boundary
boundary_scores <- cbind(contour_lines[[1]]$x, contour_lines[[1]]$y)

# Add boundary to PCA plot
lines(boundary_scores, col="black", lwd=2) 
text(0, -3, "Safe Zone (Tn)", col="black")

# B. Map the 2D Boundary back to Function Space
# Band(t) = Mean(t) + Score_PC1 * Harm1(t) + Score_PC2 * Harm2(t)
mean_curve <- pca_res$meanfd
harmonics  <- pca_res$harmonics

# Evaluate mean and harmonics on time grid
mean_vals  <- eval.fd(time_points, mean_curve)
harm_vals  <- eval.fd(time_points, harmonics) # 100 x 2 matrix

# Reconstruct all curves that live on the boundary of the safe zone
n_boundary_pts <- nrow(boundary_scores)
reconstructed_boundary <- matrix(NA, nrow=100, ncol=n_boundary_pts)

for(k in 1:n_boundary_pts) {
  # Reconstruct curve k: Mean + Score1*Harm1 + Score2*Harm2
  score_k <- boundary_scores[k,]
  rec_curve <- mean_vals + 
    score_k[1] * harm_vals[,1] + 
    score_k[2] * harm_vals[,2]
  reconstructed_boundary[,k] <- rec_curve
}

# C. Extract Upper and Lower bounds of the Tube
upper_band <- apply(reconstructed_boundary, 1, max)
lower_band <- apply(reconstructed_boundary, 1, min)

# ==============================================================================
# STEP 7: FINAL VISUALIZATION
# ==============================================================================
plot(fd_obj[idx_train], col=rgb(0,0,1,0.2), lty=1, 
     main="Functional Conformal Prediction Band (90%)", 
     xlab="Time", ylab="Amplitude", ylim=c(-3, 3))

# Plot the Tube
lines(time_points, upper_band, col="black", lwd=3, lty=2)
lines(time_points, lower_band, col="black", lwd=3, lty=2)
# Shade the region
polygon(c(time_points, rev(time_points)), 
        c(upper_band, rev(lower_band)), 
        col=rgb(0.8, 0.8, 0.8, 0.4), border=NA)

# Plot Calibration Data (Should be mostly inside)
plot(fd_obj[idx_calib], col=rgb(0,1,0,0.5), add=TRUE)

# Plot the Outlier (Should be outside)
lines(time_points, raw_data[,21], col="red", lwd=3)

legend("topright", 
       legend=c("Prediction Band", "Train Curves", "Calib Curves", "Outlier"),
       col=c("black", "blue", "green", "red"), 
       lwd=c(2, 1, 1, 2), lty=c(2, 1, 1, 1),
       cex = 0.4)
