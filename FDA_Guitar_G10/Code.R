library(tuneR)
library(seewave)
library(fda)
library(mvtnorm) 

base_path <- "dataset" 
path_anomaly_sub <- file.path(base_path, "anomaly")

# hyperparameters
# target coverage of 1 - alpha = 90%
alpha <- 0.10      
cut_sec <- 1.0     
max_freq_khz <- 2.0 


# this function transforms the raw audio signal (time domain) into a 
# functional observation (frequency domain)
wav_to_spectrum <- function(filepath, cut_sec=1.0) {
  tryCatch({
    wave <- readWave(filepath)
    if (wave@stereo) wave <- mono(wave, "left")
    
    # time alignment: ensuring all functions start at t=0 and have equal length
    target_len <- cut_sec * wave@samp.rate
    if (length(wave@left) > target_len) {
      wave <- cutw(wave, from=0, to=cut_sec, output="Wave")
    } else {
      wave@left <- c(wave@left, rep(0, target_len - length(wave@left)))
    }
    
    # Fast Fourier Transform 
    spec <- meanspec(wave, f=wave@samp.rate, wl=1024, plot=FALSE)
    df <- as.data.frame(spec)
    
    # bandwidth limitation: focusing on [0, 2kHz]
    return(df$y[df$x <= max_freq_khz]) 
  }, error = function(e) return(NULL))
}


# these files represent normal behavior
files_norm <- list.files(base_path, full.names=TRUE, pattern="\\.wav$", recursive=FALSE)

X_list_norm <- lapply(files_norm, wav_to_spectrum, cut_sec=cut_sec)
X_matrix <- do.call(rbind, X_list_norm[!sapply(X_list_norm, is.null)])

# files containing intentional playing errors to empirically verify if 
# the model correctly rejects non-conforming data
files_anom <- list.files(path_anomaly_sub, full.names=TRUE, pattern="\\.wav$")
X_anom <- NULL

X_list_anom <- lapply(files_anom, wav_to_spectrum, cut_sec=cut_sec)
X_anom <- do.call(rbind, X_list_anom[!sapply(X_list_anom, is.null)])


# let's do EDA  
freqs <- 1:ncol(X_matrix)

par(mfrow=c(1,2)) 

# spaghetti plot 
mean_curve <- colMeans(X_matrix)
sd_curve <- apply(X_matrix, 2, sd)
matplot(freqs, t(X_matrix), type="l", lty=1, col=adjustcolor("grey", 0.5),
        main="Spaghetti Plot", xlab="Bin", ylab="Amp")
lines(freqs, mean_curve, col="blue", lwd=2)
lines(freqs, mean_curve + 2*sd_curve, col="blue", lty=2)
lines(freqs, mean_curve - 2*sd_curve, col="blue", lty=2)
legend("topright", 
       legend = c("Functional Data", "Mean", "+/- 2 SD"), 
       col = c("grey", "blue", "blue"), lty = c(1, 1, 2), lwd = c(1, 2, 1), bty = "n", cex = 0.8)

# functional boxplot
fbplot(t(X_matrix), x=freqs, method="MBD", main="Func. Boxplot", color="magenta")
legend("topright", 
       legend=c("Median", "50% Central Region ", "Non-Outlier Range", "Outliers"),
       fill=c(NA, "magenta", "#FF00FF33", NA),  
       border=c(NA, "magenta", "magenta", NA),
       col=c("black", NA, NA, "red"),            
       lty=c(1, NA, NA, 2),                      
       lwd=c(2, NA, NA, 1),
       bty="n", cex=0.7)

# now let's implement algorithm 2(CP based on projections) from the paper

#split the data
set.seed(2025)
n <- nrow(X_matrix)
idxs <- sample(1:n)
n_train <- floor(n * 0.5)
n_calib <- floor(n * 0.3)
n_test_norm <- n - n_train - n_calib 

X1 <- X_matrix[idxs[1:n_train], ]   # train set to learn the basis functions
X2 <- X_matrix[idxs[(n_train+1):(n_train+n_calib)], ] # calibration set to learn the conformity scores
X3 <- X_matrix[idxs[(n_train+n_calib+1):n], ]   # test set for the coverage check

# dimensionality reduction (FPCA)
# project the infinite-dimensional functions onto a finite k-dimensional basis
pca_model <- prcomp(X1, center = TRUE, scale. = FALSE)

# we choose to select components that explain at least 95% of the variance
var_exp <- cumsum(pca_model$sdev^2) / sum(pca_model$sdev^2)
K <- which(var_exp >= 0.95)[1] 

# conformity scores
# Assume the scores follow a multivariate Gaussian distribution
# We tried in general with a mixture of Gaussians but empirically
# we obtained the best results keeping a single Gaussian

# project training and calibration data onto the k basis
xi_1 <- pca_model$x[,1:K,drop=FALSE]
xi_2 <- predict(pca_model, newdata = X2)[, 1:K, drop=FALSE]

# estimating parameters mu and sigma from Training Data 
mu_hat <- colMeans(xi_1)
Sigma_hat <- cov(xi_1)

# calculating density scores for calibration data 
scores_density <- dmvnorm(xi_2, mean = mu_hat, sigma = Sigma_hat)
scores_sorted <- sort(scores_density)

# compute the lambda required by the algorithm
n2 <- nrow(X2)
k_index <- ceiling((n2 + 1) * alpha) - 1
if(k_index < 1) k_index <- 1

lambda <- scores_sorted[k_index]
# any observation that has density lower than lambda will be flagged as outlier

# we now map the threshold lambda back into the functional domain
# since the level curve of a Gaussian is an ellipsoid, we find the squared radius c^2
norm_const <- 1 / (sqrt((2 * pi)^K * det(Sigma_hat)))
c_squared <- -2 * log(lambda / norm_const)

# then we project the ellipsoid back to the function space to get the band width
Phi <- t(pca_model$rotation[, 1:K, drop=FALSE])
mu_func <- colMeans(X1)
variance_projected <- rowSums((t(Phi) %*% Sigma_hat) * t(Phi)) 

band_width <- sqrt(c_squared * variance_projected)

upper_band <- mu_func + band_width
lower_band <- mu_func - band_width

# visualization and results
par(mfrow=c(1,1)) 
ylim_range <- range(c(upper_band, lower_band, X3, X_anom))

plot(freqs, mu_func, type="l", lwd=2, col="blue", ylim=ylim_range,
     main=paste0("Conformal Detection (K=", K, ", alpha=", alpha, ")"),
     xlab="Frequency Bin", ylab="Amplitude")

# plot the prediction band
polygon(c(freqs, rev(freqs)), c(upper_band, rev(lower_band)),
        col=adjustcolor("skyblue", alpha.f=0.4), border=NA)

# validation on test data
cnt_norm <- 0
for(i in 1:nrow(X3)) {
  xi <- predict(pca_model, newdata=matrix(X3[i,], nrow=1))[, 1:K]
  
  # conformity check
  jnk <- dmvnorm(xi, mu_hat, Sigma_hat) >= lambda
  if(jnk) cnt_norm <- cnt_norm + 1
  lines(freqs, X3[i,], col=adjustcolor("black", 0.4))
}

# these are the anomalies and we expect to see them outside
#we tried to reproduce classic mistakes when playing a guitar
cnt_anom <- 0
if(!is.null(X_anom)) {
  for(i in 1:nrow(X_anom)) {
    xi <- predict(pca_model, newdata=matrix(X_anom[i,], nrow=1))[, 1:K]
    
    jnk <- dmvnorm(xi, mu_hat, Sigma_hat) >= lambda
    
    if(!jnk) cnt_anom <- cnt_anom + 1 
    
    col_a <- if(!jnk) "red" else adjustcolor("darkred", 0.2)
    lines(freqs, X_anom[i,], col=col_a, lwd=1)
  }
}

legend("topright", 
       legend=c("Mean", "Band (90%)", "Test Normal", "Anomalies"),
       col=c("blue", "skyblue", "black", "red"), 
       lwd=c(2, 10, 1, 2), bty="n")

cat("Empirical Normal Coverage:", round(cnt_norm/nrow(X3)*100, 1), 
    "% (Theoretical Target:", (1-alpha)*100, "%)\n")
#as expected, since the number of functions in the test data is lower than 10
# to see the theoretical target coverage we need to see 100%

if(!is.null(X_anom)) {
  cat("Anomaly Detection Rate:  ", cnt_anom, "/", nrow(X_anom), 
      "(", round(cnt_anom/nrow(X_anom)*100, 1), "%)\n")
}
# also the anomaly detection is good enough


# let's search for the not-recognized anomaly
scores_anom <- numeric(nrow(X_anom))
for(i in 1:nrow(X_anom)) {
  xi <- predict(pca_model, newdata=matrix(X_anom[i,], nrow=1))[, 1:K]
  scores_anom[i] <- dmvnorm(xi, mu_hat, Sigma_hat)
}

missed_idx <- which(scores_anom >= lambda)

par(mfrow=c(1,1))
plot(freqs, mu_func, type="l", lwd=2, col="blue", ylim=range(X_anom),
      main=paste("Analysis of Missed Anomaly "),
      xlab="Frequency Bin", ylab="Amplitude")
  
polygon(c(freqs, rev(freqs)), c(upper_band, rev(lower_band)),
          col=adjustcolor("skyblue", alpha.f=0.4), border=NA)
  
lines(freqs, X_anom[missed_idx, ], col="red", lwd=3)
  
legend("topright", legend=c("Mean Profile", "Safe Band (90%)", "Missed Anomaly"),
        col=c("blue", "skyblue", "red"), lwd=c(2, 10, 3), bty="n")

#probably it was not that strange
