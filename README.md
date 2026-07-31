# Functional Data Analysis & Conformal Prediction for Audio Anomaly Detection

This repository contains a project that applies **Functional Data Analysis (FDA)** and **Conformal Prediction (CP)** to detect anomalies in audio recordings. Specifically, it analyzes recordings of a guitar playing the E2 note to automatically distinguish between clean, standard notes and notes played with intentional errors (anomalies).

## Project Overview

The core methodology follows these steps:
1. **Signal Processing & FDA**: Transforms raw audio waveforms (time domain) into functional observations (frequency domain) using Fast Fourier Transform (FFT).
2. **Dimensionality Reduction**: Applies Functional Principal Component Analysis (FPCA) to project infinite-dimensional functions onto a finite $K$-dimensional basis, retaining at least 95% of the variance.
3. **Density Estimation**: Estimates a Multivariate Gaussian distribution over the FPCA scores.
4. **Conformal Prediction Calibration**: Uses a calibration dataset to find a threshold $\lambda$ that guarantees a specific target coverage (e.g., $1 - \alpha = 90\%$).
5. **Prediction Bands**: Maps the density threshold back to the functional domain to construct prediction bands. Any functional observation falling outside these bands is flagged as an anomaly.

## Repository Structure

- **`Conformal prediction example.R`**: A standalone didactic example generating fictitious curves (e.g., human movement or sound), performing FPCA, and calculating Conformal Prediction bands using Kernel Density Estimation (KDE).
- **`FDA_Guitar_G10/`**: The main working directory for the Guitar Anomaly Detection case study.
  - **`Code.R`**: The core R script containing the data pipeline, FDA modeling, Conformal Prediction logic, and visualization.
  - **`CP_guitar.Rmd` / `CP_guitar.html`**: An RMarkdown document and its HTML output providing a step-by-step narrative and exploratory data analysis (EDA) of the guitar dataset.
  - **`dataset/`**: Contains the raw `.wav` audio files. Clean recordings are at the root of the dataset folder, while anomalous recordings are in the `dataset/anomaly/` subdirectory.
- **`.pdf` Files**: Reference materials, papers, and homework assignments related to Functional Data Analysis, projections onto ellipsoids, and Conformal Prediction.

## Requirements

To run the R scripts, the following packages are required:
- `fda`: For Functional Data Analysis (basis creation, smoothing, FPCA).
- `tuneR` & `seewave`: For audio loading and signal processing (FFT).
- `mvtnorm`: For Multivariate Normal distribution density estimation.
- `MASS`: For Kernel Density Estimation (`kde2d`) used in the standalone example.

## Results & Visualization

The pipeline outputs several useful visualizations:
- **Spaghetti Plots & Functional Boxplots**: For initial Exploratory Data Analysis of the audio spectra.
- **Functional Conformal Prediction Bands**: A safe band constructed around the mean profile. Test data (normal recordings) are expected to fall within this band ~90% of the time, while anomalies fall outside and are correctly flagged.

## Methodology References

This approach is based on inductive conformal prediction adapted for functional data, utilizing projections onto finite-dimensional spaces (FPCA) and multivariate density estimation to formulate distribution-free prediction regions.
