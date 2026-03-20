# MFDFA-Anatomodynamic-Clustering


This repository contains a complete research pipeline for extracting multifractal features from stereo-EEG (sEEG) data and using them to classify brain regions (e.g., Hippocampus Resected vs. Spared) using Machine Learning.

## Overview

The framework integrates MATLAB-based signal processing with a Python-based machine learning workflow. It utilizes **Multifractal Detrended Fluctuation Analysis (MFDFA)** to characterize the non-linear dynamics of brain activity across peri-ictal segments.

## Project Structure

* **`run_pipeline.m`**: The master script to execute the entire MATLAB workflow.
* **`toolboxes/MFDFA_preprocessing/`**: Core algorithms including `MFDFA1.m` and `windowing5.m` for signal segmentation.
* **`toolboxes/vep_processing/`**: Helper functions for anatomical normalization 
* **`toolboxes/rand_index.m`**: Contains the helper function for the stability metrics.
* **`L-SVC.ipynb`**: Contains the Linear Support Vector Classification and AUROC visualization.

## Technical Pipeline

### 1. Feature Extraction (MATLAB)
The pipeline processes raw sEEG through:
* **Adaptive Preprocessing**: Automatically adjusts signals based on local Hurst exponents ($H$) to ensure stationarity.
* **Temporal Segmentation**: Dividies data into 10 peri-ictal windows (4 Pre-ictal, 4 Ictal, 2 Post-ictal).
* **MFDFA Engine**: Calculates 11 key multifractal measures, including Singularity Spectrum width ($MFW$) and $q$-order Hurst exponents ($H_q$).

### 2. Anatomical Mapping
Features are mapped to VEP (Virtual Epileptic Patient) atlas labels and normalized to **Ipsilateral** and **Contralateral** orientations to allow for cross-patient group analysis.

### 3. Clustering & Validation
* **Unsupervised Clustering**: Uses K-means with PCA-based dimensionality reduction.
* **Stability Testing**: Validates clusters using **Leave-One-Patient-Out (LOPO)** cross-validation and Bootstrapping, measured by the **Adjusted Rand Index (ARI)**.

### 4. Classification (Python)
The final patient-level cluster proportions are used to train a **Linear SVC** with weighted classes to predict surgical resection status, evaluated via Repeated Stratified K-Fold validation.

## Requirements

* **MATLAB**: Statistics and Machine Learning Toolbox.
* **Python 3.11+**: `scikit-learn`, `pandas`, `numpy`, `matplotlib`, `seaborn`.

## Usage

1. Run `run_pipeline.m` in MATLAB to process raw data and generate Python-ready CSVs.
2. Open `L-SVC.ipynb` to train the model and generate AUROC figures.