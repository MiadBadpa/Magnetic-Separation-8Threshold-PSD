# Magnetic Separation using 8 Threshold Methods

**MATLAB codes for fully automated magnetic anomaly separation using radial PSD with 8 threshold detection methods**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

---

## Overview

This repository contains the complete MATLAB implementation of the methodology described in:

> Badpa, M., Moradzadeh, A., Norouzi, G., & Roshandel Kahoo, A. (2026). **Fully Automated Magnetic Anomaly Separation and Depth Estimation Using Radial PSD Inflection Detection**. *Pure and Applied Geophysics*.

The framework automatically separates regional (deep) and residual (shallow) magnetic anomalies using radial Power Spectral Density (PSD) analysis combined with **8 threshold detection algorithms**, without requiring any user intervention for cutoff frequency selection.

---

## Features

| Feature | Description |
|---------|-------------|
| **8 Threshold Methods** | Kneedle, Maximum Curvature, BIC, MDL, Otsu, Cumulative Energy 95%, Derivative Zero-Crossing, K-Means |
| **Soft Filtering** | Logistic (sigmoid) mask to prevent Gibbs/ringing artifacts |
| **Performance Metrics** | SSIM and RMSE evaluation (when ground truth is available) |
| **Depth Estimation** | Spectral slope method for both regional and residual components |
| **Bubble Depth Maps** | Moving-window spectral depth estimation |
| **Excel Export** | Separated components exported as Excel files for real data |
| **Synthetic Models** | Includes 4 synthetic models (3–1500 m depth, 100 m to 20 km scale) |
| **Real Datasets** | Bishop basement-relief model and Bavanat (Iran) copper deposit |

---

## Requirements

- **MATLAB R2023a** or later
- **Image Processing Toolbox** (for SSIM computation)
- **Statistics and Machine Learning Toolbox** (for k-means clustering)

---

## Repository Structure

```
Magnetic-Separation-8Threshold-PSD/
├── scripts/
│   ├── MultiThreshold_Separation.m          # Main code for synthetic data
│   ├── MultiThreshold_Separation_For_Real_Data.m  # Main code for real data (Excel input)
│   └── Fig_Mixer.m                          # Utility to combine figures
├── data/
│   ├── dt_001.mat                           # Synthetic Model 1
│   ├── dt_002.mat                           # Synthetic Model 2
│   ├── dt_Model_001_Depth1.mat              # Model 1 true regional
│   ├── dt_Model_001_Depth2.mat              # Model 1 true residual
│   ├── dt_Model_002_Depth1.mat              # Model 2 true regional
│   ├── dt_Model_002_Depth2.mat              # Model 2 true residual
│   ├── Bishop_InterpolatedData.xlsx         # Bishop model (Excel)
│   ├── Bishop_gridded_data.mat              # Bishop model (MATLAB)
│   ├── Bavanat_Mag.xlsx                     # Bavanat copper deposit data
│   └── ... (3D model visualizations)
├── LICENSE                                  # MIT License
└── README.md                                # This file
```

---

## Usage

### 1. Synthetic Data

Run the main script for synthetic models:

```matlab
MultiThreshold_Separation.m
```

**Workflow:**
1. Select a `.mat` file containing the `dt` variable (magnetic anomaly matrix)
2. (Optional) Select deep and shallow prism model files (`.m`) for prism overlays
3. (Optional) Provide ground truth regional/residual matrices for SSIM/RMSE evaluation
4. The script automatically:
   - Computes radial PSD
   - Runs all 8 threshold methods
   - Saves results (PSD plots, separation maps, performance metrics)
   - Generates depth estimates via spectral slope fitting
   - Produces bubble depth maps (moving-window)

**Output:** A timestamped folder with:
- Separate subfolders for each method (regional.mat, residual.mat, fc.mat, figures)
- `Performance_Report.csv` (if ground truth provided)
- `fc_summary.csv`
- `Depth_Deep_MultiScenario.csv` / `Depth_Shallow_MultiScenario.csv`
- `Depth_Slope_Fitting_AllMethods.png`
- `BubblePlot_Regional.png` / `BubblePlot_Residual.png`
- `Comprehensive_Report.txt`

---

### 2. Real Data (Excel Input)

Run the script for field data:

```matlab
MultiThreshold_Separation_For_Real_Data.m
```

**Workflow:**
1. Select an Excel file with columns: **x, y, z** (magnetic field in nT)
2. Specify grid size (default: 200 × 200)
3. The script automatically:
   - Grids the irregular data
   - Removes linear trend
   - Computes radial PSD
   - Runs all 8 threshold methods
   - Exports separated components as Excel files
   - Estimates depths via spectral slope fitting
   - Generates bubble depth maps

**Output:** A timestamped folder with:
- Separate subfolders for each method (regional.mat, residual.mat, fc.mat, figures, Excel export)
- `fc_summary.csv`
- `Depth_Estimates_AllMethods.csv`
- `Depth_Slope_Fitting_AllMethods.png`
- `BubblePlot_Regional.png` / `BubblePlot_Residual.png`
- `RealData_Report.txt`

---

## 8 Threshold Methods

| # | Method | Description |
|---|--------|-------------|
| 1 | **Kneedle** | Elbow point on convex hull of normalized log-PSD curve |
| 2 | **Maximum Curvature** | Point of maximum curvature on smoothed log-PSD |
| 3 | **BIC** | Bayesian Information Criterion breakpoint detection |
| 4 | **MDL** | Minimum Description Length breakpoint detection |
| 5 | **Otsu** | Image thresholding adapted to separate high/low energy |
| 6 | **Cumulative Energy 95%** | Frequency at which 95% of total energy is captured |
| 7 | **Derivative Zero-Crossing** | Inflection point where second derivative changes sign (primary method) |
| 8 | **K-Means** | Clustering of (r, PSD_dB) points into two clusters |

---

## Sample Results

### Synthetic Models

| Model | Description | Depth Range |
|-------|-------------|-------------|
| Model 1 | Two-body (deep + shallow prism) | 3–55 m |
| Model 2 | Large depth/susceptibility contrast | 10–200 m |
| Model 3 | One deep + five shallow sources | 3–55 m |
| Model 4 | Basin-scale complex (20 km × 20 km) | 100–3000 m |

### Real Datasets

| Dataset | Location | Purpose |
|---------|----------|---------|
| Bishop Model | California, USA | Basement relief mapping (~9–35 km depth) |
| Bavanat | Fars, Iran | Copper exploration (~212 m depth) |

---

## Citation

If you use this code in your research, please cite:

```bibtex
@article{Badpa2026,
  author = {Badpa, M. and Moradzadeh, A. and Norouzi, G. and Roshandel Kahoo, A.},
  title = {Fully Automated Magnetic Anomaly Separation and Depth Estimation Using Radial PSD Inflection Detection},
  journal = {Pure and Applied Geophysics},
  year = {2026},
  note = {In press}
}
```

And the code repository:

```bibtex
@misc{Badpa2026code,
  author = {Badpa, M.},
  title = {Magnetic-Separation-8Threshold-PSD: MATLAB codes for automated magnetic anomaly separation},
  year = {2026},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.XXXXXXX},
  url = {https://github.com/MiadBadpa/Magnetic-Separation-8Threshold-PSD}
}
```

---

## License

This project is licensed under the **MIT License** – see the [LICENSE](LICENSE) file for details.

---

## Contact

**Miad Badpa**  
Ph.D. Student in Mining Exploration  
University of Tehran, Iran  
miadbadpa@ut.ac.ir

---

## Acknowledgments

The authors thank Mr. Shahab Badam Firooz (Ph.D. student, Faculty of Surveying Engineering, University of Tehran) for his work on manual thresholding in the Fourier domain, which inspired the development of this study.

---

**Keywords:** Power Spectral Density · Magnetic Anomaly Separation · Fourier Transform · Inflection Point · Depth Estimation
