# SpatialESD
![](https://github.com/biostatLiu/SpatialESD/blob/main/Figure%201.jpg)
===========================================================================
# 1 Overview

With the rapid advancement of spatial transcriptomics (ST) technologies, new opportunities and challenges have emerged in spatial domain detection, driven by the complex structure of spatial data and the variable performance of individual clustering methods. Designing ensemble frameworks that integrate the outcomes of multiple clustering algorithms offers an effective approach to enhancing spatial domain detection.

To address the challenges associated with seamlessly integrating results from multiple spatial domain detection (SDD) methods (BayesSpace, BASS, STAGATE, SpaGCN, and SpatialPCA) for ST data, we propose SpatialESD (Spatial EnSemble Domain detection), which leverages the enhanced ensemble clustering algorithm to improve spatial domain detection. 

To illustrate the idea, the current SpatialESD implementation embeds five such methods: BayesSpace, BASS, STAGATE, SpaGCN, and SpatialPCA. Users can also include other methods. The input data for SpatialESD includes gene expression profiles, spatial location, and histology images. The proposed SpatialESD consists of three steps : (1) executing the five spatial clustering methods to identify spatial domains in the ST data; (2) constructing the enhanced co-association (ECA) matrix for the multiple spatial domain detection results; and (3) consensus detection of spatial domains using hierarchical clustering based on the ECA similarity matrix. The ECA matrix effectively and efficiently captures multiscale direct and indirect relationships obtained from individual results, thus enhancing the final domain detection result.

The SpatialESD package offers a comprehensive framework for integrating results from multiple spatial domain detection algorithms, thereby strengthening both accuracy and robustness.

# 2 Installation Instructions

The SpatialESD package can be executed without installation. In the MATLAB environment, load the SpatialESD package by adding the following to your path:
```r
addpath('path/to/matlab');
```

Prior to running, please first install the following required R packages and Python tools. We recommend creating an isolated conda environment for the Python dependencies to prevent potential conflicts. The core dependencies can be installed using these commands:
```r
BiocManager::install("BayesSpace")
install_github("shangll123/SpatialPCA")
devtools::install_github("zhengli09/BASS")

pip install SpaGCN
cd STAGATE-main
python setup.py build
python setup.py install
```
## DEBUG
Please feel free to contact us if you have problems running our tool at dr20250051134@sxmu.edu.cn.

