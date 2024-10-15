# ARGOS-RAL
 Automating the discovery of partial differential equations in dynamical systems

- All testing codes are in Tests/R_codes, and output data are in Tests/Outputs, ending with *.RData*.
- The *Data* folder contains all PDE data used in the paper. 
- The *Functions* folder contains all R functions used to build the candidate library and the recurrent adaptive lasso. 
- The *PDE_solver* folder contains all codes for solving PDEs. 
- The *Figures* folder contains the results *.png* graphs used in the paper and ann *.R* file used for creating *.png* graphs. 

# Citation
This repository contains codes and data for the paper [Automating the discovery of partial differential equations in dynamical systems](http://doi.org/10.1088/2632-2153/ad682f). If you use codes or data for academic research, you are encouraged to cite the following paper:
```
@article{Li_2024,
author = {Weizhen Li and Rui Carvalho},
title = {Automating the discovery of partial differential equations in dynamical systems},
journal = {Machine Learning: Science and Technology},
year = {2024},
volume = {5},
number = {3},
pages = {035046},
doi = {10.1088/2632-2153/ad682f}
}
```

# Requirements
## Programming 
We write most scripts in R, but some functions are written in Python, so we use the R package `reticulate` to call Python functions in R. 
```
R>=4.1.x
Python>=3.9.x
Matlab>=2019
```

## R packages
```
library(pracma)
library(R.matlab)
library(glmnet)
library(dplyr)
library(signal)
library(orthopolynom)
library(reticulate)
library(signal)
library(Deriv)
library(Metrics)
library(purrr)
library(SMFilter)
library(ggplot2)
library(tidyr)
library(tidyverse)
library(scales)
library(cowplot)
library(ggh4x)
library(stringr)
library(ggpubr)
library(scales)
library(gridExtra)
library(tibble)
library(dplyr)
library(plotly)
library(plot3D)
```

## Python Packages
```
numpy
scipy
scikit_learn
opencv_python
pandas
matplotlib
multiprocessing
```

When running tests, please check whether the working folder is correct. 
