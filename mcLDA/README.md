---
editor_options:
  markdown:
    wrap: 72
output: pdf_document
---


## Data

### Abstract

The Ramaswamy dataset has $n=198$ samples and each sample has features
of $p=16,063$ gene expressions and belongs to one of the $L=14$ distinct
cancer subtypes `[1]`. 

The SRBCT dataset `[2]` has $n=83$ samples and consists of microarray
analyses of childhood cancer tumors, more specifically, small round blue
cell tumors (SRBCT). These tumors are categorized into $L=4$ classes:
Burkitt lymphoma, Ewing sarcoma, neuroblastoma, and rhabdomyosarcoma.
Each sample has $p=2,308$ gene expressions as features. 

The Lymphoma dataset has $n=62$ samples and consists of $L=3$ distinct lymphoma
subtypes. These lymphoma are categorized into diffuse large B-cell
lymphoma, follicular lymphoma and chronic lymphocytic leukemia. Each
sample has $p=4026$ gene expressions as its features. We used the
preprocessed Lymphoma data in `[3]`. 

The Football dataset from kaggle contains 2022-2023 football player stats per 90 minutes. We excluded
categorical data such as the player's nationality, name, team name, and
league from our prediction. We used age, year of birth and performance
data $(p=118)$ to predict the $(n=2689)$ football player's position
$(L=10)$.

### Availability

The Ramaswamy data is available from
\url{https://hastie.su.domains/glmnet/glmnetData/}.

The SRBCT is available from rpacakge **plsgenomics** `[4]`.

The Lymphoma data is available from rpackage **spls** `[5]` .

The Football data is available from Kaggle
\url{https://www.kaggle.com/datasets/vivovinco/20222023-football-player-stats/data}.

## Code
### Abstract
Our code, entirely written in R, is organized into four key sections: Data Preparation, Simulation, Real Data Analysis, and Visualization. It includes comprehensive R scripts for simulating the results presented in Figures 1-3. Additionally, we have provided R scripts for analyzing real data, which contribute to the generation of Table 1. For visualization, we offer scripts that produce two-dimensional discriminant direction plots, as seen in Figure 4.

### Description
All statistical analyses were performed using R version 4.2.0.

### Instructions for Use
All figures and tables from the manuscript can be reproduced using the R scripts in the mcLDA.zip file that is submitted along with the manuscript. Under the master folder mcLDA,

1.  the subfolder **Data** contains the processed data file in RData format.
2.  the subfolder **results** contains simulation results for producing the Figure 1-3.
3.  the subfolder **code** contains all the code for simulation and real data analysis. There are two examples named Example1.R and Example2.R under the sparse setting and low rank setting separately.

When running the R code, please set working directory as "mcLDA/code". For preprecessing the raw data, please run the r code in the subfolder **code/preprocessing**. The datasets in "mcLDA/Data" were processed and saved in this folder. For the analysis results, please run the r code in the subfolder **code/analysis**. For visualization, please run the code in the subfolder **code/visualization**.

## References

1.  Ramaswamy, S., Tamayo, P., Rifkin, R., Mukherjee, S., Yeang, C.-H.,
    Angelo, M., Ladd, C., Reich, M., Latulippe, E., Mesirov, J. P. et
    al. (2001). Multiclass cancer diagnosis using tumor gene expression
    signatures. Proceedings of the National Academy of Sciences 98
    15149–15154.
2.  Khan, J., Wei, J. S., Ringner, M., Saal, L. H., Ladanyi, M.,
    Westermann, F., Berthold, F., Schwab, M., Antonescu, C. R.,
    Peterson, C. et al. (2001). Classification and diagnostic prediction
    of cancers using gene expression profiling and artificial neural
    networks. Nature medicine 7 673–679.
3.  Dettling, M. (2004). Bagboosting for tumor classification with gene
    expression data. Bioinformatics 20 3583–3593.
4.  Anne-Laure Boulesteix, Ghislain Durif, Sophie Lambert-Lacroix, Julie
    Peyre, and Korbinian Strimmer. (2023). *plsgenomics: PLS Analyses
    for Genomics*. R package version 1.5-2.1. Available at
    [CRAN](https://CRAN.R-project.org/package=plsgenomics).
5.  Chung D, Chun H, Keles S (2019). *spls: Sparse Partial Least Squares
    (SPLS) Regression and Classification*. R package version 2.2-3,
    <https://CRAN.R-project.org/package=spls>.
