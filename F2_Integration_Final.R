
# Integration paper - Can I finally slay the dragon?  ---------------------

library(tidyverse)
library(paran)      # Horn's Parallel Analysis on N x 33 individual data
library(vegan)      # Kendall's W (kendall.global / kendall.post)
library(evolqg)     # Krzanowski subspace correlation (KrzCor)
library(patchwork)

setwd('~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/')


F2_data = read_csv('F2_Original_univariate_traits_FIXED_11.02.2026.csv')
