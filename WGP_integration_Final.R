library(tidyverse)
library(paran)
library(vegan)
library(evolqg)

setwd("~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/")
# Load data ---------------------------------------------------------------



WGP_df = read_csv("WGP_TRAITS_SCALED_FIXED_11.02.2026.csv") %>% 
  mutate(dataset = 'WGP')

WGP_trait_cols = WGP_df %>%
  dplyr::select(jaw_length:caudal2_15_17) %>%
  colnames()

# Standardise phenotypic traits -------------------------------------------

WGP_df = WGP_df %>%
  mutate(across(all_of(WGP_trait_cols), ~ as.numeric(scale(.x))))

# Population information --------------------------------------------------

pop_info = tibble(Lake_morph = c("ASHNC", "ASHNW",
                                 "MYVC", "MYVW",
                                 "SKRC", "SKRW",
                                 "CSWYC", "GTSW"),
                  pop_pair = rep(c("ASHN", "MYV", "SKR", "GTS_GAR"), each = 2),
                  ecotype = rep(c("Ambient", "Geothermal"), 4))

WGP_df = WGP_df %>%
  left_join(pop_info, by = "Lake_morph")


# Population datasets -----------------------------------------------------

ashnc_WGP = WGP_df %>%
  filter(Lake_morph == "ASHNC") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

ashnw_WGP = WGP_df %>%
  filter(Lake_morph == "ASHNW") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

myvc_WGP = WGP_df %>%
  filter(Lake_morph == "MYVC") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

myvw_WGP = WGP_df %>%
  filter(Lake_morph == "MYVW") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

skrc_WGP = WGP_df %>%
  filter(Lake_morph == "SKRC") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

skrw_WGP = WGP_df %>%
  filter(Lake_morph == "SKRW") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

cswyc_WGP = WGP_df %>%
  filter(Lake_morph == "CSWYC") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()

gtsw_WGP = WGP_df %>%
  filter(Lake_morph == "GTSW") %>%
  dplyr::select(all_of(WGP_trait_cols)) %>%
  drop_na()



# PCA ---------------------------------------------------------------------

ashnc_pca_WGP = prcomp(ashnc_WGP, center = T, scale. = T)
ashnw_pca_WGP = prcomp(ashnw_WGP, center = T, scale. = T)

myvc_pca_WGP = prcomp(myvc_WGP, center = T, scale. = T)
myvw_pca_WGP = prcomp(myvw_WGP, center = T, scale. = T)

skrc_pca_WGP = prcomp(skrc_WGP, center = T, scale. = T)
skrw_pca_WGP = prcomp(skrw_WGP, center = T, scale. = T)

cswyc_pca_WGP = prcomp(cswyc_WGP, center = T, scale. = T)
gtsw_pca_WGP = prcomp(gtsw_WGP, center = T, scale. = T)


# Horn's parallel analysis ------------------------------------------------

set.seed(1738)

horn_test = function(x) {
  
  paran(as.matrix(x),
        iterations = 1000,
        quietly = T,
        graph = F)
  
}

ashnc_horn_WGP = horn_test(ashnc_WGP)
ashnw_horn_WGP = horn_test(ashnw_WGP)

myvc_horn_WGP = horn_test(myvc_WGP)
myvw_horn_WGP = horn_test(myvw_WGP)

skrc_horn_WGP = horn_test(skrc_WGP)
skrw_horn_WGP = horn_test(skrw_WGP)

cswyc_horn_WGP = horn_test(cswyc_WGP)
gtsw_horn_WGP = horn_test(gtsw_WGP)


# Compile PCA results -----------------------------------------------------

pca_summary = function(pca, horn, traits) {
  
  var_exp = pca$sdev^2 / sum(pca$sdev^2)
  
  tibble(
    N_Fish = nrow(traits),
    Retained_PCs = horn$Retained,
    Pct_Var_Retained = sum(var_exp[seq_len(horn$Retained)]) * 100
  )
  
}

pca_axes_summary_WGP = bind_rows(
  ASHNC = pca_summary(ashnc_pca_WGP, ashnc_horn_WGP, ashnc_WGP),
  ASHNW = pca_summary(ashnw_pca_WGP, ashnw_horn_WGP, ashnw_WGP),
  MYVC = pca_summary(myvc_pca_WGP, myvc_horn_WGP, myvc_WGP),
  MYVW = pca_summary(myvw_pca_WGP, myvw_horn_WGP, myvw_WGP),
  SKRC = pca_summary(skrc_pca_WGP, skrc_horn_WGP, skrc_WGP),
  SKRW = pca_summary(skrw_pca_WGP, skrw_horn_WGP, skrw_WGP),
  CSWYC = pca_summary(cswyc_pca_WGP, cswyc_horn_WGP, cswyc_WGP),
  GTSW = pca_summary(gtsw_pca_WGP, gtsw_horn_WGP, gtsw_WGP),
  .id = "Lake_morph"
) %>%
  left_join(pop_info, by = "Lake_morph")

pca_axes_summary_WGP

write_csv(pca_axes_summary_WGP, 
          'WGP_PCA_Axes_Summary.csv')



# Covariance matrices -----------------------------------------------------

ashnc_cov_mat_WGP = cov(ashnc_WGP)
ashnw_cov_mat_WGP = cov(ashnw_WGP)

myvc_cov_mat_WGP = cov(myvc_WGP)
myvw_cov_mat_WGP = cov(myvw_WGP)

skrc_cov_mat_WGP = cov(skrc_WGP)
skrw_cov_mat_WGP = cov(skrw_WGP)

cswyc_cov_mat_WGP = cov(cswyc_WGP)
gtsw_cov_mat_WGP = cov(gtsw_WGP)

# Differences in covariance matrices --------------------------------------

ashn_div_mat_WGP = ashnw_cov_mat_WGP - ashnc_cov_mat_WGP

myv_div_mat_WGP = myvw_cov_mat_WGP - myvc_cov_mat_WGP

skr_div_mat_WGP = skrw_cov_mat_WGP - skrc_cov_mat_WGP

gts_gar_div_mat_WGP = gtsw_cov_mat_WGP - cswyc_cov_mat_WGP



# Observed Krzanowski correlations ----------------------------------------

max_axes = 6

ashn_krz_WGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(ashnc_cov_mat_WGP,
                                          ashnw_cov_mat_WGP,
                                          ret.dim = .x)))

myv_krz_WGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(myvc_cov_mat_WGP,
                                          myvw_cov_mat_WGP,
                                          ret.dim = .x)))

skr_krz_WGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(skrc_cov_mat_WGP,
                                          skrw_cov_mat_WGP,
                                          ret.dim = .x)))

gts_gar_krz_WGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(cswyc_cov_mat_WGP,
                                          gtsw_cov_mat_WGP,
                                          ret.dim = .x)))


krz_obs_WGP = bind_rows(
  ASHN = ashn_krz_WGP,
  MYV = myv_krz_WGP,
  SKR = skr_krz_WGP,
  GTS_GAR = gts_gar_krz_WGP,
  .id = "Population")

krz_obs_WGP


ggplot(krz_obs_WGP, 
       aes(x = Axes_k,
           y = Observed_Krz,
           colour = Population)) +
  geom_point(size = 3) +
  geom_line() +
  scale_x_continuous(breaks = 1:max_axes) +
  labs(x = "Number of eigenvectors",
       y = "Krzanowski correlation") 


# Permutation function ----------------------------------------------------

perm_cov = function(cold, warm) {
  
  pooled = bind_rows(cold, warm)
  
  warm_index = sample(seq_len(nrow(pooled)),
                      size = nrow(warm))
  
  perm_warm = pooled[warm_index, ]
  perm_cold = pooled[-warm_index, ]
  
  tibble(
    Cold = list(cov(perm_cold)),
    Warm = list(cov(perm_warm))
  )
  
}


# Permuted covariance matrices --------------------------------------------

set.seed(1738)

n_perm = 999

ashn_perm_cov_WGP = map_dfr(seq_len(n_perm),
                            ~ perm_cov(ashnc_WGP, ashnw_WGP),
                            .id = "Permutation")

myv_perm_cov_WGP = map_dfr(seq_len(n_perm),
                           ~ perm_cov(myvc_WGP, myvw_WGP),
                           .id = "Permutation")

skr_perm_cov_WGP = map_dfr(seq_len(n_perm),
                           ~ perm_cov(skrc_WGP, skrw_WGP),
                           .id = "Permutation")

gts_gar_perm_cov_WGP = map_dfr(seq_len(n_perm),
                               ~ perm_cov(cswyc_WGP, gtsw_WGP),
                               .id = "Permutation")

# Combine permutation datasets --------------------------------------------

krz_perm_cov_WGP = bind_rows(
  ASHN = ashn_perm_cov_WGP,
  MYV = myv_perm_cov_WGP,
  SKR = skr_perm_cov_WGP,
  GTS_GAR = gts_gar_perm_cov_WGP,
  .id = "Population"
)


# Sequential Krzanowski permutations --------------------------------------

krz_null_WGP = krz_perm_cov_WGP %>%
  crossing(Axes_k = 1:max_axes) %>%
  mutate(Null_Krz = pmap_dbl(
    list(Cold, Warm, Axes_k),
    ~ KrzCor(..1, ..2, ret.dim = ..3))) %>%
  dplyr::select(Population, Permutation, Axes_k, Null_Krz)

krz_null_WGP

# Krzanowski permutation test ---------------------------------------------

krz_seq_results_WGP = krz_null_WGP %>%
  left_join(krz_obs_WGP, by = c("Population", "Axes_k")) %>%
  group_by(Population, Axes_k) %>%
  dplyr::summarise(Observed_Krz = first(Observed_Krz),
                   Null_Mean_Krz = mean(Null_Krz),
                   P_Divergence = (sum(Null_Krz <= Observed_Krz) + 1) /(n() + 1),
                   .groups = "drop") %>%
  mutate(PC1_Angle_Deg = if_else(
    Axes_k == 1,
    acos(sqrt(pmin(1, pmax(0, Observed_Krz)))) * 180 / pi,
    NA_real_))

krz_seq_results_WGP

krz_seq_results_WGP %>% filter(P_Divergence <= 0.05)

write_csv(krz_seq_results_WGP,
          "WGP_Sequential_KrzCor_1to6.csv")



# Extract unique trait pairs ----------------------------------------------

cov_to_df = function(x) {
  
  x[upper.tri(x, diag = T)] = NA
  
  as.data.frame(x) %>%
    rownames_to_column("Trait1") %>%
    pivot_longer(
      cols = -Trait1,
      names_to = "Trait2",
      values_to = "Cov_Diff"
    ) %>%
    drop_na(Cov_Diff) %>%
    unite("TraitPair", Trait1, Trait2, sep = "__")
  
}

# Covariance divergence dataframes ----------------------------------------

ashn_div_WGP = cov_to_df(ashn_div_mat_WGP) %>%
  dplyr::rename(ASHN = Cov_Diff)

myv_div_WGP = cov_to_df(myv_div_mat_WGP) %>%
  dplyr::rename(MYV = Cov_Diff)

skr_div_WGP = cov_to_df(skr_div_mat_WGP) %>%
  dplyr::rename(SKR = Cov_Diff)

gts_gar_div_WGP = cov_to_df(gts_gar_div_mat_WGP) %>%
  dplyr::rename(GTS_GAR = Cov_Diff)

# Combine covariance differences ------------------------------------------

div_df_WGP = ashn_div_WGP %>%
  left_join(myv_div_WGP, by = "TraitPair") %>%
  left_join(skr_div_WGP, by = "TraitPair") %>%
  left_join(gts_gar_div_WGP, by = "TraitPair")

div_df_WGP

# Kendall's concordance ---------------------------------------------------

kendall_matrix_WGP = div_df_WGP %>%
  column_to_rownames("TraitPair") %>%
  as.matrix()

set.seed(42)

# Directional parallelism

kendall_signed_WGP = kendall.global(kendall_matrix_WGP,
                                    nperm = 999)

kendall_signed_post_WGP = kendall.post(kendall_matrix_WGP,
                                       mult = "BH",
                                       nperm = 999)

# Magnitude of divergence

kendall_magnitude_WGP = kendall.global(abs(kendall_matrix_WGP),
                                       nperm = 999)

# Spearman correlations

spearman_cor_WGP = cor(kendall_matrix_WGP,
                       method = "spearman")

kendall_signed_WGP
kendall_signed_post_WGP
kendall_magnitude_WGP
spearman_cor_WGP


# Directional consistency -------------------------------------------------

pop_cols = c("ASHN", "MYV", "SKR", "GTS_GAR")

div_summary_WGP = div_df_WGP %>%
  rowwise() %>%
  dplyr::mutate(Mean_Div = mean(c_across(all_of(pop_cols))),
                SD_Div = sd(c_across(all_of(pop_cols))),
                Direction = case_when(
                  all(c_across(all_of(pop_cols)) > 0) ~ "Increase",
                  all(c_across(all_of(pop_cols)) < 0) ~ "Decrease",
                  TRUE ~ "Mixed"),
                Same_Sign = Direction != "Mixed",
                Consistency_t = Mean_Div / (SD_Div / sqrt(length(pop_cols)))) %>%
  ungroup()

div_summary_WGP


# Permutation of covariance differences ------------------------------------

set.seed(1738)

n_perm = 10000

perm_div = function(x) {
  
  x %>%
    dplyr::mutate(across(all_of(pop_cols), ~ sample(.x))) %>%
    dplyr::mutate(Null_Mean = rowMeans(pick(all_of(pop_cols)))) %>%
    dplyr::select(TraitPair, Null_Mean)
  
}

div_null_WGP = purrr::map_dfr(seq_len(n_perm),
                              ~ perm_div(div_df_WGP),
                              .id = "Permutation")


# Test observed covariance divergence -------------------------------------

div_pvals_WGP = div_null_WGP %>%
  left_join(
    div_summary_WGP %>%
      dplyr::select(TraitPair, Mean_Div),
    by = "TraitPair"
  ) %>%
  group_by(TraitPair) %>%
  dplyr::summarise(
    Perm_Mean = mean(Null_Mean),
    Perm_SD = sd(Null_Mean),
    P_raw = (sum(abs(Null_Mean) >= abs(Mean_Div)) + 1) /
      (n() + 1),
    .groups = "drop"
  )



# Compile results ---------------------------------------------------------

results_table_WGP = div_summary_WGP %>%
  left_join(div_pvals_WGP, by = "TraitPair") %>%
  dplyr::mutate(
    Z_score = (Mean_Div - Perm_Mean) / Perm_SD,
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(Same_Sign), desc(abs(Consistency_t)))

parallel_only_WGP = results_table_WGP %>%
  filter(Same_Sign == T)

parallel_sig_WGP = results_table_WGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

results_table_WGP %>%
  filter(Same_Sign == T,
         P_FDR < 0.05)

write_csv(results_table_WGP,
          "WGP_All_TraitPairs.csv")

write_csv(parallel_only_WGP,
          "WGP_Strictly_Parallel_TraitPairs.csv")

write_csv(parallel_sig_WGP,
          "WGP_Significant_Parallel_TraitPairs.csv")

##


# Trait enrichment --------------------------------------------------------

trait_hub_counts_WGP = results_table_WGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05) %>%
  dplyr::select(TraitPair) %>%
  separate_longer_delim(TraitPair, delim = "__") %>%
  dplyr::rename(Trait = TraitPair) %>%
  dplyr::count(Trait, sort = T)

trait_hub_counts


ggplot(trait_hub_counts_WGP,
       aes(x = reorder(Trait, n), y = n)) +
  geom_col() +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of consistent covariance shifts") 


# Significant directionally consistent trait pairs -------------------------

hits_WGP = results_table_WGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

total_hits_WGP = nrow(hits_WGP)

trait_cols_WGP = WGP_df %>%
  dplyr::select(jaw_length:caudal2_15_17)

n_traits_WGP = length(trait_cols_WGP)
trait_names_WGP = colnames(trait_cols_WGP)

n_possible_pairs_WGP = choose(n_traits_WGP, 2)

n_pairs_per_trait_WGP = n_traits_WGP - 1

# Hypergeometric enrichment of top trait -----------------------------------

top_hub_WGP = trait_hub_counts_WGP %>%
  slice_max(n, n = 1, with_ties = F)

top_hub_enrichment_WGP = top_hub_WGP %>%
  dplyr::mutate(
    Expected = total_hits_WGP * (n_pairs_per_trait_WGP / n_possible_pairs_WGP),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_WGP,
                   n = n_possible_pairs_WGP - n_pairs_per_trait_WGP,
                   k = total_hits_WGP,
                   lower.tail = F))

top_hub_enrichment_WGP

# Hypergeometric enrichment across all traits ------------------------------

n_trait_WGPs = length(trait_names_WGP)

n_possible_pairs_WGP = choose(n_traits_WGP, 2)

n_pairs_per_trait_WGP = n_traits_WGP - 1

trait_enrichment_WGP = trait_hub_counts_WGP %>%
  tidyr::complete(Trait = trait_names_WGP,
                  fill = list(n = 0)) %>%
  dplyr::mutate(
    Expected = total_hits_WGP * (n_pairs_per_trait_WGP / n_possible_pairs_WGP),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_WGP,
                   n = n_possible_pairs_WGP - n_pairs_per_trait_WGP,
                   k = total_hits_WGP,
                   lower.tail = F),
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(n))

trait_enrichment_WGP

write_csv(trait_enrichment_WGP,
          "WGP_Trait_Enrichment.csv")

ggplot(trait_enrichment_WGP,
       aes(x = reorder(Trait, n),
           y = n,
           fill = P_raw < 0.05)) +
  geom_col() +
  geom_hline(yintercept = unique(trait_enrichment_WGP$Expected),
             linetype = "dashed",
             colour = "red") +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of parallel covariance shifts",
       fill = "Significant enrichment")

# Binomial test of directional parallelism ---------------------------------

n_pairs_WGP = nrow(results_table_WGP)

n_parallel_WGP = results_table_WGP %>%
  filter(Same_Sign == T) %>%
  nrow()

# Expected probability of directional parallelism
p_expected_WGP = 2 * (0.5^4)

binom_parallel_WGP = binom.test(n_parallel_WGP,
                                n_pairs_WGP,
                                p = p_expected_WGP,
                                alternative = "greater")

binom_parallel_WGP


parallel_summary_WGP = tibble(
  Total_Pairs = n_pairs_WGP,
  Observed_Parallel = n_parallel_WGP,
  Expected_Parallel = n_pairs_WGP * p_expected_WGP,
  Observed_Proportion = n_parallel_WGP / n_pairs_WGP,
  Expected_Proportion = p_expected_WGP,
  P_value = binom_parallel_WGP$p.value)

parallel_summary_WGP


# WGP integration network -------------------------------------------------


WGP_network_df = results_table_WGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05) %>% 
  separate(TraitPair,
           into = c("Trait1", "Trait2"),
           sep = "__") %>%
  dplyr::mutate(Magnitude = abs(Mean_Div)) %>% 
  separate(col = Trait1, 
           into = c('lm', 
                    't1', 
                    't2'), 
           sep = '_') %>% 
  unite(col = Trait1, 
        c('lm', 
          't1', 
          't2'), 
        sep = ' ', 
        na.rm = TRUE) %>% 
  separate(col = Trait2, 
           into = c('lm', 
                    't1', 
                    't2'), 
           sep = '_') %>% 
  unite(col = Trait2, 
        c('lm', 
          't1', 
          't2'), 
        sep = ' ', 
        na.rm = TRUE)



WGP_trait_network = graph_from_data_frame(d = WGP_network_df,
                                          directed = FALSE)

V(WGP_trait_network)$Degree = degree(WGP_trait_network)

set.seed(42)
#8896ab
# ggraph(WGP_trait_network, layout = "fr") +
p = ggraph(WGP_trait_network, layout = "fr")+
  geom_edge_link(aes(colour = Direction,
                     width = Magnitude),
                 alpha = 0.7) +
  geom_node_point(aes(size = Degree),
                  colour = "#8896ab") +
  # geom_node_text(aes(label = name),
  #                repel = TRUE,
  #                size = 3.5, 
  #                nudge_x = p$data$x * .1, 
  #                nudge_y = p$data$y * .1) +
  scale_edge_colour_manual(
    values = c("Increase" = "#d81159",
               "Decrease" = "#218380")) +
  scale_edge_width(range = c(0.5, 3)) +
  scale_size_continuous(range = c(3, 12)) +
  labs(edge_colour = "Covariance divergence",
       edge_width = "Magnitude",
       size = "Trait connectivity") +
  theme_void()

WGP_trait_network = p+ geom_node_text(aes(label = name),
                                      repel = TRUE,
                                      size = 3.5, 
                                      nudge_x = p$data$x * .1, 
                                      nudge_y = p$data$y * .09)+
  theme(legend.position = 'none')

ggsave('WGP_trait_integration_network.svg', 
       plot = WGP_trait_network, 
       dpi = 'retina', 
       units = 'cm')


WGP_network_stats = tibble(
  Trait = V(WGP_trait_network)$name,
  Degree = degree(WGP_trait_network),
  Betweenness = betweenness(WGP_trait_network,
                            directed = FALSE),
  Strength = strength(WGP_trait_network,
                      weights = abs(E(WGP_trait_network)$Mean_Div))) %>%
  arrange(desc(Degree))

