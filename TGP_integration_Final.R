library(tidyverse)
library(paran)
library(vegan)
library(evolqg)

setwd("~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/")
# Load data ---------------------------------------------------------------



TGP_df = read_csv("TGP_TRAITS_SCALED_FIXED_11.02.2026.csv") %>% 
  mutate(dataset = 'TGP')

TGP_trait_cols = TGP_df %>%
  dplyr::select(jaw_length:caudal2_15_17) %>%
  colnames()

# Standardise phenotypic traits -------------------------------------------

TGP_df = TGP_df %>%
  mutate(across(all_of(TGP_trait_cols), ~ as.numeric(scale(.x))))

# Population information --------------------------------------------------

pop_info = tibble(Lake_morph = c("ASHNC", "ASHNW",
                                 "MYVC", "MYVW",
                                 "SKRC", "SKRW",
                                 "CSWYC", "GTSW"),
                  pop_pair = rep(c("ASHN", "MYV", "SKR", "GTS_GAR"), each = 2),
                  ecotype = rep(c("Ambient", "Geothermal"), 4))

TGP_df = TGP_df %>%
  left_join(pop_info, by = "Lake_morph")


# Population datasets -----------------------------------------------------

ashnc_TGP = TGP_df %>%
  filter(Lake_morph == "ASHNC") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

ashnw_TGP = TGP_df %>%
  filter(Lake_morph == "ASHNW") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

myvc_TGP = TGP_df %>%
  filter(Lake_morph == "MYVC") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

myvw_TGP = TGP_df %>%
  filter(Lake_morph == "MYVW") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

skrc_TGP = TGP_df %>%
  filter(Lake_morph == "SKRC") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

skrw_TGP = TGP_df %>%
  filter(Lake_morph == "SKRW") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

cswyc_TGP = TGP_df %>%
  filter(Lake_morph == "CSWYC") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()

gtsw_TGP = TGP_df %>%
  filter(Lake_morph == "GTSW") %>%
  dplyr::select(all_of(TGP_trait_cols)) %>%
  drop_na()



# PCA ---------------------------------------------------------------------

ashnc_pca_TGP = prcomp(ashnc_TGP, center = T, scale. = T)
ashnw_pca_TGP = prcomp(ashnw_TGP, center = T, scale. = T)

myvc_pca_TGP = prcomp(myvc_TGP, center = T, scale. = T)
myvw_pca_TGP = prcomp(myvw_TGP, center = T, scale. = T)

skrc_pca_TGP = prcomp(skrc_TGP, center = T, scale. = T)
skrw_pca_TGP = prcomp(skrw_TGP, center = T, scale. = T)

cswyc_pca_TGP = prcomp(cswyc_TGP, center = T, scale. = T)
gtsw_pca_TGP = prcomp(gtsw_TGP, center = T, scale. = T)


# Horn's parallel analysis ------------------------------------------------

set.seed(1738)

horn_test = function(x) {
  
  paran(as.matrix(x),
        iterations = 1000,
        quietly = T,
        graph = F)
  
}

ashnc_horn_TGP = horn_test(ashnc_TGP)
ashnw_horn_TGP = horn_test(ashnw_TGP)

myvc_horn_TGP = horn_test(myvc_TGP)
myvw_horn_TGP = horn_test(myvw_TGP)

skrc_horn_TGP = horn_test(skrc_TGP)
skrw_horn_TGP = horn_test(skrw_TGP)

cswyc_horn_TGP = horn_test(cswyc_TGP)
gtsw_horn_TGP = horn_test(gtsw_TGP)


# Compile PCA results -----------------------------------------------------

pca_summary = function(pca, horn, traits) {
  
  var_exp = pca$sdev^2 / sum(pca$sdev^2)
  
  tibble(
    N_Fish = nrow(traits),
    Retained_PCs = horn$Retained,
    Pct_Var_Retained = sum(var_exp[seq_len(horn$Retained)]) * 100
  )
  
}

pca_axes_summary_TGP = bind_rows(
  ASHNC = pca_summary(ashnc_pca_TGP, ashnc_horn_TGP, ashnc_TGP),
  ASHNW = pca_summary(ashnw_pca_TGP, ashnw_horn_TGP, ashnw_TGP),
  MYVC = pca_summary(myvc_pca_TGP, myvc_horn_TGP, myvc_TGP),
  MYVW = pca_summary(myvw_pca_TGP, myvw_horn_TGP, myvw_TGP),
  SKRC = pca_summary(skrc_pca_TGP, skrc_horn_TGP, skrc_TGP),
  SKRW = pca_summary(skrw_pca_TGP, skrw_horn_TGP, skrw_TGP),
  CSWYC = pca_summary(cswyc_pca_TGP, cswyc_horn_TGP, cswyc_TGP),
  GTSW = pca_summary(gtsw_pca_TGP, gtsw_horn_TGP, gtsw_TGP),
  .id = "Lake_morph"
) %>%
  left_join(pop_info, by = "Lake_morph")

pca_axes_summary_TGP

write_csv(pca_axes_summary_TGP, 
          'TGP_PCA_Axes_Summary.csv')



# Covariance matrices -----------------------------------------------------

ashnc_cov_mat_TGP = cov(ashnc_TGP)
ashnw_cov_mat_TGP = cov(ashnw_TGP)

myvc_cov_mat_TGP = cov(myvc_TGP)
myvw_cov_mat_TGP = cov(myvw_TGP)

skrc_cov_mat_TGP = cov(skrc_TGP)
skrw_cov_mat_TGP = cov(skrw_TGP)

cswyc_cov_mat_TGP = cov(cswyc_TGP)
gtsw_cov_mat_TGP = cov(gtsw_TGP)

# Differences in covariance matrices --------------------------------------

ashn_div_mat_TGP = ashnw_cov_mat_TGP - ashnc_cov_mat_TGP

myv_div_mat_TGP = myvw_cov_mat_TGP - myvc_cov_mat_TGP

skr_div_mat_TGP = skrw_cov_mat_TGP - skrc_cov_mat_TGP

gts_gar_div_mat_TGP = gtsw_cov_mat_TGP - cswyc_cov_mat_TGP



# Observed Krzanowski correlations ----------------------------------------

max_axes = 6

ashn_krz_TGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(ashnc_cov_mat_TGP,
                                          ashnw_cov_mat_TGP,
                                          ret.dim = .x)))

myv_krz_TGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(myvc_cov_mat_TGP,
                                          myvw_cov_mat_TGP,
                                          ret.dim = .x)))

skr_krz_TGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(skrc_cov_mat_TGP,
                                          skrw_cov_mat_TGP,
                                          ret.dim = .x)))

gts_gar_krz_TGP = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(cswyc_cov_mat_TGP,
                                          gtsw_cov_mat_TGP,
                                          ret.dim = .x)))


krz_obs_TGP = bind_rows(
  ASHN = ashn_krz_TGP,
  MYV = myv_krz_TGP,
  SKR = skr_krz_TGP,
  GTS_GAR = gts_gar_krz_TGP,
  .id = "Population")

krz_obs_TGP


ggplot(krz_obs_TGP, 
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

ashn_perm_cov_TGP = map_dfr(seq_len(n_perm),
                             ~ perm_cov(ashnc_TGP, ashnw_TGP),
                             .id = "Permutation")

myv_perm_cov_TGP = map_dfr(seq_len(n_perm),
                            ~ perm_cov(myvc_TGP, myvw_TGP),
                            .id = "Permutation")

skr_perm_cov_TGP = map_dfr(seq_len(n_perm),
                            ~ perm_cov(skrc_TGP, skrw_TGP),
                            .id = "Permutation")

gts_gar_perm_cov_TGP = map_dfr(seq_len(n_perm),
                                ~ perm_cov(cswyc_TGP, gtsw_TGP),
                                .id = "Permutation")

# Combine permutation datasets --------------------------------------------

krz_perm_cov_TGP = bind_rows(
  ASHN = ashn_perm_cov_TGP,
  MYV = myv_perm_cov_TGP,
  SKR = skr_perm_cov_TGP,
  GTS_GAR = gts_gar_perm_cov_TGP,
  .id = "Population"
)


# Sequential Krzanowski permutations --------------------------------------

krz_null_TGP = krz_perm_cov_TGP %>%
  crossing(Axes_k = 1:max_axes) %>%
  mutate(Null_Krz = pmap_dbl(
    list(Cold, Warm, Axes_k),
    ~ KrzCor(..1, ..2, ret.dim = ..3))) %>%
  dplyr::select(Population, Permutation, Axes_k, Null_Krz)

krz_null_TGP

# Krzanowski permutation test ---------------------------------------------

krz_seq_results_TGP = krz_null_TGP %>%
  left_join(krz_obs_TGP, by = c("Population", "Axes_k")) %>%
  group_by(Population, Axes_k) %>%
  dplyr::summarise(Observed_Krz = first(Observed_Krz),
                   Null_Mean_Krz = mean(Null_Krz),
                   P_Divergence = (sum(Null_Krz <= Observed_Krz) + 1) /(n() + 1),
                   .groups = "drop") %>%
  mutate(PC1_Angle_Deg = if_else(
    Axes_k == 1,
    acos(sqrt(pmin(1, pmax(0, Observed_Krz)))) * 180 / pi,
    NA_real_))

krz_seq_results_TGP

krz_seq_results_TGP %>% filter(P_Divergence <= 0.05)
write_csv(krz_seq_results_TGP,
          "TGP_Sequential_KrzCor_1to6.csv")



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

ashn_div_TGP = cov_to_df(ashn_div_mat_TGP) %>%
  dplyr::rename(ASHN = Cov_Diff)

myv_div_TGP = cov_to_df(myv_div_mat_TGP) %>%
  dplyr::rename(MYV = Cov_Diff)

skr_div_TGP = cov_to_df(skr_div_mat_TGP) %>%
  dplyr::rename(SKR = Cov_Diff)

gts_gar_div_TGP = cov_to_df(gts_gar_div_mat_TGP) %>%
  dplyr::rename(GTS_GAR = Cov_Diff)

# Combine covariance differences ------------------------------------------

div_df_TGP = ashn_div_TGP %>%
  left_join(myv_div_TGP, by = "TraitPair") %>%
  left_join(skr_div_TGP, by = "TraitPair") %>%
  left_join(gts_gar_div_TGP, by = "TraitPair")

div_df_TGP

# Kendall's concordance ---------------------------------------------------

kendall_matrix_TGP = div_df_TGP %>%
  column_to_rownames("TraitPair") %>%
  as.matrix()

set.seed(42)

# Directional parallelism

kendall_signed_TGP = kendall.global(kendall_matrix_TGP,
                                     nperm = 999)

kendall_signed_post_TGP = kendall.post(kendall_matrix_TGP,
                                        mult = "BH",
                                        nperm = 999)

# Magnitude of divergence

kendall_magnitude_TGP = kendall.global(abs(kendall_matrix_TGP),
                                        nperm = 999)

# Spearman correlations

spearman_cor_TGP = cor(kendall_matrix_TGP,
                        method = "spearman")

kendall_signed_TGP
kendall_signed_post_TGP
kendall_magnitude_TGP
spearman_cor_TGP


# Directional consistency -------------------------------------------------

pop_cols = c("ASHN", "MYV", "SKR", "GTS_GAR")

div_summary_TGP = div_df_TGP %>%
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

div_summary_TGP


# Permutation of covariance differences ------------------------------------

set.seed(1738)

n_perm = 10000

perm_div = function(x) {
  
  x %>%
    dplyr::mutate(across(all_of(pop_cols), ~ sample(.x))) %>%
    dplyr::mutate(Null_Mean = rowMeans(pick(all_of(pop_cols)))) %>%
    dplyr::select(TraitPair, Null_Mean)
  
}

div_null_TGP = purrr::map_dfr(seq_len(n_perm),
                               ~ perm_div(div_df_TGP),
                               .id = "Permutation")


# Test observed covariance divergence -------------------------------------

div_pvals_TGP = div_null_TGP %>%
  left_join(
    div_summary_TGP %>%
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

results_table_TGP = div_summary_TGP %>%
  left_join(div_pvals_TGP, by = "TraitPair") %>%
  dplyr::mutate(
    Z_score = (Mean_Div - Perm_Mean) / Perm_SD,
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(Same_Sign), desc(abs(Consistency_t)))

parallel_only_TGP = results_table_TGP %>%
  filter(Same_Sign == T)

parallel_sig_TGP = results_table_TGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

results_table_TGP %>%
  filter(Same_Sign == T,
         P_FDR < 0.05)

write_csv(results_table_TGP,
          "TGP_All_TraitPairs.csv")

write_csv(parallel_only_TGP,
          "TGP_Strictly_Parallel_TraitPairs.csv")

write_csv(parallel_sig_TGP,
          "TGP_Significant_Parallel_TraitPairs.csv")

##


# Trait enrichment --------------------------------------------------------

trait_hub_counts_TGP = results_table_TGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05) %>%
  dplyr::select(TraitPair) %>%
  separate_longer_delim(TraitPair, delim = "__") %>%
  dplyr::rename(Trait = TraitPair) %>%
  dplyr::count(Trait, sort = T)

trait_hub_counts


ggplot(trait_hub_counts_TGP,
       aes(x = reorder(Trait, n), y = n)) +
  geom_col() +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of consistent covariance shifts") 


# Significant directionally consistent trait pairs -------------------------

hits_TGP = results_table_TGP %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

total_hits_TGP = nrow(hits_TGP)

trait_cols_TGP = TGP_df %>%
  dplyr::select(jaw_length:caudal2_15_17)

n_traits_TGP = length(trait_cols_TGP)
trait_names_TGP = colnames(trait_cols_TGP)

n_possible_pairs_TGP = choose(n_traits_TGP, 2)

n_pairs_per_trait_TGP = n_traits_TGP - 1

# Hypergeometric enrichment of top trait -----------------------------------

top_hub_TGP = trait_hub_counts_TGP %>%
  slice_max(n, n = 1, with_ties = F)

top_hub_enrichment_TGP = top_hub_TGP %>%
  dplyr::mutate(
    Expected = total_hits_TGP * (n_pairs_per_trait_TGP / n_possible_pairs_TGP),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_TGP,
                   n = n_possible_pairs_TGP - n_pairs_per_trait_TGP,
                   k = total_hits_TGP,
                   lower.tail = F))

top_hub_enrichment_TGP

# Hypergeometric enrichment across all traits ------------------------------

n_trait_TGPs = length(trait_names_TGP)

n_possible_pairs_TGP = choose(n_traits_TGP, 2)

n_pairs_per_trait_TGP = n_traits_TGP - 1

trait_enrichment_TGP = trait_hub_counts_TGP %>%
  tidyr::complete(Trait = trait_names_TGP,
                  fill = list(n = 0)) %>%
  dplyr::mutate(
    Expected = total_hits_TGP * (n_pairs_per_trait_TGP / n_possible_pairs_TGP),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_TGP,
                   n = n_possible_pairs_TGP - n_pairs_per_trait_TGP,
                   k = total_hits_TGP,
                   lower.tail = F),
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(n))

trait_enrichment_TGP

write_csv(trait_enrichment_TGP,
          "TGP_Trait_Enrichment.csv")

ggplot(trait_enrichment_TGP,
       aes(x = reorder(Trait, n),
           y = n,
           fill = P_raw < 0.05)) +
  geom_col() +
  geom_hline(yintercept = unique(trait_enrichment_TGP$Expected),
             linetype = "dashed",
             colour = "red") +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of parallel covariance shifts",
       fill = "Significant enrichment")

# Binomial test of directional parallelism ---------------------------------

n_pairs_TGP = nrow(results_table_TGP)

n_parallel_TGP = results_table_TGP %>%
  filter(Same_Sign == T) %>%
  nrow()

# Expected probability of directional parallelism
p_expected_TGP = 2 * (0.5^4)

binom_parallel_TGP = binom.test(n_parallel_TGP,
                                 n_pairs_TGP,
                                 p = p_expected_TGP,
                                 alternative = "greater")

binom_parallel_TGP


parallel_summary_TGP = tibble(
  Total_Pairs = n_pairs_TGP,
  Observed_Parallel = n_parallel_TGP,
  Expected_Parallel = n_pairs_TGP * p_expected_TGP,
  Observed_Proportion = n_parallel_TGP / n_pairs_TGP,
  Expected_Proportion = p_expected_TGP,
  P_value = binom_parallel_TGP$p.value)

parallel_summary_TGP


# TGP integration network -------------------------------------------------


TGP_network_df = results_table_TGP %>%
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



TGP_trait_network = graph_from_data_frame(d = TGP_network_df,
                                           directed = FALSE)

V(TGP_trait_network)$Degree = degree(TGP_trait_network)

set.seed(42)
#8896ab
# ggraph(TGP_trait_network, layout = "fr") +
p = ggraph(TGP_trait_network, layout = "fr")+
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

TGP_trait_network = p+ geom_node_text(aes(label = name),
                                       repel = TRUE,
                                       size = 3.5, 
                                       nudge_x = p$data$x * .1, 
                                       nudge_y = p$data$y * .09)+
  theme(legend.position = 'none')

ggsave('TGP_trait_integration_network.svg', 
       plot = TGP_trait_network, 
       dpi = 'retina', 
       units = 'cm')


sTGP_network_stats = tibble(
  Trait = V(TGP_trait_network)$name,
  Degree = degree(TGP_trait_network),
  Betweenness = betweenness(TGP_trait_network,
                            directed = FALSE),
  Strength = strength(TGP_trait_network,
                      weights = abs(E(TGP_trait_network)$Mean_Div))) %>%
  arrange(desc(Degree))

