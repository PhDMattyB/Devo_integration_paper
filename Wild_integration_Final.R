library(tidyverse)
library(paran)
library(vegan)
library(evolqg)

setwd("~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/")
# Load data ---------------------------------------------------------------



Wild_df = read_csv("WILD_SCALED_FIXED_27.05.2026.csv") %>% 
  mutate(dataset = 'Wild')

Wild_trait_cols = Wild_df %>%
  dplyr::select(jaw_length:Opercular_Rotation) %>%
  colnames()

# Standardise phenotypic traits -------------------------------------------

Wild_df = Wild_df %>%
  mutate(across(all_of(Wild_trait_cols), ~ as.numeric(scale(.x))))

# Population information --------------------------------------------------

pop_info = tibble(Lake_morph = c("ASHNC", "ASHNW",
                                 "MYVC", "MYVW",
                                 "SKRC", "SKRW",
                                 "CSWYC", "GTSW"),
                  pop_pair = rep(c("ASHN", "MYV", "SKR", "GTS_GAR"), each = 2),
                  ecotype = rep(c("Ambient", "Geothermal"), 4))

Wild_df = Wild_df %>%
  left_join(pop_info, by = "Lake_morph")


# Population datasets -----------------------------------------------------

ashnc_wild = Wild_df %>%
  filter(Lake_morph == "ASHNC") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

ashnw_wild = Wild_df %>%
  filter(Lake_morph == "ASHNW") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

myvc_wild = Wild_df %>%
  filter(Lake_morph == "MYVC") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

myvw_wild = Wild_df %>%
  filter(Lake_morph == "MYVW") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

skrc_wild = Wild_df %>%
  filter(Lake_morph == "SKRC") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

skrw_wild = Wild_df %>%
  filter(Lake_morph == "SKRW") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

cswyc_wild = Wild_df %>%
  filter(Lake_morph == "CSWY") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()

gtsw_wild = Wild_df %>%
  filter(Lake_morph == "GTS") %>%
  dplyr::select(all_of(Wild_trait_cols)) %>%
  drop_na()



# PCA ---------------------------------------------------------------------

ashnc_pca_wild = prcomp(ashnc_wild, center = T, scale. = T)
ashnw_pca_wild = prcomp(ashnw_wild, center = T, scale. = T)

myvc_pca_wild = prcomp(myvc_wild, center = T, scale. = T)
myvw_pca_wild = prcomp(myvw_wild, center = T, scale. = T)

skrc_pca_wild = prcomp(skrc_wild, center = T, scale. = T)
skrw_pca_wild = prcomp(skrw_wild, center = T, scale. = T)

cswyc_pca_wild = prcomp(cswyc_wild, center = T, scale. = T)
gtsw_pca_wild = prcomp(gtsw_wild, center = T, scale. = T)


# Horn's parallel analysis ------------------------------------------------

set.seed(1738)

horn_test = function(x) {
  
  paran(as.matrix(x),
        iterations = 1000,
        quietly = T,
        graph = F)
  
}

ashnc_horn_wild = horn_test(ashnc_wild)
ashnw_horn_wild = horn_test(ashnw_wild)

myvc_horn_wild = horn_test(myvc_wild)
myvw_horn_wild = horn_test(myvw_wild)

skrc_horn_wild = horn_test(skrc_wild)
skrw_horn_wild = horn_test(skrw_wild)

cswyc_horn_wild = horn_test(cswyc_wild)
gtsw_horn_wild = horn_test(gtsw_wild)


# Compile PCA results -----------------------------------------------------

pca_summary = function(pca, horn, traits) {
  
  var_exp = pca$sdev^2 / sum(pca$sdev^2)
  
  tibble(
    N_Fish = nrow(traits),
    Retained_PCs = horn$Retained,
    Pct_Var_Retained = sum(var_exp[seq_len(horn$Retained)]) * 100
  )
  
}

pca_axes_summary_wild = bind_rows(
  ASHNC = pca_summary(ashnc_pca_wild, ashnc_horn_wild, ashnc_wild),
  ASHNW = pca_summary(ashnw_pca_wild, ashnw_horn_wild, ashnw_wild),
  MYVC = pca_summary(myvc_pca_wild, myvc_horn_wild, myvc_wild),
  MYVW = pca_summary(myvw_pca_wild, myvw_horn_wild, myvw_wild),
  SKRC = pca_summary(skrc_pca_wild, skrc_horn_wild, skrc_wild),
  SKRW = pca_summary(skrw_pca_wild, skrw_horn_wild, skrw_wild),
  CSWYC = pca_summary(cswyc_pca_wild, cswyc_horn_wild, cswyc_wild),
  GTSW = pca_summary(gtsw_pca_wild, gtsw_horn_wild, gtsw_wild),
  .id = "Lake_morph"
) %>%
  left_join(pop_info, by = "Lake_morph")

pca_axes_summary_wild

write_csv(pca_axes_summary_wild, 
          'Wild_PCA_Axes_Summary.csv')



# Covariance matrices -----------------------------------------------------

ashnc_cov_mat_wild = cov(ashnc_wild)
ashnw_cov_mat_wild = cov(ashnw_wild)

myvc_cov_mat_wild = cov(myvc_wild)
myvw_cov_mat_wild = cov(myvw_wild)

skrc_cov_mat_wild = cov(skrc_wild)
skrw_cov_mat_wild = cov(skrw_wild)

cswyc_cov_mat_wild = cov(cswyc_wild)
gtsw_cov_mat_wild = cov(gtsw_wild)

# Differences in covariance matrices --------------------------------------

ashn_div_mat_wild = ashnw_cov_mat_wild - ashnc_cov_mat_wild

myv_div_mat_wild = myvw_cov_mat_wild - myvc_cov_mat_wild

skr_div_mat_wild = skrw_cov_mat_wild - skrc_cov_mat_wild

gts_gar_div_mat_wild = gtsw_cov_mat_wild - cswyc_cov_mat_wild



# Observed Krzanowski correlations ----------------------------------------

max_axes = 6

ashn_krz_wild = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(ashnc_cov_mat_wild,
                                          ashnw_cov_mat_wild,
                                          ret.dim = .x)))

myv_krz_wild = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(myvc_cov_mat_wild,
                                          myvw_cov_mat_wild,
                                          ret.dim = .x)))

skr_krz_wild = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(skrc_cov_mat_wild,
                                          skrw_cov_mat_wild,
                                          ret.dim = .x)))

gts_gar_krz_wild = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(cswyc_cov_mat_wild,
                                          gtsw_cov_mat_wild,
                                          ret.dim = .x)))


krz_obs_wild = bind_rows(
  ASHN = ashn_krz_wild,
  MYV = myv_krz_wild,
  SKR = skr_krz_wild,
  GTS_GAR = gts_gar_krz_wild,
  .id = "Population")

krz_obs_wild


ggplot(krz_obs_wild, 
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

ashn_perm_cov_wild = map_dfr(seq_len(n_perm),
                        ~ perm_cov(ashnc_wild, ashnw_wild),
                        .id = "Permutation")

myv_perm_cov_wild = map_dfr(seq_len(n_perm),
                       ~ perm_cov(myvc_wild, myvw_wild),
                       .id = "Permutation")

skr_perm_cov_wild = map_dfr(seq_len(n_perm),
                       ~ perm_cov(skrc_wild, skrw_wild),
                       .id = "Permutation")

gts_gar_perm_cov_wild = map_dfr(seq_len(n_perm),
                           ~ perm_cov(cswyc_wild, gtsw_wild),
                           .id = "Permutation")

# Combine permutation datasets --------------------------------------------

krz_perm_cov_wild = bind_rows(
  ASHN = ashn_perm_cov_wild,
  MYV = myv_perm_cov_wild,
  SKR = skr_perm_cov_wild,
  GTS_GAR = gts_gar_perm_cov_wild,
  .id = "Population"
)


# Sequential Krzanowski permutations --------------------------------------

krz_null_wild = krz_perm_cov_wild %>%
  crossing(Axes_k = 1:max_axes) %>%
  mutate(Null_Krz = pmap_dbl(
    list(Cold, Warm, Axes_k),
    ~ KrzCor(..1, ..2, ret.dim = ..3))) %>%
  dplyr::select(Population, Permutation, Axes_k, Null_Krz)

krz_null_wild

# Krzanowski permutation test ---------------------------------------------

krz_seq_results_wild = krz_null_wild %>%
  left_join(krz_obs_wild, by = c("Population", "Axes_k")) %>%
  group_by(Population, Axes_k) %>%
  dplyr::summarise(Observed_Krz = first(Observed_Krz),
                   Null_Mean_Krz = mean(Null_Krz),
                   P_Divergence = (sum(Null_Krz <= Observed_Krz) + 1) /(n() + 1),
                   P_Divergence_up = (sum(Null_Krz >= Observed_Krz) + 1) /(n() + 1),
                   .groups = "drop") %>%
  mutate(PC1_Angle_Deg = if_else(
    Axes_k == 1,
    acos(sqrt(pmin(1, pmax(0, Observed_Krz)))) * 180 / pi,
    NA_real_))

krz_seq_results_wild

write_csv(krz_seq_results_wild,
          "Wild_Sequential_KrzCor_1to6.csv")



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

ashn_div_wild = cov_to_df(ashn_div_mat_wild) %>%
  dplyr::rename(ASHN = Cov_Diff)

myv_div_wild = cov_to_df(myv_div_mat_wild) %>%
  dplyr::rename(MYV = Cov_Diff)

skr_div_wild = cov_to_df(skr_div_mat_wild) %>%
  dplyr::rename(SKR = Cov_Diff)

gts_gar_div_wild = cov_to_df(gts_gar_div_mat_wild) %>%
  dplyr::rename(GTS_GAR = Cov_Diff)

# Combine covariance differences ------------------------------------------

div_df_wild = ashn_div_wild %>%
  left_join(myv_div_wild, by = "TraitPair") %>%
  left_join(skr_div_wild, by = "TraitPair") %>%
  left_join(gts_gar_div_wild, by = "TraitPair")

div_df_wild

# Kendall's concordance ---------------------------------------------------

kendall_matrix_wild = div_df_wild %>%
  column_to_rownames("TraitPair") %>%
  as.matrix()

set.seed(42)

# Directional parallelism

kendall_signed_wild = kendall.global(kendall_matrix_wild,
                                nperm = 999)

kendall_signed_post_wild = kendall.post(kendall_matrix_wild,
                                   mult = "BH",
                                   nperm = 999)

# Magnitude of divergence

kendall_magnitude_wild = kendall.global(abs(kendall_matrix_wild),
                                   nperm = 999)

# Spearman correlations

spearman_cor_wild = cor(kendall_matrix_wild,
                   method = "spearman")

kendall_signed_wild
kendall_signed_post_wild
kendall_magnitude_wild
spearman_cor_wild


# Directional consistency -------------------------------------------------

pop_cols = c("ASHN", "MYV", "SKR", "GTS_GAR")

div_summary_wild = div_df_wild %>%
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

div_summary_wild


# Permutation of covariance differences ------------------------------------

set.seed(1738)

n_perm = 10000

perm_div = function(x) {
  
  x %>%
    dplyr::mutate(across(all_of(pop_cols), ~ sample(.x))) %>%
    dplyr::mutate(Null_Mean = rowMeans(pick(all_of(pop_cols)))) %>%
    dplyr::select(TraitPair, Null_Mean)
  
}

div_null_wild = purrr::map_dfr(seq_len(n_perm),
                          ~ perm_div(div_df_wild),
                          .id = "Permutation")


# Test observed covariance divergence -------------------------------------

div_pvals_wild = div_null_wild %>%
  left_join(
    div_summary_wild %>%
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

results_table_wild = div_summary_wild %>%
  left_join(div_pvals_wild, by = "TraitPair") %>%
  dplyr::mutate(
    Z_score = (Mean_Div - Perm_Mean) / Perm_SD,
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(Same_Sign), desc(abs(Consistency_t)))

parallel_only_wild = results_table_wild %>%
  filter(Same_Sign == T)

parallel_sig_wild = results_table_wild %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

results_table_wild %>%
  filter(Same_Sign == T,
         P_FDR < 0.05)

write_csv(results_table_wild,
          "Wild_All_TraitPairs.csv")

write_csv(parallel_only_wild,
          "Wild_Strictly_Parallel_TraitPairs.csv")

write_csv(parallel_sig_wild,
          "Wild_Significant_Parallel_TraitPairs.csv")

##
# Remove ASHN -------------------------------------------------------------

div_no_ashn = div_df %>%
  dplyr::select(-ASHN)

k_mat_no_ashn = div_no_ashn %>%
  column_to_rownames("TraitPair") %>%
  as.matrix()

kendall_no_ashn_signed = kendall.global(k_mat_no_ashn,
                                        nperm = 999)

kendall_no_ashn_magnitude = kendall.global(abs(k_mat_no_ashn),
                                           nperm = 999)


# Trait enrichment --------------------------------------------------------

trait_hub_counts_wild = results_table_wild %>%
  filter(Same_Sign == T,
         P_raw < 0.05) %>%
  dplyr::select(TraitPair) %>%
  separate_longer_delim(TraitPair, delim = "__") %>%
  dplyr::rename(Trait = TraitPair) %>%
  dplyr::count(Trait, sort = T)

trait_hub_counts


ggplot(trait_hub_counts_wild,
       aes(x = reorder(Trait, n), y = n)) +
  geom_col() +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of consistent covariance shifts") 


# Significant directionally consistent trait pairs -------------------------

hits_wild = results_table_wild %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

total_hits_wild = nrow(hits_wild)

trait_cols_wild = Wild_df %>%
  dplyr::select(jaw_length:Opercular_Rotation)

n_traits_wild = length(trait_cols_wild)
trait_names_wild = colnames(trait_cols_wild)

n_possible_pairs_wild = choose(n_traits_wild, 2)

n_pairs_per_trait_wild = n_traits_wild - 1

# Hypergeometric enrichment of top trait -----------------------------------

top_hub_wild = trait_hub_counts_wild %>%
  slice_max(n, n = 1, with_ties = F)

top_hub_enrichment_wild = top_hub_wild %>%
  dplyr::mutate(
    Expected = total_hits_wild * (n_pairs_per_trait_wild / n_possible_pairs_wild),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_wild,
                   n = n_possible_pairs_wild - n_pairs_per_trait_wild,
                   k = total_hits_wild,
                   lower.tail = F))

top_hub_enrichment_wild

# Hypergeometric enrichment across all traits ------------------------------

n_trait_wilds = length(trait_names_wild)

n_possible_pairs_wild = choose(n_traits_wild, 2)

n_pairs_per_trait_wild = n_traits_wild - 1

trait_enrichment_wild = trait_hub_counts_wild %>%
  tidyr::complete(Trait = trait_names_wild,
                  fill = list(n = 0)) %>%
  dplyr::mutate(
    Expected = total_hits_wild * (n_pairs_per_trait_wild / n_possible_pairs_wild),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait_wild,
                   n = n_possible_pairs_wild - n_pairs_per_trait_wild,
                   k = total_hits_wild,
                   lower.tail = F),
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(n))

trait_enrichment_wild

write_csv(trait_enrichment_wild,
          "Wild_Trait_Enrichment.csv")

ggplot(trait_enrichment_wild,
       aes(x = reorder(Trait, n),
           y = n,
           fill = P_raw < 0.05)) +
  geom_col() +
  geom_hline(yintercept = unique(trait_enrichment_wild$Expected),
             linetype = "dashed",
             colour = "red") +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of parallel covariance shifts",
       fill = "Significant enrichment")

# Binomial test of directional parallelism ---------------------------------

n_pairs_wild = nrow(results_table_wild)

n_parallel_wild = results_table_wild %>%
  filter(Same_Sign == T) %>%
  nrow()

# Expected probability of directional parallelism
p_expected_wild = 2 * (0.5^4)

binom_parallel_wild = binom.test(n_parallel_wild,
                            n_pairs_wild,
                            p = p_expected_wild,
                            alternative = "greater")

binom_parallel_wild


parallel_summary_wild = tibble(
  Total_Pairs = n_pairs_wild,
  Observed_Parallel = n_parallel_wild,
  Expected_Parallel = n_pairs_wild * p_expected_wild,
  Observed_Proportion = n_parallel_wild / n_pairs_wild,
  Expected_Proportion = p_expected_wild,
  P_value = binom_parallel_wild$p.value)

parallel_summary



# Wild integration network ------------------------------------------------



wild_network_df = results_table_wild %>%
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



wild_trait_network = graph_from_data_frame(d = wild_network_df,
                                         directed = FALSE)

V(wild_trait_network)$Degree = degree(wild_trait_network)

set.seed(42)
#8896ab
# ggraph(wild_trait_network, layout = "fr") +
p = ggraph(wild_trait_network, layout = "fr")+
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

wild_trait_network = p+ geom_node_text(aes(label = name),
                                     repel = TRUE,
                                     size = 3.5, 
                                     nudge_x = p$data$x * .1, 
                                     nudge_y = p$data$y * .09)+
  theme(legend.position = 'none')

ggsave('wild_trait_integration_network.svg', 
       plot = wild_trait_network, 
       dpi = 'retina', 
       units = 'cm')


swild_network_stats = tibble(
  Trait = V(wild_trait_network)$name,
  Degree = degree(wild_trait_network),
  Betweenness = betweenness(wild_trait_network,
                            directed = FALSE),
  Strength = strength(wild_trait_network,
                      weights = abs(E(wild_trait_network)$Mean_Div))) %>%
  arrange(desc(Degree))
