library(tidyverse)
library(paran)
library(vegan)
library(evolqg)

setwd("~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/")
# Load data ---------------------------------------------------------------



F2_df = read_csv("F2_Original_univariate_traits_FIXED_11.02.2026.csv") %>% 
  mutate(dataset = 'F2')

F2_trait_cols = F2_df %>%
  dplyr::select(jaw_length:caudal2_15_17) %>%
  colnames()

# Standardise phenotypic traits -------------------------------------------

F2_df = F2_df %>%
  mutate(across(all_of(F2_trait_cols), ~ as.numeric(scale(.x))))

# Population information --------------------------------------------------

pop_info = tibble(Lake_morph = c("ASHNC", "ASHNW",
                 "MYVC", "MYVW",
                 "SKRC", "SKRW",
                 "CSWYC", "GTSW"),
  pop_pair = rep(c("ASHN", "MYV", "SKR", "GTS_GAR"), each = 2),
  ecotype = rep(c("Ambient", "Geothermal"), 4))

F2_df = F2_df %>%
  left_join(pop_info, by = "Lake_morph")


# Population datasets -----------------------------------------------------

ashnc = F2_df %>%
  filter(Lake_morph == "ASHNC") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

ashnw = F2_df %>%
  filter(Lake_morph == "ASHNW") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

myvc = F2_df %>%
  filter(Lake_morph == "MYVC") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

myvw = F2_df %>%
  filter(Lake_morph == "MYVW") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

skrc = F2_df %>%
  filter(Lake_morph == "SKRC") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

skrw = F2_df %>%
  filter(Lake_morph == "SKRW") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

cswyc = F2_df %>%
  filter(Lake_morph == "CSWYC") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()

gtsw = F2_df %>%
  filter(Lake_morph == "GTSW") %>%
  dplyr::select(all_of(F2_trait_cols)) %>%
  drop_na()



# PCA ---------------------------------------------------------------------

ashnc_pca = prcomp(ashnc, center = T, scale. = T)
ashnw_pca = prcomp(ashnw, center = T, scale. = T)

myvc_pca = prcomp(myvc, center = T, scale. = T)
myvw_pca = prcomp(myvw, center = T, scale. = T)

skrc_pca = prcomp(skrc, center = T, scale. = T)
skrw_pca = prcomp(skrw, center = T, scale. = T)

cswyc_pca = prcomp(cswyc, center = T, scale. = T)
gtsw_pca = prcomp(gtsw, center = T, scale. = T)


# Horn's parallel analysis ------------------------------------------------

set.seed(1738)

horn_test = function(x) {
  
  paran(as.matrix(x),
        iterations = 1000,
        quietly = T,
        graph = F)
  
}

ashnc_horn = horn_test(ashnc)
ashnw_horn = horn_test(ashnw)

myvc_horn = horn_test(myvc)
myvw_horn = horn_test(myvw)

skrc_horn = horn_test(skrc)
skrw_horn = horn_test(skrw)

cswyc_horn = horn_test(cswyc)
gtsw_horn = horn_test(gtsw)


# Compile PCA results -----------------------------------------------------

pca_summary = function(pca, horn, traits) {
  
  var_exp = pca$sdev^2 / sum(pca$sdev^2)
  
  tibble(
    N_Fish = nrow(traits),
    Retained_PCs = horn$Retained,
    Pct_Var_Retained = sum(var_exp[seq_len(horn$Retained)]) * 100
  )
  
}

pca_axes_summary = bind_rows(
  ASHNC = pca_summary(ashnc_pca, ashnc_horn, ashnc),
  ASHNW = pca_summary(ashnw_pca, ashnw_horn, ashnw),
  MYVC = pca_summary(myvc_pca, myvc_horn, myvc),
  MYVW = pca_summary(myvw_pca, myvw_horn, myvw),
  SKRC = pca_summary(skrc_pca, skrc_horn, skrc),
  SKRW = pca_summary(skrw_pca, skrw_horn, skrw),
  CSWYC = pca_summary(cswyc_pca, cswyc_horn, cswyc),
  GTSW = pca_summary(gtsw_pca, gtsw_horn, gtsw),
  .id = "Lake_morph"
) %>%
  left_join(pop_info, by = "Lake_morph")

pca_axes_summary

write_csv(pca_axes_summary, 
'F2_PCA_Axes_Summary.csv')



# Covariance matrices -----------------------------------------------------

ashnc_cov_mat = cov(ashnc)
ashnw_cov_mat = cov(ashnw)

myvc_cov_mat = cov(myvc)
myvw_cov_mat = cov(myvw)

skrc_cov_mat = cov(skrc)
skrw_cov_mat = cov(skrw)

cswyc_cov_mat = cov(cswyc)
gtsw_cov_mat = cov(gtsw)

# Differences in covariance matrices --------------------------------------

ashn_div_mat = ashnw_cov_mat - ashnc_cov_mat

myv_div_mat = myvw_cov_mat - myvc_cov_mat

skr_div_mat = skrw_cov_mat - skrc_cov_mat

gts_gar_div_mat = gtsw_cov_mat - cswyc_cov_mat



# Observed Krzanowski correlations ----------------------------------------

max_axes = 6

ashn_krz = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(ashnc_cov_mat,
                                          ashnw_cov_mat,
                                          ret.dim = .x)))

myv_krz = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(myvc_cov_mat,
                                          myvw_cov_mat,
                                          ret.dim = .x)))

skr_krz = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(skrc_cov_mat,
                                          skrw_cov_mat,
                                          ret.dim = .x)))

gts_gar_krz = tibble(
  Axes_k = 1:max_axes,
  Observed_Krz = map_dbl(Axes_k, ~ KrzCor(cswyc_cov_mat,
                                          gtsw_cov_mat,
                                          ret.dim = .x)))


krz_obs = bind_rows(
  ASHN = ashn_krz,
  MYV = myv_krz,
  SKR = skr_krz,
  GTS_GAR = gts_gar_krz,
  .id = "Population")

krz_obs


ggplot(krz_obs, 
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

ashn_perm_cov = map_dfr(seq_len(n_perm),
                        ~ perm_cov(ashnc, ashnw),
                        .id = "Permutation")

myv_perm_cov = map_dfr(seq_len(n_perm),
                       ~ perm_cov(myvc, myvw),
                       .id = "Permutation")

skr_perm_cov = map_dfr(seq_len(n_perm),
                       ~ perm_cov(skrc, skrw),
                       .id = "Permutation")

gts_gar_perm_cov = map_dfr(seq_len(n_perm),
                           ~ perm_cov(cswyc, gtsw),
                           .id = "Permutation")

# Combine permutation datasets --------------------------------------------

krz_perm_cov = bind_rows(
  ASHN = ashn_perm_cov,
  MYV = myv_perm_cov,
  SKR = skr_perm_cov,
  GTS_GAR = gts_gar_perm_cov,
  .id = "Population"
)


# Sequential Krzanowski permutations --------------------------------------

krz_null = krz_perm_cov %>%
  crossing(Axes_k = 1:max_axes) %>%
  mutate(Null_Krz = pmap_dbl(
    list(Cold, Warm, Axes_k),
    ~ KrzCor(..1, ..2, ret.dim = ..3))) %>%
  dplyr::select(Population, Permutation, Axes_k, Null_Krz)

krz_null

# Krzanowski permutation test ---------------------------------------------

krz_seq_results = krz_null %>%
  left_join(krz_obs, by = c("Population", "Axes_k")) %>%
  group_by(Population, Axes_k) %>%
  dplyr::summarise(Observed_Krz = first(Observed_Krz),
    Null_Mean_Krz = mean(Null_Krz),
    P_Divergence = (sum(Null_Krz <= Observed_Krz) + 1) /(n() + 1),
    .groups = "drop") %>%
  mutate(PC1_Angle_Deg = if_else(
      Axes_k == 1,
      acos(sqrt(pmin(1, pmax(0, Observed_Krz)))) * 180 / pi,
      NA_real_))

krz_seq_results

write_csv(krz_seq_results,
          "F2_Sequential_KrzCor_1to6.csv")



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

ashn_div = cov_to_df(ashn_div_mat) %>%
  dplyr::rename(ASHN = Cov_Diff)

myv_div = cov_to_df(myv_div_mat) %>%
  dplyr::rename(MYV = Cov_Diff)

skr_div = cov_to_df(skr_div_mat) %>%
  dplyr::rename(SKR = Cov_Diff)

gts_gar_div = cov_to_df(gts_gar_div_mat) %>%
  dplyr::rename(GTS_GAR = Cov_Diff)

# Combine covariance differences ------------------------------------------

div_df = ashn_div %>%
  left_join(myv_div, by = "TraitPair") %>%
  left_join(skr_div, by = "TraitPair") %>%
  left_join(gts_gar_div, by = "TraitPair")

div_df

# Kendall's concordance ---------------------------------------------------

kendall_matrix = div_df %>%
  column_to_rownames("TraitPair") %>%
  as.matrix()

set.seed(42)

# Directional parallelism

kendall_signed = kendall.global(kendall_matrix,
                                nperm = 999)

kendall_signed_post = kendall.post(kendall_matrix,
                                   mult = "BH",
                                   nperm = 999)

# Magnitude of divergence

kendall_magnitude = kendall.global(abs(kendall_matrix),
                                   nperm = 999)

# Spearman correlations

spearman_cor = cor(kendall_matrix,
                   method = "spearman")

kendall_signed
kendall_signed_post
kendall_magnitude
spearman_cor


# Directional consistency -------------------------------------------------

pop_cols = c("ASHN", "MYV", "SKR", "GTS_GAR")

div_summary = div_df %>%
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

div_summary


# Permutation of covariance differences ------------------------------------

set.seed(42)

n_perm = 10000

perm_div = function(x) {
  
  x %>%
    dplyr::mutate(across(all_of(pop_cols), ~ sample(.x))) %>%
    dplyr::mutate(Null_Mean = rowMeans(pick(all_of(pop_cols)))) %>%
    dplyr::select(TraitPair, Null_Mean)
  
}

div_null = purrr::map_dfr(seq_len(n_perm),
                   ~ perm_div(div_df),
                   .id = "Permutation")


# Test observed covariance divergence -------------------------------------

div_pvals = div_null %>%
  left_join(
    div_summary %>%
      dplyr::select(TraitPair, Mean_Div),
    by = "TraitPair"
  ) %>%
  group_by(TraitPair) %>%
  dplyr::summarise(
    Null_Mean = mean(Null_Mean),
    Null_SD = sd(Null_Mean),
    P_raw = (sum(abs(Null_Mean) >= abs(Mean_Div)) + 1) /
      (n() + 1),
    .groups = "drop"
  )

div_pvals = div_null %>%
  left_join(
    div_summary %>%
      dplyr::select(TraitPair, Mean_Div),
    by = "TraitPair"
  ) %>%
  group_by(TraitPair) %>%
  dplyr::summarise(
    Perm_Mean = mean(Null_Mean),
    Perm_SD = sd(Null_Mean),
    P_raw = (sum(abs(Null_Mean) >= abs(Mean_Div)) + 1) /
      (n() + 1),
    .groups = "drop")

# Compile results ---------------------------------------------------------

results_table = div_summary %>%
  left_join(div_pvals, by = "TraitPair") %>%
  dplyr::mutate(
    Z_score = (Mean_Div - Perm_Mean) / Perm_SD,
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(Same_Sign), desc(abs(Consistency_t)))

parallel_only = results_table %>%
  filter(Same_Sign == T)

parallel_sig = results_table %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

write_csv(results_table,
          "F2_All_TraitPairs.csv")

write_csv(parallel_only,
          "F2_Strictly_Parallel_TraitPairs.csv")

write_csv(parallel_sig,
          "F2_Significant_Parallel_TraitPairs.csv")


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

trait_hub_counts = results_table %>%
  filter(Same_Sign == T,
         P_raw < 0.05) %>%
  dplyr::select(TraitPair) %>%
  separate_longer_delim(TraitPair, delim = "__") %>%
  dplyr::rename(Trait = TraitPair) %>%
  dplyr::count(Trait, sort = T)

trait_hub_counts


ggplot(trait_hub_counts,
       aes(x = reorder(Trait, n), y = n)) +
  geom_col() +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of consistent covariance shifts") 


# Significant directionally consistent trait pairs -------------------------

hits = results_table %>%
  filter(Same_Sign == T,
         P_raw < 0.05)

total_hits = nrow(hits)

trait_cols = F2_df %>%
  dplyr::select(jaw_length:caudal2_15_17)

n_traits = length(trait_cols)
trait_names = colnames(trait_cols)

n_possible_pairs = choose(n_traits, 2)

n_pairs_per_trait = n_traits - 1

# Hypergeometric enrichment of top trait -----------------------------------

top_hub = trait_hub_counts %>%
  slice_max(n, n = 1, with_ties = F)

top_hub_enrichment = top_hub %>%
  dplyr::mutate(
    Expected = total_hits * (n_pairs_per_trait / n_possible_pairs),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait,
                   n = n_possible_pairs - n_pairs_per_trait,
                   k = total_hits,
                   lower.tail = F))

top_hub_enrichment

# Hypergeometric enrichment across all traits ------------------------------

n_traits = length(trait_names)

n_possible_pairs = choose(n_traits, 2)

n_pairs_per_trait = n_traits - 1

trait_enrichment = trait_hub_counts %>%
  tidyr::complete(Trait = trait_names,
                  fill = list(n = 0)) %>%
  dplyr::mutate(
    Expected = total_hits * (n_pairs_per_trait / n_possible_pairs),
    Fold_Enrichment = n / Expected,
    P_raw = phyper(n - 1,
                   m = n_pairs_per_trait,
                   n = n_possible_pairs - n_pairs_per_trait,
                   k = total_hits,
                   lower.tail = F),
    P_FDR = p.adjust(P_raw, method = "BH")
  ) %>%
  arrange(desc(n))

trait_enrichment

write_csv(trait_enrichment,
          "F2_Trait_Enrichment.csv")

ggplot(trait_enrichment,
       aes(x = reorder(Trait, n),
           y = n,
           fill = P_FDR < 0.05)) +
  geom_col() +
  geom_hline(yintercept = unique(trait_enrichment$Expected),
             linetype = "dashed",
             colour = "red") +
  coord_flip() +
  labs(x = "Phenotypic trait",
       y = "Number of parallel covariance shifts",
       fill = "Significant enrichment")

# Binomial test of directional parallelism ---------------------------------

n_pairs = nrow(results_table)

n_parallel = results_table %>%
  filter(Same_Sign == T) %>%
  nrow()

# Expected probability of directional parallelism
p_expected = 2 * (0.5^4)

binom_parallel = binom.test(n_parallel,
                            n_pairs,
                            p = p_expected,
                            alternative = "greater")

binom_parallel


parallel_summary = tibble(
  Total_Pairs = n_pairs,
  Observed_Parallel = n_parallel,
  Expected_Parallel = n_pairs * p_expected,
  Observed_Proportion = n_parallel / n_pairs,
  Expected_Proportion = p_expected,
  P_value = binom_parallel$p.value)

parallel_summary

