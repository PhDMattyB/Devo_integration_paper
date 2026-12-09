
# Combine the 4 integration scripts into one plotting script --------------

library(patchwork)
setwd('~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/')

theme_set(theme_bw())


# Covariance difference matrices ------------------------------------------

F2_ashn_div_mat_tib = ashn_div_mat %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'ASHN')

F2_myv_div_mat_tib = myv_div_mat %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'MYV')

F2_skr_div_mat_tib = skr_div_mat %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'SKR')


F2_gtsgar_div_mat_tib = gts_gar_div_mat %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'GTS/GAR')

f2_div_mat = bind_rows(F2_ashn_div_mat_tib, 
                       F2_myv_div_mat_tib, 
                       F2_skr_div_mat_tib, 
                       F2_gtsgar_div_mat_tib)

f2_div_mat_long = f2_div_mat %>%
  dplyr::rename(Trait1 = Trait) %>%
  pivot_longer(cols = -c(Trait1, Population),
    names_to = "Trait2",
    values_to = "Covariance") %>%
  dplyr::mutate(Dataset = "F2") %>%
  dplyr::select(Trait1, Trait2, Population, Dataset, Covariance)


wild_ashn_div_mat_tib = ashn_div_mat_wild %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'ASHN')

wild_myv_div_mat_tib = myv_div_mat_wild %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'MYV')

wild_skr_div_mat_tib = skr_div_mat_wild %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'SKR')


wild_gtsgar_div_mat_tib = gts_gar_div_mat_wild%>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'GTS/GAR')

wild_div_mat = bind_rows(wild_ashn_div_mat_tib, 
                       wild_myv_div_mat_tib, 
                       wild_skr_div_mat_tib, 
                       wild_gtsgar_div_mat_tib)

wild_div_mat_long = wild_div_mat %>%
  dplyr::rename(Trait1 = Trait) %>%
  pivot_longer(cols = -c(Trait1, Population),
               names_to = "Trait2",
               values_to = "Covariance") %>%
  dplyr::mutate(Dataset = "Wild") %>%
  dplyr::select(Trait1, Trait2, Population, Dataset, Covariance)


TGP_ashn_div_mat_tib = ashn_div_mat_TGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'ASHN')

TGP_myv_div_mat_tib = myv_div_mat_TGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'MYV')

TGP_skr_div_mat_tib = skr_div_mat_TGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'SKR')


TGP_gtsgar_div_mat_tib = gts_gar_div_mat_TGP%>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'GTS/GAR')

TGP_div_mat = bind_rows(TGP_ashn_div_mat_tib, 
                         TGP_myv_div_mat_tib, 
                         TGP_skr_div_mat_tib, 
                         TGP_gtsgar_div_mat_tib)

TGP_div_mat_long = TGP_div_mat %>%
  dplyr::rename(Trait1 = Trait) %>%
  pivot_longer(cols = -c(Trait1, Population),
               names_to = "Trait2",
               values_to = "Covariance") %>%
  dplyr::mutate(Dataset = "TGP") %>%
  dplyr::select(Trait1, Trait2, Population, Dataset, Covariance)


WGP_ashn_div_mat_tib = ashn_div_mat_WGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'ASHN')

WGP_myv_div_mat_tib = myv_div_mat_WGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'MYV')

WGP_skr_div_mat_tib = skr_div_mat_WGP %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'SKR')


WGP_gtsgar_div_mat_tib = gts_gar_div_mat_WGP%>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  dplyr::rename(Trait = rowname) %>% 
  as_tibble() %>% 
  mutate(Population = 'GTS/GAR')

WGP_div_mat = bind_rows(WGP_ashn_div_mat_tib, 
                         WGP_myv_div_mat_tib, 
                         WGP_skr_div_mat_tib, 
                         WGP_gtsgar_div_mat_tib)

WGP_div_mat_long = WGP_div_mat %>%
  dplyr::rename(Trait1 = Trait) %>%
  pivot_longer(cols = -c(Trait1, Population),
               names_to = "Trait2",
               values_to = "Covariance") %>%
  dplyr::mutate(Dataset = "WGP") %>%
  dplyr::select(Trait1, Trait2, Population, Dataset, Covariance)


div_mat_combo = bind_rows(f2_div_mat_long, 
                          wild_div_mat_long, 
                          TGP_div_mat_long, 
                          WGP_div_mat_long)%>% 
  mutate(Dataset = factor(Dataset, 
                          levels = c('Wild', 
                                     'F2', 
                                     'TGP', 
                                     'WGP'))) %>% 
  mutate(Population = factor(Population, 
                          levels = c('ASHN', 
                                     'MYV', 
                                     'SKR', 
                                     'GTS/GAR')))



diff_cov_mat_plot = ggplot(div_mat_combo, 
       aes(Trait1, 
           Trait2, 
           fill = Covariance)) +
  geom_tile() +
  facet_grid(Population ~ Dataset) +
  scale_fill_gradient2(
    low = "#003049",
    mid = "white",
    high = "#780000",
    midpoint = 0) +
  coord_equal() +
  labs(x = NULL, 
       y = NULL, 
       fill = "Covariance")+
  theme(axis.text.x = element_text(angle = 90, 
                                   hjust = 1),
        panel.grid = element_blank(), 
        strip.background = element_rect(fill = 'white'), 
        strip.text = element_text(face = 'bold'), 
        axis.text = element_text(size = 6), 
        legend.position = 'none')

ggsave('Difference_Covariance_matrix_combo.tiff', 
       plot = diff_cov_mat_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 30, 
       height = 30)
# KRZ plots ---------------------------------------------------------------

krz_obs_wild = krz_obs_wild %>% 
  mutate(dataset = 'Wild')

krz_obs_F2 = krz_obs %>% 
  mutate(dataset = 'F2')

krz_obs_TGP = krz_obs_TGP %>% 
  mutate(dataset = 'TGP')

krz_obs_WGP = krz_obs_WGP %>% 
  mutate(dataset = 'WGP')

krz_data_combo = bind_rows(krz_obs_wild, 
                           krz_obs_F2, 
                           krz_obs_TGP, 
                           krz_obs_WGP) %>% 
  mutate(dataset = factor(dataset, 
                          levels = c('Wild', 
                                     'F2', 
                                     'TGP', 
                                     'WGP')))


krz_col_pal = c('#25a18e', 
                '#09bc8a', 
                '#00a5cf', 
                '#004e64')

krz_eigen_plot = ggplot(krz_data_combo, 
       aes(x = Axes_k,
           y = Observed_Krz,
           colour = Population)) +
  geom_point(size = 3) +
  geom_line() +
  scale_x_continuous(breaks = 1:max_axes) +
  scale_y_continuous(limits = c(0.0, 1.0))+
  scale_color_manual(values = krz_col_pal)+
  facet_wrap(~dataset)+
  labs(x = "Number of eigenvectors",
       y = "Krzanowski correlation") +
  theme(panel.grid = element_blank(), 
        strip.background = element_rect(fill = 'white'), 
        strip.text = element_text(size = 12, 
                                  face = 'bold'), 
        axis.title = element_text(size = 12), 
        axis.text = element_text(size = 10))

ggsave('Krz_corr_per_eigen_combo_plot.svg', 
       plot = krz_eigen_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 20, 
       height = 15)



# Trait counts ------------------------------------------------------------

trait_hub_counts_F2 = trait_hub_counts %>% 
  mutate(dataset = 'F2')

trait_hub_counts_wild = trait_hub_counts_wild %>% 
  mutate(dataset = 'Wild')

trait_hub_counts_TGP = trait_hub_counts_TGP %>% 
  mutate(dataset = 'TGP')

trait_hub_counts_WGP = trait_hub_counts_WGP %>% 
  mutate(dataset = 'WGP')

trait_hub_counts_combo = bind_rows(trait_hub_counts_wild, 
                                   trait_hub_counts_F2, 
                                   trait_hub_counts_TGP, 
                                   trait_hub_counts_WGP)%>% 
  mutate(dataset = factor(dataset, 
                          levels = c('Wild', 
                                     'F2', 
                                     'TGP', 
                                     'WGP')))

dataset_col_pal = c('#4e148c', 
                    '#613dc1', 
                    '#858ae3', 
                    '#97dffc')

trait_hub_count_plot = ggplot(trait_hub_counts_combo,
       aes(x = reorder(Trait, n), y = n)) +
  geom_col(aes(fill = dataset)) +
  coord_flip() +
  scale_fill_manual(values = dataset_col_pal)+
  facet_grid(~dataset)+
  labs(x = "Phenotypic trait",
       y = "Number of consistent covariance shifts") +
  theme(panel.grid.major = element_blank(), 
        strip.background = element_rect(fill = 'white'), 
        strip.text = element_text(size = 12, 
                                  face = 'bold'), 
        axis.title = element_text(size = 12), 
        axis.text = element_text(size = 10), 
        legend.position = 'none')

ggsave('trait_hub_count_combo_plot.tiff', 
       plot = trait_hub_count_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 25, 
       height = 15)


# Trait enrichment --------------------------------------------------------

trait_enrichment_F2 = trait_enrichment %>% 
  mutate(dataset = 'F2')

trait_enrichment_wild = trait_enrichment_wild %>% 
  mutate(dataset = 'Wild')

trait_enrichment_TGP = trait_enrichment_TGP %>% 
  mutate(dataset = 'TGP')

trait_enrichment_WGP = trait_enrichment_WGP %>% 
  mutate(dataset = 'WGP')

trait_enrichment_combo = bind_rows(trait_enrichment_wild, 
                                   trait_enrichment_F2, 
                                   trait_enrichment_TGP, 
                                   trait_enrichment_WGP)%>% 
  mutate(dataset = factor(dataset, 
                          levels = c('Wild', 
                                     'F2', 
                                     'TGP', 
                                     'WGP')))

enrich_sig_pal = c('#979dac', 
                   '#d81159')

trait_enrich_combo_plot = ggplot(trait_enrichment_combo,
       aes(x = reorder(Trait, n),
           y = n,
           fill = P_FDR < 0.05)) +
  geom_col() +
  geom_hline(yintercept = unique(trait_enrichment$Expected),
             linetype = "dashed",
             colour = "black") +
  coord_flip() +
  scale_fill_manual(values = enrich_sig_pal)+
  facet_grid(~dataset)+
  labs(x = "Phenotypic trait",
       y = "Number of parallel covariance shifts",
       fill = "Significant enrichment")+
  theme(panel.grid.major = element_blank(), 
        strip.background = element_rect(fill = 'white'), 
        strip.text = element_text(size = 12, 
                                  face = 'bold'), 
        axis.title = element_text(size = 12), 
        axis.text = element_text(size = 10), 
        legend.position = 'none')

ggsave('trait_enrichment_combo_plot.svg', 
       plot = trait_enrich_combo_plot, 
       dpi = 'retina', 
       units = 'cm', 
       width = 25, 
       height = 15)



# Trait enrichment - covariance differences -------------------------------

F2_sig_traits = trait_hub_counts_F2 %>% 
  pull(Trait)

wild_sig_traits = trait_hub_counts_wild %>% 
  pull(Trait)

TGP_sig_traits = trait_hub_counts_TGP  %>% 
  pull(Trait)

WGP_sig_traits = trait_hub_counts_WGP  %>% 
  pull(Trait)

F2_trait_order = unique(F2_sig_traits)

F2_sig_trait_diff_cov = div_mat_combo %>% 
  filter(Dataset == 'F2') %>% 
  # dplyr::rename(Trait = Trait1) %>%
  filter(Trait1 %in% c(F2_sig_traits)) %>% 
  filter(Trait2 %in% c(F2_sig_traits))%>% 
  dplyr::mutate(
  Trait1 = factor(Trait1, levels = F2_trait_order),
  Trait2 = factor(Trait2, levels = F2_trait_order)) %>%
  filter(as.numeric(Trait1) >= as.numeric(Trait2)) %>% 
  mutate(Population = factor(Population, 
                             levels = c('ASHN', 
                                        'MYV', 
                                        'SKR', 
                                        'GTS/GAR'))) 

Wild_sig_trait_diff_cov = div_mat_combo %>% 
  filter(Dataset == 'Wild') %>% 
  # dplyr::rename(Trait = Trait1) %>%
  filter(Trait1 %in% c(wild_sig_traits)) %>% 
  filter(Trait2 %in% c(wild_sig_traits))%>% 
  dplyr::mutate(
    Trait1 = factor(Trait1, levels = wild_sig_traits),
    Trait2 = factor(Trait2, levels = wild_sig_traits)) %>%
  filter(as.numeric(Trait1) >= as.numeric(Trait2)) %>% 
mutate(Population = factor(Population, 
                           levels = c('ASHN', 
                                      'MYV', 
                                      'SKR', 
                                      'GTS/GAR'))) 


TGP_sig_trait_diff_cov = div_mat_combo %>% 
  filter(Dataset == 'TGP') %>% 
  # dplyr::rename(Trait = Trait1) %>%
  filter(Trait1 %in% c(TGP_sig_traits)) %>% 
  filter(Trait2 %in% c(TGP_sig_traits))%>% 
  dplyr::mutate(
    Trait1 = factor(Trait1, levels = TGP_sig_traits),
    Trait2 = factor(Trait2, levels = TGP_sig_traits)) %>%
  filter(as.numeric(Trait1) >= as.numeric(Trait2)) %>% 
  mutate(Population = factor(Population, 
                           levels = c('ASHN', 
                                      'MYV', 
                                      'SKR', 
                                      'GTS/GAR'))) 
WGP_sig_trait_diff_cov = div_mat_combo %>% 
  filter(Dataset == 'WGP') %>% 
  # dplyr::rename(Trait = Trait1) %>%
  filter(Trait1 %in% c(WGP_sig_traits)) %>% 
  filter(Trait2 %in% c(WGP_sig_traits))%>% 
  dplyr::mutate(
    Trait1 = factor(Trait1, levels = WGP_sig_traits),
    Trait2 = factor(Trait2, levels = WGP_sig_traits)) %>%
  filter(as.numeric(Trait1) >= as.numeric(Trait2)) %>% 
  mutate(Population = factor(Population, 
                             levels = c('ASHN', 
                                        'MYV', 
                                        'SKR', 
                                        'GTS/GAR'))) 



F2_sig_trait_cov_diff_plot = ggplot(F2_sig_trait_diff_cov, 
       aes(x = Trait2, 
           y = Trait1, 
           fill = Covariance))+
  geom_tile(colour = "black", 
            linewidth = 0.5) +
  facet_wrap(~Population, nrow = 2) +
  scale_fill_gradient2(
    low = "#0f4c5c",
    mid = "white",
    high = "#9a031e",
    midpoint = 0,
    limits = c(-1.05, 1.05))+
  coord_equal() +
  labs(x = NULL,
       y = NULL,
       fill = expression(Delta~'Covariance'), 
       title = 'B) F2')+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold"), 
        strip.background = element_rect(fill = 'white'), 
        strip.text.x = element_text(face = 'bold', 
                                    size = 14),
        plot.title = element_text(size = 16, 
                                  face = 'bold'),
        legend.position = 'none')


Wild_sig_trait_cov_diff_plot = ggplot(Wild_sig_trait_diff_cov, 
       aes(x = Trait2, 
           y = Trait1, 
           fill = Covariance))+
  geom_tile(colour = "black", 
            linewidth = 0.5) +
  facet_wrap(~Population, nrow = 2) +
  scale_fill_gradient2(
    low = "#0f4c5c",
    mid = "white",
    high = "#9a031e",
    midpoint = 0,
    limits = c(-1.05, 1.05))+
  coord_equal() +
  labs(x = NULL,
       y = NULL,
       fill = expression(Delta~'Covariance'), 
       title = 'A) Wild')+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold"), 
        strip.background = element_rect(fill = 'white'), 
        strip.text.x = element_text(face = 'bold', 
                                    size = 14),
        plot.title = element_text(size = 16, 
                                  face = 'bold'),
        legend.position = 'none')


TGP_sig_trait_cov_diff_plot = ggplot(TGP_sig_trait_diff_cov, 
       aes(x = Trait2, 
           y = Trait1, 
           fill = Covariance))+
  geom_tile(colour = "black", 
            linewidth = 0.5) +
  facet_wrap(~Population, nrow = 2) +
  scale_fill_gradient2(
    low = "#0f4c5c",
    mid = "white",
    high = "#9a031e",
    midpoint = 0,
    limits = c(-1.05, 1.05))+
  coord_equal() +
  labs(x = NULL,
       y = NULL,
       fill = expression(Delta~'Covariance'), 
       title = 'C) TGP')+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold"), 
        strip.background = element_rect(fill = 'white'), 
        strip.text.x = element_text(face = 'bold', 
                                    size = 14),
        plot.title = element_text(size = 16, 
                                  face = 'bold'),
        legend.position = 'none')



WGP_sig_trait_cov_diff_plot = ggplot(WGP_sig_trait_diff_cov, 
       aes(x = Trait2, 
           y = Trait1, 
           fill = Covariance))+
  geom_tile(colour = "black", 
            linewidth = 0.5) +
  facet_wrap(~Population, nrow = 2) +
  scale_fill_gradient2(
    low = "#0f4c5c",
    mid = "white",
    high = "#9a031e",
    midpoint = 0,
    limits = c(-1.05, 1.05))+
  coord_equal() +
  labs(x = NULL,
       y = NULL,
       fill = expression(Delta~'Covariance'), 
       title = 'D) WGP')+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold"), 
        strip.background = element_rect(fill = 'white'), 
        strip.text.x = element_text(face = 'bold', 
                                    size = 14),
        plot.title = element_text(size = 16, 
                                  face = 'bold'),
        legend.position = 'none')


sig_trait_plots = (Wild_si_trait_cov_diff_plot+F2_sig_trait_cov_diff_plot)/(TGP_sig_trait_cov_diff_plot+WGP_sig_trait_cov_diff_plot)


ggsave('Sig_Trait_enrichment_covariance_differences.svg', 
       plot = sig_trait_plots, 
       dpi = 'retina', 
       units = 'cm', 
       width = 45, 
       height = 40)
s
