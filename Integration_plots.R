
# Combine the 4 integration scripts into one plotting script --------------

library(patchwork)
setwd('~/Parsons_Postdoc/Stickleback_Morphometric_data/Updated Landmarks/')

theme_set(theme_bw())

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
