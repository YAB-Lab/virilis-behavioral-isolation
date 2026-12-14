## libraries ####

library(conflicted)
#for stats tests
library(multcomp)
library(DHARMa)
library(car)
library(rstatix)
library(cld)

#for graphs and data processing
library(tidyverse)
library(ggdark)
library(ggplot2)

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
as.factor <- base::as.factor

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/tarsal_amputation"

## function to format p values
format_pvals <- function(p, digits = 2, dec_digits = 3, sci_cutoff = 0.001) {
  # significance codes
  sig <- case_when(
    is.na(p)  ~ NA_character_,
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
  
  # p-values in x10^ notation 
  sci <- gsub("e\\+?(-?)0*([0-9]+)", " x 10^\\1\\2", sprintf(paste0("%.", digits, "e"), p))
  dec <- sprintf(paste0("%.", dec_digits, "f"), p)
  
  formatted_p <- case_when(
    is.na(p)       ~ NA_character_,
    p < sci_cutoff ~ sci,
    TRUE           ~ dec
  )
  
  # combine
  out <- data.frame(p.value = formatted_p, sig = sig)
  return(out)
}

### set working directory####
setwd(wd)

### read in data #####
tarsi_data <- read.csv("./tarsi_removal_data.csv") %>%
  mutate(replicate = as.character(replicate)) %>%
  # code mating status as a binary in order to use binomial
  mutate(mated = case_when(
    mate == "Y" ~ 1,
    mate == "N" ~ 0))


## summarising the data ####

## calculate count and proportions for mating 
tallies <- tarsi_data %>%
  mutate(mated = as.factor(mate),
         male = as.factor(male),
         female = as.factor(female),
         tarsi = as.factor(tarsi)) %>%
  count(mate, male, female, tarsi, replicate, .drop = TRUE) %>%
  pivot_wider(names_from = mate, values_from = n) %>%
  replace_na(list(N = 0)) %>%
  mutate(percent_mated = (Y/(Y+N)*100)) %>%
  mutate(mating = paste0(female, " x ", male)) %>%
  mutate(mating = fct_relevel(mating, "vir x vir", "nov x vir")) %>%
  mutate(tarsi = fct_relevel(tarsi, "intact", "removed", "first segment"))

tallies_sum <- tallies %>%
  group_by(male, female, tarsi) %>%
  summarise(mean = mean(percent_mated), sd = sd(percent_mated), n = n(), se = sd/sqrt(n))


## statistical analysis ####

#glm
glm <- glm(mated ~ female + tarsi + female*tarsi, data = tarsi_data, family = binomial,
           contrasts = list(tarsi = "contr.sum", female = "contr.sum"))
summary(glm)
anova_mated <- car::Anova(glm, type = "III")

## save glm stats
anova_mated %>%
  broom::tidy() %>%
mutate(
  across(c(statistic), ~ round(.x, 3)),
  format_pvals(p.value, digits = 2)
) %>%
  write_csv(., file = paste0(stat_path, "tarsal_amputation_glm.csv"))

## tried glmer with replicate as random factor, results in singular fit :(
## glmm<-glmer(mated ~ female+ tarsi+ female*tarsi + (1|replicate), data = data, family = binomial)


### binomial glm model assumption testing with DHARMa ####
simResid <- simulateResiduals(glm)
plot(simResid, quantreg = TRUE)

testResiduals(simResid, plot = TRUE)

testZeroInflation(simResid)

## fishers exact test for posthoc  
## because 0 variance in intact male x vir female

## create dataframe for fisher posthoc test
data_posthoc <- tallies %>%
  select(-male) %>%
  group_by(female, tarsi) %>%
  summarise(No = sum(N), Yes = sum(Y)) %>%
  ungroup() %>%
  pivot_longer(cols = c(No, Yes), names_to = "mated", values_to = "number") %>%
  mutate(group = paste0(female, "_", tarsi)) %>%
  select(-c(female, tarsi)) %>%
  pivot_wider(values_from = number, names_from = group) %>%
  column_to_rownames(var = "mated") %>%
  as.matrix()

order <- c("nov_intact", "vir_intact", "nov_removed", "vir_removed", "nov_first segment", "vir_first segment")
fisher_results <- pairwise_fisher_test(data_posthoc, p.adjust.method = "BH") %>%
  select(group1, group2, p.adj)

fisher_results_detailed <- pairwise_fisher_test(data_posthoc, p.adjust.method = "BH", detailed = TRUE)

fisher_results_detailed %>%
  select(-c(p, method, alternative, p.adj.signif)) %>%
  mutate(
    across(c(estimate), ~ round(.x, 3)),
    across(c(conf.low, conf.high), ~ round(.x, 2)),
    format_pvals(p.adj, digits = 2)
  ) %>%
  write_csv(.,
            file = paste0(stat_path, "tarsal_amputation_posthoc.csv"))

## creating dataframe formatted for making compact letter display
full_p_df <- expand.grid(group1 = colnames(data_posthoc), group2 = colnames(data_posthoc)) %>%
  left_join(fisher_results, by = c("group1", "group2")) %>%
  rename("temp" = p.adj) %>%
  left_join(fisher_results, by = c("group1" = "group2", "group2" = "group1")) %>%
  mutate(p.adj = case_when(
    group1 == group2 ~ 1,
    is.na(p.adj) ~ temp,
    TRUE ~ p.adj
  )) %>%
  select(-temp) %>%
  mutate(group1 = fct_relevel(group1, order),
         group2 = fct_relevel(group2, order)) %>%
  arrange(group1, group2)

## create compact letter display
fisher_sig <- make_cld(full_p_df, alpha = 0.05, gr1_col = "group1", gr2_col = "group2", p_val_col = "p.adj") %>%
  separate_wider_delim(data = ., cols = group, delim = "_", names = c("female", "tarsi")) %>%
  select(-spaced_cld) %>%
  rename("fisher_letter" = cld)

## create dataframe for plotting with posthoc
tarsi_data_plot <- fisher_sig %>%
  full_join(tallies_sum, by = c("female", "tarsi")) %>%
  mutate(tarsi = fct_relevel(tarsi, "intact", "removed", "first segment"))

##tarsi levels
tlevel <- c("intact", "removed", "first segment")


## text for sample sizes (not used)
sample_size_tarsal <- paste0(str_wrap("n = 20 pairs x 6 replicates", width = 15),
                         "\n\n",
                         str_wrap("Each point is a replicate of 20 mating pairs", width = 15))


tarsal_removal_light <-
  tarsi_data_plot %>%
  ggplot(aes(x = tarsi, y = mean, group = female)) +
  geom_col(aes(fill = female), position = "dodge2") +
  scale_fill_manual(values = c("vir" = "#082b8b", "nov" = "darkgoldenrod2"),
                    labels = c("vir" = "D. vir", "nov" = "D. nov") ) +
  geom_errorbar(aes(ymin = mean-se, ymax = mean+se), width = 0.2, linewidth = 0.8,
                position = position_dodge(width = 0.9), colour = "black") +
  geom_text(aes(label = fisher_letter, y = 110, group = female), size = 4, position = position_dodge(width = 0.9), colour = "black") +
  geom_point(data = tallies, aes(x = tarsi, y = percent_mated, colour = female), alpha = 0.8, size = 3, position = position_jitterdodge(jitter.width = 0.5, dodge.width = 0.9, seed = 25), show.legend = FALSE, shape=21, fill="grey5") +
  scale_colour_manual(values = c("grey95", "grey95")) +
  xlab("male foreleg tarsal segments") +
  scale_x_discrete(labels = c("all intact", "all removed", "2-5 removed")) +
  ylab("% mated") +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, by = 20)) +
  theme_bw() +
  #labs(tag = sample_size_tarsal) +
  theme(axis.title = element_text(size = 12),
        axis.text = element_text(size = 11),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 12),
        legend.position = c(1.16, 0.75),
        axis.text.x = element_text(size = 11),
        axis.title.x = element_text(vjust = -2),
        plot.margin = margin(t = 8, b = 20, r = 90, l = 5.5, unit = "pt"),
        #plot.tag.position = c(1.04, .38),
        #plot.tag = element_text(hjust = 0, face = "bold", size = 10),
        )


ggsave("tarsal_removal_light.pdf", tarsal_removal_light,
       path = graph_path,
       units = "in", width = 4.8, height = 4.5)




