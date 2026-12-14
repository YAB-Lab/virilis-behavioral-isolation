## libraries ####

library(conflicted)
#for stats tests
library(lme4)
library(emmeans)
library(multcomp)
library(DHARMa)
library(car)
library(rstatix)

#for graphs and data processing
library(tidyverse)
library(ggplot2)

select<- dplyr::select
filter<- dplyr::filter
rename<-dplyr::rename
as.factor<-base::as.factor

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/perfuming_Z9T"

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
### perfuming read in data #####
data_phero <- read.csv('./Z9Tricosene_matingtrials.csv') %>%
  mutate(male = case_when(
    male == "V" ~ "vir",
    male == "N" ~ "nov"
  )) %>%
  mutate(mate = case_when(
    mate == "N" ~ "no",
    mate == "Y" ~ "yes"
  )) %>%
  mutate(mated = case_when(
    mate == "yes" ~1,
    mate == "no" ~0)) %>%
  mutate(replicate = as.factor(replicate))

#tallies etc
tallies_phero<- data_phero %>% 
  mutate(mate = as.factor(mate),
         male = as.factor(male),
         female = as.factor(female)) %>%
  count(mate, male, female, replicate, .drop = FALSE) 

tallies_phero2<- tallies_phero %>%
  pivot_wider(names_from = mate, values_from = n) %>%
  mutate(mated_prop = (yes/(yes+no)*100))


### perfuming stats ####
#code mated status as a binary 
data_phero_stats<- data_phero %>%
  mutate(mated = case_when(
    mate == "yes" ~1,
    mate == "no" ~0)) %>%
  mutate(replicate = as.factor(replicate))

# glm and glmm

glmm <- glmer(mated ~ male+female+ male*female + (1|replicate), data = data_phero_stats,
                       family = binomial, contrasts = list(male = "contr.sum", female = "contr.sum"))

summary(glmm)
anova_mated <- car::Anova(glmm, type = "III")


## save glm stats
anova_mated %>%
  broom::tidy() %>%
  mutate(
    across(c(statistic), ~ round(.x, 3)),
    format_pvals(p.value, digits = 2)
  ) %>%
  write_csv(., file = paste0(stat_path, "Z9T_perfuming_glm.csv"))


emm <- emmeans(glmm, ~male*female)
emm_pairs <- pairs(emm, adjust = "tukey") %>% as.data.frame()

sig <- cld(emm, level = 0.05, Letters = letters, adjust = "tukey")

emm_pairs %>%
  mutate(
    across(c(estimate, SE, z.ratio), ~ round(.x, 3)),
    format_pvals(p.value, digits = 2)
  ) %>%
  write_csv(.,
            file = paste0(stat_path, "Z9T_perfuming_posthoc.csv"))


## model assumption testing with DHARMa
simResid <- simulateResiduals(glmm)
plot(simResid, quantreg = TRUE)

testResiduals(simResid, plot = TRUE)

testZeroInflation(simResid)

# adding compact letter display to data
tallies_phero3 <- tallies_phero2 %>%
  group_by(male, female) %>%
  summarise(mated_prop_max = max(mated_prop)) 

phero_letters <- sig %>% select(c(male, female, .group)) %>% 
  full_join(tallies_phero3 , by = c("male", "female")) %>%
  mutate(.group = gsub(" ", "",.group, fixed = TRUE)) %>% 
  rename(letter = .group) %>%
  mutate(female = case_when(
    female == "VC" ~ "0",
    female == "V10" ~ "10",
    female == "V50" ~ "50",
    female == "V100" ~ "100"
  )) 



###### graph ####


Z9tricosene_light<-
  tallies_phero2 %>%
  mutate(female_number = case_when(
    female == "VC" ~ 10,
    female == "V10" ~ 20,
    female == "V50" ~ 30,
    female == "V100" ~ 40
  )) %>%
  mutate(female = case_when(
    female == "VC" ~ "0",
    female == "V10" ~ "10",
    female == "V50" ~ "50",
    female == "V100" ~ "100"
  )) %>%
  mutate(male = fct_relevel(male, "nov", "vir")) %>%
  mutate(female = fct_relevel(female, "0", "10", "50", "100")) %>%
  ggplot(aes(x = female, y = mated_prop, group = male))+
  stat_summary(fun.data = mean_se, geom = "col", aes(fill = female_number), position = "dodge2")+
  scale_fill_steps(low = '#f2eda6', high = '#006400', limits = c(0,40))+
  stat_summary(fun.data = mean_se,  geom = "errorbar", width = 0.3, size = 1, position = position_dodge(width = 0.9))+
  geom_point(aes(shape = male), alpha = 0.8, size = 2.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9), show.legend = F, colour = "grey10")+
  geom_text(data = phero_letters, aes(label = letter, y = (100)), size = 4, colour = "black") +
  scale_shape_manual(values = c(16,16))+
  #scale_colour_manual(values = c("grey20", "grey20", "grey20", "grey20"))+
  theme_bw()+
  ylab("%mated")+
  #xlab("Z-9-tricosene concentration used for perfuming (µg/µL)")+
  xlab("amount of Z-9-tricosene used for perfuming (µg)")+
  facet_grid(. ~ male,  labeller = labeller(male = c(
        "vir" = "D. virilis \u2642",
        "nov" = "D. novamexicana \u2642"
      ),
    ))+
  scale_x_discrete(labels = c(0, 10, 50, 100))+
  #scale_x_discrete(labels = c(0, 0.2, 1, 2))+
  theme(axis.title.y = element_text(size = 11),
        axis.title.x = element_text(size = 11, vjust = -1),
        strip.text = element_text(size = 11),
        axis.text = element_text(size = 10),
        legend.text = element_text(size = 11), 
        legend.title = element_text(size = 12), 
        axis.text.x = element_text(size = 11), 
        plot.margin = margin(t = 8,b = 10,r = 8,l = 8, unit = "pt"), 
        legend.position = "none",
        plot.title = element_text( size = 12, hjust = 0.5),
        strip.background = element_rect(fill = "grey90"))
  
Z9tricosene_light
ggsave("Z9tricosene_perfuming_light.pdf",
       Z9tricosene_light,
       path = graph_path,
       units = "in", width = 5,height = 4.5, device=cairo_pdf)
built <- ggplot_build(Z9tricosene_light)
unique(built$data[[1]][, c("fill", "PANEL")])


sample_size<- tallies_phero %>%
  group_by(male, female, replicate) %>%
  summarise(total = sum(n))


