## libraries ####

library(conflicted)
#for stats tests
library(emmeans)
library(multcomp)
library(DHARMa)
library(car)

#for graphs and data processing
library(tidyverse)
library(ggplot2)
library(ggimage)

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
as.factor <- base::as.factor

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/F1hybrids_crowding"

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
### path for images for plot ##
nov <- "./nov_control.png"
perfumednov <- "./nov_perfumed.png"

### read in data #####
Xdata <- read.csv("./Reciprocal_X_cross_data.csv") %>%
  # add column for mated status based off first copulation existing
  mutate(mate = case_when(
    Cop1_Start == "" ~ "N",
    Cop1_Start != "" ~ "Y"
  ), .before = "Cop1_Start") %>%
  # make replicate a factor
  mutate(replicate = as.factor(replicate)) %>%
  # code mating status as a binary in order to use binomial
  mutate(mated = case_when(
    mate == "Y" ~ 1,
    mate == "N" ~ 0)) %>%
  mutate(male = case_when(
    male =="V" ~ "D. vir", 
    male == "VN" ~ "VN F1", 
    male == "NV" ~ "NV F1", 
    male == "N" ~ "D. nov")) %>%
  mutate(male2 = fct_relevel(male, "D. vir", "VN F1", "NV F1", "D. nov"))


## summarising the data ####

## calculate count and proportions for mating 
tallies <- Xdata %>%
  mutate(mate = as.factor(mate),
         male = as.factor(male),
         female = as.factor(female),
         replicate = as.factor(replicate)) %>%
  count(mate, male, female, replicate, .drop = FALSE) %>%
  #create column for male X chromosome identity
  mutate(ChrX= case_when(
    male %in% c("D. vir", "VN F1") ~ "D. vir",
    male %in% c("D. nov", "NV F1") ~ "D. nov"
  )) %>%
  pivot_wider(names_from = mate, values_from = n) %>%
  mutate(percent_mated = (Y/(Y+N)*100)) %>%
  mutate(male = fct_relevel(male, "D. vir", "VN F1", "NV F1", "D. nov"))

### summarising variables, mean and se by grouping by male*female
tallies_sum <- tallies %>%
  group_by(male, female, ChrX) %>%
  summarise(mean = mean(percent_mated),
            sd = sd(percent_mated),
            n = n(),
            se = sd / sqrt(n))


## statistical tests ####
### glm
glm <- glm(mated ~ male+female+ male*female,
           data = Xdata,
           family = binomial,
           contrasts = list(male = "contr.sum", female = "contr.sum"))

## tried glmer with replicate as random factor, results in singular fit :(
## glmm<-glmer(mated ~ male+female+ male*female + (1|replicate), data=Xdata, family=binomial)


summary(glm)
anova_mated <- car::Anova(glm, type = "III")

## save glm stats
anova_mated %>%
  broom::tidy() %>%
  mutate(
    across(c(statistic), ~ round(.x, 3)),
    format_pvals(p.value, digits = 2)
  ) %>%
  write_csv(., file = paste0(stat_path, "F1hybrid_glm.csv"))

# posthoc analysis
emm <- emmeans(glm, ~male*female)
summary(emm)
emm_pairs <- pairs(emm, adjust = "tukey") %>% as.data.frame() ## posthoc data frame, pairwise
sig <- cld(emm, level = 0.05, Letters = letters, adjust = "tukey") ## compact letter display for adding to plot

## save posthoc stats
emm_pairs %>%
  mutate(
    across(c(estimate, SE, z.ratio), ~ round(.x, 3)),
    format_pvals(p.value, digits = 2)
  ) %>%
  write_csv(.,
            file = paste0(stat_path, "F1hybrid_posthoc.csv"))

## adding compact letter display and plot values (from tally) to data
Xdata_plot <- sig %>%
  select(c(male, female, .group)) %>%
  full_join(tallies_sum, by = c("male", "female")) %>%
  mutate(.group = gsub(" ", "", .group, fixed = TRUE)) %>%
  rename(letter = .group) %>%
  mutate(male = fct_relevel(male, "D. vir", "VN F1", "NV F1", "D. nov"))

### binomial glm model assumption testing with DHARMa ####
simResid <- simulateResiduals(glm)
plot(simResid, quantreg = TRUE)

testResiduals(simResid, plot = TRUE)

testZeroInflation(simResid)


### extra needs for graph ####

## data frame that says which image is for which female
images <- data.frame(female = c("N(N)", "N(V)"),
                   image = c(nov, perfumednov))

## text for sample sizes (not used)
sample_size_Xchr <- paste0(str_wrap("n = 25 pairs x 6 replicates", width = 15),
                         "\n\n",
                         str_wrap("Each point is a replicate of 25 mating pairs", width = 15))

## new pretty facet labels
facetlab <- c("control D. nov \u2640", "perfumed D. nov \u2640")
names(facetlab) <- c("N(N)", "N(V)")


### graph ####

Xchromosome_perfuming_light <-
  Xdata_plot %>%
  ggplot(aes(x = male, y = mean, group = female)) +
  geom_col(aes(fill = ChrX), position = "dodge2") +
  geom_errorbar(aes(ymin = mean-se, ymax = mean+se), position = position_dodge(width = 0.9),
                width = 0.3, size = 1) +
  scale_fill_manual(name = "X chromosome", values = c("D. vir" = "#082b8b", "D. nov" = "darkgoldenrod2")) +
  geom_text(aes(label = letter, y = (82)), size = 4, position = position_dodge(width = 0.9)) +
  #annotate("text",label= sample_size_Xchr, x=5, y=30,fontface=2, size=4)+
  geom_point(data = tallies, aes(x = male, y = percent_mated, colour = female),
             alpha = 0.8, size = 3, shape=21, fill="grey5",
             position = position_jitterdodge(jitter.width = 0.75, dodge.width = 0.9, seed = 1967),
             show.legend = FALSE) +
  scale_colour_manual(values = c("grey95", "grey95")) +
  geom_image(data = images, aes(x = c(1.2, 1.2), y = c(96, 97.5), image = image),
             size = 0.15, alpha = 1) +
  facet_grid(. ~ female, labeller = labeller(female = facetlab)) +
  xlab("male") +
  ylab("% mated") +
  ylim(0, 100) +
  theme_bw() +
  #labs(tag = sample_size_Xchr)+
  theme(axis.title = element_text(size = 12),
        strip.text = element_text(size = 12),
        axis.text = element_text(size = 11),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 11),
        axis.title.x = element_text(vjust = -2),
        plot.margin = margin(t = 8, b = 11, r = 110, l = 11, unit = "pt"),
        legend.position = c(1.2, 0.7),
        #plot.tag.position = c(1.04, .38),
        #plot.tag=element_text(hjust=0, face="bold", size=10)
        strip.background = element_rect(fill = "grey90")) 


ggsave("F1_perfuming_light.pdf",
       Xchromosome_perfuming_light,
       path = graph_path,
       units = "in", width = 6.5, height = 4.5,
       device=cairo_pdf)



  
