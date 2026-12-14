

## libraries####

library(conflicted)
#for stats tests
library(lme4)
library(agricolae)
library(emmeans)
library(multcomp)
library(multcompView)
library(plotrix)
library(DHARMa)
library(car)
library(rstatix)
library(cld)

#for graphs and data processing
library(tidyverse)
library(ggsci)
library(ggthemes)
library(viridis)
library(patchwork)
library(ggpattern)
library(ggdark)
library(ggplot2)

select<- dplyr::select
filter<- dplyr::filter
rename<-dplyr::rename

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/F1hybrids_crowding"

### data ####
data_ppk23_1<- read.csv('./ppk23_Matingtrials.csv') %>%
  rename(c("3hr"="mated_1", "24hr"="mated_24")) %>%
  pivot_longer(cols = c("3hr", "24hr"),names_to ="timepoint" , values_to="mated" ) %>%
  filter(PCR != "?") %>%
  select(-male) %>%
  rename("male"="malenew")

data_ppk23_2<- read.csv('./ppk23_Matingtrials_2.csv') %>%
  rename(c("6hr"="mated_6")) %>%
  pivot_longer(cols = c("6hr"),names_to ="timepoint" , values_to="mated") %>%
  filter(PCR != "?") %>%
  select(-male) %>%
  rename("male"="malenew")
 
data_ppk23 <- rbind(data_ppk23_1, data_ppk23_2) %>%
  mutate(mated2=case_when(
    mated=="Y" ~1,
    mated =="N" ~0
  ))

tallies_ppk23<- data_ppk23%>% 
  filter(mated != "") %>%
  mutate(mated=as.factor(mated),
         male=as.factor(male),
         female=as.factor(female),
         timepoint= as.factor(timepoint))%>%
  count(mated, male, female, timepoint, .drop=FALSE) 

tallies_ppk23_3 <- tallies_ppk23 %>%
  mutate(inverse=case_when(
    mated == "N" ~ "Y",
    mated == "Y" ~ "N"
  )) %>%
  select(inverse, n, male, female, timepoint) %>%
  rename(n_inverse= n) %>%
  full_join(tallies_ppk23, by=c("inverse"="mated", "male", "female", "timepoint")) %>%
  mutate(position= case_when(
    inverse == "N" ~ n-1.25,
    inverse == "Y" ~ n_inverse +1.25
  ))

tallies_ppk23_2<- tallies_ppk23 %>%
  pivot_wider(names_from=mated, values_from= n)%>%
  mutate(mated_prop=(Y/(Y+N)*100)) %>%
  mutate(total=Y+N)


### functions ####
##tofishertestformat
fisher_format <- function(df, factors, prop_cols, filt_trt, filt_con) {
  df %>%
    dplyr::filter(.data[[filt_trt]] == filt_con) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(prop_cols),
      names_to = "mated",
      values_to = "number"
    ) %>%
    dplyr::mutate(
      group = do.call(
        paste,
        c(dplyr::across(dplyr::all_of(factors)), sep = "_")
      ),
      .before = factors[2]
    ) %>%
    dplyr::select(-dplyr::all_of(factors)) %>%
    tidyr::pivot_wider(
      values_from = number,
      names_from = group
    ) %>%
    tibble::column_to_rownames(var = "mated") %>%
    as.matrix()
}


fisher_test_cld<- function(df,overall_order,factors, a=0.05){
  fish_results<-df %>%
    pairwise_fisher_test(.,p.adjust.method = "holm") %>%
    select(group1, group2, p.adj)
  
  names<-c(fish_results$group1, fish_results$group2) %>% unique()
  
  order<- overall_order[overall_order %in% names]
  
  full_p <- 
    expand.grid(group1=names, group2=names) %>%
    left_join(fish_results, by=c("group1", "group2")) %>%
    rename("temp"=p.adj) %>%
    left_join(fish_results, by=c("group1"="group2", "group2"="group1")) %>%
    mutate(p.adj= case_when(
      group1 == group2 ~ 1,
      is.na(p.adj) ~ temp,
      TRUE ~ p.adj
    )) %>%
    select(-temp) %>%
    mutate(group1=fct_relevel(group1, order),
           group2=fct_relevel(group2, order)) %>%
    arrange(group1, group2)
  
  fisher_sig<-
    make_cld(full_p, 
             alpha=a, 
             gr1_col="group1", 
             gr2_col="group2", 
             p_val_col="p.adj")%>%
    separate_wider_delim(data=., cols=group, delim="_", names=factors) %>%
    select(-spaced_cld) %>%
    rename("fisher_letter"=cld)
  
  
  return(fisher_sig)
  
}



### ppk23 stats ####
data_ppk23_test<-tallies_ppk23_2 %>%
  select(-c(mated_prop, total)) %>%
  rename(c("No"="N", "Yes"="Y"))

glm_ppk23 <-
  data_ppk23 %>%
  glm(mated2 ~ female*male*timepoint, data=., family = binomial,
           contrasts = list(male = "contr.sum", female = "contr.sum", timepoint="contr.sum"))
Anova(glm_ppk23, type="III")
emm_ppk23_female<-emmeans(glm_ppk23, ~female)
emm_pairs_ppk23_female <- pairs(emm_ppk23_female, adjust = "tukey") %>% as.data.frame()
emm_ppk23_time<-emmeans(glm_ppk23, ~timepoint)
emm_pairs_ppk23_time <- pairs(emm_ppk23_time, adjust = "tukey") %>% as.data.frame()
sig_ppk23_female<-cld(emm_ppk23_female, level = 0.05, Letters = letters, adjust = "tukey")
sig_ppk23_time<-cld(emm_ppk23_time, level = 0.05, Letters = letters, adjust = "tukey")

tallies_ppk23 %>%
  group_by(timepoint, mated) %>%
  
  pivot_wider(names_from=mated, values_from= n)%>%
  mutate(mated_prop=(Y/(Y+N)*100)) %>%
  mutate(total=Y+N)

glm_ppk23_24 <-
  data_ppk23 %>%
  filter(timepoint=="24hr") %>%
  glm(mated2 ~ female*male, data=., family = binomial,
      contrasts = list(male = "contr.sum", female = "contr.sum"))
Anova(glm_ppk23_24, type="III")
emm_ppk23_female<-emmeans(glm_ppk23, ~female)
emm_pairs_ppk23_female <- pairs(emm_ppk23_female, adjust = "tukey") %>% as.data.frame()
emm_ppk23_time<-emmeans(glm_ppk23, ~timepoint)
emm_pairs_ppk23_time <- pairs(emm_ppk23_time, adjust = "tukey") %>% as.data.frame()

order2<- c("V_V_24hr", "V_P23_24hr", "N_V_24hr", "N_P23_24hr")

fish_results_all<-data_ppk23_test %>%
  fisher_format(.,  factors = c("female", "male", "timepoint"),
                prop_cols = c("No", "Yes"),
                filt_trt = "timepoint",
                filt_con = "24hr" ) %>%
  fisher_test_cld(.,overall_order=order2,factors = c("female", "male", "timepoint"), a=0.05)
  

order3<- c("V_V_3hr","V_P23_3hr","V_V_6hr", "V_P23_6hr", "V_V_24hr", "V_P23_24hr", "N_V_3hr", "N_P23_3hr", "N_V_6hr", "N_P23_6hr", "N_V_24hr", "N_P23_24hr")


tally_timepoint<-tallies_ppk23 %>%
  group_by(mated, timepoint) %>%
  summarise(n=sum(n)) %>%
  pivot_wider(names_from=mated, values_from= n)%>%
  mutate(mated_prop=(Y/(Y+N)*100)) %>%
  mutate(total=Y+N)

tally_timepoint %>%
  ggplot(aes(x=timepoint, y=mated_prop))+
  geom_col()

tallies_ppk23_4<- tallies_ppk23_2 %>%
  left_join(fish_results_all, by=c("female","male", "timepoint")) 



#### chea7a #####
data_chea7a<-read.csv('./chea7a_Matingtrials.csv') %>%
  select(-male) %>%
  rename("male"="malenew")
tallies_chea7a<- data_chea7a%>% 
  mutate(mated=as.factor(mated),
         male=as.factor(male),
         female=as.factor(female))%>%
  count(mated, male, female, .drop=FALSE) 

tallies_chea7a_3 <- tallies_chea7a%>%
  mutate(inverse=case_when(
    mated == "N" ~ "Y",
    mated == "Y" ~ "N"
  )) %>%
  select(inverse, n, male, female) %>%
  rename(n_inverse= n) %>%
  full_join(tallies_ppk23, by=c("inverse"="mated", "male", "female")) %>%
  mutate(position= case_when(
    inverse == "N" ~ n-1.25,
    inverse == "Y" ~ n_inverse +1.25
  ))

tallies_chea7a_2<- tallies_chea7a %>%
  pivot_wider(names_from=mated, values_from= n)%>%
  mutate(mated_prop=(Y/(Y+N)*100)) %>%
  mutate(total=Y+N)


### functions ####
##tofishertestformat

### chea7a stats ####
data_chea7a_test<-tallies_chea7a_2 %>%
  select(-c(mated_prop, total)) %>%
  rename(c("No"="N", "Yes"="Y"))

order<- c("V_WT_24hr", "N_WT_24hr", "V_KO_24hr", "N_KO_24hr")


fish_results_ch_all<-data_chea7a_test %>%
  mutate(timepoint="24hr") %>%
  fisher_format(.,  factors = c("female", "male", "timepoint"),
                prop_cols = c("No", "Yes"),
                filt_trt = "timepoint",
                filt_con = "24hr" ) %>%
  fisher_test_cld(.,overall_order=order,factors = c("female", "male", "timepoint"), a=0.05)

fish_results_ch_all_detail<-data_chea7a_test %>%
  mutate(timepoint="24hr") %>%
  fisher_format(.,  factors = c("female", "male", "timepoint"),
                prop_cols = c("No", "Yes"),
                filt_trt = "timepoint",
                filt_con = "24hr" ) %>%
pairwise_fisher_test(., p.adjust.method = "BH", detailed = TRUE)

tallies_chea7a_4<- tallies_chea7a_2 %>%
  left_join(fish_results_ch_all, by=c("female","male")) 



ppk23_24<-
  tallies_ppk23_4%>%
  mutate(female = case_when(
    female == "V" ~ "vir",
    female == "N" ~ "nov"
  )) %>%
  mutate(male = case_when(
    male == "V" ~ "white D. vir",
    male == "P23" ~ "ppk23 mutant"
  )) %>%
  filter(timepoint=="24hr") %>%
  mutate(female = fct_relevel(female, "vir", "nov")) %>%
  mutate(male = fct_relevel(male, "white D. vir", "ppk23 mutant")) %>%
  ggplot(aes(x=male, y=mated_prop, group=female))+
  stat_summary(fun.data= mean_se, geom="col", aes(fill=female), position="dodge2")+
  geom_text(aes(label = str_wrap(paste0(Y, " / " ,total), width=2), y =(10), colour=female), position=position_dodge2(width =0.9), size=4, show.legend = FALSE) +
  geom_text(aes(label = fisher_letter, y =105, group=female), size=4, position=position_dodge(width=0.9), colour="black") +
  scale_fill_manual(values=c("#082b8b", "darkgoldenrod2"), labels = c("vir" = "D. vir", "nov" = "D. nov"))+
  scale_colour_manual(values=c("white", "black"))+
  scale_x_discrete(labels = scales::label_wrap(8))+
  theme_bw()+
  ylab("%mated")+
  ylim(0,105)+
  #facet_grid(.~timepoint, scales="free_x", space="free_x")+
  theme(axis.title=element_text(size=12),  
        strip.text = element_text(size = 12),
        axis.text=element_text( size=10),
        legend.text = element_text(size=11), 
        legend.title = element_text(size=12), 
        axis.text.x=element_text( size=11), 
        #plot.margin=margin(t=8,b=8,r=70,l=8, unit="pt"), 
        legend.position=c(1.1, 0.84))
chea7a_24<-
  tallies_chea7a_4%>%
  mutate(female = case_when(
    female == "V" ~ "vir",
    female == "N" ~ "nov"
  )) %>%
  mutate(male = case_when(
    male == "WT" ~ "WT \nD. vir",
    male == "KO" ~ "CheA7a mutant"
  )) %>%
  mutate(female = fct_relevel(female, "vir", "nov")) %>%
  mutate(male = fct_relevel(male, "WT \nD. vir", "CheA7a mutant")) %>%
  ggplot(aes(x=male, y=mated_prop, group=female))+
  stat_summary(fun.data= mean_se, geom="col", aes(fill=female), position="dodge2")+
  geom_text(aes(label = str_wrap(paste0(Y, " / " ,total), width=2), y =(10), colour=female), position=position_dodge2(width =0.9), size=4, show.legend = FALSE) +
  geom_text(aes(label = fisher_letter, y =105, group=female), size=4, position=position_dodge(width=0.9), colour="black") +
  scale_fill_manual(values=c("#082b8b", "darkgoldenrod2"), labels = c("vir" = "D. vir", "nov" = "D. nov"))+
  scale_colour_manual(values=c("white", "black"))+
  scale_x_discrete(labels = scales::label_wrap(10))+
  theme_bw()+
  ylab("%mated")+
  ylim(0,105)+
  #facet_grid(.~timepoint, scales="free_x", space="free_x")+
  theme(axis.title=element_text(size=12),  
        strip.text = element_text(size = 12),
        axis.text=element_text( size=10),
        legend.text = element_text(size=11), 
        legend.title = element_text(size=12), 
        axis.text.x=element_text( size=11), 
        #plot.margin=margin(t=8,b=8,r=70,l=8, unit="pt"), 
        legend.position=c(1.1, 0.84))

both<-
  ppk23_24+chea7a_24+ plot_layout(widths=c(5,5),guides="collect")+
  plot_annotation(tag_levels = "A") 

both
ggsave("both_mutant.pdf", both, path=graph_path, units="in", width=7.5, height=4.5)

