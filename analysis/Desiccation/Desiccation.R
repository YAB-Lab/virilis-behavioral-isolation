library(survminer)
library(tidyverse)
library(lubridate)
library(patchwork)
library(ggsurvfit)
library(survival)

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/Desiccation"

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

###setting up function ####
process_survdata <- function(wide_data, per_vial, censor_time, start_time) {
  final_df <- wide_data %>%
    pivot_longer(4:last_col(), names_to = "date_time", values_to = "raw_dead") %>%
    mutate(date_time = mdy_hm(date_time, tz = "US/Eastern")) %>%
    group_by(strain, treatment, vial_id) %>%
    mutate(dead = raw_dead - dplyr::lag(raw_dead)) %>%
    ungroup() %>%
    group_by(strain, treatment, vial_id) %>%
    mutate(dead = case_when(
      treatment == "control" & date_time == max(date_time, na.rm = TRUE) ~ per_vial,
      TRUE ~ dead
    )) %>%
    dplyr::filter(!is.na(dead) & dead != 0) %>%
    ungroup() %>%
    uncount(., weights = dead) %>%
    mutate(censor = case_when(
      treatment == "dry" ~ 1,
      treatment == "control" ~ 0
    )) %>%
    group_by(strain, treatment, vial_id) %>%
    group_modify(~ {
      current_count <- nrow(.x)
      rows_to_add <- per_vial - current_count
      if (rows_to_add > 0) {
        add_row(.x,
                censor = rep(0, rows_to_add),
                date_time = rep(censor_time, rows_to_add)
        )
      } else {
        .x
      }
    }) %>%
    ungroup() %>%
    mutate(time = (start_time %--% date_time) / dhours(1)) %>%
    dplyr::select(strain, treatment, vial_id, time, censor)
  return(final_df)
}


### read data ####
rawdata_1 <- read.csv("./survival_data_rep1.csv", header = TRUE, check.names = FALSE)
rawdata_2 <- read.csv("./survival_data_rep2.csv", header = TRUE, check.names = FALSE)
rawdata_3 <- read.csv("./survival_data_rep3.csv", header = TRUE, check.names = FALSE)

#### parameters ####
per_vial <- 5
censor_time_1  <- mdy_hms("07-15-2026 1:30:00", tz = "US/Eastern")
start_time_1  <- mdy_hms("07-13-2026 18:30:00", tz = "US/Eastern")

censor_time_2  <- mdy_hms("08-05-2026 3:30:00", tz = "US/Eastern")
start_time_2  <- mdy_hms("08-03-2026 18:30:00", tz = "US/Eastern")

censor_time_3  <- mdy_hms("09-30-2026 2:30:00", tz = "US/Eastern")
start_time_3  <- mdy_hms("09-28-2026 18:30:00", tz = "US/Eastern")


#### format the data for analysis ####
survdata_1 <- process_survdata(rawdata_1, per_vial, censor_time_1, start_time_1) %>%
  mutate(strain = factor(strain, levels = c("vir", "y_vir", "nov"))) %>%
  mutate(treatment = factor(treatment, levels = c("dry", "control"))) %>%
  mutate(treatment = gsub("dry", "desiccation", treatment))

survdata_2 <- process_survdata(rawdata_2, per_vial, censor_time_2, start_time_2) %>%
  mutate(strain = factor(strain, levels = c("vir", "y_vir", "nov", "eb_nov"))) %>%
  mutate(treatment = factor(treatment, levels = c("dry", "control"))) %>%
  mutate(treatment = gsub("dry", "desiccation", treatment))

survdata_3 <- process_survdata(rawdata_3, per_vial, censor_time_3, start_time_3) %>%
  mutate(strain = factor(strain, levels = c("vir", "y_vir", "nov", "eb_nov"))) %>%
  mutate(treatment = factor(treatment, levels = c("dry", "control"))) %>%
  mutate(treatment = gsub("dry", "desiccation", treatment))

#### model ####
model1 <- survfit(Surv(time, censor) ~ strain + treatment, data = survdata_1)
model2 <- survfit(Surv(time, censor) ~ strain + treatment, data = survdata_2)
model3 <- survfit(Surv(time, censor) ~ strain + treatment, data = survdata_3)

names(model1$strata) <- gsub("strain=", "", names(model1$strata))
names(model1$strata) <- gsub("treatment=", "", names(model1$strata))
names(model1$strata) <- str_squish(names(model1$strata))

names(model2$strata) <- gsub("strain=", "", names(model2$strata))
names(model2$strata) <- gsub("treatment=", "", names(model2$strata))
names(model2$strata) <- str_squish(names(model2$strata))

names(model3$strata) <- gsub("strain=", "", names(model3$strata))
names(model3$strata) <- gsub("treatment=", "", names(model3$strata))
names(model3$strata) <- str_squish(names(model3$strata))
#### graph ####
colour_scale_3 <- c("vir, desiccation" = "#082b8b",
                  "y_vir, desiccation" = "deepskyblue",
                  "nov, desiccation" = "darkgoldenrod2",
                  "eb_nov, desiccation" = "darkorange",
                  "vir, control" = "#082b8b",
                  "y_vir, control" = "deepskyblue",
                  "nov, control" = "darkgoldenrod2",
                  "eb_nov, control" = "darkorange")

linetype_scale_3 <- c("vir, desiccation" = "solid",
                    "y_vir, desiccation" = "solid",
                    "nov, desiccation" = "solid",
                    "eb_nov, desiccation" = "solid",
                    "vir, control" = "13",
                    "y_vir, control" = "14",
                    "nov, control" = "15",
                    "eb_nov, control" = "16")

labels_new <- c("vir, desiccation" = "D. vir \u2640,\ndessication",
              "y_vir, desiccation" = "yellow D. vir \u2640,\ndessication",
              "nov, desiccation" = "D. nov \u2640,\ndessication",
              "eb_nov, desiccation" = "ebony D. nov \u2640,\ndessication",
              "vir, control" = "D. vir \u2640,\ncontrol",
              "y_vir, control" = "yellow D. vir \u2640,\ncontrol",
              "nov, control" = "D. nov \u2640,\ncontrol",
              "eb_nov, control" = "ebony D. nov \u2640,\ncontrol")



graph_1 <-
  model1 %>%
  ggsurvfit(linewidth = 0.8, linetype_aes = TRUE) +
  scale_color_manual(values = colour_scale_3, labels = labels_new) +
  scale_linetype_manual(values = linetype_scale_3, labels = labels_new, guide = guide_legend(override.aes = list(linetype = c("solid", "13", "solid", "13", "solid", "13")))) +
  scale_x_continuous(breaks = seq(0, 32, by = 4), limits = c(0, 35)) +
  ggtitle("replicate 1") +
  xlab("Time (hours)") +
  theme_survminer() +
  theme(legend.position = "none",
        panel.grid = element_line(color = "gray95"),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        axis.title = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10))

graph_2 <-
  model2 %>%
  ggsurvfit(linewidth = 0.8, linetype_aes = TRUE) +
  scale_color_manual(values = colour_scale_3, labels = labels_new) +
  scale_linetype_manual(values = linetype_scale_3, labels = labels_new, guide = guide_legend(override.aes = list(linetype = c("solid", "13", "solid", "13", "solid", "13", "solid", "13")))) +
  scale_x_continuous(breaks = seq(0, 32, by = 4), limits = c(0, 35)) +
  ggtitle("replicate 2") +
  xlab("Time (hours)") +
  theme_survminer() +
  theme(legend.position = "right",
        panel.grid = element_line(color = "gray95"),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.key.spacing.y = unit(0.3, "cm"),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10)) +
  guides(color = guide_legend(byrow = TRUE),
         linetype = guide_legend(byrow = TRUE))
graph_3  <-
  model3 %>%
  ggsurvfit(linewidth = 0.8, linetype_aes = TRUE) +
  scale_color_manual(values = colour_scale_3, labels = labels_new) +
  scale_linetype_manual(values = linetype_scale_3, labels = labels_new, guide = guide_legend(override.aes = list(linetype = c("solid", "13", "solid", "13", "solid", "13", "solid", "13")))) +
  scale_x_continuous(breaks = seq(0, 32, by = 4), limits = c(0, 35)) +
  ggtitle("replicate 3") +
  xlab("Time (hours)") +
  theme_survminer() +
  theme(legend.position = "right",
        panel.grid = element_line(color = "gray95"),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        legend.key.spacing.y = unit(0.3, "cm"),
        axis.title = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10)) +
  guides(color = guide_legend(byrow = TRUE),
         linetype = guide_legend(byrow = TRUE))

my_layout <- "
  AD
  BD
  CD
"

desic_facet <- graph_1 + graph_2 + graph_3 + guide_area() +
  plot_layout(design = my_layout, axes = "collect", guides = "collect", widths = c(4, 1))
desic_facet
ggsave("desiccation_replicates.pdf",
       plot = desic_facet,
       path = graph_path,
       width = 6.5, height = 8, units = "in",
       device = cairo_pdf)


### combine replicates ####

combine_dfs <- function(df_vector) {

  mutated_dfs <- lapply(names(df_vector), function(df_name) {
    #get data frame details from vector
    df <- get(df_name, envir = parent.frame())
    val <- df_vector[df_name]

    #add column
    df %>% mutate(replicate = val)
  })

  #combine all data frames
  bind_rows(mutated_dfs)
}

to_combine <- c(survdata_1 = "1", survdata_2 = "2", survdata_3 = "3")

survdata_all <- combine_dfs(to_combine) %>%
  mutate(treatment = gsub("dry", "desiccation", treatment))

survdata_all_dry <- combine_dfs(to_combine) %>%
  mutate(treatment = gsub("dry", "desiccation", treatment)) %>%
  dplyr::filter(treatment == "desiccation")



model_all_plot <- survfit(Surv(time, censor) ~ strain + treatment, data = survdata_all)
names(model_all_plot$strata) <- gsub("strain=", "", names(model_all_plot$strata))
names(model_all_plot$strata) <- gsub("treatment=", "", names(model_all_plot$strata))
names(model_all_plot$strata) <- gsub("control    ", "control", names(model_all_plot$strata))


graph_all <-
  model_all_plot %>%
  ggsurvfit(linewidth = 0.8, linetype_aes = TRUE, alpha = 0.9) +
  scale_color_manual(values = colour_scale_3, labels = labels_new) +
  scale_linetype_manual(values = linetype_scale_3, labels = labels_new, guide = guide_legend(override.aes = list(linetype = c("13", "solid", "13", "solid", "13", "solid", "13", "solid")))) +
  scale_x_continuous(breaks = seq(0, 32, by = 4), limits = c(0, 35)) +
  xlab("Time (hours)") +
  theme_survminer() +
  theme(legend.position = "right",
        panel.grid = element_line(color = "gray95"),
        plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
        legend.key.spacing.y = unit(0.3, "cm"),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10)) +
  guides(color = guide_legend(byrow = TRUE),
         linetype = guide_legend(byrow = TRUE), )


graph_all

ggsave("desiccation.pdf",
       plot = graph_all,
       path = "../all_graphs/",
       width = 6.5, height = 5, units = "in", device = cairo_pdf)

#### statistical analysis ####
model_logrank <- survdiff(Surv(time, censor) ~ strain, data = survdata_all_dry)


## posthoc
model_logrank_pairs <- pairwise_survdiff(Surv(time, censor) ~ strain, data = survdata_all_dry, p.adjust.method = "BH")
p_df <- na.omit(as.data.frame(as.table(model_logrank_pairs$p.value))) #for exact p values

model_logrank_pairs%>%
  broom::tidy() %>%
  mutate(
    format_pvals(p.value, digits = 2)
  ) %>%
  write_csv(., file = paste0(stat_path, "desiccation_posthoc.csv"))



data_save <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/Presentation/individual_RDS/"

to_save <- colour_scale_x
file_name <- "desiccation_colour"

saveRDS(to_save,
        file=paste0(data_save,file_name, ".RDS")
)

#0041C2

colour_scale_x <- c("vir, desiccation" = "#0041C2",
                    "y_vir, desiccation" = "deepskyblue",
                    "nov, desiccation" = "darkgoldenrod1",
                    "eb_nov, desiccation" = "darkorange",
                    "vir, control" = "#0041C2",
                    "y_vir, control" = "deepskyblue",
                    "nov, control" = "darkgoldenrod1",
                    "eb_nov, control" = "darkorange")
