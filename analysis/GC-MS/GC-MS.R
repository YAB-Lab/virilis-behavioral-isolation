## libraries ####

library(conflicted)
#for stats tests
library(car)
library(rstatix)
library(cld)
library(ARTool)

#for graphs and data processing
library(tidyverse)
library(patchwork)
library(ggpattern)
library(ggplot2)
library(MSnbase)
library(xcms)
library(ggrepel)
library(ggimage)
library(magick)
library(ggpattern)
library(magrittr)

select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
as.factor <- base::as.factor

stat_path <- "../stat_tables/" 
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/GC-MS"

### set working directory####
setwd(wd)

### read data ####
GC_data <- read.csv("./gc-ms.csv") %>%
  filter(keep == "Y") %>%
  filter(sample_type != "vir_control") %>%
  mutate(sample_type = as.factor(sample_type)) %>%
  mutate(sample_type = fct_relevel(sample_type, "nov", "vir", "VN F1", "N(V)", "vir_10", "vir_50", "vir_100"
  ))

raw_nov <- readMSData("./CDFs/NOV1.CDF", mode = "onDisk")
raw_vir <- readMSData("./CDFs/VIR1.CDF", mode = "onDisk")

## statistical analysis?


art_model <- art(amount~sample_type, data=GC_data)
art_mean<-anova(art_model)

art_mean_post <- art.con(art_model, "sample_type", interaction=F, adjust="Tukey")
art_mean_pairs <- art_mean_post %>% as.data.frame()
cld_art_mean <-
  art_mean_post %>%
  as.data.frame() %>%
  separate_wider_delim(
    cols = contrast,
    delim = " - ",
    names = c("grp1", "grp2")
  ) %>%
  make_cld(., alpha = 0.05, gr1_col = "grp1", gr2_col = "grp2", p_val_col = "p.value") %>%
  mutate(.group = str_trim(cld)) %>%
  rename("sample_type" = "group")


anova_abundance <- GC_data %>% lm(log(amount) ~ sample_type, data = ., contrasts = list(sample_type = "contr.sum"))


##normality
shapiro.test(residuals(anova_abundance))

##levene
levene_test(anova_abundance)

kw_res <- GC_data %>%
  kruskal_test(amount ~ sample_type)
kw_res

dunn_res <- GC_data %>%
  dunn_test(amount ~ sample_type, p.adjust.method = "BH")
dunn_res

dunn_sig <- 
  make_cld(dunn_res, alpha = 0.05, gr1_col = "group1", gr2_col = "group2", p_val_col = "p.adj") %>%
  rename("sample_type" = group) %>%
  select(-spaced_cld) %>%
  rename("dunn_letter" = cld) %>%
  mutate(.group = str_trim(dunn_letter))

# new_labels <- c(
#   "D. vir" = "D. vir \u2640",
#   "D. nov" = "D. nov \u2640"
# )
gc_summary <- GC_data %>%
  group_by(sample_type) %>%
  summarize(
    avg_abundance = mean(amount),
    SD = sd(amount),
    n = n(),
    SE = SD/sqrt(n))

gc_summary %>%
  mutate(
    across(c(avg_abundance, SD, SE), ~ round(.x, 3)),
  ) %>%
  write_csv(.,
            file = paste0(stat_path, "GC-MS_summary.csv"))

images <- data.frame(sample_type = unique(GC_data$sample_type)) %>%
  mutate(image = paste0("images/", sample_type, ".png")) %>%
  mutate(image_height = image_info(image_read(image))$height) %>%
  mutate(y_pos = 670 + image_height/4)

new_labels <- c(
  "vir" = "D. vir \u2640",
  "nov" = "D. nov \u2640",
  "VN F1" = "VN F1\nhybrid \u2640",
  "N(V)" = "D. nov \u2640\nperfumed\nby\ncrowding",
  "vir_10" = "D. vir \u2640\nperfumed\nwith\n10µg 9T",
  "vir_50" = "D. vir \u2640\nperfumed\nwith\n50µg 9T",
  "vir_100" = "D. vir \u2640\nperfumed\nwith\n100µg 9T"
)


colours <- c(
  "vir" = "#082b8b",
  "nov" = "darkgoldenrod2",
  "VN F1" = "darkgoldenrod2",
  "N(V)" = "grey50",
  "vir_10" = "#9FB969",
  "vir_50" = "#699641",
  "vir_100" = "#307519"
)

pattern <- c(
  "vir" = "none",
  "nov" = "none",
  "VN F1" = "stripe",
  "N(V)" = "none",
  "vir_10" = "none",
  "vir_50" = "none",
  "vir_100" = "none"
)

Z9T_box_light <-
  GC_data %>%
  ggplot(aes(x = sample_type, y = amount)) +
  stat_summary(fun.data = mean_se, geom = "col_pattern",
               aes(fill = sample_type, pattern = sample_type),
               pattern_angle = 45,
               pattern_density = 0.5,
               pattern_spacing = 0.04,
               pattern_fill = "#082b8b",
               pattern_colour = NA) +
  stat_summary(fun.data = mean_se,  geom = "errorbar", width = 0.3, linewidth = 0.5) +
    scale_pattern_manual(values = pattern, guide = "none") +
    scale_fill_manual(values = colours, guide = "none") +
  geom_point(alpha = 0.8, size = 3, position = position_jitterdodge(dodge.width = 1, jitter.width = 0.5, seed = 210797), shape = 21, fill = "grey10",colour="grey95") +
  #geom_text(data = cld_art_mean, aes(label = .group, y = 650), size=3.5, position=position_dodge2(width=1), color="black")+
  scale_x_discrete(labels = new_labels) +
  geom_image(data = images, aes(y = y_pos, image = image), size = 0.17, alpha = 1) +
  ylab("(Z)-9-tricosene (ng/fly)") +
  xlab("female") +
  ylim(0, 750) +
  theme_bw() +
  theme(axis.title.y = element_text(size = 12),
        axis.text = element_text(size = 10),
        axis.title.x = element_blank(),
        legend.position = "none")

Z9T_box_light

##chromatograms ####

tic_nov <- chromatogram(raw_nov, aggregationFun = "sum")
tic_vir <- chromatogram(raw_vir, aggregationFun = "sum")

df_nov <- data.frame(
  Time = tic_nov[1, 1]@rtime / 60,
  Intensity = tic_nov[1, 1]@intensity,
  Sample = "D. nov \u2640"
)

df_vir <- data.frame(
  Time = tic_vir[1, 1]@rtime / 60,
  Intensity = tic_vir[1, 1]@intensity,
  Sample = "D. vir \u2640"
)

## IS max value
is_max_nov <- df_nov %>%
  filter(Time >= 26.0, Time <= 26.7) %>%
  pull(Intensity) %>%
  max(na.rm = TRUE)

is_max_vir <- df_vir %>%
  filter(Time >= 26.0, Time <= 26.7) %>%
  pull(Intensity) %>%
  max(na.rm = TRUE)

##scale
scale_factor <- is_max_vir / is_max_nov

df_nov <- df_nov %>%
  mutate(Intensity = Intensity * scale_factor)


# Combine the datasets, inverting the second sample's intensity for the mirror effect
df_vir %<>%
  mutate(Intensity = -abs(Intensity))
combined_df <- rbind(df_nov, df_vir)
combined_df %>%
  str()


labels_chromatogram <-
  combined_df %>%
  #mutate(y_position=max(abs(Intensity))) %>%
  mutate(x_position = 0.9*max(Time)) %>%
  group_by(Sample) %>%
  mutate(signs = mean(Intensity)) %>%
  ungroup() %>%
  mutate(y_position = case_when(
    signs > 0 ~ 0.9*max(abs(Intensity)),
    signs < 0 ~ -0.9*max(abs(Intensity)))) %>%
  select(x_position, y_position, Sample) %>%
  unique() %>%
  rename("Time" = "x_position",
         "Intensity" = "y_position")

labels_chromatogram2 <-
  data.frame(
    labels = c("IS", "IS", "9T", ""),
    Time = c(26.431, 26.437, 23.851, 23.822),
    Intensity = c(3455929*scale_factor, -4548634, 6224231*scale_factor, 0)
  )
# combined_df %>%
#   filter(Time >23) %>%
#   filter(Time<24) %>%
#   pull(Intensity) %>%
#   max()
chromatogram <-
combined_df %>%
  mutate(Sample = fct_relevel(Sample, "D. vir \u2640", "D. nov \u2640")) %>%
  arrange(Sample) %>%
ggplot(aes(x = Time, y = Intensity)) +
  geom_line(linewidth = 0.6, aes(color = Sample)) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed") +
  scale_x_continuous(name = "Retention Time (minutes)",
                     limits = c(22, 30),
                     expand = c(0, 0),
                     breaks = seq(22, 30, by = 2)) +
  scale_y_continuous(
    name = "Total Ion Current",
    labels = function(x) abs(x),
    limits = c(min(df_vir$Intensity), -min(df_vir$Intensity))) +
  scale_colour_manual(values = c("D. vir \u2640" = "#082b8b", "D. nov \u2640" = "darkgoldenrod2"), guide = "none") +
  geom_text(data = labels_chromatogram, aes(label = Sample), colour = "black", fontface = "bold") +
  geom_text_repel(data = labels_chromatogram2, aes(label = labels), show.legend = FALSE, box.padding = 0.5, point.padding = 3, min.segment.length = 0, fontface = "bold",  seed = 1218, direction = "y") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11))

chromatogram

full <-
  chromatogram + Z9T_box_light +
  plot_layout(nrow = 2, heights = c(2, 3)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.margin = margin(t=5,b=2,l=5,r=5),
        plot.tag = element_text(size = 12),
        plot.tag.position = c(0.02, 1))
full
ggsave("chromatogram_abundance.pdf",
       plot = full,
       path = graph_path,
       width = 6.5, height = 6.8, units = "in", device = cairo_pdf)


