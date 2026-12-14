###libraries ####
## Create a vector of the required packages for this analysis
req_packages <- c("AnnotationDbi", "AnnotationHub", "clusterProfiler", "pheatmap",
                  "edgeR", "ggplot2", "ggpubr", "ggrepel", "Glimma", "RColorBrewer",
                  "RUVSeq", "stringr", "tidyverse", "viridis", "ggpubr", "cowplot",
                  "GO.db", "jsonlite", "tidyjson", "rtracklayer", "conflicted", "patchwork")

## load the packages, quietly
invisible(suppressWarnings(suppressMessages(
  lapply(req_packages, require, character.only = TRUE)
)))

## set wd #####
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/foreleg_RNASeq/"
setwd(wd)
 ## read in df ####
qlf_plot <- readRDS("qlf_df.RDS")

facet_order= c("all genes", 
               "autosomal chemosensory genes", 
               "genes on the X chromosome", 
               "chemosensory genes on the X chromosome")

## faceted plot old ####
qlf_plot_order<-
  qlf_plot %>% 
  mutate(FDR=-log10(PValue)) %>%
  mutate(facet=fct_relevel(facet, facet_order)) %>%
  mutate(plot="yes") %>%
  arrange(facet)

xmin <- min(qlf_plot_order$logFC)
xmax <- max(qlf_plot_order$logFC)
ymin <- min(qlf_plot_order$FDR)
ymax <- max(qlf_plot_order$FDR) +1.5

facets_dummy<- data.frame(facet=facet_order, logFC=0)
dummy_data<- data.frame(logFC= 0, PValue= seq(ymin, ymax, length.out=20)) %>%
  mutate(PValue= 10^-PValue) %>%
  left_join(facets_dummy, by="logFC") %>%
  mutate(significant="yes")  %>%
  mutate(gene="yes") %>%
  mutate(plot="no") %>%
  bind_rows(qlf_plot_order)

volcano_labels<- data.frame(labels=c("upregulated in", "upregulated in"),
                            x_position=c(xmin,xmax),
                            justif=c(0,1),
                            species=c("D. novamexicana","D. virilis"),
                            join=1) %>%
  mutate(significant="yes") 


VP_theme <-
  list(
    facet_wrap(~facet),
    xlim(xmin, xmax),
    ylim(ymin, ymax),
    geom_text(data=volcano_labels, 
              aes(label=labels, x=x_position, y=ymax, hjust=justif), fontface="bold", size=3, colour="black"),
    geom_text(data=volcano_labels, 
              aes(label=species, x=x_position, y=ymax-0.8, hjust=justif), fontface="bold.italic", size=3, colour="black"),
    #geom_point(data= dummy_data, aes(x=x, y=y), alpha=0.3),
    #geom_text_repel(data = dummy_data, aes(x = x, y = y, label = label), force = 2, alpha=0.8),
    geom_vline(xintercept = 0, linetype = "dashed", alpha=0.9),
    theme(panel.border = element_blank(),
          legend.position = "none",
          axis.title = element_text(size = 12),
          strip.text = element_text(size = 11),
          axis.text = element_text(size = 11),
          strip.background = element_rect(fill = "grey90")))

plot_a<- 
  qlf_plot_order %>%
  filter(facet == "all genes") %>%
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen")) +
  VP_theme

plot_b<-
  qlf_plot_order %>%
  filter(facet=="autosomal chemosensory genes") %>%
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  geom_point(data= dplyr::filter(dummy_data, 
                                 facet=="autosomal chemosensory genes", significant =="yes"), alpha=0)+
  geom_text_repel(data = dplyr::filter(dummy_data, 
                                       facet=="autosomal chemosensory genes", significant =="yes"), aes(label = gene, colour=significant, alpha=plot), 
                  show.legend = FALSE, max.overlaps=Inf, point.padding=0.001, min.segment.length=0.05,
                  fontface = "bold", seed=072197,  box.padding = 0.2, size=3.5, max.time=5) +
  scale_alpha_manual(values=c(0,1))+
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen"))+
  VP_theme

plot_c<-
  qlf_plot_order %>%
  filter(facet=="genes on the X chromosome") %>%
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen"))+
  VP_theme

plot_d<-
  qlf_plot_order %>%
  filter(facet=="chemosensory genes on the X chromosome") %>%
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  geom_text_repel(data = dplyr::filter(qlf_plot_order, 
                                       facet=="chemosensory genes on the X chromosome"), aes(label = gene, colour=significant), 
                  show.legend = FALSE, max.overlaps=Inf, point.padding=0.001, min.segment.length=0.05,
                  fontface = "bold", seed=123,  box.padding = 0.2, size=3.5, max.time=5) +
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen"))+
  VP_theme


plot <- plot_a+ plot_b +plot_c + plot_d + 
  plot_layout(ncol=2, nrow=2,
              axes="collect")


plot %>% ggsave("facetedVP.pdf", ., 
                path = "./", 
                units = "in", 
                width = 7.5, height = 7.5)

## only X chemosensory genes ####
plot_onlyX<-
  qlf_plot_order %>%
  filter(facet=="chemosensory genes on the X chromosome") %>%
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  geom_text_repel(data = dplyr::filter(qlf_plot_order, 
                                       facet=="chemosensory genes on the X chromosome"), aes(label = gene, colour=significant), 
                  show.legend = FALSE, max.overlaps=Inf, point.padding=0.001, min.segment.length=0.05,
                  fontface = "bold", seed=123,  box.padding = 0.2, size=3.5, max.time=5) +
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen"))+
    geom_text(data=volcano_labels, 
              aes(label=labels, x=x_position, y=ymax, hjust=justif), fontface="bold", size=4, colour="black")+
    geom_text(data=volcano_labels, 
              aes(label=species, x=x_position, y=ymax-0.8, hjust=justif), fontface="bold.italic", size=4, colour="black")+
    geom_vline(xintercept = 0, linetype = "dashed", alpha=0.90)+
    theme(panel.border = element_blank(),
          legend.position = "none",
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 11))

plot_onlyX

plot_onlyX %>% ggsave("VP_onlyX.pdf", ., 
                path = "./", 
                units = "in", 
                width = 7.5, height = 7.5)

## chemosensory genes by family ####
qlf_normal<- qlf_plot %>% filter(facet == "all genes") %>% select(-facet)

qlf_normal %>%  
  ggplot(aes(x = logFC, y = -log10(PValue), colour = significant)) +
  geom_point(size=1) +
  theme_bw() +
  scale_color_manual(name="label", 
                     labels=c("no","yes"), 
                     values = c("grey", "darkgreen"))+
  geom_text(data=volcano_labels, 
            aes(label=labels, x=x_position, y=ymax, hjust=justif), fontface="bold", size=4, colour="black")+
  geom_text(data=volcano_labels, 
            aes(label=species, x=x_position, y=ymax-0.8, hjust=justif), fontface="bold.italic", size=4, colour="black")+
  geom_vline(xintercept = 0, linetype = "dashed", alpha=0.90)+
  facet()
  theme(panel.border = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 11))
  