#### read in libraries ####

library(conflicted)
library(org.Dm.eg.db)
library(tidyverse)
library(openxlsx)
library(AnnotationDbi)
library(AnnotationHub)
library(rtracklayer)
library(patchwork)
library(ggrepel)
conflict_scout()


library(rentrez)
library(DECIPHER)
library(Biostrings)
library(MSA2dist)
library(ggnewscale)

filter<- dplyr::filter
select<- dplyr::select
rename<- dplyr::rename

stat_path <- "../stat_tables/"  
graph_path <- "../all_graphs/"
wd <- "/Users/aagarwal/Library/CloudStorage/OneDrive-SyracuseUniversity/Project/CRE/Dissertation/analysis/KaKs"


#==== ### read in data ====
setwd(wd)

load(file="./Ka_Ks_all.Rdata")


chemosensory<-read.table("./chemosensorylist.txt", sep="\t", header=T) %>%
  distinct()

vir_gtf<-readGFF("./Dvir_AGI_RSII-ME_genomic_Chr.gtf")

gene_location_vir<- vir_gtf %>% dplyr::filter(type == "gene") %>% 
  dplyr::select(seqid, gene_id) %>% 
  rename("Chr"="seqid", "gene"="gene_id") %>% 
  as_tibble()

mapIds(org.Dm.eg.db, keys=chemosensory$Name, column="ENTREZID", keytype="SYMBOL") %>%
enframe(name="symbol",value="mel_entrez") -> mel_entrez_chemosensory


#==== ## processs oma-entrez for each species ====
entrez_OMA_mel<-read.table("./oma-entrez.txt", sep="\t", header=T)%>%
  dplyr::filter(grepl("DROME",OMA))%>%
  separate_wider_delim(Entrez, delim="; ", names_sep="_", too_few="align_start")%>%
  pivot_longer(cols=starts_with("Entrez_"), names_to="Column", values_to= "Entrez", values_drop_na=T)%>%
  dplyr::select(-c(Column))%>%
  rename(c("mel_OMA"="OMA","mel_entrez"="Entrez")) %>%
  unique()

entrez_OMA_vir<-read.table("./oma-entrez.txt", sep="\t", header=T)%>%
  dplyr::filter(grepl("DROVI",OMA))%>%
  separate_wider_delim(Entrez, delim="; ", names_sep="_", too_few="align_start")%>%
  pivot_longer(cols=starts_with("Entrez_"), names_to="Column", values_to= "Entrez", values_drop_na=T)%>%
  dplyr::select(-c(Column))%>%
  rename(c("vir_OMA"="OMA","vir_entrez"="Entrez")) %>%
  unique()

entrez_OMA_nov<-read.table("./oma-entrez.txt", sep="\t", header=T)%>%
  dplyr::filter(grepl("DRONM",OMA))%>%
  separate_wider_delim(Entrez, delim="; ", names_sep="_", too_few="align_start")%>%
  pivot_longer(cols=starts_with("Entrez_"), names_to="Column", values_to= "Entrez", values_drop_na=T)%>%
  dplyr::select(-c(Column))%>%
  rename(c("nov_OMA"="OMA","nov_entrez"="Entrez")) %>%
  unique()

#==== ## read DROSOMA ortho pairs ====
# orthofilter_mel_vir<- ortho%>%
#   dplyr::filter(grepl("DROME", Protein.1)| grepl("DROME", Protein.2) )%>%
#   dplyr::filter(grepl("DROVI", Protein.1)| grepl("DROVI", Protein.2))%>%
#   dplyr::select(Protein.1, Protein.2) %>%
#   rename("mel_OMA"="Protein.1", "vir_OMA"="Protein.2")

# orthofilter_vir_nov<- ortho%>%
#   dplyr::filter(grepl("DRONM", Protein.1)| grepl("DRONM", Protein.2) )%>%
#   dplyr::filter(grepl("DROVI", Protein.1)| grepl("DROVI", Protein.2))%>%
#   dplyr::select(Protein.1, Protein.2) %>%
#   rename("nov_OMA"="Protein.1", "vir_OMA"="Protein.2")



#extra_ortho<- read.csv("./extra_orthologs.csv")
#==== ## combine everything ====

final<- mel_entrez_chemosensory %>%
  left_join(entrez_OMA_mel,by="mel_entrez") %>%
  filter(!is.na(mel_entrez)) %>%
  left_join(orthofilter_mel_vir, by="mel_OMA") %>%
  left_join(orthofilter_vir_nov, by="vir_OMA") %>%
  left_join(entrez_OMA_vir, by="vir_OMA") %>%
  left_join(entrez_OMA_nov, by="nov_OMA") %>%
  select(c(symbol, vir_entrez, nov_entrez)) %>%
  rbind(.,extra_ortho) %>%
  filter(!is.na(nov_entrez)) %>%
  mutate(gene= case_when(
    symbol %in% gene_location_vir$gene ~ symbol,
    TRUE ~ paste0("LOC", vir_entrez)
  )) %>%
  left_join(gene_location_vir, by="gene") %>%
  distinct() %>%
  mutate(keep=case_when(
    grepl("Chr", Chr) ~ 1000,
    .default = 5
  )) %>%
  group_by(symbol) %>%
  slice_max(keep) %>%
  slice_head(n = 1) %>%
  ungroup()%>%
  filter(symbol != "CheB93b")

# repeats<- list %>%
#   group_by(symbol) %>%
#   filter(n() > 1) %>%
#   ungroup()
#   filter(grepl("Chr", Chr))
  
  
final %>% write_tsv(file="/Users/aagarwal/Desktop/chemo_receptor_better.txt")

#==== ##functions =====
vir_list <- setNames(as.list(final$vir_entrez), final$symbol)
nov_list <- setNames(as.list(final$nov_entrez), final$symbol) 

fetch_CDS<-function(gene_id){
  seq_id <- entrez_link(dbfrom="gene", id=gene_id, db="nuccore")
  linked_transripts <- min(seq_id$links$gene_nuccore_refseqrna)
  CDS <- entrez_fetch(db="nuccore", id=linked_transripts, rettype="fasta_cds_na") %>%
    sub(">.*?\\n","",.) %>%
    gsub("[\n]","",.)
  return(CDS)
}


fetching<-function(gene_id){
  vir_id <- vir_list[[gene_id]]
  nov_id <- nov_list[[gene_id]]

  vir_CDS <- c(vir = fetch_CDS(vir_id))
  nov_CDS <- c(nov= fetch_CDS(nov_id))
  CDS<- c(vir_CDS, nov_CDS)
  set<-DNAStringSet(CDS)
  Sys.sleep(1)
  return(set)
}

done<- list.files("./sequences") %>%
  str_remove(.,pattern="_VN_CDS.fasta")

remaining<-final %>%
  filter(!(symbol %in% done)) %>%
  pull(symbol) %>%
  unique()
  
for (gene in remaining){
  p<- fetching(gene)
  print(gene)
  writeXStringSet(p, file=paste0("./sequences/",gene,"_VN_CDS.fasta"))
}

calc_kaks_temp <- function(gene_id){
  
  set<-readDNAStringSet(paste0("./sequences/",gene_id,"_VN_CDS.fasta"))
  alignment<-AlignTranslation(set, verbose=FALSE)

  calc<-suppressMessages(dnastring2kaks(alignment, model="Li"))
  output<- as.numeric(calc$`Ka/Ks`)
  print(gene_id)
  return(output)

}

calc_kaks<-Vectorize(calc_kaks_temp)

kaks_done<- kaks_read %>%
  pull(symbol)

ka_ks<- final %>%
  filter(!(symbol %in% kaks_done)) %>%
  select(c(symbol, Chr)) %>%
  distinct() %>%
  mutate(kaks=calc_kaks(symbol)) %>%
  rbind(kaks_read)


ka_ks%>%
  filter(Chr == "Chr_X") %>%
  arrange(desc(kaks)) %>%
  mutate(
    across(c(kaks), ~ round(.x, 3))
  ) %>%
  write_csv(., file = paste0(stat_path, "KaKs_Xchromosome.csv"))


ka_ks %>%
  filter(!is.na(Chr)) %>%
  group_by(Chr) %>%
  summarise(
    avg = mean(kaks),
    sd = sd(kaks),
    n = n(),
    se = sd/sqrt(n)
  ) 

mean_kaks <- ka_ks %>%
  pull(kaks) %>%
  mean()

df_labeled <- 
  ka_ks %>%
  group_by(Chr) %>%
  mutate(
    q1 = quantile(kaks, 0.25, na.rm = TRUE),
    q3 = quantile(kaks, 0.75, na.rm = TRUE),
    iqr = IQR(kaks, na.rm = TRUE),
    is_outlier = kaks < (q1 - 1.5 * iqr) | kaks > (q3 + 1.5 * iqr),
    outlier_label = ifelse(is_outlier, symbol, NA_character_)
  ) %>%
  ungroup()

ggplot(df_labeled, aes(x = team, y = points)) +
  geom_boxplot() +
  geom_text(aes(label = outlier_label), na.rm = TRUE, hjust = -0.3)



df_labeled %>%
  filter(!is.na(Chr)) %>%
  filter(symbol != "Phk-3") %>%
  ggplot(aes(x = Chr, y = kaks)) +
  geom_boxplot(outliers = FALSE) +
  geom_text(aes(label = outlier_label), na.rm = TRUE, hjust = -0.3) +
  geom_point(position = position_jitter(), alpha=0.8) +
  geom_hline(aes(yintercept = mean_kaks), colour="red") +
  theme_bw()



####structural

