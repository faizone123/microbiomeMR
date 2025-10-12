######GO for the Broadly regulating genes 
###transverse
.libPaths("/data/slurm/wanghc/R_1/4.2")
library(data.table)
library(dplyr)
library(clusterProfiler)
MR_file_text_Transverse <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR", sep = 
"\t")%>% select(Bacteria = outcome, Gene= gene_name)

Background_Transverse <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/Colon_Transerve.eQTL__expo/Transverse.expo.gene.tx
t", sep = "\t", header = TRUE)

gene_counts_Transverse <- MR_file_text_Transverse %>%
            group_by(Gene) %>%
            summarise(microbiota_count = n_distinct(Bacteria)) %>%
            filter(microbiota_count >= 10) %>%
            arrange(desc(microbiota_count))

          df_gene_filtered <- MR_file_text_Transverse %>%
            filter(Gene %in% gene_counts_Transverse$Gene) %>%
            left_join(gene_counts_Transverse, by = "Gene") %>%
            arrange(desc(microbiota_count), Gene)
          final_df_Transverse<- df_gene_filtered %>% dplyr::select(Bacteria, Gene)%>%
            distinct()

     enrich.go <- enrichGO(gene = final_df_Transverse$Gene,  #list fot enrichment
                                OrgDb = 'org.Hs.eg.db',  #gene database
                                keyType = 'SYMBOL',
                                ont = 'BP',  #GO Ontology，                           
                                universe = Background_Transverse$gene_name,
                                pvalueCutoff = 1,  # p value（1 for outputting all）
                                qvalueCutoff = 1,  #q value（1 for outputting all）
                           write.table(enrich.go, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Transverse.go.txt")), quote = FALSE, sep = "\t", r
ow.names = FALSE)
          enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)


        
          calculate_overlap <- function(genes1, genes2) {
            # Split the geneID strings into vectors of individual gene IDs
            genes1 <- unlist(strsplit(genes1, "/"))
            genes2 <- unlist(strsplit(genes2, "/"))

            # Calculate the number of overlapping genes
            overlap <- length(intersect(genes1, genes2))

            # Determine the smaller number of genes between the two sets
            min_genes <- min(length(genes1), length(genes2))

            # Calculate the overlap percentage
            overlap_percentage <- (overlap / min_genes) * 100

            return(overlap_percentage)
          }

          rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

          for (i in 2:nrow(enrich.go.cutoff)) {
            for (j in 1:(i - 1)) {
              if (rows_to_keep[j]) {
                overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                if (overlap_percentage > 50) {
                  if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                    rows_to_keep[j] <- FALSE
                  } else {
                    rows_to_keep[i] <- FALSE
                  }
                  break
                }
              }
            }
          }

          filtered_df <-enrich.go.cutoff[rows_to_keep, ]
          write.table(filtered_df, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Transverse.MR.go.filtered.txt")), quote = FALSE
, sep = "\t", row.names = FALSE)
###sigmoid
MR_file_text_Sigmoid <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.loo.MR", sep = "\t")%
>% select(Bacteria = outcome, Gene= gene_name)


Background_Sigmoid <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/Colon_Sigmoid.eQTL__expo/Sigmoid.expo.gene.txt", sep 
= "\t", header = TRUE)
  gene_counts_Sigmoid <- MR_file_text_Sigmoid %>%
            group_by(Gene) %>%
            summarise(microbiota_count = n_distinct(Bacteria)) %>%
            filter(microbiota_count >= 10) %>%
            arrange(desc(microbiota_count))

          df_gene_filtered <- MR_file_text_Sigmoid %>%
            filter(Gene %in% gene_counts_Sigmoid$Gene) %>%
            left_join(gene_counts_Sigmoid, by = "Gene") %>%
            arrange(desc(microbiota_count), Gene)
          final_df_Sigmoid <- df_gene_filtered %>% dplyr::select(Bacteria, Gene)%>%
            distinct()

     enrich.go <- enrichGO(gene = final_df_Sigmoid$Gene,  #list fot enrichment
                                OrgDb = 'org.Hs.eg.db',  #gene database
                                keyType = 'SYMBOL',
                                ont = 'BP',  #GO Ontology，
                                universe = Background_Sigmoid$gene_name,
                                pvalueCutoff = 1,  # p value（1 for outputting all）
                                qvalueCutoff = 1,  #q value（1 for outputting all）
                           readable = FALSE)
          write.table(enrich.go, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Sigmoid.go.txt")), quote = FALSE, sep = "\t", row.
names = FALSE)
          enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)


         # enrich.go.cutoff <- as.data.frame(enrich.go.cutoff)  View(enrich.go)
          calculate_overlap <- function(genes1, genes2) {
            # Split the geneID strings into vectors of individual gene IDs
            genes1 <- unlist(strsplit(genes1, "/"))
            genes2 <- unlist(strsplit(genes2, "/"))

            # Calculate the number of overlapping genes
            overlap <- length(intersect(genes1, genes2))

            # Determine the smaller number of genes between the two sets
            min_genes <- min(length(genes1), length(genes2))

            # Calculate the overlap percentage
            overlap_percentage <- (overlap / min_genes) * 100

            return(overlap_percentage)
          }

          rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

          for (i in 2:nrow(enrich.go.cutoff)) {
            for (j in 1:(i - 1)) {
              if (rows_to_keep[j]) {
                overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                 if (overlap_percentage > 50) {
                  if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                    rows_to_keep[j] <- FALSE
                  } else {
                    rows_to_keep[i] <- FALSE
                  }
                  break
                }
              }
            }
          }

          filtered_df <-enrich.go.cutoff[rows_to_keep, ]
          write.table(filtered_df, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Sigmoid.go.filtered.txt")), quote = FALSE, sep =
 "\t", row.names = FALSE)
 ###Ileum
MR_file_text_Ileum <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR", sep = "\t")%>% select(Bacteria = outcome, Gene= gene_name)


Background_Ileum <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/small_Intestine_Ileum-microbiome/eQTL-microbiome/Ileum_expo/Ileum.expo.gene.txt", sep = "\t", header = TRUE)

 gene_counts_Ileum <- MR_file_text_Ileum %>%
            group_by(Gene) %>%
            summarise(microbiota_count = n_distinct(Bacteria)) %>%
            filter(microbiota_count >= 10) %>%
            arrange(desc(microbiota_count))

          df_gene_filtered <- MR_file_text_Ileum %>%
            filter(Gene %in% gene_counts_Ileum$Gene) %>%
            left_join(gene_counts_Ileum, by = "Gene") %>%
            arrange(desc(microbiota_count), Gene)
          final_df_Ileum <- df_gene_filtered %>% dplyr::select(Bacteria, Gene)%>%
            distinct()

    enrich.go <- enrichGO(gene = final_df_Ileum$Gene,  #list fot enrichment
                                OrgDb = 'org.Hs.eg.db',  #gene database
                                keyType = 'SYMBOL',
                                ont = 'BP',  #GO Ontology， BP、MF、CC
                                universe = Background_Ileum$gene_name,
                                pvalueCutoff = 1,  # p value（1 for outputting all）
                                qvalueCutoff = 1,  #q value（1 for outputting all）
                          readable = FALSE)
          write.table(enrich.go, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Ileum.go.txt")), quote = FALSE, sep = "\t", row.na
mes = FALSE)
          enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)


         # enrich.go.cutoff <- as.data.frame(enrich.go.cutoff)  View(enrich.go)
          calculate_overlap <- function(genes1, genes2) {
            # Split the geneID strings into vectors of individual gene IDs
            genes1 <- unlist(strsplit(genes1, "/"))
            genes2 <- unlist(strsplit(genes2, "/"))

            # Calculate the number of overlapping genes
            overlap <- length(intersect(genes1, genes2))

            # Determine the smaller number of genes between the two sets
            min_genes <- min(length(genes1), length(genes2))

            # Calculate the overlap percentage
            overlap_percentage <- (overlap / min_genes) * 100

            return(overlap_percentage)
          }

          rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

          for (i in 2:nrow(enrich.go.cutoff)) {
            for (j in 1:(i - 1)) {
              if (rows_to_keep[j]) {
                overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                if (overlap_percentage > 50) {
                  if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                    rows_to_keep[j] <- FALSE
                  } else {
                    rows_to_keep[i] <- FALSE
                  }
                  break
                }
              }
            }
          }

          filtered_df <-enrich.go.cutoff[rows_to_keep, ]
          write.table(filtered_df, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/broadly_regulated_GO/","Ileum.go.filtered.txt")), quote = FALSE, sep = "
\t", row.names = FALSE)
######GO for the gene-microbiome regulation 
###transverse
 MR_file_text_Transverse <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.MR",
 sep = "\t")%>% select(Bacteria = outcome, Gene= gene_name)

Background_Transverse <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/Colon_Transerve.eQTL__expo/Transverse.expo.gene.tx
t", sep = "\t", header = TRUE)

samples <-  fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/genus.txt",sep = "\t", header = FALSE)
           #view(samples)         
           

for (i in 1:nrow(samples)) {
           microbiome_name <- samples$V1[i]
           # Get all genes related to the current strain
           related_genes <- MR_file_text_Transverse %>%
             filter(Bacteria == microbiome_name) %>%   # Filter by strain
             pull(Gene)

           enrich.go <- enrichGO(gene = related_genes,  #list fot enrichment
                                 OrgDb = 'org.Hs.eg.db',  #gene database
                                 keyType = 'SYMBOL',
                                 ont = 'ALL',  #GO Ontology， BP、MF、CC
                                 universe = Background_Transverse$gene_name,
                                 pvalueCutoff = 1,  # p value（1 for outputting all）
                                 qvalueCutoff = 1,  #q value（1 for outputting all）
                                 readable = FALSE)
  write.table(enrich.go, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Transverse/",microbiome_name,".go.txt")), quot
e = FALSE, sep = "\t", row.names = FALSE)
           enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- enrich.go %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- as.data.frame(enrich.go.cutoff)
           calculate_overlap <- function(genes1, genes2) {
             # Split the geneID strings into vectors of individual gene IDs
             genes1 <- unlist(strsplit(genes1, "/"))
             genes2 <- unlist(strsplit(genes2, "/"))

             # Calculate the number of overlapping genes
             overlap <- length(intersect(genes1, genes2))

             # Determine the smaller number of genes between the two sets
             min_genes <- min(length(genes1), length(genes2))

             # Calculate the overlap percentage
             overlap_percentage <- (overlap / min_genes) * 100

             return(overlap_percentage)
           }

           rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

           for (i in 2:nrow(enrich.go.cutoff)) {
             for (j in 1:(i - 1)) {
               if (rows_to_keep[j]) {
                 overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                 if (overlap_percentage > 50) {
                   if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                     rows_to_keep[j] <- FALSE
                   } else {
                     rows_to_keep[i] <- FALSE
                   }
                   break
                 }
               }
             }
           }

           filtered_df <-enrich.go.cutoff[rows_to_keep, ]
           write.table(filtered_df, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Transverse/",microbiome_name,".go.filtered.t
xt")), quote = FALSE, sep = "\t", row.names = FALSE)
  ###sigmoid 
  MR_file_text_Sigmoid <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.MR", sep = "\t")%>% select(Bacteria = outcome, Gene= gene_name)
           Background_Sigmoid <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/Colon_Sigmoid.eQTL__expo/Sigmoid.expo.gene.txt", sep = "\t", header = TRUE)
           
samples <-  fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/genus.txt",sep = "\t", header = FALSE)
           #view(samples)         
           

for (i in 1:nrow(samples)) {
           microbiome_name <- samples$V1[i]
           # Get all genes related to the current strain
           related_genes <- MR_file_text_Sigmoid %>%
             filter(Bacteria == microbiome_name) %>%   # Filter by strain
             pull(Gene)

           enrich.go <- enrichGO(gene = related_genes,  #list fot enrichment
                                 OrgDb = 'org.Hs.eg.db',  #gene database
                                 keyType = 'SYMBOL',
                                 ont = 'ALL',  #GO Ontology， BP、MF、CC
                                 universe = Background_Sigmoid$gene_name,
                                 pvalueCutoff = 1,  # p value（1 for outputting all）
                                 qvalueCutoff = 1,  #q value（1 for outputting all）
                                 readable = FALSE)
  write.table(enrich.go, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Sigmoid/",microbiome_name,".go.txt")), quote =
 FALSE, sep = "\t", row.names = FALSE)
           enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- enrich.go %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- as.data.frame(enrich.go.cutoff)
           calculate_overlap <- function(genes1, genes2) {
             # Split the geneID strings into vectors of individual gene IDs
             genes1 <- unlist(strsplit(genes1, "/"))
             genes2 <- unlist(strsplit(genes2, "/"))

             # Calculate the number of overlapping genes
             overlap <- length(intersect(genes1, genes2))

             # Determine the smaller number of genes between the two sets
             min_genes <- min(length(genes1), length(genes2))

             # Calculate the overlap percentage
             overlap_percentage <- (overlap / min_genes) * 100

             return(overlap_percentage)
           }

           rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

           for (i in 2:nrow(enrich.go.cutoff)) {
             for (j in 1:(i - 1)) {
               if (rows_to_keep[j]) {
                 overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                 if (overlap_percentage > 50) {
                   if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                     rows_to_keep[j] <- FALSE
                   } else {
                     rows_to_keep[i] <- FALSE
                   }
                   break
                 }
               }
             }
           }

           filtered_df <-enrich.go.cutoff[rows_to_keep, ]
           write.table(filtered_df, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Sigmoid/",microbiome_name,".go.filtered.txt"
)), quote = FALSE, sep = "\t", row.names = FALSE)
  ###ileum
  MR_file_text_Ileum <-fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.MR", sep = "\t")%>% selec
t(Bacteria = outcome, Gene= gene_name)
           Background_Ileum <- fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/small_Intestine_Ileum-microbiome/eQTL-microbiome/Ileum_expo/Ileum.expo.gene.t
xt", sep = "\t", header = TRUE)
           
         
samples <-  fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/genus.txt",sep = "\t", header = FALSE)
           #view(samples)         
           

for (i in 1:nrow(samples)) {
           microbiome_name <- samples$V1[i]
           # Get all genes related to the current strain
           related_genes <- MR_file_text_Ileum %>%
             filter(Bacteria == microbiome_name) %>%   # Filter by strain
             pull(Gene)

           enrich.go <- enrichGO(gene = related_genes,  #list fot enrichment
                                 OrgDb = 'org.Hs.eg.db',  #gene database
                                 keyType = 'SYMBOL',
                                 ont = 'ALL',  #GO Ontology， BP、MF、CC
                                 universe = Background_Ileum$gene_name,
                                 pvalueCutoff = 1,  # p value（1 for outputting all）
                                 qvalueCutoff = 1,  #q value（1 for outputting all）
                                 readable = FALSE)
  write.table(enrich.go, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Ileum/",microbiome_name,".go.txt")), quote = F
ALSE, sep = "\t", row.names = FALSE)
           enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- enrich.go %>% filter(pvalue< 0.05)

           enrich.go.cutoff <- as.data.frame(enrich.go.cutoff)
           calculate_overlap <- function(genes1, genes2) {
             # Split the geneID strings into vectors of individual gene IDs
             genes1 <- unlist(strsplit(genes1, "/"))
             genes2 <- unlist(strsplit(genes2, "/"))

             # Calculate the number of overlapping genes
             overlap <- length(intersect(genes1, genes2))

             # Determine the smaller number of genes between the two sets
             min_genes <- min(length(genes1), length(genes2))

             # Calculate the overlap percentage
             overlap_percentage <- (overlap / min_genes) * 100

             return(overlap_percentage)
           }

           rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

           for (i in 2:nrow(enrich.go.cutoff)) {
             for (j in 1:(i - 1)) {
               if (rows_to_keep[j]) {
                 overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                 if (overlap_percentage > 50) {
                   if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
                     rows_to_keep[j] <- FALSE
                   } else {
                     rows_to_keep[i] <- FALSE
                   }
                   break
                 }
               }
             }
           }

           filtered_df <-enrich.go.cutoff[rows_to_keep, ]
           write.table(filtered_df, file = print(paste0("//data/slurm/wanghc/microbiome_QTL/GO_result/specifically_regulated_GO/Ileum/",microbiome_name,".go.filtered.txt"))
, quote = FALSE, sep = "\t", row.names = FALSE)
  ######GO for the different categories
  logical_mask <- (transposed_matrix > 0) & (significance_matrix_1 %in% c("*", "**", "***"))

result <- which(logical_mask, arr.ind = TRUE)

summary_df <- data.frame(
  Column = colnames(transposed_matrix)[result[, "col"]],
  Row = rownames(significance_matrix_1)[result[, "row"]]
)



#######save the genes
for (h in 1:nrow(summary_df)) {
  
  
  
  microbiome_name <- summary_df$Column[h]
  category_name <- summary_df$Row[h]
  
  # Step 3: Find matching rows in the second file
  matching_rows <- combined_data[combined_data$microbiome == microbiome_name & combined_data$character == category_name, ]
  
  # Step 4: Extract the gene names (second column in the matching rows)
  matched_gene <- matching_rows$gene
  matched_gene <- as.data.frame(matched_gene)
  #View(matched_gene)
  write.table(matched_gene, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_GO/",microbiome_name,"-",category_name,".txt")), quote = FALSE, sep = "\t", row.names = FALSE,col.names = F)
}


Background<- fread(file="/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_GO/Background.txt", sep = "\t", header = FALSE)%>%select(V2)%>%unique()

for (h in 1:nrow(summary_df)) {
  
  

microbiome_name <- summary_df$Column[h]
category_name <- summary_df$Row[h]

# Step 3: Find matching rows in the second file
matching_rows <- combined_data[combined_data$microbiome == microbiome_name & combined_data$character == category_name, ]

# Step 4: Extract the gene names (second column in the matching rows)
matched_gene <- matching_rows$gene

#view(matching_rows)


#Background<- fread(file="/data/slurm/wanghc/microbiome_QTL/KEGG_and_GO_analysis/specific_regulate/Tissue-specific/Background.txt", sep = "\t", header = FALSE)
#View(Background)
#Background_1 <- Background$V2%>%unique()


#shared_three_2 <- shared_three_1$V2%>%unique()
enrich.go <- enrichGO(gene = matched_gene,  #list fot enrichment    
                      OrgDb = 'org.Hs.eg.db',  #gene database
                      keyType = 'SYMBOL',  
                      ont = 'ALL',  #GO Ontology,
                      universe = Background,
                      pvalueCutoff = 1,  # p value（1 for outputting all）
                      qvalueCutoff = 1,  #q value（1 for outputting all）
                      readable = FALSE)
write.table(enrich.go, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_GO/Tissue_specific_GO/",microbiome_name,"-",category_name,".go.txt")), quote = FALSE, sep = "\t", row.names = FALSE)
enrich.go.cutoff <- enrich.go %>% as.data.frame() %>% filter(pvalue< 0.05)

calculate_overlap <- function(genes1, genes2) {
  # Split the geneID strings into vectors of individual gene IDs
  genes1 <- unlist(strsplit(genes1, "/"))
  genes2 <- unlist(strsplit(genes2, "/"))
  
  # Calculate the number of overlapping genes
  overlap <- length(intersect(genes1, genes2))
  
  # Determine the smaller number of genes between the two sets
  min_genes <- min(length(genes1), length(genes2))
  
  # Calculate the overlap percentage
  overlap_percentage <- (overlap / min_genes) * 100
  
  return(overlap_percentage)
}

rows_to_keep <- rep(TRUE, nrow(enrich.go.cutoff))

for (i in 2:nrow(enrich.go.cutoff)) {
  for (j in 1:(i - 1)) {
    if (rows_to_keep[j]) {
      overlap_percentage <- calculate_overlap(enrich.go.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
      if (overlap_percentage > 50) {
        if (enrich.go.cutoff$pvalue[i] < enrich.go.cutoff$pvalue[j]) {
          rows_to_keep[j] <- FALSE
        } else {
          rows_to_keep[i] <- FALSE
        }
        break
      }
    }
  }
}

filtered_df <-enrich.go.cutoff[rows_to_keep, ]
write.table(filtered_df, file = print(paste0("/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_GO/Tissue_specific_GO/",microbiome_name,"-",category_name,".go.cutoff.txt")), quote = FALSE, sep = "\t", row.names = FALSE)

}
#######DO analysis 
library(clusterProfiler)
library(DOSE)
library(enrichplot)

library(org.Hs.eg.db)
output="/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_DO/new_version/"
enrichgene <- fread(file="/data/slurm/wanghc/microbiome_QTL/classification_result/classification_file_MR/t_and_s.1.txt", sep = "\t", header = F)

BACKGROUND <- fread(file="/data/slurm/wanghc/microbiome_QTL/GO_result/Tissue_specific_GO/Background.txt", sep = "\t", header = F)

#BACKGROUND<-  fread(file="/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/eQTL-microbiome/Colon_Transerve.eQTL__expo/Transverse.expo.gene.txt", sep = 
"\t", header = F)


background1=bitr(BACKGROUND$V2,fromType='SYMBOL',toType='ENTREZID',OrgDb=org.Hs.eg.db)
background2=background1$ENTREZID

geneid <- bitr(enrichgene$V2,fromType='SYMBOL',toType='ENTREZID',OrgDb=org.Hs.eg.db)# convert the geneid to the ENTREZID format
gene <- geneid$ENTREZID

result=enrichDO(gene=gene,
                ont="DO",
                pAdjustMethod = "fdr",
                universe=background2,
                readable=TRUE,
                minGSSize =5,
                pvalueCutoff = 1,  
                qvalueCutoff = 1
                )

res <- setReadable(result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
res <- data.frame(res)
# enrich.go <- enrich.go %>% as.data.frame()
write.table(res, file =  print(paste0(output,"t_and_s.DO.txt")), quote = FALSE, sep = "\t", row.names = FALSE)

res.cutoff <- res %>% as.data.frame() %>% filter(pvalue < 0.05) 
calculate_overlap <- function(genes1, genes2) {
             # Split the geneID strings into vectors of individual gene IDs
             genes1 <- unlist(strsplit(genes1, "/"))
             genes2 <- unlist(strsplit(genes2, "/"))

             # Calculate the number of overlapping genes
             overlap <- length(intersect(genes1, genes2))

             # Determine the smaller number of genes between the two sets
             min_genes <- min(length(genes1), length(genes2))

             # Calculate the overlap percentage
             overlap_percentage <- (overlap / min_genes) * 100

             return(overlap_percentage)
           }

           rows_to_keep <- rep(TRUE, nrow(res.cutoff))

           for (i in 2:nrow(res.go.cutoff)) {
             for (j in 1:(i - 1)) {
               if (rows_to_keep[j]) {
                 overlap_percentage <- calculate_overlap(res.cutoff$geneID[j], enrich.go.cutoff$geneID[i])
                 if (overlap_percentage > 50) {
                   if (res.cutoff$pvalue[i] < res.cutoff$pvalue[j]) {
                     rows_to_keep[j] <- FALSE
                   } else {
                     rows_to_keep[i] <- FALSE
                   }
                   break
                 }
               }
             }
           }

           filtered_df <-res.cutoff[rows_to_keep, ]
  
write.table( filtered_df, file =  print(paste0(output,"t_and_s.DO.cutoff.txt")), quote = FALSE, sep = "\t", row.names = FALSE)


