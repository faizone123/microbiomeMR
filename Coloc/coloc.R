
#####Coloc for the gene-to-microbiome regulation

library(data.table)
library(dplyr)
library(ieugwasr)
library(plinkbinr)
library(foreach)
library(doParallel)
library(coloc)
library(tidyverse)
for (j in 1:22) {
Phe1_dat <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_microbiome_gut/Micorbiome_eQTL/Micorbiome_Transverse/Transverse/chr", j, ".2.txt")
maf <- fread(file=print(paste0("/data/slurm/wanghc/b_file/EUR/",j,".frq")), sep = "\t", header = FALSE) %>% dplyr::select(SNP = V2, MAF = V5)
maf <- data.frame(maf)


Phe1_dat_test <- fread(file=Phe1_dat, sep = "\t", header = FALSE, col.names = c("Phenotype",    "SNP","beta","pval","se","MAF", "samplesize",   "effect_allele","other_allele")) %>%
 mutate(varbeta = se*se)
  for (h in 1:nrow(samples)) {
    bacteria <- samples$V1[h]
    Phe2_dat <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/",bacteria,"/",bacteria,"_chr", j, ".1.txt")

chr_file <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Transverse-microbiome_genus/","Transverse_eQTL-",bacteria,"/Transverse_eQTL-",bacteria,".chr",j,".MR
")
    Phe2_dat_test <- fread(file=Phe2_dat, sep = "\t", header = FALSE, col.names = c("Phenotype", "SNP", "beta", "effect_allele", "other_allele", "pval", "se","samplesize")) %>%
  inner_join(y = maf, by = "SNP") %>%
  mutate(varbeta = se*se)
Phe2_dat_test <- data.frame(Phe2_dat_test)
coloc_pairs <- fread(file=chr_file, sep = "\t", header = TRUE) %>% dplyr::select(exposure, outcome)
coloc_pairs <- data.frame(coloc_pairs)

  
coloc_abf <- function(i){
  Phe1_coloc_dat <- Phe1_dat_test %>% filter(Phenotype == coloc_pairs[i,'exposure'])
  Phe2_coloc_dat <- Phe2_dat_test %>% filter(Phenotype == coloc_pairs[i,'outcome'])
  coloc_dat <- inner_join(Phe1_coloc_dat, Phe2_coloc_dat, by = "SNP", suffix = c("_eQTL", "_bac"))

  if (nrow(coloc_dat) == 0) {return(NULL)
  }

   coloc_dat <- coloc_dat[
    (coloc_dat$effect_allele_eQTL == coloc_dat$effect_allele_bac |
       coloc_dat$effect_allele_eQTL == coloc_dat$other_allele_bac) &
      (coloc_dat$other_allele_eQTL == coloc_dat$effect_allele_bac |
         coloc_dat$other_allele_eQTL == coloc_dat$other_allele_bac),]


   if (nrow(coloc_dat) == 0) { return(NULL)
   }




  coloc_res <- coloc.abf(dataset1 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_eQTL, varbeta = coloc_dat$varbeta_eQTL,
                                         MAF = coloc_dat$MAF_eQTL, N =coloc_dat$samplesize_eQTL , type = "quant"),
                         dataset2 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_bac, varbeta = coloc_dat$varbeta_bac,
                                         MAF = coloc_dat$MAF_bac, N = coloc_dat$samplesize_bac, type = "quant"))


  coloc_results_file <- paste0("/data/slurm/wanghc/microbiome_QTL/Coloc_gut_microbiome/Coloc_Transverse_eQTL-Microbiome_genus/","Coloc_Transverse_eQTL-",bacteria, "/coloc.r
esults/", coloc_pairs[i,'exposure'], "-", coloc_pairs[i,'outcome'], ".coloc.results")
  coloc_results <- coloc_res$results %>% rename(SNP = snp) %>% arrange(desc(SNP.PP.H4))
   write.table(coloc_results, file = coloc_results_file, quote = FALSE, sep = "\t", row.names = FALSE)
  coloc_combine_res <- data.frame(exposure = coloc_pairs[i,'exposure'], outcome = coloc_pairs[i,'outcome'],
                                  lead_SNP = coloc_results[1,"SNP"], t(as.data.frame(coloc_res$summary)))
  return(coloc_combine_res)
}


cl <- makeCluster(8)
registerDoParallel(cl)
clusterEvalQ(cl, .libPaths("/data/slurm/wanghc/R"))

res <- foreach(i = 1:nrow(coloc_pairs), .combine = rbind, .packages = c("tidyverse", "coloc"), .errorhandling = "pass") %dopar% {
  coloc_abf(i)
}
write.table(res, file =  print(paste0("/data/slurm/wanghc/microbiome_QTL/Coloc_gut_microbiome/Coloc_Transverse_eQTL-Microbiome_genus/","Coloc_Transverse_eQTL-", bacteria, "
/","Coloc_Transverse_eQTL-", bacteria,".chr",j,".coloc")), quote = FALSE, sep = "\t", row.names = FALSE)

stopImplicitCluster()
stopCluster(cl)}}




#######Colocalizaiton analysis for the microbiome-to-gene expression regulation

library(data.table)
library(dplyr)
library(ieugwasr)
library(plinkbinr)
library(foreach)
library(doParallel)
library(coloc)
library(tidyverse)
args <- commandArgs(T)
samples <- args[1]

Chr <- args[2]


maf <- fread(file=print(paste0("/dell/wanghc/b_file/EUR/",Chr,".frq")), sep = "\t", header = FALSE) %>% dplyr::select(SNP = V2, MAF = V5)
maf <- data.frame(maf)


Phe1_dat <- paste0("/dell/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/",samples,"/",samples,"_", Chr, ".1.txt.gz")

Phe1_dat_test <- fread(file=Phe1_dat, sep = "\t", header = FALSE, col.names = c("Phenotype", "SNP", "beta", "effect_allele", "other_allele", "pval", "se","samplesize")) %>%
  inner_join(y = maf, by = "SNP") %>%
  mutate(varbeta = se*se)
Phe1_dat_test <- data.frame(Phe1_dat_test)
 Phe2.dat <- paste0("/dell/wanghc/microbiome_QTL/MR_microbiome_gut/Micorbiome_eQTL/Micorbiome_Transverse/Transverse/",Chr,".1.txt.gz")
 Phe2_dat_test<- fread(file = Phe2.dat, sep = "\t", header = T ) %>% select (Phenotype, SNP=rsid,  beta,  pval, se, MAF=maf,samplesize,   effect_allele,        other_allele)%>%
  mutate(varbeta = se*se)
 Phe2_dat_test <- data.frame(Phe2_dat_test)

 chr_file <- paste0("/data/slurm/wanghc/Microbiome_eQTL/Microbiome_Transverse/",samples,"-Transverse_eQTL/",samples,"-Transverse_eQTL.",Chr,".1.MR")


coloc_pairs <- fread(file=chr_file, sep = "\t", header = F)
 if(nrow(coloc_pairs)==0){
  return(NULL)
}

    

 coloc_pairs <- fread(file=chr_file, sep = "\t", header = F,col.names = c("exposure",        "outcome", "method",  "nsnp",    "b",       "se",      "pval")) %>% dplyr::select(exposure, outcome)
coloc_pairs <- data.frame(coloc_pairs)
 if(nrow(coloc_pairs)==0){
  return(NULL)
}

coloc_abf <- function(i){
  Phe1_coloc_dat <- Phe1_dat_test %>% filter(Phenotype == coloc_pairs[i,'exposure'])

  Phe2_coloc_dat <- Phe2_dat_test %>% filter(Phenotype == coloc_pairs[i,'outcome'])
  coloc_dat <- inner_join(Phe1_coloc_dat, Phe2_coloc_dat, by = "SNP", suffix = c("_bac", "_eQTL"))

  if (nrow(coloc_dat) == 0) {
    # You can return NULL or an empty data frame, or simply use return() to skip this iteration
    return(NULL)
  }

   coloc_dat <- coloc_dat[
    (coloc_dat$effect_allele_eQTL == coloc_dat$effect_allele_bac |
       coloc_dat$effect_allele_eQTL == coloc_dat$other_allele_bac) &
      (coloc_dat$other_allele_eQTL == coloc_dat$effect_allele_bac |
         coloc_dat$other_allele_eQTL == coloc_dat$other_allele_bac),]


   if (nrow(coloc_dat) == 0) {
     # You can return NULL or an empty data frame, or simply use return() to skip this iteration
     return(NULL)
   }




  coloc_res <- coloc.abf(dataset1 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_bac, varbeta = coloc_dat$varbeta_bac,
                                         MAF = coloc_dat$MAF_bac, N =coloc_dat$samplesize_bac , type = "quant"),
                         dataset2 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_eQTL, varbeta = coloc_dat$varbeta_eQTL,
                                         MAF = coloc_dat$MAF_eQTL, N = coloc_dat$samplesize_eQTL, type = "quant"))



   coloc_results_file <- paste0("/data/slurm/wanghc/Microbiome_eQTL/Coloc_Microbiome_colon/Coloc_Microbiome_Transverse_eQTL/","Coloc-",samples,"-Transverse_eQTL", "/coloc.results/", coloc_pairs[i,'exposure'], "-", coloc_pairs[i,'outcome'
], ".coloc.results")
  coloc_results <- coloc_res$results %>% rename(SNP = snp) %>% arrange(desc(SNP.PP.H4))
  #  coloc_results <- coloc_res$results %>% separate(snp, c(NA, "snp"), "[.]", convert = TRUE) %>% arrange(snp) %>%
  #         mutate(SNP = coloc_dat$SNP, .before = snp) %>% select(-snp) %>% arrange(desc(SNP.PP.H4))
  write.table(coloc_results, file = coloc_results_file, quote = FALSE, sep = "\t", row.names = FALSE)
  coloc_combine_res <- data.frame(exposure = coloc_pairs[i,'exposure'], outcome = coloc_pairs[i,'outcome'],
                                  lead_SNP = coloc_results[1,"SNP"], t(as.data.frame(coloc_res$summary)))
  return(coloc_combine_res)
}


cl <- makeCluster(8)
registerDoParallel(cl)
clusterEvalQ(cl, .libPaths("/dell/wanghc/R_1/4.2"))

res <- foreach(i = 1:nrow(coloc_pairs), .combine = rbind, .packages = c("tidyverse", "coloc"), .errorhandling = "pass") %dopar% {
  coloc_abf(i)
write.table(res, file =  print(paste0("/data/slurm/wanghc/Microbiome_eQTL/Coloc_Microbiome_colon/Coloc_Microbiome_Transverse_eQTL/","Coloc-", samples,"-Transverse_eQTL" ,"/","Coloc-", samples,"-Transverse_eQTL.",Chr,".coloc")), quote = F
ALSE, sep = "\t", row.names = FALSE)

stopImplicitCluster()
stopCluster(cl)

#####Colocalization analysis for the microbiom-to-methylation regulation

  args <- commandArgs(T)
samples <- args[1]

Chr <- args[2]


maf <- fread(file=print(paste0("/data/slurm/wanghc/b_file/EUR/",Chr,".frq")), sep = "\t", header = FALSE) %>% dplyr::select(SNP = V2, MAF = V5)
maf <- data.frame(maf)


Phe1_dat <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/gut_microbiome_genus/",samples,"/",samples,"_", Chr, ".1.txt.gz")

Phe1_dat_test <- fread(file=Phe1_dat, sep = "\t", header = FALSE, col.names = c("Phenotype", "SNP", "beta", "effect_allele", "other_allele", "pval", "se","samplesize")) %>%
  inner_join(y = maf, by = "SNP") %>%
  mutate(varbeta = se*se)
Phe1_dat_test <- data.frame(Phe1_dat_test)
 Phe2.dat <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/mQTL-microbiome/mQTL_out/",Chr,".2.txt")

 Phe2_dat_test<- fread(file = Phe2.dat, sep = "\t", header = FALSE,
                        col.names = c("Phenotype","SNP",  "MAF",  "pval", "beta", "se","samplesize", "effect_allele", "other_allele"))%>% 
 mutate(varbeta = se*se)

 Phe2_dat_test <- data.frame(Phe2_dat_test)

 chr_file <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/mQTL-microbiome/Microbiome_mQTL/",samples,"-Transverse_mQTL/",samples,"-Transverse_mQTL.",Chr,".1.MR")


coloc_pairs <- fread(file=chr_file, sep = "\t", header = F)
 if(nrow(coloc_pairs)==0){
  return(NULL)
}

    

 coloc_pairs <- fread(file=chr_file, sep = "\t", header = F,col.names = c("exposure",        "outcome", "method",  "nsnp",    "b",       "se",      "pval")) %>% dplyr::select(exposure, outcome)
coloc_pairs <- data.frame(coloc_pairs)
 if(nrow(coloc_pairs)==0){
  return(NULL)

   coloc_abf <- function(i){
  Phe1_coloc_dat <- Phe1_dat_test %>% filter(Phenotype == coloc_pairs[i,'exposure'])
  Phe2_coloc_dat <- Phe2_dat_test %>% filter(Phenotype == coloc_pairs[i,'outcome'])
  coloc_dat <- inner_join(Phe1_coloc_dat, Phe2_coloc_dat, by = "SNP", suffix = c("_bac", "_mQTL"))

  if (nrow(coloc_dat) == 0) {
    # You can return NULL or an empty data frame, or simply use return() to skip this iteration
    return(NULL)
  }

   coloc_dat <- coloc_dat[
    (coloc_dat$effect_allele_mQTL == coloc_dat$effect_allele_bac |
       coloc_dat$effect_allele_mQTL == coloc_dat$other_allele_bac) &
      (coloc_dat$other_allele_mQTL == coloc_dat$effect_allele_bac |
         coloc_dat$other_allele_mQTL == coloc_dat$other_allele_bac),]


   if (nrow(coloc_dat) == 0) {
     # You can return NULL or an empty data frame, or simply use return() to skip this iteration
     return(NULL)
   }




  coloc_res <- coloc.abf(dataset1 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_bac, varbeta = coloc_dat$varbeta_bac,
                                         MAF = coloc_dat$MAF_bac, N =coloc_dat$samplesize_bac , type = "quant"),
                         dataset2 = list(snp = coloc_dat$SNP, beta = coloc_dat$beta_mQTL, varbeta = coloc_dat$varbeta_mQTL,
                                         MAF = coloc_dat$MAF_mQTL, N = coloc_dat$samplesize_mQTL, type = "quant"))



   coloc_results_file <- paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/mQTL-microbiome/Coloc_Microbiome_mQTL/","Coloc-",samples,"-Transverse_mQTL", "/coloc.results/", coloc_pairs[i,'exposure'], "-", coloc_p
airs[i,'outcome'], ".coloc.results")
  coloc_results <- coloc_res$results %>% rename(SNP = snp) %>% arrange(desc(SNP.PP.H4))
  write.table(coloc_results, file = coloc_results_file, quote = FALSE, sep = "\t", row.names = FALSE)
  coloc_combine_res <- data.frame(exposure = coloc_pairs[i,'exposure'], outcome = coloc_pairs[i,'outcome'],
                                  lead_SNP = coloc_results[1,"SNP"], t(as.data.frame(coloc_res$summary)))
  return(coloc_combine_res)
}
cl <- makeCluster(8)
registerDoParallel(cl)
clusterEvalQ(cl, .libPaths("/data/slurm/wanghc/R_1/4.2"))

res <- foreach(i = 1:nrow(coloc_pairs), .combine = rbind, .packages = c("tidyverse", "coloc"), .errorhandling = "pass") %dopar% {
  coloc_abf(i)
}
write.table(res, file =  print(paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Colon-microbiome/mQTL-microbiome/Coloc_Microbiome_mQTL/","Coloc-", samples,"-Transverse_mQTL" ,"/","Coloc-", samples,"-Transverse_mQTL.",Chr,".col
oc")), quote = FALSE, sep = "\t", row.names = FALSE)

stopImplicitCluster()
stopCluster(cl)


