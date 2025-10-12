
######consistency of the effect size between tissues

######Transverse and Ileum
MR_data_Transverse <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR", sep = "\t")




MR_data_Ileum <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR", sep = "\t")

common_rows <- merge(MR_data_Transverse, MR_data_Ileum, by = c("exposure", "outcome"))


b_transverse <- common_rows$`b.x`  # b values from Transverse
b_ileum <- common_rows$`b.y`# b values from Ileum

df <- data.frame(b_transverse, b_ileum)
regression_model <- lm(b_ileum ~ b_transverse, data = df)

model_summary <- summary(regression_model)

r_squared <- model_summary$r.squared

p_val <- model_summary$coefficients[2, 4]

format(p_val, scientific = TRUE, digits = 20)

.Machine$double.xmin
# Extract p-value #

# Create a scatter plot with regression line
ggplot(df, aes(x = b_transverse, y = b_ileum)) +
  geom_point(color = "#1f78b4", size = 0.5) +  # A different shade of blue
  geom_smooth(method = "lm", se = TRUE, color = "#33a02c", linewidth = 0.5) +  # A shade of green
  
  labs(
    title = "Comparison of bvalues: Transverse vs Ileum",
    x = "Transverse",
    y = "Ileum"
  ) +
  theme_minimal() +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12),  # Y-axis tick size
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),  # Black border
    
    # Add and customize tick marks
    axis.ticks = element_line(color = "black", size = 0.5),        # Tick mark color and size
    axis.ticks.length = unit(0.3, "cm")                           # Tick mark length
  )


######calculate the consistency:



MR_data_Transverse <- fread(
  file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR",
  sep = "\t",
  header = T,
  col.names = c("exposure", "outcome", "method", "nsnp", "b_Transverse", "se_Transverse", "pval_Transverse","chr_Transverse","Tissue_Transverse", 
                "adjusted_pval_Transverse", "gene_name_Transverse","gene_start_Transverse","gene_end_Transverse")
)


MR_data_Ileum <- fread(file = paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR"), sep = "\t", header = T, 
                       col.names = c("exposure",       "outcome", "method",  "nsnp",   "b_Ileum" ,     "se_Ileum",     "pval_Ileum",  "chr_Ileum","Tissue_Ileum",  
                                     "adjusted_pval_Ileum",   "gene_name_Ileum","gene_start_Ileum","gene_end_Ileum"))



# Merge the two datasets by "exposure" and "outcome"
common_rows <- merge(MR_data_Transverse, MR_data_Ileum, by = c("exposure", "outcome"))

# Check sign consistency of "b" values
common_rows[, consistent_sign := sign(b_Transverse) == sign(b_Ileum)]

# Calculate the percentage of rows with consistent signs
total_rows <- nrow(common_rows)
consistent_rows <- sum(common_rows$consistent_sign, na.rm = TRUE)
percentage_consistent <- (consistent_rows / total_rows) * 100




###### Transverse and Sigmoid

MR_data_Transverse <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR", sep = "\t")


MR_data_Sigmoid <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.MR", sep = "\t")


common_rows <- merge(MR_data_Transverse, MR_data_Sigmoid, by = c("exposure", "outcome"))

b_transverse <- common_rows$`b.x`  # b values from Transverse
b_Sigmoid <- common_rows$`b.y`# b values from Sigmoid 

df <- data.frame(b_transverse, b_Sigmoid)

regression_model <- lm(b_Sigmoid ~ b_transverse, data = df)

model_summary <- summary(regression_model)
p_val <- model_summary$coefficients[2, 4]

format(p_val, scientific = TRUE, digits = 20)


# Create a scatter plot with regression line
ggplot(df, aes(x = b_transverse, y = b_Sigmoid)) +
  geom_point(color = "#87CEEB", size = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#FF6347",linewidth = 0.5) +
  
  labs(title = "Comparison of bvalues: Transverse vs Sigmoid",
       x = "Transverse",
       y = "Sigmoid") +
  theme_minimal()+
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  # Add solid axis lines for x and y at 0
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(), 
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12) ,# Y-axis tick size# Remove minor grid lines
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)   
  )

ggplot(df, aes(x = b_transverse, y = b_Sigmoid)) +
  geom_point(color = "#1f78b4", size = 0.5) +  # A different shade of blue
  geom_smooth(method = "lm", se = TRUE, color = "#33a02c", linewidth = 0.5) +  # A shade of green
  
  labs(
    title = "Comparison of bvalues: Transverse vs Sigmoid",
    x = "Transverse",
    y = "Sigmoid"
  ) +
  theme_minimal() +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12),  # Y-axis tick size
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),  # Black border
    
    # Add and customize tick marks
    axis.ticks = element_line(color = "black", size = 0.5),        # Tick mark color and size
    axis.ticks.length = unit(0.3, "cm")                           # Tick mark length
  )


######Consistency


MR_data_Transverse <- fread(
  file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR",
  sep = "\t",
  header = T,
  col.names = c("exposure", "outcome", "method", "nsnp", "b_Transverse", "se_Transverse", "pval_Transverse","chr_Transverse","Tissue_Transverse", 
                "adjusted_pval_Transverse", "gene_name_Transverse","gene_start_Transverse","gene_end_Transverse")
)
MR_data_Sigmoid <- fread(file = paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.loo.MR"), sep = "\t", header = T, 
                         
                         col.names = c("exposure",       "outcome", "method",  "nsnp",   "b_Sigmoid" ,     "se_Sigmoid ",     "pval_Sigmoid","chr_Sigmoid","Tissue_Sigmoid",   
                                       "adjusted_pval_Sigmoid",   "gene_name_Sigmoid","gene_start_Sigmoid","gene_end_Sigmoid"))




# Merge the two datasets by "exposure" and "outcome"
common_rows <- merge(MR_data_Transverse, MR_data_Sigmoid, by = c("exposure", "outcome"))

# Check sign consistency of "b" values
common_rows[, consistent_sign := sign(b_Transverse) == sign(b_Sigmoid)]

# Calculate the percentage of rows with consistent signs
total_rows <- nrow(common_rows)
consistent_rows <- sum(common_rows$consistent_sign, na.rm = TRUE)
percentage_consistent <- (consistent_rows / total_rows) * 100


######Sigmoid and Ileum 
MR_data_Sigmoid <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.MR", sep = "\t")

MR_data_Ileum <- fread(file = "/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR", sep = "\t")


#MR_data_Ileum <- fread(file = paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/Ileum-microbiome_genus/final_MR/Ileum_eQTL-genus.microbiota.result.sorted.MR"), sep = "\t", header = FALSE, 
#                      col.names = c("exposure",       "outcome", "method",  "nsnp",   " b" ,     " se ",     "pval",   " adjusted_pval",   "gene_name"))


common_rows <- merge(MR_data_Sigmoid, MR_data_Ileum, by = c("exposure", "outcome"))

b_Sigmoid <- common_rows$`b.x`  # b values from Sigmoid 
b_ileum <- common_rows$`b.y`# b values from Ileum

df <- data.frame(b_Sigmoid, b_ileum)
regression_model <- lm(b_ileum ~ b_Sigmoid, data = df)

model_summary <- summary(regression_model)

p_val <- model_summary$coefficients[2, 4]

format(p_val, scientific = TRUE, digits = 20)

# Create a scatter plot with regression line
ggplot(df, aes(x = b_Sigmoid, y = b_ileum)) +
  geom_point(color = "#87CEEB", size = 0.5) +
  geom_smooth(method = "lm", se = TRUE, color = "#FF6347",linewidth = 0.5) +
  
  labs(title = "Comparison of bvalues: Sigmoid vs Ileum",
       x = "Sigmoid",
       y = "Ileum") +
  theme_minimal()+
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  # Add solid axis lines for x and y at 0
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(), 
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12),  # Y-axis tick size# Remove minor grid lines
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)  
  )



ggplot(df, aes(x = b_Sigmoid, y = b_ileum)) +
  geom_point(color = "#1f78b4", size = 0.5) +  # A different shade of blue
  geom_smooth(method = "lm", se = TRUE, color = "#33a02c", linewidth = 0.5) +  # A shade of green
  
  labs(
    title = "Comparison of bvalues: Sigmoid vs Ileum",
    x = "Sigmoid",
    y = "Ileum"
  ) +
  theme_minimal() +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12),  # Y-axis tick size
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),  # Black border
    
    # Add and customize tick marks
    axis.ticks = element_line(color = "black", size = 0.5),        # Tick mark color and size
    axis.ticks.length = unit(0.3, "cm")                           # Tick mark length
  )


MR_data_Ileum <- fread(file = paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR"), sep = "\t", header = T, 
                       col.names = c("exposure",       "outcome", "method",  "nsnp",   "b_Ileum" ,     "se_Ileum",     "pval_Ileum",  "chr_Ileum","Tissue_Ileum",  
                                     "adjusted_pval_Ileum",   "gene_name_Ileum","gene_start_Ileum","gene_end_Ileum"))





MR_data_Sigmoid <- fread(file = paste0("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.loo.MR"), sep = "\t", header = T, 
                         
                         col.names = c("exposure",       "outcome", "method",  "nsnp",   "b_Sigmoid" ,     "se_Sigmoid ",     "pval_Sigmoid","chr_Sigmoid","Tissue_Sigmoid",   
                                       "adjusted_pval_Sigmoid",   "gene_name_Sigmoid","gene_start_Sigmoid","gene_end_Sigmoid"))





# Merge the two datasets by "exposure" and "outcome"
common_rows <- merge(MR_data_Ileum, MR_data_Sigmoid, by = c("exposure", "outcome"))
View(common_rows)
# Check sign consistency of "b" values
common_rows[, consistent_sign := sign(b_Ileum) == sign(b_Sigmoid)]

# Calculate the percentage of rows with consistent signs
total_rows <- nrow(common_rows)
consistent_rows <- sum(common_rows$consistent_sign, na.rm = TRUE)
percentage_consistent <- (consistent_rows / total_rows) * 100


#####effect size for the tissue-specific groups
#Transverse
MR_data_Transverse <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Transverse_eQTL.filtered.smr.gene.loo.MR", sep = "\t")
t_specific_mb <- fread("/data/slurm/wanghc/microbiome_QTL/classification_result/classification_file_MR/t_specific.1.txt", 
                       sep = "\t", header = FALSE,
                       col.names = c("outcome", "gene_name", "type")) %>%
  dplyr::select(outcome, gene_name)
MR_data_T_specific <- merge(MR_data_Transverse, t_specific_mb, by = c("outcome", "gene_name"))

# Sigmoid
MR_data_Sigmoid <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Sigmoid_eQTL.filtered.smr.gene.loo.MR", sep = "\t")
s_specific_mb <- fread("/data/slurm/wanghc/microbiome_QTL/classification_result/classification_file_MR/s_specific.1.txt", 
                       sep = "\t", header = FALSE,
                       col.names = c("outcome", "gene_name", "type")) %>%
  dplyr::select(outcome, gene_name)
MR_data_S_specific <- merge(MR_data_Sigmoid, s_specific_mb, by = c("outcome", "gene_name"))

# Ileum
MR_data_Ileum <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/study_wise_BH/Ileum_eQTL.filtered.smr.gene.loo.MR", sep = "\t")
i_specific_mb <- fread("/data/slurm/wanghc/microbiome_QTL/classification_result/classification_file_MR/i_specific.1.txt", 
                       sep = "\t", header = FALSE,
                       col.names = c("outcome", "gene_name", "type")) %>%
  dplyr::select(outcome, gene_name)
MR_data_I_specific <- merge(MR_data_Ileum, i_specific_mb, by = c("outcome", "gene_name"))


MR_data_specific_all <- rbindlist(
  list(MR_data_T_specific, MR_data_S_specific, MR_data_I_specific),
  use.names = TRUE, fill = TRUE
)


MR_data_Transverse_all <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/Transverse_eQTL.all.MR", sep = "\t")
MR_data_Sigmoid_all    <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/Sigmoid_eQTL.all.MR", sep = "\t")
MR_data_Ileum_all      <- fread("/data/slurm/wanghc/microbiome_QTL/MR_gut_microbiome/study_wise_BH_MR/Ileum_eQTL.all.MR", sep = "\t")

# Create "others" for each tissue based on other tissues' all data
T_others <- rbindlist(list(MR_data_Ileum_all, MR_data_Sigmoid_all)) %>%
  semi_join(MR_data_T_specific %>% select(exposure, outcome), by = c("exposure", "outcome"))
S_others <- rbindlist(list(MR_data_Ileum_all, MR_data_Transverse_all)) %>%
  semi_join(MR_data_S_specific %>% select(exposure, outcome), by = c("exposure", "outcome"))
I_others <- rbindlist(list(MR_data_Sigmoid_all, MR_data_Transverse_all)) %>%
  semi_join(MR_data_I_specific %>% select(exposure, outcome), by = c("exposure", "outcome"))

# Combine all "others" datasets
MR_data_others_all <- rbindlist(list(T_others, S_others, I_others), use.names = TRUE, fill = TRUE)


common_rows_all <- merge(MR_data_specific_all, MR_data_others_all, by = c("exposure", "outcome"))


b_specific <- common_rows_all$`b.x`
b_others   <- common_rows_all$`b.y`
df_all <- data.frame(b_specific, b_others)

regression_model_all <- lm(b_others ~ b_specific, data = df_all)
summary_all <- summary(regression_model_all)


beta_all <- coef(regression_model_all)[2]
r2_all   <- summary_all$r.squared
p_all    <- summary_all$coefficients[2, 4]

format(p_val, scientific = TRUE, digits = 20)

df <- common_rows %>%
  dplyr::select(b_specific = b.x, b_others = b.y) %>%
  na.omit() 


ggplot(df_all, aes(x = b_specific, y = b_others)) +
  geom_point(color = "#1f78b4", size = 0.5) +  # A different shade of blue
  geom_smooth(method = "lm", se = TRUE, color = "#33a02c", linewidth = 0.5) +  
  
  labs(
    title = "Comparison of bvalues: Ileum_specific vs others_all",
    x = "Effect size in the significant tissue",
    y = "Effect size in the non-significant tissues"
  ) +
  theme_minimal() +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +  # Horizontal line at y = 0
  geom_vline(xintercept = 0, linewidth = 0.5, color = "black") +  # Vertical line at x = 0
  
  theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.text.x = element_text(size = 12),  # X-axis tick size
    axis.text.y = element_text(size = 12),  # Y-axis tick size
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),  # Black border
    
    # Add and customize tick marks
    axis.ticks = element_line(color = "black", size = 0.5),        
    axis.ticks.length = unit(0.3, "cm")                           
  )




