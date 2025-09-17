




###new attempt
# Load required libraries (assuming you have them installed)
library(survival)

p_values_df <- data.frame(gene = character(), pvalue = numeric()) #create object to store p values later

non_pvalue_genes <- data.frame(gene = character()) #create object to store the genes that don't have p-values


# Loop through each gene column 
for (gene in names(MSK_expression_data)[1:ncol(MSK_expression_data)]) {
  
  # Filter data for current gene
  gene_data <- as.data.frame(cbind(MSK_expression_data$sample, MSK_expression_data$replicate, MSK_expression_data[, gene]))
  colnames(gene_data) <- c("sample", "replicate", "gene_expression")
  gene_data <- filter(gene_data, replicate %in% DSRCT_filter_list)
  
  
  # Convert expression to numeric and calculate mean by sample
  gene_data$gene_expression <- as.numeric(gene_data$gene_expression)
  gene_data_combined <- aggregate(gene_data[,3], by=list(gene_data$sample), FUN=mean)
  names(gene_data_combined)[names(gene_data_combined) == "Group.1"] <- "sample"
  
  # Merge with clinical data and filter
  DSRCT_survival_data <- merge(gene_data_combined, DSRCT_clinical_data, by="sample")
  DSRCT_survival_data <- aggregate(DSRCT_survival_data[,c(2,5)], by=list(DSRCT_survival_data$Pt_number), FUN=mean)
  DSRCT_survival_data$status <- 2
  DSRCT_survival_data <- na.omit(DSRCT_survival_data)
  
  # Create survival categories based on gene expression
  DSRCT_survival_data$Group <- as.factor(ifelse(DSRCT_survival_data$x < median(DSRCT_survival_data$x), "low", "high"))
  
 
  
if (length(unique(DSRCT_survival_data$Group)) > 1) {
    # Perform survival analysis (survfit, survdiff)
  fit2 <- survdiff(Surv(Survival, status) ~Group, data=DSRCT_survival_data)
    # Calculate p-value
    p_value <- ifelse(is.na(fit2), NA, round(1 - pchisq(fit2$chisq, length(fit2$n) - 1), 3))
    # Add gene name and p-value to results dataframe
    p_values_df <- rbind(p_values_df, data.frame(gene = gene, pvalue = p_value))
  } else {
    # Skip analysis for this gene (optional: print a message)
    cat("Skipping analysis for:", gene, "\n")
    
    non_pvalue_genes <-rbind(non_pvalue_genes, data.frame(gene = gene, pvalue = NA))
    
  }
  
  
  
}



unique_pvalues <- p_values_df %>%
  distinct(gene, pvalue)  #gave us the genes and p values!!!!!!!

write.xlsx(unique_pvalues, "Survival_analysis_pvalues.xlsx")

write.xlsx(non_pvalue_genes, "Survival_analysis_NA_genes.xlsx")

##this was all troubleshooting
# Perform survival analysis for this gene
fit2 <- survdiff(Surv(Survival, status) ~Group, data=DSRCT_survival_data)

p_value <- ifelse(is.na(fit2), NA, round(1 - pchisq(fit2$chisq, length(fit2$n) - 1), 3))

p_values_df <- rbind(p_values_df, data.frame(gene = gene, pvalue = p_value))




s_fit <- survfit(Surv(Survival, status)~Group, data=DSRCT_survival_data) #I took this out because I think its only needed for graph??



# Print or store results for this gene (e.g., p-value, survival curve)
cat("Gene:", gene, "\n")
cat("p-value:", p_value, "\n\n")
# Add code to plot or analyze the survival curve (s_fit)




gene_data <- as.data.frame(cbind(MSK_expression_data$sample, MSK_expression_data$replicate, MSK_expression_data[, gene]))


class(gene_data$replicate)  # Should be "character" or "numeric"
class(DSRCT_filter_list)   



# ... existing loop code for data selection and filtering ...

# Check for a single group before survival analysis
if (length(unique(DSRCT_survival_data$Group)) > 1) {
  # Perform survival analysis (survfit, survdiff)
  # ... existing code for survival analysis ...
  # Calculate p-value
  p_value <- ifelse(is.na(fit2), NA, round(1 - pchisq(fit2$chisq, length(fit2$n) - 1), 3))
  # Add gene name and p-value to results dataframe
  p_values_df <- rbind(p_values_df, data.frame(gene = gene, pvalue = p_value))
} else {
  # Skip analysis for this gene (optional: print a message)
  cat("Skipping analysis for:", gene, "\n")
}




