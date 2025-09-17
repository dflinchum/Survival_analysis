

library("readxl")
library(dplyr)
library(survival)
library(survminer)
library(tidyverse)


#Load samples
setwd("C:/Users/Flinchum/Documents/Tulane Docs/Lee Lab/Results/Survival Analysis")
MSK_DSRCT <- read_excel("MSK_RNASeq_TPM_DataMatrix.xlsx", sheet = "TPM", col_names=TRUE)

DSRCT_clinical_data <- read_excel("RNAseq clinical info deidentified updated.xlsx", sheet = "Clinical_Info", col_names=TRUE)

#load data to filter out tumors without the EWSR1-WT1 fusion gene
fusion_transcript_filter_list <- read.table("MSK_data_fusion_transcript_filter.txt", sep="\t")
DSRCT_filter_list <- fusion_transcript_filter_list[1:94,1]


#prepare gene expression matrix for merging
MSK_expression_data <- as.data.frame(t(MSK_DSRCT))
colnames(MSK_expression_data) <- MSK_expression_data[3,]
#add columw with replicate name
MSK_expression_data$replicate <- rownames(MSK_expression_data)
#add column with tumor names
MSK_expression_data$sample <- substr(MSK_expression_data$replicate,1,9)
MSK_expression_data <- MSK_expression_data[-(1:3),]


gene_data <- as.data.frame(cbind(MSK_expression_data$sample, MSK_expression_data$replicate, MSK_expression_data$EPHB3))
colnames(gene_data) <- c("sample", "replicate", "gene_expression")

#filter based on fusion_transcript_filter_list
gene_data <- filter(gene_data, replicate %in% DSRCT_filter_list)


#get gene of interest 
#gene_data <- MSK_expression_data[,c(58244, 58245, 8206)] #don't use this (manual method)

gene_data$gene_expression <- as.numeric(gene_data$gene_expression)
gene_data_combined <- aggregate(gene_data[,3], by=list(gene_data$sample), FUN=mean)
names(gene_data_combined)[names(gene_data_combined) == "Group.1"] <- "sample"


#combine replicates - not currently working
#combined_expression_data <- aggregate(MSK_expression_data[,1:58243], by=list(MSK_expression_data$sample), FUN=mean)
#names(combined_DSRCT_fractions)[names(combined_DSRCT_fractions) == "Group.1"] <- "sample"


DSRCT_survival_data <- merge(gene_data_combined, DSRCT_clinical_data, by="sample")
DSRCT_survival_data <- aggregate(DSRCT_survival_data[,c(2,5)], by=list(DSRCT_survival_data$Pt_number), FUN=mean)
DSRCT_survival_data$status <- 2
DSRCT_survival_data <- na.omit(DSRCT_survival_data)

#Create Survival Categories
DSRCT_survival_data$Group <- as.factor(ifelse(DSRCT_survival_data$x < median(DSRCT_survival_data$x), "low", "high"))


#do survival analysis
s_SIK1 <- survfit(Surv(Survival, status)~Group, data=DSRCT_survival_data)


fit2 <-survdiff(Surv(Survival, status) ~Group, data=DSRCT_survival_data)
pvalue <- ifelse ( is.na(fit2),next,(round(1 - pchisq(fit2$chisq, length(fit2$n) - 1),3)))[[1]]

#print(pvalue)



#Create Survival curves
ggsurvplot(s_SIK1, conf.int=TRUE, pval=TRUE, risk.table=FALSE, 
           legend.labs=c("High", "Low"), legend.title="Expression Level",  
           palette=c("dodgerblue2", "orchid2"), 
           title="ephb3", xlab="Time (Years)", plot.title = element_text(hjust = 0.5))







#Subet Survival Analysis (from ssGSEA)
setwd("C:/Users/19857/OneDrive - Tulane University/Documents/MSK_RNAseq")
DSRCT_clinical_data <- read_excel("RNAseq clinical info deidentified updated.xlsx", sheet = "Clinical_Info_Subset", col_names=TRUE)
DSRCT_clinical_data$status <- 2


#do survival analysis
SubsetSurvival <- survfit(Surv(Survival, status)~Subset, data=DSRCT_clinical_data)


#Create Survival curves
ggsurvplot(SubsetSurvival, conf.int=FALSE, pval=TRUE, risk.table=TRUE, 
           legend.title="Subset",  
           palette=c("blue", "red", "purple", "green"), 
           title="Survival", xlab="Time (Years)", plot.title = element_text(hjust = 0.5))


