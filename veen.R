setwd("D:/R/Self_test_transcriptome/cdd/GSEA_KEGG/human")

library(data.table)
res_ctrl <-  fread(paste("D:/R/Self_test_transcriptome/cdd/GSEA_KEGG/human/NC0vsNC4/gsea_res_symbol_result.csv",sep=''))
kk_gse <- as.data.frame(res_ctrl)
kk_gse <- data.frame(kk_gse)
kk_gse_cut <- kk_gse[kk_gse$pvalue < 0.05 & kk_gse$p.adjust < 0.25 & abs(kk_gse$NES) > 1, ]
kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]
NC0vsNC4_down_genes <- kk_gse_cut_down$Description
NC0vsNC4_up_genes <- kk_gse_cut_up$Description


res_ctrl <-  fread(paste("D:/R/Self_test_transcriptome/cdd/GSEA_KEGG/human/shNrf20vsshNrf24/gsea_res_symbol_result.csv",sep=''))
kk_gse <- as.data.frame(res_ctrl)
kk_gse <- data.frame(kk_gse)
kk_gse_cut <- kk_gse[kk_gse$pvalue < 0.05 & kk_gse$p.adjust < 0.25 & abs(kk_gse$NES) > 1, ]
kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]
shNrf20vsshNrf24_down_genes <- kk_gse_cut_down$Description
shNrf20vsshNrf24_up_genes <- kk_gse_cut_up$Description


res_ctrl <-  fread(paste("D:/R/Self_test_transcriptome/cdd/GSEA_KEGG/human/NC0vsshNrf20/gsea_res_symbol_result.csv",sep=''))
kk_gse <- as.data.frame(res_ctrl)
kk_gse <- data.frame(kk_gse)
kk_gse_cut <- kk_gse[kk_gse$pvalue < 0.05 & kk_gse$p.adjust < 0.25 & abs(kk_gse$NES) > 1, ]
kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]
NC0vsshNrf20_down_genes <- kk_gse_cut_down$Description
NC0vsshNrf20_up_genes <- kk_gse_cut_up$Description


res_ctrl <-  fread(paste("D:/R/Self_test_transcriptome/cdd/GSEA_KEGG/human/NC4vsshNrf24/gsea_res_symbol_result.csv",sep=''))
kk_gse <- as.data.frame(res_ctrl)
kk_gse <- data.frame(kk_gse)
kk_gse_cut <- kk_gse[kk_gse$pvalue < 0.05 & kk_gse$p.adjust < 0.25 & abs(kk_gse$NES) > 1, ]
kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]
NC4vsshNrf24_down_genes <- kk_gse_cut_down$Description
NC4vsshNrf24_up_genes <- kk_gse_cut_up$Description


allup <- names(which(table(c(NC0vsNC4_up_genes,shNrf20vsshNrf24_up_genes,NC0vsshNrf20_up_genes,NC4vsshNrf24_up_genes))==4))
alldown <- names(which(table(c(NC0vsNC4_down_genes,shNrf20vsshNrf24_down_genes,NC0vsshNrf20_down_genes,NC4vsshNrf24_down_genes))==4))


# genelist2 <- unique(c(genelist,"NFE2L2","HMOX1","SLC7A11"))
# intersection_up <- intersect(genelist2, allup)
# intersection_down <- intersect(genelist2, alldown)
# 
# 
# up1downself <- names(which(table(c(res_1_up_genes,res_self_down_genes))==2))
# down1upself <- names(which(table(c(res_1_down_genes,res_self_up_genes))==2))



list <- list(NC0vsNC4_up_genes=NC0vsNC4_up_genes,
             NC0vsNC4_down_genes=NC0vsNC4_down_genes,
             shNrf20vsshNrf24_up_genes=shNrf20vsshNrf24_up_genes,
             shNrf20vsshNrf24_down_genes=shNrf20vsshNrf24_down_genes,
             NC0vsshNrf20_up_genes=NC0vsshNrf20_up_genes,
             NC0vsshNrf20_genes=NC0vsshNrf20_down_genes,
             NC4vsshNrf24_up_genes=NC4vsshNrf24_up_genes,
             NC4vsshNrf24_down_genes=NC4vsshNrf24_down_genes)
#names(list) <- c(paste("GSE154959_",fenzuname,sep=''),paste("PRJCA009046_",fenzuname,sep=''))




list <- list(NC0vsNC4_up=NC0vsNC4_up_genes,
             NC0vsNC4_down=NC0vsNC4_down_genes,
             shNrf20vsshNrf24_up=shNrf20vsshNrf24_up_genes,
             shNrf20vsshNrf24_down=shNrf20vsshNrf24_down_genes)


library(ggvenn)

pdf(paste("0vs4.pdf",sep=''),width = 8)
p = ggvenn(
  list,
  fill_color=c("cyan", "purple", "darkgreen", "darkblue"),
  columns = names(list),
  show_percentage=F,
  stroke_size = 0.5,
  text_size = 7,
  set_name_size = 7
)
print(p)
dev.off()

names(which(table(c(NC0vsNC4_up_genes,shNrf20vsshNrf24_up_genes))==2))
names(which(table(c(NC0vsNC4_down_genes,shNrf20vsshNrf24_down_genes))==2))


list <- list(NC0vsshNrf20_up_genes=NC0vsshNrf20_up_genes,
             NC0vsshNrf20_genes=NC0vsshNrf20_down_genes,
             NC4vsshNrf24_up_genes=NC4vsshNrf24_up_genes,
             NC4vsshNrf24_down_genes=NC4vsshNrf24_down_genes)
#names(list) <- c(paste("GSE154959_",fenzuname,sep=''),paste("PRJCA009046_",fenzuname,sep=''))



library(ggvenn)

pdf(paste("NCvsshNrf2.pdf",sep=''),width = 8)
p = ggvenn(
  list,
  fill_color=c("cyan", "purple", "darkgreen", "darkblue"),
  columns = names(list),
  show_percentage=F,
  stroke_size = 0.5,
  text_size = 7,
  set_name_size = 7
)
print(p)
dev.off()

names(which(table(c(NC0vsshNrf20_up_genes,NC4vsshNrf24_up_genes))==2))
names(which(table(c(NC0vsshNrf20_down_genes,NC4vsshNrf24_down_genes))==2))

