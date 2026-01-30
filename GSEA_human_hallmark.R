
fenzus <- c("NC0vsNC4","shNrf20vsshNrf24","NC0vsshNrf20","NC4vsshNrf24")

colorlist <- c("orange","#67BF5C" ,"#ED665D","#AD8BC9","#FF9E4A","#729ECE",
               "darkred", "cyan", "purple", "darkgreen", "darkblue",
               "red3","green3","orange4","blue2")

fenzu <- "GSE108214_11µM"
for (fenzu in fenzus) {
  
  setwd(paste("D:/R/Self_test_transcriptome/cdd/GSEA_hallmark/human/",sep=''))
  
  if(dir.exists(fenzu)==TRUE){
    print(fenzu)
  }else {
    dir.create(fenzu)
  }
  
  setwd(paste("D:/R/Self_test_transcriptome/cdd/GSEA_hallmark/human/",fenzu,sep=''))
  
  library(clusterProfiler)
  
  #读取输入文件,并对输入文件进行整理
  rt <-  readRDS(paste("D:/R/Self_test_transcriptome/cdd/limma/human/",fenzu,"/output.rds",sep=''))
  rt$gene <- rownames(rt)
  rt=rt[order(rt[,"logFC"],decreasing=T),]
  
   
  
  gene_entrezid <- bitr(geneID = rt$gene
                        , fromType = "SYMBOL" # 从symbol
                        , toType = "ENTREZID" # 转成ENTREZID
                        , OrgDb = "org.Hs.eg.db"
  )
  
  #org.Hs.eg.db 人
  #org.Mm.eg.db 鼠
  
  head(gene_entrezid)
  
  gene_entrezid <- base::merge(gene_entrezid,rt,by.x = "SYMBOL", by.y = "gene")
  genelist <- gene_entrezid$logFC
  names(genelist) <- gene_entrezid$ENTREZID
  genelist <- sort(genelist,decreasing = T)
  
  head(genelist)
  ##     4314    11254    50506     1673     1116     6279 
  ## 5.123666 5.024103 4.911030 4.608619 4.552790 4.256463
  genelist <- genelist[complete.cases(genelist)]
  length(genelist)
  genelist <- genelist[is.finite(genelist)]
  length(genelist)
  
  library(msigdbr)
  #  Mus musculus 
  #  Homo sapiens
  m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%   ###Homo sapiens ##Mus musculus
    dplyr::select(gs_name, entrez_gene)
  head(m_t2g)
  #  m_t2g[,1] = gsub("GOBP_", "", m_t2g[,1])
  #Padjust 降序排列
  library(clusterProfiler)
  
  gsea_res <- GSEA(genelist, 
                   TERM2GENE = m_t2g,
                   minGSSize = 10,
                   maxGSSize = 500,
                   pvalueCutoff = 1,
                   pAdjustMethod = "BH"
  )
  
  library(enrichplot)
  library(ggplot2)
  library(sjPlot)
  
  # aa <- as.data.frame(gsea_res)
  # NFE2L2number <- gene_entrezid$ENTREZID[gene_entrezid$SYMBOL=="NFE2L2"]
  # 
  # 
  # if(nrow(aa)==0){
  #   print(fenzu)
  # }else {
  #   KEGGList1 <- gsea_res[grep(NFE2L2number, gsea_res$core_enrichment),]
  #   
  #   
  #   if(nrow(KEGGList1)==0){
  #     print(fenzu)
  #   }else {
  #     # KEGGList2 <- gsea_res[grep("SMAD", gsea_res$Description),]
  #     # KEGGList3 <- gsea_res[grep("MAPK", gsea_res$Description),]
  #     # KEGGList4 <- gsea_res[grep("EPITHELIAL_TO_MESENCHYMAL", gsea_res$Description),]
  #     # KEGGList5 <- gsea_res[grep("JAK", gsea_res$Description),]
  #     # KEGGList <- rbind(KEGGList1,KEGGList2,KEGGList3,KEGGList4,KEGGList5)
  #     KEGGList <- KEGGList1
  #     #first_five_row <- gsea_res[1:5,]
  #     # last_five_row <- tail(gsea_res,5)
  #     # KEGGList <- rbind(first_five_row,last_five_row)
  #     #KEGGList <- first_five_row
  #     # gsea_res
  #     #KEGGList$Description <- gsub(" - Mus musculus \\(house mouse\\)","",KEGGList$Description)
  #     KEGGList$Description <- paste(KEGGList$Description,"(",round(KEGGList$NES, digits = 1),")",sep='')
  #     
  #     p <- gseaplot2(gsea_res,geneSetID = rownames(KEGGList),
  #                    base_size = 10,
  #                    color = colorlist[1:length(rownames(KEGGList))]
  #     )
  #     
  #     pdf(file="GSEA.tumor.hallmark1.pdf", width=13, height=7)
  #     print(p)
  #     dev.off()
  #     
  #     
  #     
  #     library(scales)
  #     hex <- hue_pal()(3)
  #     hex
  #     
  #     library(gridExtra)
  #     #把entrezid变为symbol
  #     gsea_res_symbol <- setReadable(gsea_res,"org.Hs.eg.db","ENTREZID")
  #     gsea_res_symbol_result <- gsea_res_symbol@result
  #     write.csv(gsea_res_symbol_result,file="gsea_res_symbol_result.csv")
  #     # 选择1:5条通路
  #     x <- gsea_res_symbol
  #     geneSetID <- rownames(KEGGList)
  #     
  #     # 提取NES，P值等信息
  #     pd1 <- x[geneSetID,]
  #     pd1 <- pd1[order(pd1$Description, decreasing=FALSE),]
  #     pd <- pd1[, c( "NES","pvalue", "p.adjust")]
  #     write.csv(pd,file="pd_result.csv")
  #     
  #     #pd <- pd[order(rownames(pd), decreasing=FALSE),]
  #     for (i in seq_len(ncol(pd))) {pd[, i] <- format(pd[, i], digits = 4)}
  #     
  #     # 通过修改table的主题来修改表格细节
  #     tt <- ttheme_minimal(base_size = 10,
  #                          core=list(#bg_params = list(fill = NA, col=NA),
  #                            fg_params=list(col=colorlist[1:length(rownames(KEGGList))])
  #                          )
  #     )
  #     
  #     tp <- tableGrob(pd,rows = NULL,theme = tt)
  #     
  #     # 修改表格每个格子的宽度和高度
  #     #tp$widths <- unit(rep(1.2,ncol(tp)), "cm")
  #     tp$heights <- unit(rep(0.4,nrow(tp)),"cm") # cell height
  #     pdf(file="GSEA.tumor.hallmark2.pdf", width=13, height=7)
  #     plot(tp)
  #     dev.off()
  #     
  #     p <- gseaplot2(gsea_res, geneSetID =  rownames(KEGGList),color = colorlist[1:length(rownames(KEGGList))])
  #     p[[1]] <- p[[1]]+
  #       annotation_custom(tp,
  #                         xmin = 8000,
  #                         xmax = 13000,
  #                         ymin = -0.2,
  #                         ymax = 0.2       #改位置
  #       )+
  #       theme(plot.title = element_text(size = 5),
  #             legend.position = "top",
  #             legend.direction = "vertical"
  #       )
  #     
  #     
  #     pdf(file="GSEA.tumor.hallmark3.pdf", width=8, height=7)
  #     print(p)
  #     dev.off()
  #   }
  #   
  # }


  kk_gse <- gsea_res
  ###条件筛选
  #一般认为|NES|>1，NOM pvalue<0.05，FDR（padj）<0.25的通路是显著富集的
  kk_gse_cut <- kk_gse[kk_gse$pvalue<0.05 & kk_gse$p.adjust<0.25 & abs(kk_gse$NES)>1]
  kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
  kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]

  #选择展现NES前几个通路
  down_gsea <- kk_gse_cut_down[tail(order(kk_gse_cut_down$NES,decreasing = T),10),]
  up_gsea <- kk_gse_cut_up[head(order(kk_gse_cut_up$NES,decreasing = T),10),]
  diff_gsea <- kk_gse_cut[head(order(abs(kk_gse_cut$NES),decreasing = T),10),]

  
  if(nrow(up_gsea)==0){
    print(fenzu)
    print("up")
  }else {
    KEGGList<- up_gsea
    
    p <- gseaplot2(gsea_res,geneSetID = rownames(KEGGList),
                   base_size = 10,
                   color = colorlist[1:length(rownames(KEGGList))]
    )
    
    pdf(file="GSEA.tumor.hallmark1_up.pdf", width=13, height=7)
    print(p)
    dev.off()
    
    
    
    library(scales)
    hex <- hue_pal()(3)
    hex
    
    library(gridExtra)
    #把entrezid变为symbol
    gsea_res_symbol <- setReadable(gsea_res,"org.Hs.eg.db","ENTREZID")
    gsea_res_symbol_result <- gsea_res_symbol@result
    write.csv(gsea_res_symbol_result,file="gsea_res_symbol_result.csv")
    # 选择1:5条通路
    x <- gsea_res_symbol
    geneSetID <- rownames(KEGGList)
    
    # 提取NES，P值等信息
    pd1 <- x[geneSetID,]
    pd1 <- pd1[order(pd1$Description, decreasing=FALSE),]
    pd <- pd1[, c( "NES","pvalue", "p.adjust")]
    write.csv(pd,file="pd_result_up.csv")
    
    #pd <- pd[order(rownames(pd), decreasing=FALSE),]
    for (i in seq_len(ncol(pd))) {pd[, i] <- format(pd[, i], digits = 4)}
    
    # 通过修改table的主题来修改表格细节
    tt <- ttheme_minimal(base_size = 10,
                         core=list(#bg_params = list(fill = NA, col=NA),
                           fg_params=list(col=colorlist[1:length(rownames(KEGGList))])
                         )
    )
    
    tp <- tableGrob(pd,rows = NULL,theme = tt)
    
    # 修改表格每个格子的宽度和高度
    #tp$widths <- unit(rep(1.2,ncol(tp)), "cm")
    tp$heights <- unit(rep(0.4,nrow(tp)),"cm") # cell height
    pdf(file="GSEA.tumor.hallmark2_up.pdf", width=13, height=7)
    plot(tp)
    dev.off()
    
    p <- gseaplot2(gsea_res, geneSetID =  rownames(KEGGList),color = colorlist[1:length(rownames(KEGGList))])
    p[[1]] <- p[[1]]+
      annotation_custom(tp,
                        xmin = 2000,
                        xmax = 6000,
                        ymin = 0.1,
                        ymax = 0.5
      )+
      theme(plot.title = element_text(size = 5),
            legend.position = "top",
            legend.direction = "vertical"
      )
    
    
    pdf(file="GSEA.tumor.hallmark3_up.pdf", width=8, height=7)
    print(p)
    dev.off()
    
  }
  

 
  if(nrow(down_gsea)==0){
    print(fenzu)
    print("down")
  }else {

    KEGGList<- down_gsea
    
    p <- gseaplot2(gsea_res,geneSetID = rownames(KEGGList),
                   base_size = 10,
                   color = colorlist[1:length(rownames(KEGGList))]
    )
    
    pdf(file="GSEA.tumor.hallmark1_down.pdf", width=13, height=7)
    print(p)
    dev.off()
    
    
    
    library(scales)
    hex <- hue_pal()(3)
    hex
    
    library(gridExtra)
    #把entrezid变为symbol
    gsea_res_symbol <- setReadable(gsea_res,"org.Hs.eg.db","ENTREZID")
    gsea_res_symbol_result <- gsea_res_symbol@result
    write.csv(gsea_res_symbol_result,file="gsea_res_symbol_result.csv")
    # 选择1:5条通路
    x <- gsea_res_symbol
    geneSetID <- rownames(KEGGList)
    
    # 提取NES，P值等信息
    pd1 <- x[geneSetID,]
    pd1 <- pd1[order(pd1$Description, decreasing=FALSE),]
    pd <- pd1[, c( "NES","pvalue", "p.adjust")]
    write.csv(pd,file="pd_result_down.csv")
    
    #pd <- pd[order(rownames(pd), decreasing=FALSE),]
    for (i in seq_len(ncol(pd))) {pd[, i] <- format(pd[, i], digits = 4)}
    
    # 通过修改table的主题来修改表格细节
    tt <- ttheme_minimal(base_size = 10,
                         core=list(#bg_params = list(fill = NA, col=NA),
                           fg_params=list(col=colorlist[1:length(rownames(KEGGList))])
                         )
    )
    
    tp <- tableGrob(pd,rows = NULL,theme = tt)
    
    # 修改表格每个格子的宽度和高度
    #tp$widths <- unit(rep(1.2,ncol(tp)), "cm")
    tp$heights <- unit(rep(0.4,nrow(tp)),"cm") # cell height
    pdf(file="GSEA.tumor.hallmark2_down.pdf", width=13, height=7)
    plot(tp)
    dev.off()
    
    p <- gseaplot2(gsea_res, geneSetID =  rownames(KEGGList),color = colorlist[1:length(rownames(KEGGList))])
    p[[1]] <- p[[1]]+
      annotation_custom(tp,
                        xmin = 2000,
                        xmax = 6000,
                        ymin = -0.3,
                        ymax = 0.1
      )+
      theme(plot.title = element_text(size = 5),
            legend.position = "top",
            legend.direction = "vertical"
      )
    
    
    pdf(file="GSEA.tumor.hallmark3_down.pdf", width=8, height=7)
    print(p)
    dev.off()
  }
 
}

