
#install.packages("scatterplot3d")

#加载包
library(limma)
library(ggplot2)
library(scatterplot3d)

#工作目录
setwd("D:/R/Self_test_transcriptome/cdd/pca")

#读入
dat <- readRDS("D:/R/Self_test_transcriptome/cdd/TPM_human.rds")
# dat <- dat[,c(2,8:19)]
# dat <- aggregate( . ~ gene_name,data=dat, max)
# rownames(dat) <- dat[,1]
# dat <- dat[,-1]
colnames(dat) <- gsub("_counts", "", colnames(dat))
rt <- t(dat)
rt <- as.data.frame(rt)

#获取分组信息
risk=as.vector(c(rep("NC0", times=3),rep("NC4", times=3),rep("shNrf20", times=3),rep("shNrf24", times=3)))

#删除生存时间及状态,,风险得分及分组信息
data=rt


# 找出方差为0的列
zero_variance_columns <- which(apply(data, 2, var) == 0)

# 如果存在方差为0的列，则移除它们
if (length(zero_variance_columns) > 0) {
  data <- data[, -zero_variance_columns]
}

# 进行PCA分析
data.pca <- prcomp(data, scale. = TRUE)



#PCA分析
data.pca=prcomp(data, scale. = TRUE)
pcaPredict=predict(data.pca)

#绘制图形
PCA=data.frame(PC1=pcaPredict[,1], PC2=pcaPredict[,2], risk=risk)
PCA.mean=aggregate(PCA[,1:2], list(risk=PCA$risk), mean)

#画图2d
pdf(file="PCA.2d.pdf", width=4.6, height=4)
p <- ggplot(data = PCA, aes(PC1, PC2)) + geom_point(aes(color=risk, shape=risk)) +
  scale_colour_manual(name="risk", values =c('#009933','#FDDCA9','#AD8BC9','blue4'))+
  theme_bw()+
  labs(title =" ")+
  theme(plot.margin=unit(rep(1.5,4),'lines'), plot.title = element_text(hjust=0.5))+
  annotate("text",x=PCA.mean$PC1, y=PCA.mean$PC2, label=PCA.mean$risk, cex=4)+theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
p
dev.off()

# #画图3d
# color=ifelse(risk=="high","DarkOrchid","Orange2")
# pdf(file="PCA.3d.pdf", width=7, height=7)
# par(oma=c(1,1,2.5,1))
# s3d=scatterplot3d(pcaPredict[,1:3], pch = 16, color=color, angle=60)
# legend("top", legend = c("High risk","Low risk"),pch = 16, inset = -0.2, box.col="white", xpd = TRUE, horiz = TRUE,col=c("DarkOrchid","Orange2"))
# dev.off()
