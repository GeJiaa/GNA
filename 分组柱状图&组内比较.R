setwd("D:/R/Self_test_transcriptome/cdd/expression")


dat <- readRDS(paste("D:/R/Self_test_transcriptome/cdd/all_data_count_human.rds",sep=''))
dat <- dat[]
#dat$name <- rownames(dat)
dat_immu <- t(dat)
dat_immu <- dat_immu[,colnames(dat_immu) %in% c("NFE2L2", "HMOX1", "SLC7A11" ,"NQO1")]

NC0 <- c("NC0_1","NC0_2","NC0_3")
NC4 <- c("NC4_1","NC4_2","NC4_3")
shNrf20 <- c("shNrf20_1","shNrf20_2","shNrf20_3")
shNrf24 <- c("shNrf24_1","shNrf24_2","shNrf24_3")

cluster <- data.frame(V1 = colnames(dat),V2 = c(rep("NC0", times=3),rep("NC4", times=3),rep("shNrf20", times=3),rep("shNrf24", times=3)))
rownames(cluster) <- cluster$V1


all_name <- names(which(table(c(rownames(dat_immu),cluster[,1] ))==2))


dat_cluster <- cluster[match(all_name,cluster[,1]),]

dat_im <- dat_immu[match(all_name,rownames(dat_immu)),]
dat_im <- as.data.frame(dat_im)
#colnames(dat_im) <- "A549"

dat_cluster <- dat_cluster[c('V2')]

dat <- data.frame()
for(coln in colnames(dat_im))
{
  for(i in all_name)
  {
    dat <- rbind(dat,c(coln,dat_cluster[match(i,rownames(dat_cluster)),],dat_im[c(coln)][match(i,rownames(dat_im)),]))
  }
}

dat[,3] = as.numeric(dat[,3])
#dat[,3] <- log(dat[,3]+1)

colnames(dat) <- c("Cell","Group","Value")


library(ggpubr)
compare_means(Value ~ Group, data = dat, group.by = "Cell",method = "anova")

pdf(paste("cluster_4genes.pdf",sep=''),width=5 ,height = 5.5)
p <- ggboxplot(dat, x = "Cell", y = "Value",
               color = "Group", palette = c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"), 
               add = "jitter") # palette可以按照期刊选择相应的配色，如"npg"等 #,x.text.angle=60
p <- p+xlab(" ")+ylab("Expression Value")
p <- p + stat_compare_means(aes(group = Group), label = "p.signif",method = "anova")
p
#print(p)
dev.off()


pdf(paste("4genes0.pdf",sep=''),width=10 ,height = 15.5)
p <- ggplot(dat,aes(x=Cell,y=Value,fill=Group))+
  geom_bar(stat = 'identity', 
           #柱状图位置并排:
           position = 'dodge', #使用position=position_dodge(width=0.9),可使组内柱子间隔,自行试一下。
           width = 0.8,      #设置柱子宽度,使变量之间分开
           color='black')+        
  geom_text(aes(label=Value),size=4,
            position = position_dodge(width = 0.8), #相应的注释宽度也调整
            vjust=-0.3)+    #调节注释高度    
  labs(x=NULL)+ 
  theme_bw(base_size = 18)+  
  theme(axis.text = element_text(colour = 'black'))
p
#print(p)
dev.off()


library(dplyr)
result <- dat %>%
  group_by(Cell, Group) %>%
  summarize(Mean_Value = mean(Value))
result$Cell <- factor(result$Cell, levels = c("NFE2L2", "HMOX1", "SLC7A11", "NQO1"))
dat_main <- result[order(result$Cell), ]
dat_main$Mean_Value <- round(dat_main$Mean_Value, 0)

pdf(paste("4genes.pdf",sep=''),width=12 ,height = 5)
p <- ggplot(dat_main,aes(x=Cell,y=Mean_Value,fill=Group))+
  geom_bar(stat = 'identity', 
           #柱状图位置并排:
           position = 'dodge', #使用position=position_dodge(width=0.9),可使组内柱子间隔,自行试一下。
           width = 0.8,      #设置柱子宽度,使变量之间分开
           color='black')+        
  geom_text(aes(label=Mean_Value),size=4,
            position = position_dodge(width = 0.8), #相应的注释宽度也调整
            vjust=-0.3)+    #调节注释高度    
  labs(x=NULL)+ 
  theme_bw(base_size = 18)+  
  theme(axis.text = element_text(colour = 'black'))
p
#print(p)
dev.off()


genename <- "NFE2L2"
dat1 <- dat[dat$Cell == genename,]
library(ggpubr)
#library(nrc)
compare_means(Value ~ Group, data = dat1, group.by = "Cell",method = "anova")

my_comparisons <- list(c("NC0", "NC4"),c("shNrf20", "shNrf24"),c("NC0", "shNrf20"), c("NC4", "shNrf24"))

pdf(paste("cluster_",genename,".pdf",sep=''),width=5 ,height = 5.5)
p <- ggplot(dat1, aes(x=Group, y=Value,color=Group)) +
  # 绘制箱线图
  geom_boxplot(aes(fill=Group),
               alpha=0.1)+ # 设置透明度
  # 绘制散点
  geom_jitter()+
  # 设置颜色
  scale_color_manual(values =  c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  scale_fill_manual(values = c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  # 设置主题
  theme_bw()+
  # 去除网格线
  theme(panel.grid = element_blank())


# p3 <- p + stat_compare_means(comparisons=my_comparisons,
#                              label.y = c(15.9,16, 15.8),
#                              method="wilcox.test"
# )
p4 <- p + stat_compare_means(comparisons=my_comparisons,
                             label.y = c(1500,1600, 1700, 1800),
                             method="t.test",
                             label="p.signif"
)+xlab(genename)+ylab("Expression Value")
p4
#print(p)
dev.off()




genename <- "HMOX1"
dat1 <- dat[dat$Cell == genename,]
library(ggpubr)
#library(nrc)
compare_means(Value ~ Group, data = dat1, group.by = "Cell",method = "anova")

my_comparisons <- list(c("NC0", "NC4"),c("shNrf20", "shNrf24"),c("NC0", "shNrf20"), c("NC4", "shNrf24"))

pdf(paste("cluster_",genename,".pdf",sep=''),width=5 ,height = 5.5)
p <- ggplot(dat1, aes(x=Group, y=Value,color=Group)) +
  # 绘制箱线图
  geom_boxplot(aes(fill=Group),
               alpha=0.1)+ # 设置透明度
  # 绘制散点
  geom_jitter()+
  # 设置颜色
  scale_color_manual(values =  c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  scale_fill_manual(values = c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  # 设置主题
  theme_bw()+
  # 去除网格线
  theme(panel.grid = element_blank())


# p3 <- p + stat_compare_means(comparisons=my_comparisons,
#                              label.y = c(15.9,16, 15.8),
#                              method="wilcox.test"
# )
p4 <- p + stat_compare_means(comparisons=my_comparisons,
                             label.y = c(2500,2700, 2900, 3100),
                             method="t.test",
                             label="p.signif"
)+xlab(genename)+ylab("Expression Value")
p4
#print(p)
dev.off()




genename <- "SLC7A11"
dat1 <- dat[dat$Cell == genename,]
library(ggpubr)
#library(nrc)
compare_means(Value ~ Group, data = dat1, group.by = "Cell",method = "anova")

my_comparisons <- list(c("NC0", "NC4"),c("shNrf20", "shNrf24"),c("NC0", "shNrf20"), c("NC4", "shNrf24"))

pdf(paste("cluster_",genename,".pdf",sep=''),width=5 ,height = 5.5)
p <- ggplot(dat1, aes(x=Group, y=Value,color=Group)) +
  # 绘制箱线图
  geom_boxplot(aes(fill=Group),
               alpha=0.1)+ # 设置透明度
  # 绘制散点
  geom_jitter()+
  # 设置颜色
  scale_color_manual(values =  c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  scale_fill_manual(values = c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  # 设置主题
  theme_bw()+
  # 去除网格线
  theme(panel.grid = element_blank())


# p3 <- p + stat_compare_means(comparisons=my_comparisons,
#                              label.y = c(15.9,16, 15.8),
#                              method="wilcox.test"
# )
p4 <- p + stat_compare_means(comparisons=my_comparisons,
                             label.y = c(4100,4400, 4700, 5000),
                             method="t.test",
                             label="p.signif"
)+xlab(genename)+ylab("Expression Value")
p4
#print(p)
dev.off()





genename <- "NQO1"
dat1 <- dat[dat$Cell == genename,]
library(ggpubr)
#library(nrc)
compare_means(Value ~ Group, data = dat1, group.by = "Cell",method = "anova")

my_comparisons <- list(c("NC0", "NC4"),c("shNrf20", "shNrf24"),c("NC0", "shNrf20"), c("NC4", "shNrf24"))

pdf(paste("cluster_",genename,".pdf",sep=''),width=5 ,height = 5.5)
p <- ggplot(dat1, aes(x=Group, y=Value,color=Group)) +
  # 绘制箱线图
  geom_boxplot(aes(fill=Group),
               alpha=0.1)+ # 设置透明度
  # 绘制散点
  geom_jitter()+
  # 设置颜色
  scale_color_manual(values =  c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  scale_fill_manual(values = c("#E64B35B2", "#4DBBD5B2" ,"#00A087B2", "#3C5488B2"))+
  # 设置主题
  theme_bw()+
  # 去除网格线
  theme(panel.grid = element_blank())


# p3 <- p + stat_compare_means(comparisons=my_comparisons,
#                              label.y = c(15.9,16, 15.8),
#                              method="wilcox.test"
# )
p4 <- p + stat_compare_means(comparisons=my_comparisons,
                             label.y = c(13000,14000, 15000, 16000),
                             method="t.test",
                             label="p.signif"
)+xlab(genename)+ylab("Expression Value")
p4
#print(p)
dev.off()

