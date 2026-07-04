library(ggplot2)
library(dplyr)

# 读取数据
df <- read.table("clades_copynum_611.tsv", header = TRUE, sep = "\t")

# 定义顺序和颜色
order <- c('wild', 'African_beer', 'African_palm_wine', 'Ale_beer', 'sake',
           'Mexican_agave', 'West_African_cocoa', 'French_dairy',
           'brazilian_bioethanol', 'Mosaic_beer', 'European_wine')

colors <- c('wild'='#999999', 'African_beer'='#2E8B57', 'African_palm_wine'='#DAA520',
            'Ale_beer'='#C0C0C0', 'sake'='#A9A9A9', 'Mexican_agave'='#5F9EA0',
            'West_African_cocoa'='#8B4513', 'French_dairy'='#DEB887',
            'brazilian_bioethanol'='#D3D3D3', 'Mosaic_beer'='#90EE90',
            'European_wine'='#DC143C')

# 将 Clades 转为因子，固定顺序
df$Clades <- factor(df$Clades, levels = order)

# 绘图
ggplot(df, aes(x = Clades, y = HXT11, fill = Clades)) +
  geom_violin(trim = FALSE, width = 0.8, size = 0.3) +
  geom_boxplot(width = 0.1, outlier.size = 0.5, fill = "white", alpha = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "red") +
  scale_fill_manual(values = colors) +
   scale_y_continuous(limits = c(-1, 10)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray") +
  labs(x = NULL, y = "HXT9_CNV") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none"
  )

ggsave("HXT11_cnv.png", width = 12, height = 7, dpi = 300)