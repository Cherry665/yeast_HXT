import pandas as pd
import seaborn as sns
import matplotlib
matplotlib.use('Agg') 
import matplotlib.pyplot as plt

# 1. 读取映射后的全数据
file_path = 'PheWAS_carbohydrate_metabolism_mapped.tsv'
df = pd.read_csv(file_path, sep='\t')

# 2. 将数据转换为二维矩阵
data_matrix = df.pivot_table(index='Phenotype', columns='Gene', values='Spearman_rho', aggfunc='mean')

# 3. 填充缺失值
data_matrix = data_matrix.fillna(0)

# 4. 设置绘图风格
sns.set_theme(style="white")
plt.rcParams['axes.unicode_minus'] = False 

# 5. 绘制双向聚类热图
g = sns.clustermap(
    data_matrix,
    cmap='RdBu_r',          
    center=0,               
    metric='euclidean',     
    method='average',       
    figsize=(18, 10),       
    cbar_kws={'label': 'Spearman rho (ρ)'},
    linewidths=0.02,        
    linecolor='gray'
)

# 6. 专门针对“全数据”优化标签显示
# X轴是基因
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=90, horizontalalignment='center', fontsize=5)

# Y轴是表型
plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0, fontsize=8)

# 7. 保存热图
output_file = 'PheWAS_carbohydrate_metabolism_mapped.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')

print(f"done")
print(f"当前矩阵维度: {data_matrix.shape[0]} 行(表型) x {data_matrix.shape[1]} 列(基因)")
print(f"图片已保存至: {output_file}")