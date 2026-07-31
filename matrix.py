import pandas as pd
from collections import defaultdict

# 记录每个 Cluster 中包含了哪些菌株
clusters = defaultdict(set)

# 读取 MMseqs2 的 TSV 文件
with open("fam88_cluster.tsv", "r") as f:
    for line in f:
        rep_seq, member_seq = line.strip().split('\t')

        parts = member_seq.split('_')
        strain_name = "_".join(parts[:-1]) 
        clusters[rep_seq].add(strain_name)

strains = sorted(list(set([strain for strain_set in clusters.values() for strain in strain_set])))

# 构建 0/1 矩阵
matrix_data = {}
for i, (cluster_id, cluster_strains) in enumerate(clusters.items(), start=1):
    new_cluster_name = f"cluster{i}"
    matrix_data[new_cluster_name] = {strain: 1 if strain in cluster_strains else 0 for strain in strains}

df = pd.DataFrame.from_dict(matrix_data, orient='index')
df.to_csv("HXT_PA_matrix.csv")