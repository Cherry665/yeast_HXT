import pandas as pd
import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

# 读取数据与蒙特卡洛抽样
df = pd.read_csv("HXT_PA_matrix.csv", index_col=0)
strains = df.columns.tolist()
num_strains = len(strains)

iterations = 5000
pan_mean = []
pan_std = []
np.random.seed(42)

for k in range(1, num_strains + 1):
    k_pan = []
    for _ in range(iterations):
        sampled = np.random.choice(strains, k, replace=False)
        sub_df = df[list(sampled)]
        k_pan.append((sub_df.sum(axis=1) > 0).sum())
    pan_mean.append(np.mean(k_pan))
    pan_std.append(np.std(k_pan))

pan_mean = np.array(pan_mean)
N_vals = np.array(range(1, num_strains + 1))

# 拟合总泛基因组
def heaps_total(N, k, gamma):
    return k * (N ** gamma)

popt_tot, _ = curve_fit(heaps_total, N_vals, pan_mean, p0=[20.0, 0.5])
k_tot, gamma_tot = popt_tot

plt.errorbar(N_vals, pan_mean, yerr=pan_std, fmt='o', color='#7570b3', 
             capsize=0, markersize=1.5, elinewidth=0.3, alpha=0.4,
             label='Empirical Total Clusters (with Std Dev)', zorder=1)

N_dense_tot = np.linspace(1, num_strains, 100)
# zorder=3 确保拟合的红线画在最上层
plt.plot(N_dense_tot, heaps_total(N_dense_tot, k_tot, gamma_tot), color='#e7298a', 
         linewidth=2, label=f"Fit: $N_{{pan}} = {k_tot:.2f} \\times N^{{{gamma_tot:.2f}}}$", zorder=3)

plt.xlabel('Number of Genomes ($N$)', fontsize=12)
plt.ylabel('Number of HXT Clusters (Pan-HXT Family Size)', fontsize=12)
plt.title("HXT Family pan-genome saturation", fontsize=14)
plt.grid(True, linestyle='--', alpha=0.5)
plt.legend(fontsize=11)

ax = plt.gca()
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig("Pan_HXT_fit.png", dpi=300)