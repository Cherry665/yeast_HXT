import sys
from pathlib import Path

if len(sys.argv) < 2:
    sys.exit(1)

target_dir = Path(sys.argv[1])
strain_name = target_dir.name
gff_path = target_dir / f"{strain_name}.gff3"
fasta_path = target_dir / f"{strain_name}.fasta"

if not gff_path.exists() or not fasta_path.exists():
    print(f"错误: 在 {target_dir} 中找不到对应的 gff3 或 fasta 文件！")
    sys.exit(1)

# 读取 FASTA 文件并按序列 ID 分组
fasta_dict = {}
current_id = None
current_seq = []
with open(fasta_path) as f:
    for line in f:
        if line.startswith('>'):
            if current_id:
                fasta_dict[current_id] = "".join(current_seq)
            current_id = line.strip().split()[0][1:]
            current_seq = []
        else:
            current_seq.append(line)
    if current_id:
        fasta_dict[current_id] = "".join(current_seq)

# 读取 GFF 文件并按第一列序列 ID 分组
gff_dict = {}
with open(gff_path) as f:
    for line in f:
        if line.startswith('#') or not line.strip():
            continue
        parts = line.split('\t')
        seq_id = parts[0]
        if seq_id not in gff_dict:
            gff_dict[seq_id] = []
        gff_dict[seq_id].append(line)

# 写出拆分后的文件
print(f"菌株 {strain_name} 共检测到 {len(gff_dict)} 个独立拷贝区域，正在拆分...")
for idx, seq_id in enumerate(gff_dict.keys(), 1):
    copy_label = f"{strain_name}_copy{idx}"
    out_gff = target_dir / f"{copy_label}.gff3"
    out_fa = target_dir / f"{copy_label}.fasta"
    
    with open(out_gff, 'w') as f:
        f.write("##gff-version 3\n")
        f.writelines(gff_dict[seq_id])
        
    with open(out_fa, 'w') as f:
        if seq_id in fasta_dict:
            f.write(f">{seq_id}\n{fasta_dict[seq_id]}")
        else:
            # 兼容处理表头微小差异
            for fid in fasta_dict:
                if fid in seq_id or seq_id in fid:
                    f.write(f">{fid}\n{fasta_dict[fid]}")
                    break
    print(f"  已生成拷贝 {idx}: {out_gff.name}")
