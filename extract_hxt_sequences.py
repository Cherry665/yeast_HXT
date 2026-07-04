import os
import glob

# 存放 *_filter.tsv 文件的文件夹路径
TSV_DIR = "../clinker/repeat" 

# 存放各菌株基因组 FASTA 文件的文件夹路径
FASTA_DIR = "../clinker/genomes" 

# 输出的合并 FASTA 文件名
OUTPUT_FASTA = "all_hxt_copies.fasta"

# 需要提取的目标基因 ID
TARGET_GENES = {"YJL219W"}

def load_fasta(fasta_path):
    """高效读取 FASTA 文件到字典中"""
    genome = {}
    with open(fasta_path, 'r') as f:
        chrom_id = None
        seq_parts = []
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if chrom_id:
                    genome[chrom_id] = "".join(seq_parts)
                chrom_id = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)
        if chrom_id:
            genome[chrom_id] = "".join(seq_parts)
    return genome

def reverse_complement(seq):
    """对负链序列进行反向互补处理"""
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A',
                  'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 
                  'N': 'N', 'n': 'n'}
    return "".join(complement.get(base, base) for base in reversed(seq))

def main():
    # 查找所有以 _filter.tsv 结尾的文件
    tsv_files = glob.glob(os.path.join(TSV_DIR, "*_filter.tsv"))
    if not tsv_files:
        print(f"未找到 *_filter.tsv 文件")
        return

    with open(OUTPUT_FASTA, 'w') as out_f:
        total_extracted = 0
        
        for tsv_path in tsv_files:
            # 从文件名中提取菌株名，例如 "AAA_filter.tsv" -> "AAA"
            base_name = os.path.basename(tsv_path)
            strain = base_name.replace("_filter.tsv", "")
            
            # 寻找该菌株对应的基因组 FASTA 文件
            fasta_path = None
            for ext in ['.fna']:
                p = os.path.join(FASTA_DIR, f"{strain}{ext}")
                if os.path.exists(p):
                    fasta_path = p
                    break
            
            if not fasta_path:
                print(f"未找到菌株 {strain} 的基因组 FASTA 文件，已跳过该菌株。")
                continue
            
            # 加载该菌株的基因组
            genome = load_fasta(fasta_path)
            
            # 读取 TSV 文件并提取目标基因
            copy_idx = 1
            with open(tsv_path, 'r') as tsv_f:
                for line in tsv_f:
                    if line.startswith('#') or not line.strip():
                        continue
                    parts = line.strip().split('\t')
                    
                    ref_gene = parts[0] # 基因名
                    if ref_gene in TARGET_GENES:
                        strand = parts[2]   # 正负链
                        chrom = parts[5]    # 染色体名
                        start = int(parts[6])
                        end = int(parts[7])
                        
                        if chrom not in genome:
                            print(f" 在 {strain} 的基因组中未找到染色体 {chrom}")
                            continue
                        
                        # 转换成 Python 的切片坐标 
                        actual_start = min(start, end) - 1
                        actual_end = max(start, end)
                        
                        # 截取序列
                        gene_seq = genome[chrom][actual_start:actual_end]
                        
                        # 如果是负链，执行反向互补
                        if strand == '-':
                            gene_seq = reverse_complement(gene_seq)
                        
                        # 规范化命名 Header: >菌株名_参考基因_染色体_坐标_拷贝号
                        header = f">{strain}_{ref_gene}_{chrom}_{start}_{end}_copy{copy_idx}"
                        out_f.write(f"{header}\n{gene_seq}\n")
                        
                        copy_idx += 1
                        total_extracted += 1
                        
        print(f"共提取出 {total_extracted} 条 HXT 拷贝序列。")

if __name__ == "__main__":
    main()
