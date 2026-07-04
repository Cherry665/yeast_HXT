import sys
import re
import os
import argparse
from collections import defaultdict

def parse_fasta(fasta_file):
    """解析 FASTA 文件"""
    sequences = {}
    curr_id = None
    curr_seq = []
    with open(fasta_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if curr_id:
                    sequences[curr_id] = "".join(curr_seq)
                curr_id = line.split()[0][1:]
                curr_seq = []
            else:
                curr_seq.append(line)
        if curr_id:
            sequences[curr_id] = "".join(curr_seq)
    return sequences

def parse_gff3(gff_file):
    """解析 GFF3 文件并建立父子关系"""
    genes_by_chrom = defaultdict(list)
    lines_by_parent = defaultdict(list)
    gene_info = {}

    with open(gff_file, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.strip().split('\t')
            if len(cols) < 9: continue
            
            chrom, _, ftype, start, end, _, _, _, attrs = cols
            try:
                start, end = int(start), int(end)
            except ValueError:
                continue
            
            feat_id = re.search(r'ID=([^;]+)', attrs)
            parent_id = re.search(r'Parent=([^;]+)', attrs)
            feat_id = feat_id.group(1) if feat_id else None
            parent_id = parent_id.group(1) if parent_id else None

            if ftype == 'gene':
                genes_by_chrom[chrom].append({'id': feat_id, 'start': start, 'end': end})
                gene_info[feat_id] = [line]
            else:
                if parent_id:
                    lines_by_parent[parent_id].append((feat_id, line))

    def get_all_children(pid):
        results = []
        for cid, line in lines_by_parent.get(pid, []):
            results.append(line)
            if cid:
                results.extend(get_all_children(cid))
        return results

    full_annotations = {}
    for gid in gene_info:
        full_annotations[gid] = gene_info[gid] + get_all_children(gid)

    for chrom in genes_by_chrom:
        genes_by_chrom[chrom].sort(key=lambda x: x['start'])

    return genes_by_chrom, full_annotations

def get_actual_range(gff_lines):
    """从一组 GFF 行中提取绝对的最小和最大坐标"""
    coords = []
    for line in gff_lines:
        cols = line.strip().split('\t')
        if len(cols) >= 5:
            coords.append(int(cols[3]))
            coords.append(int(cols[4]))
    return min(coords), max(coords)

def shift_gff_coordinates(gff_lines, offset, new_chrom_name):
    """平移坐标并更新染色体名"""
    new_lines = []
    for line in gff_lines:
        cols = line.strip().split('\t')
        start = int(cols[3])
        end = int(cols[4])
        
        cols[0] = new_chrom_name
        cols[3] = str(start - offset + 1)
        cols[4] = str(end - offset + 1)
        new_lines.append("\t".join(cols) + "\n")
    return new_lines

def main():
    parser = argparse.ArgumentParser(description="整合提取基因组特定区域")
    parser.add_argument("-r", "--region", required=True, help="位置列表文件 (.rg)")
    parser.add_argument("-g", "--gff", required=True, help="GFF3 文件")
    parser.add_argument("-f", "--fasta", required=True, help="FASTA 文件")
    parser.add_argument("-p", "--prefix", default="output", help="输出文件前缀")
    parser.add_argument("-o", "--outdir", default="results", help="输出目录")
    parser.add_argument("-fg", "--flank_genes", type=int, default=2, help="两侧延伸的基因数量 (默认 2)")
    parser.add_argument("-b", "--buffer", type=int, default=0, help="两端额外延伸的碱基 bp 长度 (默认 0)")
    
    args = parser.parse_args()

    if not os.path.exists(args.outdir):
        os.makedirs(args.outdir)
    
    print("Reading files...")
    sequences = parse_fasta(args.fasta)
    genes_by_chrom, full_annotations = parse_gff3(args.gff)

    target_indices_per_chrom = defaultdict(set)
    mapping_results = []

    with open(args.region, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            match = re.match(r'^([^\(]+)(?:\([+-]\))?:(\d+)-(\d+)', line)
            if not match: continue
            
            chrom, rg_start, rg_end = match.groups()
            rg_mid = (int(rg_start) + int(rg_end)) / 2

            if chrom not in genes_by_chrom:
                continue

            chrom_genes = genes_by_chrom[chrom]
            target_idx = -1
            min_dist = float('inf')
            
            for i, gene in enumerate(chrom_genes):
                gene_mid = (gene['start'] + gene['end']) / 2
                dist = abs(gene_mid - rg_mid)
                if dist < min_dist:
                    min_dist = dist
                    target_idx = i

            if target_idx != -1:
                target_indices_per_chrom[chrom].add(target_idx)
                mapping_results.append(f"{line}\t{chrom_genes[target_idx]['id']}")
    
    prefix = args.prefix
    out_map_file = os.path.join(args.outdir, f"{prefix}_target_gene_id.txt")
    out_fa_path = os.path.join(args.outdir, f"{prefix}.fasta")
    out_gff_path = os.path.join(args.outdir, f"{prefix}.gff3")
    
    with open(out_map_file, "w") as f:
        f.write("\n".join(mapping_results) + "\n")

    with open(out_fa_path, 'w') as out_fa, open(out_gff_path, 'w') as out_gff:
        out_gff.write("##gff-version 3\n")
        
        for chrom in sorted(target_indices_per_chrom.keys()):
            indices = sorted(list(target_indices_per_chrom[chrom]))
            
            first_idx = max(0, indices[0] - args.flank_genes)
            last_idx = min(len(genes_by_chrom[chrom]) - 1, indices[-1] + args.flank_genes)
            
            selected_genes = genes_by_chrom[chrom][first_idx : last_idx + 1]
            
            all_lines = []
            for g in selected_genes:
                all_lines.extend(full_annotations[g['id']])
            
            abs_min, abs_max = get_actual_range(all_lines)
            
            chrom_len = len(sequences[chrom]) if chrom in sequences else abs_max
            abs_min = max(1, abs_min - args.buffer)
            abs_max = min(chrom_len, abs_max + args.buffer)
            
            region_name = f"{chrom}_{abs_min}_{abs_max}"
            
            if chrom in sequences:
                sub_seq = sequences[chrom][abs_min-1 : abs_max]
                out_fa.write(f">{region_name}\n{sub_seq}\n")
            
            for g in selected_genes:
                shifted = shift_gff_coordinates(full_annotations[g['id']], abs_min, region_name)
                for l in shifted:
                    out_gff.write(l)

    print(f"Success. Files generated in {args.outdir}")

if __name__ == "__main__":
    main()