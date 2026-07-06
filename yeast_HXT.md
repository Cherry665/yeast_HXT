## 不同 clades CNV 分布
```bash
mkdir -p copy_num
cd copy_num
grep -E "^(gene|YJL219W|YOL156W)(\b|\t)" gene_by_strain_CN_mean.tsv > HXT9,11_copy_num.tsv

# 整合
awk -F '\t' 'BEGIN { OFS="\t" }
NR==FNR {
    if (FNR == 1) {
        for (i = 2; i <= NF; i++) strains[i] = $i
    } else {
        gene = $1
        for (i = 2; i <= NF; i++) data[strains[i], gene] = $i
    }
    next
}
{
    if (FNR == 1) {
        print $0, "YJL219W", "YOL156W"
    } else {
        strain = $1
        v1 = ((strain, "YJL219W") in data) ? data[strain, "YJL219W"] : "NA"
        v2 = ((strain, "YOL156W") in data) ? data[strain, "YOL156W"] : "NA"
        print $0, v1, v2
    }
}' HXT9,11_copy_num.tsv clades.txt > clades_copynum_643.tsv

sed -i 's/YJL219W/HXT9/' clades_copynum_643.tsv
sed -i 's/YOL156W/HXT11/' clades_copynum_643.tsv

# 绘图
python3 CNV_dstribution.py
```

## phewas
```bash
# 基因名 mapping
awk -F'\t' '
BEGIN { OFS="\t" }
NR==FNR {
    gsub(/\r/, "", $3) 
    if ($3 != "NA" && $3 != "GENENAME") {
        map[$1] = $3    
    }
    next
}
{
    if ($1 in map) {
        $1 = map[$1]    
    }
    print $0            
}
' SGD_Mapping.tsv PheWAS_carbohydrate_metabolism.tsv > PheWAS_carbohydrate_metabolism_mapped.tsv
```

## 提取 tblastn 结果
```bash
cd /scratch/wangq/cl/yeast/hxt
mkdir -p hxt9/blastn
mkdir -p hxt9/pgr
for f in /scratch/wangq/cl/yeast/hxt/genome_blast/02_tblastn_raw/*.Final.fasta.tblastn.tsv; 
    do [ -f "$f" ] && awk '$1=="YJL219W"' "$f" > hxt9/blastn/"$(basename "$f" .Final.fasta.tblastn.tsv)_HXT9_blastn.tsv"; 
done

for f in /scratch/wangq/cl/yeast/hxt/repeat/*/*_filter.tsv; 
    do [ -f "$f" ] && strain=$(basename "$f" _filter.tsv) && awk '$1=="YJL219W"' "$f" > hxt9/pgr/"${strain}_HXT9_pgr.tsv"; 
done

mkdir -p hxt11/blastn
mkdir -p hxt11/pgr
for f in /scratch/wangq/cl/yeast/hxt/genome_blast/02_tblastn_raw/*.Final.fasta.tblastn.tsv; 
    do [ -f "$f" ] && awk '$1=="YOL156W"' "$f" > hxt11/blastn/"$(basename "$f" .Final.fasta.tblastn.tsv)_HXT11_blastn.tsv"; 
done

for f in /scratch/wangq/cl/yeast/hxt/repeat/*/*_filter.tsv; 
    do [ -f "$f" ] && strain=$(basename "$f" _filter.tsv) && awk '$1=="YOL156W"' "$f" > hxt11/pgr/"${strain}_HXT11_pgr.tsv"; 
done
```

## clinker
```bash
cd ~/yeast_HXT/clinker
# 提取基因在染色体上的位置
mkdir -p HXT9_loc

for file in repeat/*_filter.tsv; do
    strain=$(basename "$file" _filter.tsv)
    if grep -q "YJL219W" "$file"; then
        awk -F'\t' '$1=="YJL219W" {
            print $6"("$3"):"$7"-"$8
        }' "$file" > HXT9_loc/"${strain}_location.rg"
    fi
done

# 生成 clinker 输入文件
for file in HXT9_loc/*_location.rg; do
    strain=$(basename "$file" _location.rg)
    python extract_hxt_loc.py -r HXT9_loc/${strain}_location.rg -g Annotations_gff3/${strain}.nuclear_genome.Final.gff3 -f genomes/${strain}.fna -p ${strain} -o clinker_input_HXT9/${strain}/
done

# S288C
awk -F'\t' '$3=="gene" && $9 ~ /ID=YJL219W/ {print $1":"$4"-"$5}' S288C/S288C.gff3 > S288C/S288C_hxt9.rg

python extract_hxt_loc.py -r S288C/S288C_hxt9.rg -g S288C/S288C.gff3 -f S288C/S288C.fna -p S288C_hxt9 -o clinker_input_HXT9/S288C/ -fg 5

cp clinker_input_HXT11/S288C/S288C_hxt11.fasta clinker_input_HXT9/S288C/

# 拆分拷贝
for file in clinker_input_HXT9/*/*.gff3; do
    if [[ "$file" == *S288C* ]]; then 
        continue; 
    fi
    strain_dir=$(dirname "$file")
    python split_copies.py ${strain_dir}
done

# 修复没有 ID 的行
for f in clinker_input_HXT9/*/*.gff3; do
    awk -F'\t' 'BEGIN{OFS="\t"} 
    /^#/{print;next} 
    $9 !~ /ID=/{ 
        if(match($9,/Name=[^;]+/)) {
            n=substr($9,RSTART+5,RLENGTH-5)
        } else if(match($9,/Parent=[^;]+/)) {
            n=substr($9,RSTART+7,RLENGTH-7)"_cds"
        } else {
            n="id_"NR
        }
        $9="ID="n";"$9 
    } {print}' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
done

# 执行 clinker
mkdir -p clinker_results_hxt9
for dir in clinker_input_HXT9/*/ ; do
    strain=$(basename "$dir")
    if [[ "$strain" == *S288C* ]]; then 
        continue;
    fi
    echo ">>>> 正在并列分析菌株: ${strain} <<<<"
    clinker clinker_input_HXT9/S288C/S288C_hxt9.gff3 \
            clinker_input_HXT9/S288C/S288C_hxt11.gff3 \
            clinker_input_HXT9/${strain}/${strain}_copy*.gff3 \
            -ufo \
            -p clinker_results_hxt9/${strain}_vs_S288C_9_11.html \
            -j 8
done
```

## HXT9/11 tree
```bash
cd ~/yeast_HXT/
mkdir -p tree
cd tree

# 提取所有菌株中的 HXT9/11 序列
python3 extract_hxt_sequences.py
cd ..
grep -E "YJL219W|YOL156W" clinker/S288C/S288C.gff3 | grep -w "gene"
# chrX    SGD     gene    19497   21200   .       +       .       ID=YJL219W;Name=YJL219W;gene=HXT9;
# chrXV   SGD     gene    25273   26976   .       +       .       ID=YOL156W;Name=YOL156W;gene=HXT11;
samtools faidx clinker/S288C/S288C.fna chrX:19497-21200 > tree/hxt9.fa
samtools faidx clinker/S288C/S288C.fna chrXV:25273-26976 > tree/hxt11.fa

cd tree
sed -i 's/>chrX:19497-21200/>S288C_YJL219W_HXT9/' hxt9.fa
sed -i 's/>chrXV:25273-26976/>S288C_YOL156W_HXT11/' hxt11.fa

cat hxt9.fa >> all_hxt_copies.fasta
cat hxt11.fa >> all_hxt_copies.fasta

# 外群（Saccharomyces_paradoxus）
grep -E "HXT9" Saccharomyces_paradoxus.gff | grep -w "gene"
# NC_047496.1     RefSeq  gene    12552   14249
samtools faidx Saccharomyces_paradoxus.fna NC_047496.1:12552-14249 > Saccharomyces_paradoxus_hxt9.fa
sed -i 's/>NC_047496.1:12552-14249/>Saccharomyces_paradoxus_HXT9/' Saccharomyces_paradoxus_hxt9.fa
cat Saccharomyces_paradoxus_hxt9.fa >> all_hxt_copies.fasta

# 序列比对与建树
mafft --localpair --maxiterate 1000 all_hxt_copies.fasta > all_hxt_aligned.fasta
# FastTree -nt -gtr < all_hxt_aligned.fasta > hxt_sapa.newick
iqtree3 -s all_hxt_aligned.fasta -m MFP -bb 1000 -nt AUTO

nw_reroot  all_hxt_aligned.fasta.treefile Saccharomyces_paradoxus_HXT9 > hxt_sapa_reroot_ML.treefile
```

## HGT search
```bash
cd ~/yeast_HXT/
mkdir -p HGT
cd HGT

# 下载马克斯克鲁维酵母（Kluyveromyces marxianus，GCA_001417885.1）、仙人掌汉森酵母（Hanseniaspora opuntiae，GCA_001749795.1）、汉斯德巴氏酵母（Debaryomyces hansenii，GCA_000006445.2）和粟酒裂殖酵母 (Schizosaccharomyces pombe，GCA_000002945.3)序列文件
# 提取 S288C HXT9 蛋白序列
awk '/^>YJL219W/{p=1;print;next} /^>/{p=0} p' ../clinker/S288C/S288C.faa > S288C_YJL219W.faa

# 提取所有菌株 YJL219W 蛋白序列
python3 extract_protein.py

# 利用 S288C HXT9 蛋白序列进行 blastp，找到并提取四个酵母中和 S288C 中 YJL219W 相似度最高的基因
python3 extract_distant_homologs.py
rm db*

cat distant_homologs.faa S288C_YJL219W.faa YJL219W_extracted_proteins.faa > all.faa

# 序列比对、修剪与建树
mafft --auto all.faa > all_aligned.fasta
trimal -in all_aligned.fasta -out all_trimmed.fasta -automated1
iqtree3 -s all_trimmed.fasta -m MFP -bb 1000 -nt AUTO
nw_reroot  all_trimmed.fasta.treefile S_pombe_CAA21117.1 > hxt_HGT_reroot_ML.treefile
```

## HXT family
```bash
cd ~/yeast_HXT/
mkdir -p HXT_family/tree
cd HXT_family

# 提取 S288C HXT 家族蛋白序列并修改描述行
cd tree
awk '/^>/ {if ($2 ~ /^HXT([1-9]|1[0-7])$/) {p=1; print; next} else {p=0}} p' S288C.faa > S288C_HXT1_17.faa
awk '/^>/ {print $1, $2; next} {print}' S288C_HXT1_17.faa > tmp.faa && mv tmp.faa S288C_HXT1_17.faa
sed -i '/^>/s/ /_/' S288C_HXT1_17.faa
mv S288C_HXT1_17.faa ./tree

# 序列比对、修剪与建树
mafft --auto S288C_HXT1_17.faa > S288C_HXT1_17_aligned.fasta
trimal -in S288C_HXT1_17_aligned.fasta -out S288C_HXT1_17_trimmed.fasta -automated1
iqtree3 -s S288C_HXT1_17_trimmed.fasta -m MFP -bb 1000 -nt AUTO -st AA

# HMM
mkdir -p HXT_family/hmm
cd hmm
# 下载共有的 model -- Sugar_tr
wget https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF00083?annotation=hmm -O Sugar_tr.hmm.gz
gzip -d Sugar_tr.hmm.gz
# 基于隐马尔可夫模型（HMM）在 S288C 蛋白序列中搜索同源基因，第 1 次 HMM 扫描
hmmsearch --tblout r1_hits.txt Sugar_tr.hmm ../S288C.faa
# 过滤（E-value < 1e-20）并提取蛋白序列 ID
grep -v '^#' r1_hits.txt | awk '$5 < 1e-20 {print $1}' > r1_ids.txt
# 提取对应的蛋白质序列
hnsm some ../S288C.faa r1_ids.txt -o r1_seqs.fa
# 多序列比对
mafft --auto r1_seqs.fa > r1_aligned.fa
# 根据比对结果，构建 S288C HXT_v1.hmm 模型
hmmbuild HXT_v1.hmm r1_aligned.fa

# 第 2 次 HMM 扫描
hmmsearch --tblout r2_hits.txt HXT_v1.hmm ../S288C.faa
grep -v '^#' r2_hits.txt | awk '$5 < 1e-115 {print $1}' > r2_ids.txt
hnsm some ../S288C.faa r2_ids.txt -o r2_seqs.fa
mafft --auto r2_seqs.fa > r2_aligned.fa
hmmbuild HXT_v2.hmm r2_aligned.fa

# 第 3 次 HMM 扫描
hmmsearch --tblout r3_final_hits.txt HXT_v2.hmm ../S288C.faa
grep -v '^#' r3_final_hits.txt | awk '$5 < 1e-115 {print $1, $5}' > s288c_hxt_final_list.txt
grep -v '^#' r3_final_hits.txt | awk '$5 < 1e-115 {print $1}' > s288c_hxt_final_ids.txt
hnsm some ../S288C.faa s288c_hxt_final_ids.txt -o s288c_hxt_final_seqs.fa

# 建树
mafft --auto s288c_hxt_final_seqs.fa > s288c_hxt_final_seqs_aligned.fasta
trimal -in s288c_hxt_final_seqs_aligned.fasta -out s288c_hxt_final_seqs_trimmed.fasta -automated1
awk -F'\t' 'NR==FNR {sub(/\r$/,"",$3); if($3!="NA") map[$1]=$3; next} /^>/ {id=substr($1,2); if(id in map) $1=$1"_"map[id]} {print}' ../SGD_Mapping.tsv s288c_hxt_final_seqs_trimmed.fasta > s288c_hxt_final_seqs_trimmed_mapped.fasta
iqtree3 -s s288c_hxt_final_seqs_trimmed_mapped.fasta -m MFP -bb 1000 -nt AUTO -st AA


mkdir -p HXT_family/subtree
cd HXT_family

# 提取每个 clade 的菌株名单
## 循环处理每一个 Clade
tail -n +2 strain_info.txt | awk -F'\t' '{print $2}' | sort -u | while read -r clade; do
    ## 如果整行为空则跳过
    if [ -z "$clade" ]; then continue; fi
    ## 提取当前 Clade 的所有菌株名单并排序
    tail -n +2 strain_info.txt | awk -F'\t' -v c="$clade" '$2==c {print $1}' | sort > subtree/$clade"_namelist.txt"
done

# 将物种树还原成距离矩阵
pgr nwk distance busco_S_cerevisiae_strain_tree_859.newick --mode pairwise -I > subtree/species_distance.tsv

# 过滤出每个 clade 的距离矩阵
for namelist in subtree/*_namelist.txt; do
    clade=$(basename "$namelist" _namelist.txt)
    awk 'NR==FNR {list[$1]; next} ($1 in list) && ($2 in list)' "$namelist" subtree/species_distance.tsv > subtree/${clade}_distance.tsv
done

# 寻找代表菌株
echo -e "Clade\tMedoid_Strain\tAvg_Distance" > subtree/all_clades_medoids.tsv
for matrix in subtree/*_distance.tsv; do
    # 排除刚建好的总表文件本身，防止它误入循环
    if [[ "$matrix" == *"all_clades_medoids.tsv"* ]]; then continue; fi
    
    # 提取 Clade 的名字（例如把 subtree/wild_distance.tsv 变成 wild）
    clade=$(basename "$matrix" _distance.tsv)
    
    # 执行你给出的 awk + sort + head 核心流水线，并把胜出者的“名字”和“平均距离”存入临时变量
    res=$(awk '{sum[$1]+=$3; count[$1]++} END {for (strain in sum) print strain, sum[strain]/count[strain]}' "$matrix" | sort -k2,2n | head -n 1)
    
    # 把变量拆解成具体的菌株 ID 和数值
    strain_id=$(echo "$res" | awk '{print $1}')
    avg_dist=$(echo "$res" | awk '{print $2}')
    
    # 顺手把结果漂亮地追加到总表里
    echo -e "${clade}\t${strain_id}\t${avg_dist}" >> subtree/all_clades_medoids.tsv
done

# 3. 大功告成，直接在终端把最终的荣耀榜打印出来
echo -e "\n📊 [11个Clade代表株筛选完成] 最终汇总结果如下："
cat subtree/all_clades_medoids.tsv
```