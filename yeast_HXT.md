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

# hmmscan
wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gzip -d Pfam-A.hmm.gz
hmmpress Pfam-A.hmm

hmmscan --cpu 8 \
        --domtblout hxt_domain_architecture.txt \
        Pfam-A.hmm \
        S288C_HXT1_17.faa \
        > hmmscan_detail.log

python3 get_combinations.py
# YDL245C_HXT15        | Sugar_tr + MFS_1 + Pox_A14 + Pox_A14 + Pox_A14 + Pox_A14 + MFS_1 + DrpB
# YDR342C_HXT7         | Sugar_tr + MFS_1 + MFS_1
# YDR343C_HXT6         | Sugar_tr + MFS_1 + MFS_1
# YDR345C_HXT3         | Sugar_tr + MFS_1 + MFS_1
# YEL069C_HXT13        | Sugar_tr + MFS_1 + TRI12 + Pox_A14 + Pox_A14 + MFS_1 + Pox_A14 + DrpB
# YFL011W_HXT10        | Sugar_tr + MFS_1 + DUF4293 + DUF4293 + MFS_1
# YHR092C_HXT4         | Sugar_tr + MFS_1 + MFS_1
# YHR094C_HXT1         | Sugar_tr + MFS_1 + MFS_1
# YHR096C_HXT5         | Sugar_tr + MFS_1 + U83 + DUF4293 + U83 + DUF4293 + MFS_1
# YIL170W_HXT12        | Sugar_tr + MFS_1 + MFS_1
# YJL214W_HXT8         | Sugar_tr + MFS_1 + CaKB + MFS_1
# YJL219W_HXT9         | Sugar_tr + MFS_1 + MFS_1
# YJR158W_HXT16        | Sugar_tr + MFS_1 + Pox_A14 + Pox_A14 + Pox_A14 + Pox_A14 + MFS_1 + DrpB
# YMR011W_HXT2         | Sugar_tr + MFS_1 + DUF4293 + DUF4293 + DUF4293 + MFS_1
# YNL318C_HXT14        | Sugar_tr + MFS_1 + MFS_1
# YNR072W_HXT17        | Sugar_tr + MFS_1 + TRI12 + Pox_A14 + Pox_A14 + MFS_1 + Pox_A14 + DrpB
# YOL156W_HXT11        | Sugar_tr + MFS_1 + MFS_1

# blastp
mkdir -p blastp
cd blastp
# 以 HXT 家族 20 个基因为起始查询序列
hnsm some S288C.faa query_list.txt -o query_seq.fa
# 建立临时工作目录并建库
mkdir -p search_tmp
makeblastdb -in S288C.faa -dbtype prot -out search_tmp/s288c_db

# 第一轮 blastp
blastp -query query_seq.fa \
       -db search_tmp/s288c_db \
       -outfmt "6 qseqid sseqid pident qcovs evalue" \
       -num_threads 4 | \
awk '$5 <= 1e-10 {print $2}' | \
sort -u \
> search_tmp/r1_ids.txt
hnsm some S288C.faa search_tmp/r1_ids.txt -o search_tmp/r1_seqs.fa

# 第二轮 blastp
blastp -query search_tmp/r1_seqs.fa \
       -db search_tmp/s288c_db \
       -outfmt "6 qseqid sseqid pident qcovs evalue" \
       -num_threads 4 | \
awk '$5 <= 1e-10 {print $2}' | \
sort -u \
> search_tmp/r2_ids.txt
hnsm some S288C.faa search_tmp/r2_ids.txt -o search_tmp/r2_seqs.fa

# 第三轮 blastp
blastp -query search_tmp/r2_seqs.fa \
       -db search_tmp/s288c_db \
       -outfmt "6 qseqid sseqid pident qcovs evalue" \
       -num_threads 4 | \
awk '$5 <= 1e-10 {print $2}' | \
sort -u \
> search_tmp/r3_ids.txt
hnsm some S288C.faa search_tmp/r3_ids.txt -o search_tmp/r3_seqs.fa

# 最后进行一次 hmmsearch
hmmsearch --tblout search_tmp/hmm_hits.txt Sugar_tr.hmm search_tmp/r3_seqs.fa
grep -v '^#' search_tmp/hmm_hits.txt | awk '$5 < 1e-22 {print $1}' > search_tmp/hmm_ids.txt
hnsm some S288C.faa search_tmp/hmm_ids.txt -o s288c_hmm_seqs.fa

# 建树
mkdir -p tree
mafft --auto s288c_hmm_seqs.fa > tree/s288c_hmm_seqs_aligned.fasta
trimal -in tree/s288c_hmm_seqs_aligned.fasta -out tree/s288c_hmm_seqs_trimmed.fasta -automated1
awk -F'\t' 'NR==FNR {sub(/\r$/,"",$3); if($3!="NA") map[$1]=$3; next} /^>/ {id=substr($1,2); if(id in map) $1=$1"_"map[id]} {print}' SGD_Mapping.tsv tree/s288c_hmm_seqs_trimmed.fasta > tree/s288c_hmm_seqs_trimmed_mapped.fasta
iqtree3 -s tree/s288c_hmm_seqs_trimmed_mapped.fasta -m MFP -bb 1000 -nt AUTO -st AA

mkdir -p rep_strains

# 提取每个 clade 的菌株名单
## 循环处理每一个 Clade
tail -n +2 strain_info.txt | awk -F'\t' '{print $2}' | sort -u | while read -r clade; do
    ## 如果整行为空则跳过
    if [ -z "$clade" ]; then continue; fi
    ## 提取当前 Clade 的所有菌株名单并排序
    tail -n +2 strain_info.txt | awk -F'\t' -v c="$clade" '$2==c {print $1}' | sort > rep_strains/$clade"_namelist.txt"
done

# 将物种树还原成距离矩阵
pgr nwk distance busco_S_cerevisiae_strain_tree_859.newick --mode pairwise -I > rep_strains/species_distance.tsv

# 过滤出每个 clade 的距离矩阵
for namelist in rep_strains/*_namelist.txt; do
    clade=$(basename "$namelist" _namelist.txt)
    awk 'NR==FNR {list[$1]; next} ($1 in list) && ($2 in list)' "$namelist" rep_strains/species_distance.tsv > rep_strains/${clade}_distance.tsv
done

# 寻找代表菌株
echo -e "Clade\tMedoid_Strain\tAvg_Distance" > rep_strains/all_clades_medoids.tsv
for matrix in rep_strains/*_distance.tsv; do
    if [[ "$matrix" == *"species_distance.tsv"* ]]; then continue; fi
    clade=$(basename "$matrix" _distance.tsv)

    res=$(awk '{sum[$1]+=$3; count[$1]++} END {for (strain in sum) print strain, sum[strain]/count[strain]}' "$matrix" | sort -k2,2n | head -n 1)

    strain_id=$(echo "$res" | awk '{print $1}')
    avg_dist=$(echo "$res" | awk '{print $2}')

    echo -e "${clade}\t${strain_id}\t${avg_dist}" >> rep_strains/all_clades_medoids.tsv
done

# 提取代表菌株蛋白序列
mkdir -p rep_strains/rep_strains_proteins
cp S288C.faa rep_strains/rep_strains_proteins
tail -n +2 rep_strains/all_clades_medoids.tsv | cut -f 2 | while read strain; do
        cp ./protein/${strain}.faa rep_strains/rep_strains_proteins
done

# 对代表菌株进行 blastp 和 hmmsearch
cd rep_strains/rep_strains_proteins
for faa_file in ./*.faa; do
    strain=$(basename "$faa_file" .faa)
    echo "正在处理菌株: $strain"

    strain_tmp="${strain}_tmp"
    mkdir -p "$strain_tmp"
    makeblastdb -in "$faa_file" -dbtype prot -out "${strain_tmp}/${strain}_db"

    blastp -query query_seq.fa \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r1_ids.txt"
    
    if [ ! -s "${strain_tmp}/r1_ids.txt" ]; then
        continue
    fi

    hnsm some "$faa_file" "${strain_tmp}/r1_ids.txt" -o "${strain_tmp}/r1_seqs.fa"

    blastp -query "${strain_tmp}/r1_seqs.fa" \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r2_ids.txt"
    
    if [ ! -s "${strain_tmp}/r2_ids.txt" ]; then
        continue
    fi
    
    hnsm some "$faa_file" "${strain_tmp}/r2_ids.txt" -o "${strain_tmp}/r2_seqs.fa"
    
    blastp -query "${strain_tmp}/r2_seqs.fa" \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r3_ids.txt"
    
    if [ ! -s "${strain_tmp}/r3_ids.txt" ]; then
        continue
    fi

    hnsm some "$faa_file" "${strain_tmp}/r3_ids.txt" -o "${strain_tmp}/r3_seqs.fa"
    
    hmmsearch --tblout "${strain_tmp}/hmm_hits.txt" Sugar_tr.hmm "${strain_tmp}/r3_seqs.fa"
    grep -v '^#' "${strain_tmp}/hmm_hits.txt" | awk '$5 < 1e-22 {print $1}' > "${strain_tmp}/hmm_ids.txt"
    
    if [ -s "${strain_tmp}/hmm_ids.txt" ]; then
        hnsm some "$faa_file" "${strain_tmp}/hmm_ids.txt" -o "${strain_tmp}/${strain}_hmm_seqs.fa"
    fi
done

wc -l *_tmp/hmm_ids.txt
# 31 AFD_tmp/hmm_ids.txt
# 30 ANN.HP2_tmp/hmm_ids.txt
# 27 APQ_tmp/hmm_ids.txt
# 30 AVH_tmp/hmm_ids.txt
# 26 AVN_tmp/hmm_ids.txt
# 31 BAK_tmp/hmm_ids.txt
# 33 BAL_tmp/hmm_ids.txt
# 32 BFP_tmp/hmm_ids.txt
# 33 BGN_3a_tmp/hmm_ids.txt
# 30 BHV_tmp/hmm_ids.txt
# 27 BQC_tmp/hmm_ids.txt
# 27 CBE.HP1_tmp/hmm_ids.txt
# 31 CCF_tmp/hmm_ids.txt
# 34 CGC_tmp/hmm_ids.txt
# 32 CKH.HP1_tmp/hmm_ids.txt
# 30 CLV.HP2_tmp/hmm_ids.txt
# 22 CPI.HP1_tmp/hmm_ids.txt
# 34 S288C_tmp/hmm_ids.txt
# 35 SACE_YAB_tmp/hmm_ids.txt
# 31 SACE_YCU_tmp/hmm_ids.txt
# 606 total

# 提取所有蛋白序列
mkdir -p tree
cat *_tmp/*_hmm_seqs.fa > tree/all_hmm_seqs.fa

# 建树
cd tree
mafft --auto all_hmm_seqs.fa > all_hmm_seqs_aligned.fasta
trimal -in all_hmm_seqs_aligned.fasta -out all_hmm_seqs_trimmed.fasta -automated1
awk -F'\t' 'NR==FNR {sub(/\r$/,"",$3); if($3!="NA") map[$1]=$3; next} /^>/ {id=substr($1,2); if(id in map) $1=$1"_"map[id]} {print}' SGD_Mapping.tsv all_hmm_seqs_trimmed.fasta > all_hmm_seqs_trimmed_mapped.fasta
iqtree3 -s all_hmm_seqs_trimmed_mapped.fasta -m MFP -bb 1000 -nt AUTO -st AA


# 和其他酵母（过滤质量不好的基因组）
# 对 contig 数量进行判断（10 个及以上连续的 N）
python3 contig.py > contig_count.tsv

# 去除 contig 数量 80 以上的，并且只保留染色体级别的菌株(contig_count_filter.tsv)
# 计算 N50
echo -e "File\tN50\tSum\tAverage\tCount" > genomes/genome_n50_summary.tsv
find ./genomes -type f -name "*.fna" | sort | while read -r file; do
    species=$(basename $(dirname "$file"))
    stats=$(pgr fa n50 -S -A -C -H "$file" | xargs | tr ' ' '\t')
    echo -e "${species}\t${stats}" >> genomes/genome_n50_summary.tsv
done

# 保留 N50 大于 1.0 Mb 的菌株
awk -F'\t' 'NR==1 || ($2 > 1000000)' genomes/genome_n50_summary.tsv > genomes/genome_n50_gt1Mb.tsv

# 对 contig_count_filter.tsv 和 genome_n50_gt1Mb.tsv 取交集
comm -12 \
  <(awk -F'|' '!/^Species/ && !/^-/ {gsub(/^[ \t]+|[ \t]+$/, "", $1); if($1!="") print $1}' genomes/contig_count_filter.tsv | sort -u) \
  <(awk -F'\t' 'NR>1 && $1!="" {print $1}' genomes/genome_n50_gt1Mb.tsv | sort -u) > species_filter.list



# 和其他酵母
mkdir -p others/species_tree
cd others/species_tree

# 下载 NCBI 酵母菌科物种的蛋白序列，去掉一个存在争议的、酿酒酵母和马克斯克鲁维酵母共 37 个，加上需要研究的酵母共 42 个
datasets download genome taxon Saccharomycetaceae \
  --reference \
  --include protein \
  --filename saccharomycetaceae_ref_pep.zip
unzip saccharomycetaceae_ref_pep.zip -d saccharomycetaceae_ref_pep

dataformat tsv genome \
  --inputfile saccharomycetaceae_ref_pep/ncbi_dataset/data/assembly_data_report.jsonl \
  --fields accession,organism-name,organism-infraspecific-strain | 
  cut -f 1,2 > mapping.tsv

# 改名
tail -n +2 mapping.tsv | while IFS=$'\t' read -r accession org_name rest; do
    clean_name=$(echo "$org_name" | tr -s ' /' '_' | tr -d '()')
    if [ -d "./saccharomycetaceae_ref_pep/ncbi_dataset/data/$accession" ]; then
        find "./saccharomycetaceae_ref_pep/ncbi_dataset/data/$accession" -maxdepth 1 -name "*.faa" | while read -r faa_file; do
            mv "$faa_file" "./saccharomycetaceae_ref_pep/ncbi_dataset/data/$accession/${clean_name}.faa"
        done

        mv "./saccharomycetaceae_ref_pep/ncbi_dataset/data/$accession" "./saccharomycetaceae_ref_pep/ncbi_dataset/data/$clean_name"
    fi
done
mv ./saccharomycetaceae_ref_pep/ncbi_dataset/data/* .
rm -fr saccharomycetaceae_ref_pep
rm mapping.tsv

mkdir -p ASSEMBLY
mv *_*/ ASSEMBLY/

# 生成 yeast.assembly.tsv
echo -e "#name\tftp_path\tbiosample\tspecies\tassembly_level" > yeast.assembly.tsv
for dir in ./ASSEMBLY/*/; do
    folder_name=$(basename "$dir")
    echo -e "${folder_name}\tlocal\t-\t${folder_name}\tChromosome" >> yeast.assembly.tsv
done

# species tree
echo -e "#name\tftp_path\tbiosample\tspecies\tassembly_level" > yeast.assembly.tsv
for dir in ./ASSEMBLY/*/; do
    folder_name=$(basename "$dir")
    echo -e "${folder_name}\tlocal\t-\t${folder_name}\tChromosome" >> yeast.assembly.tsv
done

nwr template ./summary/yeast.assembly.tsv \
    --pro
bash Protein/collect.sh
bash Protein/cluster.sh
bash Protein/info.sh

curl -L https://busco-data.ezlab.org/v5/data/lineages/fungi_odb10.2024-01-08.tar.gz | tar xvz
mv fungi_odb10/ BUSCO

# 在每个物种的蛋白质组中，找到与 BUSCO（真菌通用单拷贝直系同源基因库）匹配的序列，格式化输出 BUSCO marker - 蛋白 ID 映射表
cat Protein/species-f.tsv |
    tsv-select -f 2 |
    rgr dedup stdin |
while read SPECIES; do
    if [[ -s Protein/"${SPECIES}"/busco.tsv ]]; then
        continue
    fi
    if [[ ! -f Protein/"${SPECIES}"/rep_seq.fa.gz ]]; then
        continue
    fi

    echo >&2 "${SPECIES}"

    cat BUSCO/scores_cutoff |
        parallel --colsep '\s+' --no-run-if-empty --linebuffer -k -j 4 "
            gzip -dcf Protein/${SPECIES}/rep_seq.fa.gz |
                hmmsearch -T {2} --domT {2} --noali --notextw BUSCO/hmms/{1}.hmm - |
                grep '>>' |
                perl -nl -e ' m(>>\s+(\S+)) and printf qq(%s\t%s\n), q({1}), \$1; '
        " \
        > Protein/${SPECIES}/busco.tsv
done

# 统计每个 BUSCO marker 出现的次数，计算下四分位数、中位数和上四分位数
fd --full-path "Protein/.+/busco.tsv" -X cat |
    tsv-summarize --group-by 1 --count |
    tsv-summarize --quantile 2:0.25,0.5,0.75
# 41      42      43

# 筛选 BUSCO marker
fd --full-path "Protein/.+/busco.tsv" -X cat |
    tsv-summarize --group-by 1 --count |
    tsv-filter --invert --ne 2:42 |
    cut -f 1 \
    > Protein/marker.omit.lst

# 提取所有 BUSCO marker 列表
cat BUSCO/scores_cutoff |
    parallel --colsep '\s+' --no-run-if-empty --linebuffer -k -j 1 "
        echo {1}
    " \
    > Protein/marker.lst

wc -l Protein/marker.lst Protein/marker.omit.lst
# 758 Protein/marker.lst
# 232 Protein/marker.omit.lst

# 去掉需要去除的基因，生成单拷贝基因列表
# 在本地 SQLite 数据库中，将 BUSCO Marker 的身份（ID）与实际的蛋白质序列建立“强关联”索引
cat Protein/species-f.tsv |
    tsv-select -f 2 |
    rgr dedup stdin |
while read SPECIES; do
    if [[ ! -s Protein/"${SPECIES}"/busco.tsv ]]; then
        continue
    fi
    if [[ ! -f Protein/"${SPECIES}"/seq.sqlite ]]; then
        continue
    fi

    echo >&2 "${SPECIES}"

    cat Protein/"${SPECIES}"/busco.tsv |
        grep -v -Fw -f Protein/marker.omit.lst \
        > Protein/"${SPECIES}"/busco.sc.tsv

    nwr seqdb -d Protein/${SPECIES} --rep f3=Protein/${SPECIES}/busco.sc.tsv

done

mkdir -p Domain
# 从 36 个物种的本地数据库中，通过 SQL 查询精准地把那些“单拷贝 BUSCO 基因”对应的蛋白质序列提取出来
cat Protein/species-f.tsv |
    tsv-select -f 2 |
    rgr dedup stdin |
while read SPECIES; do
    if [[ ! -f Protein/"${SPECIES}"/seq.sqlite ]]; then
        continue
    fi

    echo >&2 "${SPECIES}"

    echo "
        SELECT
            seq.name,
            asm.name,
            rep.f3
        FROM asm_seq
        JOIN rep_seq ON asm_seq.seq_id = rep_seq.seq_id
        JOIN seq ON asm_seq.seq_id = seq.id
        JOIN rep ON rep_seq.rep_id = rep.id
        JOIN asm ON asm_seq.asm_id = asm.id
        WHERE 1=1
            AND rep.f3 IS NOT NULL
        ORDER BY
            asm.name,
            rep.f3
        " |
        sqlite3 -tabs Protein/${SPECIES}/seq.sqlite \
        > Protein/${SPECIES}/seq_asm_f3.tsv

    hnsm some Protein/"${SPECIES}"/pro.fa.gz <(
            tsv-select -f 1 Protein/"${SPECIES}"/seq_asm_f3.tsv |
                rgr dedup stdin
        )
done |
    hnsm dedup stdin |
    hnsm gz stdin -o Domain/busco.fa

fd --full-path "Protein/.+/seq_asm_f3.tsv" -X cat \
    > Domain/seq_asm_f3.tsv

# 对每一个 BUSCO Marker，提取对应的蛋白序列，放在一个文件夹中
cat Protein/marker.lst |
    grep -v -Fw -f Protein/marker.omit.lst |
    parallel --no-run-if-empty --linebuffer -k -j 4 '
        echo >&2 "==> marker [{}]"

        mkdir -p Domain/{}

        hnsm some Domain/busco.fa.gz <(
            cat Domain/seq_asm_f3.tsv |
                tsv-filter --str-eq "3:{}" |
                tsv-select -f 1 |
                rgr dedup stdin
            ) \
            > Domain/{}/{}.pro.fa
    '

# 利用 mafft 对每一个 BUSCO Marker 进行序列比对，对蛋白质序列进行“对齐”
cat Protein/marker.lst |
    grep -v -Fw -f Protein/marker.omit.lst |
    parallel --no-run-if-empty --linebuffer -k -j 4 '
        echo >&2 "==> marker [{}]"
        if [ ! -s Domain/{}/{}.pro.fa ]; then
            exit
        fi
        if [ -s Domain/{}/{}.aln.fa ]; then
            exit
        fi
        mafft --auto Domain/{}/{}.pro.fa > Domain/{}/{}.aln.fa
    '

# 将比对文件中的蛋白名改为菌株名
cat Protein/marker.lst |
    grep -v -Fw -f Protein/marker.omit.lst |
while read marker; do
    echo >&2 "==> marker [${marker}]"
    if [ ! -s Domain/${marker}/${marker}.pro.fa ]; then
        continue
    fi

    if [ ! -s Domain/${marker}/${marker}.aln.fa ]; then
        continue
    fi

    cat Domain/seq_asm_f3.tsv |
        tsv-filter --str-eq "3:${marker}" |
        tsv-select -f 1-2 |
        hnsm replace -s Domain/${marker}/${marker}.aln.fa stdin \
        > Domain/${marker}/${marker}.replace.fa
done

# 将比对结果合并进一个文件
cat Protein/marker.lst |
    grep -v -Fw -f Protein/marker.omit.lst |
while read marker; do
    if [ ! -s Domain/${marker}/${marker}.pro.fa ]; then
        continue
    fi
    if [ ! -s Domain/${marker}/${marker}.aln.fa ]; then
        continue
    fi

    cat Domain/${marker}/${marker}.replace.fa

    echo
done \
    > Domain/busco.aln.fas

# 将基因片段的集合按菌株名串联起来
cat Domain/seq_asm_f3.tsv |
    cut -f 2 |
    rgr dedup stdin |
    sort |
    fasops concat Domain/busco.aln.fas stdin -o Domain/busco.aln.fa

# 修剪
trimal -in Domain/busco.aln.fa -out Domain/busco.trim.fa -automated1

# 建树
FastTree Domain/busco.trim.fa > Domain/busco.trim.newick
pgr nwk reroot  Domain/busco.trim.newick -n Schizosaccharomyces_pombe > busco.reroot.newick

# 对代表菌株进行 blastp 和 hmmsearch
cd ..
mkdir -p blastp_hmmsearch
cd blastp_hmmsearch

for faa_file in ../species_tree/ASSEMBLY/*/*_protein.faa; do
    strain=$(basename "$faa_file" _protein.faa)
    echo "正在处理菌株: $strain"

    strain_tmp="${strain}_tmp"
    mkdir -p "$strain_tmp"
    makeblastdb -in "$faa_file" -dbtype prot -out "${strain_tmp}/${strain}_db"

    blastp -query query_seq.fa \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r1_ids.txt"
    
    if [ ! -s "${strain_tmp}/r1_ids.txt" ]; then
        continue
    fi

    hnsm some "$faa_file" "${strain_tmp}/r1_ids.txt" -o "${strain_tmp}/r1_seqs.fa"

    blastp -query "${strain_tmp}/r1_seqs.fa" \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r2_ids.txt"
    
    if [ ! -s "${strain_tmp}/r2_ids.txt" ]; then
        continue
    fi
    
    hnsm some "$faa_file" "${strain_tmp}/r2_ids.txt" -o "${strain_tmp}/r2_seqs.fa"
    
    blastp -query "${strain_tmp}/r2_seqs.fa" \
           -db "${strain_tmp}/${strain}_db" \
           -outfmt "6 qseqid sseqid pident qcovs evalue" \
           -num_threads 4 | \
    awk '$5 <= 1e-10 {print $2}' | \
    sort -u > "${strain_tmp}/r3_ids.txt"
    
    if [ ! -s "${strain_tmp}/r3_ids.txt" ]; then
        continue
    fi

    hnsm some "$faa_file" "${strain_tmp}/r3_ids.txt" -o "${strain_tmp}/r3_seqs.fa"
    
    hmmsearch --tblout "${strain_tmp}/hmm_hits.txt" Sugar_tr.hmm "${strain_tmp}/r3_seqs.fa"
    grep -v '^#' "${strain_tmp}/hmm_hits.txt" | awk '$5 < 1e-22 {print $1}' > "${strain_tmp}/hmm_ids.txt"
    
    if [ -s "${strain_tmp}/hmm_ids.txt" ]; then
        hnsm some "$faa_file" "${strain_tmp}/hmm_ids.txt" -o "${strain_tmp}/${strain}_hmm_seqs.fa"
    fi
done

wc -l *_tmp/hmm_ids.txt
# 31 AFD_tmp/hmm_ids.txt
# 30 ANN.HP2_tmp/hmm_ids.txt
# 27 APQ_tmp/hmm_ids.txt
# 30 AVH_tmp/hmm_ids.txt
# 26 AVN_tmp/hmm_ids.txt
# 33 BGN_3a_tmp/hmm_ids.txt
# 34 CGC_tmp/hmm_ids.txt
# 30 CLV.HP2_tmp/hmm_ids.txt
# 22 CPI.HP1_tmp/hmm_ids.txt
# 34 S288C_tmp/hmm_ids.txt
# 35 SACE_YAB_tmp/hmm_ids.txt
# 31 SACE_YCU_tmp/hmm_ids.txt

# 提取所有蛋白序列
mkdir -p tree
cat *_tmp/*_hmm_seqs.fa > tree/all_hmm_seqs.fa

# 建树
cd tree
mafft --auto all_hmm_seqs.fa > all_hmm_seqs_aligned.fasta
sed '/^[^>]/s/[Jj]/X/g' all_hmm_seqs_aligned.fasta > all_hmm_seqs_aligned_clean.fasta
trimal -in all_hmm_seqs_aligned_clean.fasta -out all_hmm_seqs_trimmed.fasta -automated1
awk -F'\t' 'NR==FNR {sub(/\r$/,"",$3); if($3!="NA") map[$1]=$3; next} /^>/ {id=substr($1,2); if(id in map) $1=$1"_"map[id]} {print}' SGD_Mapping.tsv all_hmm_seqs_trimmed.fasta > all_hmm_seqs_trimmed_mapped.fasta
iqtree3 -s all_hmm_seqs_trimmed_mapped.fasta -m MFP -bb 1000 -nt AUTO -st AA

# 映射
perl -ne 'if (/^>(\S+).*?\[([^\]]+)\]/) { print "$1\t$2\n"; }' all_hmm_seqs.fa > id_species_map.tsv
perl -ne 'if (/^>(\S+)/) { my $id = $1; my $sp; if (/\[([^\]]+)\]/) { $sp = $1; } elsif ($id =~ /^(.*)_[^_]+$/) { $sp = $1; } else { $sp = $id; } print "$id\t$sp\n" if $sp; }' all_hmm_seqs.fa >> id_species_map.tsv
python3 mapping.py
```

## 泛基因组饱和度
```bash
cd ~/yeast_HXT/HXT_family/rep_strains
mkdir -p pan_genome_saturation
cd pan_genome_saturation

# 过滤截断序列与假阳性
faops size pan_genome_seqs.fa | cut -f 1,2 > size.tsv
awk '$2 >= 450 && $2 <= 900 {print $1}' size.tsv > filtered_names.txt
hnsm some pan_genome_seqs.fa filtered_names.txt -o pan_genome_filter_seqs.fa
# 317

# 根据相似度和覆盖度进行聚类，相似度 0.8、覆盖度 0.8
mmseqs easy-cluster pan_genome_filter_seqs.fa fam88 tmp --threads 8 --remove-tmp-files -v 0 --min-seq-id 0.8 -c 0.8
rm fam88_rep_seq.fasta
rm fam88_all_seqs.fasta
rm -fr tmp

# 构建存在/缺失矩阵
python3 scripts/matrix.py

# 随机抽样、饱和度计算与绘图
python3 scripts/pan_genome_saturation.py

# Heap 定律
python3 scripts/heaps_law.py
```

## 泛基因组饱和度(全)
```bash
cat ./*.faa > 20_seqs.faa 

mmseqs easy-cluster 20_seqs.faa fam88 tmp --threads 8 --remove-tmp-files -v 0 --min-seq-id 0.8 -c 0.8

# 过滤
hnsm filter -a 100 20_seqs.faa > 20_seqs_filter_100aa.faa
mmseqs easy-cluster 20_seqs_filter_100aa.faa fam88_filter tmp --threads 8 --remove-tmp-files -v 0 --min-seq-id 0.8 -c 0.8

rm fam88_rep_seq.fasta
rm fam88_all_seqs.fasta
rm -fr tmp

# 构建存在/缺失矩阵
python3 scripts/matrix.py

# 随机抽样、饱和度计算与绘图
python3 scripts/pan_genome_saturation.py

# Heap 定律
python3 scripts/heaps_law.py
```

## 拷贝数鉴定（无重叠）
```bash
cd ~/yeast_HXT/HXT_family
mkdir -p copy_num
cd copy_num

# 目标序列
cp ../pan_genome_saturation/pan_genome_filter_seqs.fa .

# 获取基因组中的重复区域
for f in genomes/*.fna; do
    basename "$f" ".fna"
done > genome.lst

parallel -j 24 '
    mkdir -p repeat/{}
    bash scripts/pgr-repeat.sh genomes/{}.fna repeat/{}
    perl scripts/duplicate_merge.pl -i repeat/{}/duplicated_regions.rg -o repeat/{}/duplicated_regions_merge.rg
    pgr fa range genomes/{}.fna -r repeat/{}/duplicated_regions_merge.rg -o repeat/{}/duplicated_regions.fa
' :::: genome.lst

# 基于 pgr 的 tblastn
parallel -j 12 '
    mkdir -p db/{}
    makeblastdb \
        -in repeat/{}/duplicated_regions.fa \
        -dbtype nucl \
        -out db/{}/{}
' :::: genome.lst

parallel -j 24 '
    out_file="repeat/{}/{}.tsv"

    tblastn \
        -query pan_genome_filter_seqs.fa \
        -db db/{}/{} \
        -evalue 1e-5 \
        -outfmt "6 qseqid qstart qend qlen sstrand sseqid slen sstart send bitscore pident evalue qcovs" \
    | sed "s/plus/+/g;s/minus/-/g" \
    > "$out_file"
    
    [ ! -s "$out_file" ] && rm "$out_file"
' :::: genome.lst

# 坐标提升
parallel -j 24 --linebuffer --bar '
    python scripts/lift_coords.py repeat/{}/{}.tsv repeat/{}/{}_lift.tsv
' :::: genome.lst

# 合并
parallel -j 24 --linebuffer --bar '
    python scripts/hit_merge.py -i repeat/{}/{}_lift.tsv -o repeat/{}/{}_merge.tsv
' :::: genome.lst

# 过滤
# 筛选基因组物理位置上 Bitscore 分数最高且互不重叠的最佳比对记录
parallel -j 24 --linebuffer --bar '
    cat repeat/{}/{}_merge.tsv |
        tsv-filter --le 13:1.0e-20 --ge 12:90 --ge 14:90 |
        python3 scripts/best_hit_80%.py - > repeat/{}/{}_best_hit.tsv
' :::: genome.lst

cat genome.lst | xargs -I {} mkdir -p copy_num/{}

# 统计所有基因的总拷贝数
parallel -j 24 --linebuffer --bar "
    cat repeat/{}/{}_best_hit.tsv | 
        cut -f 1 | sort | uniq -c |
        sort -k2,2n |
        sed -E 's/^ *([0-9]+) +/\1\t/' \
        > copy_num/{}/{}_copy_num.tsv
" :::: genome.lst

# 单拷贝
parallel -j 24 --linebuffer --bar "
    awk -F'\t' '\$1 == 1' copy_num/{}/{}_copy_num.tsv > copy_num/{}/{}_copy_1.tsv
" :::: genome.lst

# 多拷贝
parallel -j 24 --linebuffer --bar "
    awk -F'\t' '\$1 >= 2' copy_num/{}/{}_copy_num.tsv > copy_num/{}/{}_copies.tsv
" :::: genome.lst

```

## 拷贝数鉴定（cluster）
```bash
cd ~/yeast_HXT/HXT_family
mkdir -p copy_num
cd copy_num

# 目标序列
cp ../pan_genome_saturation/pan_genome_filter_seqs.fa .

# 获取基因组中的重复区域
for f in genomes/*.fna; do
    basename "$f" ".fna"
done > genome.lst

parallel -j 24 '
    mkdir -p repeat/{}
    bash scripts/pgr-repeat.sh genomes/{}.fna repeat/{}
    perl scripts/duplicate_merge.pl -i repeat/{}/duplicated_regions.rg -o repeat/{}/duplicated_regions_merge.rg
    pgr fa range genomes/{}.fna -r repeat/{}/duplicated_regions_merge.rg -o repeat/{}/duplicated_regions.fa
' :::: genome.lst

# 基于 pgr 的 tblastn
parallel -j 12 '
    mkdir -p db/{}
    makeblastdb \
        -in repeat/{}/duplicated_regions.fa \
        -dbtype nucl \
        -out db/{}/{}
' :::: genome.lst

# 选择并提取每一个 cluster 的代表序列
python3 rep_seq.py
awk 'NR>1 {print $2}' rep_seqs.tsv > rep_seqs.txt
hnsm some pan_genome_filter_seqs.fa rep_seqs.txt -o rep_seqs.fa

parallel -j 24 '
    out_file="repeat/{}/{}.tsv"

    tblastn \
        -query rep_seqs.fa \
        -db db/{}/{} \
        -evalue 1e-5 \
        -outfmt "6 qseqid qstart qend qlen sstrand sseqid slen sstart send bitscore pident evalue qcovs" \
    | sed "s/plus/+/g;s/minus/-/g" \
    > "$out_file"
    
    [ ! -s "$out_file" ] && rm "$out_file"
' :::: genome.lst

# 坐标提升
parallel -j 24 --linebuffer --bar '
    python scripts/lift_coords.py repeat/{}/{}.tsv repeat/{}/{}_lift.tsv
' :::: genome.lst

# 合并
parallel -j 24 --linebuffer --bar '
    python scripts/hit_merge.py -i repeat/{}/{}_lift.tsv -o repeat/{}/{}_merge.tsv
' :::: genome.lst

# 过滤
parallel -j 24 --linebuffer --bar '
    cat repeat/{}/{}_merge.tsv |
        tsv-filter --le 13:1.0e-20 --ge 12:90  --ge 14:90 |
        sort -k1,1 -k6,6 -k7,7n |
        uniq > repeat/{}/{}_filter.tsv
' :::: genome.lst

cat genome.lst | xargs -I {} mkdir -p copy_num/{}

# 统计所有基因的总拷贝数
parallel -j 24 --linebuffer --bar "
    cat repeat/{}/{}_filter.tsv | 
        cut -f 1 | sort | uniq -c |
        sort -k2,2n |
        sed -E 's/^ *([0-9]+) +/\1\t/' \
        > copy_num/{}/{}_copy_num.tsv
" :::: genome.lst

# 单拷贝
parallel -j 24 --linebuffer --bar "
    awk -F'\t' '\$1 == 1' copy_num/{}/{}_copy_num.tsv > copy_num/{}/{}_copy_1.tsv
" :::: genome.lst

# 多拷贝
parallel -j 24 --linebuffer --bar "
    awk -F'\t' '\$1 >= 2' copy_num/{}/{}_copy_num.tsv > copy_num/{}/{}_copies.tsv
" :::: genome.lst
```

## 拷贝数鉴定（分步）
```bash
# 构建 S288C 参考数据库
makeblastdb -in S288C_HXT.fa -dbtype prot -out db/S288C_HXT_db

blastp -query 11_strains_HXT.fa \
       -db db/S288C_HXT_db \
       -evalue 1e-10 \
       -outfmt "6 qseqid sseqid pident length qcovs evalue bitscore" \
       -num_threads 8 \
       -out clade_to_S288C_mapping.tsv

# 提取最佳映射，并寻找新序列
python3 scripts/build_annotation_dict.py

# 形成矩阵
python3 scripts/matrix.py

# 获取基因组中的重复区域并分类
parallel -j 24 '
    mkdir -p repeat/{}
    bash scripts/pgr-repeat.sh genomes/{}.fna repeat/{}
    perl scripts/duplicate_merge.pl -i repeat/{}/duplicated_regions.rg -o repeat/{}/duplicated_regions_merge.rg
    pgr fa range genomes/{}.fna -r repeat/{}/duplicated_regions_merge.rg -o repeat/{}/duplicated_regions.fa
' :::: genome.lst

awk -F'\t' 'NR>1 {print $1, $2}' strain_info.txt | while read -r strain clade; do
    [ -z "$strain" ] || [ -z "$clade" ] && continue
    
    src_dir="repeat/${strain}"
    dst_dir="repeat/${clade}"
    
    if [ -d "$src_dir" ]; then
        mkdir -p "$dst_dir"
        mv "$src_dir" "$dst_dir/"
    fi
done

# 建库与 tblastn
mkdir -p lists
awk -F'\t' 'NR>1 {print $1 > ("lists/"$2".lst")}' strain_info.txt

for list_file in lists/*.lst; do
    # 提取 Clade 名称
    clade=$(basename "$list_file" .lst)
    query_file="queries/${clade}.fa"

    # 检查当前 Clade 的查询序列文件是否存在
    if [ ! -f "$query_file" ]; then
        echo "未找到 $clade 的查询序列文件 ($query_file)"
        continue
    fi

    echo "正在处理 Clade: $clade"

    parallel -j 12 '
        mkdir -p db/'"$clade"'/{}/
        makeblastdb \
            -in repeat/'"$clade"'/{}/duplicated_regions.fa \
            -dbtype nucl \
            -out db/'"$clade"'/{}/{}
    ' :::: "$list_file"

    parallel -j 24 '
        out_file="repeat/'"$clade"'/{}/{}.tsv"

        tblastn \
            -query "'"$query_file"'" \
            -db "db/'"$clade"'/{}/{}" \
            -evalue 1e-5 \
            -outfmt "6 qseqid qstart qend qlen sstrand sseqid slen sstart send bitscore pident evalue qcovs" \
        | sed "s/plus/+/g;s/minus/-/g" \
        > "$out_file"

        [ ! -s "$out_file" ] && rm -f "$out_file"
    ' :::: "$list_file"
done

# 坐标提升
for list_file in lists/*.lst; do
    clade=$(basename "$list_file" .lst)

    parallel -j 24 --linebuffer --bar '
        python scripts/lift_coords.py "repeat/'"$clade"'/{}/{}.tsv" "repeat/'"$clade"'/{}/{}_lift.tsv"
    ' :::: "$list_file"
done

# 合并
for list_file in lists/*.lst; do
    clade=$(basename "$list_file" .lst)

    parallel -j 24 --linebuffer --bar '
        python scripts/hit_merge.py -i "repeat/'"$clade"'/{}/{}_lift.tsv" -o "repeat/'"$clade"'/{}/{}_merge.tsv"
    ' :::: "$list_file"
done

# 过滤
# 筛选基因组物理位置上 Bitscore 分数最高且互不重叠（较短区间重叠率 ≥ 80%）的最佳比对记录
for list_file in lists/*.lst; do
    clade=$(basename "$list_file" .lst)

    parallel -j 24 --linebuffer --bar '
    cat "repeat/'"$clade"'/{}/{}_merge.tsv" |
        tsv-filter --le 13:1.0e-20 --ge 12:80  --ge 14:70 |
        python3 scripts/best_hit_80%.py - > "repeat/'"$clade"'/{}/{}_best_hit.tsv"
    ' :::: "$list_file"
done

# for list_file in lists/*.lst; do
#     clade=$(basename "$list_file" .lst)
# 
#     parallel -j 24 --linebuffer --bar '
#     cat "repeat/'"$clade"'/{}/{}_merge.tsv" |
#         sort -k1,1 -k6,6 -k7,7n |
#         uniq > "repeat/'"$clade"'/{}/{}_filter.tsv"
#     ' :::: "$list_file"
# done

# 统计拷贝数
mkdir -p copy_num

for list_file in lists/*.lst; do
    clade=$(basename "$list_file" .lst)

    mkdir -p "copy_num/$clade"
    parallel -j 24 --linebuffer --bar '
            cut -f 1 "repeat/'"$clade"'/{}/{}_best_hit.tsv" | sort | uniq -c | awk -v OFS="\t" '\''{print $2, $1}'\'' > "copy_num/'"$clade"'/{}_copy_num.tsv"
    ' :::: "$list_file"
done

# 映射回 S288C
python3 scripts/map_to_S288C.py

# 绘制拷贝数热图
Rscript heatmap.R

# 拷贝数热图（纵轴重排）
Rscript heatmap_reorder.R
```

## 拷贝数图分析
```bash
# 评估 31 个基因的 copy number 分布是否与 clade 存在整体关联
Rscript scripts/FFH_test.R

# 检验上一步 p 值 < 0.05 的基因中某一个 CN 是否在某一个 Clade 中显著富集
Rscript scripts/Fisher_exact_test.R

# 确定每个 Gene × Clade 的优势 CN
Rscript scripts/Dominant_CN.R

# 绘图
Rscript scripts/figure1_dominant_CN.R
Rscript scripts/figure2_frequency_difference.R
Rscript scripts/figure3_OR.R
```

## 基因拷贝数扩增分布广泛度
```bash
# 计算所有基因距离端粒的平均距离
## 获取所有菌株所有基因的位置坐标信息
python3 scripts/all_strain_gene_coordinates.py

## 获取所有菌株的所有染色体长度
python3 scripts/chromosome_lengths.py

## 合并并计算距离端粒的距离
python3 scripts/distance_to_telomere.py
python3 scripts/mean_distance_to_telomere.py

# 检验距离与拷贝数扩增分布广泛度（CN ≥ 2）之间的关联度
Rscript scripts/distance_to_telomere_CNV_spearman.R



# 计算所有基因周围重复序列的数量
## RepeatMasker
mkdir -p repeatmasker_859/logs
conda activate repeatmasker

parallel -j 4 '
genome={}
strain={/.}

mkdir -p "repeatmasker_859/$strain"

if [ -s "repeatmasker_859/$strain/${strain}.fna.out" ]; then
    echo "skip $strain"
else
    echo "run $strain"

    RepeatMasker \
        -species "Saccharomyces cerevisiae" \
        -uncurated \
        -pa 4 \
        -gff \
        -dir "repeatmasker_859/$strain" \
        "$genome" \
        > repeatmasker_859/logs/${strain}.log 2>&1

    if [ -s "repeatmasker_859/$strain/${strain}.fna.out" ]; then
        echo "$strain done"
    else
        echo "$strain failed"
    fi
fi
' ::: /home/cherry/yeast/genomes/*.fna

# 生成左右各 10 kb flank
python3 scripts/flanks_10kb.py

# 将 RepeatMasker 结果与 flank 做 overlap
# 坐标转换
mkdir -p repeatmasker_bed
for d in repeatmasker_859/*
do
    strain=$(basename "$d")
    gff="$d/${strain}.fna.out.gff"

    if [ -f "$gff" ]; then
        awk -F'\t' 'BEGIN{OFS="\t"}
        $0 !~ /^#/ {
            print $1, \
                  $4-1, \
                  $5, \
                  $2, \
                  $3, \
                  $4, \
                  $5, \
                  $6, \
                  $7, \
                  $8, \
                  $9
        }' \
        "$gff" \
        > "repeatmasker_bed/${strain}_repeatmasker.bed"
    fi
done

# overlap
mkdir -p repeat_coverage_10kb
for bed in gene_flanks_10kb/*.bed
do
    strain=$(basename "$bed" .bed)
    repeat="repeatmasker_bed/${strain}_repeatmasker.bed"

    if [ -f "$repeat" ]; then
        echo -e "chrom\tflank_start\tflank_end\tgene_copy_side\trepeat_feature_count\trepeat_covered_bp\tflank_length\trepeat_fraction" > "repeat_coverage_10kb/${strain}.tsv"
        bedtools coverage \
            -a "$bed" \
            -b "$repeat" \
        >> "repeat_coverage_10kb/${strain}.tsv"
    fi

    if [ -f "$repeat" ]; then
        echo -e "flank_chrom\tflank_start\tflank_end\tgene_copy_side\trepeat_chrom\trepeat_start\trepeat_end\tGFF_source\tGFF_type\tGFF_start\tGFF_end\tscore\tstrand\tphase\tattributes\toverlap_bp" > "repeat_coverage_10kb/${strain}_detail.tsv"
        bedtools intersect \
            -a "$bed" \
            -b "$repeat" \
            -wao \
        >> "repeat_coverage_10kb/${strain}_detail.tsv"
    fi
done

# 统计所有基因前后 10 kb 序列中，所有类型重复序列的覆盖比例
python3 scripts/repeat_fraction_collect.py
python3 scripts/repeat_fraction_mean.py

# 统计所有基因前后 10 kb 序列中，不同类型重复序列的覆盖比例
python3 scripts/repeat_fraction_class_mean.py

# 检验覆盖比例与拷贝数扩增分布广泛度（CN ≥ 2）之间的关联度
Rscript repeat_CNV_spearman.R
Rscript repeat_CNV_visualization.R
```


## HXT13
```bash
mkdir -p HXT13
cd HXT13

# 整理坐标信息
python3 scripts/HXT13_location.py
# 提取每个 clade 的代表菌株
python3 scripts/HXT13_select_strain.py

# MCScanX
python3 scripts/MCScanX_gff.py

tail -n +2 HXT13/HXT13_MCScanX_selected_strains.tsv | cut -f2 | sort -u | while read strain
do
    echo "Processing $strain"

    faa="../protein/${strain}.faa"
    work="HXT13/MCScanX/${strain}"

    if [ ! -f "$faa" ]; then
        echo "Missing protein: $faa"
        continue
    fi

    if [ ! -f "${work}/${strain}.gff" ]; then
        echo "Missing MCScanX gff: ${work}/${strain}.gff"
        continue
    fi

    makeblastdb \
        -in "$faa" \
        -dbtype prot \
        -out "${work}/${strain}_db" \
        >/dev/null

    blastp \
        -query "$faa" \
        -db "${work}/${strain}_db" \
        -evalue 1e-10 \
        -max_target_seqs 5 \
        -outfmt 6 \
        -num_threads 8 \
        > "${work}/${strain}.blast"

done

for f in HXT13/MCScanX/*; do
    [ -d "$f" ] || continue
    strain=$(basename "$f")
    prefix="$f/$strain"

    echo "Processing $strain"

    MCScanX "$prefix"
    duplicate_gene_classifier "$prefix"
done

# 寻找对应回 HXT13 的复制类型
python3 scripts/HXT13_gene_type.py



# 寻找每一个菌株 HXT13 基因的上下游 5 个基因
python3 scripts/left_right_5.py

# 生成全基因组 RBH 对应表
mkdir -p RBH/blastdb
mkdir -p RBH/blast

makeblastdb \
    -in S288C.faa \
    -dbtype prot \
    -out RBH/blastdb/S288C

# 双向 blastp 并提取结果
bash scripts/RBH_blastp.sh
python3 scripts/RBH_extract_top5.py

# 将含上下游 5 个基因的表中的基因名对应到 S288C
python3 scripts/map_to_S288C_HXT13.py

```

## 发现 HGT
```bash
# 截取相关文件内容
awk -F'\t' 'BEGIN{OFS="\t"}
NR==FNR {g[$1]=1; next}
FNR==1 {
  printf "%s",$1
  for(i=2;i<=NF;i++) if($i in g){keep[i]=1; printf OFS "%s",$i}
  print ""
  next
}
{
  printf "%s",$1
  for(i=2;i<=NF;i++) if(keep[i]) printf OFS "%s",$i
  print ""
}' ../../HGT/genes.lst 859strains_copy_num_S288C.tsv > ../../HGT/selected_genes_copy_num.tsv

awk -F'\t' 'NR==FNR{g[$1]=1; next} FNR==1 || $1 in g' ../HGT/genes.lst S288C_HXT_summary_matrix.tsv > ../HGT/selected_HXT_summary_matrix..tsv

# 筛选提取 CN > 0
python3 scripts/select_CN.py

# 筛选提取 CN > 0 的位置坐标
python3 scripts/select_hit.py

# 提取对应的蛋白序列并按 S228C 基因名拆分
python3 scripts/find_protein.py

mkdir -p protein
python3 scripts/split_protein.py
 mv *.faa protein/

# 建库（每个物种一个蛋白序列，共 172 个）
mkdir -p db
cd db

datasets summary genome taxon 147537 \
  --annotated \
  --exclude-atypical \
  --as-json-lines \
  > Saccharomycotina_all.jsonl

dataformat tsv genome \
  --inputfile Saccharomycotina_all.jsonl \
  --elide-header \
  --fields accession,organism-name,organism-tax-id,source_database,assminfo-refseq-category,assminfo-level,annotinfo-status,annotinfo-busco-complete,assmstats-scaffold-n50,assmstats-contig-n50,assminfo-release-date \
  > Saccharomycotina_all.tsv

python3 scripts/select_one_assembly_per_species.py

datasets download genome accession \
  --inputfile Saccharomycotina_one_per_species.accessions.txt \
  --include protein \
  --dehydrated \
  --filename Saccharomycotina_one_per_species.zip

unzip Saccharomycotina_one_per_species.zip -d Saccharomycotina_db

datasets rehydrate \
  --directory Saccharomycotina_db

python3 scripts/protein_merge.py

makeblastdb \
  -in Saccharomycotina_one_per_species.faa \
  -dbtype prot \
  -parse_seqids \
  -out Saccharomycotina_species_db \
  -title "Saccharomycotina one proteome per species"

# blastp 初步筛选
mkdir -p blastp
for f in protein/*.faa; do
    name=$(basename "$f" .faa)

    blastp \
      -query "$f" \
      -db db/Saccharomycotina_species_db \
      -evalue 1e-10 \
      -max_target_seqs 200 \
      -seg yes \
      -outfmt "6 qseqid sseqid pident length qlen slen qcovs evalue bitscore" \
      -num_threads 8 \
      > blastp/"${name}_Saccharomycotina.tsv"

    echo "Finished: $f"
done

python3 scripts/add_species.py

# 基因树
python3 scripts/protein_search.py

for gene in ITR2 MAL11 STL1 GIT1; do
    hnsm some \
      db/Saccharomycotina_one_per_species.faa \
      tree_input/${gene}.ids \
      > tree_input/${gene}_homologs.faa
done

for f in tree_input/*_homologs.faa; do
    name=$(basename "$f" _homologs.faa)

    awk '
    /^>/ {
    acc=$1
    sub(/^>/, "", acc)

    species=$0

    if (species ~ /\]$/ && species ~ /\[/) {
        sub(/^.*\[/, "", species)
        gsub(/[\[\]]/, "", species)
        gsub(/[[:space:]]+/, "_", species)
        print ">" species "|" acc
    } else {
        print ">" acc
    }
    next
    }
    {print}
    ' "$f" > tree_input/"${name}_homologs_renamed.faa"

    echo "Finished: $f"
done

for gene in ITR2 MAL11 STL1 GIT1; do
    cat \
      protein/${gene}.faa \
      tree_input/${gene}_homologs_renamed.faa \
      > tree_input/${gene}_tree.faa
done

mkdir -p tree
for f in tree_input/*_tree.faa; do
    name=$(basename "$f" _tree.faa)
    mafft --auto "$f" > tree_input/"${name}_aligned.fasta"
    trimal -in tree_input/"${name}_aligned.fasta" -out tree/"${name}_trimmed.fasta" -automated1
    iqtree3 -s tree/"${name}_trimmed.fasta" -m MFP -bb 1000 -nt AUTO
done
```