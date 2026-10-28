## 系统发育树

```bash
cd ~/yeast/genomes
for file in *.Final.fasta; do
    mv "$file" "${file%.Final.fasta}.fna"
done

cd ~/yeast/PEP_fasta
for file in *.nuclear_genome.Final.pep.fa; do
    mv "$file" "${file%.nuclear_genome.Final.pep.fa}.faa"
done
sed -i 's/|.*//' *.faa

cd ~/yeast/CDS_fasta
for file in *.nuclear_genome.Final.cds.fa; do
    mv "$file" "${file%.nuclear_genome.Final.cds.fa}_cds_from_genomic.fna"
done

cd ~/yeast
mkdir summary
ls ./genomes/*.fna | sed 's|.*/||' | sed 's/\.fna$//' > name1.list
for name in $(cat ./genomes/name1.list); do
    mkdir -p ASSEMBLY/ASSEMBLY/$name
    cp ./PEP_fasta/${name}.faa ASSEMBLY/ASSEMBLY/$name/
    cp ./genomes/${name}.fna ASSEMBLY/ASSEMBLY/$name/
    cp ./CDS_fasta/${name}_cds_from_genomic.fna ./ASSEMBLY/ASSEMBLY/$name/
done

# 下载外群 Saccharomyces_paradoxus 基因组和蛋白文件
cd ~/yeast
NAME="Saccharomyces_paradoxus"
FTP_BASE="https://ftp.ncbi.nlm.nih.gov/genomes/refseq/fungi/Saccharomyces_paradoxus/latest_assembly_versions/GCF_002079055.1_ASM207905v1/GCF_002079055.1_ASM207905v1"

mkdir -p "ASSEMBLY/ASSEMBLY/$NAME"
# 下载基因组 (fna)
wget -O "ASSEMBLY/ASSEMBLY/$NAME/${NAME}.fna.gz" "${FTP_BASE}_genomic.fna.gz"
# 下载蛋白序列 (faa)
wget -O "ASSEMBLY/ASSEMBLY/$NAME/${NAME}.faa.gz" "${FTP_BASE}_protein.faa.gz"
# 下载 cds 文件
wget -O "ASSEMBLY/ASSEMBLY/$NAME/${NAME}_cds_from_genomic.fna.gz" "${FTP_BASE}_cds_from_genomic.fna.gz"

gzip -d "ASSEMBLY/ASSEMBLY/$NAME/"*.gz
cp ./ASSEMBLY/ASSEMBLY/Saccharomyces_paradoxus/Saccharomyces_paradoxus.fna ./genomes/Saccharomyces_paradoxus.fna

cd ~/yeast/ASSEMBLY/ASSEMBLY/Saccharomyces_paradoxus
sed -i 's/^>/>Spar_/' Saccharomyces_paradoxus.faa
sed -i '/^>/ s/ .*//' Saccharomyces_paradoxus.faa

cd ~/yeast
find ASSEMBLY/ASSEMBLY/ -name "*.fna" | while read -r file; do
    dir=$(dirname "$file")
    base=$(basename "$file" .fna)
    mv "$file" "${dir}/${base}_genomic.fna"
    gzip "${dir}/${base}_genomic.fna"
done

find ASSEMBLY/ASSEMBLY/ -name "*.faa" | while read -r file; do
    dir=$(dirname "$file")
    base=$(basename "$file" .faa)
    mv "$file" "${dir}/${base}_protein.faa"
    gzip "${dir}/${base}_protein.faa"
done

find ASSEMBLY/ASSEMBLY/ -name "*_cds_from_genomic.fna" | while read -r file; do
    dir=$(dirname "$file")
    base=$(basename "$file" _cds_from_genomic.fna)
    gzip "${dir}/${base}_cds_from_genomic.fna"
done

cd ~/yeast/summary
ls ../genomes/*.fna | sed 's|.*/||' | sed 's/\.fna$//' > name.list

# 生成 yeast.assembly.tsv
echo -e "#name\tftp_path\tbiosample\tspecies\tassembly_level" > yeast.assembly.tsv
echo "==> 开始处理酵母文件..."

for file in ../genomes/*.fna; do
    strain=$(basename "$file" .fna)
    echo -e "${strain}\tlocal\t-\tSaccharomyces_cerevisiae\tChromosome" >> yeast.assembly.tsv
done

echo "yeast.assembly.tsv 已生成，共有 $(wc -l yeast.assembly.tsv) 行"

# 收集蛋白
cd ~/yeast
nwr template ./summary/yeast.assembly.tsv \
    --pro \
    --in ASSEMBLY/pass.lst \
    --not-in ASSEMBLY/omit.lst

bash Protein/collect.sh
bash Protein/cluster.sh
rm -fr Protein/ASSEMBLY/tmp/
bash Protein/info.sh

# 用 BUSCO 进行系统发育分析
rm -fr BUSCO
curl -L https://busco-data.ezlab.org/v5/data/lineages/fungi_odb10.2024-01-08.tar.gz | tar xvz
mv fungi_odb10/ BUSCO

# 通过`hmmsearch`筛选对应的代表性蛋白
cat Protein/species.tsv |
    tsv-join -f ASSEMBLY/pass.lst -k 1 |
    tsv-join -e -f ASSEMBLY/omit.lst -k 1 \
    > Protein/species-f.tsv

if [[ ! -s "Protein/ASSEMBLY/rep_seq.fa.gz" ]]; then
    exit 1
fi

if [[ -s "Protein/ASSEMBLY/busco.tsv" ]]; then
    log_info "busco.tsv already exists, skipping."
else
    cat BUSCO/scores_cutoff |
        parallel --colsep '\s+' --no-run-if-empty --linebuffer -k -j 4 "
            gzip -dcf Protein/ASSEMBLY/rep_seq.fa.gz |
                hmmsearch -T {2} --domT {2} --noali --notextw BUSCO/hmms/{1}.hmm - |
                grep '>>' |
                perl -nl -e ' m(>>\s+(\S+)) and printf qq(%s\t%s\n), q({1}), \$1; '
        " \
        > Protein/ASSEMBLY/busco.tsv
fi

sqlite3 Protein/ASSEMBLY/seq.sqlite "ALTER TABLE rep ADD COLUMN busco TEXT;"

nwr seqdb -d Protein/ASSEMBLY --rep f4=Protein/ASSEMBLY/busco.tsv

sqlite3 -tabs "Protein/ASSEMBLY/seq.sqlite" <<EOF > "Protein/ASSEMBLY/busco_stats.tsv"
    SELECT 
        rep.f4 AS f4_id, 
        COUNT(DISTINCT asm_seq.asm_id) AS strain_count
    FROM asm_seq
    JOIN rep_seq ON asm_seq.seq_id = rep_seq.seq_id
    JOIN rep ON rep_seq.rep_id = rep.id
    WHERE rep.f4 IS NOT NULL
    GROUP BY rep.f4;
EOF

# 在至少 95% 的菌株中存在且为单拷贝
sqlite3 -tabs Protein/ASSEMBLY/seq.sqlite "
    SELECT rep.f4
    FROM asm_seq
    JOIN rep_seq ON asm_seq.seq_id = rep_seq.seq_id
    JOIN rep ON rep_seq.rep_id = rep.id
    WHERE rep.f4 IS NOT NULL
    GROUP BY rep.f4
    HAVING COUNT(asm_seq.seq_id) != COUNT(DISTINCT asm_seq.asm_id)
        OR COUNT(DISTINCT asm_seq.asm_id) < 817;
" > Protein/marker.omit.lst

cat BUSCO/scores_cutoff |
    parallel --colsep '\s+' --no-run-if-empty --linebuffer -k -j 1 "
        echo {1}
    " \
    > Protein/marker.lst

wc -l Protein/marker.lst Protein/marker.omit.lst
# 758 Protein/marker.lst
# 584 Protein/marker.omit.lst

# 去掉需要去除的基因，生成单拷贝基因列表
if [[ ! -s "Protein/ASSEMBLY/busco.tsv" ]]; then
    exit 1
fi

if [[ -s "Protein/ASSEMBLY/seq.sqlite" ]]; then
cat Protein/ASSEMBLY/busco.tsv |
    grep -v -Fw -f Protein/marker.omit.lst \
    > Protein/ASSEMBLY/busco.sc.tsv
    nwr seqdb -d Protein/ASSEMBLY --rep f3=Protein/ASSEMBLY/busco.sc.tsv
fi

# 结构域相关的蛋白质序列
mkdir -p Domain
if [[ -f "Protein/ASSEMBLY/seq.sqlite" ]]; then
    #  从数据库中提取满足 f3 条件的序列与菌株映射关系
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
    sqlite3 -tabs "Protein/ASSEMBLY/seq.sqlite" \
    > "Protein/ASSEMBLY/seq_asm_f3.tsv"

    #  提取序列并压缩
    hnsm some "Protein/ASSEMBLY/pro.fa.gz" <(
        tsv-select -f 1 "Protein/ASSEMBLY/seq_asm_f3.tsv" |
            rgr dedup stdin
    ) |
    hnsm dedup stdin |
    hnsm gz stdin -o "Domain/busco.fa"
    
else
    echo "Error: Protein/ASSEMBLY/seq.sqlite not found!" >&2
    exit 1
fi

cp Protein/ASSEMBLY/seq_asm_f3.tsv Domain/seq_asm_f3.tsv

# 去冗余
cat Domain/seq_asm_f3.tsv |
    tsv-join -e -d 2 -f summary/redundant.lst -k 1 \
    > Domain/seq_asm_f3.NR.tsv

# 比对并串联标记基因以构建物种树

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
#        muscle -quiet -in Domain/{}/{}.pro.fa -out Domain/{}/{}.aln.fa
        mafft --auto Domain/{}/{}.pro.fa > Domain/{}/{}.aln.fa
    '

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

    cat Domain/seq_asm_f3.NR.tsv |
        tsv-filter --str-eq "3:${marker}" |
        tsv-select -f 1-2 |
        hnsm replace -s Domain/${marker}/${marker}.aln.fa stdin \
        > Domain/${marker}/${marker}.replace.fa
done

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

cat Domain/seq_asm_f3.NR.tsv |
    cut -f 2 |
    rgr dedup stdin |
    sort |
    fasops concat Domain/busco.aln.fas stdin -o Domain/busco.aln.fa

trimal -in Domain/busco.aln.fa -out Domain/busco.trim.fa -automated1

# 统计长度（上：原始串联长度，下：修剪后长度）
hnsm size Domain/busco.*.fa |
    rgr dedup stdin -f 2 |
    cut -f 2
# 88009
# 67558

# 建树
FastTree Domain/busco.trim.fa > Domain/busco.trim.ML.newick
pgr nwk reroot  Domain/busco.trim.ML.newick BAL BAG AMH |
    pgr nwk order stdin --nd --an \
    > tree/busco_S_cerevisiae_strain_tree.newick

# 映射
python3 branch_colour.py
python3 clades.py
```

## 寻找代表菌株

```bash
mkdir -p rep_strains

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
```

## 序列查找

```bash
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

# 提取代表菌株及参考菌株 S288C 蛋白序列
mkdir -p rep_strains/rep_strains_proteins
cp S288C.faa rep_strains/rep_strains_proteins
tail -n +2 rep_strains/all_clades_medoids.tsv | cut -f 2 | while read strain; do
     cp ./protein/${strain}.faa rep_strains/rep_strains_proteins
done

# 对代表菌株及参考菌株 S288C 进行三轮 blastp 和 hmmsearch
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
cat *_tmp/*_hmm_seqs.fa > tree/pan_genome_seqs.fa
```

## 泛基因组饱和度

```bash
cd ~/yeast_HXT/HXT_family/rep_strains
mkdir -p pan_genome_saturation
cd pan_genome_saturation

# 过滤截断序列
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

# Heap 定律
python3 scripts/heaps_law.py
```

## 拷贝数鉴定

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

for f in /home/cherry/yeast/genomes/*.fna; do
    basename "$f" ".fna"
done > genome.lst

# 获取基因组中的重复区域并分类
parallel -j 24 '
    mkdir -p repeat/{}
    bash scripts/pgr_repeat.sh genomes/{}.fna repeat/{}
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
    clade=$(basename "$list_file" .lst)
    query_file="queries/${clade}.fa"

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
        python3 scripts/lift_coords.py "repeat/'"$clade"'/{}/{}.tsv" "repeat/'"$clade"'/{}/{}_lift.tsv"
    ' :::: "$list_file"
done

# 合并
for list_file in lists/*.lst; do
    clade=$(basename "$list_file" .lst)

    parallel -j 24 --linebuffer --bar '
        python3 scripts/hit_merge.py -i "repeat/'"$clade"'/{}/{}_lift.tsv" -o "repeat/'"$clade"'/{}/{}_merge.tsv"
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

# 拷贝数热图
Rscript heatmap.R

# 评估 31 个基因的 copy number 分布是否与 clade 存在整体关联
Rscript scripts/FFH_test.R

# 检验上一步 p 值 < 0.05 的基因中某一个 CN 是否在某一个 Clade 中显著富集
Rscript scripts/Fisher_exact_test.R

# 确定每个 Gene × Clade 的优势 CN
Rscript scripts/Dominant_CN.R

# 绘图
Rscript scripts/dominant_CN_figure.R
```

## 总体拷贝数扩增机制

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

## 总体拷贝数缩减

```bash
# AFD
# 整体（蛋白序列）
mafft --auto AFD_S288C_HXT15.fa > AFD_S288C_HXT15.aln.fa
python3 protein.py

# 局部
# 根据注释文件提取基因序列，并反向互补（负链）
samtools faidx /home/cherry/yeast/genomes/AFD.fna AFD_chromosome4:15974-17677 > AFD_HXT15_genomic_region.fa
samtools faidx ../S288C/S288C.fna chrIV:11657-13360 > S288C_HXT15_genomic_region.fa

faops rc -n AFD_HXT15_genomic_region.fa AFD_HXT15_genomic_rc.fa
faops rc -n S288C_HXT15_genomic_region.fa S288C_HXT15_genomic_rc.fa
cat AFD_HXT15_genomic_rc.fa S288C_HXT15_genomic_rc.fa > AFD_S288C_HXT15_genomic_rc.fa 

mafft --globalpair --maxiterate 1000 AFD_S288C_HXT15_genomic_rc.fa > AFD_S288C_HXT15_genomic_rc.aln.fa

# 提取 stop 附近序列
seqkit subseq -r 460:520 AFD_HXT15_genomic_rc.fa > AFD_stop1.fa
seqkit subseq -r 460:520 S288C_HXT15_genomic_rc.fa > S288C_stop1.fa

seqkit subseq -r 886:946 AFD_HXT15_genomic_rc.fa > AFD_stop2.fa
seqkit subseq -r 886:946 S288C_HXT15_genomic_rc.fa > S288C_stop2.fa

cat S288C_stop1.fa AFD_stop1.fa > stop1.fa
mafft --auto stop1.fa > stop1.aln.fa
cat S288C_stop2.fa AFD_stop2.fa > stop2.fa
mafft --auto stop2.fa > stop2.aln.fa
python3 specific_loc.py


# 提取序列坐标信息等
python3 scripts/removed_gene_coordinates.py

# blastp
makeblastdb -in S288C_HXT.fa -dbtype prot -out db/S288C_HXT_db
blastp \
  -query short_seqs.fa \
  -db db/S288C_HXT_db \
  -evalue 1e-10 \
  -max_target_seqs 34 \
  -max_hsps 20 \
  -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore" \
  > short_seqs_S288C.tsv

# tblastn 看是否对应真实基因组拷贝
mkdir -p tblastndb
while read -r strain
do
    fa="/home/cherry/yeast/genomes/${strain}.fna"
    makeblastdb \
        -in "$fa" \
        -dbtype nucl \
        -parse_seqids \
        -out "tblastndb/${strain}"
done < name.list

mkdir -p tblastn_results
while read -r strain
do
    tblastn \
        -query S288C_HXT.fa \
        -db "tblastndb/${strain}" \
        -evalue 1e-10 \
        -max_target_seqs 100 \
        -max_hsps 100 \
        -seg yes \
        -num_threads 8 \
        -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send sframe evalue bitscore" \
        > "tblastn_results/${strain}_S288C_tblastn.tsv"
done < name.list

# 整合结果
python3 integrate_blastp_tblastn.py

# 生成 miniprot 输入的菌株基因序列文件
mkdir -p miniprot_input_genome
python3 scripts/miniprot_input_coordinates.py

# 生成 miniprot 输入的 S288C 蛋白序列文件
mkdir -p miniprot_input_protein
faops split-name S288C_HXT.fa miniprot_input_protein

# miniprot
mkdir -p miniprot_result
for protein in miniprot_input_protein/S288C_*.fa
do
    gene=$(basename $protein .fa)

    echo "Processing $gene"

    for genome in miniprot_input_genome/*_${gene}.fa
    do
        strain=$(basename $genome _${gene}.fa)
        miniprot "$genome" "$protein" --gff > miniprot_result/${strain}_${gene}.gff 2>/dev/null
    done
done

cat miniprot_result/*.gff > miniprot_result/1_all_result.gff
# python3 scripts/miniprot_result_type.py

python3 scripts/miniprot_mutation_matrix.py

# 统计数量并筛选突变类型（保留在所有菌株中出现次数 ≥ 20 的突变类型）
(head -n 1 mutation_long.tsv && tail -n +2 mutation_long.tsv | sort -k2,2 -k1,1) > mutation_long_sort.tsv
python3 scripts/mutation_count.py
python3 scripts/mutation_filter.py

# 映射到系统发育树
python3 strain_mutation.py
python3 itol_ring.py
```