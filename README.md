# Methanoperedens_GW_Phylogenetic-Tree
Phylogenomic tree and reference genomes/marker genes of groundwater Methanoperedens lineages involved in anaerobic methane oxidation (AOM).

## 1. 配置环境
```bash
mamba create -n PhyloTree -c conda-forge -c bioconda gtdbtk=2.6.1 iqtree -y
conda activate PhyloTree
gtdbtk --version #检查gtdbtk版本
iqtree --version #检查iqtree版本
```
## 2. 准备 Genome 数据（MAGs from this study + reference genomes）
本研究中的 MAGs 分类位置如下：  
```text
p_Halobacteriota
c_Methanosarcinia
o_Methanosarcinales
f_Methanoperedenaceae
g_Methanoperedens
```  
为了构建 rooted phylogenomic tree（有根系统发育树），本研究纳入：  
- 本研究获得的 Methanoperedens MAGs
- GTDB 中公开可获得的全部 Methanoperedens genomes
- 同一 order（Methanosarcinales）下其他 family 的 representative MAGs 作为 outgroup  
选取的 representative genomes 如下：

| Family | Genus | Accession | Completeness | Contamination |
|---|---|---|---|---|
| Methanocomedenaceae | Methanocomedens_A | GCA_014237145.1 | 98.69% | 1.31% |
| Methanocomedenaceae | Methanomarinus | GCA_002926195.1 | 95.42% | 0.70% |
| Methanogasteraceae | Methanogaster_A | GCA_003194445.1 | 95.92% | 5.23% |
| Methanogasteraceae | Methanogaster_A | GCA_013572355.1 | 95.59% | 2.94% |
| Methanosarcinaceae | Methanimicrococcus | GCF_004363215.1 | 94.12% | 0.65% |
| Methanosarcinaceae | Methanococcoides | GCF_000765475.1 | 100% | 0% |

genome completeness 与 contamination 使用 CheckM 进行评估。
### 2.1 下载 GTDB 中公开可获得的 Methanoperedens genomes
#### 2.1.1 整理accession list
在 GTDB 网页中搜索 `Methanoperedens`：
```text
https://gtdb.ecogenomic.org/searches?s=al&q=Methanoperedens
```
搜索时选择 `GTDB Taxonomy`，随后将搜索结果导出为 CSV 文件，重命名为：
```text
methanoperedens_ref.csv
```
并保存在：
```bash
/root/1_AOM_GW/genomes/methanoperedens_ref
```
随后从 CSV 文件中提取 accession list：
```bash
cut -d',' -f1 methanoperedens_ref.csv | tail -n +2 > methanoperedens_accessions.txt
```
生成的 accession list 文件：
```text
methanoperedens_accessions.txt
```
同样保存在：
```bash
/root/1_AOM_GW/genomes/methanoperedens_ref
```
#### 2.1.2 根据 accession list 批量下载 genomes
由于 accession list 中同时包含 GenBank（GCA）与 RefSeq（GCF） accession，因此首先分别提取两类 accession：
```bash
# 提取 GenBank accession（GCA）
grep "^GCA" methanoperedens_accessions.txt > methanoperedens_accessions_GCA.txt
# 提取 RefSeq accession（GCF）
grep "^GCF" methanoperedens_accessions.txt > methanoperedens_accessions_GCF.txt
```
生成文件：
```text
methanoperedens_accessions_GCA.txt
methanoperedens_accessions_GCF.txt
```
随后分别从 GenBank 与 RefSeq 批量下载 genomes。
安装 `ncbi-genome-download`：
```bash
mamba install -c bioconda ncbi-genome-download -y
```
进入 genome 下载目录：
```bash
cd /root/1_AOM_GW/genomes/methanoperedens_ref
```
分别从 GenBank 与 RefSeq 批量下载 genome fasta 文件：
```bash
# 下载 GenBank genomes（GCA accession）
ncbi-genome-download -s genbank -A methanoperedens_accessions_GCA.txt -F fasta archaea
# 下载 RefSeq genomes（GCF accession）
ncbi-genome-download -s refseq -A methanoperedens_accessions_GCF.txt -F fasta archaea
```
下载完成后将自动生成：
```text
genbank/
refseq/
```
#### 2.1.3 解压、整理并重命名 genomes
下载完成后，需要对 genomes 进行统一整理，以便后续 GTDB-Tk、IQ-TREE 以及 ANI 分析。
首先解压 `genbank/archaea` 与 `refseq/archaea` 中的所有 `.gz` 文件：
```bash
find genbank -name "*.gz" -exec gunzip {} \;
find refseq -name "*.gz" -exec gunzip {} \;
```
解压后创建统一 genome 目录：
```bash
mkdir methanoperedens_ref_genomes
```
随后将所有 `.fna` genome 文件复制至统一目录：
```bash
find genbank refseq -name "*.fna" -exec cp {} methanoperedens_ref_genomes/ \;
```
进入统一 genome 目录：
```bash
cd methanoperedens_ref_genomes
```
由于 NCBI 下载得到的 genome 文件名通常较长，例如：
```text
GCA_001317315.1_ASM131731v1_genomic.fna
```
为了便于后续系统发育分析，统一简化 genome 文件名，仅保留 accession：
```bash
for f in *.fna; do
    accession=$(echo "$f" | grep -o 'GC[AF]_[0-9]*')
    mv "$f" "${accession}.fna"
done
```
重命名后 genome 文件格式如下：
```text
GCA_001317315.fna
GCF_004363215.fna
```
### 2.2 下载 outgroup genomes
#### 2.2.1 整理outgroup accession list
创建 outgroup 工作目录：
```bash
mkdir outgroup_ref
cd outgroup_ref
```
使用 `cat << EOF` 创建 outgroup accession list：
```bash
cat > outgroup_accessions.txt << EOF
GCA_014237145.1
GCA_002926195.1
GCA_003194445.1
GCA_013572355.1
GCF_004363215.1
GCF_000765475.1
EOF
```
#### 2.2.2 根据 accession list 批量下载 genomes
由于 accession list 中同时包含 GenBank（GCA）与 RefSeq（GCF） accession，因此首先分别提取两类 accession：
```bash
# 提取 GenBank accession（GCA）
grep "^GCA" outgroup_accessions.txt > outgroup_accessions_GCA.txt
# 提取 RefSeq accession（GCF）
grep "^GCF" outgroup_accessions.txt > outgroup_accessions_GCF.txt
```
生成文件：
```text
outgroup_accessions_GCA.txt
outgroup_accessions_GCF.txt
```
随后分别从 GenBank 与 RefSeq 批量下载 genomes。
进入 genome 下载目录：
```bash
cd /root/1_AOM_GW/genomes/outgroup_ref
```
分别从 GenBank 与 RefSeq 批量下载 genome fasta 文件：
```bash
# 下载 GenBank genomes（GCA accession）
ncbi-genome-download -s genbank -A outgroup_accessions_GCA.txt -F fasta archaea
# 下载 RefSeq genomes（GCF accession）
ncbi-genome-download -s refseq -A outgroup_accessions_GCF.txt -F fasta archaea
```
下载完成后将自动生成：
```text
genbank/
refseq/
```
#### 2.2.3 解压、整理并重命名 genomes
下载完成后，需要对 genomes 进行统一整理，以便后续 GTDB-Tk、IQ-TREE 以及 ANI 分析。
首先解压 `genbank/archaea` 与 `refseq/archaea` 中的所有 `.gz` 文件：
```bash
find genbank -name "*.gz" -exec gunzip {} \;
find refseq -name "*.gz" -exec gunzip {} \;
```
解压后创建统一 genome 目录：
```bash
mkdir outgroup_ref_genomes
```
随后将所有 `.fna` genome 文件复制至统一目录：
```bash
find genbank refseq -name "*.fna" -exec cp {} outgroup_ref_genomes/ \;
```
进入统一 genome 目录：
```bash
cd outgroup_ref_genomes
```
为了便于后续系统发育分析，统一简化 genome 文件名，仅保留 accession：
```bash
for f in *.fna; do
    accession=$(echo "$f" | grep -o 'GC[AF]_[0-9]*')
    mv "$f" "${accession}.fna"
done
```
### 2.3 整理所有 genomes
为了后续 GTDB-Tk marker 提取、系统发育建树以及 ANI 分析，需要将：
- 本研究获得的 MAGs
- Methanoperedens reference genomes
- outgroup genomes
统一整理至同一 genome 目录。
进入 genome 总目录：
```bash
cd /root/1_AOM_GW/genomes
```
创建统一 genome 文件夹：
```bash
cd /root/1_AOM_GW/genomes
mkdir -p all_genomes
```
将所有 `.fna` genome 文件复制至 `all_genomes`：
```bash
find genomes_from_this_study \
methanoperedens_ref/methanoperedens_ref_genomes \
outgroup_ref/outgroup_ref_genomes \
-name "*.fna" \
-exec cp {} all_genomes/ \;
```
## 3. 建系统发育树
### 3.1 下载 GTDB-Tk 数据库
GTDB-Tk 在运行 `identify` 与 `align` 前需要提前下载 reference database。
将 GTDB-Tk 数据库统一存放于固定目录：
```bash
mkdir -p /root/databases/gtdbtk
```
进入数据库目录：
```bash
cd /root/databases/gtdbtk
```
后台下载 GTDB-Tk 数据库：
```bash
nohup download-db.sh > download_gtdbtk_db.log 2>&1 &  
```
下载日志保存在：
```text
download_gtdbtk_db.log
```
可使用以下命令实时查看下载进度：
```bash
tail -n 5 download_gtdbtk_db.log
```
### 3.2  GTDB-Tk marker 提取与序列比对
首先运行 GTDB-Tk identify，从所有 genomes 中提取 archaeal marker genes：
```bash
gtdbtk identify \
  --genome_dir /root/1_AOM_GW/genomes/all_genomes \
  --out_dir identify_out_archaea \
  --extension fna \
  --cpus 12
```
 identify 完成后运行 GTDB-Tk align，对 archaeal marker genes 进行多序列比对（MSA）：
```bash
gtdbtk align \
  --identify_dir identify_out_archaea \
  --out_dir align_out_archaea \
  --cpus 12
```
align 完成后进入 alignment 文件夹：
```bash
cd align_out_archaea/align/
```
解压 GTDB-Tk 生成的 archaeal marker alignment：
```bash
gunzip gtdbtk.ar53.user_msa.fasta.gz
```
解压后得到：
```text
gtdbtk.ar53.user_msa.fasta
```
该文件为后续 IQ-TREE 建树所需的 archaeal concatenated marker alignment。
### 3.3 使用 IQ-TREE 构建系统发育树
创建最终系统发育树输出目录：
```bash
cd /root/1_AOM_GW/PhyloTree
mkdir phylogenetic_tree_final_output
cd phylogenetic_tree_final_output
```
运行 IQ-TREE 构建 phylogenomic tree：
```bash
iqtree3 \
  -s /root/1_AOM_GW/PhyloTree/align_out_archaea/align/gtdbtk.ar53.user_msa.fasta \
  -m TESTNEW \
  -B 1000 \
  -alrt 1000 \
  -T AUTO \
  -bnni \
  -safe
  --prefix /root/1_AOM_GW/PhyloTree/phylogenetic_tree_final_output/Methanoperedens_tree
```


