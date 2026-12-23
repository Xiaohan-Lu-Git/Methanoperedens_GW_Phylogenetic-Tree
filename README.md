# Groundwater AOM · *Methanoperedens* phylogeny

This workflow reconstructs the marker-gene tree in **Figure 2A** of our study of anaerobic oxidation of methane (AOM) in groundwater. It places six groundwater metagenome-assembled genomes (MAGs) among public *Methanoperedens* reference genomes. The resulting lineages (G1–G10) define the groups used in the [comparative pangenome analysis](https://github.com/Xiaohan-Lu-Git/Methanoperedens_GW_Pangenomics).

**Manuscript**  
Xiaohan Lu, Shengjie Xu, Shengjie Li, Marc Strous, and Muhe Diao. Groundwater *Methanoperedens* Conserve Methane-Oxidizing Metabolism but Differ in Predicted Multiheme Cytochrome Repertoires.

## 研究数据与图表

| 资料 | 在研究中的用途 |
| --- | --- |
| [Ruff et al. (2023)](https://doi.org/10.1038/s41467-023-38523-4)，NCBI BioProject [PRJNA700657](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA700657/) | 从已发表的地下水宏基因组数据中筛选出 6 个 *Methanoperedens* MAG，来自 E14、C19、E6 和 C21 四个采样点。 |
| 表 S3 | 核对这 6 个 MAG 的标识符、质量指标和功能注释。 |
| 表 S4 | 核对建树使用的参考基因组及其生境信息。GTDB 会更新，重新检索时请按该表核对登录号。 |
| 图 2A | 查看 6 个地下水 MAG 在系统发育树中的位置以及 G1–G10 的分组。 |

研究还使用了 [PRJNA861683](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA861683/) 和 [PRJNA700657](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA700657/) 的古菌 16S rRNA 基因扩增子数据，用于分析 *Methanoperedens* 的检出情况与相对丰度（图 1）。图 2A 的建树输入为基因组序列。

## 1. 配置环境

建树使用 **GTDB-Tk v2.6.1**、**GTDB R226** 参考数据包和 **IQ-TREE 3**。下方安装命令未限定 IQ-TREE 的版本，请确认环境中可以运行 `iqtree3`。

```bash
mamba create -n PhyloTree -c conda-forge -c bioconda gtdbtk=2.6.1 iqtree -y
conda activate PhyloTree
gtdbtk --version #检查gtdbtk版本
iqtree --version #检查iqtree版本
```
## 2. 准备地下水 MAG、参考基因组和外群

研究使用 GTDB-Tk v2.4.0 对 6 个地下水 MAG 进行分类，用 CheckM2 v0.1.3 评估完整度和污染度。第 3 节使用的 GTDB-Tk v2.6.1 用于提取和比对建树标记基因。

### 地下水 MAG 与谱系的对应关系

图 2A 纳入全部 6 个 MAG。下表最后一列标明哪些 MAG 通过了泛基因组分析的质量筛选（表 S3）。

| 采样点 | MAG 标识符 | 图 2A 谱系 | 纳入泛基因组 |
| --- | --- | --- | --- |
| C19 | `C19_concoct.bin.1` | G5 | 是 |
| E14 | `E14_concoct.bin.71` | G6 | 是 |
| C21 | `C21_metabat.bin.14_sub` | G6 | 否 |
| C21 | `C21_metabat.bin.5` | G7 | 否 |
| E6 | `E6_concoct.bin.74_sub` | G8 | 是 |
| C21 | `C21_concoct.bin.43_sub` | G8 | 否 |

### 分类与外群选择

6 个地下水 MAG 的 GTDB 分类

```text
p_Halobacteriota
c_Methanosarcinia
o_Methanosarcinales
f_Methanoperedenaceae
g_Methanoperedens
```  
建树时纳入以下三组基因组。

- 6 个地下水 *Methanoperedens* MAG，FASTA 文件放在 `/root/1_AOM_GW/genomes/genomes_from_this_study/`。
- 在 GTDB 中筛选、从 GenBank 和 RefSeq 下载的 *Methanoperedens* 参考基因组。
- 同属 Methanosarcinales 目、来自另外三个科的 6 个外群基因组，见下表。

| Family | Genus | Accession | Completeness | Contamination |
|---|---|---|---|---|
| Methanocomedenaceae | Methanocomedens_A | GCA_014237145.1 | 98.69% | 1.31% |
| Methanocomedenaceae | Methanomarinus | GCA_002926195.1 | 95.42% | 0.70% |
| Methanogasteraceae | Methanogaster_A | GCA_003194445.1 | 95.92% | 5.23% |
| Methanogasteraceae | Methanogaster_A | GCA_013572355.1 | 95.59% | 2.94% |
| Methanosarcinaceae | Methanimicrococcus | GCF_004363215.1 | 94.12% | 0.65% |
| Methanosarcinaceae | Methanococcoides | GCF_000765475.1 | 100% | 0% |

表中外群基因组的完整度和污染度来自 CheckM。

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
- 从已发表数据中筛选的 6 个地下水 MAG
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
## 3. 构建系统发育树
### 3.1 下载 GTDB-Tk 数据库
本研究使用 GTDB R226。运行 `identify` 和 `align` 前，请核对本地参考数据包的版本及 `GTDBTK_DATA_PATH` 指向的目录。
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
下方命令使用相对输出路径。请先进入 `/root/1_AOM_GW/PhyloTree/` 工作目录，确保比对结果与第 3.3 节的输入路径一致。

使用 `gtdbtk identify` 从所有基因组中提取古菌标记基因。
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
IQ-TREE 3 根据 53 个古菌标记基因的串联比对推断最大似然树。ModelFinder Plus 选择替换模型，超快速自举检验（UFBoot）和 SH-aLRT 检验各重复 1,000 次。
```bash
iqtree3 \
  -s /root/1_AOM_GW/PhyloTree/align_out_archaea/align/gtdbtk.ar53.user_msa.fasta \
  -m MFP \
  -B 1000 \
  -alrt 1000 \
  -T AUTO \
  -bnni \
  -safe \
  --prefix /root/1_AOM_GW/PhyloTree/phylogenetic_tree_final_output/Methanoperedens_tree
```

### 3.4 定根与谱系划分

第 3.3 节输出的 `Methanoperedens_tree.treefile` 是最大似然树。研究以第 2 节列出的 6 个 Methanosarcinales 外群基因组定根，再根据树中分辨出的分支划分 G1–G10（图 2A）。

[泛基因组分析第 4 节](https://github.com/Xiaohan-Lu-Git/Methanoperedens_GW_Pangenomics#4-phylogenetic-lineage-assignment) 说明了如何将基因组标识符与谱系标签写入 `phylo_lineage_group.tsv`。泛基因组分析排除外群和未分组基因组，并按完整度 ≥90%、污染度 ≤10% 筛选，最终保留 57 个 *Methanoperedens* 基因组，其中 3 个来自上述 6 个地下水 MAG。
