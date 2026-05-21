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
