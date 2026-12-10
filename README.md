# TME Myeloid Deconvolution & Multi-Cohort Prognosis Pipeline

肿瘤免疫微环境（TME）单细胞髓系亚群解析、BayesPrism 细胞解卷积、配对转录组差异分析、多中心队列预后验证与调控网络模拟敲除分析流程（脱敏代码库）。

## 技术路线图

![Technical Workflow](docs/workflow.png)

## 项目概览

本项目面向肿瘤免疫微环境异质性与预后风险评估研究，整合多个公开单细胞转录组队列（`GSE166555`、`GSE132257`、`GSE200997`）与 Bulk 临床队列（TCGA、`E-MTAB-12862`、`GSE17537`、`GSE12945`），覆盖从单细胞整合注释、细胞通讯与转录调控网络、BayesPrism 反卷积到跨队列时间依赖 ROC 预后评估及 `scTenifoldKnk` 基因模拟敲除的全套分析与出版级绘图脚本。

### 核心模块

| 阶段 | 脚本范围 (`scripts/`) | 核心方法与工具 |
| :--- | :--- | :--- |
| 单细胞质控、整合与细胞注释 | `r.01_sc_qc_integration.r` ~ `r.04c_myeloid_elbow_plot.r` | Seurat, Harmony 去批次, 双细胞检测, 关键髓系亚群定位 |
| 拟时序、代谢、通讯与转录因子 | `r.05_pseudotime.r` ~ `r.10b_hdWGCNA_plot.py` | Monocle, ReactomeGSA, scMetabolism, CellChat, SCENIC+, hdWGCNA |
| BayesPrism 解卷积与配对差异 | `r.11_BayesPrism.r` ~ `r.15_bulk_same_direction.r` | BayesPrism 反卷积, 患者配对 DESeq2 差异分析, 跨队列方向一致性核验 |
| 多队列生存建模与下游机制 | 后续预后、模拟敲除、免疫与药物脚本 | 单/多因素 Cox + LASSO, 1/2/3 年时间依赖 ROC, 列线图, scTenifoldKnk, GSEA |

## 目录结构

```text
tme-bayesprism-prognosis/
├── docs/
│   └── workflow.png          # 完整技术路线图
├── scripts/                  # 全流程 R / Python 分析与 600 dpi 出版级绘图脚本
├── figures/                  # 部分脱敏可视化示例图
├── LICENSE                   # MIT License
└── README.md
```

## 示例可视化输出

| 单细胞 Harmony 整合降维 | 细胞类型 Marker 点图 |
| :---: | :---: |
| ![Harmony PCA UMAP](figures/01_harmony_pca_umap.png) | ![Celltype Markers](figures/02_celltype_markers.png) |

| 关键亚群拟时序轨迹 | 代谢通路配对差异比较 |
| :---: | :---: |
| ![Pseudotime Trajectory](figures/03_pseudotime_trajectory.png) | ![KEGG Paired Boxplot](figures/04_metabolism_kegg_paired.png) |

## 运行与脱敏说明

- 脚本已统一清理绝对服务器路径与内部标识，分析与绘图脚本解耦（`r.XX_*.r` 与 `r.XXb_*_plot.r/.py` 分离），支持按步骤独立复算与出图。
- 公开数据请从 GEO、TCGA 及 ArrayExpress（`E-MTAB-12862`）获取后按脚本内相对路径配置运行。
- 本仓库仅公开脱敏代码架构、技术路线与示例图件。
