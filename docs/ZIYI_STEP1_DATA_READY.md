# 第一步：恢复建模数据，核对外部样本

> 这是当晚第一步的历史记录。后续训练和四个队列的外部验证均已完成；当前结果请看 `ZIYI_EXTERNAL_WALKTHROUGH.md` 和 `EXTERNAL_RESULTS_V1.md`。下文“尚未完成”描述的是恢复阶段，不是当前状态。

日期：2026-11-11。基于远程最新提交 `e5a9dcf`，在本地分支 `ziyi/external-validation-prep` 开展，尚未推送。

## 缺少文件是否阻断项目？

原仓库有意忽略 `data/raw/`、`data/processed/` 和 `*.h5ad`。在检查的项目目录、Downloads 和课程文件夹中没有找到队友的两个表达中间文件；远程 HEAD 没有新版本。这不能证明队友电脑上没有文件。

已下载 GEO 公开表达矩阵，用仓库提交的逐细胞注释重新对应原始表达，并完成核查。因此现在已有可继续建模的恢复文件。

这是恢复表达和已提交的注释，**不是重新做细胞注释，也不是精确还原原 h5ad 的全部内容**。原对象中的 PCA、UMAP、Harmony 坐标未恢复；接下来的基因表达建模不依赖这些坐标。若以后要检查聚类与批次校正敏感性，仍需原对象或重跑前半程。

## 实际生成的文件

| 文件（相对仓库路径） | 含义 |
| --- | --- |
| `data/processed/sc_annotated_recovered.h5ad` | 16,291 个细胞 × 36,602 个基因；附已提交的状态注释和原始临床元数据 |
| `data/processed/pseudobulk_pre_recovered.tsv.gz` | 19 行患者/活检 × 36,602 列基因；按原脚本计算每位患者的平均 log2(TPM+1) |
| `data/processed/discovery_patients.tsv` | 这 19 行表达对应的患者、响应、治疗方案和细胞数 |
| `data/processed/recovery_audit.json` | 原始文件校验值、软件版本、样本数和一致性检查 |
| `data/processed/recovery_score_checks.json` | 用恢复矩阵重算已有发现集指标的结果 |
| `data/processed/external/hugo_sample_audit.tsv` | Hugo 每份表达样本对应的患者、采样时间和原始响应标签 |
| `data/processed/external/riaz_sample_audit.tsv` | Riaz 对应的核对表 |
| `data/processed/external/input_audit.json` | 两个外部队列的样本数、缺失标签、重复患者及待解决事项 |

## 已通过的核查

- 表达矩阵与注释中的细胞 ID 成功对应；临床字段与公开患者表一致。
- 治疗前分析为 19 位不同患者：9 R、10 NR。
- 重新汇总出的各细胞状态比例与队友结果表一致（绝对容差 1e-12）。
- 恢复表达得到的 TCF7、CD8A、现有未加权 Ayers 代理分数的发现集 AUROC 分别为 0.9444、0.3111、0.1333，与仓库三位小数结果一致。这是恢复校验，不认可 Ayers 代理评分等价于原版。
- GEO 元数据明确写出单细胞表达为 log2(TPM+1)，不能再次取对数或当作原始计数。

没有队友原始 h5ad 的校验值，因此不声称恢复文件与原文件逐字节相同。

## 外部队列中发现的实际问题

| 队列 | 表达矩阵 | 治疗前与标签核查 | 待解决 |
| --- | --- | --- | --- |
| Hugo | 25,268 基因 × 28 份样本，FPKM | 27 份治疗前样本，对应 26 位不同患者；Pt16 为治疗中样本 | Pt27A/Pt27B 属于同一患者，不能当两位独立患者；需预先规定患者层面的处理规则 |
| Riaz | 22,187 基因 × 109 份样本，FPKM | 51 份治疗前样本，其中 2 份 UNK；剩余 49 位有已知响应类别的患者 | 行名是 Entrez Gene ID，需要有版本记录的基因名映射；UNK 不能归为非响应 |

这些是候选样本数，不是最终保证纳入人数。还需确认论文中的结局定义、跨队列患者重叠、基因匹配及纳入标准。GEO 的原始响应类别已保留，没有把它们未经核对改成统一的 objective-response 或 clinical-benefit 标签。外部数据尚未计算任何模型性能。

## 你现在应该理解什么

训练至少需要两张一一对应的表：

1. **X（输入）**：每行一位患者，每列一个基因表达或由基因计算出的特征。
2. **y（目标）**：同一批患者的真实响应标签。

现在恢复的 X 有 19 行、36,602 列；y 有对应的 19 个标签。这并不意味着下一步把全部基因直接塞进模型。患者数远少于基因数，必须先明确候选特征及防止过拟合的方法。

下一步是制定单细胞到 bulk 的可比特征、基线与患者层面验证方案。原脚本的“平均 log 表达”仅用于复现；它不等于“先平均线性 TPM 再取 log”，也不自动保证与 bulk FPKM 可比。应在模型开发前明确转换规则，不能看外部 AUC 后挑选转换。

## 重现本步骤

在已安装 numpy、pandas、scipy、anndata、PyYAML、openpyxl 的 Python 环境中，从仓库根目录运行：

```bash
python scripts/00_download.py --cohorts sade_feldman hugo riaz
python scripts/00c_fetch_geo_metadata.py
python scripts/00b_recover_expression.py
python scripts/00d_verify_recovered_scores.py
python scripts/06a_audit_external_inputs.py
```

本次使用 `/opt/anaconda3/bin/python3`，核心恢复依赖版本保存在 recovery_audit.json。原始及中间数据继续保持 Git 忽略，代码与核查说明可进行版本管理。

## 当前仍未完成

基因 signature 选择、监督模型训练、嵌套患者交叉验证、模型冻结和外部性能评估尚未完成。外部队列始终为 Hugo、Riaz、Gide、Liu 四个；后续已取得 Liu 表达/临床数据并核查 Gide 数据入口，最新进度见 [四队列状态表](EXTERNAL_COHORT_STATUS.md)。本步骤解决数据衔接，不改变原项目的训练/验证分工。
