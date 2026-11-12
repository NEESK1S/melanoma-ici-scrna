# 外部验证：我们做了什么，你应该怎么解释

项目：**Single-Cell Immune States Predicting Immunotherapy Response in Melanoma**

这一轮已完成真正的机器学习训练、四个外部队列的预测、基线比较、置信区间、图表和独立复核。所有训练只用了 Sade-Feldman 的19位治疗前患者。Hugo、Riaz、Gide、Liu 都保留为外部评估队列。

## 1. 先把科学问题说清楚

队友的发现是：在单细胞数据里，响应者的 CD8 T 细胞中，memory-like 状态所占比例更高。

我们接着检验的是：**能否把这类免疫状态的信息转成少量基因的表达特征，在另一批患者的 bulk RNA-seq 中区分治疗响应？它是否比简单基线更好？**

bulk RNA-seq 没有直接给出每种单细胞状态的比例。因此这一步测试的是“基因表达特征能否转移”，不能说已经在 bulk 中测出了相同的细胞比例。

## 2. 把输入整理成“每行一位患者”

| 数据 | 用途 | 主要分析患者数 | 阳性 / 阴性 | 关键处理 |
|---|---|---:|---:|---|
| Sade-Feldman | 训练与内部交叉验证 | 19 | 9 / 10 | 只用治疗前 CD45+ 样本 |
| Hugo | 外部评估 | 26 | 14 / 12 | 排除治疗中样本；Pt27两份活检先平均 |
| Riaz | 外部评估 | 49 | 10 / 39 | 51份治疗前样本中，2份结局未知被排除 |
| Gide | 外部评估 | 72 | 45 / 27 | 73份治疗前样本中，1份缺少可匹配临床记录 |
| Liu | 外部评估 | 102 | 41 / 61 | 104份 Pre-PD1 样本中，2份 Mixed Response 被排除 |

四个外部队列主要分析共249条患者记录。不能把细胞数当作训练患者数，也不能让一个人的两份活检在测试中被当成两个人。

Gide的主要结局是原研究的“临床获益”，包括持续超过6个月的稳定疾病，和单纯 CR/PR 并不相同。我们另外计算了 Gide 的 CR/PR 对 SD/PD 结果，以及单药/联合治疗分层。Liu另有118人的较宽活检时间范围分析。这些补充分析在看外部预测表现之前就已列明，不能挑表现最好的一种作为唯一结果。

## 3. 怎样从单细胞得到可用于 bulk 的特征

先把单细胞中原有的 log2(TPM+1) 还原成线性 TPM，再在每位患者内平均。bulk 用公开的线性 TPM 或 FPKM，按活检归一化，必要时再合并同一患者的重复活检。

之后固定五个队列都能映射到的 **17,219个基因**。每位患者单独给这些基因的表达量排序，再取候选基因的相对排名。例如，某基因排名0.9表示它在该样本的共同基因集合里表达比较靠前，不表示90%的细胞表达它。

这个方法减少了不同表达单位的影响，但不能消除分选免疫细胞与整个肿瘤组织的生物学差异。

## 4. 机器学习到底做了什么

候选是项目原来使用的9个状态相关基因：

- memory-like：TCF7、IL7R、SELL、CCR7。
- exhausted相关：HAVCR2、ENTPD1、LAG3、PDCD1、TOX。

我们用 **L1正则化逻辑回归** 学习如何组合这些特征。L1会把部分系数压到零，相当于在训练中选择较少的特征。最终在19位患者上拟合的模型保留5个非零系数：**SELL、CCR7、HAVCR2、ENTPD1、TOX**。

这5个基因是现有候选中的模型选择结果，不能称为“发现了5个新的临床 biomarker”。TCF7没有进入最终模型，也不证明它没有生物学作用；相关基因可能提供重复的信息，且样本量很小。

训练时采用两层验证：

1. 外层每次留出1位患者，完全不让模型用他的响应标签来训练。
2. 在另外18位患者内部，再做交叉验证，选择正则化强度C。
3. 用这18位训练出的模型预测被留出的患者。循环19次，得到19个真正留出预测。
4. 内部评估完成后，用全部19位患者拟合最终模型，并固定特征、标准化参数和系数；外部队列只接受这一固定规则的预测。

外层留出预测的 AUC 是 **0.911**。原来图上的约0.92来自直接用单细胞比例排序，是不同的分析；这两个数字不能混为一谈。19人仍然很少，候选基因和发现集关联也不是盲态发现，因此内部结果应保留探索性解释。

## 5. 外部验证实际得到了什么

| 队列 | 模型 AUC（95%区间） | 修改后的 Ayers17 基线 AUC |
|---|---|---:|
| Hugo | 0.464（0.208–0.696） | 0.494 |
| Riaz | 0.685（0.482–0.856） | 0.656 |
| Gide | 0.695（0.565–0.811） | 0.803 |
| Liu | 0.608（0.488–0.725） | 0.520 |

读表时记住：

- AUC看的是响应者能否被排在非响应者前面。0.695不表示“预测准确率69.5%”。
- Hugo没有显示出有用的区分能力；Riaz和Liu的区间仍包含0.5。Gide显示一定区分信号，但它的炎症基线表现更高。
- 在预先定义的四项配对比较并进行BH校正后，没有证据表明模型优于修改后的基线。这也不等于证明两者等效。
- Gide模型减基线的AUC差为负；未校正p约0.023，四项比较校正后q约0.091。单项未校正区间与多重比较校正是不同层面的推断，不能混用。
- 除该基线外，TCF7、CD8A、memory-minus-exhaustion以及第二个组合模型也都完整报告，见结果表。没有根据外部结果改符号或重新挑模型。

置信区间通过2,000次患者级、按结局分层的bootstrap得到。比较两个方法时，每次使用同一批抽样患者。区间反映固定模型在这些样本中的不确定性，不能涵盖仅19人训练所带来的全部不确定性。

## 6. 为什么基线写 Ayers17，而不是 Ayers18

我们检查了Liu的cBio镜像和原论文补充表达矩阵，二者都缺少CCL5；其他17个基因可用。我们没有把缺失基因填成零，而是在**模型训练和外部评分之前**记录修订：所有队列统一使用17个可获得基因，CD276取负号，其余取正号，并按等权排名评分。

因此它的准确名称是“修改后的17基因 signed-rank proxy”，不能声称是完整的18基因评分或原论文的加权临床检测。初始计划、新计划和时间记录都保留在仓库中。

另一个实际修正是：Gide的246,624个转录本编号完整匹配GENCODE v40，而不是下载流程README中写的默认v38。Liu则使用原论文的基因名称，避免镜像的部分改名和重复名称问题。这些都在评分前核对。

## 7. 一个必须会解释的限制：分数不是临床概率

模型在外部样本的标准化特征上出现很大的偏移，某些值距离训练均值约30个训练标准差。Liu的主要模型输出全部很小，最大约2.51×10⁻¹²。

这**不表示这些患者几乎不可能响应治疗**。输入分布发生变化，且模型未经外部概率校准；我们现在只能评估它的排序能力。非常小的数值仍然可以有先后顺序，所以AUC仍能计算。分数整体偏移本身并不必然导致AUC下降，也不能单凭这个现象确定下降的原因。

后续可以研究细胞组成、测量平台、治疗方案和小样本训练对转移的影响。但这四个队列的结果已经看过：如果以后利用它们修改模型，就必须明确称为探索性改进，并另找真正未参与开发的验证数据。

## 8. 明天可以这样向TA汇报

**中文：**

我们完成了从单细胞发现到四个bulk队列的外部验证。模型只在19位治疗前单细胞患者上训练，用嵌套患者级交叉验证选择L1逻辑回归参数，并从9个候选基因中保留5个。内部AUC约0.91，但四个外部队列的AUC约为0.46、0.68、0.70和0.61，提示迁移表现不稳定。没有证据表明模型稳定优于修改后的炎症基线。我们保留了患者筛选记录、不同结局定义、全部基线和置信区间；下一步希望重点讨论如何处理单细胞到bulk的分布差异，以及后续改进应如何安排新的验证。

**English:**

We completed a first external-validation analysis using four bulk RNA-seq cohorts.
We trained an L1 logistic model only on 19 pretreatment single-cell patients, with
nested patient-level cross-validation. Five of nine predefined candidate genes
had nonzero final coefficients. The internal AUROC was 0.91, while external AUROCs
were 0.46 in Hugo, 0.68 in Riaz, 0.70 in Gide, and 0.61 in Liu. We found no evidence
of improvement over a modified 17-gene inflammatory-expression proxy after the
four prespecified comparisons. We retained cohort-specific endpoints and reported
all baselines and uncertainty. We also observed substantial input-distribution
shift, so the outputs should not be interpreted as calibrated response probabilities.

需要向TA确认的范围问题：原计划中单独提出的 **Gide原始FASTQ → Salmon** 还没有运行。这一轮使用公开Kallisto定量结果完成了表达数据外部验证。应如实说明，并确认课程是否仍要求额外演示原始NGS处理。

## 文件从哪里看

- `docs/EXTERNAL_RESULTS_V1.md`：完整英文结果、图表及限制。
- `results/figures/external_roc_v1.png`：四个队列ROC图。
- `results/figures/external_auc_intervals_v1.png`：全部方法AUC与区间。
- `results/tables/external_predictions_v1.tsv`：每位患者的标签与预测分数。
- `results/tables/external_metrics_v1.tsv`：四个主要分析及四个补充分析，共48行方法结果。
- `models/immune_state_v1.json`：真正训练好的模型与固定参数。
- `docs/REPRODUCE_TRANSFER.md`：复现命令和环境。
- `docs/REVIEW_RECORD_V1.md`：独立检查记录。

代码和结果已在本地分支完成，尚未推送GitHub。AI审查和自动测试不能替代你与队友理解方法、核对课程要求和审阅最终提交内容。
