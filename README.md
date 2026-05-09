# 基于图模型的癌细胞-T细胞通讯分析

生物信息学算法课程实验项目。通过构建跨细胞类型的基因关联图，利用最小生成树（MST）和中心性分析识别三种癌症（肺癌、结肠癌、乳腺癌）中癌细胞与T细胞间的关键通讯基因。

## 项目概述

- **输入数据**：三种癌症的 CancerCell / TCell 基因表达矩阵 + 人类配体-受体相互作用对
- **核心流程**：高变基因筛选 → 完全图构建 → Spearman 权重 → MST → 中心性分析
- **输出结果**：3 张通讯信号通路图 + 2 张韦恩图（Top50 关键基因跨癌症比较）

## 环境要求

- Python 3.12+

## 快速开始

### 方式一：pip（推荐 pyenv 用户）

```bash
pip install -r requirements.txt
python -m src.main
```

### 方式二：conda

```bash
# 1. 创建 conda 环境
conda create -n bio python=3.12 -y

# 2. 激活环境
conda activate bio

# 3. 安装依赖（从 conda-forge 安装，兼容性更好）
conda install -c conda-forge pandas numpy scipy networkx matplotlib tqdm -y

# 4. matplotlib-venn 不在 conda 默认源中，使用 pip 安装
pip install matplotlib-venn

# 5. 运行
python -m src.main
```

#### conda 环境导出/复现

如果你需要将环境分享给其他 conda 用户：

```bash
# 导出环境
conda env export > environment.yml

# 其他人从 yml 复现
conda env create -f environment.yml
conda activate bio
```

## 项目结构

```
bio/
├── InputData/                  # 输入数据（6 个 CSV 文件）
├── 实验报告/                    # 题目要求、配体-受体文件
├── docs/                       # 设计文档与代码理解指引
├── src/                        # 源代码
│   ├── main.py                 # 主入口
│   ├── data_loader.py          # 数据加载
│   ├── gene_selection.py       # 高变基因筛选
│   ├── graph_builder.py        # 图构建
│   ├── edge_weight.py          # 边权重计算
│   ├── mst_solver.py           # MST 求解
│   ├── analysis.py             # 中心性分析
│   └── visualization.py        # 可视化
├── output/                     # 输出图片
├── requirements.txt            # pip 依赖
└── .python-version             # pyenv 版本锁定
```

## 运行结果

运行完成后 `output/` 目录下生成：

| 文件 | 说明 |
|------|------|
| `pathway_LungTumor.png` | 肺癌通讯信号通路图 |
| `pathway_ColonTumor.png` | 结肠癌通讯信号通路图 |
| `pathway_BreastTumor.png` | 乳腺癌通讯信号通路图 |
| `venn_degree_centrality.png` | 度中心性 Top50 韦恩图 |
| `venn_betweenness_centrality.png` | 介数中心性 Top50 韦恩图 |
