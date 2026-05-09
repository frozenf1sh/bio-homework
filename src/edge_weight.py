"""
边权重计算模块

负责：
1. 计算 Intracellular Edges 的权重（基于 Spearman 相关系数）
2. 计算 Intercellular Edges 的权重（基于配体/受体表达均值乘积）
3. MinMax 标准化

权重设计思想：
    - 权重越小 → MST 越倾向于选中该边
    - Intracellular: 两基因表达相关性越高 → 权重越小
    - Intercellular: 配体和受体表达越高 → 权重越小
"""

import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr
from tqdm import tqdm


def _minmax_normalize(values: np.ndarray) -> np.ndarray:
    """
    MinMax 标准化：将数组线性缩放到 [0, 1]。

    公式: (x - min) / (max - min)

    如果 max == min（所有值相同），返回全 0 数组（避免除零）。
    """
    v_min = values.min()
    v_max = values.max()
    if v_max == v_min:
        return np.zeros_like(values)
    return (values - v_min) / (v_max - v_min)


def _compute_spearman_matrix(sub_df: pd.DataFrame) -> np.ndarray:
    """
    批量计算基因间的 Spearman 相关系数矩阵。

    参数:
        sub_df: Top1000 基因的表达子矩阵（行=基因，列=细胞）

    返回:
        1000×1000 的相关系数矩阵（对称矩阵，对角线为1）

    实现说明:
        scipy.stats.spearmanr 支持传入整个矩阵，一次性计算所有列对的相关系数。
        注意 spearmanr 需要的输入格式是 (n_observations, n_variables)，
        即每列是一个变量（基因），所以需要转置。
    """
    # sub_df: 行=基因(1000), 列=细胞(300或100)
    # spearmanr 需要: 行=观测(细胞), 列=变量(基因)
    # 所以传入 sub_df.T (转置后 行=细胞, 列=基因)
    matrix = sub_df.values.T  # shape: (n_cells, n_genes)

    # spearmanr 返回 (correlation_matrix, p_value_matrix)
    corr_matrix, _ = spearmanr(matrix)

    # 如果只有一个变量，spearmanr 返回标量，这里不会出现（我们有1000个基因）
    return corr_matrix


def compute_all_edge_weights(
    G: nx.Graph,
    cancer_sub_df: pd.DataFrame,
    tcell_sub_df: pd.DataFrame,
    cancer_full_df: pd.DataFrame,
    tcell_full_df: pd.DataFrame,
) -> nx.Graph:
    """
    为图中所有边计算权重。

    参数:
        G: 已构建的无向图（由 graph_builder 模块生成）
        cancer_sub_df: CancerCell Top1000 基因的表达子矩阵
        tcell_sub_df: TCell Top1000 基因的表达子矩阵
        cancer_full_df: CancerCell 完整基因表达矩阵（用于计算均值）
        tcell_full_df: TCell 完整基因表达矩阵（用于计算均值）

    返回:
        同一个图 G，但每条边新增 'weight' 属性
    """
    # ==============================================================
    # 第一部分：计算 Intracellular Edges 的权重
    # ==============================================================

    # --- CancerCell 的 Spearman 相关系数矩阵 ---
    print("    计算 CancerCell Spearman 相关系数矩阵...")
    cancer_corr = _compute_spearman_matrix(cancer_sub_df)
    cancer_genes = cancer_sub_df.index.tolist()
    # 建立基因名到索引的映射（快速查找）
    cancer_gene_to_idx = {gene: i for i, gene in enumerate(cancer_genes)}

    # --- TCell 的 Spearman 相关系数矩阵 ---
    print("    计算 TCell Spearman 相关系数矩阵...")
    tcell_corr = _compute_spearman_matrix(tcell_sub_df)
    tcell_genes = tcell_sub_df.index.tolist()
    tcell_gene_to_idx = {gene: i for i, gene in enumerate(tcell_genes)}

    # --- 收集所有 Intracellular Edges 的 |Spearman| 值 ---
    # 分别对 CancerCell 和 TCell 进行 MinMax 标准化
    print("    为 Intracellular Edges 赋权重...")

    # CancerCell 内部边：取上三角矩阵的所有值
    cancer_abs_corr = np.abs(cancer_corr)
    # 获取上三角索引（不含对角线）
    n_cancer = len(cancer_genes)
    triu_indices_cancer = np.triu_indices(n_cancer, k=1)
    cancer_intra_values = cancer_abs_corr[triu_indices_cancer]
    # MinMax 标准化
    cancer_intra_normalized = _minmax_normalize(cancer_intra_values)

    # TCell 内部边：同理
    tcell_abs_corr = np.abs(tcell_corr)
    n_tcell = len(tcell_genes)
    triu_indices_tcell = np.triu_indices(n_tcell, k=1)
    tcell_intra_values = tcell_abs_corr[triu_indices_tcell]
    tcell_intra_normalized = _minmax_normalize(tcell_intra_values)

    # --- 将归一化后的权重赋给图中的边 ---
    # CancerCell 边
    idx = 0
    for i in range(n_cancer):
        for j in range(i + 1, n_cancer):
            node_a = f"{cancer_genes[i]}/CancerCell"
            node_b = f"{cancer_genes[j]}/CancerCell"
            # 权重 = 1 - MinMax(|Spearman|)
            G[node_a][node_b]["weight"] = 1.0 - cancer_intra_normalized[idx]
            idx += 1

    # TCell 边
    idx = 0
    for i in range(n_tcell):
        for j in range(i + 1, n_tcell):
            node_a = f"{tcell_genes[i]}/TCell"
            node_b = f"{tcell_genes[j]}/TCell"
            G[node_a][node_b]["weight"] = 1.0 - tcell_intra_normalized[idx]
            idx += 1

    # ==============================================================
    # 第二部分：计算 Intercellular Edges 的权重
    # ==============================================================
    print("    为 Intercellular Edges 赋权重...")

    # 收集所有 Intercellular Edges 及其均值乘积
    inter_edges = []  # [(node_a, node_b, product), ...]

    for u, v, data in G.edges(data=True):
        if data.get("edge_type") != "intercellular":
            continue

        # 解析节点标识符："{基因名}/{细胞类型}"
        gene_u, celltype_u = u.rsplit("/", 1)
        gene_v, celltype_v = v.rsplit("/", 1)

        # 确定哪个是配体端、哪个是受体端
        # 配体在一个细胞类型，受体在另一个
        if celltype_u == "CancerCell" and celltype_v == "TCell":
            # gene_u 在 CancerCell 中的均值
            mean_u = cancer_full_df.loc[gene_u].mean() if gene_u in cancer_full_df.index else 0.0
            # gene_v 在 TCell 中的均值
            mean_v = tcell_full_df.loc[gene_v].mean() if gene_v in tcell_full_df.index else 0.0
        elif celltype_u == "TCell" and celltype_v == "CancerCell":
            mean_u = tcell_full_df.loc[gene_u].mean() if gene_u in tcell_full_df.index else 0.0
            mean_v = cancer_full_df.loc[gene_v].mean() if gene_v in cancer_full_df.index else 0.0
        else:
            # 理论上不会到这里
            mean_u, mean_v = 0.0, 0.0

        product = mean_u * mean_v
        inter_edges.append((u, v, product))

    # 对所有 Intercellular Edges 的乘积做 MinMax 标准化
    if inter_edges:
        products = np.array([e[2] for e in inter_edges])
        products_normalized = _minmax_normalize(products)

        # 赋权重：1 - MinMax(均值乘积)
        for i, (u, v, _) in enumerate(inter_edges):
            G[u][v]["weight"] = 1.0 - products_normalized[i]

    print(f"    权重计算完成: {G.number_of_edges()} 条边已赋权")
    return G
