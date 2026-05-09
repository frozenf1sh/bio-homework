"""
基因筛选模块

负责：
根据基因表达方差筛选 Top N 个高变基因。

原理：
    方差衡量一个基因在不同细胞间表达水平的"波动程度"。
    方差大 → 该基因在不同细胞中表达差异大 → 携带更多生物学信息。
    方差接近0 → 该基因在所有细胞中表达差不多 → 信息量低。
"""

import pandas as pd
import numpy as np


def select_top_genes(
    expression_df: pd.DataFrame, top_n: int = 1000
) -> tuple[list[str], pd.DataFrame]:
    """
    按方差筛选表达最具变异性的前 top_n 个基因。

    参数:
        expression_df: 基因表达矩阵 DataFrame
                       行索引=基因名，列=细胞，值=表达水平
        top_n: 筛选的高变基因数量，默认 1000

    返回:
        (top_gene_names, sub_df)
        - top_gene_names: Top N 基因名列表（方差从大到小排列）
        - sub_df: 仅含这些基因的表达子矩阵（行=Top N基因，列=所有细胞）

    示例:
        >>> cancer_top_genes, cancer_sub_df = select_top_genes(cancer_df, top_n=1000)
        >>> len(cancer_top_genes)
        1000
    """
    # 计算每个基因（每一行）在所有细胞（列）上的方差
    # axis=1 表示沿列方向计算（即对每行的所有列值求方差）
    gene_variances = expression_df.var(axis=1)

    # 按方差降序排列，取前 top_n 个基因
    top_genes = gene_variances.nlargest(top_n)
    top_gene_names = top_genes.index.tolist()

    # 提取这些基因的表达子矩阵（后续计算 Spearman 等用到）
    sub_df = expression_df.loc[top_gene_names]

    return top_gene_names, sub_df
