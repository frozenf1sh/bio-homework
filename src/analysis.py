"""
中心性分析模块

负责：
1. 计算 MST 中每个节点的度中心性（Degree Centrality）
2. 计算 MST 中每个节点的介数中心性（Betweenness Centrality）
3. 提取 Top 50 节点

概念说明：
- 度中心性：一个节点直接连接的边数占总可能连接数的比例。
  在 MST（树）中，度越高意味着该基因是"枢纽"，连接了很多通路分支。

- 介数中心性：网络中所有节点对之间的最短路径中，经过该节点的比例。
  介数越高意味着该基因是信号传递的"必经之路"/"交通要道"。
  在树中，删掉高介数节点会导致大量节点对无法连通。
"""

import networkx as nx


def compute_centrality_top50(
    mst: nx.Graph, top_n: int = 50
) -> tuple[set[str], set[str]]:
    """
    计算 MST 的度中心性和介数中心性，返回各自的 Top N 节点。

    参数:
        mst: 最小生成树 (networkx.Graph)
        top_n: 取前多少名，默认 50

    返回:
        (degree_top_genes, betweenness_top_genes)
        - degree_top_genes: 度中心性 Top50 的基因名集合（去掉了细胞类型后缀）
        - betweenness_top_genes: 介数中心性 Top50 的基因名集合

    说明:
        返回的基因名去掉了 "/CancerCell" 或 "/TCell" 后缀，
        以便在韦恩图中跨癌症类型进行比较。
    """
    # ----------------------------------------------------------
    # 度中心性
    # ----------------------------------------------------------
    # degree_centrality = 节点的度 / (n-1)
    degree_centrality = nx.degree_centrality(mst)

    # 按度中心性降序排列，取 Top N
    degree_sorted = sorted(
        degree_centrality.items(), key=lambda x: x[1], reverse=True
    )
    degree_top_nodes = [node for node, _ in degree_sorted[:top_n]]

    # 提取基因名（去掉细胞类型后缀）
    degree_top_genes = set(_extract_gene_name(node) for node in degree_top_nodes)

    # ----------------------------------------------------------
    # 介数中心性
    # ----------------------------------------------------------
    # betweenness_centrality: 所有最短路径中经过该节点的比例
    betweenness_centrality = nx.betweenness_centrality(mst)

    # 按介数中心性降序排列，取 Top N
    betweenness_sorted = sorted(
        betweenness_centrality.items(), key=lambda x: x[1], reverse=True
    )
    betweenness_top_nodes = [node for node, _ in betweenness_sorted[:top_n]]

    # 提取基因名
    betweenness_top_genes = set(
        _extract_gene_name(node) for node in betweenness_top_nodes
    )

    return degree_top_genes, betweenness_top_genes


def _extract_gene_name(node_id: str) -> str:
    """
    从节点标识符中提取基因名。

    "TP53/CancerCell" → "TP53"
    "CD274/TCell" → "CD274"
    """
    return node_id.rsplit("/", 1)[0]
