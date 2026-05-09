"""
图构建模块

负责：
1. 构建 CancerCell 和 TCell 各自的无向完全图（Intracellular Edges）
2. 根据配体-受体关系添加跨细胞类型的边（Intercellular Edges）
3. 合并为一个完整的跨细胞类型带权无向图

术语说明：
- Intracellular Edge（胞内边）：同一细胞类型内两个基因之间的边
- Intercellular Edge（胞间边）：不同细胞类型之间通过配体-受体关系连接的边
- 节点标识符格式："{基因名}/{细胞类型}"，如 "TP53/CancerCell"
"""

import networkx as nx
from itertools import combinations


def build_combined_graph(
    cancer_top_genes: list[str],
    tcell_top_genes: list[str],
    lr_pairs: list[tuple[str, str]],
) -> nx.Graph:
    """
    构建跨细胞类型的无向图（尚未赋权重，权重由 edge_weight 模块计算）。

    参数:
        cancer_top_genes: CancerCell 的 Top1000 高变基因名列表
        tcell_top_genes: TCell 的 Top1000 高变基因名列表
        lr_pairs: 配体-受体对列表 [(ligand, receptor), ...]

    返回:
        networkx.Graph 对象，包含：
        - 2000 个节点（CancerCell 1000 + TCell 1000）
        - Intracellular Edges（无向完全图内的边）
        - Intercellular Edges（跨细胞的配体-受体连接边）
        每条边有属性 edge_type = "intracellular" 或 "intercellular"
    """
    G = nx.Graph()

    # ----------------------------------------------------------
    # 1. 添加节点
    # ----------------------------------------------------------
    # CancerCell 节点：格式 "基因名/CancerCell"
    cancer_nodes = [f"{gene}/CancerCell" for gene in cancer_top_genes]
    # TCell 节点：格式 "基因名/TCell"
    tcell_nodes = [f"{gene}/TCell" for gene in tcell_top_genes]

    G.add_nodes_from(cancer_nodes, cell_type="CancerCell")
    G.add_nodes_from(tcell_nodes, cell_type="TCell")

    # ----------------------------------------------------------
    # 2. 构建 CancerCell 无向完全图（Intracellular Edges）
    # ----------------------------------------------------------
    # combinations 生成所有无序对，避免重复
    print("    构建 CancerCell 完全图...")
    cancer_edges = [
        (f"{g1}/CancerCell", f"{g2}/CancerCell", {"edge_type": "intracellular"})
        for g1, g2 in combinations(cancer_top_genes, 2)
    ]
    G.add_edges_from(cancer_edges)

    # ----------------------------------------------------------
    # 3. 构建 TCell 无向完全图（Intracellular Edges）
    # ----------------------------------------------------------
    print("    构建 TCell 完全图...")
    tcell_edges = [
        (f"{g1}/TCell", f"{g2}/TCell", {"edge_type": "intracellular"})
        for g1, g2 in combinations(tcell_top_genes, 2)
    ]
    G.add_edges_from(tcell_edges)

    # ----------------------------------------------------------
    # 4. 添加 Intercellular Edges（配体-受体跨细胞连接）
    # ----------------------------------------------------------
    print("    添加 Intercellular Edges...")
    cancer_gene_set = set(cancer_top_genes)
    tcell_gene_set = set(tcell_top_genes)

    intercellular_count = 0
    for ligand, receptor in lr_pairs:
        # 方向1：配体在 CancerCell，受体在 TCell
        if ligand in cancer_gene_set and receptor in tcell_gene_set:
            node_a = f"{ligand}/CancerCell"
            node_b = f"{receptor}/TCell"
            # 只有当这条边不存在时才添加（避免完全图内的边被覆盖）
            if not G.has_edge(node_a, node_b):
                G.add_edge(node_a, node_b, edge_type="intercellular")
                intercellular_count += 1

        # 方向2：配体在 TCell，受体在 CancerCell
        if ligand in tcell_gene_set and receptor in cancer_gene_set:
            node_a = f"{ligand}/TCell"
            node_b = f"{receptor}/CancerCell"
            if not G.has_edge(node_a, node_b):
                G.add_edge(node_a, node_b, edge_type="intercellular")
                intercellular_count += 1

    print(f"    Intercellular Edges 数量: {intercellular_count}")

    return G
