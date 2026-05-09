"""
最小生成树 (MST) 求解模块

负责：
对跨细胞类型的带权无向图求解最小生成树。

算法说明：
    最小生成树是一棵连接图中所有节点的树（无环连通子图），
    且所有边的权重之和最小。

    对于 2000 个节点的图，MST 恰好有 1999 条边。
    MST 会倾向于选择权重小的边，也就是说：
    - 表达相关性高的基因对（Intracellular）
    - 表达水平高的配体-受体对（Intercellular）
    更容易出现在 MST 中。

    使用 networkx 内置的 Kruskal 算法实现。
"""

import networkx as nx


def solve_mst(G: nx.Graph) -> nx.Graph:
    """
    求解输入图的最小生成树。

    参数:
        G: 带权无向图，每条边必须有 'weight' 属性

    返回:
        networkx.Graph，为 G 的最小生成树

    异常:
        如果图不连通，networkx 会抛出 NetworkXError
    """
    # 检查图是否连通
    if not nx.is_connected(G):
        # 如果图不连通，输出连通分量信息辅助调试
        components = list(nx.connected_components(G))
        raise ValueError(
            f"图不连通，无法求解 MST。"
            f"共 {len(components)} 个连通分量，"
            f"最大分量有 {max(len(c) for c in components)} 个节点。"
        )

    # 使用 Kruskal 算法求解 MST
    # networkx.minimum_spanning_tree 默认使用 Kruskal 算法
    # 它会保留边的所有属性（包括 edge_type, weight 等）
    mst = nx.minimum_spanning_tree(G, weight="weight", algorithm="kruskal")

    return mst
