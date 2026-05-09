"""
可视化模块

负责：
1. 绘制细胞通讯信号通路图（MST 中 Intercellular Edges + 5阶邻居）
2. 绘制韦恩图（比较三种癌症的 Top50 关键基因）

可视化设计：
- 通路图：CancerCell 节点用红色，TCell 节点用蓝色
           Intracellular 边用灰色，Intercellular 边用金色加粗
- 韦恩图：三集合韦恩图展示三种癌症的交集/差集
"""

import networkx as nx
import matplotlib.pyplot as plt
import matplotlib
from matplotlib_venn import venn3
from pathlib import Path
from collections import deque

# 使用非交互式后端（服务器/无GUI环境兼容）
matplotlib.use("Agg")

# 设置中文字体支持
plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def _extract_pathway_subgraph(mst: nx.Graph, depth: int = 5) -> nx.Graph:
    """
    从 MST 中提取通讯信号通路子图：
    找出所有 Intercellular Edges，从其端点出发做 BFS 扩展 depth 步。

    参数:
        mst: 最小生成树
        depth: BFS 扩展深度（向两端延展的阶数）

    返回:
        子图 (networkx.Graph)，包含通路中的节点和边
    """
    # 1. 找出 MST 中所有 Intercellular Edges 的端点
    seed_nodes = set()
    for u, v, data in mst.edges(data=True):
        if data.get("edge_type") == "intercellular":
            seed_nodes.add(u)
            seed_nodes.add(v)

    if not seed_nodes:
        print("    警告：MST 中没有 Intercellular Edges！")
        return nx.Graph()

    # 2. 从所有种子节点出发，BFS 扩展 depth 步
    # 收集所有在 depth 步内可达的节点
    visited = set()
    queue = deque()

    for node in seed_nodes:
        queue.append((node, 0))
        visited.add(node)

    while queue:
        current, dist = queue.popleft()
        if dist >= depth:
            continue
        for neighbor in mst.neighbors(current):
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append((neighbor, dist + 1))

    # 3. 提取包含这些节点的子图
    subgraph = mst.subgraph(visited).copy()
    return subgraph


def plot_signaling_pathway(
    mst: nx.Graph, cancer_type: str, output_dir: Path
) -> None:
    """
    绘制细胞通讯信号通路图。

    参数:
        mst: 最小生成树
        cancer_type: 癌症类型名称（用于标题和文件名）
        output_dir: 输出目录
    """
    # 提取通路子图
    subgraph = _extract_pathway_subgraph(mst, depth=5)

    if subgraph.number_of_nodes() == 0:
        print(f"    {cancer_type}: 无通路可绘制")
        return

    print(f"    通路子图: {subgraph.number_of_nodes()} 节点, {subgraph.number_of_edges()} 边")

    # 创建图形
    fig, ax = plt.subplots(1, 1, figsize=(16, 12))

    # 使用力导向布局（spring layout）
    # k 控制节点间距，iterations 控制迭代次数
    pos = nx.spring_layout(subgraph, k=2.0, iterations=50, seed=42)

    # ----------------------------------------------------------
    # 分类节点颜色
    # ----------------------------------------------------------
    cancer_nodes = [n for n in subgraph.nodes() if n.endswith("/CancerCell")]
    tcell_nodes = [n for n in subgraph.nodes() if n.endswith("/TCell")]

    # ----------------------------------------------------------
    # 分类边颜色和样式
    # ----------------------------------------------------------
    intra_edges = [
        (u, v) for u, v, d in subgraph.edges(data=True)
        if d.get("edge_type") == "intracellular"
    ]
    inter_edges = [
        (u, v) for u, v, d in subgraph.edges(data=True)
        if d.get("edge_type") == "intercellular"
    ]

    # ----------------------------------------------------------
    # 绘制边
    # ----------------------------------------------------------
    # Intracellular 边：浅灰色细线
    nx.draw_networkx_edges(
        subgraph, pos, edgelist=intra_edges,
        edge_color="#CCCCCC", width=0.5, alpha=0.6, ax=ax
    )
    # Intercellular 边：金色粗线（重点突出）
    nx.draw_networkx_edges(
        subgraph, pos, edgelist=inter_edges,
        edge_color="#FF8C00", width=2.5, alpha=0.9, ax=ax
    )

    # ----------------------------------------------------------
    # 绘制节点
    # ----------------------------------------------------------
    # CancerCell 节点：红色
    nx.draw_networkx_nodes(
        subgraph, pos, nodelist=cancer_nodes,
        node_color="#FF6B6B", node_size=80, alpha=0.8, ax=ax
    )
    # TCell 节点：蓝色
    nx.draw_networkx_nodes(
        subgraph, pos, nodelist=tcell_nodes,
        node_color="#4ECDC4", node_size=80, alpha=0.8, ax=ax
    )

    # ----------------------------------------------------------
    # 绘制标签（仅对 Intercellular Edge 端点显示基因名）
    # ----------------------------------------------------------
    inter_node_set = set()
    for u, v in inter_edges:
        inter_node_set.add(u)
        inter_node_set.add(v)

    # 精简标签：只显示基因名（不含细胞类型）
    labels = {}
    for node in inter_node_set:
        gene_name = node.rsplit("/", 1)[0]
        labels[node] = gene_name

    nx.draw_networkx_labels(
        subgraph, pos, labels=labels,
        font_size=7, font_weight="bold", ax=ax
    )

    # ----------------------------------------------------------
    # 图例和标题
    # ----------------------------------------------------------
    ax.set_title(
        f"{cancer_type} - 癌细胞与T细胞通讯信号通路\n"
        f"(MST Intercellular Edges + 5阶邻居)",
        fontsize=14, fontweight="bold"
    )

    # 手动添加图例
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#FF6B6B',
               markersize=10, label='CancerCell 基因'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#4ECDC4',
               markersize=10, label='TCell 基因'),
        Line2D([0], [0], color='#FF8C00', linewidth=2.5,
               label='Intercellular Edge (配体-受体)'),
        Line2D([0], [0], color='#CCCCCC', linewidth=1,
               label='Intracellular Edge (基因相关)'),
    ]
    ax.legend(handles=legend_elements, loc="upper left", fontsize=9)

    ax.axis("off")
    plt.tight_layout()

    # 保存
    filepath = output_dir / f"pathway_{cancer_type}.png"
    plt.savefig(filepath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"    已保存: {filepath}")


def plot_venn_diagram(
    data: dict[str, set[str]],
    title: str,
    output_path: Path,
) -> None:
    """
    绘制三组韦恩图。

    参数:
        data: {癌症类型: 基因名集合}，必须恰好有3个键
        title: 图标题
        output_path: 输出文件路径
    """
    if len(data) != 3:
        raise ValueError(f"韦恩图需要恰好3组数据，当前有 {len(data)} 组")

    fig, ax = plt.subplots(1, 1, figsize=(10, 8))

    # 获取三组数据
    labels = list(data.keys())
    sets = [data[label] for label in labels]

    # 绘制三集合韦恩图
    venn = venn3(
        subsets=sets,
        set_labels=labels,
        ax=ax
    )

    # 美化
    ax.set_title(title, fontsize=14, fontweight="bold", pad=20)

    # 在图下方添加各组大小信息
    info_text = " | ".join([f"{label}: {len(s)} 个基因" for label, s in zip(labels, sets)])
    ax.text(
        0.5, -0.1, info_text,
        transform=ax.transAxes, ha="center", fontsize=10, color="gray"
    )

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  已保存: {output_path}")
