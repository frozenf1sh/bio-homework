"""
主入口脚本：串联所有实验步骤

运行方式：
    cd bio/
    pip install -r requirements.txt
    python -m src.main
"""

import os
import sys
from pathlib import Path

# ============================================================
# 项目根目录自动检测
# ============================================================
# 无论从哪里运行，都能正确找到 InputData/ 等目录
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# 三种癌症类型
CANCER_TYPES = ["LungTumor", "ColonTumor", "BreastTumor"]


def main():
    """主函数：依次执行所有实验步骤"""

    print("=" * 60)
    print("基于图模型的癌细胞-T细胞通讯分析")
    print("=" * 60)

    # ----------------------------------------------------------
    # 导入各模块（延迟导入，方便单独测试各模块）
    # ----------------------------------------------------------
    from src.data_loader import load_gene_expression, load_ligand_receptor_pairs
    from src.gene_selection import select_top_genes
    from src.graph_builder import build_combined_graph
    from src.edge_weight import compute_all_edge_weights
    from src.mst_solver import solve_mst
    from src.analysis import compute_centrality_top50
    from src.visualization import plot_signaling_pathway, plot_venn_diagram

    # ----------------------------------------------------------
    # 加载配体-受体关系（三种癌症共用）
    # ----------------------------------------------------------
    lr_path = PROJECT_ROOT / "实验报告" / "LigandReceptor_Human.txt"
    lr_pairs = load_ligand_receptor_pairs(lr_path)
    print(f"\n已加载 {len(lr_pairs)} 对配体-受体关系")

    # ----------------------------------------------------------
    # 存储每种癌症的分析结果，后续绘制韦恩图时使用
    # ----------------------------------------------------------
    all_degree_top50 = {}   # {癌症类型: set(基因名)}
    all_between_top50 = {}  # {癌症类型: set(基因名)}

    # ----------------------------------------------------------
    # 对每种癌症类型执行完整流程
    # ----------------------------------------------------------
    for cancer_type in CANCER_TYPES:
        print(f"\n{'='*60}")
        print(f"正在处理：{cancer_type}")
        print(f"{'='*60}")

        # 步骤1：加载基因表达数据
        print("\n[步骤1] 加载基因表达数据...")
        cancer_df = load_gene_expression(PROJECT_ROOT, cancer_type, "CancerCell")
        tcell_df = load_gene_expression(PROJECT_ROOT, cancer_type, "TCell")
        print(f"  CancerCell: {cancer_df.shape[0]} 基因 × {cancer_df.shape[1]} 细胞")
        print(f"  TCell: {tcell_df.shape[0]} 基因 × {tcell_df.shape[1]} 细胞")

        # 步骤2：筛选 Top1000 高变基因
        print("\n[步骤2] 筛选 Top1000 高变基因...")
        cancer_top_genes, cancer_sub_df = select_top_genes(cancer_df, top_n=1000)
        tcell_top_genes, tcell_sub_df = select_top_genes(tcell_df, top_n=1000)
        print(f"  CancerCell Top1000 筛选完成")
        print(f"  TCell Top1000 筛选完成")

        # 步骤3-4：构建带权无向图
        print("\n[步骤3-4] 构建跨细胞类型带权无向图...")
        graph = build_combined_graph(
            cancer_top_genes, tcell_top_genes, lr_pairs
        )
        print(f"  图节点数: {graph.number_of_nodes()}")
        print(f"  图边数: {graph.number_of_edges()}")

        # 步骤5：计算边权重
        print("\n[步骤5] 计算边权重...")
        graph = compute_all_edge_weights(
            graph, cancer_sub_df, tcell_sub_df, cancer_df, tcell_df
        )

        # 步骤6：求解最小生成树
        print("\n[步骤6] 求解最小生成树 (MST)...")
        mst = solve_mst(graph)
        print(f"  MST 边数: {mst.number_of_edges()}")

        # 步骤7：可视化通讯信号通路
        print("\n[步骤7] 可视化通讯信号通路...")
        output_dir = PROJECT_ROOT / "output"
        output_dir.mkdir(exist_ok=True)
        plot_signaling_pathway(mst, cancer_type, output_dir)

        # 步骤8：中心性分析
        print("\n[步骤8] 计算中心性指标...")
        degree_top50, between_top50 = compute_centrality_top50(mst, top_n=50)
        all_degree_top50[cancer_type] = degree_top50
        all_between_top50[cancer_type] = between_top50
        print(f"  度中心性 Top50 和介数中心性 Top50 已计算")

    # ----------------------------------------------------------
    # 汇总：绘制韦恩图
    # ----------------------------------------------------------
    print(f"\n{'='*60}")
    print("绘制韦恩图...")
    print(f"{'='*60}")

    output_dir = PROJECT_ROOT / "output"
    plot_venn_diagram(
        all_degree_top50, "度中心性 (Degree Centrality) Top50",
        output_dir / "venn_degree_centrality.png"
    )
    plot_venn_diagram(
        all_between_top50, "介数中心性 (Betweenness Centrality) Top50",
        output_dir / "venn_betweenness_centrality.png"
    )

    print("\n" + "=" * 60)
    print("全部分析完成！结果保存在 output/ 目录下。")
    print("=" * 60)


if __name__ == "__main__":
    main()
