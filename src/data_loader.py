"""
数据加载模块

负责：
1. 读取基因表达矩阵 CSV 文件
2. 读取配体-受体相互作用文件
"""

import pandas as pd
from pathlib import Path


def load_gene_expression(project_root: Path, cancer_type: str, cell_type: str) -> pd.DataFrame:
    """
    加载指定癌症类型和细胞类型的基因表达矩阵。

    参数:
        project_root: 项目根目录路径
        cancer_type: 癌症类型，如 "LungTumor", "ColonTumor", "BreastTumor"
        cell_type: 细胞类型，"CancerCell" 或 "TCell"

    返回:
        pandas DataFrame，行索引=基因名，列索引=细胞名，值=表达水平

    文件格式示例：
        "",           "Cell_1", "Cell_2", ...
        "A1BG-AS1",   0,        0,        ...
        "A1CF",       0,        0,        ...
    """
    # 构造文件路径：InputData/{癌症类型}_{细胞类型}_GeneExpression.csv
    filename = f"{cancer_type}_{cell_type}_GeneExpression.csv"
    filepath = project_root / "InputData" / filename

    if not filepath.exists():
        raise FileNotFoundError(f"找不到数据文件: {filepath}")

    # 读取 CSV：第一列为行索引（基因名），第一行为列名（细胞名）
    df = pd.read_csv(filepath, index_col=0)

    return df


def load_ligand_receptor_pairs(filepath: Path) -> list[tuple[str, str]]:
    """
    加载配体-受体相互作用文件。

    参数:
        filepath: LigandReceptor_Human.txt 的路径

    返回:
        配体-受体对的列表，每个元素为 (配体基因名, 受体基因名)

    文件格式：Tab 分隔，无表头
        ICOSLG\tICOS
        ICOSLG\tCD28
        CD80\tCD28
        ...
    """
    if not filepath.exists():
        raise FileNotFoundError(f"找不到配体-受体文件: {filepath}")

    pairs = []
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) == 2:
                ligand, receptor = parts[0].strip(), parts[1].strip()
                pairs.append((ligand, receptor))

    return pairs
