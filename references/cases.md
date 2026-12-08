# 建模示例与来源

## 聚合物电解质

按键连区分醚氧、羰基氧和氨基甲酸酯单键氧。若对照结构没有三嗪氮，将该选择设为空列表。若存在三嗪氮但采样窗口内没有近邻，保留零值并报告截止半径。有限线性链模型只能描述所建链段。

## 碳酸酯电解液

从体积比换算分子数时记录密度对应温度，尤其要说明 EC 的相态。添加剂质量分数应写清分母。异构体比例未知时可分组试算，分别报告组成、实际浓度和独立重复。

## 原始资料与工具

- OpenMM：https://docs.openmm.org/latest/userguide/
- PACKMOL：https://m3g.github.io/packmol/userguide.shtml
- RadonPy：https://github.com/RadonPy/RadonPy
- Amber/GAFF：https://ambermd.org/antechamber/antechamber.html
- MDAnalysis：https://docs.mdanalysis.org/stable/documentation_pages/analysis/rdf.html
- ORCA密度/静电势工具：https://www.faccts.de/docs/orca/6.1/manual/contents/utilitiesvisualization/utilities.html
- 碳酸酯溶剂化研究：https://doi.org/10.1039/D1SC04265C
- 离子参数敏感性：https://doi.org/10.1039/D4SC03325F
- PsiRESP及拟合定义：https://doi.org/10.21105/joss.04100
- 公开TFSI参数入口：https://github.com/Liu-group/AutoSolvate/tree/master/docs/_data

链接用于核验和选型；使用时检查实际内容、版本、授权与适用范围，不把引用列表当成参数文件。
