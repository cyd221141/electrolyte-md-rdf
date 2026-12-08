# 命令与配置

所有命令用已安装依赖的Python；先`python scripts/probe.py`。

## RDF

`python scripts/rdf.py --config analysis.json --out audit_v1`

analysis.json示例见assets/analysis.example.json。索引0起始；centers和每个selections互斥；molecule_ids如提供须与全体系原子数相等，一分子一个ID。start含、stop不含，stride为帧步长。缺失位点用[]。该分析只算不同集合、正交盒RDF，rmax须小于每帧最短盒边一半。输入来自用户结构/轨迹，不能从示例索引照搬。

`python scripts/plot_rdf.py --csv audit_v1/rdf.csv --out figures --weak-sites carbonyl_O triazine_N`

## 装箱与MD

`python scripts/md_job.py prepare --config job.json --out run_seed1 --packmol /absolute/path/packmol`

`python scripts/md_job.py run --config job.json --out run_seed1 --platform CUDA`

job.json见assets/job.example.json；更改配方、平台验证或阶段配置前使用新目录。配置中ns是阶段时长，不是全轨迹累计时间；温度K、压力bar、box_A为Å。示例只展示字段和语法，不是科学采样建议。

component JSON：

- name：ASCII短名称；xyz：[N,3] Å坐标；atoms：N个对象，包括element、mass（Da）、charge（e）、sigma（Å）、epsilon（kcal/mol）。原子顺序与坐标、键合索引一致。
- bonds：[i,j,r0_Å,k_kcal_mol_A2]，能量为k(r-r0)²。
- angles：[i,j,k,theta0_radian,strength_kcal_mol]，能量为strength(θ-θ0)²。
- torsions/impropers：[i,j,k,l,amplitude_kcal_mol,phase_radian,periodicity]，能量为amplitude[1+cos(nθ−phase)]。
- coul14、lj14：各自的1—4缩放系数；不假定所有组件相同。转换器不支持该格式之外的improper或混合规则。

净电荷中性检查为必要但不充分条件。请把来源、软件、电荷方案和验证记录另存manifest；仅凑齐JSON字段不等于力场正确。产出的model.json包含原子顺序和molecule_ids，位点选择仍须由化学键连识别。
