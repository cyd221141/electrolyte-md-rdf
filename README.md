# electrolyte-md-rdf

用于聚合物和液态电解液的 Codex 技能，也可直接运行 Python 脚本。支持 PACKMOL 装箱、OpenMM 分阶段模拟，以及已有轨迹的径向分布函数（RDF）与配位数分析。

**一个阴离子的两个氧同时靠近 Li⁺，应该算几个近邻？** 按氧位点计为 2，按阴离子去重计为 1。本工具分别报告这两个量，并区分结构中缺少某类位点和采样期间没有接触。

## 安装与自检

在 Codex 默认技能目录安装。已有同名技能时请保留本地修改。

```sh
git clone https://github.com/cyd221141/electrolyte-md-rdf.git ~/.codex/skills/electrolyte-md-rdf
cd ~/.codex/skills/electrolyte-md-rdf
python -m pip install -r requirements.txt
python scripts/probe.py
python scripts/selftest.py --out results/check
```

建议使用独立 Python 环境。自检自动生成两帧周期盒、分析表和图件。查看 results/check/test_results.json，重复测试请换新目录。脚本使用断言校验输入，请保持 Python 默认断言开启。

新建 Codex 会话后可输入

> 使用 $electrolyte-md-rdf 核对我的拓扑和轨迹，分别统计 Li⁺ 周围的氧位点数和去重阴离子数，列出截止半径、采样窗口和缺失位点。

## 分析自己的轨迹

复制并修改[分析模板](assets/analysis.example.json)。索引从 0 开始，路径相对于配置文件。按拓扑为每个原子填写分子编号，并核对周期盒、位点和截止半径。

```sh
python scripts/rdf.py --config analysis.json --out results/rdf
python scripts/plot_rdf.py --csv results/rdf/rdf.csv --out results/figures
```

## 从头建模

另行安装 PACKMOL 及其运行库。先用四个 Ar 原子测试完整流程，将下方路径换为实际程序路径。

```sh
python scripts/selftest.py --out results/full --packmol /path/to/packmol
```

按[参数格式与单位](references/schema.md)准备组分文件，修改[任务模板](assets/job.example.json)后运行

```sh
python scripts/md_job.py prepare --config job.json --out results/md --packmol /path/to/packmol
python scripts/md_job.py run --config job.json --out results/md --platform CPU
```

模板中的组分路径需要自行填写。仓库不附带生产力场或研究轨迹。短测试仅验证程序流程，实际研究仍需检查参数、平衡和独立采样。

[技能说明](SKILL.md) · [建模](references/modeling.md) · [分析约定](references/analysis.md) · [资料来源](references/cases.md) · [验证范围](references/validation.md) · [MIT 许可](LICENSE)
