"""Build the reading index and verify that snapshots match the original workspace."""
from pathlib import Path
from lean import declarations, ROOT

# First column is the historical report number. The module IDs follow audit_all.sh.
notes = """02 势垒单边界、见证比率、单步算术。另需势垒预算和 Taylor 上界。
02 线性路由、环流分解、加权平均选边。查询开销另计。
04 同尺度递归和重频项模型的参数权衡。先证明模型适用。
05 扩展层增长与相交。匹配算法的分层构造另证。
03 Trie 路由守恒、公共前缀消去。R10 已指出多尺度跳数缺口。
06 星形分裂代价、精化、短路径计数。按各自模型使用。
07 子树体积双计数、命中期望和提升守恒。核对条件分布。
08 固定对交换性、拆点、舍入。自适应更新需新论证。
08 梯度维护、单根负载和长路径权重。区分固定边与自选边。
09 稀疏度与负载乘积、长度代理、多尺度求和。需控制代理长度。
11 阈值、组堆和投影正交性。显式全部更新仍可能很贵。
11 对称间隙、势差伸缩、Euler 偏移与割。查询结构另证。
12 Hodge 算子和抽样质量。核对混合与见证范数。
13 二阶矩、好边质量与命中概率。需实际随机过程满足矩条件。
14 平方分布漂移、截断步与重建预算。仅适用于满足触发条件的轨迹。
15 归一化梯度冻结与两种抽样的标量坏例。图上可达性另证。
16 分层权衡、割信号抵消和翻倍。不能由单边推全程。
17 核与外部分解后的二选一。构造及其维护成本另计。
18 提升比率、多尺度直径递推和负载。要求每层直径可控。
19 球势、桥边与加权偏移。M23 给出双边割限制。
19 MSF 级联上界、投影行和与预算。需实现投影和收费。
19 松弛长度数值和等差求和。未编码真实 IPM 状态演化。
20 双边割及一般割的符号抵消。只限制该类割势。
20 冻结信号、反向 Markov、相对 Taylor 余项和重定心。注意指数。
21 伴随范数、行和、修正和误差预算。守恒修正的构造另证。
21 批步下降、截断、振荡二次式与阈值。区分上界失效和真实反例。
21 绕路守卫与级联。只限相应交换规则。
22 加权 Hodge 步和均衡振荡。未证明混合策略全局速率。
22 梯子衰减、BoxQuad 目标比较与逐点 Huber 恒等式。内层复杂度另计。
23 射线最优性、活跃集预算与高信号修正。需单步下降、守恒和信号下限。
24 范数下界、二范数球包含与软阈值。缺原对偶迭代不变量。
25 软阈值和线性收费坏例、能量平衡、条件深度。图族参数需独立验证。
26 贴壁驻点、增长帽、分段计数。hslam 与 hcross 是输入。
27 单侧主控、线搜索挡板、二极管符号与蛇形平均值。参见新增收缩证明。
28 返回流比例、泄漏和内层标量障碍。未证精确双向等价。
29 交换守卫、StarShift、Voronoi 和递归权衡。核对邻域及代价模型。
30 冻结长度、SP 支撑线、小并大。总时间用到了假设的单轮开销。
31 负圈阈值、门户预算和条件工作量。缺路径状态与重建证明。
32 单尺度见证和条件工作量。平面部分只证阈值等价。
33 对称泛函、DAG、距离坐标和阻断流。需限定表示和扫描方式。
34 四层图可达性、3/2 间隙、反对称性和匹配。时间下界依赖猜想。
34 双层漂移、触发次数与总成本。检查 hpack、hW1、hW2、hWg。
35 下降算术、秩一更新、反单调与单项 min-plus 比较。未证 APSP 时间下界。
36 SP 递归可行性和 Johnson 不变量。没有通用最小费用流证书。
37 递归必要条件、剪枝上界和直径条件。报告把上界读反。
38 深度改挂、鸽巢和条件直径。割电导常数见修订。
39 重心和多树条件推论、整批重建与副本开销。必须扣除重边。
40 浅层预算、逐跳舍入和同步高度。重标号下界是前提。""".splitlines()


def link(p, label=None):
    return f'[{label or p.name}](../../{p.name})'


def build():
    files = sorted((ROOT / 'proofs').glob('M*.lean'))
    parent = ROOT.parent.parent
    assert len(files) == len(notes) == 48
    reports = {p.name[:2]: p for p in parent.glob('[0-9][0-9]_*.md') if p.name[:2] != '00'}
    assert len(reports) == 40
    out = ['# 旧版索引 · 仅供追溯', '', '[路线图](README.md) · [子定理](lemmas.md) · [受限下界](barriers.md) · [勘误](audit.md)', '',
           'M 是原审计脚本的模块顺序，R 是历史报告编号。点击 M 查看原文，展开下方模块可直达声明行。R 链接需要原工作区。原注释与报告保留历史措辞，引用时以声明前提和本次勘误为准。', '',
           '| 模块 | 报告 | 核心内容与限制 |', '|---|---|---|']
    decls = []
    for i, (p, note) in enumerate(zip(files, notes), 1):
        assert p.name.startswith(f'M{i:02}_')
        assert p.read_bytes() == (parent / 'lean_proofs' / p.name[4:]).read_bytes()
        r, desc = note.split(' ', 1)
        path = p.relative_to(ROOT)
        out.append(f'| [{p.name[:3]}]({path}) | {link(reports[r], "R"+r)} | {desc} |')
        decls.append(p)
    out.extend(['', '## 逐条声明', '', '原快照含 192 个 theorem、18 个公开 lemma。另一个 private lemma 随所在文件编译。新增 5 条独立列在 Repairs。[公理清单](evidence/axioms.tsv)', ''])
    for p in decls + [ROOT / 'checks/Repairs.lean']:
        rows = declarations(p)
        out += [f'<details><summary>{p.stem} ({len(rows)})</summary>', '']
        for kind, name, line in rows:
            out.append(f'- {kind} [{name.split(".",2)[-1]}]({p.relative_to(ROOT)}#L{line})')
        out += ['', '</details>', '']
    out += ['## 历史材料与实验', '', '根目录的 [早期总览](../../00_MASTER_REPORT.md)、[末版总表](../../00_MASTER_THEOREM_MAP_39_MODULES.md) 与 [白板](../../route1/WHITEBOARD.md) 按时间保存。以下从报告正文抽取脚本名，同一脚本可出现多次。', '']
    scripts = sorted((ROOT / 'experiments').glob('verify*.py'))
    assert len(scripts) == 75
    for p in scripts:
        assert p.read_bytes() == (parent / p.name).read_bytes()
    used = set()
    for r, p in sorted(reports.items()):
        src = p.read_text()
        refs = [s for s in scripts if s.name in src]
        used.update(refs)
        out += [f'- {link(p, "R"+r+" · "+p.stem[3:])}']
        out.extend(f'  - [{s.stem}](experiments/{s.name})' for s in refs)
    out += ['', '### 其余脚本', '']
    out.extend(f'- [{s.stem}](experiments/{s.name})' for s in scripts if s not in used)
    (ROOT / 'index.md').write_text('\n'.join(out)+'\n')


if __name__ == '__main__':
    build()
