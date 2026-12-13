# 如何复核

[路线图](README.md) · [索引](index.md) · [勘误](audit.md)

本次在 2026-12-12 的工作区使用 Python 3.12.14、NumPy 2.5.5、NetworkX 3.7、Lean 4.15.0（11651562caae）与 Mathlib v4.15.0。以下命令从本目录运行。Python 环境可替换为装有同版本依赖的解释器。Lean 使用现有 Lake 项目，不会在原证明目录生成构建产物。

~~~bash
set -eu
PY=../../../dcrsi-venv/bin/python
RUN=$(mktemp -d)
"$PY" -B checks/counterexamples.py > "$RUN/counterexamples.txt"
diff -u evidence/counterexamples.txt "$RUN/counterexamples.txt"

source ../../../lean_accel/env.sh
"$PY" -B checks/lean.py ../../../lean_accel/bench > "$RUN/axioms.tsv"
diff -u evidence/axioms.tsv "$RUN/axioms.tsv"

"$PY" -B checks/experiments.py "$RUN/experiments"
diff -u evidence/experiments.tsv "$RUN/experiments/status.tsv"
echo "$RUN"
~~~

## 核查范围

- [Lean 检查器](checks/lean.py) 从模块读取命名空间和公开声明，向原文附加逐条公理查询，在每个文件独立的 Lean 会话中重放。检查返回码、警告、占位符、声明覆盖和公理白名单。原 48 个模块共 192 条 theorem、18 条公开 lemma，另有一条 private lemma 随文件编译。新增 [Repairs](checks/Repairs.lean) 的 5 条 theorem 分列在最后。共 215 条公开声明，依赖均在 propext、Classical.choice、Quot.sound 内。[结果](evidence/axioms.tsv)
- [原实验重跑](checks/experiments.py) 在独立进程运行全部 75 个原脚本，开启断言，单脚本限时 480 秒。此次全部退出码为 0。[退出码](evidence/experiments.tsv) 覆盖所有脚本。[输出摘录](evidence/selected.log) 仅保留审计涉及的若干原始行，包括旧脚本自行打印、在勘误中已纠正的结论。重新运行产生完整日志。浮点误差、计时和依赖遍历顺序的计数可能变化。
- [独立检查](checks/counterexamples.py) 复用原图生成器，用新断言检查更低费用的网格可行解、串行链的短路径、双扫帚割和高度截断反例。网格和串行链为数值检查，割比使用有理数，高度使用整数。一般性论证见 [勘误](audit.md) 与 [下界](barriers.md)。
- [索引生成器](checks/index.py) 读取上级工作区的报告文件名和正文，核对原始证明、脚本与快照逐字节一致后重建 index.md。若原件已变化，应先审查差异。原证明名去掉 Mxx_ 前缀即可对应，实验沿用原名以保留互相导入。上级工作区仅用于回看历史材料、校验来源和重建索引。

在原工作区重建索引并校验本次记录可运行以下命令。

~~~bash
"$PY" -B checks/index.py
"$PY" -B checks/validate.py
~~~

请勿将“证明通过”解释为注释中的算法、概率模型或时间界已获机证。复审下一条结果时应先看定理签名，逐个追问关键假设由哪个构造保证，再看实验是否实际测量了同一个量。
