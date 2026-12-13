# route1 存档

[仓库入口](../README.md) · [路线图](../ROADMAP.md) · [Lean 索引](../index.md)

route1 仓库中不属于两个 ICML 候选、单链算法和圣杯研究的其余材料，主要是 M01–M48 和 M56–M96。保留它们是因为后来的模块会引用其中的引理和反例，[路线图](../ROADMAP.md)的"其他分支和历史进展"一节给出了每个模块的一句话说明。

- [lemmas.md](lemmas.md)　可复用子定理表，区分 Lean 声明和纸笔推导。
- [barriers.md](barriers.md)　受限反例与下界，每条都写明限制的算法、访问方式和更新模型。
- [static.md](static.md)　静态割族接口，区分文献保证、可验算输出和代码中的试探构造。
- M56–M61：[projection.md](projection.md)、[serial.md](serial.md)。M62–M73：[lagged.md](lagged.md)、[harmonic.md](harmonic.md)、[contraction.md](contraction.md)、[transport.md](transport.md)、[skew.md](skew.md)、[masked.md](masked.md)。M74–M96：[local.md](local.md)、[quotient.md](quotient.md)、[reuse.md](reuse.md)、[influence.md](influence.md)、[groups.md](groups.md)、[paired.md](paired.md)、[forest.md](forest.md)、[circuit.md](circuit.md)、[proxy.md](proxy.md)、[dense.md](dense.md)、[absorb.md](absorb.md)、[promote.md](promote.md)、[batches.md](batches.md)、[reserve.md](reserve.md)、[conflicts.md](conflicts.md)、[stamped.md](stamped.md)。
- `proofs/`　M01–M48、M56–M96 和 Repairs 的 Lean 文件，仍在全库重放范围内。
- `deprecated/`　历史审计、旧版原件和处置清单，仅供追溯，不参与现行证明或校验。

这些材料里的"开放"和"仅有组件"都是研究问题，不能充当已证前提。
