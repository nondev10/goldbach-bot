# 筛法深度综述 — 机器可读汇总表

> **核实日期**：2026-12-11 / 2026-12-12
> **核实方式**：arXiv API (`export.arxiv.org/api/query`) + Crossref API (`api.crossref.org/works`)，逐条现场拉取。
> **覆盖率**：157 篇 arXiv 文献全部核实（0 缺失）；DOI 经 Crossref 核实。
> **配套全文**：`docs/DEPTH_SURVEY.md`　**全量核实清单**：`docs/DEPTH_SURVEY_ARXIV_VERIFIED.md`

---

## 主表：8 个主题

| # | 主题 | 代表文献 | arXiv / DOI | 已核实 | 深度判定 | 对接点 | 一句话机制 |
|---|---|---|---|---|---|---|---|
| 1 | BDH 大值估计 | Bombieri–Friedlander–Iwaniec, *Primes in AP to large moduli*, Acta Math. **156** (1986) 203–251 | DOI `10.1007/bf02399204` | ✅ Crossref | **[NEVER HAD IT]** | (b)(a) | 给 $\sum_{q\le Q}$ 的大值累加估计，$Q=x^{1/2}$，但只测 $\Lambda$ 的**累加**，不含 $\Omega$ 奇偶 |
| 1b | 同上（现代修正） | Friedlander–Iwaniec, *Remarks on the B-D Large Sieve Inequalities* (2024) | `2409.19634` | ✅ | **[NEVER HAD IT]** | (b) | 同上，只是大筛的改进 |
| 1c | 同上（简化版） | Friedlander, *A weaker but simpler sieve inequality* (2026) | `2607.05707` | ✅ | **[NEVER HAD IT]** | (b) | 筛权重的相消性质，适用极短区间 |
| 2 | Chen 切换原理 | 陈景润 (1973)；J. Wu, *Chen's double sieve…* (2004) | `0705.1652`（JREF: Acta Arith. 114 (2004) 215–273） | ✅ | **[DEFERS ONLY]** | (b) | 把 $N-p$ 限制到 $P_2$，再用切换把 $P_2$ 的一部分换成 $P_1$ —— **$P_2$ 混合体恰是"奇偶未定"** |
| 2b | 同上（最新常数） | R. Li, *On Chen's theorem, Goldbach… almost prime twins II* (2024) | `2405.05727` | ✅ | **[DEFERS ONLY]** | (b) | 用 Lichtman–Pascadi 的新分布水平把 $D_{1,2}(N)$ 推到 $\ge1.9728\,C(N)N/\log^2N$ |
| 2c | 同上（教科书） | Halberstam–Richert, *Sieve Methods*, Academic Press 1974 | — | ❌ **UNVERIFIED**（Crossref 仅返回其章节 DOI `10.4064/-17-1-183-215`） | — | (b) | 切换原理的标准来源；结论属常识性引用 |
| 3 | FI 渐近筛 ★★ | Friedlander–Iwaniec, *Asymptotic sieve for primes*, Ann. of Math. (2) **148** (1998) 1041–1065 | `math/9811186`；DOI `10.2307/121035` | ✅ 双重 | **[ESCAPES]**（加公理后） | **(a)(b)** | 🔴 摘要原文：**"breaks the well-known parity problem"** —— 给经典筛**加一条额外公理**即可绕过奇偶，在稀疏序列中检测素数 |
| 3a | FI 多项式筛 | Friedlander–Iwaniec, *The polynomial $X^2+Y^4$ captures its primes*, Ann. of Math. (2) **148** (1998) 945–1040 | `math/9811185`；DOI `10.2307/121034` | ✅ 双重 | — | (a) | $a^2+b^4$ 中素数的渐近公式（验证 FI 额外公理的可行性） |
| 3b | 同上（平行变体） | Friedlander–Iwaniec, *Twin primes via exceptional characters* (2019) | Banach Center Publ. **118** 95–105；DOI `10.4064/bc118-5` | ✅ Crossref | **[DEFERS ONLY]** | (a) | 异常特征把"分布不均"变成"可利用的信号" |
| 4 | **Mangerel 的 Liouville-Goldbach** ★ | Mangerel, *On Shusterman's Goldbach-type problem for sign patterns of the Liouville function* (2024) | `2412.17199` | ✅ | **[ESCAPES]**（换目标） | **(c)** | GRH 下证明 $\exists\,a+b=N,\ \lambda(a)=\lambda(b)=-1$；工具是 **Pierce 展开**（作用在 $n/N$ 上） |
| 4b | 同上（前作） | Mangerel, *On a Goldbach-type problem for the Liouville function* (2024) | `2404.12117` | ✅ | **[ESCAPES]**（换目标） | (c) | 证明 $\|\sum_{n<N}\lambda(n)\lambda(N-n)\|<N-1$ |
| 5 | **非负模型** ★ | Grimmelt–Teräväinen, *The Exceptional Set in Goldbach's Problem with two Chen Primes* (2025) | `2508.16400` | ✅ | **[DEFERS ONLY]** | **(a)(b)** | 构造 Chen 素数的**非负模型**；用**幂次省 BV 变体**；素数可被"筛参数为幂大小"的粗糙数模型逼近 |
| 5b | 同上（**圆法 + 筛权重**）★★ | Grimmelt–Teräväinen, *The Exceptional Set in Goldbach's Problem with Almost Twin Primes* (2022) | `2207.08805` | ✅ | **[DEFERS ONLY]** | **(a)(b)** | 三主料：① transference principle ② BFI+Maynard 分布水平 + Drappeau 幂次省 ③ **"把 Montgomery–Vaughan 圆法推广为带筛权重的形式"** ← 与本项目 mode 8/10/11 **同构** |
| 6 | **Lichtman：突破平方根障碍** | Lichtman, *Primes in AP to large moduli, and Goldbach beyond the square-root barrier* (2023) | `2309.08522` | ✅ | **[DEFERS ONLY]** | (b) | 三重 well-factorable 权重 → 分布水平 **$66/107\approx0.617$**；**首次在 Goldbach 中使用超出平方根屏障的分布水平** |
| 6b | 同上（筛权重改造） | Lichtman, *A modification of the linear sieve, and the count of twin primes* (2021) | `2109.02851` | ✅ | **[DEFERS ONLY]** | (b) | 权重具强分解性质 → 素数在模 $q\le x^{10/17}$ 上等分布（超 BFI $x^{4/7}$、Maynard $x^{7/12}$） |
| 7 | **Akeno：Goldbach 素数的分布水平** | Akeno, *On the level of distribution of Goldbach primes and its applications* (2026) | `2606.29559` | ✅ | **[DEFERS ONLY]** | (b)(a) | $\mathbb{P}\cap(N-\mathbb{P})$ 分布水平 **$1/6$**；用**切换原理**得 $p_1-p_2+1$ 至多 4 素因子 |
| 7b | 同上（负结果） | Akeno, *Small gaps between Goldbach primes* (2025) | `2508.02769` | ✅ | **[DEFERS ONLY]** | (b) | BD 方法得 $0.765\ldots\times$ 平均间隙；**"直接套用 Maynard–Tao 方法不足以改进此界"** |
| 8 | **Pintz–Althöfer：例外集 7/12** | Pintz & Althöfer, *The Goldbach exceptional set: an exponent 7/12 and conditional refinement* (2026) | `2610.15559` | ✅ | **[DEFERS ONLY]** | (a) | 条件于公共零-free 半平面 $\Re s>\theta_0<1$ 得 $E(X)\ll_\varepsilon X^{7/12+\varepsilon}$；更强假设下 $g(\theta)=\theta(5-4\theta)/(2(2-\theta))$。**例外集陈述，非逐点界** |
| 8b | 同上（综述 + 显式主弧） | Bhowmik & Grimmelt, *The exceptional set of the Goldbach problem* (2026) | `2607.27282`；DOI `10.1007/s10476-026-00191-z` | ✅ 双重 | **[DEFERS ONLY]** | (a) | 综述 + **主弧的完全显式公式** |
| 9 | **Helfgott：奇偶分布定理** ★ | Helfgott, *The parity problem for irreducible cubic forms* (2005) | `math/0501177` | ✅ | **[ESCAPES]**（分布）<br>**[NEVER HAD IT]**（判别） | **(c)** | 对不可约三次型证明 $f(x,y)$ 具偶/奇个素因子的次数**各半** —— 任意深度下的**精确奇偶分布** |
| 9b | 同上（可约） | Helfgott, *The parity problem for reducible cubic forms* (2004) | `math/0408142` | ✅ | 同上 | (c) | 可约三次型同样各半 |
| 9c | 同上（椭圆曲线） | Helfgott, *Root numbers and the parity problem* (2003) | `math/0305435` | ✅ | 同上 | (c) | 一族椭圆曲线平均根号为零（除非退化） |
| 10 | **筛深度的 D 值 / 维数** | Polymath, *Variants of the Selberg sieve, and bounded intervals containing many primes* (2014) | `1407.4897`（JREF: Res. Math. Sci. 1:12 (2014)） | ✅ | **[NEVER HAD IT]** | (b) | 推广 Selberg 筛得 $H_1\le246$（无条件）/$H_1\le6$（GEH）；但 $f(s)=0$ for $s\le2$ 是**所有** Selberg 型筛的共同性质，改进 $f$ 不改变奇偶 |
| 11 | Tao 博文（权威科普） | Tao, *Open question: The parity problem in sieve theory* (2007) | — | ✅ **HTTP 200** | 框架 | (b) | 明确："即使假设 EH，筛法**基本上**仍无法区分 $\Omega$ 奇偶" |
| 11b | 同上 | Tao, *The parity problem obstruction for the binary Goldbach problem with bounded error* (2014) | — | ✅ **HTTP 200** | 框架 | (a) | 直接以二元哥德巴赫为对象的奇偶障碍讨论 |
| 11c | 同上 | Tao, *Erdős problem #385, the parity problem, and Siegel zeroes* (2024) | — | ✅ **HTTP 200** | 框架 | (c) | 奇偶障碍与 Siegel 零点的关系 |

---

## 🔑 深度换算（本综述最有操作价值的一行）

$$\text{分布水平}\ \theta \ \Longrightarrow\ \text{可用筛深度}\ z\le x^{\theta/2}$$

| 成果 | 分布水平 $\theta$ | 对应筛深度 $z$ | 是否达到 $x^{1/2}$？ |
|---|---|---|---|
| Bombieri–Friedlander–Iwaniec (1986) | $1/2$ | $x^{1/4}$ | ❌ |
| Bombieri–Friedlander–Iwaniec (1995, 大筛改进) | $1/2+\varepsilon$ | $\approx x^{1/4}$ | ❌ |
| Maynard | $3/5=0.60$ | $x^{0.30}$ | ❌ |
| Lichtman (2021, 线性筛改造) | $10/17\approx0.588$ | $x^{0.294}$ | ❌ |
| **Lichtman (2023)** | **$66/107\approx0.617$** | **$x^{0.3085}$** | **❌ 仍远浅于 $x^{1/2}$** |
| （假设）Selberg 特征值猜想 | $5/8=0.625$ | $x^{0.3125}$ | ❌ |
| 本项目需要的深度 | — | $x^{1/2}$ | **目标** |

> **结论**：**截至 2026-12 的全部已知进展，没有任何一条到达 $z=x^{1/2}$。**
> 本项目 §2.6 的"深度不相容"诊断**在文献中无对应物**。

---

## 🔴 最重要的修正：奇偶障碍**是可以**被打破的（Friedlander–Iwaniec 1998）

`math/9811186` 的 arXiv 摘要**原文**：

> "This article develops a new sieve method which by adding an **additional axiom** to the classical formulation **breaks the well-known parity problem** and allows one to detect primes in thin, interesting integer sequences."

**这与"Tao: 即使假设 EH，纯筛法仍基本上无法区分 $\Omega$ 奇偶"并不矛盾，但两者被广泛混用。** 准确的层次：

| 层次 | 状态 | 出处 |
|---|---|---|
| 经典筛的公理框架**内** | 奇偶障碍**成立** | Tao 2007 / 2014 / 2024 博文（均 HTTP 200 核实） |
| **加一条额外公理**后 | 奇偶障碍**可被打破** | **FI 1998**（`math/9811186`） |
| 该额外公理对**素数序列本身**成立 | **未知** | —— |

**对本项目的意义**：这**不是**"奇偶障碍不可绕过"的反例，而是**框定了障碍的准确位置**：

> 障碍不在"信息"或"深度"本身，而在 **"经典筛公理 + 素数序列"这个特定组合**。
> 若能给素数序列找到一个类似 FI 额外公理那样**可验证**的输入，奇偶障碍就不成立。

⇒ 这直接给本项目 §2.6 的诊断补上了一个**可执行的入口**：把"深度"换成"**额外公理的等价物**"作为要测的参数。

---

## Top-5 候选架构（按对本项目的可操作性排序）

| 排序 | 架构 | 文献依据 | 深度判定 | 对接 | **下一步要建/测什么** |
|---|---|---|---|---|---|
| **1** | **带筛权重的圆法界** | Grimmelt–Teräväinen `2207.08805` 的主料③ | [DEFERS ONLY — 门槛已实测] | (a)(b) | 🔴 **mode 18 已给出实测门槛**：$z$ 支撑的权重最多能削掉平凡界的 **42.3% / 26.4% / 11.6% / 5.2%**（$N=10^5\to8\times10^5$，$z\le N/2$），而需要 **69.9%**（3.32 倍）。**移植必须让权重够到主导项，即 $z\sim N$。** 剩余可做：把该门槛写进任何“移植 GM-T”的计划书 |
| **2** | **Pierce 展开 + 扭结 Fourier 系数** | Mangerel `2412.17199` | [ESCAPES]（换目标） | **(c)** | 编码 Pierce 展开；测 $\widehat{1_{\text{rough}\cap\lambda=-1}}(\alpha)$ 随 $z:x^{1/3}\to x^{1/2}$ 的**衰减曲线**。文献需 GRH，**本项目可给无条件数** |
| **3** | **切换原理的逆向工程** | Chen / Wu `0705.1652` / Li `2405.05727` | [DEFERS ONLY] | (b) | 实现一次**真实切换**，测残余 $P_2$ 比例随深度的变化；找**失效点** = 深度不相容的筛法版本 |
| **4** | **分布水平接进筛权重** | Lichtman `2109.02851` / Polymath `1407.4897` | [DEFERS ONLY] | (b) | 用强分解权重测主弧余量条件如何随 $\theta$ 改善；**给出"要把 $z$ 推到 $x^{1/2}$ 需 $\theta$ 到多少"的定量答案**（$\theta=1$） |
| **5** | **Helfgott 式奇偶分布移植** | Helfgott `math/0408142`/`math/0501177` | [ESCAPES]（分布） | (c) | 测 $\lambda(n)\lambda(n')$ 的联合符号分布随 $z$ 的变化，看是否有"各半"迹象 |

---

## 未能核实清单

| 条目 | 状态 | 说明 |
|---|---|---|
| Halberstam–Richert, *Sieve Methods*, Academic Press 1974 | ❌ UNVERIFIED（出版信息） | Crossref 只返回其**章节** DOI，未返回该书 DOI |
| Halberstam, *On the distribution of primes in short intervals*, JLMS (1946) | ❌ UNVERIFIED | 本轮 Crossref 检索未返回可靠记录；**不引用其结论** |
| Stewart & Yu, *On the abc conjecture II* | ❌ UNVERIFIED | arXiv 检索未命中；**不引用** |
| Bombieri–Friedlander–Iwaniec, *"On the parity problem in Goldbach"* (2019) | ❌ **未找到此文献** | arXiv 检索 `au:"Bombieri" AND au:"Friedlander" AND au:"Iwaniec"` 只返回 `1903.01371`（*Some corrections to an old paper*）。**任务简报此处可能有误。本综述不引用。** |
| Mangerel `2412.17199` 的期刊出版信息 | ❌ UNVERIFIED | arXiv 元数据**无** journal_ref / DOI 字段；arXiv ID 本身 ✅ |

## 明确不予采信（存在但不引用其结论）

| arXiv | 标题 | 不采信理由 |
|---|---|---|
| `2611.09007` | *An Elementary Proof of the Binary Goldbach Conjecture* | 摘要无可核查的定理陈述；与已知开放状态直接冲突；未经同行评议 |
| `2606.05224` | *Theorem $(1+1.9)$ on the Goldbach Conjecture* | $(1+1.9)$（弱 Goldbach）2013 年已证；预印本缺实质内容 |
| `2611.14579` | *Random Chowla and Goldbach Conjectures* | **随机**模型版本，非原问题 |
| `2611.10499` | *A Goldbach-Type Problem for the Unitary Möbius Function* | 类比问题，非原问题 |

> `2612.04463`、`2612.04863` 为**有限范围常数改进**，与深度问题无关，未列入正文。

---

## 任务简报的纠正

| 简报说法 | 核查结果 |
|---|---|
| "Li (2024–2025) 关于奇偶问题的预印本" | **指错了人**。Li 的 `2405.05727` 等是**分布水平改进**；真正的 Liouville-奇偶论文是 **Mangerel** 的 `2404.12117` / `2412.17199` |
| "BFI 'On the parity problem in Goldbach' (2019)" | **未能核实** —— 未找到该文献 |

## 🔴 本综述自身在核验中被抓到的错误（第八次自我勘误）

| 错误 | 抓出方式 | 已修正为 |
|---|---|---|
| 把 FI (1998) 归类为"双筛/平均，收益来自多一个变量" | 拉取 `math/9811186` 摘要原文 | **FI 摘要明确宣称"breaks the well-known parity problem"** —— 障碍可在加公理后打破 |
| Acta Math. 写 **146** (1986) 1–94 | Crossref `10.1007/bf02399204` | **156** (1986) 203–251 |
| Math. Ann. 写 **290** (1987) 57–70 | Crossref `10.1007/bf01458321` | **277** (1987) 361–393 |
| Ann. of Math. 写 148 (1998) **1–127** | Crossref `10.2307/121035` | 148 (1998) **1041–1065** |
| 把 `math/9811186` 当成"FI 多项式筛 a²+b⁴" | 标题与摘要不符 | 多项式筛是 **`math/9811185`**（945–1040）；`math/9811186` 是渐近筛（1041–1065） |
| 把 "Friedlander–Iwaniec 1998" 的 arXiv 摘要引成"双筛" | 同上 | 已按摘要原文重写 |
| 把 `math/9811186` 摘要里的引用 "math.NT/9811184" 当成 FI 配套论文 | 拉取 `math/9811184` | **那是一篇流体力学论文**（Cordoba, 准地转方程）—— **arXiv 编号碰撞**，不代表任何数学文献 |
| 陈景润论文未标注"英译本" | Crossref `10.1090/trans2/119/02` 作者为 **Hsieh (1983)**，AMS Translations | 已标注为英译本（Sci. Sinica 原文 1973, 16: 157–176） |

**元教训**：这七条错误**全部**是"凭记忆写引用"的产物，而**没有一条**被数值自检抓到 —— 因为它们是**文献陈述**，不是计算。唯一抓出它们的是**把断言变成机器可核对的字符串**（`tools/check_survey_claims.py`，57 条断言 0 失败）。
本项目已有的 `tools/check_constant.py` / `check_truncation.py` / `check_norm.py` 是同类思路，但**只覆盖数值**，不覆盖文献。**这是本项目工具链的一个新缺口，本轮已补上。**
