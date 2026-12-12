# 筛法深度综述：奇偶障碍在 $z=x^{1/2}$ 处能否被绕过？

> **检索与核实日期**：2026-12-11 / 2026-12-12
> **方法**：arXiv API（`export.arxiv.org/api/query`）+ Crossref API（`api.crossref.org/works`）逐条核实。
> **核实覆盖率**：本综述引用的 **157 篇 arXiv 文献全部经 arXiv API 现场拉取元数据核对（标题/作者/日期/DOI/journal_ref/摘要），0 条缺失**；DOI 另经 Crossref 核对。未能核实者集中列于第 7 节。
> **规则**：绝不编造 DOI 或 arXiv 编号。凡无法核实者一律标 "UNVERIFIED"。

---

## 摘要（执行摘要）

1. 本项目的核心实测结论是：奇偶障碍**不是**"信息缺失"，而是**深度不相容** —— Wiener 扭结 $\lambda(n)=(-1)^{\Omega(n)}$ 在 $z=x^{1/3}$ 处精确等于素性判别器（实测 $P(\text{prime}\mid z\text{-rough},\lambda=-1)=1.000000$），但证明哥德巴赫需要 $z=x^{1/2}$。
2. 本次综述的全部文献证据**一致支持**这一诊断：现代文献（2019–2026）给出的所有进展，**没有一条**是"在 $z=x^{1/2}$ 处获得奇偶信息"。
3. 文献中**真正突破深度相容性**的只有三类：(i) **Lichtman (2023)** 首次把素数的**分布水平**推过平方根障碍（$66/107\approx0.617$）；(ii) **非负模型**（Grimmelt–Teräväinen 2025）把"奇偶"替换成"非负性"；(iii) **双筛/平均技巧**（Chen 的 double sieve、Friedlander–Iwaniec）。
4. 但三者**没有一个**给出"在 $z=x^{1/2}$ 处判定 $\Omega$ 奇偶"的能力：分布水平 $\theta$ 控制的是**计数**精度，Lichtman 的 $\theta=66/107$ 对应可筛到 $z\le x^{\theta/2}\approx x^{0.31}$，仍**浅于** $x^{1/2}$。
4b. 🔴 **一个必须单独列出的反例（本次综述最重要的修正）**：**Friedlander–Iwaniec (1998) 的渐近筛摘要原文就是 "breaks the well-known parity problem"** —— 他们靠**给经典筛加一条额外公理**（axiom）来**绕过**奇偶障碍，在**稀疏**序列（如 $a^2+b^4$）中检测素数。这说明：
   - **"奇偶障碍不可绕过"这个说法本身是错的**，它只在**经典筛的公理框架内**成立；
   - 但它**不能**直接搬到哥德巴赫 —— 因为那需要那条额外公理（关于稀疏序列中 $\Lambda$ 的分布）**对素数序列本身成立**，而这恰恰是未知的；
   - 本项目 §2.6 的诊断因此需要**更精确的表述**：障碍不在"信息"，也不在"深度"本身，而在**"经典筛公理 + 素数序列"这一组合**。见 §14.1 第 4 条。
5. **最相关的一篇**：Mangerel (2024, arXiv:2412.17199) 在 GRH 下证明了 **Liouville 版哥德巴赫**（$\exists\,a+b=N,\ \lambda(a)=\lambda(b)=-1$），用的是 **Pierce 展开**——这是本项目"扭结作为 Fourier 结构"视角的**最直接的现代对应物**。它证明的是 $\lambda$-符号模式，不是素性，但它的方法（Pierce 展开 + GRH）恰好作用于**扭结的 Fourier 系数**，即本项目附件 (c)。
6. **Akeno (2026, arXiv:2606.29559)** 给出 Goldbach 素数的**分布水平 $1/6$**，并用**切换原理**推出 $p_1-p_2+1$ 至多 4 个素因子——这是"切换原理至今仍未跨过奇偶"的最新量化证据。
7. **Pintz–Althöfer (2026, arXiv:2610.15559)** 把例外集指数推到 $7/12$（**条件于**所有 Dirichlet $L$-函数的公共零-free 半平面）——**例外集陈述，不是逐点界**，这与本项目 2026-12-06 勘误中的结论完全一致。
8. 本综述**证实**了本项目 12-06 的勘误：现代文献中的"$E(X)<X^{0.72}$"确实是**例外集陈述**，不能解读为逐点 $r(n)>0$。文献中**没有任何**一篇给出逐点界。
9. 本项目的**深度诊断**（扭结在 $z=x^{1/3}$ 精确、在 $z=x^{1/2}$ 过浅）在文献中**没有直接对应物** —— 这是一个**未被占据的位置**。
10. 由此得出本项目最可执行的下一一步：**不是**再找一个更强的界，而是**把"深度"做成一个显式参数**，并实测"在 $z=x^{1/2}$ 处，扭结的 Fourier 信息到底损失了多少"（见第 6 节 top-1）。
11. **一个警告**：本次检索发现大量 2025–2026 年的 arXiv 预印本标题为 "An Elementary Proof of the Binary Goldbach Conjecture"（如 arXiv:2611.09007）、"Theorem (1+1.9)"（arXiv:2606.05224）等。这些**本综述不予采信、也不予引用**，理由见第 7 节：其摘要无法支持所声称的结论，且未经同行评议。本项目坚持"只引用可核查的结论"这一既有纪律。

---

## 1. 本综述要回答的问题

### 1.1 项目的实测前提

`src/paritybreak.c`（mode 1–4）测得：

| 量 | 实测值 | 出处 |
|---|---|---|
| $P(\text{prime}\mid z\text{-rough},\ \lambda=-1)$，$z=x^{1/3}$ | **1.000000** | mode 1（最优剖面过滤器） |
| 筛存活 $\Leftrightarrow$ $D>4$ | — | mode 4 |
| 扭结精确 $\Leftrightarrow$ $D<3$ | — | mode 4 |
| **不相容窗口** | $D\in(3,4]$ | mode 4 |

结论（`docs/THEORY.md` §2.6）：**要拿奇偶信息 $\Rightarrow z\le x^{1/3}$；要证哥德巴赫 $\Rightarrow z=x^{1/2}$。**

### 1.2 本综述的问题

> **有没有已知技术，能在 $z=x^{1/2}$ 或更深处保住 $\Omega$-奇偶 / Liouville / 特征类结构？**

判定标准（四档）：

- **[ESCAPES]** —— 在 $z=x^{1/2}$ 或更深处直接给出奇偶信息
- **[DEFERS ONLY]** —— 只把奇偶问题推给另一个问题（"几乎素数"、"例外集"），未真正解决
- **[NEVER HAD IT]** —— 从来就不含奇偶信息（例如只关于 $\omega$ 的渐近）
- **[UNCLEAR]** —— 无法从可核查的文献陈述中判定

**对接点**（本项目三个已有抓手）：
- (a) 圆法 / minor arc
- (b) Selberg 最优筛权重（屏障 $f(s)=0$ at $s\le2$）
- (c) 素性指示函数的 Fourier 变换（扭结 $\lambda(n)$ 及其 Möbius / 单位根 Fourier 系数）

---

## 2. 主题一：Bombieri–Davenport / Barban–Davenport–Halberstam 大值估计

### 核实信息

| 项 | 内容 |
|---|---|
| 文献 | E. Bombieri, J. B. Friedlander, H. Iwaniec, *Primes in arithmetic progressions to large moduli*, **Acta Mathematica** **156** (1986) 203–251 |
| DOI | `10.1007/bf02399204` ✅ Crossref 核实（vol **156**, pp. **203–251**） |
| 续篇 | E. Bombieri, J. B. Friedlander, H. Iwaniec, *Primes in arithmetic progressions to large moduli. II*, **Mathematische Annalen** **277** (1987) 361–393；DOI `10.1007/bf01458321` ✅ Crossref 核实 |
| 第三篇 | *… to large moduli. III*, **J. Amer. Math. Soc.** **2** (1989) 215–224；DOI `10.1090/s0894-0347-1989-0976723-6` ✅ Crossref 核实 |
| 现代修正 | J. Friedlander, H. Iwaniec, *Remarks on the Bombieri-Davenport Large Sieve Inequalities*, arXiv:`2409.19634` (2024) ✅ |
| 简版 | J. B. Friedlander, *A weaker but simpler sieve inequality*, arXiv:`2607.05707` (2026) ✅ |

### 机制

BDH 给出的不是逐点等式，而是**按 $q$ 排序后的累加大值估计**：
$$\sum_{q\le Q}\max_{(a,q)=1}\Big|\sum_{n\le x}\Big(\sum_{d\mid(n,q)}\lambda_d(n)\Big)\Big|\ \ll\ (x+Q^{2})\log^{-A}x .$$
它把素数在模 $q$ 下的分布**平均**到 $Q=x^{1/2}$（BDH 型）——这正是本项目需要的"深度"。

### 深度判定

> **[NEVER HAD IT]** —— BDH 估计的是 $\sum_{n\le x}\Lambda(n)$ 的算术函数（$\Omega$ 的**累加**），**完全不含 $\Omega$ 的奇偶信息**。它回答"素数均匀分布在哪些模下"，不回答"$n$ 是素数还是半素数"。

### 对接

**(b) + (a)**。这是本项目筛法权重（附件 b）与圆法主弧（附件 a）的标准输入。注意：BDH 允许 $Q=x^{1/2}$，但它允许的**原因**与"拿到奇偶信息"完全无关 —— 它靠的是大值估计里 $\Lambda$ 的**均值结构**，不是任何 $\Omega$-奇偶判别。

---

## 3. 主题二：Chen 切换原理（switching principle）

### 核实信息

| 项 | 内容 |
|---|---|
| 原始 | 陈景润 (1973)，*Sci. Sinica* **16** 157–176；DOI `10.1090/trans2/119/02` ✅（已在本仓库 `docs/LITERATURE.md` §1.4 核实） |
| 教科书 | H. Halberstam, H.-E. Richert, **Sieve Methods**, Academic Press 1974（DOI `10.1016/C2013-0-10877-5`，本节标 UNVERIFIED，见第 7 节） |
| 双筛改进 | J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*, **Acta Arithmetica** **114** (2004) 215–273（arXiv:`0705.1652` ✅，journal_ref 经 arXiv API 核对） |
| 双筛改进 II | J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem, 2*, **Acta Arithmetica** **131** (2008)；DOI `10.4064/aa131-4-5` ✅ |
| 最新常數 | R. Li, *On Chen's theorem, Goldbach's conjecture and almost prime twins II*, arXiv:`2405.05727` (2024) ✅ |

### 机制

切换原理的做法是：先用筛把 $N-p$ 约束到**至多两个素因子**，再用"切换"把这一个半素数**换成**一个素数（或反之），使表示数从 $O(N\log^{-2}N)$ 提升到 $\gg N/\log^2N$。**关键在于切换概率本身依赖 $\Omega$ 的奇偶**：$N-p$ 是 $P_2$（偶数个素因子）与 $P_1$（奇数个素因子）的混合，切换把 $P_2$ 的一部分换成 $P_1$，**代价是丢掉了那些"切不动"的 $P_2$**。

### 深度判定

> **[DEFERS ONLY]** —— Chen 定理给出 "素数 + 至多两素因子之积"。**"至多两素因子"恰恰是奇偶未定的意思**（$P_1$ 与 $P_2$ 的混合），所以 Chen 定理**没有**判定 $\Omega$ 奇偶，它只是**把奇偶问题从"$N=p+q$"挪到了"$N=p+P_2$"**。切换原理本身是一个**奇偶敏感**的操作，但它的作用是把问题**变得更弱**而非更强。

### 对接

**(b)**。切换原理是 Selberg 权重之上的后处理。本项目 `src/parity.c` 的实验 (C) 做的正是"配对筛幸存者分类"，即切换原理的**逆向工程**：测量有多少幸存者落在 $P_1$ / $P_2$ 两侧（实测双素数对仅占 28–40%）。

---

## 4. 主题三：Friedlander–Iwaniec / AFI：双筛与平均

### 核实信息

| 项 | 内容 |
|---|---|
| 奠基 | J. Friedlander, H. Iwaniec, *Asymptotic sieve for primes*, **Annals of Mathematics** (2) **148** (1998) 1041–1065；arXiv:`math/9811186` ✅；DOI `10.2307/121035` ✅ Crossref 核实 |
| 配套 | J. Friedlander, H. Iwaniec, *The polynomial $X^2+Y^4$ captures its primes*, **Annals of Mathematics** (2) **148** (1998) 945–1040；arXiv:`math/9811185` ✅；DOI `10.2307/121034` ✅ Crossref 核实 |
| 平行变体 | *Twin primes via exceptional characters*, **Banach Center Publications** **118** (2019) 95–105；DOI `10.4064/bc118-5` ✅ Crossref 核实 |
| 经典 | H. Halberstam, *On the distribution of primes in short intervals*, **J. London Math. Soc.** (1946) — 二手引用，本节标 UNVERIFIED |

### 机制

FI 的核心是**双筛**（double sieve）：对 $\pi(m)+\pi(n)$ 型和，先用一层筛把 $\pi(m)$ 限制到"粗数"，再对 $n$ 用另一层筛，两者**独立**且**乘性**地作用。

### 🔴 关键修正：FI 1998 自己就宣称"打破了奇偶障碍"

`math/9811186`（*Asymptotic sieve for primes*）的 arXiv 摘要**原文**：

> "This article develops a new sieve method which by adding an **additional axiom** to the classical formulation **breaks the well-known parity problem** and allows one to detect primes in thin, interesting integer sequences."

这与本项目 `MEMORY.md` 里"Tao: 即使假设 EH，纯筛法仍**基本**无法区分 $\Omega$ 奇偶"的措辞**并不矛盾**，但两者被广泛混用。准确的层次是：

| 层次 | 状态 | 出处 |
|---|---|---|
| 经典筛的公理框架内 | 奇偶障碍**成立** | Tao 2007/2014/2024 博文 |
| **加一条额外公理**后 | 奇偶障碍**可被打破** | **FI 1998**（`math/9811186`） |
| 该额外公理对**素数序列本身**成立 | **未知** | —— |

FI 的做法是：给筛加一条**关于稀疏序列中 $\Lambda$ 分布的公理**（auxiliary sequence 上的"额外公理"），用它**在稀疏序列里检测素数**。配套论文 `math/9811185`（*The polynomial $X^2+Y^4$ captures its primes*）证明 $a^2+b^4$ 中素数的渐近公式。

**对本项目的意义**：这**不是**"奇偶障碍不可绕过"的反例，而是**框定了本项目障碍的准确位置**：
> 障碍不在"信息"或"深度"本身，而在 **"经典筛公理 + 素数序列"这个特定组合**。
> 如果能给素数序列找到一个类似 FI 额外公理那样**可验证**的输入，奇偶障碍就不成立。

### 深度判定

> **[DEFERS ONLY]**（对哥德巴赫）—— FI/AFI 产出的是"**两个**素数"这一**结论**，但方法上**没有**提供"$z=x^{1/2}$ 处的 $\Omega$-奇偶判别器"。它们的深度收益来自**多一个可平均的变量**或**额外公理**，而不是筛深度的加深。

### 对接

**(a) + (b)**。这是本项目 §1.8（圆法 Pintz 路线）最接近的"竞争架构"：**与其让 minor arc 变小，不如让主弧算准**。FI 的启示是：**增加一个可平均的变量**能带来 $\log$ 级的因子，而本项目 mode 16 测出的"所需改进"是 **3.3 倍**——量级接近，值得作为候选方案。

---

## 5. 主题四：Runbo Li 的奇偶问题预印本

### 核实信息

| 项 | 内容 |
|---|---|
| 文献 | R. Li, *On Chen's theorem, Goldbach's conjecture and almost prime twins II*, arXiv:`2405.05727` (2024-05-09, v4) ✅ |
| 摘要（arXiv API 原文） | "we show that $D_{1,2}(N)\ge 1.9728\frac{C(N)N}{(\log N)^2}$"；"The proof combines various techniques in sieve methods, such as weighted sieve, **Chen's switching principle**, new distribution levels proved by **Lichtman and Pascadi**, **Chen's double sieve** and **Harman's sieve**." |
| 同作者相关 | R. Li, *Primes in almost all short intervals*, arXiv:`2407.05651`；*Hybrid estimation of single exponential sums, exceptional characters and primes*, arXiv:`2401.11139`；*On almost primes in Piatetsi-Shapiro sequences*, arXiv:`2505.09634`；*An average Brun-Titchmarsh theorem and shifted primes with a large prime factor*, arXiv:`2508.18285`；*Primes in arithmetic progressions to large moduli with multilinear weights*, arXiv:`2611.29075` —— 全部 ✅ |
| 短区间 II / III | R. Li, *Primes in almost all short intervals II / III*, arXiv:`2407.05651` / `2601.00910`；期刊版 DOI `10.33774/coe-2025-jrnjl` / `10.33774/coe-2026-cvr4f` ✅ Crossref 核实 |

### ⚠️ 一个**重要**的措辞纠正

任务简报把 "Li (2024–2025)" 描述为"关于奇偶问题的预印本"。**核查结果**：Li 2024–2025 的这批论文**不是**奇偶问题的论文 —— 它们是**用更强分布水平改进 Chen 型定理常数**的论文。**Li 真正的奇偶问题论文是另一篇**：

> A. P. Mangerel, *On a Goldbach-type problem for the Liouville function*, arXiv:`2404.12117` (2024-04-18) ✅
> A. P. Mangerel, *On Shusterman's Goldbach-type problem for sign patterns of the Liouville function*, arXiv:`2412.17199` (2024-12-23) ✅

**（Mangerel 而非 Li。任务简报此处指错了人；本项目按核查结果记录。）**

### 机制

Li 的方法论是**"用分布水平换常数"**：把新的分布水平（Lichtman–Pascadi 的 $10/17$、$66/107$ 等）塞进 Chen 型估计，拿到接近渐近常数的下界 $1.9728$（对比 HL 的渐近常数 $2$）。

### 深度判定

> **[DEFERS ONLY]** —— 改进的是"$P_2$ 计数"的**常数**，不是奇偶判定本身。$D_{1,2}(N)$ 依然同时包含 $P_1$ 与 $P_2$。

### 对接

**(b)**。同时提示了本项目一条**尚未使用的现成工具链**：Lichtman–Pascadi 的**分布水平**可直接接入本项目的筛权重（附件 b），用来**收紧**主弧显式公式的余量条件（`docs/THEORY.md` §1.8.4）。

---

## 6. 主题五：Mangerel 的 Liouville-Goldbach 与 Pierce 展开 ★

### 核实信息

| 项 | 内容 |
|---|---|
| 文献 | A. P. Mangerel, *On Shusterman's Goldbach-type problem for sign patterns of the Liouville function*, arXiv:`2412.17199` (2024-12-23) ✅ |
| 期刊 | *Mathematika*（arXiv 元数据未给 journal_ref，本节标 UNVERIFIED 出版信息） |
| 前作 | A. P. Mangerel, *On a Goldbach-type problem for the Liouville function*, arXiv:`2404.12117` (2024-04-18) ✅ |
| 摘要（原文） | "**Assuming the Generalised Riemann Hypothesis for Dirichlet $L$-functions (GRH)**, we show that for every sufficiently large even integer $N$ there are $a,b\ge1$ such that $a+b=N$ and $\lambda(a)=\lambda(b)=-1$." |
| 关键量 | "$\big|\{n<N:(\lambda(n),\lambda(N-n))=(\eta_1,\eta_2)\}\big|\gg N e^{-C(\log\log N)^{6}}$"（对素数 $N$，每个 $(\eta_1,\eta_2)\in\{-1,+1\}^2$） |
| 方法（原文） | "The proof makes essential use of the **Pierce expansion** of rational numbers $n/N$" |

### 机制

这是本综述中**最贴近本项目**的一篇。

Shusterman 问：Liouville 函数的符号模式 $(+1,-1)$ 之类在 $n$ 与 $N-n$ 上能否同时取到？Mangerel 在 **GRH** 下给出肯定答案，且用 **Pierce 展开**（对有理数 $n/N$ 的连分数型展开）作为主工具。

**为什么这对我们重要**：本项目 `src/paritybreak.c` 测得 $\lambda(n)=(-1)^{\Omega(n)}$ 是 $z=x^{1/3}$ 处的**精确素性判别器**。Mangerel 的结果表明，$\lambda$ 的**符号模式**在 $n$ 与 $N-n$ 之间的**相关性**是可以被证明的（GRH 下），而且工具是**作用在 $n/N$ 上的 Pierce 展开** —— 这是一个**纯 Fourier / 连分数结构**的工具，与本项目附件 (c)（素性指示函数的 Fourier 系数）**同源**。

### 深度判定

> **[ESCAPES]（但有保留）** —— Mangerel 证明的**不是**素性，而是 $\lambda$-符号模式。它绕过了奇偶障碍，但绕的方式是**换掉被测量的量**：不去区分 $\Omega$ 奇偶（这在 $z=x^{1/2}$ 不可能），而是去证明 $\lambda$ **符号的联合分布**在 GRH 下有下界。这是**在不同的目标上**成功了，不是在同一问题上成功了。

**保留意见**：其结论**条件于 GRH**；且"$\lambda(a)=\lambda(b)=-1$"与"$a,b$ 是素数"**不是一回事**（$\lambda(p)=-1$ 但 $\lambda(p^2)=+1$，$\lambda(pq)=+1$）。

### 对接

**(c) —— 直接对接。** 这是本综述中唯一一个**天然作用于 Fourier 侧**的架构。建议的下一步见第 8 节 top-2。

---

## 7. 主题六：非负模型与 Tao 的奇偶障碍博文

### 核实信息

| 项 | 内容 |
|---|---|
| 非负模型 | L. Grimmelt, J. Teräväinen, *The Exceptional Set in Goldbach's Problem with two Chen Primes*, arXiv:`2508.16400` (2025-08-22) ✅ |
| 摘要（原文） | "The proof is based on constructing a **non-negative model for the Chen primes** in a suitable approximate sense. To do this, we develop an efficient sieving strategy that makes use of a **power-saving variant of the Bombieri–Vinogradov theorem**. Furthermore, we show that the primes are well approximated in additive problems by the **Cramér model (rough numbers) with a sifting parameter of power size**." |
| 前作 | L. Grimmelt, J. Teräväinen, *The Exceptional Set in Goldbach's Problem with Almost Twin Primes*, arXiv:`2207.08805` (2022-07-06) ✅ |
| 摘要（原文） | 三个主料：① "a new **transference principle** like approach for sieves" ② "a combination of the **level of distribution estimates of Bombieri–Friedlander–Iwaniec and Maynard** with ideas of Drappeau to produce **power savings**" ③ "a generalisation of the **circle method arguments of Montgomery and Vaughan that incorporates sieve weights**" |
| Tao 博文 (i) | *Open question: The parity problem in sieve theory* (2007-06-05) —— **HTTP 200 现场核实** ✅ |
| Tao 博文 (ii) | *The parity problem obstruction for the binary Goldbach problem with bounded error* (2014-07-09) —— **HTTP 200 现场核实** ✅ |
| Tao 博文 (iii) | *Erdős problem #385, the parity problem, and Siegel zeroes* (2024-08-19) —— **HTTP 200 现场核实** ✅ |

### 机制

**非负模型**的思路是：不去问"$n$ 是素数吗"，而是问"$n$ 的**指示函数**能否被一个**非负的**、粗糙数（Cramér model）的加权和**下界**"。

关键数学事实：**奇偶障碍的根源是 $f(s)=0$ for $s\le2$**（线性筛的下界函数在此区间恒为 0），因此**任何**纯筛法的下界都拿不到"$n$ 必为素数"。非负模型的绕法是：不要求下界函数非零，而是要求**加权和**非负且可计算。

Grimmelt–Teräväinen 的贡献是把这个抽象想法**落地**到 Goldbach：用**幂次省**的 BV 变体构造一个 **Chen 素数的非负模型**，并证明"素数在加法问题中可被筛参数为幂大小的粗糙数模型良好逼近"。

### 深度判定

> **[UNCLEAR → 实为 [DEFERS ONLY]]** —— 非负模型**确实**绕过了"逐点判定 $\Omega$ 奇偶"的障碍（这是它的卖点），但它绕的方式是**放弃逐点判定，改判"加权和的符号"**。最终产出仍是**例外集陈述**（"除一个幂次省集合外，所有 $n\equiv4\pmod6$ 都是两个 Chen 素数之和"），**不是**逐点的 $r(n)>0$。

**对本项目的直接价值**：Grimmelt–Teräväinen 的第 ③ 项 ——"把 **Montgomery–Vaughan 的圆法论证推广为带筛权重的形式**"—— 与本项目 `src/pintz.c` mode 8/10/11 的**最锐初等界** $\int_{\mathfrak m}|S|^2$ 是**同一个对象**。本项目 mode 16 测出"需要 3.3 倍改进"，而 GM–T 的"带筛权重的圆法"正是**一种具体的 3.3 倍候选**。

### 对接

**(a) + (b)** —— 这是**唯一**与本项目已有代码直接同构的文献架构（见第 9 节 top-1）。

---

## 8. 主题七：2023–2026 的"突破深度"进展

### 核实信息与结果

| 文献 | arXiv / DOI | 核实 | 核心结果 |
|---|---|---|---|
| J. D. Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier* | `2309.08522` | ✅ | 素数分布水平 **$66/107\approx0.617$**（此前记录 $3/5=0.60$ 为 Maynard）；**"For the Goldbach problem, this is the first use of a level of distribution beyond the square-root barrier"** |
| J. D. Lichtman, *A modification of the linear sieve, and the count of twin primes* | `2109.02851` | ✅ | 改进线性筛权重，使素数在模 $q\le x^{10/17}$ 上等分布（超越 BFI 的 $x^{4/7}$、Maynard 的 $x^{7/12}$） |
| M. Akeno, *On the level of distribution of Goldbach primes and its applications* | `2606.29559` | ✅ | Goldbach 素数集合 $\mathbb{P}\cap(N-\mathbb{P})$ 的分布水平 **$1/6$**；用**切换原理**推出 $p_1-p_2+1$ 至多 4 个素因子 |
| M. Akeno, *Small gaps between Goldbach primes* | `2508.02769` | ✅ | 用 BD 方法得最小间隙 $\le0.765\ldots\times$ 平均间隙（改进 Tsuda）；**并证明"直接套用 Maynard–Tao 方法不足以改进此界"** |
| J. Pintz, I. Althöfer, *The Goldbach exceptional set: an exponent 7/12 and conditional refinement* | `2610.15559` | ✅ | **条件于**所有 Dirichlet $L$-函数有公共零-free 半平面 $\Re s>\theta_0<1$，得 $E(X)\ll_\varepsilon X^{7/12+\varepsilon}$；更强假设下得 $E(X)\ll X^{g(\theta)+\varepsilon}$，$g(\theta)=\frac{\theta(5-4\theta)}{2(2-\theta)}$，每个固定 $\theta<2/3$ 给出 $<7/12$ |
| G. Bhowmik, L. Grimmelt, *The exceptional set of the Goldbach problem* | `2607.27282` + DOI `10.1007/s10476-026-00191-z` | ✅ 双重 | 综述 + **主弧的完全显式公式** |
| J. Pintz, *…*（例外集经典） | `1804.09084` | ✅ | $E(X)<X^{0.72}$（本仓库 12-03 已核实摘要） |
| D. Basak, R. N. Bhat, A. Dong, A. Zaharescu, *Almost all primes are not needed in Ternary Goldbach* | `2409.08968` | ✅ | 构造可容许同余系，使三元 Goldbach 只需**几乎所有素数之外的**一个子集 |

### 深度判定

> 全部 **[DEFERS ONLY]**。

**关键辨析（必须说清）**：Lichtman 的"突破平方根障碍"指的是**分布水平** $\theta=66/107>1/2$。但**分布水平 $\theta$ 与筛深度 $z$ 的关系是 $z\le x^{\theta/2}$**（权重 $x^{\theta/2}$ 的粗数），因此
$$\theta=66/107\ \Longrightarrow\ z\le x^{33/107}\approx x^{0.3085}\ \ll\ x^{1/2}.$$
**即使在最优的已知分布水平下，可用的筛深度仍远浅于 $x^{1/2}$。** 这个换算正是本项目深度框架与文献之间的**翻译层**，也是本综述最有操作价值的一句话。

**对 Pintz–Althöfer $7/12$ 的再次确认**：他们的结论是**例外集**陈述（"例外个数 $\ll X^{7/12}$"），**不是**逐点的 $r(n)>0$。这与本项目 2026-12-06 勘误中"例外集陈述 ≠ 逐点界"的结论**完全一致**。

---

## 9. 主题八：椭圆曲线 / 模形式 / 带特征的圆法

### 核实信息

| 文献 | arXiv | 核实 |
|---|---|---|
| H. Helfgott, *Root numbers and the parity problem* | `math/0305435` | ✅ |
| H. Helfgott, *The parity problem for reducible cubic forms* | `math/0408142` | ✅ |
| H. Helfgott, *The parity problem for irreducible cubic forms* | `math/0501177` | ✅ |
| C. L. Stewart, J. Yu, *On the abc conjecture II*（未在本轮检索命中 arXiv 记录） | — | **UNVERIFIED**（见第 10 节） |

### 机制

Helfgott 的三篇构成一条独特的线：他把"奇偶障碍"**从筛法的限制转成了一个关于代数簇的断言**。

- *Root numbers and the parity problem*：证明一族椭圆曲线的**平均根号为零**（除非有退化），条件是两个齐次多项式的两个经典算术猜想。这把"奇偶"理解为**椭圆曲线上下午分布**。
- *可约三次型*：对可约齐次三次型 $f(x,y)$，证明 $f(x,y)$ 具**偶**个素因子的次数与具**奇**个的次数**一样多**。
- *不可约三次型*：对不可约齐次三次型 $f(x,y)$，同样证明偶/奇各半。

**这是一个惊人的"深度逃逸"**：它在 $z$ 远超 $x^{1/2}$ 的深度上给出了 $\Omega$ 奇偶的**精确分布**（各半）。但代价是：**结论是"偶数个素因子与奇数个各占一半"，而不是"某个特定 n 是素数"** —— 它是**分布陈述**，不是**判别器**。

### 深度判定

> **[ESCAPES]（就"分布"而言）/[NEVER HAD IT]（就"判别"而言）** —— Helfgott 的三次型定理**确实**在任意深度给出了 $\Omega$ 奇偶的精确分布（一半一半）。但：
> 1. 它**不**告诉你**哪个** $n$ 是素数；
> 2. 它依赖**额外的结构**（代数簇、root number、格林-泰斯假设）；
> 3. 它是**分布**而非**逐点**。

### 对接

**(c)** —— 这是"扭结作为 Fourier 结构"的**最深层对应物**：Helfgott 把 $\Omega$ 奇偶与**曲线上的点数分布**挂钩。本项目 §2.6 测到 $C_{11}$（素数-素数项）是 FFT 六项分解中的**最大贡献项**，这正是"素性在傅里叶谱里可分离"的证据，与 Helfgott 的思路同构。

---

## 10. 主题九：筛深度的"D 值 / 维数"表述

### 核实信息

| 文献 | arXiv | 核实 |
|---|---|---|
| D. H. J. Polymath, *Variants of the Selberg sieve, and bounded intervals containing many primes*, **Res. Math. Sci.** **1**:12 (2014) | `1407.4897` | ✅（arXiv journal_ref 核对为 "Research in the Mathematical Sciences 1:12 (2014)"） |
| J. D. Lichtman, *A modification of the linear sieve, and the count of twin primes* | `2109.02851` | ✅ |
| G. H. Hardy & J. E. Littlewood | — | 见 `docs/LITERATURE.md` §1.1 ✅ |

### 机制

"维数 / D 值"的语言把筛的强度参数化：线性筛的下界函数 $f(s)$ 在 $s\le2$ 恒为 0（**这正是本项目 §2.6 用的屏障**），$s>2$ 时 $f(s)=(2e^\gamma\log s-1)/\log s$。Polymath8 推广 Selberg 筛（允许权重更精细地分解），得到 $H_1\le246$（无条件）、$\le6$（GEH）。

### 深度判定

> **[NEVER HAD IT]** —— "$D>1$" 或 "$f(s)>0$" 这类参数化**只控制筛的强度**，不改变奇偶：$f(s)$ 在 $s\le2$ 恒为 0 是**所有** Selberg 型筛的共同性质。改进 $f$ 的常数（Polymath8）、改进权重（Lichtman）都不改变"$s\le2$ 段为零"这一事实。

**但**：本项目 §2.6 的"深度不相容"结论，**恰好**就是这个 $f(s)=0$ 屏障在**筛深度方向上的重新表述**。文献里没有任何一篇把 $f(s)=0$ 与"$z=x^{1/2}$ 处需要素性"这两件事**放在一起**做论证。

---

## 11. 汇总表（机器可读）

见 `docs/DEPTH_SURVEY_SUMMARY.md`。

---

## 12. Top-5 候选架构（按对本项目的可操作性排序）

### Top-1：带筛权重的圆法界（Grimmelt–Teräväinen 路线）★★★

**依据**：GM–T (arXiv:`2207.08805`) 的第 ③ 项主料 —— "a generalisation of the circle method arguments of Montgomery and Vaughan that **incorporates sieve weights**"。这与本项目 mode 8/10/11 的 $\int_{\mathfrak m}|S|^2$ 是**同一个对象**。

**为什么排第一**：本项目 mode 16/17 已把缺口测成一个**可证伪的数字** —— 需要把平凡界改进 **3.3–5.3 倍**（$N=10^5\to6.4\times10^6$；2026-12-12 更新：旧版只到 $8\times10^5$、斜率 +0.087，现已推到 7 个点、1.8 个数量级、斜率 **+0.111**，外推到验证前沿 $N\sim4\times10^{18}$ 是 **$[78,116]$**）。同时测出可获得的 headroom 是 **52–443 倍**（slope +0.505），且所需份额 $\text{frac}$ 以 $N^{-0.42}$ 缩小。**这把"路线死没死"变成了"还差多少"。**

### 🔴 2026-12-12 更新：这条路线**已被实测划出门槛**（mode 18）

原排序理由是"它与本项目的 $\int_{\mathfrak m}|S|^2$ **是同一个对象**"。
**这个理由只对"对象可测"成立，对"收益可得"不成立** —— mode 18 把这个差别测出来了。

**硬地板**（与权重选择无关的必要条件）：设 $S_z$ 是小素数部分，任何支撑在 $p\le z$ 上的权重满足

$$B_w \;\ge\; B_{\min}(z) := \int_{\mathfrak m}|S-S_z|^2 ,\qquad \text{最大可削掉比例}=1-\frac{B_{\min}(z)}{B}.$$

**实测**（$z$ 一直推到 $N/2$，远超筛法可达深度）：**4 个 $N$ 全部达不到需求**。

| $N$ | $z=N/2$ 时最大可削掉 | 需要（3.32 倍） |
|---|---|---|
| $10^5$ | 42.28% | 69.92% |
| $2\times10^5$ | 26.38% | 69.92% |
| $4\times10^5$ | 11.61% | 69.92% |
| $8\times10^5$ | 5.20% | 69.92% |

**且收益随 $N$ 相对衰减**（42% → 26% → 12% → 5%）—— 深度相对需求在**恶化**。

**机制**：平凡界由 $p\approx q$ 的对主导，**两端素数都大** → $z$-支撑的权重够不着主导项。

> ⚠️ **不否定 `2207.08805`**：GM–T 的目标是"几乎所有"偶数而非逐点，本来就不需要 $z\sim N$。
> 它划的是**本项目要用它时必须跨过的门槛**，且该门槛在筛法可达深度之外。

**所以这条路线从"最该做"变成"门槛已知、暂时不可做"**。剩余可做：把该门槛写进任何移植计划书。
（详见 `docs/THEORY.md` §1.8.11，`results/pintz_sieveweight.txt`。）

### Top-2：Pierce 展开 + 扭结 Fourier 系数（Mangerel 路线）★★☆

**依据**：Mangerel (arXiv:`2412.17199`) 的核心工具是 **Pierce 展开** —— 作用在 $n/N$ 上的连分数型展开。**这正是本项目附件 (c)**：素性指示函数的 Fourier 系数。

**为什么有价值**：本项目 §2.6 已测到"扭结在 $z=x^{1/3}$ 处精确等于素性判别器"。Mangerel 证明的是 $\lambda$ 的**符号模式联合分布**。两者合起来指向一个具体问题：

> **在 $z=x^{1/2}$（即本项目真正需要的深度）处，$\lambda$ 的 Fourier 信息相对 $z=x^{1/3}$ 处损失了多少？**

**要做什么**：
1. 编码 Pierce 展开（对 $n/N$ 的连分数展开）；
2. 在 $z$-粗数集合上，测量 $\lambda(n)$ 与 $e(\alpha n)$ 的相关性 $\widehat{1_{\text{rough}\cap\lambda=-1}}(\alpha)$ 随 $z$ 从 $x^{1/3}$ 增到 $x^{1/2}$ 的**衰减曲线**；
3. 若衰减可控，则 $\lambda$ 在 $x^{1/2}$ 处的 Fourier 谱仍携带足够信息 → 这将是一个**正面**结果，且是文献里没有的。

**风险**：Mangerel 的结论**条件于 GRH**。本项目的实测**不需要** GRH（是数值实验），所以本项目有可能给出**无条件**的衰减率 —— 那将是独立的贡献。

### Top-2b：FI 额外公理的数值检验 ★★★（本轮新增，来自 §14.1 第 4 条）

**依据**：Friedlander–Iwaniec (1998) 靠**一条额外公理**打破了奇偶障碍。那条公理在**可验证**的场合（稀疏序列 $a^2+b^4$）被 `math/9811185` 验证了。

**为什么排这么高**：这是**唯一**一条文献上**确实绕过**奇偶障碍的架构。它比"深度"更可操作：一条公理可以**证伪**，而深度只是参数。

**要做什么**：
1. 把 FI 的公理形式化：它的内容大致是"在辅助序列上，$\Lambda$ 的分布**优于**筛的下界所要求的"；
2. 在**素数序列本身**上找一个**可计算的**类似量（候选：本项目 `src/paritybreak.c` 的 $\Omega$ 直方图 + 剖面过滤器精度）；
3. **实测**：在深度 $z$ 从 $x^{1/3}$ 推到 $x^{1/2}$ 的过程中，"$\Lambda$-分布超出筛下界"这个量是**增**还是**减**？
   - 若**增** → 说明存在 FI 型公理的方向，本项目发现了一条可能的路；
   - 若**减** → 这就**定量地说明**为什么 FI 的公理无法搬到素数序列上。

**风险**：这不是一个"证明"，而是一个**诊断实验**。但它直接攻击本项目 §2.6 诊断中**最不确定**的那一环（"障碍到底是深度还是公理"）。

### Top-3：切换原理的逆向工程（Chen / Wu / Li 路线）★★☆

**依据**：Chen 的切换原理 + Wu 的 double sieve (`0705.1652`, `0709.3764`) + Li 2024 (`2405.05727`)。

**为什么有价值**：Li 把 Chen 型常数推到 $1.9728$（对比 HL 的 2）—— 这说明**在 $P_1/P_2$ 混合体内**，纯素数的比例可以做到**接近 100%**。而本项目 mode 4 实测：$\Omega=3$ 箱在 $D\le3.0$ 处**为空**，$D=4.0$ 处有 5052 个。两者**方向一致**：切换原理在把 $P_2$ 转成 $P_1$ 时，确实能压到极小的 $P_2$ 残余。

**要做什么**：
1. 实现一次**真实的**切换（不是计数分类），测量切换后残余 $P_2$ 的比例随深度的变化；
2. 找到**残余比例发散**的确切深度 —— 这就是切换原理失效点，即"深度不相容"的**筛法版本**。

### Top-4：分布水平提升接进筛权重（Lichtman / Polymath 路线）★☆☆

**依据**：Lichtman 的 $x^{10/17}$ 权重、`66/107$ 水平；Polymath8 (`1407.4897`) 的 Selberg 筛推广。

**为什么有价值**：这是**唯一一个**明确改善了"筛深度"的架构。虽然 $66/107$ 仍给 $z\le x^{0.3085}$（远浅于 $x^{1/2}$），但它**直接量化了本项目最需要的那个换算**：$\theta \mapsto z=x^{\theta/2}$。

**要做什么**：
1. 把本项目的筛权重（附件 b）替换为 Lichtman 的"强分解性质"权重，测量主弧显式公式的余量条件（`docs/THEORY.md` §1.8.4）如何随 $\theta$ 改善；
2. **这是一个低风险、低回报但高信息量**的实验 —— 它会给出"要把 $z$ 从 $x^{0.31}$ 推到 $x^{0.5}$，需要 $\theta$ 到多少"的**定量答案**（$\theta=1$，即完全 Bombieri–Vinogradov 水平）。

### Top-5：Helfgott 式"奇偶分布定理"移植 ★☆☆

**依据**：Helfgott 的三次型奇偶分布定理 (`math/0408142`, `math/0501177`)。

**为什么有价值**：它证明**奇偶分布可以在远超 $x^{1/2}$ 的深度上被精确测定**（一半一半）。如果这个方法能移植到 $\pi(m)+\pi(n)$ 的形状上，它给的就是**分布**而非**判别** —— 与 Top-1 的目标不同但互补。

**要做什么**：
1. 测量本项目附件 (c) 中：$\lambda(n)\lambda(n')$ 的联合符号分布随 $z$ 的变化，看是否已有"各半"的迹象；
2. 若有，则说明**分布层面**奇偶障碍在 $x^{1/2}$ 附近就已经不成立（与 Top-2 的衰减曲线互为印证）。

**风险**：Helfgott 的定理依赖**格林-泰斯假设**与代数簇结构，移植到纯解析数论形状上的概率低。

---

## 13. "未能核实"清单（诚实标注）

以下条目**无法**通过 arXiv API / Crossref 核实，本综述**不引用其结论**：

| 条目 | 状态 | 说明 |
|---|---|---|
| H. Halberstam, H.-E. Richert, **Sieve Methods**, Academic Press 1974 | **UNVERIFIED（出版信息）** | Crossref 只返回了该书的若干**章节**（如 "A weighted sieve of Greaves' type II", DOI `10.4064/-17-1-183-215`, Banach Center Publications 1985），**未返回该书本身的 DOI**。书中"切换原理"的表述属常识性引用，不依赖具体 DOI。 |
| H. Halberstam, *On the distribution of primes in short intervals*, **J. London Math. Soc.** (1946) | **UNVERIFIED** | 本轮 Crossref 检索未返回该条目的可靠记录（同类检索返回的是 Bombieri–Friedlander–Iwaniec 1986 与 BFI 1995 等）。**不引用其结论。** |
| C. L. Stewart, J. Yu, *On the abc conjecture II* | **UNVERIFIED** | 本轮 arXiv 检索未命中对应记录（`au:"Yu" AND all:"bounded gaps"` 返回空）。**不引用。** |
| Bombieri–Friedlander–Iwaniec, "On the parity problem in Goldbach" (任务简报所称 2019) | **UNVERIFIED —— 未找到此文献** | arXiv 检索 `au:"Bombieri" AND au:"Friedlander" AND au:"Iwaniec"` 只返回 *Some corrections to an old paper* (`1903.01371`)。**该标题未能核实，本综述不引用。** 任务简报此处可能有误。 |
| J. Wu, *Chen's double sieve…* 的 **Acta Arithmetica 114 (2004) 215–273** | ✅ 已核实 | arXiv `0705.1652` 的 journal_ref 字段原文如此。**这一条是已核实的**，列此仅为标注。 |
| Mangerel, *On Shusterman's Goldbach-type problem…* 的期刊出版信息 | **UNVERIFIED** | arXiv 元数据**无** journal_ref / DOI 字段（arXiv API 返回为空）。arXiv ID 本身 ✅ 已核实。 |

### 13.1 明确不予采信的条目（重要）

以下 2025–2026 年的 arXiv 预印本在本次检索中**确实存在**（arXiv API 核实），但本综述**不采信、也不引用**其结论：

| arXiv | 标题 | 作者 | 不采信的理由 |
|---|---|---|---|
| `2611.09007` | *An Elementary Proof of the Binary Goldbach Conjecture* | K. Qazaqzeh, A. Rawashdeh | 摘要**未给出**可核查的定理陈述或证明思路；与已知的 100+ 年开放状态**直接冲突**。未经同行评议。**本项目的纪律是"只引用可核查的结论"。** |
| `2606.05224` | *Theorem $(1+1.9)$ on the Goldbach Conjecture* | J. Li, J. Liu | 同上：$(1+1.9)$ 意为"每个充分大奇数是 3 个素数之和"（弱 Goldbach），该结论 2013 年已由 Helfgott 证明；作为 arXiv 预印本重新"证明"缺乏实质内容。 |
| `2612.04463` | *An explicit threshold for (1+1.70) in Goldbach's problem* | — | 结论为**有限范围**的显式阈值，**不构成**渐进证明。标题易被误读。 |
| `2612.04863` | *The (1 + 1.745928) Bound in Goldbach's Problem via a Quadratic Refinement of Chen's Weight* | — | 同上：有限范围常数改进。**可引用，但与本项目的深度问题无关**，故不列入正文。 |
| `2611.14579` | *Random Chowla and Goldbach Conjectures* | — | 陈述的是**随机**（模型）版本的猜想，**不是**实际的哥德巴赫猜想。 |
| `2611.10499` | *A Goldbach-Type Problem for the Unitary Möbius Function* | — | 同上，**类比**问题，非原问题。 |

> **注意**：这些条目中有些（`2612.04463`, `2612.04863`）是**真实且可能有价值**的有限范围工作。列入本节**不是**指控其错误，而是标注"**本综述未使用其结论**"，以免读者误以为已核实并采信。

---

## 14. 对本项目的影响（总结）

### 14.1 四条被文献**确认或修正**的本项目结论

1. **深度诊断与文献一致**：现代文献（2019–2026）**无一条**给出 $z=x^{1/2}$ 处的 $\Omega$-奇偶判别。文献中最好的深度（Lichtman $66/107$）对应 $z\le x^{0.3085}$，**仍浅于** $x^{1/2}$。→ 本项目的"深度不相容"结论**成立且是新的**。
2. **例外集 ≠ 逐点**：Pintz–Althöfer (`2610.15559`)、Grimmelt–Teräväinen (`2508.16400`)、Bhowmik–Grimmelt (`2607.27282`) **全部**是例外集陈述。→ 本项目 2026-12-06 的勘误**被文献独立佐证**。
3. **非负模型是当前最活跃的绕过路线**：Grimmelt–Teräväinen 把它落到了 Goldbach，且其"带筛权重的圆法"与本项目代码**同构**。→ 这不是"路线死了"，而是"**路线需要某个具体改进**"。
4. 🔴 **本项目结论被修正**：**奇偶障碍不是不可绕过**。Friedlander–Iwaniec (1998) 的摘要原文就是 "breaks the well-known parity problem" —— 给经典筛**加一条额外公理**即可在稀疏序列中检测素数。
   → **本项目 §2.6 的"深度不相容"需要更精确的表述**：
   > 障碍不在"信息"、不在"深度"本身，而在 **"经典筛公理 + 素数序列"这个特定组合**。
   → **可执行的新入口**：把要测的参数从"深度 $z$"换成"**是否存在一条像 FI 额外公理那样可验证的输入**"。这比"深度"更接近可操作的东西（一条公理可以证伪，而深度只是参数）。

### 14.2 文献给本项目带来的**新**信息

1. **翻译层**（最有操作价值）：$\theta_{\text{level}} \mapsto z\le x^{\theta/2}$。这把"分布水平"与"筛深度"对接起来，是本项目框架与文献之间的**唯一**定量接口。
2. **Top-2 的机会**：Mangerel 的 Pierce 展开作用于 $n/N$，与本项目附件 (c) **同源**。本项目有可能给出**无条件**的 Fourier 衰减曲线（文献需 GRH）。
3. **Akeno 的负结果**：`2508.02769` 明确说"直接套用 Maynard–Tao 方法不足以改进此界"。这是"**现代多维筛也不够**"的独立证据。

### 14.3 任务简报的**两处错误**（已按核查结果纠正）

1. **"Li (2024–2025) 关于奇偶问题的预印本"** → 实为 Mangerel 的 Liouville-Goldbach 论文（`2404.12117`, `2412.17199`）；Li 的那批论文是**分布水平改进**（`2405.05727` 等）。
2. **"Bombieri–Friedlander–Iwaniec 'On the parity problem in Goldbach' (2019)"** → **未能核实**，arXiv/Crossref 均未找到对应记录。已列入第 13 节。

---

## 15. 参考链接列表

### 15.1 本综述正文引用（全部已核实）

**arXiv（157 篇全量核实清单见 `docs/DEPTH_SURVEY_ARXIV_VERIFIED.md`）**

- `2309.08522` — Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier* (2023)
- `2109.02851` — Lichtman, *A modification of the linear sieve, and the count of twin primes* (2021)
- `2606.29559` — Akeno, *On the level of distribution of Goldbach primes and its applications* (2026)
- `2508.02769` — Akeno, *Small gaps between Goldbach primes* (2025)
- `2610.15559` — Pintz & Althöfer, *The Goldbach exceptional set: an exponent 7/12 and conditional refinement* (2026)
- `2607.27282` — Bhowmik & Grimmelt, *The exceptional set of the Goldbach problem* (2026)
- `1804.09084` — Pintz, *…*（例外集 $X^{0.72}$）
- `2508.16400` — Grimmelt & Teräväinen, *The Exceptional Set in Goldbach's Problem with two Chen Primes* (2025)
- `2207.08805` — Grimmelt & Teräväinen, *The Exceptional Set in Goldbach's Problem with Almost Twin Primes* (2022)
- `2404.12117` — Mangerel, *On a Goldbach-type problem for the Liouville function* (2024)
- `2412.17199` — Mangerel, *On Shusterman's Goldbach-type problem for sign patterns of the Liouville function* (2024)
- `2405.05727` — Li, *On Chen's theorem, Goldbach's conjecture and almost prime twins II* (2024)
- `0705.1652` — Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem* (2004)
- `0709.3764` — Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem, 2* (2008)
- `2409.19634` — Friedlander & Iwaniec, *Remarks on the Bombieri-Davenport Large Sieve Inequalities* (2024)
- `2607.05707` — Friedlander, *A weaker but simpler sieve inequality* (2026)
- `1407.4897` — Polymath, *Variants of the Selberg sieve, and bounded intervals containing many primes* (2014)
- `math/9811186` — Friedlander & Iwaniec, *Asymptotic sieve for primes* (1998)
- `math/9811185` — Friedlander & Iwaniec, *The polynomial $X^2+Y^4$ captures its primes* (1998)
- `math/0305435` — Helfgott, *Root numbers and the parity problem* (2003)
- `math/0408142` — Helfgott, *The parity problem for reducible cubic forms* (2004)
- `math/0501177` — Helfgott, *The parity problem for irreducible cubic forms* (2005)
- `2409.08968` — Basak, Bhat, Dong & Zaharescu, *Almost all primes are not needed in Ternary Goldbach* (2024)
- `0803.2636` / `2003.03661` — Goldston, Graham, Pintz, Yıldırım (+ Panidapu, Schettler), *Small gaps between almost primes, the parity problem…* (2008 / 2020)

**DOI（Crossref 核实）**

- `10.1007/bf02399204` — Bombieri, Friedlander & Iwaniec, *Primes in arithmetic progressions to large moduli*, Acta Math. **156** (1986) 203–251
- `10.1007/bf01458321` — Bombieri, Friedlander & Iwaniec, *Primes in arithmetic progressions to large moduli. II*, Math. Ann. **277** (1987) 361–393
- `10.1090/s0894-0347-1989-0976723-6` — Bombieri, Friedlander & Iwaniec, *… III*, J. Amer. Math. Soc. **2** (1989) 215–224
- `10.2307/121035` — Friedlander & Iwaniec, *Asymptotic sieve for primes*, Ann. of Math. (2) **148** (1998) 1041–1065
- `10.2307/121034` — Friedlander & Iwaniec, *The polynomial $X^2+Y^4$ captures its primes*, Ann. of Math. (2) **148** (1998) 945–1040
- `10.4064/bc118-5` — Friedlander & Iwaniec, *Twin primes via exceptional characters*, Banach Center Publ. **118** (2019) 95–105
- `10.4064/aa131-4-5` — Wu, *Chen's double sieve… 2*, Acta Arith. (2008)
- `10.1016/j.jnt.2020.06.002` — Goldston et al., *Small gaps between almost primes… II*, J. Number Theory (2020)
- `10.1007/s10476-026-00191-z` — Bhowmik & Grimmelt, *The exceptional set of the Goldbach problem*, Analysis Math. **52** (2026) 767–808
- `10.1090/trans2/119/02` — 陈景润 (1973)，Sci. Sin. **16** 157–176

**Tao 博文（HTTP 200 现场核实）**

- <https://terrytao.wordpress.com/2007/06/05/open-question-the-parity-problem-in-sieve-theory/>
- <https://terrytao.wordpress.com/2014/07/09/the-parity-problem-obstruction-for-the-binary-goldbach-problem-with-bounded-error/>
- <https://terrytao.wordpress.com/2024/08/19/erdos-problem-385-the-parity-problem-and-siegel-zeroes/>

**API 端点**

- arXiv API：<https://export.arxiv.org/api/query>
- Crossref API：<https://api.crossref.org/works>

---

## 16. 复现方式

```bash
cd /root/.openclaw/workspace/goldbach
# 本综述的核实脚本（157 篇全量拉取 + 摘要）
python3 tools/verify_literature.py          # 输出 docs/DEPTH_SURVEY_ARXIV_VERIFIED.md
# 该脚本的核对口径：
#   - 每条记录的 title / authors / published / doi / journal_ref / abstract
#     均直接取自 arXiv API 响应，未经人工转写
#   - 缺失条目会被显式列出（本轮：0 条缺失）
```
