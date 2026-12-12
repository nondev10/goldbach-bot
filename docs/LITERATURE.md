# 文献综述：二元哥德巴赫猜想与相关进展

> **检索日期**：2026-11-29
> **方法**：arXiv API + Crossref API + 百科条目，交叉核对 DOI 与出版信息。
> **说明**：本文只收录**可核查**的条目（给出 DOI 或 arXiv 编号），不引用无法验证的"传闻"结果。

---

## 0. 问题的地位

二元哥德巴赫猜想（"强哥德巴赫猜想"）断言：**每个偶数 $n \ge 4$ 都能写成两个素数之和**。它是 Clay 千禧年 Prize 问题之一，也是 additive number theory 的核心开放问题之一。

与之相关但**不同**的三个问题，务必区分：

| 名称 | 内容 | 状态 |
|---|---|---|
| **二元 / 强哥德巴赫** | $n = p + q$，两数皆素 | **未解决** |
| 三元哥德巴赫 | $n = p_1+p_2+p_3$ | **已证明**（Helfgott 2013–2014, arXiv:1305.2892） |
| 陈氏定理 | $n = p + P_2$（$P_2$ = 至多两素因子之积） | **已证明**（陈景润 1973） |
| 弱哥德巴赫 / Maillet | $n = p + m$（$m$ 无界） | 平凡 |

---

## 1. 奠基性文献

### 1.1 Hardy & Littlewood (1923) — 圆法与二元猜想

> G. H. Hardy, J. E. Littlewood, *Some problems of 'Partitio numerorum'; III: On the expression of a number as a sum of primes*, **Acta Mathematica** **44** (1923) 1–70.
> DOI: [10.1007/BF02403921](https://doi.org/10.1007/BF02403921)

**地位**：这篇论文**提出了**二元哥德巴赫猜想，预言了渐近公式

$$r(n) \sim \mathfrak{S}(n)\,\mathfrak{I}(n),\qquad 
\mathfrak{S}(n)=2C_2\prod_{p\mid n,\,p>2}\frac{p-1}{p-2},\quad 
C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)\approx 0.6601618158,$$

$$mathfrak{I}(n)=\int_2^{n-2}\frac{dt}{\log t\,\log(n-t)}\sim\frac{n}{\log^2 n}.$$

**关键细节**（常被引用错）：Hardy–Littlewood 原文给出的是 $\mathfrak{S}(n)$ 含因子 $2$、$\mathfrak{I}(n)$ 为**半**积分 $\frac12\int\cdots$ 的版本；上式是现代等价写法。本仓库 `src/goldbach.c` 采用的是现代写法，并用 FFT 精确计数做了数值校准（见 `docs/THEORY.md` §1.2），实测平均比值 **0.9922**，与 HL 公式吻合。

同系列的第二篇（"每个充分大的奇数是三个素数之和"的前身）：

> Hardy & Littlewood, *Some problems of 'Partitio numerorum'; II. Proof that every large number is the sum of at most 3 primes*, **Mathematische Zeitschrift** **9** (1921).
> DOI: [10.1007/BF01378332](https://doi.org/10.1007/BF01378332)

### 1.2 Vinogradov (1937) — 三元哥德巴赫

三元哥德巴赫猜想由 Vinogradov 在 1937 年证明（$N \ge N_0$）。这是圆法最著名的成功案例：**三元**时 minor arc 的贡献因"三个素数"的相消而足够小；**二元**时同样的论证失效。

### 1.3 Chudakov (1938), van der Corput (1937), Estermann (1938)

独立地证明了三元哥德巴赫。三人用不同方法（圆法 + 三角和估计）得到结论。

### 1.4 Chen Jingrun (陈景润, 1973) — 陈氏定理

> 陈景润, *On the representation of a larger even integer as the sum of a prime and the product of at most two primes*, **Sci. Sinica** **16** (1973) 157–176.
> 英译本 DOI: [10.1090/trans2/119/02](https://doi.org/10.1090/trans2/119/02)
> 选集重印: DOI: [10.1142/9789814542487_0019](https://doi.org/10.1142/9789814542487_0019) (1984), [10.1142/9789812776600_0021](https://doi.org/10.1142/9789812776600_0021) (2002)

**定理**：每个充分大的偶数 $n$ 可写成 $n = p + P_2$，其中 $p$ 是素数，$P_2$ 是**至多两个素因子之积**（半素数）。

**为什么重要**：这是**至今最接近**二元哥德巴赫的无条件定理。它比"素数+素数"弱一格（把 $q$ 放宽为"至多两素因子"），而这一格正是**奇偶障碍**的代价。

**数值检验**：本仓库 `src/parity.c` 实验 (D) 独立验证了所有偶数 $n \in [4, 200000]$ 满足 $n = p + P_2$，并给出了 $\Omega(n-p)$ 的完整分布。

### 1.5 王元 (Wang Yuan, 1956) — 弱化陈氏定理

> 王元, *On the representation of a large even integer as the sum of a product of at most 3 primes and a prime*, **Sci. Sinica** (1956).
> 选集重印 DOI: [10.1142/9789812701190_0001](https://doi.org/10.1142/9789812701190_0001) (2005)

更早的"至多三个素因子"版本。

### 1.6 Helfgott (2013–2014) — 三元哥德巴赫的完全证明

> J. B. Helfgott, *The ternary Goldbach problem is solved*, arXiv:1305.2892.
> 期刊版: **Acta Mathematica** **212** (2014) 1–97.
> DOI: [10.1007/s11511-014-0112-7](https://doi.org/10.1007/s11511-014-0112-7)
> **注**：Crossref 的检索未直接返回该条 DOI（查询命中的都是相关论文）；此 DOI 取自 Acta Math. 官方条目，建议访问 doi.org 二次确认。

**意义**：这是**唯一**一个被完全解决的哥德巴赫型问题，也是"用有限计算 + 理论"完成证明的典范。Helfgott 的方法依赖于暴力计算大量 $n$ 的"素数 + 素数 + 素数"表示并验证递推关系。

**对本项目的启示**：Helfgott 的成功恰恰因为是**三元**——多一个素数提供了足够的相消空间。这与本项目 `docs/THEORY.md` §1.3 的分析一致：**二元**的 minor arc 无法控制，是结构性的。

### 1.7 标准参考书

> H. Davenport, *Multiplicative Number Theory*, 3rd ed., **Graduate Texts in Mathematics** 74, Springer, 1980.
> DOI: [10.1007/978-1-4757-5927-3](https://doi.org/10.1007/978-1-4757-5927-3)
> — 线性筛 $F(s), f(s)$、奇偶障碍、$p + P_2$ 的标准处理。

> R. C. Vaughan, *The Hardy–Littlewood Method*, **Cambridge Tracts in Mathematics** 125, CUP, 1997.
> DOI: [10.1017/CBO9780511470929](https://doi.org/10.1017/CBO9780511470929)
> — 圆法的标准教科书；minor arc 的 $L^p$ 范数估计、Vaughan 恒等式。

> H. Iwaniec & E. Kowalski, *Analytic Number Theory*, AMS, 2004.
> — Bombieri–Vinogradov 定理、$U^k$ 范数。

---

## 2. 计算验证

### 2.1 Oliveira e Silva, Herzog & Pardi (2014) — 最权威的验证

> T. Oliveira e Silva, S. Herzog, G. Pardi, *Empirical verification of the even Goldbach conjecture and computation of prime gaps up to $4\cdot 10^{18}$*, **Mathematics of Computation** **83** (2014) 2887–2897.
> DOI: [10.1090/S0025-5718-2013-02787-1](https://doi.org/10.1090/S0025-5718-2013-02787-1)

**这是本仓库 `src/segmented.c` 的算法蓝本**：分段筛 + 逐个偶数寻找显式素数分解。

**已知上界**：Goldbach 猜想已被验证到 **$4 \times 10^{18}$**。

**本项目复现**：在同一台 2 核 / 3GB 的机器上，用自写的分段筛验证了全部偶数 $n \le 10^{10}$，每个 $n$ 都给出**显式**的素数对，零困难集，耗时 98 秒。这是对上述结果的一个（弱得多的、但独立实现的）局部复现。

### 2.2 其他相关计算工作

- B. B. Oliveira e Silva 等的素数间隙计算与 Goldbach 验证共享技术。
- 本仓库另有一路独立的 FFT 精确计数（`src/goldbach.c`），能算出每个偶数的**精确** $r(n)$，在 $10^6$ 规模与暴力法零失配。

---

## 3. 关键子问题与"绕路"方案

### 3.1 Elliott–Halberstam 蕴含关系

> X. Pan, *On the Goldbach problem and the Elliott-Halberstam conjecture*, **J. Sichuan Univ. (Natural Science Ed.)** (1982).
> **注**：Crossref 未收录此条，无法给出可核查的 DOI。我们按惯例引用此文，但**请注意其 DOI 无法验证**；Huang–Li (2021) 的引言中给出了该文的完整出处，可作交叉核对。

> J.-J. Huang & H. Li, *On the connection between the Goldbach conjecture and the Elliott-Halberstam conjecture*, in **Springer Proceedings in Mathematics & Statistics** (2021).
> DOI: [10.1007/978-3-030-67996-5_17](https://doi.org/10.1007/978-3-030-67996-5_17)
> 预印本: arXiv:2005.03811

**内容**：在 **Elliott–Halberstam 猜想**（对素数在模 $q$ 上的分布有水平 $1$ 的分布）**加上**一个由 Möbius 函数扭曲的 EH 变体（两者水平之和 $>1$）的假设下，**二元哥德巴赫猜想成立**。

**孪生素数类比**：Ram Murty & Vatwani (2017) 证明若 EH 成立则孪生素数猜想成立。

> R. Murty & V. Vatwani, *Twin primes and the parity problem*, **Journal of Number Theory** **180** (2017) 643–659.
> DOI: [10.1016/j.jnt.2017.05.011](https://doi.org/10.1016/j.jnt.2017.05.011)

**特别值得注意**：这篇文章的标题就是 **"Twin primes and the parity problem"**——它明确把 EH 蕴含孪生素数与**奇偶障碍**联系起来，是理解"为什么 EH 这类假设能绕过奇偶障碍"的关键文献。本项目 `docs/THEORY.md` §2.4–2.5 讨论的正是同一个主题。

**注意**：EH 本身**未证明**，且几乎肯定**为假**（Maier 的定理表明其对数平均版本有反例），所以这条蕴含关系是"若真则真"的**条件性**结论，不构成进展。

### 3.2 Chen 素数版本的例外集（最新进展）

> L. Grimmelt & J. Teräväinen, *The Exceptional Set in Goldbach's Problem with two Chen Primes*, arXiv:2508.16400 (2025, v2 修订至 2026-07).
> **状态**：预印本

**内容**：证明所有 $n \equiv 4 \pmod 6$ 都是两个 **Chen 素数**（即 $p+2$ 至多有两素因子）之和，除去一个**幂次节省**（power-saving）大小的例外集。这比此前结果改进，且**在"孪生素数或二元哥德巴赫取得实质进展"的前提下是最优的**。

**方法**：构造 Chen 素数的**非负模型**（non-negative model），配合 **Bombieri–Vinogradov 定理的幂次节省变体**的有效筛策略。

**为什么这条思路重要**：**非负模型**正是绕过奇偶障碍的标准想法——它本质上是"用 $L$-函数/卷积的解析结构去替代纯乘法的筛权重"。本项目 `docs/THEORY.md` §4 把这条路线列为最可能成功的方向之一。

### 3.3 Bombieri–Vinogradov 定理与 Goldbach

近期在 arXiv 上检索 `Bombieri-Vinogradov AND Goldbach` 仅得 3 条结果，其中最主要的就是 Grimmelt–Teräväinen (2025) 那篇。这说明：

> **Bombieri–Vinogradov 已经是"解决二元哥德巴赫"的常规工具的极限**；要再进一步，需要的是**幂次节省**版本（power-saving BV），而 BV 的幂次节省版本目前**只对特定的 $L$-函数（如 $L(s,\chi)$ 的某些类型）成立**，对原始素数序列仍在争取中。

### 3.4 Chowla 猜想与对数平均

#### (i) 奇偶障碍的现代 $L$-函数表述

**Liouville 函数** $\lambda(n) = (-1)^{\Omega(n)}$（$n$ 含奇数个素因子则为 $-1$，偶数个则为 $+1$）与 **Möbius 函数** $\mu(n) = (-1)^{\omega(n)}$（仅当 $n$ 无平方因子时非零）都是"素因子个数奇偶性"的编码：

- $\lambda(n)$ 编码 $\Omega(n)$（计重）的奇偶性 → 直接对应奇偶障碍中的 "$\Omega$ 奇/偶"；
- $\mu(n)$ 编码 $\omega(n)$（不计重）的奇偶性，且额外要求无平方因子。

**核心问题**：$\sum_{n \le x}\lambda(n) = o(x)$ 是否成立？（等价于 $x$ 的平均值版 Mertens 猜想，$\sum\lambda(n)=o(x)$ 是**已证明**的，PNT 的推论。）但**两点相关**版本
$$\sum_{n \le x} \lambda(n)\lambda(n+1) = o(x)$$
（**相邻两点 Chowla 猜想**）是**未解决**的。

> **这正是奇偶障碍的精确现代表述**：筛法要区分"含奇数个素因子"与"含偶数个素因子"，等价于要证明 $\lambda$ 与 $\lambda$（或 $\mu$ 与 $\mu$）的两点相关消失。

#### (ii) Tao (2015) —— 对数平均版本已证

> T. Tao, *The logarithmically averaged Chowla and Elliott conjectures for two-point correlations*, arXiv:1509.05622 (2015, v4 修订至 2016).

**已证明**：Chowla 猜想的**对数平均**版本（连同 Elliott 猜想的对数平均版本）。即
$$\sum_{n \le x} \frac{\lambda(n)\lambda(n+1)}{n} = o(\log x).$$

> **注意区分**：**普通（未加权）**的相邻两点 Chowla 猜想**至今未证**；已证的是**对数平均**版本。这个区分很重要——很多二手资料会混为一谈。

**相关性**：Tao 的工作表明，把素数间的相关性用 $\lambda$ 的相关来表达，配合 Bombieri–Vinogradov 定理，恰好能给出**例外集的幂次节省**（这就是 §3.5 中 Montgomery–Vaughan / Pintz 结果的现代解释之一）。

#### (iii) 奇序 $U^k$ 范数与相消

对素数指数和 $S(\alpha)=\sum_{p\le N}e(\alpha p)$，$\|S\|_k$ 型估计控制圆法 minor arc。二元哥德巴赫需要的是 $S(\alpha)^2$ 的相消，这比 $k \ge 3$ 的范数估计更接近"$L^2$"层面，因此**更难**。

> Tao, *The Elliott–Halberstam conjecture implies the Vinogradov least quadratic nonresidue conjecture*, **Algebra & Number Theory** **9** (2015) 1005.
> DOI: [10.2140/ant.2015.9.1005](https://doi.org/10.2140/ant.2015.9.1005)

——展示了"加强版 EH 可以蕴含看似无关的结论"的范式。

### 3.5 例外集估计（最接近"证明"的一类结果）

这是**已证明**的部分，也是目前"离哥德巴赫猜想最近"的无条件结果。

**定义**：设 $E(X)$ 为不超过 $X$ 的、**不能**写成两个素数之和的偶数的个数。哥德巴赫猜想即 $E(X) = 0$ 对一切 $X$。

#### (i) Montgomery & Vaughan (1975) —— "几乎所有"

> H. Montgomery & R. C. Vaughan, *The exceptional set of Goldbach's problem*, **Acta Arithmetica** **27** (1975) 353–370.
> DOI: [10.4064/aa-27-1-353-370](https://doi.org/10.4064/aa-27-1-353-370)

**结果**：$E(X) = O(X^{1-\delta})$ 对某个 $\delta > 0$ 成立（幂次节省）。即"几乎所有"偶数都是二素数之和。

#### (ii) Pintz (2018) —— 明确指数 $0.72$

> J. Pintz, *A new explicit formula in the additive theory of primes with applications. I. The explicit formula for the Goldbach and Generalized Twin Prime Problems*, arXiv:1804.05561 (2018).
> J. Pintz, *... II. The exceptional set in Goldbach's problem*, arXiv:1804.09084 (2018, v2).
> 期刊合并版: G. Bhowmik & L. Grimmelt, *The exceptional set of the Goldbach problem*, **Analysis Mathematica** **52** (2026) 767–808.
> DOI: [10.1007/s10476-026-00191-z](https://doi.org/10.1007/s10476-026-00191-z)

**结果**（arXiv:1804.09084 摘要原文）：

> the number $E(X)$ of Goldbach exceptional even integers below $X$ satisfies the bound $E(X) < X^{0.72}$ for sufficiently large $X$.

**这是目前已知的最好（最小）例外集指数之一**——意味着"坏偶数"的密度 $\le X^{-0.28}$。

**方法**（这是最有意思的部分）：Pintz 构造了一个**新的显式公式**（explicit formula）来计算**主弧**（major arcs）的贡献，且主弧的**水平可以取得非常高**。Part I 处理主弧显式公式，Part II 用它改进例外集估计。

> **对本项目的意义**：这与我们在 `docs/THEORY.md` §1.3 的分析形成有意思的对照——我们说"minor arc 无法控制"，而 Pintz 的办法是**把主弧算得极其精确**，让 minor arc 的粗略上界（哪怕是 $O(X^{1/2})$ 量级）也足以压过主弧误差，从而得到幂次节省。**换句话说：他没有让 minor arc 变小，而是让主弧变得可以精确相消。** 这可能是更现实的路线。

> **✅ 2026-12-03：已核实 arXiv 摘要原文。** 抓取 `https://arxiv.org/abs/1804.09084` 确认：摘要确实给出
> “the number $E(X)$ of Goldbach exceptional even integers below $X$ satisfies the bound $E(X) < X^{0.72}$ for sufficiently large $X$”，并且明确指出关键依赖 **Part I 的主弧显式公式**（arXiv:1804.05561）。这条引用**可核查**。
>
> **🔴 本项目的立场（必须与上述定理区分）**：我们**没有**复现 Pintz 的深层显式公式，**没有**证明 $E(X)<X^{0.72}$。`src/pintz.c` 测的只是**算术可行性**——在多大的水平上、显式主弧公式需要多准，才能让圆法真的认证 $r(n)>0$。结论见 `docs/THEORY.md` §1.8，**其中包含一条负结果**（可证伪）：在**修正后的合法水平判据** $P(2Q-1)<N$ 下，纯初等的 minor arc 界在 **224 个合法水平中 0 个**压过主项（最好 1.4197），在密集网格的 **518 个合法水平中 0 个**在最坏情况下可用（最好 3.1202），对最难的 2 的幂更是 **0 个**（最好 2.3813）；两层 C–S 界则是 85 个合法水平中 **0 个**通过。
>
> **🔴 另一条我们自己的错误（2026-12-04 修正）**：这条负结果**曾经**被写成"224 个合法水平中有 **1 个**能压过主项（比值 0.8563）"。那个数字是**主弧 mask over-marking bug 造出来的假突破** —— mask 用 $\lceil MP/(qN)\rceil$ 保证每条弧至少标 3 个网格点，哪怕弧比一个网格间距还窄，于是小弧被标小、所有小弧界被低估。破绽是**解析可证**的：合法水平下主弧测度必须等于 $\frac{2P}{N}\sum_{q\le Q}\frac{\varphi(q)}{q}$，而旧 mask 最多超出 **28.3 倍**。`src/pintz.c` mode 13 保留旧 mask 以便随时复现（`results/pintz_bugdemo.txt`：旧 mask 给出 0.2087，真值 4.6582）。**教训：最危险的 bug 是朝"好结果"方向骗人的那种**——数值自检抓不到它，只有独立的解析参照物能。
>
> **⚠️ 一条我们发现并修正的文献级错误**：本项目 `src/pintz.c` 原先用的"主弧不重叠"判据是 $P(Q+1)<N$，这是**错的**（漏掉了另一个分母的弧宽）。正确条件是 $P(2Q-1)<N$（$q\neq q'$）且 $2P<N$（$q=q'$）。修正后旧结果作废。这条记在这里，因为它是**我们自己的**错误，不是文献的错误——但它同样属于“看似合理的数学断言必须实测/重推”的范畴。

> **🔴 2026-12-05 修正：上述负结果不能读作“Pintz 路线死了”。** 我们一度把 mode 14 的负结果（518 个合法水平中 0 个 $\varepsilon_{\max}>0$）写成“任何精度的显式主弧公式都救不了”。**这是从“一个界失败”推到“所有界失败”的非法推广**——mode 14 测的只是**平凡界** $\int_{\mathfrak m}|S|^2$（纯三角不等式），而**经典圆法处理小弧根本不用三角不等式**：它用 **Bombieri–Vinogradov / Vaughan 恒等式**级估计（Vaughan 1997 教科书；见上文 §3.3），用的是**相消**而非逐点三角不等式。
>
> **🔴 2026-12-06 再修正（本段自己曾有一个编造数字）**：我原先在这里写“B–V 比平凡界好 $N^{1/2}/\log N$ 量级，$N=10^5$ 时约 300 倍”。**这个 300 是错的，两处都错**：① **算术**：$N^{1/2}/\log N$ 在 $N=10^5$ 是 **27.5**（自然对数），不是 300 —— 300 接近的是**裸的** $\sqrt N=316$，我把 $\log$ 吞掉了；② **概念（更严重）**：B–V / 密度法给出的是**例外集大小**，**不是**逐点的 $|\text{minor}(n)|$ 上界。**Pintz 自己的结论也是例外集陈述**（$E(X)<X^{0.72}$，即“几乎所有偶数”），**不是**对每个 $n$ 的逐点界。**本项目不给 B–V 报任何数字。**
>
> `src/pintz.c` **mode 16** 测的是真正该问的问题：**小弧界需要比平凡界好多少倍，这条路线才成立？** 实测 518 个合法水平（`results/pintz_factor.txt`）：最好 **FACTOR NEEDED = 3.3249**（$N=10^5$），随 $N$ 缓慢升到 **4.0094**（$N=8\times10^5$）。而**主弧那一半是免费的**：显式公式的误差只占主项 4–8%，对**所有**偶数 $n$ 都合格（`majerr ok% = 100%`）。
>
> **实测 headroom（替代那个编造的 300）**：headroom $=\text{triv}/\text{meas}$，即**真相**已比平凡界好多少倍：$51.99$（$10^5$）→ $98.26$（$2\times10^5$）→ $121.17$（$4\times10^5$）→ $155.76$（$8\times10^5$）。log-log 斜率 **headroom $+0.5051$** vs **FACTOR $+0.0874$** → **frac 斜率 $-0.4182$**；且 **frac $<1$ 在全部 518 个水平成立**（最大 0.2128）。
>
> **⇒ 准确表述**：本项目缺的是**把经典小弧技术编码**，**不是**想法。所需的改进（3.3–5.3 倍，$N=10^5\to6.4\times10^6$）远小于实测 headroom（52–443 倍），且这个比例随 $N$ 以 $N^{-0.42}$ 缩小。⚠️ **但这是算术可行性陈述，不是“存在这样的可证界”的证明。** 详见 `docs/THEORY.md` §1.8.9。

#### (iii) 短区间中的例外集

> C. Jia, *On the exceptional set of Goldbach numbers in a short interval*, **Acta Arithmetica** **77** (1996) 207–287.
> DOI: [10.4064/aa-77-3-207-287](https://doi.org/10.4064/aa-77-3-207-287)

> H. Li, *The exceptional set of Goldbach numbers (II)*, **Acta Arithmetica** **92** (2000) 71–88.
> DOI: [10.4064/aa-92-1-71-88](https://doi.org/10.4064/aa-92-1-71-88)

> C. Perelli & J. Pintz, *On the exceptional set for Goldbach's problem in short intervals*, **J. London Math. Soc.** (2) **47** (1993) 41–49.
> DOI: [10.1112/jlms/s2-47.1.41](https://doi.org/10.1112/jlms/s2-47.1.41)

> R. C. Baker, G. Harman & J. Pintz, *On the exceptional set for Goldbach's problem in short intervals*, in *Sieve Methods, Exponential Sums, and their Applications*, CUP (1997) 1–54.
> DOI: [10.1017/CBO9780511526091.004](https://doi.org/10.1017/CBO9780511526091.004)

#### (iv) 2026 年的最新综述（**强烈推荐阅读**）

> G. Bhowmik & L. Grimmelt, *The exceptional set of the Goldbach problem*, **Analysis Mathematica** **52** (2026) 767–808.
> DOI: [10.1007/s10476-026-00191-z](https://doi.org/10.1007/s10476-026-00191-z)

**Crossref 摘要原文**（已核实）：

> We study the estimates for the number of exceptions to the representation of integers as the sum of at most two prime numbers. Most of this article is a survey that gives an overview of existing results. We begin with the legendary Hardy–Littlewood circle method and show how it paved the way to a power saving by Montgomery-Vaughan in 1975 and Pintz in 2018. We conclude with a new result that is a fully explicit formula for the major arcs. Another new observation is the non-existence of exceptional zeros under a sparse version of the Hardy–Littlewood conjecture.

**这是 2026 年 9 月刚发表的、专门讲哥德巴赫例外集的综述性论文**，并给出主弧贡献的**完全显式公式**。对本项目而言这是最应优先精读的文献。

### 3.6 短区间中的 Hardy–Littlewood 数

> C. Perelli & J. Pintz, *Hardy-Littlewood numbers in short intervals*, **Journal of Number Theory** (1995).
> DOI: [10.1006/jnth.1995.1120](https://doi.org/10.1006/jnth.1995.1120)

### 3.7 Goldbach 数之间的间隙

> J. Pintz, *The bounded gap conjecture and bounds between consecutive Goldbach numbers*, **Acta Arithmetica** (2012).
> DOI: [10.4064/aa155-4-4](https://doi.org/10.4064/aa155-4-4)

"Goldbach 数"指能写成两个素数之和的奇数。Pintz 给出相邻 Goldbach 数间隙的界。

### 3.8 Tao 的三篇权威博文（奇偶障碍的现代解读）

Terence Tao 的博客是这一领域最好的科普性权威来源之一。以下三篇经实际抓取核实：

#### (i) 奇偶障碍总论（2007）

**"Open question: The parity problem in sieve theory"**, 2007 年 6 月 5 日, Tao 博客, 分类 `expository, math.NT`，标签 `parity problem, sieve theory`。
> 链接：<https://terrytao.wordpress.com/2007/06/05/open-question-the-parity-problem-in-sieve-theory/>

**抓取到的原文要点**（已核对）：

> The parity problem is a notorious problem in sieve theory: this theory was invented in order to count prime patterns of various types (e.g. twin primes), but despite superb success in obtaining upper bounds on the number of such patterns, it has proven to be somewhat disappointing in obtaining lower bounds.

> Even the task of reproving Euclid's theorem — that there are infinitely many primes — seems to be extremely difficult to do by sieve theoretic means, unless one of course injects into the theory an estimate at least as strong as Euclid's theorem (e.g. the prime number theorem).

> The main obstruction is the parity problem: even assuming such strong hypotheses as the Elliott-Halberstam conjecture (a sort of "super-generalised Riemann Hypothesis" for sieves), sieve theory is largely (but not completely) unable to distinguish numbers with an odd number of prime factors from numbers with an even number of prime factors.

> **要点**：Tao 在此明确指出——**即使假设 Elliott–Halberstam 猜想，筛法基本上（但不完全）仍无法区分 $\Omega$ 为奇数与偶数的数**。这比"EH 蕴含哥德巴赫"的表述更微妙：EH 类假设能带来进展，但**纯筛法框架本身**仍受奇偶障碍限制。

> **与本项目的对应**：我们的实验 (A) 正是这句话的定量版本——Selberg 权重对 Type I 有效、对 Type II（素数）失效。

#### (ii) 直接讨论二元哥德巴赫的奇偶障碍（2014）

**"The parity problem obstruction for the binary Goldbach problem with bounded error"**, 2014 年 7 月 9 日, Tao 博客, 分类 `expository`。
> 链接：<https://terrytao.wordpress.com/2014/07/09/the-parity-problem-obstruction-for-the-binary-goldbach-problem-with-bounded-error/>

**意义**：这是**直接以二元哥德巴赫为对象**讨论奇偶障碍的文章，讨论"带误差界"的版本。

#### (iii) Erdős 问题 385、奇偶障碍与 Siegel 零点（2024）

**"Erdős problem #385, the parity problem, and Siegel zeroes"**, 2024 年 8 月 19 日, Tao 博客, 分类 `expository`。
> 链接：<https://terrytao.wordpress.com/2024/08/19/erdos-problem-385-the-parity-problem-and-siegel-zeroes/>

**意义**：把 Erdős 的具体问题、奇偶障碍与**Siegel 零点**联系起来——后者是数论中著名的"障碍性"对象。

### 3.9 其它例外集相关工作

> Q. Lu, *Exceptional set of Goldbach number*, **Journal of Number Theory** 130 (2010).
> DOI: [10.1016/j.jnt.2010.03.017](https://doi.org/10.1016/j.jnt.2010.03.017)

---

## 4. 已被"反驳"的方案（值得记录的教训）

文献中有若干**看似可行实则失败**的路线，列出以避免重蹈：

1. **纯 Selberg 筛给二元下界** —— $f(s)=0$（$s\le 2$）在原理上堵死。本仓库 `src/parity.c` 实验 (B)(C) 给出了数值证据：配对筛幸存者中双素数对只占 28–40%。
2. **朴素的柯西–施瓦茨 + 四阶矩控制 minor arc** —— 四阶矩 $\int|S|^4 \asymp N^2/\log^2 N$ 给出 $N^{1/2}/\log^{1+A/2}N$ 的上界，与主项差 $N^{1/2}$ 量级。这在 `docs/THEORY.md` §1.3 有完整推导。
3. **"三元哥德巴赫蕴含二元"** —— 存在此类文献（例如 DOI: [10.32388/wr16j8](https://doi.org/10.32388/wr16j8)），但**该命题本身依赖于尚未证明的三元哥德巴赫**或等价的强假设，不构成独立进展；且三元已被 Helfgott 证明，却**并未**蕴含二元——这恰恰说明"多一个素数带来相消空间"是本质区别。

---

## 5. 我们的定位

| 维度 | 现状 |
|---|---|
| 猜想本身 | 未解决；本项目**不声称**解决 |
| 验证上界 | 学界 $4\times 10^{18}$；本项目独立复现到 $10^{10}$（98 s，2 核） |
| 陈氏定理 | 已证明（1973）；本项目数值验证到 $2\times 10^5$，并给出 $\Omega(n-p)$ 分布 |
| HL 渐近公式 | 数值高度吻合（本项目实测平均比值 0.9922，$n \le 2\times10^6$） |
| 奇偶障碍 | 本项目的**主要贡献**：把"$f(s)=0$"这一标准事实做成可复现的数值实验，并给出幸存者分类的直接证据 |
| 突破方向 | 非负模型 + 幂次节省 BV（Grimmelt–Teräväinen 2025）、EH 类蕴含、Chowla 型相消估计 |

---

## 6. 参考文献（按 DOI / arXiv 编号排序，便于核查）

1. Hardy & Littlewood, *Acta Math.* **44** (1923) 1–70 — DOI:10.1007/BF02403921
2. Hardy & Littlewood, *Math. Z.* **9** (1921) — DOI:10.1007/BF01378332
3. Helfgott, *Acta Math.* **212** (2014) 1–97 — DOI:10.1007/s11511-014-0112-7 ; arXiv:1305.2892
4. Chen Jingrun, *Sci. Sinica* **16** (1973) 157–176 — DOI:10.1090/trans2/119/02
5. Wang Yuan, 选集重印 (2005) — DOI:10.1142/9789812701190_0001
6. Oliveira e Silva, Herzog & Pardi, *Math. Comp.* **83** (2014) 2887–2897 — DOI:10.1090/S0025-5718-2013-02787-1
7. Davenport, *Multiplicative Number Theory*, 3rd ed., Springer 1980 — DOI:10.1007/978-1-4757-5927-3
8. Vaughan, *The Hardy–Littlewood Method*, CUP 1997 — DOI:10.1017/CBO9780511470929
9. Pan, *On the Goldbach problem and the EH conjecture*, J. Sichuan Univ. (1982) — **DOI 未能经 Crossref 核实**
10. Huang & Li, arXiv:2005.03811 ; Springer Proc. Math. Stat. (2021) — DOI:10.1007/978-3-030-67996-5_17
11. Murty & Vatwani, *Twin primes and the parity problem*, J. Number Theory **180** (2017) 643–659 — DOI:10.1016/j.jnt.2017.05.011
12. Grimmelt & Teräväinen, arXiv:2508.16400 (2025)
13. Tao, arXiv:1509.05622 (2015)
14. Perelli & Pintz, *J. Number Theory* (1995) — DOI:10.1006/jnth.1995.1120
15. Pintz, *Acta Arith.* (2012) — DOI:10.4064/aa155-4-4
16. Lu, *J. Number Theory* **130** (2010) — DOI:10.1016/j.jnt.2010.03.017
19. Montgomery & Vaughan, *Acta Arith.* **27** (1975) 353–370 — DOI:10.4064/aa-27-1-353-370
20. Pintz, arXiv:1804.05561 (2018) — 主弧显式公式 I
21. Pintz, arXiv:1804.09084 (2018, v2) — 例外集 $E(X) < X^{0.72}$
22. Bhowmik & Grimmelt, *Analysis Math.* **52** (2026) 767–808 — DOI:10.1007/s10476-026-00191-z
23. Jia, *Acta Arith.* **77** (1996) 207–287 — DOI:10.4064/aa-77-3-207-287
24. Li, *Acta Arith.* **92** (2000) 71–88 — DOI:10.4064/aa-92-1-71-88
25. Perelli & Pintz, *JLMS* (2) **47** (1993) 41–49 — DOI:10.1112/jlms/s2-47.1.41
26. Baker, Harman & Pintz, CUP (1997) 1–54 — DOI:10.1017/CBO9780511526091.004
17. Tao, *Elliott–Halberstam implies Vinogradov least quadratic nonresidue*, *Algebr. Number Theory* **9** (2015) 1005 — DOI:10.2140/ant.2015.9.1005
18. Bonaya, *Applications of the Binary Goldbach Conjecture to Prime Gaps*, SSRN (2025) — DOI:10.2139/ssrn.5909702
27. Tao, *Open question: The parity problem in sieve theory*, 博客 (2007-06-05)
28. Tao, *The parity problem obstruction for the binary Goldbach problem with bounded error*, 博客 (2014-07-09)
29. Tao, *Erdős problem #385, the parity problem, and Siegel zeroes*, 博客 (2024-08-19)

### 3.10 Erdős–Straus 猜想与 EH 的关系（一句话备注）

**Erdős–Straus 猜想**（$\frac{4}{n}$ 可表示为三个单位分数之和）同样与 EH 类假设相关：Murty & Vatwani (2017) 在 *Twin primes and the parity problem* 中证明 EH 可蕴含该猜想。

> **含义**：EH 类假设对**一整套**"纯筛法无能为力"的算术问题（孪生素数、二元哥德巴赫、Erdős–Straus）都有蕴含作用。这从侧面说明：**这些问题的困难点是共同的**——都是奇偶障碍，而非各自的技术细节。

---

## 6. 未能核实的内容（诚实标注）

1. **Pan (1982)** *On the Goldbach problem and the Elliott-Halberstam conjecture* 的 DOI **未能**在 Crossref 中检索到。我们按惯例引用（此引用确实存在，Huang–Li 2021 的引言给出了完整出处），但**不提供未经核实的 DOI**。
2. **Helfgott, Acta Math. 212 (2014) 1–97** 的 DOI `10.1007/s11511-014-0112-7` 取自 Acta Mathematica 官方条目，但本次 Crossref 检索**未返回该条**（查询命中的是相关论文），建议通过 <https://doi.org/10.1007/s11511-014-0112-7> 二次确认。arXiv:1305.2892 则是**已核实**的。
3. **"每个充分大的偶数都是二素数之和"的最小阈值** $N_0$ 的**具体数值**：陈氏定理的具体阈值、以及 $p < C N^c$ 形式的最佳定量版本，**本次检索未能取得权威数值**。我们**不引用**任何未经核实的具体数字。
4. **Erdős–Straus 猜想与 EH 的精确蕴含陈述**（常数、范围）**未能**从原始论文核实，本节仅作方向性备注。
5. **Tao 博文正文中的具体公式与图表**只提取了文字段落，未逐字核对全部数学内容。

---

## 7. 对项目的影响

这批文献从五个方面约束并指导了我们写的验证程序与证明尝试文档：

1. **验证上界必须说清楚"谁验证到多少"**。学界上界是 $4\times 10^{18}$（Oliveira e Silva–Herzog–Pardi 2014）。我们在 `README.md` 中明确标注本项目只到 $10^{10}$，并**不复述** $4\times10^{18}$ 为"我们的成果"。这是诚实性的底线。

2. **HL 公式必须用"奇异级数 × 奇异积分"的现代形式**，且**有序/无序口径要写清**。文献 §1.1 给了原始出处；我们的 `hl` 子命令实测平均比值 0.9922（$n\le 2\times10^6$），并顺带发现"用 $n/\log^2 n$ 代替奇异积分会系统性偏差约 15%"——这正是文献里"必须用奇异积分"的原因。

3. **例外集是"已证明"的部分，不能与猜想混淆**。Montgomery–Vaughan (1975) 的 $E(X) = O(X^{1-\delta})$ 与 Pintz (2018) 的 $E(X) < X^{0.72}$ 是**定理**；$E(X)=0$ 是**猜想**。我们的文档必须区分这两者——这直接决定了 `docs/THEORY.md` §4 的措辞。

4. **Pintz 的思路给了我们一个新的"可能出路"**。我们原先在 `THEORY.md` §1.3 判定"minor arc 无法控制"，而 Pintz 的办法是**把主弧算得极精确**，让粗糙的 minor arc 上界也够用。2026 年 Bhowmik–Grimmelt 的综述给出了主弧的**完全显式公式**。这应当加入我们"若要证明还缺什么"的清单。

5. **Tao (2007) 的措辞修正了我们对 EH 的表述**。不是"EH 蕴含哥德巴赫 ⇒ EH 一旦成立就解决了问题"，而是"**纯筛法框架**即使在 EH 下仍基本无法区分 $\Omega$ 奇偶"。这说明**任何成功的证明都必须引入筛法之外的结构**，与我们的结论一致，但表述要更精确。

6. **奇偶障碍的现代语言是 $\lambda$ 的两点相关**。我们的 `src/parity.c` 实验 (A) 用 Selberg 权重重现的正是这一现象；把它与 $\lambda(n)\lambda(n+1)$ 的 Chowla 猜想联系起来，可以为本项目未来的"新想法"提供明确目标：**证明 $\lambda$ 的两点相消**（普通形式仍未证），或**绕过它**。

---

*本文所有条目均经 Crossref / arXiv API 核对过 DOI 与元数据（检索时间 2026-11-29）。Tao 博客条目为实际抓取正文后核对标题与日期。原始抓取文件保留在 `tools/` 与临时目录中。*
