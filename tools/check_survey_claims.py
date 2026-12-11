#!/usr/bin/env python3
"""
tools/check_survey_claims.py — 核实 docs/DEPTH_SURVEY.md / _SUMMARY.md 里每一个**数字与定理陈述**
确实出现在对应的 arXiv 摘要里。

为什么需要这个：
  本项目反复栽在"凭记忆写数字"上（见 MEMORY.md「先测量，再写结论」）。
  文献综述尤其危险：一句"某论文证明了 X"如果记错一个常数，整篇综述就不可信。
  本脚本把文档里的每个引用性断言变成**可机器核对**的字符串匹配。

做法：
  1. 拉取 arXiv 摘要（或用 --cache 离线）。
  2. 两边都做 LaTeX → ASCII 的**正规化**，再**分词**成算子/数字/标识符序列。
  3. 断言的 token 序列必须是摘要 token 序列的**连续子序列**。
     （分词而非裸字符串匹配：避免 `$`、`\frac`、`\leq` 之类排版差异造成假失败。）

用法:
    python3 tools/check_survey_claims.py                              # 联网核实
    python3 tools/check_survey_claims.py --cache /tmp/cache25.json     # 离线
"""

import argparse
import json
import os
import re
import sys
import time
import unicodedata
import urllib.request
import xml.etree.ElementTree as ET

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NS = {"a": "http://www.w3.org/2005/Atom"}


# ---------------------------------------------------------------- LaTeX → ASCII
_LATEX_WORDS = {
    "\\ll": "<", "\\gg": ">", "\\leq": "<=", "\\geq": ">=",
    "\\le": "<=", "\\ge": ">=", "\\approx": "~", "\\sim": "~",
    "\\cdot": "*", "\\times": "x", "\\equiv": "=",
    "\\to": "->", "\\ldots": "...", "\\cdots": "...", "\\in": " in ",
    "\\epsilon": "eps", "\\varepsilon": "eps", "\\log": " log ",
    "\\exp": " exp ", "\\lfloor": " ", "\\rfloor": " ",
    "\\lceil": " ", "\\rceil": " ", "\\deg": " deg ",
    "\\quad": " ", "\\qquad": " ", "\\, ": " ", "\\;": " ",
    "\\Re": " ", "\\operatorname": "",
    "\\pmod": " pmod ", "\\bmod": " mod ",
}
# 注意：\\pm 不能进 _LATEX_WORDS —— 它是 \\pmod 的前缀，会把 "pmod" 切成 "+-mod"。
# 同理 \\le 会吃掉 \\left，\\ge 会吃掉 \\geq。因此这些必须**按词边界**处理。
_LATEX_BOUNDED = [
    ("\\pm", "+-"), ("\\le", "<="), ("\\ge", ">="),
]
_UNICODE = [
    ("\u03b8", "theta"), ("\u03bb", "lambda"), ("\u03b7", "eta"),
    ("\u2264", "<="), ("\u2265", ">="), ("\u226a", "<"), ("\u226b", ">"),
    ("\u2248", "~"), ("\u2229", " INTERSECT "), ("\u222a", " UNION "),
    ("\u2260", "!="), ("\u00b0", "^"), ("\u2113", " P "), ("\u211d", " R "),
    ("\u2124", " Z "), ("\u00d7", "x"), ("\u2212", "-"), ("\u00b9", "1"),
    ("\u03c0", "pi"), ("\u03b5", "eps"), ("\u03c3", "sigma"), ("\u03b1", "alpha"),
]


def strip_accents(s):
    """Cramér -> Cramer；两侧统一（arXiv 给 Unicode é，LaTeX 源给 \\'{e}）。"""
    s = unicodedata.normalize("NFKD", s)
    return "".join(c for c in s if not unicodedata.combining(c))


def latex_to_plain(s):
    if not s:
        return ""
    s = strip_accents(s)
    s = s.replace("$", " ")
    s = re.sub(r"\\\[|\\\]|\\\(|\\\)", " ", s)
    # 重音：Cram\'{e}r → Cramer
    s = re.sub(r"\\'\{?([A-Za-z])\}?", r"\1", s)
    s = s.replace("\\Rea", "rea").replace("\\Re", "re")
    # \frac / \sqrt / \mathbb …：innermost-first，反复直到收敛
    for _ in range(8):
        new = re.sub(r"\\frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}", r"(\1)/(\2)", s)
        if new == s:
            break
        s = new
    for _ in range(8):
        new = re.sub(r"\\(?:sqrt|mathbb|mathcal|mathrm|text|mathbf|operatorname)\s*\{([^{}]*)\}",
                     r"\1", s)
        if new == s:
            break
        s = new
    s = s.replace("\\{", "(").replace("\\}", ")")
    s = re.sub(r"\\(left|right)", "", s)
    for a, b in _LATEX_WORDS.items():
        s = s.replace(a, b)
    # 按词边界替换（\\pm / \\le / \\ge），避免切断 \\pmod / \\left / \\geq
    for a, b in _LATEX_BOUNDED:
        s = re.sub(re.escape(a) + r"(?![A-Za-z])", b, s)
    s = re.sub(r"\\[A-Za-z]+", " ", s)
    # LaTeX 的 en-dash "--" → 单连字符（Bombieri--Friedlander → Bombieri-Friedlander）
    s = s.replace("--", "-")
    for a, b in _UNICODE:
        s = s.replace(a, b)
    # 上下标：统一成 ^(...) / _(...) 形式
    # 上下标：先把未加括号的小数指数补上括号（X^0.72 → X^{0.72}），再统一成 ^(...) / _(...) 形式
    s = re.sub(r"([A-Za-z0-9\)])\^\s*(\d+\.\d+)", r"\1^{\2}", s)
    s = re.sub(r"([A-Za-z0-9\)])\^\s*\{([^{}]*)\}", r"\1^(\2)", s)
    s = re.sub(r"([A-Za-z0-9\)])\_\s*\{([^{}]*)\}", r"\1_(\2)", s)
    s = re.sub(r"([A-Za-z0-9\)])\^\s*([A-Za-z0-9]+)", r"\1^(\2)", s)
    s = re.sub(r"([A-Za-z0-9\)])\_\s*([A-Za-z0-9]+)", r"\1_(\2)", s)
    return s


def tokens(s):
    """切分成 (算子/数字/标识符) 序列；所有空白被丢弃。"""
    s = latex_to_plain(s).lower()
    s = s.replace("\\", " ")
    return re.findall(r"[a-z]+|\d+(?:\.\d+)?|\S", s)


def contains_seq(hay_toks, needle_toks):
    """needle_toks 是否是 hay_toks 的连续子序列。"""
    n, m = len(needle_toks), len(hay_toks)
    if n == 0:
        return True
    if n > m:
        return False
    for i in range(m - n + 1):
        if hay_toks[i:i + n] == needle_toks:
            return True
    return False


# ---------------------------------------------------------------- 断言表
# (arXiv id, 必须出现在摘要中的片段, 说明)
CLAIMS = [
    # --- Lichtman 2023: 2309.08522 ---
    ("2309.08522", "level of distribution 66/107 ~ 0.617", "分布水平 66/107 ≈ 0.617"),
    ("2309.08522", "triply well-factorable weights", "三重 well-factorable 权重"),
    ("2309.08522", "prior record level 3/5=0.60 of maynard", "此前记录 3/5=0.60（Maynard）"),
    ("2309.08522", "5/8=0.625, assuming selberg's eigenvalue conjecture", "5/8 条件于 Selberg 特征值猜想"),
    ("2309.08522", "first use of a level of distribution beyond the square-root barrier",
     "Goldbach 首次使用超出平方根屏障的分布水平"),
    ("2309.08522", "greatest improvement on the problem since bombieri-davenport from 1966",
     "自 BD(1966) 以来最大改进"),
    # --- Lichtman 2021: 2109.02851 ---
    ("2109.02851", "equidistribute primes up to size x in arithmetic progressions to moduli up to x^{10/17}",
     "线性筛改造：x^{10/17}"),
    ("2109.02851", "surpasses the level of distribution x^{4/7}", "超越 BFI 的 x^{4/7}"),
    ("2109.02851", "recently extended to x^{7/12} by maynard", "Maynard 的 x^{7/12}"),
    # --- Akeno 2026: 2606.29559 ---
    ("2606.29559", "has level of distribution 1/6", "Goldbach 素数集分布水平 1/6"),
    ("2606.29559", "using the switching principle", "使用切换原理"),
    ("2606.29559", "p_1-p_2+1 has at most four prime factors", "p1-p2+1 至多 4 个素因子"),
    ("2606.29559", "almost all positive even integers", "几乎所有偶数"),
    # --- Akeno 2025: 2508.02769 ---
    ("2508.02769", "at most 0.765... times the average gap", "0.765… 倍平均间隙"),
    ("2508.02769", "a straightforward application of the Maynard-Tao method is insufficient to improve this bound",
     "Maynard–Tao 直接套用不足以改进"),
    # --- Pintz-Althofer 2026: 2610.15559 ---
    ("2610.15559", "E(X)<_\\varepsilon X^{7/12+\\varepsilon}", "例外集指数 7/12"),
    ("2610.15559", "common fixed zero-free half-plane rea s>theta_(0), with theta_(0)<1", "公共零-free 半平面"),
    ("2610.15559", "where 1/2 <= theta <= 2/3", "theta ∈ [1/2, 2/3]"),
    ("2610.15559", "g(theta) = \\frac{theta(5-4theta)}{2(2-theta)}", "g(theta) 公式"),
    ("2610.15559", "every fixed theta<2/3 gives an exponent strictly below 7/12", "每个固定 theta<2/3 严格低于 7/12"),
    ("2610.15559", "uniform 7/8 theorem reported in the OpenAI mathematics release", "7/8 定理"),
    ("2610.15559", "explicit formula for the major arcs", "Pintz 主弧显式公式"),
    # --- Bhowmik-Grimmelt 2026: 2607.27282 ---
    ("2607.27282", "fully explicit formula for the major arcs", "主弧完全显式公式"),
    ("2607.27282", "non-existence of exceptional zeros", "例外零点不存在性"),
    ("2607.27282", "a survey that gives an overview of existing results", "综述性质"),
    # --- Grimmelt-Teravainen 2025: 2508.16400 ---
    ("2508.16400", "non-negative model for the Chen primes", "Chen 素数的非负模型"),
    ("2508.16400", "power-saving variant of the Bombieri-Vinogradov theorem", "幂次省 BV 变体"),
    ("2508.16400", "Cram\\'{e}r model (rough numbers) with a sifting parameter of power size",
     "Cramér 模型 + 幂大小筛参数"),    ("2508.16400", "all natural numbers n \\equiv 4 pmod 6 are the sum of two Chen primes", "n≡4 mod 6 全部可表"),
    # --- Grimmelt-Teravainen 2022: 2207.08805 ---
    ("2207.08805", "generalisation of the circle method arguments of Montgomery and Vaughan that incorporates sieve weights",
     "带筛权重的圆法推广"),
    ("2207.08805", "new transference principle like approach for sieves", "transference principle"),
    ("2207.08805", "level of distribution estimates of Bombieri-Friedlander-Iwaniec and Maynard",
     "BFI + Maynard 分布水平"),
    ("2207.08805", "ideas of Drappeau to produce power savings", "Drappeau 幂次省"),
    # --- Li 2024: 2405.05727 ---
    ("2405.05727", "1.9728", "D_{1,2} 下界常数 1.9728"),
    ("2405.05727", "Chen's switching principle", "切换原理"),
    ("2405.05727", "new distribution levels proved by Lichtman and Pascadi", "Lichtman–Pascadi 分布水平"),
    ("2405.05727", "Chen's double sieve and Harman's sieve", "Chen 双筛 + Harman 筛"),
    # --- Mangerel ---
    ("2412.17199", "Assuming the Generalised Riemann Hypothesis for Dirichlet L-functions (GRH)", "GRH 条件"),
    ("2412.17199", "a+b = N and lambda(a) = lambda(b) = -1", "Liouville 版 Goldbach 结论"),
    ("2412.17199", "Pierce expansion of rational numbers n/N", "Pierce 展开"),
    ("2412.17199", "N e^{-C(\\log\\log N)^{6}}", "符号模式频率下界"),
    ("2404.12117", "lambda(n) lambda(N-n) | < N-1", "卷积和界 < N−1"),
    ("2404.12117", "question posed at the 2018 AIM workshop on Sarnak's conjecture", "Sarnak 猜想问题"),
    # --- Helfgott ---
    ("math/0501177", "irreducible homogeneous polynomial of degree 3", "不可约三次齐次型"),
    ("math/0501177", "has an even number of prime factors as often as an odd number", "奇偶各半"),
    ("math/0408142", "reducible homoegeneous polynomial of degree 3", "可约三次齐次型"),
    ("math/0408142", "has an even number of prime factors as often as an odd number", "奇偶各半"),
    # --- Polymath 2014: 1407.4897 ---
    ("1407.4897", "H_1 \\leq 246 unconditionally", "无条件 H_1 ≤ 246"),
    ("1407.4897", "H_1 \\leq 6 under the assumption of the generalized Elliott-Halberstam conjecture",
     "GEH 下 H_1 ≤ 6"),
    ("1407.4897", "H_m \\ll m e^{(4-\\frac{24}{181})m}", "Polymath 的 H_m 界"),
    ("1407.4897", "best possible that one can obtain from purely sieve-theoretic considerations",
     "★纯筛理论极限的明确陈述"),
    # --- 基石 ---
    ("math/9811185", "infinitely many primes of the form a^2 + b^4", "FI 多项式筛（a^2+b^4）"),
    ("math/9811185", "asymptotic formula", "FI 渐近公式"),
    ("math/9811186", "breaks the well-known parity problem", "★渐近筛**打破**奇偶障碍"),
    ("math/9811186", "detect primes in thin, interesting integer sequences", "在稀疏序列中检测素数"),
    # --- 基石 2 ---
    ("1804.09084", "E(X) < X^{0.72}", "例外集 X^0.72"),
    ("1804.09084", "explicit formula for the contribution of the major arcs", "主弧显式公式"),
]


def fetch(ids):
    out = {}
    for i in range(0, len(ids), 20):
        batch = ids[i:i + 20]
        url = "https://export.arxiv.org/api/query?id_list=%s&max_results=100" % ",".join(batch)
        data = None
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, timeout=90) as r:
                    data = r.read()
                break
            except Exception as e:                                   # noqa: BLE001
                sys.stderr.write("retry %d: %s\n" % (attempt, e))
                time.sleep(8)
        if data is None:
            continue
        root = ET.fromstring(data)
        for e in root.findall("a:entry", NS):
            base = e.find("a:id", NS).text.rsplit("/abs/", 1)[-1].split("v")[0]
            out[base] = {
                "title": " ".join((e.find("a:title", NS).text or "").split()),
                "abstract": " ".join((e.find("a:summary", NS).text or "").split()),
                "published": e.find("a:published", NS).text[:10],
            }
        time.sleep(4)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", help="离线缓存 JSON")
    args = ap.parse_args()

    if args.cache:
        with open(args.cache, encoding="utf-8") as f:
            raw = json.load(f)
        recs = {k: {"title": v.get("title", ""), "abstract": v.get("abstract", ""),
                    "published": v.get("published", "")} for k, v in raw.items()}
    else:
        recs = fetch(sorted({c[0] for c in CLAIMS}))

    fails = []
    for aid, frag, desc in CLAIMS:
        r = recs.get(aid)
        if r is None:
            fails.append((aid, desc, frag, "ID 未解析"))
            print("FAIL  %-14s %-50s  ID 未解析" % (aid, desc))
            continue
        ok = contains_seq(tokens(r["abstract"]), tokens(frag))
        print("%s  %-14s %s" % ("OK  " if ok else "FAIL", aid, desc))
        if not ok:
            fails.append((aid, desc, frag, "片段未匹配"))

    print("\n%d 条断言，%d 条失败" % (len(CLAIMS), len(fails)))
    if fails:
        print("\n失败明细：")
        for aid, desc, frag, why in fails:
            print("  %s | %s | %s | needle=%r" % (aid, desc, why, frag))
            r = recs.get(aid)
            if r:
                print("    hay=%r" % latex_to_plain(r["abstract"])[:500])
        return 1
    print("ALL CLAIMS VERIFIED AGAINST arXiv ABSTRACTS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
