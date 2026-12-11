#!/usr/bin/env python3
"""
tools/verify_literature.py — 核实 docs/DEPTH_SURVEY.md 引用的全部 arXiv 文献。

设计原则（与本项目其它工具一致）：
  1. 元数据**直接**取自 arXiv API 响应，不做人工转写 —— 转写就是编造的机会。
  2. 任何缺失条���都**显式**列出，绝不静默丢弃。
  3. 输出是可 diff 的 markdown，任何数字都能回溯到一次 API 调用。

用法:
    python3 tools/verify_literature.py                 # 拉取 + 写 docs/DEPTH_SURVEY_ARXIV_VERIFIED.md
    python3 tools/verify_literature.py --ids-only      # 只打印 arXiv ID 清单
    python3 tools/verify_literature.py --check FILE    # 校验 FILE 中的 ID 是否都真实存在

API: https://export.arxiv.org/api/query?id_list=...
注意: arXiv API 有速率限制，批量查询时每批间隔 sleep。
"""

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

NS = {
    "a": "http://www.w3.org/2005/Atom",
    "arxiv": "http://arxiv.org/schemas/atom",
}
API = "https://export.arxiv.org/api/query"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "docs", "DEPTH_SURVEY_ARXIV_VERIFIED.md")
BATCH = 25
SLEEP = 3.0


def fetch(ids):
    """按批拉取 arXiv 元数据。返回 {base_id: record}。"""
    out = {}
    for i in range(0, len(ids), BATCH):
        batch = ids[i:i + BATCH]
        url = "%s?id_list=%s&max_results=100" % (API, ",".join(batch))
        data = None
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, timeout=60) as r:
                    data = r.read()
                break
            except Exception as e:                      # noqa: BLE001
                sys.stderr.write("retry %d (%s): %s\n" % (attempt, e, url))
                time.sleep(8)
        if data is None:
            sys.stderr.write("FAILED batch at %d\n" % i)
            continue
        try:
            root = ET.fromstring(data)
        except ET.ParseError as e:
            sys.stderr.write("XML parse error in batch %d: %s\n" % (i, e))
            continue
        for e in root.findall("a:entry", NS):
            aid_full = e.find("a:id", NS).text.rsplit("/abs/", 1)[-1]
            base = aid_full.split("v")[0]
            doi = e.find("arxiv:doi", NS)
            jref = e.find("arxiv:journal_ref", NS)
            out[base] = {
                "versioned_id": aid_full,
                "title": " ".join((e.find("a:title", NS).text or "").split()),
                "authors": [a.find("a:name", NS).text for a in e.findall("a:author", NS)],
                "published": e.find("a:published", NS).text,
                "updated": e.find("a:updated", NS).text,
                "doi": doi.text if doi is not None else None,
                "journal_ref": jref.text if jref is not None else None,
                "categories": [c.get("term") for c in e.findall("a:category", NS)],
                "abstract": " ".join((e.find("a:summary", NS).text or "").split()),
                "abs_url": "https://arxiv.org/abs/" + base,
            }
        sys.stderr.write("batch %d/%d -> %d records\n" % (i, len(ids), len(out)))
        time.sleep(SLEEP)
    return out


def parse_ids(text):
    """从任意文本里抽出 arXiv ID（支持 2401.12345 与 math/0305435 两种形式）。"""
    import re
    ids = set(re.findall(r"\b(\d{4}\.\d{4,5})\b", text))
    ids |= set(re.findall(r"\b((?:math|cond-mat|cs|quant-ph|hep-th)/[0-9]{7})\b", text))
    return sorted(ids)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids-only", action="store_true")
    ap.add_argument("--check", metavar="FILE", help="校验 FILE 中引用的 arXiv ID")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    if args.check:
        with open(args.check, encoding="utf-8") as f:
            src = f.read()
        ids = parse_ids(src)
        recs = fetch(ids)
        missing = [i for i in ids if i not in recs]
        print("referenced: %d   resolved: %d   missing: %d" % (len(ids), len(recs), len(missing)))
        if missing:
            print("MISSING:")
            for m in missing:
                print("  -", m)
            return 1
        print("ALL RESOLVED")
        return 0

    # 主表来源：本综述正文引用的 arXiv ID（硬编码 = 综述快照）
    ids = [
        "2309.08522", "2109.02851", "2606.29559", "2508.02769",
        "2610.15559", "2607.27282", "1804.09084", "2508.16400",
        "2207.08805", "2404.12117", "2412.17199", "2405.05727",
        "0705.1652", "0709.3764", "2409.19634", "2607.05707",
        "1407.4897", "math/9811186", "math/0305435", "math/0408142",
        "math/0501177", "2409.08968", "0803.2636", "2003.03661",
        "1903.01371", "0705.1652",
    ]
    # 加上 2026-12-05 那次崩溃的子代理收集到的全量（已在本轮全部重新核实）
    extra = os.path.join(REPO, "docs", "DEPTH_SURVEY_ARXIV_IDS.txt")
    if os.path.exists(extra):
        with open(extra, encoding="utf-8") as f:
            ids += [l.strip() for l in f if l.strip() and not l.startswith("#")]
    ids = sorted(set(ids))

    if args.ids_only:
        for i in ids:
            print(i)
        return 0

    recs = fetch(ids)
    missing = [i for i in ids if i not in recs]

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("# DEPTH_SURVEY 引用的 arXiv 文献 —— 全量核实清单\n\n")
        f.write("> 由 `tools/verify_literature.py` 生成。每条记录的字段**直接**取自 arXiv API 响应。\n")
        f.write("> 生成时间：%s\n\n" % time.strftime("%Y-%m-%d %H:%M:%S %Z"))
        f.write("- 请求条目数：**%d**\n" % len(ids))
        f.write("- 成功解析：**%d**\n" % len(recs))
        f.write("- **缺失：%d**\n\n" % len(missing))
        if missing:
            f.write("## 缺失条目（需人工处理）\n\n")
            for m in missing:
                f.write("- `%s`\n" % m)
            f.write("\n")
        f.write("---\n\n")
        f.write("| arXiv ID | 首次提交 | 标题 | 作者 | DOI | Journal ref |\n")
        f.write("|---|---|---|---|---|---|\n")
        for k in sorted(recs, key=lambda x: recs[x]["published"], reverse=True):
            v = recs[k]
            au = ", ".join(v["authors"][:3]) + (" et al." if len(v["authors"]) > 3 else "")
            f.write("| [`%s`](%s) | %s | %s | %s | %s | %s |\n" % (
                k, v["abs_url"], v["published"][:10], v["title"].replace("|", "\\|"),
                au.replace("|", "\\|"), v["doi"] or "—", (v["journal_ref"] or "—").replace("|", "\\|")))
        f.write("\n---\n\n## 摘要\n\n")
        for k in sorted(recs, key=lambda x: recs[x]["published"], reverse=True):
            v = recs[k]
            f.write("### `%s` — %s\n\n" % (k, v["title"]))
            f.write("- **版本**：%s（首次提交 %s）\n" % (v["versioned_id"], v["published"][:10]))
            f.write("- **作者**：%s\n" % ", ".join(v["authors"]))
            if v["doi"]:
                f.write("- **DOI**：<https://doi.org/%s>\n" % v["doi"])
            if v["journal_ref"]:
                f.write("- **Journal ref**：%s\n" % v["journal_ref"])
            f.write("- **分类**：%s\n" % ", ".join(v["categories"]))
            f.write("- **摘要**：%s\n\n" % v["abstract"])
    print("wrote %s" % args.out)
    print("requested=%d resolved=%d missing=%d" % (len(ids), len(recs), len(missing)))
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
