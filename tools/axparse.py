#!/usr/bin/env python3
"""Parse arXiv Atom API result files into a compact listing."""
import re, sys, html

def parse(path):
    t = open(path, encoding='utf-8', errors='replace').read()
    ents = re.findall(r'<entry>(.*?)</entry>', t, re.S)
    out = []
    for e in ents:
        def g(tag):
            m = re.search(r'<%s>(.*?)</%s>' % (tag, tag), e, re.S)
            return html.unescape(m.group(1)).strip() if m else ''
        idm = re.search(r'<id>(.*?)</id>', e, re.S)
        idu = idm.group(1).strip() if idm else ''
        aid = re.sub(r'v\d+$', '', idu.split('/abs/')[-1])
        authors = re.findall(r'<name>(.*?)</name>', e, re.S)
        cats = re.findall(r'term="([^"]+)"', e)
        jr = g('arxiv:journal_ref')
        doi = g('arxiv:doi')
        out.append(dict(
            id=aid, title=' '.join(g('title').split()),
            pub=g('published')[:10], upd=g('updated')[:10],
            authors=[html.unescape(a).strip() for a in authors],
            summary=' '.join(g('summary').split()),
            journal_ref=jr, doi=doi,
            cats=[c for c in cats if 'term' not in c],
        ))
    return out

if __name__ == '__main__':
    for path in sys.argv[1:]:
        print('#' * 70)
        print('# FILE:', path)
        for r in parse(path):
            print('-' * 60)
            print('ID      :', r['id'])
            print('TITLE   :', r['title'])
            print('AUTHORS :', ', '.join(r['authors']))
            print('PUB/UPD :', r['pub'], '/', r['upd'])
            if r['journal_ref']: print('JOURNAL :', r['journal_ref'])
            if r['doi']: print('DOI     :', r['doi'])
            print('SUMMARY :', r['summary'])
