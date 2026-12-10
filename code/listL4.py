#!/usr/bin/env python3
"""List exposure-level L4 keys (catalog + segm) for all programs in parallel -> lists/L4/<prog>.tsv"""
import re, urllib.request, urllib.parse, os, sys, time
from concurrent.futures import ThreadPoolExecutor
progs = sys.argv[1:]
def lst(p):
    out = f'lists/L4/{p}.tsv'
    if os.path.exists(out): return p, -1
    prefix = f'roman/public/{p}/L4/r0{p}0'; tok = None; n = 0
    with open(out + '.part', 'w') as f:
        while True:
            q = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
            if tok: q['continuation-token'] = tok
            for a in range(8):
                try:
                    x = urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?' + urllib.parse.urlencode(q), timeout=120).read().decode(); break
                except Exception as e: time.sleep(3 * (a + 1))
            for m in re.finditer(r'<Contents><Key>(.*?)</Key><LastModified>(.*?)</LastModified>.*?<Size>(\d+)</Size>', x):
                if m.group(1).endswith('_cat.parquet'): f.write(m.group(1) + '\t' + m.group(3) + '\n'); n += 1
            t = re.search(r'<NextContinuationToken>(.*?)</NextContinuationToken>', x)
            if not t: break
            tok = t.group(1)
    os.replace(out + '.part', out); return p, n
with ThreadPoolExecutor(12) as ex:
    for p, n in ex.map(lst, progs): print(p, n, flush=True)
print('ALLDONE')
