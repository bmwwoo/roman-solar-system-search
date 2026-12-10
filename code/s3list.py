#!/usr/bin/env python3
"""List all keys under a prefix of the public stpubdata bucket. usage: s3list.py prefix out.tsv"""
import sys, re, urllib.request, urllib.parse
prefix, out = sys.argv[1], sys.argv[2]
tok = None; n = 0
with open(out, 'w') as f:
    while True:
        q = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
        if tok: q['continuation-token'] = tok
        x = urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?' + urllib.parse.urlencode(q), timeout=120).read().decode()
        for m in re.finditer(r'<Contents><Key>(.*?)</Key><LastModified>(.*?)</LastModified>.*?<Size>(\d+)</Size>', x):
            f.write('\t'.join(m.groups()) + '\n'); n += 1
        t = re.search(r'<NextContinuationToken>(.*?)</NextContinuationToken>', x)
        if not t: break
        tok = t.group(1)
print(prefix, n)
