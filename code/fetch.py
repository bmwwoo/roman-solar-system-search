#!/usr/bin/env python3
"""usage: fetch.py keylist destdir [nthreads] -- download keys from the public stpubdata bucket, skipping existing files."""
import sys, os, urllib.request, time, shutil
from concurrent.futures import ThreadPoolExecutor
keys = [l.strip() for l in open(sys.argv[1]) if l.strip()]
dest = sys.argv[2]; nt = int(sys.argv[3]) if len(sys.argv) > 3 else 6
os.makedirs(dest, exist_ok=True)
def get(k):
    f = os.path.join(dest, os.path.basename(k))
    if os.path.exists(f) and os.path.getsize(f) > 0: return 0
    for a in range(6):
        try:
            with urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/' + k, timeout=120) as r, open(f + '.part', 'wb') as o:
                shutil.copyfileobj(r, o, 1 << 20)
            os.replace(f + '.part', f); return 1
        except Exception as e:
            err = e; time.sleep(2 + 3 * a)
    print('FAIL', k, err, flush=True); return -1
t = time.time()
with ThreadPoolExecutor(nt) as ex: res = list(ex.map(get, keys))
print('done', len(keys), 'new', res.count(1), 'fail', res.count(-1), 'sec', round(time.time() - t))
