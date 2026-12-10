"""Harvest per-visit metadata from parquet footers (first exposure of each visit). usage: visitmeta.py out.csv"""
import sys, glob, os, collections, pandas as pd, numpy as np, fsspec, pyarrow.parquet as pq, time
from concurrent.futures import ThreadPoolExecutor
fs = fsspec.filesystem('http')
vis = collections.OrderedDict(); cnt = collections.Counter(); filts = collections.defaultdict(set); nexp = collections.Counter(); sz = collections.Counter()
for f in sorted(glob.glob('lists/L4/*.tsv')):
    for l in open(f):
        k, s = l.rstrip().split('\t'); nm = k.split('/')[-1].split('_')
        cnt[nm[0]] += 1; filts[nm[0]].add(nm[3]); nexp[nm[0]] = max(nexp[nm[0]], int(nm[1])); sz[nm[0]] += int(s)
        if nm[0] not in vis: vis[nm[0]] = k
def meta(item):
    root, k = item
    for a in range(5):
        try:
            with fs.open('https://stpubdata.s3.amazonaws.com/' + k, block_size=1 << 18) as fh:
                pf = pq.ParquetFile(fh); md = {a.decode(): b.decode() for a, b in pf.schema_arrow.metadata.items() if a != b'table_meta_yaml'}
                g = lambda x: md.get('roman.meta.' + x, '')
                return dict(root=root, prog=k.split('/')[2], key=k, nrows=pf.metadata.num_rows, start=g('exposure.start_time'), end=g('exposure.end_time'),
                            exptime=g('exposure.effective_exposure_time'), ma=g('exposure.ma_table_name'), tra=g('pointing.target_ra'), tdec=g('pointing.target_dec'),
                            pa=g('pointing.pa_aperture'), title=g('program.title'), vstart=g('visit.start_time'), vnexp=g('visit.nexposures'), dither=g('visit.dither.primary_name'),
                            vtype=g('visit.type'), defocus=g('visit.wfi_acm_z_defocus_size'), etype=g('exposure.type'), sregion=g('wcsinfo.s_region'), eq=g('exposure.engineering_quality'))
        except Exception as e:
            err = e; time.sleep(2 + 2 * a)
    return dict(root=root, prog=k.split('/')[2], key=k, title='ERR ' + str(err)[:80])
with ThreadPoolExecutor(24) as ex: rows = list(ex.map(meta, vis.items()))
D = pd.DataFrame(rows)
D['ncat'] = D.root.map(cnt); D['filts'] = D.root.map(lambda r: ','.join(sorted(filts[r]))); D['maxexp'] = D.root.map(nexp); D['catGB'] = D.root.map(sz) / 1e9
D.to_csv(sys.argv[1], index=False); print(len(D), (D.title.str.startswith('ERR')).sum())
