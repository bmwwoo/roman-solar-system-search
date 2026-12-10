"""Partial reader for Roman L2 cal ASDF files in the public bucket: fetch only the `data` and `dq` blocks via HTTP range."""
import struct, re, urllib.request, time, numpy as np, lz4.block
BASE = 'https://stpubdata.s3.amazonaws.com/'
def _get(key, rng, tries=6):
    for a in range(tries):
        try:
            req = urllib.request.Request(BASE + key, headers={'Range': 'bytes=' + rng})
            with urllib.request.urlopen(req, timeout=300) as r: return r.read()
        except Exception as e:
            err = e; time.sleep(2 + 3 * a)
    raise err
def _block(buf, off, dtype, shape):
    assert buf[off:off + 4] == b'\xd3BLK', buf[off:off + 8]
    hs = struct.unpack('>H', buf[off + 4:off + 6])[0]
    flags, comp, alloc, used, dsize = struct.unpack('>I4sQQQ', buf[off + 6:off + 38])
    p = off + 6 + hs; raw = buf[p:p + used]; comp = comp.rstrip(b'\0')
    if comp == b'':
        out = raw
    elif comp == b'lz4':
        parts = []; q = 0
        while q < len(raw):
            n = struct.unpack('>I', raw[q:q + 4])[0]; parts.append(lz4.block.decompress(raw[q + 4:q + 4 + n])); q += 4 + n
        out = b''.join(parts)
    else: raise ValueError(comp)
    return np.frombuffer(out, dtype=dtype).reshape(shape)
def read_cal(key, want_dq=True):
    """returns data (float32, DN/s), dq (uint32)"""
    tail = _get(key, '-1200').decode('latin1')
    idx = [int(v) for v in re.findall(r'\n- (\d+)', tail[tail.rfind('#ASDF BLOCK INDEX'):])]
    # block order (0-based sources): data=9, dq=10, dq2=11
    lo, hi = idx[9], idx[11] if want_dq else idx[10]
    buf = _get(key, f'{lo}-{hi - 1}')
    data = _block(buf, 0, '<f4', (4088, 4088))
    dq = _block(buf, idx[10] - lo, '<u4', (4088, 4088)) if want_dq else None
    return data, dq
def calkey(root, exp, det, filt, prog=None):
    prog = prog or str(int(root[1:6]))
    return f'roman/public/{prog}/L2/{root}_{exp:04d}_wfi{det:02d}_{filt}_cal.asdf'
