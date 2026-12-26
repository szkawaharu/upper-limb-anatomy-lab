"""Exact position payload for charts with independently analytic fixed anchors.

The payload contains only free vertex components in source-index order. It is
not a lossless representation of the original full frame: pinned values are
intentionally omitted because the renderer evaluates them analytically. The free
components, including signed zero, retain their exact little-endian Float32 bits.
"""
from __future__ import annotations
import gzip
import hashlib
import numpy as np

def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def free_components(classes: np.ndarray) -> np.ndarray:
    c = np.asarray(classes)
    if c.ndim != 1 or c.dtype.kind not in 'ui' or np.any(c < 0):
        raise ValueError('classes must be one-dimensional nonnegative integers')
    ids = np.flatnonzero(np.repeat(c == 0, 3)).astype('<u4')
    if not len(ids):
        raise ValueError('no free vertices')
    return ids

def _zigzag(a: np.ndarray) -> np.ndarray:
    return (a << 1) ^ (a.view('<i4') >> 31).astype('<u4')

def _unzigzag(a: np.ndarray) -> np.ndarray:
    return (a >> 1) ^ (-(a & np.uint32(1)))

def _pack(q: np.ndarray, encoding: str) -> bytes:
    d = q.copy()
    if encoding == 'xor-shuffle-gzip':
        d[1:] ^= d[:-1]
    elif encoding == 'delta-spatial-shuffle-gzip':
        d[1:] = _zigzag(q[1:] - q[:-1])
        first = q[0].reshape(-1, 3)
        d[0].reshape(-1, 3)[1:] = _zigzag(first[1:] - first[:-1])
    else:
        raise ValueError('unsupported encoding')
    return gzip.compress(d.view('u1').reshape(-1, 4).T.copy().tobytes(), compresslevel=4, mtime=0)

def encode(full: np.ndarray, classes: np.ndarray, encoding: str = 'xor-shuffle-gzip') -> tuple[bytes, dict]:
    if full.ndim != 2 or full.shape[0] == 0 or full.shape[1] != 3*len(classes) or full.dtype != np.dtype('<f4'):
        raise ValueError('expected nonempty Float32 frames in source order')
    ids = free_components(classes)
    q = np.ascontiguousarray(full.view('<u4')[:, ids])
    raw = q.tobytes()
    if encoding == 'auto':
        options = [(name, _pack(q, name)) for name in ('xor-shuffle-gzip', 'delta-spatial-shuffle-gzip')]
        encoding, packed = min(options, key=lambda item: len(item[1]))
    else:
        packed = _pack(q, encoding)
    return packed, dict(count=len(q), freeStride=len(ids), rawBytes=len(raw), rawSHA=sha(raw), bytes=len(packed), sha=sha(packed), freeSelectionSHA=sha(ids.tobytes()), sourceFullRawSHA=sha(full.tobytes()), encoding=encoding)

def decode(packed: bytes, meta: dict, classes: np.ndarray) -> np.ndarray:
    ids = free_components(classes)
    n, stride = meta['count'], meta['freeStride']
    if meta['encoding'] not in ('xor-shuffle-gzip', 'delta-spatial-shuffle-gzip') or not isinstance(n, int) or n <= 0 or stride != len(ids) or meta['freeSelectionSHA'] != sha(ids.tobytes()):
        raise ValueError('layout or fixed-anchor classes mismatch')
    if len(packed) != meta['bytes'] or sha(packed) != meta['sha']:
        raise ValueError('packed integrity')
    if meta['rawBytes'] != n*stride*4:
        raise ValueError('raw layout')
    # Bounded read protects preallocation on malformed compressed data.
    import io
    with gzip.GzipFile(fileobj=io.BytesIO(packed)) as z:
        shuffled = z.read(meta['rawBytes']+1)
    if len(shuffled) != meta['rawBytes']:
        raise ValueError('raw length')
    q = np.frombuffer(shuffled,'u1').reshape(4,-1).T.copy().view('<u4').reshape(n,stride)
    if meta['encoding'] == 'xor-shuffle-gzip':
        for i in range(1,n):
            q[i] ^= q[i-1]
    else:
        first = q[0].reshape(-1, 3)
        first[1:] = _unzigzag(first[1:])
        np.cumsum(first, axis=0, dtype='<u4', out=first)
        q[1:] = _unzigzag(q[1:])
        np.cumsum(q, axis=0, dtype='<u4', out=q)
    if sha(q.tobytes()) != meta['rawSHA']:
        raise ValueError('decoded integrity')
    return q.view('<f4')
