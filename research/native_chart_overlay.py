"""Lossless, integrity-checked sparse overlay for a float32 native pose chart.

The parent and candidate have identical topology and shape (poses, vertices,
xyz). Only vertex slots whose bits change are transmitted. A block stores
the first per-component modular signed ULP difference from the parent,
then temporal differences as int16 when representable, otherwise int32.
No geometric approximation or alteration of original fixed attachments.
Use independently validated chart data; this is a byte codec, not a
geometry, clinical, or device acceptance test.
"""
from __future__ import annotations
import gzip
import hashlib
from typing import Mapping
import numpy as np


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _chart(a: np.ndarray) -> np.ndarray:
    if a.dtype != np.dtype("<f4") or a.ndim != 3 or a.shape[2] != 3 or not a.size:
        raise ValueError("expected nonempty little-endian float32 pose chart")
    if not np.isfinite(a).all():
        raise ValueError("nonfinite chart")
    return np.ascontiguousarray(a)


def encode(parent: np.ndarray, candidate: np.ndarray, fixed: np.ndarray,
           block_size: int = 16) -> tuple[dict, dict[str, bytes]]:
    p, q = _chart(parent), _chart(candidate)
    if p.shape != q.shape or fixed.dtype != np.bool_ or fixed.shape != (p.shape[1],):
        raise ValueError("shape or fixed mask")
    if not isinstance(block_size, int) or not 1 <= block_size <= 256:
        raise ValueError("block size")
    a, b = p.view("<u4"), q.view("<u4")
    if not np.array_equal(a[:, fixed], b[:, fixed]):
        raise ValueError("fixed attachment changed")
    if not np.array_equal(a[[0, -1]], b[[0, -1]]):
        raise ValueError("endpoint changed")
    active = np.flatnonzero(np.any(a != b, axis=(0, 2)))
    # Subtraction is modular uint32, so any finite IEEE-754 bit pattern is safe.
    delta = (b[:, active] - a[:, active]).view("<i4")
    blocks, files = [], {}
    for start in range(0, len(p), block_size):
        d = np.ascontiguousarray(delta[start:start+block_size])
        first = d[0].astype("<i4", copy=False).tobytes()
        temporal = np.subtract(d[1:].view("<u4"), d[:-1].view("<u4")).view("<i4")
        short = not temporal.size or (int(temporal.min()) >= -32768 and int(temporal.max()) <= 32767)
        width = 2 if short else 4
        raw = first + temporal.astype("<i2" if short else "<i4").tobytes()
        packed = gzip.compress(raw, compresslevel=4, mtime=0)
        file = f"block-{start}.gz"
        files[file] = packed
        blocks.append(dict(file=file, start=start, count=len(d), width=width,
                           bytes=len(packed), sha=_sha(packed), rawBytes=len(raw),
                           rawSHA=_sha(raw)))
    plate = dict(version=1, shape=list(p.shape), active=active.tolist(),
                 parentSHA=_sha(p.tobytes()), candidateSHA=_sha(q.tobytes()),
                 fixedSHA=_sha(np.ascontiguousarray(fixed, dtype=np.uint8).tobytes()),
                 blocks=blocks)
    return plate, files


def decode(parent: np.ndarray, fixed: np.ndarray, manifest: Mapping,
           files: Mapping[str, bytes]) -> np.ndarray:
    p = _chart(parent)
    m = manifest
    if m.get("version") != 1 or m.get("shape") != list(p.shape):
        raise ValueError("manifest shape/version")
    if fixed.dtype != np.bool_ or fixed.shape != (p.shape[1],):
        raise ValueError("fixed mask")
    if m.get("parentSHA") != _sha(p.tobytes()) or m.get("fixedSHA") != _sha(np.ascontiguousarray(fixed, dtype=np.uint8).tobytes()):
        raise ValueError("parent/fixed integrity")
    idx = np.asarray(m["active"])
    if not len(m["active"]):
        idx = np.empty(0, dtype=np.int64)
    if idx.ndim != 1 or idx.dtype.kind not in "iu" or np.any(idx < 0) or np.any(idx >= p.shape[1]) or np.any(idx[1:] <= idx[:-1]) or np.any(fixed[idx]):
        raise ValueError("active vertex layout")
    q = p.copy()
    target = q.view("<u4")
    source = p.view("<u4")
    stride = len(idx)*3
    cursor = 0
    for b in m["blocks"]:
        start, count, width = b["start"], b["count"], b["width"]
        if start != cursor or not isinstance(count, int) or not 1 <= count <= 256 or start+count > len(p) or width not in (2, 4):
            raise ValueError("block layout")
        packed = files[b["file"]]
        if len(packed) != b["bytes"] or _sha(packed) != b["sha"]:
            raise ValueError("packed integrity")
        raw = gzip.decompress(packed)
        if len(raw) != stride*(4+(count-1)*width) or len(raw) != b["rawBytes"] or _sha(raw) != b["rawSHA"]:
            raise ValueError("raw integrity")
        current = np.frombuffer(raw, dtype="<u4", count=stride).copy()
        temporal = np.frombuffer(raw, dtype="<i2" if width == 2 else "<i4", offset=stride*4).reshape(count-1,stride)
        for k in range(count):
            if k:
                current += temporal[k-1].astype("<u4")
            target[start+k,idx] = source[start+k,idx] + current.reshape(-1,3)
        cursor += count
    if cursor != len(p) or not np.array_equal(target[[0,-1]], source[[0,-1]]) or not np.array_equal(target[:,fixed],source[:,fixed]) or not np.isfinite(q).all() or _sha(q.tobytes()) != m.get("candidateSHA"):
        raise ValueError("candidate integrity")
    return q
