# Restore
Use previous immutable 2230 source cache, stock component actual pose receipt and 1200 common compact field/source partition as documented in ../20261231-1200/RESTORE.md. From repo root:
```
python research/20261231-1230/compact-neighbor1230.py restore
```
This restores 32 exact original mixed-neighbor ledger archives; manifest validates all archive chunks and files by SHA256. All source parent/child IDs and stock source/pose SHA are retained. Do not duplicate atlas data.
```
NEIGHBOR_WORKERS=5 python research/20261231-1230/neighbor-ledger1230.py
OPENBLAS_NUM_THREADS=1 NEIGHBOR_WEIGHT=6 python research/20261231-1230/refine-neighbor1230.py fixed commonmargin-fixed-h12-p000-r0.35-m0.005 16 3
OPENBLAS_NUM_THREADS=1 NEIGHBOR_WEIGHT=6 python research/20261231-1230/refine-neighbor1230.py slide commonmargin-fixed-h12-p000-r0.35-m0.005 16 3
```
Use the exact grid material, monotonic, conforming child, and full self/mixed audit independently after field computation. SAT local objective is a proxy, not a release gate.

Additional evidence (actual common WebKit raw receipts and montages, guide,
exact rational pin/guard bound, ABBA timing) is retained locally in this
research folder. Gzip guide JSON files restore directly into ../grid1230
using decompression; independently verify source SHA and previous actual
receipts. New numerical fields:
```
python research/20261231-1230/compact-fields1230.py restore local
python research/20261231-1230/fast-common-evaluate1230.py cache
```
The source barycentric integer cache is deterministic and not stored as
duplicate; compare cache and source hashes against
fast-common-equivalence1230.json. Verified bit-exact on four independent
slow fields. Rebuild actual split for a chosen separately certified field
with fast evaluator mode/label, then exact self/mixed and bone tests.
