"""Restore immutable field inputs for ordinary WebKit source replay."""
from pathlib import Path
import shutil,json,hashlib
R=Path('research/20270101-0330');R0=Path('research/20270101-0200');D=Path('../grid1400');D.mkdir(exist_ok=True)
for seed,src in [('lower-scapula-gap-a0200',R0),('lower-visible-seam-a171-interguard2-0330',R)]:
 for suffix in ['.npz','-exact-material.json','-exact-monotone.json']:
  shutil.copyfile(src/(seed+suffix),D/(seed+suffix))
