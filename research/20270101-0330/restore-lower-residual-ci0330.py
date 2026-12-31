"""Verified field/candidate restoration for the rendering-only run."""
from pathlib import Path
import shutil,json,hashlib
R=Path('research/20270101-0330');R1=Path('research/20270101-0300');R0=Path('research/20270101-0200');G=Path('../grid0300');D=Path('../grid1400');G.mkdir(exist_ok=True);D.mkdir(exist_ok=True)
for seed in ['lower-scapula-gap-a30-0300','lower-scapula-gap-a60-0300','lower-scapula-gap-a0200']:
 src=R0 if seed=='lower-scapula-gap-a0200' else R1
 for suffix in ['.npz','-exact-material.json','-exact-monotone.json']:
  shutil.copyfile(src/(seed+suffix),D/(seed+suffix))
for name in ['lower-lod-residual0330.npz','lower-lod-residual0330-contact-proof0230.json']:
 shutil.copyfile(R/name,G/name)
p=json.load(open(G/'lower-lod-residual0330-contact-proof0230.json'));assert hashlib.sha256((G/'lower-lod-residual0330.npz').read_bytes()).hexdigest()==p['sha']
