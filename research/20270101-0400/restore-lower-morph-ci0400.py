"""Restore checksum-verified six source-conforming LOD field inputs."""
from pathlib import Path
import json,hashlib,shutil
R=Path('research/20270101-0400');R1=Path('research/20270101-0330');R0=Path('research/20270101-0300');D=Path('../grid1400');G=Path('../grid0300');D.mkdir(exist_ok=True);G.mkdir(exist_ok=True)
for tag,src in [('lower-identity-field0400',R),('lower-scapula-gap-a30-0300',R0),('lower-scapula-gap-a60-0300',R0),('lower-smooth-ambient-a90-h16-rank00200',R0),('lower-visible-seam-a171-interguard2-0330',R1)]:
 for suffix in ['.npz','-exact-material.json','-exact-monotone.json']:shutil.copyfile(src/(tag+suffix),D/(tag+suffix))
for f in ['lower-lod-residual0330.npz','lower-lod-residual0330-contact-proof0230.json']:shutil.copyfile(R1/f,G/f)
q=json.load(open(G/'lower-lod-residual0330-contact-proof0230.json'));assert hashlib.sha256((G/'lower-lod-residual0330.npz').read_bytes()).hexdigest()==q['sha']
