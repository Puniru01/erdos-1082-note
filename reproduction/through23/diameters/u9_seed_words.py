"""Six-point seeds still eligible after excluding six distances and rigid fives."""
from u9 import six
from pathlib import Path
items=[w for w,p,L in six() if max(p)<4 or max(p)==4 and not L]
assert len(items)==91 and len([w for w in items if max(w)=='4'])==35
Path('u9_seeds.txt').write_bytes(('\n'.join(items)+'\n').encode('ascii'))
