"""Reconstruct the unmodified laboratory cores from the tagged RC1 source."""
from pathlib import Path
import sys, os
from multiprocessing import get_context
if not __debug__: raise RuntimeError("Keep assertions enabled")
repo,work=map(Path,sys.argv[1:3])
nt=int(sys.argv[3]); assert nt>=1
sys.path.insert(0,str(repo))
import standalone4
out=work/'out';out.mkdir()
with get_context('fork').Pool(min(3,nt)) as p:
    assert p.map(standalone4.synth,[(m,out) for m in (6,5,4)])==[6,5,4]
print("All three core constructions passed.")
