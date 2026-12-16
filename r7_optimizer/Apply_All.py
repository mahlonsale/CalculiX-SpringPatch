"""Apply three guarded patches to a COPY of the existing overlap/crush-patched src directory.
Usage: python Apply_All.py path/to/src
All input layouts checked before any files are written. Existing backups cause refusal.
"""
from pathlib import Path
import sys,hashlib
from Apply_Immediate_Cutback import patch as cutback, MARK as CUTMARK
from Apply_Pardiso_Reuse import patch as pardiso
from Apply_Contact_Quadrature import patch as quad
if len(sys.argv)!=2:raise SystemExit(__doc__)
root=Path(sys.argv[1]); prepared=[]
for name,fn in [('checkconvergence.c',cutback),('pardiso.c',pardiso),('treatmasterface.f',quad)]:
 p=root/name;raw=p.read_bytes();s=raw.decode('latin1')
 if name=='checkconvergence.c' and s.count(CUTMARK)==2:
  print(name,'already contains R6 immediate cutback patch');continue
 new=fn(s).encode('latin1');bak=p.with_name(p.name+'.before_FLORA_R7')
 if bak.exists():raise SystemExit('Backup exists: '+str(bak))
 prepared.append((p,bak,raw,new))
for p,bak,raw,new in prepared:bak.write_bytes(raw)
for p,bak,raw,new in prepared:
 p.write_bytes(new);print(p.name,hashlib.sha256(raw).hexdigest(),'->',hashlib.sha256(new).hexdigest())
print('Source patches applied; rebuild using the SAME existing compiler/toolchain. Do not overwrite working executable.')
