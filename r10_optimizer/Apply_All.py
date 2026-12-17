"""Apply guarded R7 and R8 patches to a COPY of the existing overlap/crush-patched src directory.
Usage: python Apply_All.py path/to/src
All input layouts checked before any files are written. Existing backups cause refusal.
"""
from pathlib import Path
import sys,hashlib,difflib
from Apply_Immediate_Cutback import patch as cutback, MARK as CUTMARK
from Apply_Pardiso_Reuse import patch as pardiso
from Apply_Contact_Quadrature import patch as quad
from Apply_Unilateral import force,tangent,generation,printaudit
if len(sys.argv)!=2:raise SystemExit(__doc__)
root=Path(sys.argv[1]); prepared=[]
for name,fn in [('checkconvergence.c',cutback),('pardiso.c',pardiso),('treatmasterface.f',quad),('springforc_f2f.f',force),('springstiff_f2f.f',tangent),('gencontelem_f2f.f',generation),('printoutcontact.f',printaudit)]:
 p=root/name;raw=p.read_bytes();s=raw.decode('latin1')
 if name=='checkconvergence.c' and s.count(CUTMARK)==2:
  print(name,'already contains R6 immediate cutback patch');continue
 patched=fn(s)
 if name.endswith('.f'):
  for line in difflib.unified_diff(s.splitlines(),patched.splitlines()):
   if line.startswith('+') and not line.startswith('+++') and len(line[1:])>72 and line[1:2] not in ('!','c','C','*'):raise ValueError('Fixed-form code exceeds 72 columns: '+line)
 new=patched.encode('latin1');bak=p.with_name(p.name+'.before_FLORA_R7')
 if bak.exists():raise SystemExit('Backup exists: '+str(bak))
 prepared.append((p,bak,raw,new))
for p,bak,raw,new in prepared:bak.write_bytes(raw)
for p,bak,raw,new in prepared:
 p.write_bytes(new);print(p.name,hashlib.sha256(raw).hexdigest(),'->',hashlib.sha256(new).hexdigest())
print('Source patches applied; rebuild using the SAME existing compiler/toolchain. Do not overwrite working executable.')
