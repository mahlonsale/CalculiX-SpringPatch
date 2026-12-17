"""Patch the existing CalculiX C source, never the executable. Run on a COPY of the working patched solver source tree.
Usage: python Apply_Immediate_Cutback.py path/to/src/checkconvergence.c
Only when kscalemax==1: use the existing cutback factor on the first failed face-to-face attempt.
"""
from pathlib import Path
import re,sys,hashlib
MARK='/* FLORA_R6_FIRST_CUTBACK */'
PAT=r'\(\s*\*mortar\s*!=\s*1\s*\)\s*\|\|\s*\(\s*\*icutb\s*!=\s*0\s*\)'
def patch(text):
 if MARK in text:raise ValueError('Already patched; refusing second application.')
 hits=list(re.finditer(PAT,text));
 if len(hits)!=2:raise ValueError(f'Expected exactly two known recovery conditions; found {len(hits)}. Inspect your source manually; no changes made.')
 for match,factor in zip(hits,('df','dc')):
  context=text[match.end():match.end()+600]
  if not re.search(r'\*dtheta\s*=\s*\*dtheta\s*\*\s*'+factor+r'\s*;',context):raise ValueError('Unexpected recovery branch; no changes made.')
 if not re.search(r'kscalemax\s*=\s*ctrl\s*\[\s*55\s*\]',text):raise ValueError('Cannot verify kscalemax setting; no changes made.')
 return re.sub(PAT,lambda m:m[0]+'||(kscalemax==1) '+MARK,text)
def main():
 if len(sys.argv)!=2:raise SystemExit(__doc__)
 p=Path(sys.argv[1]);data=p.read_bytes();s=data.decode('latin1');t=patch(s);backup=p.with_name(p.name+'.before_FLORA_R6')
 if backup.exists():raise SystemExit('Backup exists; refusing overwrite.')
 backup.write_bytes(data);p.write_bytes(t.encode('latin1'))
 print('Patched two branches (df and dc). Rebuild using your existing overlap/crush-patched build process. Backup:',backup)
 print('Before SHA256:',hashlib.sha256(data).hexdigest());print('After SHA256:',hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
