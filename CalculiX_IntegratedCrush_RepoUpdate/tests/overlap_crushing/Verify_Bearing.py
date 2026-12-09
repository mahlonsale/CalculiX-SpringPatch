"""Run same-solver contact checks before expensive panel gravity. No third-party Python dependencies."""
import sys, subprocess, re, shutil, tempfile, time, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
EXPECTED={1.:100.,2.:350.,3.:550.}
def main():
 exe=Path(sys.argv[1]).resolve(); assert exe.is_file(), exe
 logdir=ROOT/('BearingSmoke_'+str(time.time_ns())); logdir.mkdir()
 for job in ('BearingSmokeFree','BearingSmokeFriction'):
  shutil.copyfile(ROOT/(job+'.inp'),logdir/(job+'.inp'))
  with (logdir/(job+'.log')).open('w') as log:
   try:r=subprocess.run([str(exe),'-i',job],cwd=logdir,stdout=log,stderr=subprocess.STDOUT,timeout=90)
   except subprocess.TimeoutExpired:raise RuntimeError(job+' timed out; full panel NOT started')
  if r.returncode!=0:raise RuntimeError(job+' solver exit '+str(r.returncode))
  dat=(logdir/(job+'.dat')).read_text(errors='replace')
  # CFN supplies integrated contact force, rather than relying solely on exit status.
  matches=re.finditer(r'statistics for slave set UPBOTTOM, master set LOWTOP and time\s+(\S+)',dat,re.I)
  seen={}
  for m in matches:
   block=dat[m.end():].split('statistics for slave set',1)[0]
   v=re.search(r'area,\s+normal force[^\n]*\n\s*([^\n]+)',block,re.I)
   if v:
    a,n,s=map(float,v.group(1).split()); seen[float(m.group(1))]=(a,n)
  for t,expected in EXPECTED.items():
   if t not in seen:raise RuntimeError(job+' missing converged CFN output at step '+str(t))
   a,n=seen[t]
   print(f'{job} step {int(t)}: contact area={a:.3f} mm^2, normal force={n:.3f} N (expected {-expected:.3f} N)',flush=True)
   if not (math.isfinite(a) and math.isfinite(n) and abs(a-100.)<=2. and abs(n+expected)<=0.05*expected):
    raise RuntimeError(job+' incorrect normal force or area; full panel NOT started. Verify face-to-face TABULAR solver patch.')
 print('PASS: both contact curves transmitted expected compressive force. Logs: '+str(logdir),flush=True)
if __name__=='__main__':
 try:main()
 except Exception as e:print('BEARING SMOKE FAIL:',e,file=sys.stderr);sys.exit(1)
