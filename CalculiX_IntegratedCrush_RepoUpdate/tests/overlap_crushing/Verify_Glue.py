"""Check signed force, softening, complete loss of traction, and series equilibrium."""
import sys,subprocess,re,time,math
from pathlib import Path
root=Path(__file__).resolve().parent
exe=Path(sys.argv[1]).resolve();folder=root/('GlueSmoke_'+str(time.time_ns()));folder.mkdir();job='GlueSmoke'
base="""*NODE
1,0,0,0
2,1,0,0
3,0,2,0
4,1,2,0
5,0,4,0
6,1,4,0
7,0,6,0
8,1,6,0
9,0,8,0
10,1,8,0
11,2,8,0
12,0,10,0
13,1,10,0
14,2,10,0
*ELEMENT,TYPE=SPRING2,ELSET=PLUS
1,1,2
4,9,10
*ELEMENT,TYPE=SPRING2,ELSET=MINUS
2,3,4
5,12,13
*ELEMENT,TYPE=SPRING2,ELSET=DUMMY
3,5,6
*ELEMENT,TYPE=SPRING2,ELSET=SHEAR
6,7,8
*ELEMENT,TYPE=SPRING2,ELSET=DRIVER
7,10,11
8,13,14
** PLUS: physical opening u2-u1 > 0, solver coordinate u1-u2 < 0
*SPRING,ELSET=PLUS,NONLINEAR
1,1
0.,-100.
0.,-0.1022222222222222
-0.3015368960704583,-0.09268518518518518
-1.125,-0.08314814814814814
-2.25,-0.07361111111111111
-3.375,-0.06407407407407406
-4.198463103929543,-0.05453703703703703
-4.5,-0.045
0.,0.
10000.,100.
*SPRING,ELSET=MINUS,NONLINEAR
1,1
-10000.,-100.
0.,0.
4.5,0.045
4.198463103929543,0.05453703703703703
3.375,0.06407407407407406
2.25,0.07361111111111111
1.125,0.08314814814814814
0.3015368960704583,0.09268518518518518
0.,0.1022222222222222
0.,100.
*SPRING,ELSET=SHEAR,NONLINEAR
1,1
0.,-100.
0.,-0.34
-0.3349364905389034,-0.3
-1.25,-0.26
-2.5,-0.22
-3.75,-0.18
-4.665063509461097,-0.14
-5.,-0.1
0.,0.
5.,0.1
4.665063509461097,0.14
3.75,0.18
2.5,0.22
1.25,0.26
0.3349364905389034,0.3
0.,0.34
0.,100.
*SPRING,ELSET=DUMMY
1,1
100.
*SPRING,ELSET=DRIVER
1,1
1000.
*NSET,NSET=PBASE
1
*NSET,NSET=MBASE
3
*NSET,NSET=SBASE
7
*NSET,NSET=PFREEBASE
9
*NSET,NSET=MFREEBASE
12
*NSET,NSET=FREECHECK
10,13
*BOUNDARY
1,1,3
2,2,3
3,1,3
4,2,3
5,1,3
6,2,3
7,1,3
8,2,3
9,1,3
10,2,3
11,2,3
12,1,3
13,2,3
14,2,3
"""
def normal(x):
 d0=.045
 df=.1022222222222222
 if x<=0:return 100*x
 if x<=d0:return 100*x
 if x>=df:return 0.0
 t=(x-d0)/(df-d0)
 return 4.5*0.5*(1+math.cos(math.pi*t))
def shear(x):
 a=abs(x)
 if a<=.1:return 50*x
 if a>=.34:return 0.0
 t=(a-.1)/(.34-.1)
 val=5*0.5*(1+math.cos(math.pi*t))
 return math.copysign(val,x)
steps=[(.02,.05),(.045,.1),(.08,.2),(.12,.4),(-.08,-.2),(.02,-.05)]
for x,y in steps:
 drive=x+normal(x)/1000
 base+=f"""*STEP,NLGEOM,INC=100
*STATIC,SOLVER=PARDISO
0.25,1.,1.e-6,0.25
*BOUNDARY
2,1,1,{x:.12f}
4,1,1,{-x:.12f}
8,1,1,{y:.12f}
11,1,1,{drive:.12f}
14,1,1,{-drive:.12f}
*CLOAD
6,1,1.
*NODE PRINT,NSET=PBASE,TOTALS=ONLY,FREQUENCY=100
RF
*NODE PRINT,NSET=MBASE,TOTALS=ONLY,FREQUENCY=100
RF
*NODE PRINT,NSET=SBASE,TOTALS=ONLY,FREQUENCY=100
RF
*NODE PRINT,NSET=PFREEBASE,TOTALS=ONLY,FREQUENCY=100
RF
*NODE PRINT,NSET=MFREEBASE,TOTALS=ONLY,FREQUENCY=100
RF
*NODE PRINT,NSET=FREECHECK,FREQUENCY=100
U
*END STEP
"""
(folder/(job+'.inp')).write_text(base)
print('Glue smoke logs:',folder,flush=True)
with (folder/(job+'.log')).open('w') as f:r=subprocess.run([str(exe),'-i',job],cwd=folder,stdout=f,stderr=subprocess.STDOUT,timeout=180)
if r.returncode:raise RuntimeError('Glue smoke solver failed: '+str(r.returncode))
s=(folder/(job+'.dat')).read_text(errors='replace')
for name in ['PBASE','MBASE','SBASE','PFREEBASE','MFREEBASE']:
 matches=re.findall(r'total force \(fx,fy,fz\) for set\s+'+name+r'\s+and time\s+(\S+)\s*\n\s*\n?\s*([^\n]+)',s,re.I)
 for t,(x,y) in enumerate(steps,1):
  val= -normal(x) if name in ('PBASE','PFREEBASE') else normal(x) if name in ('MBASE','MFREEBASE') else -shear(y)
  a=[float(v.split()[0]) for ti,v in matches if abs(float(ti)-t)<1.e-5]
  assert a and abs(a[-1]-val)<max(.015,.02*abs(val)),(name,t,a,val)
  print(name,t,a[-1],'expected signed force',val)
# Verify displacement of the free spring nodes under stable series loading.
lines=s.splitlines();free={}
for i,l in enumerate(lines):
 if re.search(r'displacements \(vx,vy,vz\) for set\s+FREECHECK\s+and time',l,re.I):
  t=float(l.split()[-1]);j=i+1
  while j<len(lines) and not lines[j].strip():j+=1
  d={}
  while j<len(lines) and lines[j].strip():
   v=lines[j].split()
   if len(v)!=4 or not v[0].isdigit():break
   d[int(v[0])]=float(v[1]);j+=1
  free[t]=d
for t,(x,y) in enumerate(steps,1):
 d=next((d for tt,d in free.items() if abs(tt-t)<1.e-5),{})
 assert 10 in d and 13 in d and abs(d[10]-x)<.00015 and abs(d[13]+x)<.00015,('FREECHECK',t,d,x)
 print('FREECHECK',t,d,'expected',x,-x)
print('PASS: signed opening, softening, zero traction, compression, shear and free-node equilibrium. Recovery on reversal is expected for this reversible envelope.')
