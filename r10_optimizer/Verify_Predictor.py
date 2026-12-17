"""Native CCX smoke: all modes must recover the same linear elastic solution.
Synthetic native retry schedule is tested by Test_Predictor_Local.py, not forced here.
"""
import os,sys,subprocess,math,re,time,json
from pathlib import Path
DECK='''*HEADING
R10P static mechanical predictor regression
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*ELEMENT,TYPE=C3D8,ELSET=BLOCK
1,1,2,3,4,5,6,7,8
*NSET,NSET=TOP
5,6,7,8
*MATERIAL,NAME=TEST
*ELASTIC
1000.,0.
*SOLID SECTION,ELSET=BLOCK,MATERIAL=TEST
*BOUNDARY
1,1,3
2,2,3
3,3,3
4,3,3
5,1,2
6,1,2
7,1,2
8,1,2
*STEP,NLGEOM,INC=100
*STATIC,SOLVER=PARDISO
0.25,1.,1.e-6,0.25
*CLOAD
TOP,3,0.25
*NODE PRINT,NSET=TOP,FREQUENCY=1
U
*END STEP
'''
LOG=re.compile(r'FLORA_R10P_PREDICTOR step=(\d+) inc=(\d+) retry=(\d+) scale=([\d.]+) native_uam=([\d.eE+-]+) damped_uam=([\d.eE+-]+)')
def verify(exe,root):
    exe=Path(exe).resolve();root.mkdir(parents=True,exist_ok=False)
    out={}
    for label,mode,start in [('native','',1),('full','1',1),('half','0.5',1),('zero','0',1),('adaptive','adaptive',1),('gated','0',2)]:
        d=root/label;d.mkdir();(d/'PredSmoke.inp').write_text(DECK)
        env=os.environ.copy();env.update(PATH=str(exe.parent)+os.pathsep+env.get('PATH',''),FLORA_PREDICTOR=mode,FLORA_PREDICTOR_START_STEP=str(start))
        for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','CCX_NPROC_EQUATION_SOLVER','CCX_NPROC_STIFFNESS','CCX_NPROC_RESULTS'):env[key]='2'
        with (d/'solver.log').open('w') as f:r=subprocess.run([str(exe),'-i','PredSmoke'],cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=90)
        txt=(d/'solver.log').read_text(errors='replace');rows=LOG.findall(txt)
        if r.returncode or 'job finished' not in txt.lower():raise RuntimeError(label+' failed; see '+str(d))
        if label in ('native','gated'):
            if rows:raise RuntimeError(label+' unexpected active predictor')
        else:
            if not any(int(i)>1 and float(a)>1e-8 for s,i,c,f,a,b in rows):raise RuntimeError(label+' no nonzero native extrapolation observed')
            for s,i,c,f,a,b in rows:
                scale=([1.,.5,.25,0.][min(int(c),3)] if mode=='adaptive' else float(mode))
                if abs(float(f)-scale)>1e-8 or not math.isclose(float(b),float(a)*scale,rel_tol=1e-9,abs_tol=1e-13):raise RuntimeError(label+' predictor scaling wrong')
        dat=(d/'PredSmoke.dat').read_text(errors='replace');blocks=re.split(r'displacements\s*\([^\n]*\n',dat,flags=re.I)
        if len(blocks)<2:raise RuntimeError(label+' missing displacement printout')
        vals=[]
        for l in blocks[-1].splitlines():
            q=l.split()
            if len(q)==4 and q[0] in ('5','6','7','8'): vals.append(float(q[3]))
        if len(vals)!=4 or not all(0.0009<x<0.0011 for x in vals):raise RuntimeError(label+' unexpected displacement '+str(vals))
        if out and any(abs(a-b)>1e-7 for a,b in zip(vals,out['native']['final_uz'])):raise RuntimeError(label+' equilibrium changed')
        out[label]={'final_uz':vals,'predictor_rows':len(rows),'mode':mode,'start_step':start}
        print('PASS:',label,vals,flush=True)
    (root/'summary.json').write_text(json.dumps(out,indent=2));return out
if __name__=='__main__':verify(sys.argv[1],Path.cwd()/('PredictorSmoke_'+str(time.time_ns())))
