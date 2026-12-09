"""Opt-in bearing regression: prescribed and freely equilibrating contact, including unloading."""
import sys, subprocess, re, shutil, time, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
X=[0,.002,.01,.035,.085,.135,.185,.225,.315,.455,1.355]
Y=[0,2,3,4,5,6,8,12,30,100,1000]
def pressure(d):
    p=1000*d
    for i in range(1,10):
        ds=(Y[i+1]-Y[i])/(X[i+1]-X[i])-(Y[i]-Y[i-1])/(X[i]-X[i-1])
        r=.05*min(X[i]-X[i-1],X[i+1]-X[i]); z=d-X[i]
        if z<=-r: continue
        h=(z+r)**2/(4*r) if z<r else z
        p+=ds*h
    return p

def invert(p):
    a,b=0.,1.355
    for _ in range(80):
        mid=(a+b)/2
        if pressure(mid)<p: a=mid
        else: b=mid
    return (a+b)/2

def run(exe,job,logdir,expected):
    shutil.copyfile(ROOT/(job+'.inp'),logdir/(job+'.inp'))
    with (logdir/(job+'.log')).open('w') as log:
        result=subprocess.run([str(exe),'-i',job],cwd=logdir,stdout=log,stderr=subprocess.STDOUT,timeout=120)
    if result.returncode!=0: raise RuntimeError(job+' solver exit '+str(result.returncode))
    dat=(logdir/(job+'.dat')).read_text(errors='replace')
    forces={}; disps={}
    for m in re.finditer(r'statistics for slave set UPBOTTOM, master set LOWTOP and time\s+(\S+)',dat,re.I):
        block=dat[m.end():].split('statistics for slave set',1)[0]
        v=re.search(r'area,\s+normal force[^\n]*\n\s*([^\n]+)',block,re.I)
        if v:
            a,n,s=map(float,v.group(1).split()); forces[round(float(m.group(1)),6)]=(a,n)
    for m in re.finditer(r'displacements \(vx,vy,vz\) for set DRIVE and time\s+(\S+)',dat,re.I):
        vals=[]
        for line in dat[m.end():].splitlines():
            fields=line.split()
            if not fields:
                if vals: break
                continue
            if len(fields)!=4 or not fields[0].isdigit(): break
            if int(fields[0]) in (9,10,11,12): vals.append(-float(fields[3]))
        if len(vals)==4: disps[round(float(m.group(1)),6)]=sum(vals)/4
    for i,(p,d) in enumerate(expected,1):
        if i not in forces or i not in disps: raise RuntimeError(f'{job} missing converged force/displacement at step {i}')
        a,n=forces[i]; measured=disps[i]
        print(f'{job} step {i}: {a:.3f} mm2, compression {-n:.4f} N vs {100*p:.4f}, indentation {measured:.7f} mm vs {d:.7f}',flush=True)
        if not all(map(math.isfinite,(a,n,measured))) or abs(a-100)>1 or abs(n+100*p)>max(.25,.02*100*p) or abs(measured-d)>max(.00004,.025*d):
            raise RuntimeError(job+' bearing law/indentation check failed; do not run panel')

def main():
    exe=Path(sys.argv[1]).resolve(); assert exe.is_file(),exe
    logdir=ROOT/('IntegratedBearingSmoke_'+str(time.time_ns())); logdir.mkdir()
    fixed=[.001,.004,.02,.08,.2,.24,.001]
    run(exe,'BearingSmokeSeatCrush',logdir,[(pressure(d),d) for d in fixed])
    free=[1.,1.,3.,8.,12.,1.]
    run(exe,'BearingSmokeSeatFreeLoad',logdir,[(p,invert(p)) for p in free])
    print('PASS: integrated bearing response, free equilibrium and reversible unloading. Logs: '+str(logdir),flush=True)
if __name__=='__main__':
    try:main()
    except Exception as e:print('INTEGRATED BEARING SMOKE FAIL:',e,file=sys.stderr);sys.exit(1)
