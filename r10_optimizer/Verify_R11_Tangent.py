"""R11 actual CCX gate: algorithmic, secant and adaptive material paths under the same prescribed deformation."""
import csv,hashlib,json,math,os,re,subprocess,sys,tempfile,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
MARK=b'FLORA_R10_PROGRESSIVE'
PKEY=['C11','C12','C22','C13','C23','C33','G12','G13','G23','T1','T2','T3','C1','C2','C3','S12','S13','S23','h','ductility_T','ductility_C','ductility_S','residual_fraction','mode']

def usermat(name,p,rho=5.5e-10):
    return [f'*MATERIAL,NAME={name}','*USER MATERIAL,CONSTANTS=24',*[','.join(f'{x:.11g}' for x in p[i:i+8]) for i in range(0,24,8)],'0.','*DEPVAR','15','*DENSITY',str(rho)]

def mesh(cases):
    nodes={};elems={};groups={};nn=ee=0
    for tag in cases:
        mp={};groups[tag]=[];pos=len(groups)-1
        for k in range(3):
            for j in range(3):
                for i in range(3):
                    nn+=1;mp[i,j,k]=nn;nodes[nn]=(tag,(5*i,5*j,5*k), (5*i+20*pos,5*j,5*k), (i,j,k)!=(1,1,1))
        for k in range(2):
            for j in range(2):
                for i in range(2):
                    ee+=1;elems[ee]=[mp[i+a,j+b,k+c] for a,b,c in [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]];groups[tag].append(ee)
    return nodes,elems,groups

def deck(tags,materials,sections,deforms,sdv):
    nodes,elems,groups=mesh(tags);lines=['*HEADING','FLORA R10 actual solver gate','*NODE']
    lines += [f'{i},'+','.join(map(str,row[2])) for i,row in nodes.items()]
    lines+=['*ELEMENT,TYPE=C3D8,ELSET=ALLSOLID']+[f'{i},'+','.join(map(str,co)) for i,co in elems.items()]
    for name,ids in groups.items():lines += [f'*ELSET,ELSET={name}',','.join(map(str,ids))]
    lines+=materials+sections
    for ds in deforms:
        lines+=['*STEP,NLGEOM,INC=200','*STATIC,SOLVER=PARDISO','0.25,1.,1.e-7,0.25','*BOUNDARY,OP=NEW']
        for i,(tag,xyz,_,boundary) in nodes.items():
            if not boundary:continue
            u=ds[tag](xyz)
            for j,val in enumerate(u,1):lines.append(f'{i},{j},{j},{val:.12g}')
        lines+=['*EL PRINT,ELSET=ALLSOLID,FREQUENCY=1,GLOBAL=YES','S']
        if sdv:lines+=['*EL PRINT,ELSET=ALLSOLID,FREQUENCY=1,GLOBAL=YES','SDV']
        lines+=['*END STEP']
    return '\n'.join(lines)+'\n',groups

def parse(dat):
    frames={};key=None
    for l in dat.open(errors='replace'):
        m=re.match(r'\s*(stresses|internal state variables)\s+\(.*?\)\s+for set ALLSOLID\s+and time\s+(\S+)',l,re.I)
        if m:
            t=float(m[2].replace('D','E'));key=(round(t,7),m[1].lower());frames.setdefault(key,{})
        elif key:
            q=l.split()
            if not q:
                if frames[key]:key=None
                continue
            try:e,ip=int(q[0]),int(q[1]);v=tuple(float(x.replace('D','E')) for x in q[2:]);assert len(v)==(6 if key[1]=='stresses' else 15) and all(math.isfinite(x) for x in v)
            except (IndexError,ValueError,AssertionError):key=None;continue
            assert (e,ip) not in frames[key];frames[key][e,ip]=v
    return frames

def run(exe,d,job,content,last):
    (d/(job+'.inp')).write_text(content)
    env=os.environ.copy();env['PATH']=str(exe.parent)+os.pathsep+env.get('PATH','');env['MKL_THREADING_LAYER']='INTEL';env['FLORA_CONTACT_QUAD']='0';env['FLORA_STRICT_CONTACT']='0'
    for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','CCX_NPROC_EQUATION_SOLVER','CCX_NPROC_STIFFNESS','CCX_NPROC_RESULTS'):env[k]='2'
    with (d/(job+'.log')).open('w') as f:r=subprocess.run([str(exe),'-i',job],cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=300)
    sta=(d/(job+'.sta')).read_text() if (d/(job+'.sta')).exists() else ''
    if r.returncode or not any(len(x.split())==7 and x.split()[0]==str(last) and x.split()[2].isdigit() and abs(float(x.split()[5])-1)<1e-6 for x in sta.splitlines() if x.strip() and x.split()[0].isdigit()):raise RuntimeError(f'CCX coupon did not complete: {job}; see {d}')
    return parse(d/(job+'.dat'))

def main(exe):
    exe=Path(exe).resolve();assert b'FLORA_R11_TANGENT' in exe.read_bytes()
    d=Path.cwd()/('R11TangentSmoke_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));d.mkdir()
    # Displacement control avoids demanding equilibrium beyond a load-controlled limit point.
    # Four stages cross onset, unload and reload. The middle node remains free.
    p=[1000.,0.,1000.,0.,0.,1000.,500.,500.,500.,2.,2.,2.,3.,3.,3.,1.,1.,1.,25.,2.,5.,2.,.02,1.]
    tag=['BOARD']
    ds=[{'BOARD': (lambda x,ratio=ratio: ((math.sqrt(1+2*ratio*2/1000)-1)*x[0],0.,0.))} for ratio in (.5,1.5,0.,2.)]
    txt,_=deck(tag,usermat('USERFLPD10_TEST',p),['*SOLID SECTION,ELSET=BOARD,MATERIAL=USERFLPD10_TEST'],ds,True)
    frames={};dispatch={}
    for mode in ('algorithmic','secant','adaptive'):
        os.environ['FLORA_TANGENT']=mode;os.environ['FLORA_PREDICTOR']=''
        frames[mode]=run(exe,d,mode,txt,4)
        rows=re.findall(r'FLORA_R11_TANGENT step=(\d+) inc=(\d+) retry=(\d+) mode=(\d+)',(d/(mode+'.log')).read_text(errors='replace'))
        assert rows,(mode,'no dispatch records')
        assert all(int(m)==(2 if mode=='secant' or (mode=='adaptive' and int(retry)>0) else 1) for _,_,retry,m in rows),(mode,rows)
        dispatch[mode]={'attempts':len(rows),'secant':sum(int(m)==2 for *_,m in rows)}
    ref=frames['algorithmic'];maxerr=0.
    for t in (1.,2.,3.,4.):
        for kind in ('stresses','internal state variables'):
            a=ref[t,kind];assert len(a)==64
            for mode in ('secant','adaptive'):
                b=frames[mode][t,kind];assert a.keys()==b.keys()
                err=max(abs(x-y) for k,v in a.items() for x,y in zip(v,b[k]));maxerr=max(maxerr,err)
                assert err<2e-3,(mode,t,kind,err)
    assert max(v[9] for v in ref[1.,'internal state variables'].values())<1e-6
    assert min(v[9] for v in ref[2.,'internal state variables'].values())>.05
    assert max(abs(ref[2.,'internal state variables'][k][9]-v[9]) for k,v in ref[3.,'internal state variables'].items())<1e-5
    report={'status':'PASS','dispatch':dispatch,'maximum_absolute_output_difference':maxerr,'scope':'Actual CCX fixed-mode and adaptive coupon; forced native cutback not guaranteed.'}
    (d/'summary.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':main(sys.argv[1])
