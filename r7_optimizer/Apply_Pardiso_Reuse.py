"""Experimental opt-in symbolic reuse for the upstream-style MKL pardiso.c.
Run on a COPY of your already patched source: python Apply_Pardiso_Reuse.py path/to/pardiso.c
Never modifies a binary. Refuses unknown source structure. Set FLORA_PARDISO_REUSE=1 to activate.
"""
from pathlib import Path
import re,sys,hashlib
MARK='/* FLORA_R7_SYMBOLIC_CACHE */'
# Cache owns the exact CSR arrays and MKL internal handle until next factorization.
# Only pardiso_main calls opt in; standalone factor/solve/cleanup keep original lifetime.
HELP=r'''
/* FLORA_R7_SYMBOLIC_CACHE */
#include <string.h>
#include <float.h>
static int flr7_main=0, flr7_cached=0, flr7_hit=0;
static ITG flr7_n=0,flr7_type=0,flr7_nnz=0,flr7_iparm[64];
static long long flr7_pt[64];
static ITG *flr7_rows=NULL,*flr7_cols=NULL;
static double *flr7_vals=NULL;
static void flr7_release(void){
  ITG phase=-1,maxfct=1,mnum=1,nrhs=1,msglvl=0,error=0;
  ITG *perm=NULL;
  double *b=NULL,*x=NULL;
  if(!flr7_cached)return;
  FORTRAN(pardiso,(flr7_pt,&maxfct,&mnum,&flr7_type,&phase,
    &flr7_n,flr7_vals,flr7_rows,flr7_cols,perm,&nrhs,
    flr7_iparm,&msglvl,b,x,&error));
  SFREE(flr7_rows); SFREE(flr7_cols); SFREE(flr7_vals);
  flr7_cached=0;
  if(error){fprintf(stderr,"FLORA PARDISO release error %lld\n",(long long)error);exit(1);}
}
static int flr7_take(ITG n,ITG type){
  ITG nz=pointers[n]-1;
  flr7_hit=0;
  if(!flr7_main||!flr7_cached){flr7_release();return 0;}
  if(n!=flr7_n||type!=flr7_type||nz!=flr7_nnz||
     memcmp(pointers,flr7_rows,(size_t)(n+1)*sizeof(ITG))||
     memcmp(icolpardiso,flr7_cols,(size_t)nz*sizeof(ITG))){
     flr7_release();return 0;
  }
  memcpy(flr7_vals,aupardiso,(size_t)nz*sizeof(double));
  SFREE(pointers); SFREE(icolpardiso); SFREE(aupardiso);
  pointers=flr7_rows; icolpardiso=flr7_cols; aupardiso=flr7_vals;
  memcpy(pt,flr7_pt,sizeof(pt)); memcpy(iparm,flr7_iparm,sizeof(iparm));
  flr7_rows=NULL;flr7_cols=NULL;flr7_vals=NULL;flr7_cached=0;
  flr7_hit=1;return 1;
}
static void flr7_store(ITG n,ITG type){
  flr7_release();flr7_n=n;flr7_type=type;flr7_nnz=pointers[n]-1;
  flr7_rows=pointers;flr7_cols=icolpardiso;flr7_vals=aupardiso;
  memcpy(flr7_pt,pt,sizeof(pt));memcpy(flr7_iparm,iparm,sizeof(iparm));
  pointers=NULL;icolpardiso=NULL;aupardiso=NULL;flr7_cached=1;
}
/* Backward error of the actual CSR system, checked for every RHS.
   -2 is symmetric upper triangular; 1 and 11 store the full matrix. */
static int flr7_residual_ok(ITG n,ITG type,ITG nrhs,
                            const double *rhs,const double *sol){
  ITG i,j,k,r;double bn,xn,an=0.,rn,den;
  double *rs=(double*)calloc((size_t)n,sizeof(double));
  double *v=(double*)malloc((size_t)n*sizeof(double));
  if(!rs||!v){free(rs);free(v);return 0;}
  for(i=0;i<n;i++)for(k=pointers[i]-1;k<pointers[i+1]-1;k++){
    j=icolpardiso[k]-1;if(j<0||j>=n){free(rs);free(v);return 0;}
    rs[i]+=fabs(aupardiso[k]);if(type==-2&&i!=j)rs[j]+=fabs(aupardiso[k]);
  }
  for(i=0;i<n;i++)if(rs[i]>an)an=rs[i];
  for(r=0;r<nrhs;r++){
    const double *b=rhs+(size_t)r*n,*x=sol+(size_t)r*n;
    bn=xn=rn=0.;memcpy(v,b,(size_t)n*sizeof(double));
    for(i=0;i<n;i++){
      if(!isfinite(x[i])||!isfinite(b[i])){free(rs);free(v);return 0;}
      if(fabs(x[i])>xn)xn=fabs(x[i]);if(fabs(b[i])>bn)bn=fabs(b[i]);
      for(k=pointers[i]-1;k<pointers[i+1]-1;k++){
        j=icolpardiso[k]-1;v[i]-=aupardiso[k]*x[j];
        if(type==-2&&i!=j)v[j]-=aupardiso[k]*x[i];
      }
    }
    for(i=0;i<n;i++){
      if(!isfinite(v[i])){free(rs);free(v);return 0;}
      if(fabs(v[i])>rn)rn=fabs(v[i]);
    }
    den=an*xn+bn;
    if(!isfinite(den)||rn>1.e-9*fmax(den,DBL_MIN)){free(rs);free(v);return 0;}
  }
  free(rs);free(v);return 1;
}
'''

def once(s,pat,replace,label):
    s,n=re.subn(pat,replace,s,count=0,flags=re.S)
    if n!=1:raise ValueError(f'{label}: expected exactly one match, got {n}')
    return s

def patch(s):
    if MARK in s:raise ValueError('Already patched')
    # exact expected interface and MKL storage types; do not adapt unknown ILP64 variants silently
    for pat in [r'\bITG\s+\*icolpardiso\s*=\s*NULL\s*,\s*\*pointers\s*=\s*NULL\s*,\s*iparm\[64\]',r'long long\s+pt\[64\]',r'double\s+\*aupardiso\s*=\s*NULL',r'phase\s*=\s*12',r'phase\s*=\s*33',r'phase\s*=\s*-1',r'void\s+pardiso_main\(']:
        if not re.search(pat,s):raise ValueError('Unknown source layout: '+pat)
    s=once(s,r'(?=void\s+pardiso_factor\()',lambda m:HELP+'\n','helper insertion')
    # Factor: build fresh CSR using original code. Reuse only when exact CSR + type match.
    a=s.index('void pardiso_factor(');b=s.index('void pardiso_solve(',a);part=s[a:b]
    call=r'FORTRAN\(pardiso,\(pt,&maxfct,&mnum,&mtype,&phase,neq,aupardiso,\s*pointers,icolpardiso,perm,&nrhs,iparm,&msglvl,\s*b,x,&error\)\);'
    def factor(m):return '''if(flr7_take(*neq,mtype)) phase=22;
  if(flr7_main) printf(" FLORA PARDISO symbolic %s\\n",phase==22?"HIT":"MISS");
  '''+m[0]+'''
  if(error && phase==22){
    printf(" FLORA PARDISO numeric retry with fresh symbolic analysis\\n");
    phase=-1;error=0;
    '''+m[0]+'''
    if(error){fprintf(stderr,"FLORA PARDISO release failed\\n");exit(1);}
    memset(pt,0,sizeof(pt));memset(iparm,0,sizeof(iparm));iparm[1]=3;
    phase=12;error=0;flr7_hit=0;
    '''+m[0]+'''
  }
  if(error){fprintf(stderr,"FLORA PARDISO factor error %lld\\n",(long long)error);exit(1);}
  '''
    part=once(part,call,factor,'factor call');s=s[:a]+part+s[b:]
    a=s.index('void pardiso_solve(');b=s.index('void pardiso_cleanup(',a);part=s[a:b]
    part=once(part,r'(?=for\s*\(i=0;i<\*nrhs\*\*neq;i\+\+\)\s*\{b\[i\]=x\[i\];\})',lambda m:'if(error){fprintf(stderr,"FLORA PARDISO solve error %lld\\n",(long long)error);exit(1);}\n  ','solve error guard');s=s[:a]+part+s[b:]
    a=s.index('void pardiso_cleanup(');b=s.index('void pardiso_main(',a);part=s[a:b]
    part=once(part,call,lambda m:'if(flr7_main){flr7_store(*neq,mtype);return;}\n  '+m[0],'cleanup call');s=s[:a]+part+s[b:]
    a=s.index('void pardiso_main(');part=s[a:]
    # replace only the simple main factor/solve/cleanup sequence; all other call sites unchanged
    pat=r'pardiso_factor\(ad,au,adb,aub,sigma,icol,irow,\s*neq,nzs,symmetryflag,inputformat,jq,nzs3\);\s*pardiso_solve\(b,neq,symmetryflag,inputformat,nrhs\);\s*pardiso_cleanup\(neq,symmetryflag,inputformat\);'
    main=r'''{
    const char *flenv=getenv("FLORA_PARDISO_REUSE");
    ITG fltype=(*symmetryflag==0)?-2:((*inputformat==3)?11:1);
    size_t flcount=(size_t)(*neq)*(size_t)(*nrhs);
    double *flrhs=NULL;
    flr7_main=(flenv && strcmp(flenv,"1")==0 && *neq>0 && *nrhs>0);
    if(flr7_main){
      flrhs=(double*)malloc(flcount*sizeof(double));
      if(!flrhs)flr7_main=0;
      else memcpy(flrhs,b,flcount*sizeof(double));
    }
    pardiso_factor(ad,au,adb,aub,sigma,icol,irow,neq,nzs,symmetryflag,inputformat,jq,nzs3);
    pardiso_solve(b,neq,symmetryflag,inputformat,nrhs);
    if(flr7_main && !flr7_residual_ok(*neq,fltype,*nrhs,flrhs,b)){
      printf(" FLORA PARDISO residual guard: fresh symbolic retry\n");
      flr7_main=0;
      pardiso_cleanup(neq,symmetryflag,inputformat);
      memcpy(b,flrhs,flcount*sizeof(double));
      pardiso_factor(ad,au,adb,aub,sigma,icol,irow,neq,nzs,symmetryflag,inputformat,jq,nzs3);
      pardiso_solve(b,neq,symmetryflag,inputformat,nrhs);
      if(!flr7_residual_ok(*neq,fltype,*nrhs,flrhs,b)){
        fprintf(stderr,"FLORA PARDISO residual check failed\n");exit(1);
      }
    }
    pardiso_cleanup(neq,symmetryflag,inputformat);
    free(flrhs);flr7_main=0;
  }'''
    part=once(part,pat,lambda m:main,'main call sequence');return s[:a]+part

def main():
    if len(sys.argv)!=2:raise SystemExit(__doc__)
    p=Path(sys.argv[1]);raw=p.read_bytes();s=raw.decode('latin1');t=patch(s);backup=p.with_name(p.name+'.before_FLORA_R7_SYMBOLIC')
    if backup.exists():raise SystemExit('Backup exists; no changes.')
    backup.write_bytes(raw);p.write_bytes(t.encode('latin1'))
    print('Patched source only. Before:',hashlib.sha256(raw).hexdigest(),'After:',hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
