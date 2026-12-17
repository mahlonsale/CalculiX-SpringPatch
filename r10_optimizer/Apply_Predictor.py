"""R11 guarded patch: R10P predictor plus retry-level tangent dispatch.
No changes to physical time, contact law, stresses, or state rollback.
The selected material Jacobian can change on a retry.
"""
import re, sys, hashlib
from pathlib import Path
MARK='FLORA_R10P_PREDICTOR'
# Insert a small scope after the native prediction call. Native discontinuity and first-increment
# handling have already run. Recompute the native predictor displacement measure by scaling it.
BLOCK=r'''
      /* FLORA_R11_TANGENT: retry-level quasi-Newton fallback. */
      {
        extern void flpd_set_retry_mode(int);
        const char *flora_tangent=getenv("FLORA_TANGENT");
        int flora_use_secant=0;
        if(flora_tangent && flora_tangent[0] && (*nmethod==1) && (*ithermal<2)){
          if(strcmp(flora_tangent,"adaptive")==0) flora_use_secant=icutb>0;
          else if(strcmp(flora_tangent,"secant")==0) flora_use_secant=1;
          else if(strcmp(flora_tangent,"algorithmic")!=0){
            fprintf(stderr,"FLORA_R11_TANGENT invalid mode\n");exit(1);
          }
          printf(" FLORA_R11_TANGENT step=%lld inc=%lld retry=%lld mode=%d\n",
                 (long long)*istep,(long long)iinc,(long long)icutb,
                 flora_use_secant?2:1);
          fflush(stdout);
        }
        flpd_set_retry_mode(flora_use_secant?2:0);
      }
      /* FLORA_R10P_PREDICTOR: static mechanical initial guess only */
      {
        const char *flora_mode=getenv("FLORA_PREDICTOR");
        const char *flora_start=getenv("FLORA_PREDICTOR_START_STEP");
        long flora_first=1;
        double flora_scale=1.0,flora_native=uam[0];
        int flora_enabled=0;
        char *flora_end=NULL;
        ITG flora_node,flora_dof;
        if(flora_mode && flora_mode[0] && (*nmethod==1) && (*ithermal<2)){
          if(flora_start && flora_start[0]){
            flora_first=strtol(flora_start,&flora_end,10);
            if(*flora_end || flora_first<1){
              fprintf(stderr,"FLORA_R10P_PREDICTOR invalid start step\n");exit(1);
            }
          }
          if(*istep>=flora_first){
            flora_enabled=1;
            if(strcmp(flora_mode,"adaptive")==0){
              flora_scale=icutb<=0?1.0:(icutb==1?0.5:(icutb==2?0.25:0.0));
            }else{
              flora_scale=strtod(flora_mode,&flora_end);
              if(flora_end==flora_mode || *flora_end ||
                 !(flora_scale>=0.0 && flora_scale<=1.0)){
                fprintf(stderr,"FLORA_R10P_PREDICTOR invalid scale\n");exit(1);
              }
            }
          }
        }
        if(flora_enabled){
          /* prediction() copies vold in increment 1 or at a discontinuity.
             Retain its decisions: only scale the displacement it actually predicted. */
          if(flora_scale!=1.0){
            for(flora_node=0;flora_node<*nk;++flora_node){
              for(flora_dof=1;flora_dof<mt;++flora_dof){
                ITG flora_idx=mt*flora_node+flora_dof;
                if(flora_scale==0.0) v[flora_idx]=vold[flora_idx];
                else v[flora_idx]=vold[flora_idx]+flora_scale*(v[flora_idx]-vold[flora_idx]);
              }
            }
            uam[0]*=flora_scale;
          }
          printf(" FLORA_R10P_PREDICTOR step=%lld inc=%lld retry=%lld scale=%.6f native_uam=%.12e damped_uam=%.12e\n",
                 (long long)*istep,(long long)iinc,(long long)icutb,
                 flora_scale,flora_native,uam[0]);
          fflush(stdout);
        }
      }
'''
# Last argument num_cpus is version-dependent; all preceding arguments must match.
CALL=r'\bprediction\s*\(\s*uam\s*,\s*nmethod\s*,\s*&bet\s*,\s*&gam\s*,\s*&dtime\s*,\s*ithermal\s*,\s*nk\s*,\s*veold\s*,\s*accold\s*,\s*v\s*,\s*&iinc\s*,\s*&idiscon\s*,\s*vold\s*,\s*nactdof\s*,\s*mi\s*(?:,\s*&num_cpus\s*)?\)\s*;'
def patch(s):
    if MARK in s: raise ValueError('Already patched')
    hits=list(re.finditer(CALL,s))
    if len(hits)!=1 or len(re.findall(r'\bprediction\s*\(',s))!=1: raise ValueError('Unexpected prediction call layout; inspect actual source')
    h=hits[0]
    if not re.search(r'\bicutb\s*=\s*0\b',s) or not re.search(r'\bif\s*\(\s*icutb\s*==\s*0\s*\)',s):raise ValueError('Cannot verify native retry counter')
    if not re.search(r'\bITG\s*\*\s*istep\b',s):raise ValueError('Cannot verify step pointer')
    if not re.search(r'\bmt\s*=\s*mi\s*\[\s*1\s*\]\s*\+\s*1',s):raise ValueError('Cannot verify displacement stride')
    if not all(re.search(r'#\s*include\s*<'+x+r'>',s) for x in ['stdio.h','stdlib.h','string.h']):raise ValueError('Missing C headers')
    if not re.search(r'\b(?:NNEW|MNEW)\s*\(\s*v\s*,\s*double\s*,\s*mt\s*\*\s*\*nk\s*\)',s[max(0,h.start()-900):h.start()]):raise ValueError('Cannot verify predictor buffer allocation')
    if not re.search(r'\b(?:MNEW|NNEW)\s*\(\s*fn\s*,',s[h.end():h.end()+500]):raise ValueError('Unexpected code after predictor call')
    return s[:h.end()]+BLOCK+s[h.end():]
def main():
    root=Path(sys.argv[1]);p=root/'nonlingeo.c';b=p.with_name(p.name+'.before_FLORA_R10P')
    if b.exists():raise RuntimeError('Refuse existing backup')
    raw=p.read_bytes();new=patch(raw.decode('latin1')).encode('latin1')
    b.write_bytes(raw);p.write_bytes(new)
    print('nonlingeo.c:',hashlib.sha256(raw).hexdigest(),'->',hashlib.sha256(new).hexdigest())
if __name__=='__main__': main()
