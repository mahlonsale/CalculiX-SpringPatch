"""Patch only the native USER material hook, retain all existing routines."""
from pathlib import Path
import re,sys
MARK='FLORA_R10_PROGRESSIVE'
def patch(s,root=None):
    root=Path(root or Path(__file__).resolve().parent)
    if MARK in s: raise ValueError('Already patched')
    # Native 2.22 interface must match the exact call and array layout.
    flat=''.join(l.strip().lstrip('&').replace(' ','').lower() for l in s.splitlines() if l.strip() and l[0] not in '!cC*')
    sig='subroutineumat_user(amat,iel,iint,kode,elconloc,emec,emec0,beta,xokl,voj,xkl,vj,ithermal,t1l,dtime,time,ttime,icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,iorien,pgauss,orab,pnewdt,ipkon)'
    if sig not in flat or 'xstate(nstate_,mi(1),*)' not in flat or 'xstateini(nstate_,mi(1),*)' not in flat: raise ValueError('Unrecognized USER material ABI; no patch applied')
    anchor='!     insert here code to calculate the stresses'
    if s.count(anchor)!=1: raise ValueError('Unexpected USER hook layout')
    hook="""      if(amat(1:6).eq.'FLPD10') then
        call flpd_adapter(amat,iel,iint,kode,elconloc,emec,
     &   beta,icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,
     &   iorien,pgauss,orab)
        return
      endif
"""
    # umat_main strips USER; verify it before applying on real source.
    return s.replace(anchor,hook+'!\n'+anchor)+'\n'+(root/'Flora_Progressive_Adapter.f').read_text()+'\n'+(root/'Flora_Progressive_Core.f').read_text()
def apply(root):
    root=Path(root);p=root/'umat_user.f';s=p.read_bytes().decode('latin1');main=(root/'umat_main.f').read_text(encoding='latin1')
    if not re.search(r"amat\(1:4\)\.eq\.'USER'",main,re.I) or 'call umat_user' not in main.lower() or 'amat(5:80)' not in main.lower():raise ValueError('USER dispatch mismatch')
    new=patch(s);bak=p.with_name(p.name+'.before_FLORA_R7')
    if bak.exists():raise ValueError('Backup exists: '+str(bak))
    bak.write_bytes(p.read_bytes());p.write_bytes(new.encode('latin1'))
    print('Applied '+MARK)
if __name__=='__main__':apply(sys.argv[1])
