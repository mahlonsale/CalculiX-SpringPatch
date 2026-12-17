"""Opt-in conservative overlap triangulation optimization for CCX treatmasterface.f.
Run on COPY of existing patched source: python Apply_Contact_Quadrature.py path/to/treatmasterface.f
Enable via FLORA_CONTACT_QUAD=1 after rebuilding. Original rule is retained for all
non-affine, non-convex, near-degenerate or questionable overlaps.
"""
from pathlib import Path
import re,sys,hashlib
MARK='! FLORA_R7_OVERLAP_FAN'
DECL=r'''
! FLORA_R7_OVERLAP_FAN
      integer flenvstatus,flenvlen,flj,flk,fln,flm,flnext
      logical flaff,flconv
      character*8 flenv
      real*8 fluv(2,13),flarea(13),flsum,flturn,flscale,
     &       fldelta,flsgn,flx,fly,flw,flcross,flxy(3),fltmp(3)
'''
# Fortran fixed-form source, <=72 columns. Keep native 7-point scheme and unchanged
# weight; replace only redundant centroid subdivision in convex affine overlap.
BODY=r'''
!     Exact affine slave mapping, convex polygon in slave coordinates.
!     Use n-2 triangles, each still integrated by the 7-point rule.
!     Do not change clipping/edge traversal, area guards, or other faces.
      call get_environment_variable('FLORA_CONTACT_QUAD',flenv,
     &     length=flenvlen,status=flenvstatus)
      if((flenvstatus.eq.0).and.(flenv.eq.'1').and.
     &     (nvertex.gt.3).and.(nvertex.le.13))then
        fln=nopes
        if(nopes.eq.8) fln=4
        if(nopes.eq.6) fln=3
        flscale=0.d0
        do flj=1,fln
          flnext=mod(flj,fln)+1
          do flk=1,3
            flscale=max(flscale,
     &           abs(xl2s(flk,flj)-xl2s(flk,flnext)))
          enddo
        enddo
        flaff=flscale.gt.1.d-9
!       Quadratic midside nodes must be at physical edge midpoints.
        if(nopes.eq.8.or.nopes.eq.6)then
          do flj=1,fln
            flnext=mod(flj,fln)+1
            do flk=1,3
              fldelta=xl2s(flk,flj+fln)-0.5d0*
     &             (xl2s(flk,flj)+xl2s(flk,flnext))
              if(abs(fldelta).gt.1.d-8*flscale) flaff=.false.
            enddo
          enddo
        endif
!       Four-corner mapping must be affine (parallelogram).
        if(fln.eq.4)then
          do flk=1,3
            fldelta=xl2s(flk,1)+xl2s(flk,3)-
     &           xl2s(flk,2)-xl2s(flk,4)
            if(abs(fldelta).gt.1.d-8*flscale) flaff=.false.
          enddo
        endif
        if(flaff)then
          do flj=1,nvertex
            call attachline(xl2s,pvertex(1,flj),nopes,
     &           fluv(1,flj),fluv(2,flj),xn,p,dist)
          enddo
!         Reject concave, repeated/collinear, or nearly degenerate
!         polygon vertices; fall through to original routine.
          flconv=.true.
          flsgn=0.d0
          do flj=1,nvertex
            flk=mod(flj,nvertex)+1
            flm=mod(flk,nvertex)+1
            flturn=(fluv(1,flk)-fluv(1,flj))*
     &             (fluv(2,flm)-fluv(2,flk))-
     &             (fluv(2,flk)-fluv(2,flj))*
     &             (fluv(1,flm)-fluv(1,flk))
            if(abs(flturn).lt.1.d-10) flconv=.false.
            if(flj.eq.1) flsgn=sign(1.d0,flturn)
            if(flturn*flsgn.le.0.d0) flconv=.false.
          enddo
!         Check entire polygon area and each replacement subtriangle.
          flsum=0.d0
          do flj=2,nvertex-1
            flcross=(fluv(1,flj)-fluv(1,1))*
     &           (fluv(2,flj+1)-fluv(2,1))-
     &           (fluv(2,flj)-fluv(2,1))*
     &           (fluv(1,flj+1)-fluv(1,1))
            flarea(flj)=0.5d0*abs(flcross)
            if(flarea(flj).lt.1.d-4) flconv=.false.
            flsum=flsum+flarea(flj)
          enddo
!         Original centroid fan may discard a tiny triangle. Only
!         optimize when all of its triangles would survive too.
          flx=0.d0
          fly=0.d0
          do flj=1,nvertex
            flx=flx+fluv(1,flj)
            fly=fly+fluv(2,flj)
          enddo
          flx=flx/nvertex
          fly=fly/nvertex
          do flj=1,nvertex
            flk=mod(flj,nvertex)+1
            flcross=(fluv(1,flj)-flx)*(fluv(2,flk)-fly)-
     &           (fluv(2,flj)-fly)*(fluv(1,flk)-flx)
            if(abs(flcross)*0.5d0.lt.1.d-4) flconv=.false.
          enddo
          if((fln.eq.4).and.(areaslav+flsum.gt.4.001d0))
     &         flconv=.false.
          if((fln.eq.3).and.(areaslav+flsum.gt.0.5001d0))
     &         flconv=.false.
          if(flconv)then
            do flj=2,nvertex-1
              do i=1,7
                flw=1.d0-gauss2d6(1,i)-gauss2d6(2,i)
                xil=fluv(1,1)*gauss2d6(1,i)+
     &               fluv(1,flj)*gauss2d6(2,i)+fluv(1,flj+1)*flw
                etl=fluv(2,1)*gauss2d6(1,i)+
     &               fluv(2,flj)*gauss2d6(2,i)+fluv(2,flj+1)*flw
                nintpoint=nintpoint+1
                pslavsurf(1,nintpoint)=xil
                pslavsurf(2,nintpoint)=etl
                pslavsurf(3,nintpoint)=2.d0*flarea(flj)*weight2d6(i)
              enddo
            enddo
            areaslav=areaslav+flsum
            return
          endif
        endif
      endif
!     FLORA_R7_OVERLAP_FAN end; original integration path follows.
'''

def patch(s):
    if MARK in s:raise ValueError('Already patched')
    # Anchor to the exact expected routine and original 7-point mapping.
    for a in ['subroutine treatmasterface','gauss2d6','weight2d6','call sutherland_hodgman','call attachline','areaslav=areaslav+area','do i=1,7']:
        if a.lower() not in s.lower():raise ValueError('Missing expected source marker: '+a)
    if any(len(l)>72 for l in (DECL+BODY).splitlines() if l and not l.startswith('!')):raise ValueError('Fixed-form line too long')
    t,n=re.subn(r'(?im)^\s*include\s+["\']gauss\.f["\']\s*$',lambda m:DECL+m[0],s)
    if n!=1:raise ValueError('Unexpected gauss include')
    t,n=re.subn(r'(?im)^(\s*if\(nvertex\.lt\.3\)\s*return\s*)$',lambda m:m[0]+'\n'+BODY,t)
    if n!=1:raise ValueError('Unexpected clipped polygon guard')
    return t

def main():
    if len(sys.argv)!=2:raise SystemExit(__doc__)
    p=Path(sys.argv[1]);raw=p.read_bytes();s=raw.decode('latin1');t=patch(s);bak=p.with_name(p.name+'.before_FLORA_R7_QUAD')
    if bak.exists():raise SystemExit('Backup exists; no changes.')
    bak.write_bytes(raw);p.write_bytes(t.encode('latin1'));print('Patched source only. Before:',hashlib.sha256(raw).hexdigest(),'After:',hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
