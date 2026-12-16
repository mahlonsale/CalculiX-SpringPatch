"""Guarded R8 fixes for ordinary linear face-to-face penalty contact (type 2).
Keep the tied (4), exponential (1), and tabular (3) branches unchanged.
The optional strict-search switch is diagnostic; default retains candidate topology
but zeroes physical force and tangent when open. Never mutate xstateini here.
"""
import re, difflib
MARK='FLORA_R8_UNILATERAL'
def once(s,pat,repl):
    hits=list(re.finditer(pat,s,re.M|re.I))
    if len(hits)!=1: raise ValueError(f'Expected one anchor, got {len(hits)}: {pat}')
    return re.sub(pat,repl,s,count=1,flags=re.M|re.I)
def after(s,pat,lines):return once(s,pat,lambda m:m.group(0)+'\n'+lines)
def before(s,pat,lines):return once(s,pat,lambda m:lines+'\n'+m.group(0))
def check(s,t):
    if MARK in s:raise ValueError('Already patched')
    if not re.search(r'^\s*subroutine\s+'+t+r'\(',s,re.M|re.I):raise ValueError('Wrong routine')
def verify(s):
    return s

def force(s):
    check(s,'springforc_f2f')
    # Clamp before strain energy and any optional explicit scaling.
    s=after(s,r'^ +stiff\(1\)\s*=\s*-springarea\(1\)\*elcon\(2,1,imat\)\*clear/kscale[ \t]*$', '''!     FLORA_R8_UNILATERAL: ordinary bearing cannot pull.
        if(int(elcon(3,1,imat)).eq.2) then
          stiff(1)=max(0.d0,stiff(1))
        endif''')
    # Suppress all shear and clear trial elastic slip on opening, including
    # the otherwise unconditional elastic predictor (ielas). The existing
    # um<=0 branch zeros CSTR and tangential displacements.
    s=before(s,r'^ +if\(um\.gt\.0\.d0\) then[ \t]*$', '''!     FLORA_R8_UNILATERAL: release open linear contact.
        if((int(elcon(3,1,imat)).eq.2).and.
     &     (stiff(1).le.0.d0)) then
          if((um.gt.0.d0).and.(nstate_.ge.9)) then
            do i=1,9
              xstate(i,1,ne0+igauss)=0.d0
            enddo
          endif
          um=0.d0
        endif''')
    # For active ordinary contact the physical nonlinear force must obey
    # the cap; retain upstream linear perturbation semantics separately.
    return verify(s)
def tangent(s):
    check(s,'springstiff_f2f')
    s=after(s,r'^ +stiff\(1\)\s*=\s*stiff\(2\)\*clear[ \t]*$', '''!     FLORA_R8_UNILATERAL: consistent derivative of max(0,-Kg).
         if((int(elcon(3,1,imat)).eq.2).and.
     &      (clear.gt.0.d0)) then
            stiff(1)=0.d0
            stiff(2)=0.d0
         endif''')
    s=before(s,r'^ +if\(um\.gt\.0\.d0\) then[ \t]*$', '''!     FLORA_R8_UNILATERAL: no tangential tangent on opening.
         if((int(elcon(3,1,imat)).eq.2).and.
     &      (stiff(1).le.0.d0)) um=0.d0''')
    return verify(s)
def generation(s):
    check(s,'gencontelem_f2f')
    # Audit how many open type-2 candidates were retained, and optionally
    # discard them, including the second-pass fallback. Do not touch xstateini.
    s=before(s,r'^ +include\s+["\']gauss\.f["\'][ \t]*$', '''      integer floraopen,florastatus
      character*8 florastrict''')
    s=before(s,r'^ +igauss=0[ \t]*$', '''!     FLORA_R8_UNILATERAL: strict search is an opt-in diagnostic.
      floraopen=0
      florastrict='0'
      call get_environment_variable('FLORA_STRICT_CONTACT',
     &     florastrict,status=florastatus)''')
    s=before(s,r'^ +if\(isol\.ne\.0\) then[ \t]*\n!\s*\n! +generation of a contact spring element', '''!     Audit candidates retained by cutback/second-pass recovery.
              if(isol.ne.0) then
                if((int(elcon(3,1,imat)).eq.2).and.
     &             (clear.gt.0.d0)) then
                  floraopen=floraopen+1
                  if(florastrict.eq.'1') isol=0
                endif
              endif''')
    # Insert before final return (guard exactly one return at line start).
    s=before(s,r'^ +return[ \t]*$', '''      if(floraopen.gt.0) write(*,*)
     &    'FLORA_R8_OPEN_CANDIDATES ',istep,iinc,icutb,iit,floraopen''')
    return verify(s)
def printaudit(s):
    check(s,'printoutcontact')
    # Summarize point stresses before resultant cancellation, once per CFN
    # request. No change to the original DAT output or force calculation.
    s=before(s,r'^ +include\s+["\']gauss\.f["\'][ \t]*$', '''      integer fln,flneg,flopen
      real*8 flp,flt,flratio,flos,flmin,flta,flca,flcp,fltn
      real*8 flon''')
    s=after(s,r'^ +area=0\.d0[ \t]*$', '''            fln=0
            flneg=0
            flopen=0
            flratio=0.d0
            flos=0.d0
            flmin=0.d0
            flta=0.d0
            flca=0.d0
            flcp=0.d0
            fltn=0.d0
            flon=0.d0''')
    s=after(s,r'^ +darea=springarea\(1,igauss\)[ \t]*$', '''!     FLORA_R8_UNILATERAL: local stress audit, before summation.
               if(prlab(ii)(1:3).eq.'CFN') then
                 fln=fln+1
                 flp=stx(4,1,i)
                 flt=sqrt(stx(5,1,i)**2+stx(6,1,i)**2)
                 flmin=min(flmin,flp)
                 flcp=flcp+max(0.d0,flp)*darea
                 fltn=fltn+max(0.d0,-flp)*darea
                 if(flp.lt.-1.d-8) flneg=flneg+1
                 if(stx(1,1,i).gt.1.d-8) then
                   flopen=flopen+1
                   flta=flta+darea
                   flon=max(flon,abs(flp))
                   flos=max(flos,flt)
                 endif
                 if(flp.gt.1.d-8) then
                   flca=flca+darea
                   flratio=max(flratio,flt/flp)
                 else
                   flos=max(flos,flt)
                 endif
               endif''')
    # before header, so existing header-driven parser is unaffected
    s=before(s,r'^ +write\(5,130\) tieset\(2,itie\).*$', '''            if(prlab(ii)(1:3).eq.'CFN') then
              write(5,*) 'FLORA_R8_POINT_AUDIT ',itie,ttime+time,
     &          fln,flneg,flopen,flmin,flratio,flos,flta,flca,
     &          flcp,fltn,flon
            endif''')
    return verify(s)
