! Native CalculiX USER material. Return global PK2 and tensor tangent.
      subroutine flpd_adapter(amat,iel,iint,kode,elconloc,emec,
     & beta,icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,
     & iorien,pgauss,orab)
      implicit none
      character*80 amat
      integer iel,iint,kode,icmd,ielas,mi(*),nstate_,iorien
      integer i,j,k,flpd_retry_mode
      common /flpd_retry_control/ flpd_retry_mode
      save /flpd_retry_control/
      real*8 elconloc(*),emec(6),beta(6),stre(6),stiff(21)
      real*8 pgauss(3),orab(7,*),q(3,3),t(6,6),e(6),loc(6)
      real*8 sig(6),tan(6,6),glob(6,6),old(15),new(15)
      real*8 p(24)
      real*8 xstate(nstate_,mi(1),*),xstateini(nstate_,mi(1),*)
      if(kode.ne.-124.or.nstate_.lt.15) then
        write(*,*) '*ERROR FLORA_R10_PROGRESSIVE material layout'
        call exit(201)
      endif
      p=elconloc(1:24)
      if(minval(p(10:22)).le.0.d0.or.p(23).le.0.d0.or.
     & p(23).ge.1.d0.or.p(24).lt.0.d0.or.p(24).gt.2.d0) then
        write(*,*) '*ERROR FLORA_R10_PROGRESSIVE constants'
        call exit(201)
      endif
      q=0.d0
      do i=1,3
        q(i,i)=1.d0
      enddo
      if(iorien.gt.0) then
        call transformatrix(orab(1,iorien),pgauss,q)
      endif
      call flpd_transform(q,t)
      e=emec
      e(4:6)=2.d0*e(4:6)
      loc=matmul(t,e)
      old=xstateini(1:15,iint,iel)
!     Select only the Jacobian, never change committed history.
      if(nint(p(24)).eq.1.and.flpd_retry_mode.eq.2) p(24)=2.d0
      call flpd_core(p,loc,old,new,sig,tan,ielas)
      xstate(1:15,iint,iel)=new
      stre=matmul(transpose(t),sig)-beta
      if(icmd.ne.3) then
        glob=matmul(transpose(t),matmul(tan,t))
        k=0
        do j=1,6
          do i=1,j
            k=k+1
            stiff(k)=glob(i,j)
          enddo
        enddo
      endif
      end

! FLORA_R11_TANGENT: called by serial C increment driver before assembly.
      subroutine flpd_set_retry_mode(mode) bind(C,
     & name="flpd_set_retry_mode")
      use iso_c_binding, only: c_int
      implicit none
      integer(c_int),value :: mode
      integer flpd_retry_mode
      common /flpd_retry_control/ flpd_retry_mode
      save /flpd_retry_control/
      flpd_retry_mode=mode
      end

      block data flpd_retry_initial
      implicit none
      integer flpd_retry_mode
      common /flpd_retry_control/ flpd_retry_mode
      data flpd_retry_mode /0/
      end
