! FLORA_R10_PROGRESSIVE: experimental orthotropic compliance damage.
! Work-conjugate engineering strain (11,22,33,12,13,23).
! Props: C11,C12,C22,C13,C23,C33,G12,G13,G23;
! T1,T2,T3,C1,C2,C3,S12,S13,S23; h; duct T,C,S; floor; mode.
! States: nine irreversible effective stress histories, six damage.
! Mode 0 elastic with screening; 1 symmetric approximate Jacobian;
! 2 damaged secant Jacobian. No mutation of committed input state.
      subroutine flpd_core(p,e,old,new,sig,tan,freeze)
      implicit none
      real*8 p(24),e(6),old(15),new(15),sig(6),tan(6,6)
      real*8 c0(6,6),s0(3,3),s(3,3),cd(6,6),q(6),rat(9)
      real*8 z,alpha,expo,rr,dr,ret(6),da(6),jac(6,6)
      real*8 drr,amin,sgn,grad(6),aa,vec(6),scale
      integer freeze,i,j,k,m,mode,owner(6)
      c0=0.d0
      c0(1,1)=p(1)
      c0(1,2)=p(2)
      c0(2,1)=p(2)
      c0(2,2)=p(3)
      c0(1,3)=p(4)
      c0(3,1)=p(4)
      c0(2,3)=p(5)
      c0(3,2)=p(5)
      c0(3,3)=p(6)
      do i=4,6
        c0(i,i)=p(i+3)
      enddo
      q=matmul(c0,e)
      do i=1,3
        rat(i)=max(0.d0,q(i)/p(9+i))
        rat(i+3)=max(0.d0,-q(i)/p(12+i))
        rat(i+6)=abs(q(i+3))/p(15+i)
      enddo
      new=old
      if(freeze.eq.0) new(1:9)=max(old(1:9),rat)
      mode=nint(p(24))
      ret=1.d0
      da=0.d0
      owner=0
      cd=c0
      if(mode.eq.0) then
        new(10:15)=0.d0
        sig=q
        tan=c0
        return
      endif
!     Each mode contributes positive compliance. For the same axis,
!     the greater damage of the tension and compression modes governs.
      do m=1,9
        if(m.le.3) then
          i=m
          alpha=p(19)/(25.d0*p(20))
        elseif(m.le.6) then
          i=m-3
          alpha=p(19)/(25.d0*p(21))
        else
          i=m-3
          alpha=p(19)/(25.d0*p(22))
        endif
        z=new(m)
        if(z.le.1.d0) cycle
        expo=exp(-alpha*(z-1.d0))
        rr=p(23)+(1.d0-p(23))*expo/z
        dr=-(1.d0-p(23))*expo*(alpha/z+1.d0/(z*z))
        if(rr.lt.ret(i)) then
          ret(i)=rr
          owner(i)=m
          da(i)=0.d0
          if(freeze.eq.0.and.rat(m).gt.old(m)) then
            da(i)=-dr/(c0(i,i)*rr*rr)
          endif
        endif
      enddo
      new(10:15)=1.d0-ret
      if(all(ret.eq.1.d0)) then
        sig=q
        tan=c0
        return
      endif
!     Compliance C_d^-1 = C_0^-1 + positive diagonal increments.
!     This guarantees a positive frozen-state stiffness and decreasing
!     elastic stored energy at fixed strain as damage grows.
      call flpd_inv3(c0(1:3,1:3),s0)
      s=s0
      do i=1,3
        s(i,i)=s(i,i)+(1.d0/ret(i)-1.d0)/c0(i,i)
      enddo
      call flpd_inv3(s,cd(1:3,1:3))
      do i=4,6
        cd(i,i)=ret(i)*c0(i,i)
      enddo
      sig=matmul(cd,e)
      tan=cd
      if(mode.eq.2.or.freeze.ne.0) return
!     Exact local derivative generally lacks major symmetry because
!     damage is driven by effective (undamaged) stress. CCX accepts
!     symmetric material tangent; use symmetric part as quasi-Newton.
      jac=cd
      do i=1,6
        m=owner(i)
        if(m.eq.0.or.da(i).eq.0.d0) cycle
        sgn=1.d0
        if(m.ge.4.and.m.le.6) sgn=-1.d0
        if(m.ge.7.and.q(i).lt.0.d0) sgn=-1.d0
        grad=sgn*c0(i,:)/p(9+m)
        vec=cd(:,i)*sig(i)*da(i)
        do j=1,6
          do k=1,6
            jac(j,k)=jac(j,k)-vec(j)*grad(k)
          enddo
        enddo
      enddo
      tan=0.5d0*(jac+transpose(jac))
      end

      subroutine flpd_inv3(a,b)
      implicit none
      real*8 a(3,3),b(3,3),det
      b(1,1)=a(2,2)*a(3,3)-a(2,3)*a(3,2)
      b(2,2)=a(1,1)*a(3,3)-a(1,3)*a(3,1)
      b(3,3)=a(1,1)*a(2,2)-a(1,2)*a(2,1)
      b(1,2)=a(1,3)*a(3,2)-a(1,2)*a(3,3)
      b(1,3)=a(1,2)*a(2,3)-a(1,3)*a(2,2)
      b(2,3)=a(2,1)*a(1,3)-a(1,1)*a(2,3)
      b(2,1)=b(1,2)
      b(3,1)=b(1,3)
      b(3,2)=b(2,3)
      det=sum(a(1,:)*b(:,1))
      if(det.le.0.d0) stop 'FLORA_R10 nonpositive compliance'
      b=b/det
      end

      subroutine flpd_transform(q,t)
!     q columns = local axes in global coordinates. Build strain map.
      implicit none
      real*8 q(3,3),t(6,6),a(3,3),b(3,3)
      integer i,j,k,ii(6),jj(6)
      data ii/1,2,3,1,1,2/,jj/1,2,3,2,3,3/
      do k=1,6
        a=0.d0
        i=ii(k)
        j=jj(k)
        if(i.eq.j) then
          a(i,j)=1.d0
        else
          a(i,j)=0.5d0
          a(j,i)=0.5d0
        endif
        b=matmul(transpose(q),matmul(a,q))
        do i=1,6
          t(i,k)=b(ii(i),jj(i))
          if(i.gt.3) t(i,k)=2.d0*t(i,k)
        enddo
      enddo
      end
