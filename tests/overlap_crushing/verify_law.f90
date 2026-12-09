program verify
  implicit none
  integer i,ks
  real(8) d,p,t,w,pm,pp,tm,wm,tp,wp,h,p2,t2,w2,err,errw
  h=1d-8
  err=0d0;errw=0d0
  do i=0,150000
     d=-.01d0+i*1d-5
     call floracrushing(d,1000d0,1,p,t,w)
     call floracrushing(d-h,1000d0,1,pm,tm,wm)
     call floracrushing(d+h,1000d0,1,pp,tp,wp)
     err=max(err,abs((pp-pm)/(2*h)-t)/max(1d0,abs(t)))
     errw=max(errw,abs((wp-wm)/(2*h)-p)/max(1d0,abs(p)))
     if(t.le.0) stop 1
     if(d.le..0019d0.and.abs(p-1000*d).gt.1d-10) stop 2
     do ks=1,100,99
       call floracrushing(d,1000d0,ks,p2,t2,w2)
       if(abs(p2*ks-p).gt.1d-9.or.abs(t2*ks-t).gt.1d-9.or.abs(w2*ks-w).gt.1d-9) stop 3
     enddo
  enddo
  print *, 'Max relative FD tangent error:',err
  print *, 'Max relative FD energy derivative error:',errw
  if(err.gt.1d-4.or.errw.gt.1d-4) stop 4
  call floracrushing(.004d0,1000d0,1,p,t,w)
  if(abs(p-2.25d0).gt.1d-10.or.abs(t-125d0).gt.1d-10) stop 5
  call floracrushing(.2d0,1000d0,1,p,t,w)
  if(abs(p-9.5d0).gt.1d-10.or.abs(t-100d0).gt.1d-10) stop 6
  print *, 'PASS: 150001 sampled points, positive tangent, linear low branch, scaling and energy.'
end program
