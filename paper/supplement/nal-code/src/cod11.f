c	Has various diss options
c	27.8.94  It was messed by including in RUKU the modification
c	that equate p,t to 1 for first 5 vcycles or 100 nt.  This failed
C	Mach 50 case.  It worked again when reverted back to old scheme.
c	This version has the restored version in RUKU.
c	The error psy/psi in new avres is also to be checked.
      subroutine avgres
c
c**   implicit residual smoothing
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
      include 'consti.h'
      include 'const.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'orga.h'
      dimension d(imax,kmax)
c
c********** residue smoothing in i diresction
c
      if (irs.eq.0) call coefsm_old
      if (irs.eq.1) call coefsm_new
c          write (6,*) 'und die epsx '
c          write (6,'(3(i5,f13.6))')  (i,epsx(i,3),i=2,il) 
c
      do 10 j=2,kl
      d (1,j) = 0.0
      resir (1,j) = 0.0
      resiru(1,j) = 0.0
      resirw(1,j) = 0.0
  10  resire(1,j) = 0.0
c
      do 20 i=2,il
      im      = i-1
      do 20 j=2,kl
      am      = epsx(i,j)
c     am      = epsx
      tt       = 1./(1.+am+am-am*d(i-1,j))
      d(i,j)  = tt*am
      resir (i,j) = tt*(resir (i,j) + am*resir (im,j))
      resiru(i,j) = tt*(resiru(i,j) + am*resiru(im,j))
      resirw(i,j) = tt*(resirw(i,j) + am*resirw(im,j))
  20  resire(i,j) = tt*(resire(i,j) + am*resire(im,j))
      i       = il
      do 40 ii=3,il
      i       = i-1
      ip      = i+1
      do 40  j=2,kl
      resir (i,j) = resir (i,j) + d(i,j)*resir (ip,j)
      resiru(i,j) = resiru(i,j) + d(i,j)*resiru(ip,j)
      resirw(i,j) = resirw(i,j) + d(i,j)*resirw(ip,j)
  40  resire(i,j) = resire(i,j) + d(i,j)*resire(ip,j)
c
c********** solution of tridiagonal systems in y-direction
c
      do 100 i=2,il
      d (i,1) = 0.0
      resir (i,1) = 0.0
      resiru(i,1) = 0.0
      resirw(i,1) = 0.0
  100 resire(i,1) = 0.0
c
      do 200 j=2,kl
      jm      = j-1
      do 200 i=2,il
      am      = epsy(i,j)
c     am      = epsy
      tt      = 1./(1.+am+am-am*d(i,jm))
      d(i,j)  = tt*am
      resir (i,j) = tt*(resir (i,j) + am*resir (i,jm))
      resiru(i,j) = tt*(resiru(i,j) + am*resiru(i,jm))
      resirw(i,j) = tt*(resirw(i,j) + am*resirw(i,jm))
  200 resire(i,j) = tt*(resire(i,j) + am*resire(i,jm))
      j       = kl
      do 400 jj=3,kl
      j       = j-1
      jp      = j+1
      do 400 i=2,il
      resir (i,j) = resir (i,j) + d(i,j)*resir (i,jp)
      resiru(i,j) = resiru(i,j) + d(i,j)*resiru(i,jp)
      resirw(i,j) = resirw(i,j) + d(i,j)*resirw(i,jp)
  400 resire(i,j) = resire(i,j) + d(i,j)*resire(i,jp)
      end
C***
C***
C***
      subroutine bcond2 (ibc)
      include 'param.h'
      include 'orga.h'
      include 'const.h'
      include 'consti.h'
      include 'flow1.h'
      character*15 form
      character*6 ibc
      common /wform/ form
c     write(6,*)'BCOND-lvl,nt,ntmax',lvl,nt,ntmax
      do 9999 k=1,klp1
      do 9999 i=1,ilp1
      if (p(i,k).lt.1.e-20)write(6,*)'p zero in bcond2,i,k',i,k
      if (t(i,k).lt.1.e-20)write(6,*)'t zero in bcond2,i,k',i,k
9999  if (r(i,k,lvl).lt.1.e-20)write(6,*)'ro zer in bcond2 i,k, ',i,k
      do 10 lb =1,4
      do 10 ns=1,nseg(nb,lb)
      lbeg = lbijk(nb,lb,0)
      if(ns.gt.1) lbeg =lend+1
      lend = lbijk(nb,lb,ns)
      lbt = lbtyp(nb,lb,ns)
      if(lbt.ge. 500) then
         if (lbt.eq.501) then
                 if (ibc(1:1).eq.'i')            call inflow
         else if (lbt.eq.502) then
                        if (ibc(2:2).eq.'o')     call outflow
         else
                        if (ibc(3:3).eq.'f')     call farfield
         endif
      elseif(lbt.ge. 400) then
                          lbt = lbt - 400
                        if (ibc(4:4).eq.'s')     call symm(lbt)
      elseif(lbt.ge. 300) then
                         if (ibc(5:5).eq.'w')     call wallx
      elseif(lbt.ge. 100) then
                        if (ibc(6:6).eq.'c')       call cut
      endif
  10  continue
      return
      end
C***
C***
C***
      subroutine bio5 (crw,ikan,imax,kmax,r,ru,rw,re,eps)
c      include 'implicit.h'
      dimension      r(imax,kmax),ru(imax,kmax),rw(imax,kmax),
     &               re(imax,kmax),eps(imax,kmax)
      character*5 crw
      if (crw(1:4).eq.'read' ) read  (ikan) r,ru,rw,re,eps
      if (crw(1:5).eq.'write') write (ikan) r,ru,rw,re,eps
      end
C***
C***
C***
      subroutine bio7 (crw,ikan,imax,kmax,im1,km1,
     &                 xc,zc,sx1,sz1,sx3,sz3,vol)
c      include 'implicit.h'
      dimension      xc(imax,kmax),zc(imax,kmax),
     &               sx1(im1,2:km1),sz1(im1,2:km1),
     &               sx3(2:im1,km1),sz3(2:im1,km1),
     &               vol(2:im1,2:km1)
      character*5 crw
      if (crw(1:4).eq.'read' ) read  (ikan) xc,zc,sx1,sz1,sx3,sz3,vol
      if (crw(1:5).eq.'write') write (ikan) xc,zc,sx1,sz1,sx3,sz3,vol
      end
C***
C***
C***
      subroutine cent2
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'flow2.h'
      include 'meshc.h'
      include 'headc.h'
      include 'erase.h'
      dimension  xb(ikmax),zb(ikmax)
      dimension x(imax,kmax),z(imax,kmax)
      equivalence (xb,rb),(zb,rub)
      equivalence (x,ru0),(z,rw0)
      do 10 k=2,kl
      do 10 i=2,il
      xc(i,k) = 0.25 * ( x(i,k) + x(i-1,k) + x(i,k-1) + x(i-1,k-1) )
      zc(i,k) = 0.25 * ( z(i,k) + z(i-1,k) + z(i,k-1) + z(i-1,k-1) )
   10 continue
      lb=1
      do 15 ns=1,nseg(nb,lb)
      lbeg = 2
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      if (lend.gt.kl) lend=kl
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.ge.5) then
         do 12  k=lbeg,lend
         xc(1,k) = 2. * xc(2,k) - xc(3,k)
         zc(1,k) = 2. * zc(2,k) - zc(3,k)
  12     continue
      elseif(lbt.ge.1) then
         do 13  k=lbeg,lend
         xx = 0.50 * ( x(1,k) + x(1,k-1) )
         zz = 0.50 * ( z(1,k) + z(1,k-1) )
         fak     = 2. * ( sx1(1,k) * (xx - xc(2,k))
     &                  + sz1(1,k) * (zz - zc(2,k)) )
         fak = fak / (  sx1(1,k) * sx1(1,k) + sz1(1,k) * sz1(1,k)  )
         xc(1,k) = xc(2,k) + fak * sx1(1,k)
         zc(1,k) = zc(2,k) + fak * sz1(1,k)
  13     continue
      else
         do 14  k=lbeg,lend
         xc(1,k) = 1.e+10
         zc(1,k) = 1.e+10
  14     continue
      endif
  15  continue
      lb=2
      do 20 ns=1,nseg(nb,lb)
      lbeg = 2
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      if (lend.gt.kl) lend=kl
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.ge.5) then
         do 17  k=lbeg,lend
         xc(ilp1,k) = 2. * xc(il,k) - xc(il-1,k)
         zc(ilp1,k) = 2. * zc(il,k) - zc(il-1,k)
  17     continue
      elseif(lbt.ge.1) then
         do 18  k=lbeg,lend
         xx = 0.50 * ( x(il,k) + x(il,k-1) )
         zz = 0.50 * ( z(il,k) + z(il,k-1) )
         fak     = 2. * ( sx1(il,k) * (xx - xc(il,k))
     &                  + sz1(il,k) * (zz - zc(il,k)) )
         fak = fak / (  sx1(il,k) * sx1(il,k) + sz1(il,k) * sz1(il,k) )
         xc(ilp1,k) = xc(il,k) + fak * sx1(il,k)
         zc(ilp1,k) = zc(il,k) + fak * sz1(il,k)
  18     continue
      else
         do 19  k=lbeg,lend
         xc(ilp1,k) = 1.e+10
         zc(ilp1,k) = 1.e+10
  19     continue
      endif
  20  continue
      lb=3
      do 35 ns=1,nseg(nb,lb)
      lbeg = 2
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      if (lend.gt.il) lend=il
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.ge.5) then
         do 32  i=lbeg,lend
         xc(i,1) = 2. * xc(i,2) - xc(i,3)
         zc(i,1) = 2. * zc(i,2) - zc(i,3)
  32     continue
      elseif(lbt.ge.1) then
         do 33  i=lbeg,lend
         xx = 0.50 * ( x(i,1) + x(i-1,1) )
         zz = 0.50 * ( z(i,1) + z(i-1,1) )
         fak     = 2. * ( sx3(i,1) * (xx - xc(i,2))
     &                  + sz3(i,1) * (zz - zc(i,2)) )
         fak = fak / (  sx3(i,1) * sx3(i,1) + sz3(i,1) * sz3(i,1) )
         xc(i,1) = xc(i,2) + fak * sx3(i,1)
         zc(i,1) = zc(i,2) + fak * sz3(i,1)
  33     continue
      else
         do 34  i=lbeg,lend
         xc(i,1) = 1.e+10
         zc(i,1) = 1.e+10
  34     continue
      endif
  35  continue
      lb=4
      do 40 ns=1,nseg(nb,lb)
      lbeg = 2
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      if (lend.gt.il) lend=il
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.ge.5) then
         do 37  i=lbeg,lend
         xc(i,klp1) = 2. * xc(i,kl) - xc(i,kl-1)
         zc(i,klp1) = 2. * zc(i,kl) - zc(i,kl-1)
  37     continue
      elseif(lbt.ge.1) then
         do 38  i=lbeg,lend
         xx = 0.25 * ( x(i,kl) + x(i-1,kl) )
         zz = 0.25 * ( z(i,kl) + z(i-1,kl) )
         fak     = 2. * ( sx3(i,kl) * (xx - xc(i,kl))
     &                  + sz3(i,kl) * (zz - zc(i,kl)) )
         fak = fak / (  sx3(i,kl) * sx3(i,kl) + sz3(i,kl) * sz3(i,kl) )
         xc(i,klp1) = xc(i,kl) + fak * sx3(i,kl)
         zc(i,klp1) = zc(i,kl) + fak * sz3(i,kl)
  38     continue
      else
         do 39  i=lbeg,lend
         xc(i,klp1) = 1.e+10
         zc(i,klp1) = 1.e+10
  39     continue
      endif
  40  continue
      xc(1,1)       = xc(1,2)     + xc(2,1)     - xc(2,2)
      zc(1,1)       = zc(1,2)     + zc(2,1)     - zc(2,2)
      xc(1,klp1)    = xc(1,kl)    + xc(2,klp1)  - xc(2,kl)
      zc(1,klp1)    = zc(1,kl)    + zc(2,klp1)  - zc(2,kl)
      xc(ilp1,1)    = xc(ilp1,2)  + xc(il,1)    - xc(il,2)
      zc(ilp1,1)    = zc(ilp1,2)  + zc(il,1)    - zc(il,2)
      xc(ilp1,klp1) = xc(ilp1,kl) + xc(il,klp1) - xc(il,kl)
      zc(ilp1,klp1) = zc(ilp1,kl) + zc(il,klp1) - zc(il,kl)
      lb=1
      do 50 ns=1,nseg(nb,lb)
      lbeg = lbijk(nb,lb,0)
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.eq.4) then
         do 51  k=lbeg,lend
         kk = k
         k1 = min0(k,kl)
         if(k.eq.1) kk=2
         if(k.eq.klp1) kk=kl
         fak = 2. * ( sx1(1,kk) * ( x(1,k1) - xc(2,k) )
     &              + sz1(1,kk) * ( z(1,k1) - zc(2,k) ) )
         fak = fak / ( sx1(1,kk) * sx1(1,kk) + sz1(1,kk) * sz1(1,kk) )
         xc(1,k) = xc(2,k) + fak * sx1(1,kk)
         zc(1,k) = zc(2,k) + fak * sz1(1,kk)
  51     continue
      endif
  50  continue
      lb=2
      do 55 ns=1,nseg(nb,lb)
      lbeg = lbijk(nb,lb,0)
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.eq.4) then
         do 56  k=lbeg,lend
         kk = k
         k1 = min0(k,kl)
         if(k.eq.1) kk=2
         if(k.eq.klp1) kk=kl
         fak = 2. * ( sx1(il,kk) * ( x(il,k1) - xc(il,k) )
     &              + sz1(il,kk) * ( z(il,k1) - zc(il,k) ) )
         fak = fak / ( sx1(il,kk)*sx1(il,kk) + sz1(il,kk)*sz1(il,kk))
         xc(ilp1,k) = xc(il,k) + fak * sx1(il,kk)
         zc(ilp1,k) = zc(il,k) + fak * sz1(il,kk)
  56     continue
      endif
  55  continue
      lb=3
      do 70 ns=1,nseg(nb,lb)
      lbeg = lbijk(nb,lb,0)
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.eq.4) then
         do 71  i=lbeg,lend
         ii = i
         i1 = min0(i,il)
         if(i.eq.1) ii=2
         if(i.eq.ilp1) ii=il
         fak = 2. * ( sx3(ii,1) * ( x(i1,1) - xc(i,2) )
     &              + sz3(ii,1) * ( z(i1,1) - zc(i,2)) )
         fak = fak / (  sx3(ii,1) * sx3(ii,1) + sz3(ii,1) * sz3(ii,1) )
         xc(i,1) = xc(i,2) + fak * sx3(ii,1)
         zc(i,1) = zc(i,2) + fak * sz3(ii,1)
  71     continue
      endif
  70  continue
      lb=4
      do 75 ns=1,nseg(nb,lb)
      lbeg = lbijk(nb,lb,0)
      if(ns.gt.1) lbeg = lend+1
      lend = lbijk(nb,lb,ns)
      lbt = lbtyp(nb,lb,ns) / 100
      if(lbt.eq.4) then
         do 76  i=lbeg,lend
         ii = i
         i1 = min0(i,il)
         if(i.eq.1) ii=2
         if(i.eq.ilp1) ii=il
         fak = 2. * ( sx3(ii,kl) * ( x(i1,kl) - xc(i,kl) )
     &              + sz3(ii,kl) * ( z(i1,kl) - zc(i,kl) ) )
         fak = fak / ( sx3(ii,kl)*sx3(ii,kl) + sz3(ii,kl)*sz3(ii,kl) )
         xc(i,klp1) = xc(i,kl) + fak * sx3(ii,kl)
         zc(i,klp1) = zc(i,kl) + fak * sz3(ii,kl)
  76     continue
      endif
  75  continue
      do 99 lb=1,4
         ladd = ((nb-1)*4 + lb-1)*ikcut +1
         goto (86,88,94,96), lb
  86     continue
         do 87 k=1,klp1
         xb(k) = xc(2,k)
         zb(k) = zc(2,k)
  87     continue
         goto 98
  88     continue
         do 89 k=1,klp1
         xb(k) = xc(il,k)
         zb(k) = zc(il,k)
  89     continue
         goto 98
  94     continue
         do 95 i=1,ilp1
         xb(i) = xc(i,2)
         zb(i) = zc(i,2)
  95     continue
         goto 98
  96     continue
         do 97 i=1,ilp1
         xb(i) = xc(i,kl)
         zb(i) = zc(i,kl)
  97     continue
  98     continue
cray         call putwa (ifbc,xb(1),ladd,ikcut)
         if (lb.le.2) idim= klb(nb)+1
         if (lb.ge.3) idim= ilb(nb)+1
      is= lanf(nb,lb)
      call put(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
  99  continue
      return
      end
C***
C***
C***
      subroutine centex
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'meshc.h'
      include 'headc.h'
      include 'erase.h'
      dimension  xb(ikmax),zb(ikmax)
      equivalence (xb,rb),(zb,rub)
      ladold = 0
      irflo= 0
      do 100 n=1,2
      if (irflo.ne.ifgeo) then
        irflo = ifgeo
        iwflo = idatf
      else
        irflo = idatf
        iwflo = ifgeo
      endif
      rewind irflo
      rewind iwflo
      do 100 nb=1,nbmax
      if (nvcycl.eq.0) write(6,*) 'centex n/nb ',n,nb
cray      ll   = length(iwflo)
      il   = ilb(nb)
      kl   = klb(nb)
      ilp1 = il+1
      klp1 = kl+1
cray     ll   = length(irflo)
      do 40 lb=1,4
      do 40 ns=1,nseg(nb,lb)
      if (nvcycl.eq.0) write(6,*) 'lb/ns ',lb,ns
      lbt = lbtyp(nb,lb,ns)
      if (lbt.lt.100) then
         ms1 = 1 - 2*mod(lbt,10)
         lbeg = lbijk(nb,lb,0)
         if(ns.gt.1) lbeg = lbijk(nb,lb,ns-1)+1
         lend = lbijk(nb,lb,ns)
         nnb = neibor(nb,lb,ns,1)
         nlb = neibor(nb,lb,ns,2)
         lsb = neibor(nb,lb,ns,3)
         laddr = ((nnb-1)*4+(nlb-1))*ikcut + 1
         if (laddr.ne.ladold) then
         if (nlb.le.2) idim= klb(nnb)+1
         if (nlb.ge.3) idim= ilb(nnb)+1
      is= lanf(nnb,nlb)
cray            call getwa(ifbc,xb(1),laddr,ikcut)
      call get(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
      write(6,*) '  get     '
            ladold = laddr
         endif
         goto (20,22,28,30), lb
  20     continue
         do 21 k=lbeg,lend
         l = lsb + ms1*(k-lbeg)
         if(xb(l)+zb(l).lt. 1.e+06) then
            xc(1,k) = xb(l)
            zc(1,k) = zb(l)
         endif
  21     continue
         goto 35
  22     continue
         do 23 k=lbeg,lend
         l = lsb + ms1*(k-lbeg)
         if(xb(l)+zb(l).lt. 1.e+06) then
            xc(ilp1,k) = xb(l)
            zc(ilp1,k) = zb(l)
         endif
  23     continue
         goto 35
  28     continue
         do 29 i=lbeg,lend
         l = lsb + ms1*(i-lbeg)
         if(xb(l)+zb(l).lt. 1.e+06) then
            xc(i,1) = xb(l)
            zc(i,1) = zb(l)
         endif
  29     continue
         goto 35
  30     continue
         do 31 i=lbeg,lend
         l = lsb + ms1*(i-lbeg)
         if(xb(l)+zb(l).lt. 1.e+06) then
            xc(i,klp1) = xb(l)
            zc(i,klp1) = zb(l)
         endif
  31     continue
  35  continue

      endif
  40  continue
      if (n.lt.2) then
      do 99 lb=1,4
         ladd = ((nb-1)*4 + lb-1)*ikcut +1
         goto (86,88,94,96), lb
  86     continue
         do 87 k=1,klp1
         xb(k) = xc(2,k)
         zb(k) = zc(2,k)
  87     continue
         goto 98
  88     continue
         do 89 k=1,klp1
         xb(k) = xc(il,k)
         zb(k) = zc(il,k)
  89     continue
         goto 98
  94     continue
         do 95 i=1,ilp1
         xb(i) = xc(i,2)
         zb(i) = zc(i,2)
  95     continue
         goto 98
  96     continue
         do 97 i=1,ilp1
         xb(i) = xc(i,kl)
         zb(i) = zc(i,kl)
  97     continue
  98     continue
cray         call putwa(ifbc,xb(1),ladd,ikcut)
         if (lb.le.2) idim= klb(nb)+1
         if (lb.ge.3) idim= ilb(nb)+1
      is= lanf(nb,lb)
      call put(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
  99    continue
      else
      endif
 100  continue
cray      ll = length(ifgeo)
      rewind ifgeo
      rewind idatf
      return
      end
C***
C***
C***
      subroutine charid (pchar)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      character*72 pchar
      dimension nd(10)
      dimension nm(5)
      i= 0
      do 20 la= 1,5
        nm(la)= 0
        ni   = 0
        nl   = 0
10      continue
        i= i+1
        if (i.gt.72) goto 21
        n= index('0123456789',pchar(i:i))
        if (n.eq.0.and.nl.eq.0) goto 10
        if (n.eq.0.and.nl.ne.0) then
            do 1 ip= 1,ni
            nm(la)= nm(la)+ 10**(ni-ip)*nd(ip)
1           continue
            goto 20
        else
            ni= ni+1
            nd(ni)= n-1
            nl= 1
            goto 10
        endif
20    continue
21    continue
      if (pchar(1:3).eq.'ilb'   )ilb   (nm(1))                  = nm(2)
      if (pchar(1:3).eq.'klb'   )klb   (nm(1))                  = nm(2)
      if (pchar(1:4).eq.'nson'  )nson  (nm(1))                  = nm(2)
      if (pchar(1:5).eq.'nseg'  )nseg  (nm(1),nm(2))            = nm(3)
      if (pchar(1:5).eq.'lbijk' )lbijk (nm(1),nm(2),nm(3))      = nm(4)
      if (pchar(1:5).eq.'lbtyp' )lbtyp (nm(1),nm(2),nm(3))      = nm(4)
      if (pchar(1:6).eq.'neibor')neibor(nm(1),nm(2),nm(3),nm(4))= nm(5)
      if (pchar(1:3).eq.'ILB'   )ilb   (nm(1))                  = nm(2)
      if (pchar(1:3).eq.'KLB'   )klb   (nm(1))                  = nm(2)
      if (pchar(1:4).eq.'NSON'  )nson  (nm(1))                  = nm(2)
      if (pchar(1:5).eq.'NSEG'  )nseg  (nm(1),nm(2))            = nm(3)
      if (pchar(1:5).eq.'LBIJK' )lbijk (nm(1),nm(2),nm(3))      = nm(4)
      if (pchar(1:5).eq.'LBTYP' )lbtyp (nm(1),nm(2),nm(3))      = nm(4)
      if (pchar(1:6).eq.'NEIBOR')neibor(nm(1),nm(2),nm(3),nm(4))= nm(5)
      end
C***
C***
C***
c     subroutine coarse
      subroutine coarse_new
c  This is new version with restricted restriction.
      include 'param.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      rewind kanflo
cray      ll = length (kanflo)
      klp1f=klp1
      ilp1f=ilp1
      inode=inode/2+1
      knode=knode/2+1
      lc=lvl-1
      lf=lvl
      kl=knode
      il=inode
      ilp1=il+1
      klp1=kl+1
      iba=iba/2+1
      ibe=ibe/2+1
c
      do 10 kn=2,kl
      k=kn*2-1
      do 10 in=2,il
      i=in*2-1
      vol1=vol(i,k,lf)
      vol2=vol(i,k-1,lf)
      vol3=vol(i-1,k-1,lf)
      vol4=vol(i-1,k,lf)
      volc=vol1+vol2+vol3+vol4
      r  (in,kn,lc)=(r  (i , k  ,lf)*vol1+r  (i  ,k-1,lf)*vol2+
     &               r  (i-1,k-1,lf)*vol3+r  (i-1,k  ,lf)*vol4)/volc
      ru (in,kn,lc)=(ru (i  ,k  ,lf)*vol1+ru (i  ,k-1,lf)*vol2+
     &               ru (i-1,k-1,lf)*vol3+ru (i-1,k  ,lf)*vol4)/volc
      rw (in,kn,lc)=(rw (i  ,k  ,lf)*vol1+rw (i  ,k-1,lf)*vol2+
     &               rw (i-1,k-1,lf)*vol3+rw (i-1,k  ,lf)*vol4)/volc
      re (in,kn,lc)=(re (i  ,k  ,lf)*vol1+re (i  ,k-1,lf)*vol2+
     &               re (i-1,k-1,lf)*vol3+re (i-1,k  ,lf)*vol4)/volc
      eps(in,kn,lc)=(eps(i  ,k  ,lf)*vol1+eps(i  ,k-1,lf)*vol2+
     &               eps(i-1,k-1,lf)*vol3+eps(i-1,k  ,lf)*vol4)/volc
      resir (in,kn)=resir (i,k)+resir (i,k-1)+
     &                          resir (i-1,k-1)+resir (i-1,k)
      resiru(in,kn)=resiru(i,k)+resiru(i,k-1)+
     &                          resiru(i-1,k-1)+resiru(i-1,k)
      resirw(in,kn)=resirw(i,k)+resirw(i,k-1)+
     &                          resirw(i-1,k-1)+resirw(i-1,k)
      resire(in,kn)=resire(i,k)+resire(i,k-1)+
     &                          resire(i-1,k-1)+resire(i-1,k)
      p(in,kn)=p(i,k)+p(i,k-1)+p(i-1,k-1)+p(i-1,k)
10    continue
      r  (1,1,lc)      = r  (1,1,lf)
      r  (1,klp1,lc)   = r  (1,klp1f,lf)
      r  (ilp1,1,lc)   = r  (ilp1f,1,lf)
      r  (ilp1,klp1,lc)= r  (ilp1f,klp1f,lf)
      ru (1,1,lc)      = ru (1,1,lf)
      ru (1,klp1,lc)   = ru (1,klp1f,lf)
      ru (ilp1,1,lc)   = ru (ilp1f,1,lf)
      ru (ilp1,klp1,lc)= ru (ilp1f,klp1f,lf)
      rw (1,1,lc)      = rw (1,1,lf)
      rw (1,klp1,lc)   = rw (1,klp1f,lf)
      rw (ilp1,1,lc)   = rw (ilp1f,1,lf)
      rw (ilp1,klp1,lc)= rw (ilp1f,klp1f,lf)
      re (1,1,lc)      = re (1,1,lf)
      re (1,klp1,lc)   = re (1,klp1f,lf)
      re (ilp1,1,lc)   = re (ilp1f,1,lf)
      re (ilp1,klp1,lc)= re (ilp1f,klp1f,lf)
      eps(1,1,lc)      = eps(1,1,lf)
      eps(1,klp1,lc)   = eps(1,klp1f,lf)
      eps(ilp1,1,lc)   = eps(ilp1f,1,lf)
      eps(ilp1,klp1,lc)= eps(ilp1f,klp1f,lf)
      p  (1,1)      = p  (1,1)
      p  (1,klp1)   = p  (1,klp1f)
      p  (ilp1,1)   = p  (ilp1f,1)
      p  (ilp1,klp1)= p  (ilp1f,klp1f)
      do 83 i=2,il
      r  (i,1,lc)    = 0.5 * (r  (2*i-2,1,lf) + r  (2*i-1,1,lf))
      ru (i,1,lc)    = 0.5 * (ru (2*i-2,1,lf) + ru (2*i-1,1,lf))
      rw (i,1,lc)    = 0.5 * (rw (2*i-2,1,lf) + rw (2*i-1,1,lf))
      re (i,1,lc)    = 0.5 * (re (2*i-2,1,lf) + re (2*i-1,1,lf))
      eps(i,1,lc)    = 0.5 * (eps(2*i-2,1,lf) + eps(2*i-1,1,lf))
      p  (i,1)       = 0.5 * (p  (2*i-2,1) + p  (2*i-1,1))
      r  (i,klp1,lc) = 0.5 * (r  (2*i-2,klp1f,lf)+r  (2*i-1,klp1f,lf))
      ru (i,klp1,lc) = 0.5 * (ru (2*i-2,klp1f,lf)+ru (2*i-1,klp1f,lf))
      rw (i,klp1,lc) = 0.5 * (rw (2*i-2,klp1f,lf)+rw (2*i-1,klp1f,lf))
      re (i,klp1,lc) = 0.5 * (re (2*i-2,klp1f,lf)+re (2*i-1,klp1f,lf))
      eps(i,klp1,lc) = 0.5 * (eps(2*i-2,klp1f,lf)+eps(2*i-1,klp1f,lf))
      p  (i,klp1)    = 0.5 * (p  (2*i-2,klp1f)+p  (2*i-1,klp1f))
 83   continue
      do 84 k=2,kl
      r  (1,k,lc)    = 0.5 * (r  (1,2*k-2,lf) + r  (1,2*k-1,lf))
      ru (1,k,lc)    = 0.5 * (ru (1,2*k-2,lf) + ru (1,2*k-1,lf))
      rw (1,k,lc)    = 0.5 * (rw (1,2*k-2,lf) + rw (1,2*k-1,lf))
      re (1,k,lc)    = 0.5 * (re (1,2*k-2,lf) + re (1,2*k-1,lf))
      eps(1,k,lc)    = 0.5 * (eps(1,2*k-2,lf) + eps(1,2*k-1,lf))
      p  (1,k)       = 0.5 * (p  (1,2*k-2) + p  (1,2*k-1))
      r  (ilp1,k,lc) = 0.5 * (r  (ilp1f,2*k-2,lf)+r  (ilp1f,2*k-1,lf))
      ru (ilp1,k,lc) = 0.5 * (ru (ilp1f,2*k-2,lf)+ru (ilp1f,2*k-1,lf))
      rw (ilp1,k,lc) = 0.5 * (rw (ilp1f,2*k-2,lf)+rw (ilp1f,2*k-1,lf))
      re (ilp1,k,lc) = 0.5 * (re (ilp1f,2*k-2,lf)+re (ilp1f,2*k-1,lf))
      eps(ilp1,k,lc) = 0.5 * (eps(ilp1f,2*k-2,lf)+eps(ilp1f,2*k-1,lf))
      p  (ilp1,k)    = 0.5 * (p  (ilp1f,2*k-2)+p  (ilp1f,2*k-1))
 84   continue
c
c
c ------------------- (1-eps) operator on restriction ---------------
	if (nvcycl.lt.10) coef=0.95
	if (nvcycl.ge.10.and.nvcycl.lt.15) coef=0.75
	if (nvcycl.ge.15.and.nvcycl.lt.20) coef=0.60
	if (nvcycl.ge.20.and.nvcycl.lt.25) coef=0.50
	if (nvcycl.gt.25) coef=0.40
	do 48 k=2,kl
	do 48 i=2,il
c        im1=i-1
	im2=i-2
	ip1=i+1
	ip2=i+2
	kp1=k+1
	kp2=k+2
c        km1=k-1
	km2=k-2
c nu(i)
	dp_i=p(i-1,k)-2.*p(i,k)+p(ip1,k)
	dp_i=dp_i/(p(i-1,k)+2.*p(i,k)+p(ip1,k))
c nu(i+1)
	dp_ip1=p(i,k)-2.*p(ip1,k)+p(ip2,k)
	dp_ip1=dp_ip1/(p(i,k)+2.*p(ip1,k)+p(ip2,k))
c nu(i-1)
	dp_im1=p(im2,k)-2.*p(i-1,k)+p(i,k)
	dp_im1=dp_im1/(p(im2,k)+2.*p(i-1,k)+p(i,k))
c nu(k)
	dp_k=p(i,k-1)-2.*p(i,k)+p(i,kp1)
	dp_k=dp_k/(p(i,k-1)+2.*p(i,k)+p(i,kp1))
c nu(k+1)
	dp_kp1=p(i,k)-2.*p(i,kp1)+p(i,kp2)
	dp_kp1=dp_kp1/(p(i,k)+2.*p(i,kp1)+p(i,kp2))
c nu(k-1)
	dp_km1=p(i,km2)-2.*p(i,k-1)+p(i,k)
	dp_km1=dp_km1/(p(i,km2)+2.*p(i,k-1)+p(i,k))
c now operate (1-ep)
	ep=coef*amax1(dp_i,dp_ip1,dp_im1,dp_k,dp_kp1,dp_km1)
	if(i.eq.2) ep=coef*amax1(dp_i,dp_ip1,dp_k)
	if(i.eq.il)ep=coef*amax1(dp_i,dp_im1,dp_k)
	if(k.eq.2) ep=coef*amax1(dp_i,dp_k,dp_kp1)
	if(k.eq.kl)ep=coef*amax1(dp_i,dp_k,dp_km1)
	op=amax1(1.0-ep,0.)
	r (i,k,lvl)=op*r (i,k,lvl)
	ru(i,k,lvl)=op*ru(i,k,lvl)
	rw(i,k,lvl)=op*rw(i,k,lvl)
	re(i,k,lvl)=op*re(i,k,lvl)
c
	if(i.eq.2) then
	 r (1,k,lvl)=op*r (1,k,lvl)
	 ru(1,k,lvl)=op*ru(1,k,lvl)
	 rw(1,k,lvl)=op*rw(1,k,lvl)
	 re(1,k,lvl)=op*re(1,k,lvl)
	endif
c
	if(i.eq.il) then
	 r (ilp1,k,lvl)=op*r (ilp1,k,lvl)
	 ru(ilp1,k,lvl)=op*ru(ilp1,k,lvl)
	 rw(ilp1,k,lvl)=op*rw(ilp1,k,lvl)
	 re(ilp1,k,lvl)=op*re(ilp1,k,lvl)
	endif
c
	if(k.eq.2) then
	 r (i,1,lvl)=op*r (i,1,lvl)
	 ru(i,1,lvl)=op*ru(i,1,lvl)
	 rw(i,1,lvl)=op*rw(i,1,lvl)
	 re(i,1,lvl)=op*re(i,1,lvl)
	endif
c
	if(k.eq.kl) then
	 r (i,klp1,lvl)=op*r (i,klp1,lvl)
	 ru(i,klp1,lvl)=op*ru(i,klp1,lvl)
	 rw(i,klp1,lvl)=op*rw(i,klp1,lvl)
	 re(i,klp1,lvl)=op*re(i,klp1,lvl)
	endif
  48	continue
c ------------------- over ---------------------
c
c
      do 45 k=1,klp1
      do 45 i=1,ilp1
      if (r(i,k,lc).lt.1.e-6)write(6,*)'r zero in coars,i,k',i,k
      u(i,k)    = ru(i,k,lc) / r(i,k,lc)
      if (abs(u(i,k)).lt.1.e-6)write(6,*)'u zero in coars,i,k',i,k
      w(i,k)    = rw(i,k,lc) / r(i,k,lc)
c      if (abs(w(i,k)).lt.1.e-6)write(6,*)'w zero in coars,i,k',i,k
      p(i,k)    = gm1 * ( re(i,k,lc) - 0.5 * (ru(i,k,lc)*u(i,k)
     &                                   + rw(i,k,lc)*w(i,k)) )
      if (p(i,k).lt.1.e-6)write(6,*)'p zero in coars,i,k',i,k
      t(i,k)    = gama2 * p(i,k) / r(i,k,lc)
      if (t(i,k).lt.1.e-6)write(6,*)'t zero in coars,i,k',i,k
   45 continue
c _____________ prevent overshoots  past coarse (Vs. JPSINGH) __________
c     upper bounds
      ttot = 1. + 0.2 * wmach*wmach
      ptot = pinf * ttot**3.5
      rtot = ptot * gama2/ttot
      do 47 k=2,kl
      do 47 i=2,il
      t(i,k)  = amin1(t(i,k),ttot)
	if(p(i,k).le.1.e-10)write(6,*)'coar-p neg',i,k,p(i,k)
      p(i,k)  = amin1(p(i,k),ptot)
      r(i,k,lc)  = amin1(r(i,k,lc),rtot)
      ru(i,k,lc) = u(i,k) * r(i,k,lc)
      rw(i,k,lc) = w(i,k) * r(i,k,lc)
      re(i,k,lc) = p(i,k)/gm1 + 0.5 * ( u(i,k) * ru(i,k,lc)
     &                                + w(i,k) * rw(i,k,lc) )
47    continue
c      write (6,*) 'test output coarse'
c      write (6,*) 're'
c      write (6,*) (re(64,k,lc),k=2,10)
c ____________________ end prevent overshoot ______________________
      rewind iflo1
cray      ll=length(iflo1)
      rewind kanflo
      rewind iflo1
      rewind iflo2
      rewind ifgeo
      do 9999 k=1,klp1
      do 9999 i=1,ilp1
c      if (abs(w(i,k)).lt.1.e-20)write(6,*)'w zero in coarse,i,k',i,k
      if (p(i,k).lt.1.e-20)write(6,*)'p zero in coarse,i,k',i,k
      if (t(i,k).lt.1.e-20)write(6,*)'t zero in coarse,i,k',i,k
9999  if (r(i,k,lvl).lt.1.e-20)write(6,*)'ro zer in coarse i,k, ',i,k
      end
C***
C***
C***
c     subroutine coarse
      subroutine coarse_old
c  This is the standard version for transonic flows
      include 'param.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      rewind kanflo
cray      ll = length (kanflo)
      klp1f=klp1
      ilp1f=ilp1
      inode=inode/2+1
      knode=knode/2+1
      lc=lvl-1
      lf=lvl
      kl=knode
      il=inode
      ilp1=il+1
      klp1=kl+1
      iba=iba/2+1
      ibe=ibe/2+1
c
      do 10 kn=2,kl
      k=kn*2-1
      do 10 in=2,il
      i=in*2-1
      vol1=vol(i,k,lf)
      vol2=vol(i,k-1,lf)
      vol3=vol(i-1,k-1,lf)
      vol4=vol(i-1,k,lf)
      volc=vol1+vol2+vol3+vol4
      r  (in,kn,lc)=(r  (i , k  ,lf)*vol1+r  (i  ,k-1,lf)*vol2+
     &               r  (i-1,k-1,lf)*vol3+r  (i-1,k  ,lf)*vol4)/volc
      ru (in,kn,lc)=(ru (i  ,k  ,lf)*vol1+ru (i  ,k-1,lf)*vol2+
     &               ru (i-1,k-1,lf)*vol3+ru (i-1,k  ,lf)*vol4)/volc
      rw (in,kn,lc)=(rw (i  ,k  ,lf)*vol1+rw (i  ,k-1,lf)*vol2+
     &               rw (i-1,k-1,lf)*vol3+rw (i-1,k  ,lf)*vol4)/volc
      re (in,kn,lc)=(re (i  ,k  ,lf)*vol1+re (i  ,k-1,lf)*vol2+
     &               re (i-1,k-1,lf)*vol3+re (i-1,k  ,lf)*vol4)/volc
      eps(in,kn,lc)=(eps(i  ,k  ,lf)*vol1+eps(i  ,k-1,lf)*vol2+
     &               eps(i-1,k-1,lf)*vol3+eps(i-1,k  ,lf)*vol4)/volc
      resir (in,kn)=resir (i,k)+resir (i,k-1)+
     &                          resir (i-1,k-1)+resir (i-1,k)
      resiru(in,kn)=resiru(i,k)+resiru(i,k-1)+
     &                          resiru(i-1,k-1)+resiru(i-1,k)
      resirw(in,kn)=resirw(i,k)+resirw(i,k-1)+
     &                          resirw(i-1,k-1)+resirw(i-1,k)
      resire(in,kn)=resire(i,k)+resire(i,k-1)+
     &                          resire(i-1,k-1)+resire(i-1,k)
10    continue
      r  (1,1,lc)      = r  (1,1,lf)
      r  (1,klp1,lc)   = r  (1,klp1f,lf)
      r  (ilp1,1,lc)   = r  (ilp1f,1,lf)
      r  (ilp1,klp1,lc)= r  (ilp1f,klp1f,lf)
      ru (1,1,lc)      = ru (1,1,lf)
      ru (1,klp1,lc)   = ru (1,klp1f,lf)
      ru (ilp1,1,lc)   = ru (ilp1f,1,lf)
      ru (ilp1,klp1,lc)= ru (ilp1f,klp1f,lf)
      rw (1,1,lc)      = rw (1,1,lf)
      rw (1,klp1,lc)   = rw (1,klp1f,lf)
      rw (ilp1,1,lc)   = rw (ilp1f,1,lf)
      rw (ilp1,klp1,lc)= rw (ilp1f,klp1f,lf)
      re (1,1,lc)      = re (1,1,lf)
      re (1,klp1,lc)   = re (1,klp1f,lf)
      re (ilp1,1,lc)   = re (ilp1f,1,lf)
      re (ilp1,klp1,lc)= re (ilp1f,klp1f,lf)
      eps(1,1,lc)      = eps(1,1,lf)
      eps(1,klp1,lc)   = eps(1,klp1f,lf)
      eps(ilp1,1,lc)   = eps(ilp1f,1,lf)
      eps(ilp1,klp1,lc)= eps(ilp1f,klp1f,lf)
      do 83 i=2,il
      r  (i,1,lc)    = 0.5 * (r  (2*i-2,1,lf) + r  (2*i-1,1,lf))
      ru (i,1,lc)    = 0.5 * (ru (2*i-2,1,lf) + ru (2*i-1,1,lf))
      rw (i,1,lc)    = 0.5 * (rw (2*i-2,1,lf) + rw (2*i-1,1,lf))
      re (i,1,lc)    = 0.5 * (re (2*i-2,1,lf) + re (2*i-1,1,lf))
      eps(i,1,lc)    = 0.5 * (eps(2*i-2,1,lf) + eps(2*i-1,1,lf))
      r  (i,klp1,lc) = 0.5 * (r  (2*i-2,klp1f,lf)+r  (2*i-1,klp1f,lf))
      ru (i,klp1,lc) = 0.5 * (ru (2*i-2,klp1f,lf)+ru (2*i-1,klp1f,lf))
      rw (i,klp1,lc) = 0.5 * (rw (2*i-2,klp1f,lf)+rw (2*i-1,klp1f,lf))
      re (i,klp1,lc) = 0.5 * (re (2*i-2,klp1f,lf)+re (2*i-1,klp1f,lf))
      eps(i,klp1,lc) = 0.5 * (eps(2*i-2,klp1f,lf)+eps(2*i-1,klp1f,lf))
 83   continue
      do 84 k=2,kl
      r  (1,k,lc)    = 0.5 * (r  (1,2*k-2,lf) + r  (1,2*k-1,lf))
      ru (1,k,lc)    = 0.5 * (ru (1,2*k-2,lf) + ru (1,2*k-1,lf))
      rw (1,k,lc)    = 0.5 * (rw (1,2*k-2,lf) + rw (1,2*k-1,lf))
      re (1,k,lc)    = 0.5 * (re (1,2*k-2,lf) + re (1,2*k-1,lf))
      eps(1,k,lc)    = 0.5 * (eps(1,2*k-2,lf) + eps(1,2*k-1,lf))
      r  (ilp1,k,lc) = 0.5 * (r  (ilp1f,2*k-2,lf)+r  (ilp1f,2*k-1,lf))
      ru (ilp1,k,lc) = 0.5 * (ru (ilp1f,2*k-2,lf)+ru (ilp1f,2*k-1,lf))
      rw (ilp1,k,lc) = 0.5 * (rw (ilp1f,2*k-2,lf)+rw (ilp1f,2*k-1,lf))
      re (ilp1,k,lc) = 0.5 * (re (ilp1f,2*k-2,lf)+re (ilp1f,2*k-1,lf))
      eps(ilp1,k,lc) = 0.5 * (eps(ilp1f,2*k-2,lf)+eps(ilp1f,2*k-1,lf))
 84   continue
      do 45 k=1,klp1
      do 45 i=1,ilp1
      if (r(i,k,lc).lt.1.e-6)write(6,*)'r zero in coars,i,k',i,k
      u(i,k)    = ru(i,k,lc) / r(i,k,lc)
      if (abs(u(i,k)).lt.1.e-6)write(6,*)'u zero in coars,i,k',i,k
      w(i,k)    = rw(i,k,lc) / r(i,k,lc)
c      if (abs(w(i,k)).lt.1.e-6)write(6,*)'w zero in coars,i,k',i,k
      p(i,k)    = gm1 * ( re(i,k,lc) - 0.5 * (ru(i,k,lc)*u(i,k)
     &                                   + rw(i,k,lc)*w(i,k)) )
      if (p(i,k).lt.1.e-6)write(6,*)'p zero in coars,i,k',i,k
      t(i,k)    = gama2 * p(i,k) / r(i,k,lc)
      if (t(i,k).lt.1.e-6)write(6,*)'t zero in coars,i,k',i,k
   45 continue
c ______________ prevent overshoots  past coarse (Vs. JPSINGH) __________
c     upper bounds
      ttot = 1. + 0.2 * wmach*wmach
      ptot = pinf * ttot**3.5
      rtot = ptot * gama2/ttot
      do 47 k=2,kl
      do 47 i=2,il
      t(i,k)  = amin1(t(i,k),ttot)
      p(i,k)  = amin1(p(i,k),ptot)
      r(i,k,lc)  = amin1(r(i,k,lc),rtot)
      ru(i,k,lc) = u(i,k) * r(i,k,lc)
      rw(i,k,lc) = w(i,k) * r(i,k,lc)
      re(i,k,lc) = p(i,k)/gm1 + 0.5 * ( u(i,k) * ru(i,k,lc)
     &                                + w(i,k) * rw(i,k,lc) )
47    continue
c      write (6,*) 'test output coarse'
c      write (6,*) 're'
c      write (6,*) (re(64,k,lc),k=2,10)
c ____________________ end prevent overshoot ______________________
      rewind iflo1
cray      ll=length(iflo1)
      rewind kanflo
      rewind iflo1
      rewind iflo2
      rewind ifgeo
      do 9999 k=1,klp1
      do 9999 i=1,ilp1
      if (abs(u(i,k)).lt.1.e-20)write(6,*)'u zero in coarse,i,k',i,k
c      if (abs(w(i,k)).lt.1.e-20)write(6,*)'w zero in coarse,i,k',i,k
      if (abs(p(i,k)).lt.1.e-20)write(6,*)'p zero in coarse,i,k',i,k
      if (abs(t(i,k)).lt.1.e-20)write(6,*)'t zero in coarse,i,k',i,k
9999  if (r(i,k,lvl).lt.1.e-20)write(6,*)'ro zer in coarse i,k, ',i,k
      end
C***
C***
C***
      subroutine coefsm_new
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
c
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
c
      do  5 k=2,kl
      do  5 i=1,il
      ewi(i,k) =
     & .5*abs((u(i,k)+u(i+1,k))*sx1(i,k)+(w(i,k)+w(i+1,k))*sz1(i,k))
     & + sqrt((sx1(i,k)**2+sz1(i,k)**2)*(t(i,k)+t(i+1,k))*.5)/wmach
5      continue
c                                  eigenwerte k-richtung
      do  6 k=1,kl
      do  6 i=2,il
      ewk(i,k) =
     & .5*abs((u(i,k)+u(i,k+1))*sx3(i,k)+(w(i,k)+w(i,k+1))*sz3(i,k))
     & + sqrt((sx3(i,k)**2+sz3(i,k)**2)*(t(i,k)+t(i,k+1))*.5)/wmach
6     continue
c
      psi=0.125
      do 7 k=2,kl
      do 7 i=2,il
      ryx=ewk(i,k)/ewi(i,k)
      den1=1+psi*ryx
      den2=1+psi/ryx
      temp1 = cfl/(1./den1)
      temp2 = cfl/(1./den2)
      temp1 = 0.25*(temp1*temp1-1.)
      temp2 = 0.25*(temp2*temp2-1.)
      epsx(i,k) = amax1 (temp1,0.)
      epsy(i,k) = amax1 (temp2,0.)
7     continue
      end 
C***
C***
C***
      subroutine coefsm_old
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
c
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
c preliminary test
c      do 1 k=2,kl
c      do 1 i=2,il
c      epsx(i,k) = .25
c      epsy(i,k) = .25
c1     continue
c      return
c2     continue
c
c Aenderung (2 mal) : t  - sqrt (t) - ist o.k. / keine Aenderung
c                                  eigenwerte i-richtung
c      do  5 k=2,kl
c      do  5 i=2,il
c      ewi(i,k) = 0.5*(abs(u(i,k)) * (sx1(i,k)+sx1(i-1,k)) +
c     & abs(w(i,k)) * (sz1(i,k)+sz1(i-1,k)))+
c     & sqrt( (sx1(i,k)*sx1(i-1,k)+ sz1(i,k)*sz1(i-1,k)) *t(i,k) )/wmach
c*
c ewi,ewk: Geschwindigkeitsanteil in Richtung der Flaechennormalen
c plus Laenge des Normalenvektors (= Seitenlaenge) mal soundspeed 
c  ****  wenn sigma= 1 dann ist temp*phix,z = cfl ****
c
      do  5 k=2,kl
      do  5 i=1,il
      ewi(i,k) =
     & .5*abs((u(i,k)+u(i+1,k))*sx1(i,k)+(w(i,k)+w(i+1,k))*sz1(i,k))
     & + sqrt((sx1(i,k)**2+sz1(i,k)**2)*(t(i,k)+t(i+1,k))*.5)/wmach
c*
5      continue
c                                  eigenwerte k-richtung
c      do  6 k=2,kl
c      do  6 i=2,il
c      ewk(i,k) = 0.5*(abs(u(i,k)) * (sx3(i,k)+sx3(i,k-1)) +
c     & abs(w(i,k)) * (sz3(i,k)+sz3(i,k-1)))+
c     & sqrt( (sx3(i,k)*sx3(i,k-1)+ sz3(i,k)*sz3(i,k-1))* t(i,k) )/wmach
c*
      do  6 k=1,kl
      do  6 i=2,il
      ewk(i,k) =
     & .5*abs((u(i,k)+u(i,k+1))*sx3(i,k)+(w(i,k)+w(i,k+1))*sz3(i,k))
     & + sqrt((sx3(i,k)**2+sz3(i,k)**2)*(t(i,k)+t(i,k+1))*.5)/wmach
c*
6     continue
c
      do 7 k=2,kl
      do 7 i=2,il
      phix = (1.+(ewk(i,k)/ewi(i,k))**sigma)*ewi(i,k) 
      phiz = (1.+(ewi(i,k)/ewk(i,k))**sigma)*ewk(i,k) 
      temp = cfl/(ewi(i,k)+ewk(i,k))
      epsx(i,k) = amax1(0.25*((temp*phix)**2-1.),0.)
      epsy(i,k) = amax1(0.25*((temp*phiz)**2-1.),0.)
c      if (k.eq.3) then
c      write (6,*) 'temp phix epsxy3 ',temp, phix,epsx(i,k),epsy(i,k)   
c      endif
7     continue
c      write (6,*) 'coefsm ewi ' 
c      write (6,'(3(i5,f13.6))')  (i,ewi(i,3),i=2,il) 
c      write (6,*) 'coefsm ewk' 
c      write (6,'(3(i5,f13.6))')  (i,ewk(i,3),i=2,il) 
      end 
C***
C***
C***
      subroutine convert(c,il,kl,idat,ier)
      include 'param.h'
      dimension c(imax,kmax)
      real*4  cc(imax,kmax)
      do 1 i=1,il
      do 1 k=1,kl
      cc(i,k)= c(i,k)
1     continue
      write(idat,*) ((cc(i,k),i=1,il),k=1,kl)
      end
C***
C***
C***
      subroutine cut
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax),
     &                  xvk(nbmax),xhk(nbmax)
      if(lb.eq.3) then
        do 51 i=lbeg,lend
         ll = ilp1 + 1 - i
         r(i,1,lvl)    = r(ll,2,lvl)
         ru(i,1,lvl)   = ru(ll,2,lvl)
         rw(i,1,lvl)   = rw(ll,2,lvl)
         re(i,1,lvl)   = re(ll,2,lvl)
         u(i,1)        = u(ll,2)
         w(i,1)        = w(ll,2)
         p(i,1)        = p(ll,2)
         t(i,1)        = t(ll,2)
         eps(i,1,lvl)      = eps(ll,2,lvl)
  51    continue
c  the corner values updates were missing (like what has been done in farfield)
c  this was added on 16 April 1997. See its effect if any.
	r (1,1,lvl)=2.*r (2,2,lvl)-r (3,3,lvl)
	rw(1,1,lvl)=2.*rw(2,2,lvl)-rw(3,3,lvl)
	ru(1,1,lvl)=2.*ru(2,2,lvl)-ru(3,3,lvl)
	re(1,1,lvl)=2.*re(2,2,lvl)-re(3,3,lvl)
	p (1,1)=2.*p (2,2)-p (3,3)
	t (1,1)=2.*t (2,2)-t (3,3)
	u (1,1)=2.*u (2,2)-u (3,3)
	w (1,1)=2.*w (2,2)-w (3,3)
	r (ilp1,1,lvl)=2.*r (il,2,lvl)-r (il-1,3,lvl)
	ru(ilp1,1,lvl)=2.*ru(il,2,lvl)-ru(il-1,3,lvl)
	rw(ilp1,1,lvl)=2.*rw(il,2,lvl)-rw(il-1,3,lvl)
	re(ilp1,1,lvl)=2.*re(il,2,lvl)-re(il-1,3,lvl)
	p (ilp1,1)=2.*p (il,2)-p (il-1,3)
	t (ilp1,1)=2.*t (il,2)-t (il-1,3)
	u (ilp1,1)=2.*u (il,2)-u (il-1,3)
	w (ilp1,1)=2.*w (il,2)-w (il-1,3)
c  the corner values updates ends here

      else
c      stop 345
c	for cut along i=1 and 2 
	do 52 k=lbeg, lend
		ll=klp1+1-k
	r(1,k,lvl)  = r(2,ll,lvl)
	ru(1,k,lvl) = ru(2,ll,lvl)
	rw(1,k,lvl) = rw(2,ll,lvl)
	re(1,k,lvl) = re(2,ll,lvl)
	u(1,k)      = u(2,ll)
	w(1,k)      = w(2,ll)
	p(1,k)      = p(2,ll)
	t(1,k)      = t(2,ll)
	eps(1,k,lvl) = eps(2,ll,lvl)
  52	continue
      endif
      return
      end
      function cvmgt(a,b,log)
c      include 'implicit.h'
      logical log
      cvmgt = b
      if ( log ) cvmgt = a
      end
C***
C***
C***
      subroutine diss_jameson
c
c      used for implicit residual smoothing with variable coefficients
c                 lambda*eps   statt    eps
c
c     lambda als mittelwert fuer beide richtungen
c
c
c
c***********************************************************************
c
c**   d i s s 2   ( 2d-version )                             22.01.1985
c
c        keine dissipativen fluesse uber die raender
c
c**   funktion :
c**     berechnung der numerischen dissipation
c
c**   aufruf :
c**     call diss2v
c
c**   aufgerufene routinen :
c**     keine
c
c**   input - parameter :
c**     common "consti"  --  integer-konstanten
c**     common "const"   --  real-konstanten
c**     common "meshc"   --  gitter-konstanten
c**     common "flow1"   --  flussgroessen
c
c**   output - parameter :
c**     common "flow1"   --  integer-konstanten
c
c***********************************************************************
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
c
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'headc.h'
      include 'comm.h'
c
      dimension dxr(im1),dxru(im1),dxrw(im1),dxre(im1),
     &          dzr(2:im1),dzru(2:im1),dzrw(2:im1),dzre(2:im1)
      dimension e2(im1),e4(im1),
     &          zaez(2:im1),zaezp(2:im1)
      equivalence (f1,dxr),(f2,dxru),(f4,dxrw),(f5,dxre)
     &           ,(h1,dzr),(h2,dzru),(h4,dzrw),(h5,dzre)
c
c**   faktoren
c Test
c      zkap2 = 0.25
c     zkap2 = 0.5
      zkap2 = e22
c  --------------------------------- zkap4 changed approp. for mg.
c     if (nvcycl.eq.0) zkap4 = 1./128.
c     if (nvcycl.gt.0.and.nvcycl.le.10) zkap4=1./32.
c     if (nvcycl.gt.10) zkap4=1./64.
c     if (nvcycl.gt.40) zkap4=1./64.
      zkap4=1./e44   ! used for airfoil flow
c      zkap4=1./16.   ! test
c      zkap4=1./128.   ! test
c      zkap4=1./128.  ! used for euro1 case first test/ no convergency
c                                  eigenwerte i-richtung
c
      do  5 k=2,kl
      do  5 i=1,il
      ewi(i,k) =
     & .5*abs((u(i,k)+u(i+1,k))*sx1(i,k)+(w(i,k)+w(i+1,k))*sz1(i,k))
     & + sqrt((sx1(i,k)**2+sz1(i,k)**2)*(t(i,k)+t(i+1,k))*.5)/wmach
   5  continue
c                                  eigenwerte k-richtung
      do  6 k=1,kl
      do  6 i=2,il
      ewk(i,k) =
     & .5*abs((u(i,k)+u(i,k+1))*sx3(i,k)+(w(i,k)+w(i,k+1))*sz3(i,k))
     & + sqrt((sx3(i,k)**2+sz3(i,k)**2)*(t(i,k)+t(i,k+1))*.5)/wmach
   6  continue
c     call prin2d(1,2,im1,km1,1,2,il,kl,6,6,ewi,'        ewi          ')
c     call prin2d(2,1,im1,km1,2,1,il,kl,6,6,ewk,'        ewk          ')
c
c      k = 1
c
c**   fluesse durch die untere wand   ( rand )
c**   b l o c k  h
c
      do 10 i=2,il
      zaez(i)  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) /
     &         ( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   10 continue
c
c**   ende  b l o c k  h
c
c**   grosse schleife ueber k
c
      do 20 k=2,kl-1
c
c
c**   i = 1
c
c**   fluesse durch die linke wand   ( rand )
c**   b l o c k  f
c
      zaex    = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) /
     &        ( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 31 i=2,il-1
      zaexp     = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) /
     &          ( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
c
      e2(i)     = zkap2 * amax1( zaex,zaexp )
      e4(i)     =         amax1( 0.0,(zkap4-e2(i)) )
      volm = ewi(i,k)
      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dxr(i)  = volm * ( e2(i) * (  r(i+1,k,lvl) -   r(i ,k,lvl) )
     &                 - e4(i) * (  r(i+2,k,lvl) - 3. * r(i+1,k,lvl)
     &                       + 3. * r(i ,k,lvl) -    r(i-1,k,lvl) ) )
      dxru(i) = volm * ( e2(i) * ( ru(i+1,k,lvl) - ru(i ,k,lvl) )
     &                 - e4(i) * ( ru(i+2,k,lvl) - 3. * ru(i+1,k,lvl)
     &                      + 3. * ru(i ,k,lvl) -   ru(i-1,k,lvl) ) )
      dxrw(i) = volm * ( e2(i) * ( rw(i+1,k,lvl) - rw(i ,k,lvl) )
     &                 - e4(i) * ( rw(i+2,k,lvl) - 3. * rw(i+1,k,lvl)
     &                      + 3. * rw(i,k,lvl) -    rw(i-1,k,lvl) ) )
      dxre(i) = volm * ( e2(i) * ( re(i+1,k,lvl) - re(i,k,lvl) )
     &                 - e4(i) * ( re(i+2,k,lvl) - 3. * re(i+1,k,lvl)
     &                      + 3. * re(i,k,lvl) -    re(i-1,k,lvl) ) )
      zaex    = zaexp
   31 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
      zaexp    = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
     &                     -p(il-2,k) ) /
     &               ( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
     &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
      e2(il)   = zkap2 * amax1( zaex,zaexp )
      e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 32 i=2,il
      p1(i,k) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,k) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,k) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,k) = dxre(i) - dxre(i-1) - dzre(i)
   32 continue
c
c
c**   fluesse in z-richtung
c**   b l o c k  h
c
      do 34 i=2,il
      zaezp(i)= abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) /
     &        ( abs (p(i,k+2)) + 2. * abs(p(i,k+1)) + abs(p(i,k)) )
      e2(i)   = zkap2 * amax1( zaez(i),zaezp(i) )
      e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
      volm = ewk(i,k)
c wrong      volm1 =0.25*(ewi(i,k)+ewi(i+1,k)+ewi(i,k-1)+ewi(i+1,k-1))
      volm1 =0.25*(ewi(i,k)+ewi(i-1,k)+ewi(i,k+1)+ewi(i-1,k+1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dzr(i)  = volm * ( e2(i) * (  r(i,k+1,lvl) -    r(i,k,lvl ) )
     &                 - e4(i) * (  r(i,k+2,lvl) - 3. * r(i,k+1,lvl)
     &                       + 3. * r(i,k ,lvl) -     r(i,k-1,lvl) ) )
      dzru(i) = volm * ( e2(i) * ( ru(i,k+1,lvl) -   ru(i,k ,lvl) )
     &                 - e4(i) * ( ru(i,k+2,lvl) - 3. * ru(i,k+1,lvl)
     &                      + 3. * ru(i,k ,lvl) -    ru(i,k-1,lvl) ) )
      dzrw(i) = volm * ( e2(i) * ( rw(i,k+1,lvl) -   rw(i,k ,lvl) )
     &                 - e4(i) * ( rw(i,k+2,lvl) - 3. * rw(i,k+1,lvl)
     &                      + 3. * rw(i,k ,lvl) -    rw(i,k-1,lvl) ) )
      dzre(i) = volm * ( e2(i) * ( re(i,k+1,lvl) -   re(i,k ,lvl) )
     &                 - e4(i) * ( re(i,k+2,lvl) - 3. * re(i,k+1,lvl)
     &                      + 3. * re(i,k,lvl ) -    re(i,k-1,lvl) ) )
      zaez(i)   = zaezp(i)
   34 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 35 i=2,il
      p1(i,k)   =  (p1(i,k) + dzr(i) )
      p2(i,k)   =  (p2(i,k) + dzru(i))
      p4(i,k)   =  (p4(i,k) + dzrw(i))
      p5(i,k)   =  (p5(i,k) + dzre(i))
   35 continue
c
c
c**   ende der grossen schleife ueber k
   20 continue
c
c**   k = kl
c
c**   i = 1
c
c**   fluss durch die linke wand   ( rand )
c**   b l o c k  f
c
      zaex    = abs ( p(3,kl) - 2. * p(2,kl) + p(1,kl) ) /
     &        ( abs (p(3,kl)) + 2. * abs (p(2,kl)) + abs (p(1,kl)) )
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 41 i=2,il-1
      zaexp   = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) /
     &        ( abs(p(i+2,kl)) + 2. * abs(p(i+1,kl)) + abs(p(i,kl)) )
      e2(i)   = zkap2 * amax1( zaex,zaexp )
      e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
      volm= ewi(i,kl)
c wrong      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm1 =0.25*(ewk(i,kl)+ewk(i+1,kl)+ewk(i,kl-1)+ewk(i+1,kl-1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dxr(i)  = volm * ( e2(i) * (  r(i+1,kl,lvl) -     r(i ,kl,lvl) )
     &                 - e4(i) * (  r(i+2,kl,lvl) - 3.* r(i+1,kl,lvl)
     &                       + 3. * r(i ,kl,lvl) -      r(i-1,kl,lvl)))
      dxru(i) = volm * ( e2(i) * ( ru(i+1,kl,lvl) -     ru(i ,kl,lvl) )
     &                 - e4(i) * ( ru(i+2,kl,lvl) - 3.* ru(i+1,kl,lvl)
     &                      + 3. * ru(i ,kl,lvl) -      ru(i-1,kl,lvl)))
      dxrw(i) = volm * ( e2(i) * ( rw(i+1,kl,lvl) -     rw(i ,kl,lvl) )
     &                 - e4(i) * ( rw(i+2,kl,lvl) - 3.* rw(i+1,kl,lvl)
     &                      + 3. * rw(i ,kl,lvl) -      rw(i-1,kl,lvl)))
      dxre(i) = volm * ( e2(i) * ( re(i+1,kl,lvl) -     re(i ,kl,lvl) )
     &                 - e4(i) * ( re(i+2,kl,lvl) - 3.* re(i+1,kl,lvl)
     &                      + 3. * re(i,kl,lvl) -       re(i-1,kl,lvl)))
      zaex    = zaexp
   41 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
      zaexp    = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
     &                    - p(il-2,kl) ) /
     &           ( 2. * abs(p(ilp1,kl)) + 5. * abs(p(il  ,kl) )
     &           + 4. * abs(p(il-1,kl)) +      abs(p(il-2,kl) ) )
      e2(il)   = zkap2 * amax1( zaex,zaexp )
      e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 42 i=2,il
      p1(i,kl) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,kl) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,kl) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,kl) = dxre(i) - dxre(i-1) - dzre(i)
   42 continue
c
c**   ende  b l o c k  f
c
c
c**   fluesse durch die obere wand   ( rand )
c**   b l o c k  h
c
      do 44 i=2,il
      zaezp(i) = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
     &                    - p(i,kl-2) ) /
     &           ( 2. * abs(p(i,klp1)) + 5. * abs(p(i,kl  ) )
     &           + 4. * abs(p(i,kl-1)) +      abs(p(i,kl-2) ) )
      e2(i)    = zkap2 * amax1( zaez(i),zaezp(i) )
      e4(i)    =         amax1( 0.0,(zkap4-e2(i)) )
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   44 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 45 i=2,il
      p1(i,kl)  =  (p1(i,kl) + dzr(i) )
      p2(i,kl)  =  (p2(i,kl) + dzru(i))
      p4(i,kl)  =  (p4(i,kl) + dzrw(i))
      p5(i,kl)  =  (p5(i,kl) + dzre(i))
   45 continue
      end
C***
C***
C***
      subroutine diss_swanson
c
c      used for implicit residual smoothing with variable coefficients
c                 lambda*eps   statt    eps
c
c     lambda als mittelwert fuer beide richtungen
c
c
c
c***********************************************************************
c
c**   d i s s 2   ( 2d-version )                             22.01.1985
c
c        keine dissipativen fluesse uber die raender
c
c**   funktion :
c**     berechnung der numerischen dissipation
c
c**   aufruf :
c**     call diss2 
c
c**   aufgerufene routinen :
c**     keine
c
c**   input - parameter :
c**     common "consti"  --  integer-konstanten
c**     common "const"   --  real-konstanten
c**     common "meshc"   --  gitter-konstanten
c**     common "flow1"   --  flussgroessen
c
c**   output - parameter :
c**     common "flow1"   --  integer-konstanten
c
c***********************************************************************
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
c
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'headc.h'
      include 'comm.h'
c
      dimension dxr(im1),dxru(im1),dxrw(im1),dxre(im1),
     &          dzr(2:im1),dzru(2:im1),dzrw(2:im1),dzre(2:im1)
      dimension e2(im1),e4(im1),
     &          zaez(2:im1),zaezp(2:im1)
      equivalence (f1,dxr),(f2,dxru),(f4,dxrw),(f5,dxre)
     &           ,(h1,dzr),(h2,dzru),(h4,dzrw),(h5,dzre)
c
c**   faktoren
c Test
c      zkap2 = 0.25
      zkap2 = 0.5
c  --------------------------------- zkap4 changed approp. for mg.
c     if (nvcycl.eq.0) zkap4 = 1./128.
c     if (nvcycl.gt.0.and.nvcycl.le.10) zkap4=1./32.
c     if (nvcycl.gt.10) zkap4=1./64.
c     if (nvcycl.gt.40) zkap4=1./64.
      zkap4=1./32.   ! used for airfoil flow
c      zkap4=1./16.   ! test
c      zkap4=1./128.   ! test
c      zkap4=1./128.  ! used for euro1 case first test/ no convergency
c
c                                  eigenwerte i-richtung
c
      do  5 k=2,kl
      do  5 i=1,il
      ewi(i,k) =
     & .5*abs((u(i,k)+u(i+1,k))*sx1(i,k)+(w(i,k)+w(i+1,k))*sz1(i,k))
     & + sqrt((sx1(i,k)**2+sz1(i,k)**2)*(t(i,k)+t(i+1,k))*.5)/wmach
   5  continue
c                                  eigenwerte k-richtung
      do  6 k=1,kl
      do  6 i=2,il
      ewk(i,k) =
     & .5*abs((u(i,k)+u(i,k+1))*sx3(i,k)+(w(i,k)+w(i,k+1))*sz3(i,k))
     & + sqrt((sx3(i,k)**2+sz3(i,k)**2)*(t(i,k)+t(i,k+1))*.5)/wmach
   6  continue
c     call prin2d(1,2,im1,km1,1,2,il,kl,6,6,ewi,'        ewi          ')
c     call prin2d(2,1,im1,km1,2,1,il,kl,6,6,ewk,'        ewk          ')
c
c      k = 1
c
c**   fluesse durch die untere wand   ( rand )
c**   b l o c k  h
c
      do 10 i=2,il
c     zaez(i)  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) /
c    &         ( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
C ------------------- supersonic trial ---------------------------------
      top  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) 
      bot=(1.-om)*(abs(p(i,3)-p(i,2))+abs(p(i,2)-p(i,1)))+
     1 om*( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
      zaez(i)=top/bot
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   10 continue
c
c**   ende  b l o c k  h
c
c**   grosse schleife ueber k
c
      do 20 k=2,kl-1
c
c
c**   i = 1
c
c**   fluesse durch die linke wand   ( rand )
c**   b l o c k  f
c
c     zaex    = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) /
c    &        ( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )
      top  = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) 
      bot=(1.-om)*(abs(p(3,k)-p(2,k))+abs(p(2,k)-p(1,k)))+
     1 om*( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )
      zaex=top/bot
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 31 i=2,il-1
c     zaexp     = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) /
c    &          ( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
      top  = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) 
      bot=(1.-om)*(abs(p(i+2,k)-p(i+1,k))+abs(p(i+1,k)-p(i,k)))+
     1 om*( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
      zaexp=top/bot
c
      e2(i)     = zkap2 * amax1( zaex,zaexp )
      e4(i)     =         amax1( 0.0,(zkap4-e2(i)) )
      volm = ewi(i,k)
      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dxr(i)  = volm * ( e2(i) * (  r(i+1,k,lvl) -   r(i ,k,lvl) )
     &                 - e4(i) * (  r(i+2,k,lvl) - 3. * r(i+1,k,lvl)
     &                       + 3. * r(i ,k,lvl) -    r(i-1,k,lvl) ) )
      dxru(i) = volm * ( e2(i) * ( ru(i+1,k,lvl) - ru(i ,k,lvl) )
     &                 - e4(i) * ( ru(i+2,k,lvl) - 3. * ru(i+1,k,lvl)
     &                      + 3. * ru(i ,k,lvl) -   ru(i-1,k,lvl) ) )
      dxrw(i) = volm * ( e2(i) * ( rw(i+1,k,lvl) - rw(i ,k,lvl) )
     &                 - e4(i) * ( rw(i+2,k,lvl) - 3. * rw(i+1,k,lvl)
     &                      + 3. * rw(i,k,lvl) -    rw(i-1,k,lvl) ) )
      dxre(i) = volm * ( e2(i) * ( re(i+1,k,lvl) - re(i,k,lvl) )
     &                 - e4(i) * ( re(i+2,k,lvl) - 3. * re(i+1,k,lvl)
     &                      + 3. * re(i,k,lvl) -    re(i-1,k,lvl) ) )
      zaex    = zaexp
   31 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
c     (2, -5, 4, -1) 2nd order one sided difference scheme.Ref Fornberg
c     Math. of comp. Oct 88.
c     zaexp    = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
c    &                     -p(il-2,k) ) /
c    &               ( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
c    &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
      top      = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
     &                     -p(il-2,k) )  
c    pi,j
      bot1     = om*( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
     &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
c    p(tvd)i,j
      bot2     = (1.-om)*(abs(p(ilp1,k)-2.5*p(il,k))+abs(2.5*p(il,k)+
     *               +4.*p(il-1,k)-p(il-2,k)))
      bot=bot1+bot2
      zaexp    = top/bot
      e2(il)   = zkap2 * amax1( zaex,zaexp )
      e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 32 i=2,il
      p1(i,k) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,k) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,k) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,k) = dxre(i) - dxre(i-1) - dzre(i)
   32 continue
c
c
c**   fluesse in z-richtung
c**   b l o c k  h
c
      do 34 i=2,il
c     zaezp(i)= abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) /
c    &        ( abs (p(i,k+2)) + 2. * abs(p(i,k+1)) + abs(p(i,k)) )
      top  = abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) 
      bot=(1.-om)*(abs(p(i,k+2)-p(i,k+1))+abs(p(i,k+1)-p(i,k)))+
     1 om*( abs (p(i,k+2)) + 2. * abs (p(i,k+1)) + abs (p(i,k)) )
      zaezp(i)=top/bot
      e2(i)   = zkap2 * amax1( zaez(i),zaezp(i) )
      e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
      volm = ewk(i,k)
c wrong      volm1 =0.25*(ewi(i,k)+ewi(i+1,k)+ewi(i,k-1)+ewi(i+1,k-1))
      volm1 =0.25*(ewi(i,k)+ewi(i-1,k)+ewi(i,k+1)+ewi(i-1,k+1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dzr(i)  = volm * ( e2(i) * (  r(i,k+1,lvl) -    r(i,k,lvl ) )
     &                 - e4(i) * (  r(i,k+2,lvl) - 3. * r(i,k+1,lvl)
     &                       + 3. * r(i,k ,lvl) -     r(i,k-1,lvl) ) )
      dzru(i) = volm * ( e2(i) * ( ru(i,k+1,lvl) -   ru(i,k ,lvl) )
     &                 - e4(i) * ( ru(i,k+2,lvl) - 3. * ru(i,k+1,lvl)
     &                      + 3. * ru(i,k ,lvl) -    ru(i,k-1,lvl) ) )
      dzrw(i) = volm * ( e2(i) * ( rw(i,k+1,lvl) -   rw(i,k ,lvl) )
     &                 - e4(i) * ( rw(i,k+2,lvl) - 3. * rw(i,k+1,lvl)
     &                      + 3. * rw(i,k ,lvl) -    rw(i,k-1,lvl) ) )
      dzre(i) = volm * ( e2(i) * ( re(i,k+1,lvl) -   re(i,k ,lvl) )
     &                 - e4(i) * ( re(i,k+2,lvl) - 3. * re(i,k+1,lvl)
     &                      + 3. * re(i,k,lvl ) -    re(i,k-1,lvl) ) )
      zaez(i)   = zaezp(i)
   34 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 35 i=2,il
      p1(i,k)   =  (p1(i,k) + dzr(i) )
      p2(i,k)   =  (p2(i,k) + dzru(i))
      p4(i,k)   =  (p4(i,k) + dzrw(i))
      p5(i,k)   =  (p5(i,k) + dzre(i))
   35 continue
c
c
c**   ende der grossen schleife ueber k
   20 continue
c
c**   k = kl
c
c**   i = 1
c
c**   fluss durch die linke wand   ( rand )
c**   b l o c k  f
c
c     zaex    = abs ( p(3,kl) - 2. * p(2,kl) + p(1,kl) ) /
c    &        ( abs (p(3,kl)) + 2. * abs (p(2,kl)) + abs (p(1,kl)) )
      top  = abs ( p(3,kl) - 2. * p(2,kl) + p(1,kl) ) 
      bot=(1.-om)*(abs(p(3,kl)-p(2,kl))+abs(p(2,kl)-p(1,kl)))+
     1 om*( abs ( p(3,kl) ) + 2. * abs ( p(2,kl) ) + abs ( p(1,kl) ) )
      zaex=top/bot
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 41 i=2,il-1
c     zaexp   = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) /
c    &        ( abs(p(i+2,kl)) + 2. * abs(p(i+1,kl)) + abs(p(i,kl)) )
      top  = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) 
      bot=(1.-om)*(abs(p(i+2,kl)-p(i+1,kl))+abs(p(i+1,kl)-p(i,kl)))+
     1 om*(abs(p(i+2,kl)) + 2.*abs(p(i+1,kl)) + abs(p(i,kl)))
      zaexp=top/bot
      e2(i)   = zkap2 * amax1( zaex,zaexp )
      e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
      volm= ewi(i,kl)
c wrong      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm1 =0.25*(ewk(i,kl)+ewk(i+1,kl)+ewk(i,kl-1)+ewk(i+1,kl-1))
      volm=volm*(1.+(volm1/volm)**sigma)
      dxr(i)  = volm * ( e2(i) * (  r(i+1,kl,lvl) -     r(i ,kl,lvl) )
     &                 - e4(i) * (  r(i+2,kl,lvl) - 3.* r(i+1,kl,lvl)
     &                       + 3. * r(i ,kl,lvl) -      r(i-1,kl,lvl)))
      dxru(i) = volm * ( e2(i) * ( ru(i+1,kl,lvl) -     ru(i ,kl,lvl) )
     &                 - e4(i) * ( ru(i+2,kl,lvl) - 3.* ru(i+1,kl,lvl)
     &                      + 3. * ru(i ,kl,lvl) -      ru(i-1,kl,lvl)))
      dxrw(i) = volm * ( e2(i) * ( rw(i+1,kl,lvl) -     rw(i ,kl,lvl) )
     &                 - e4(i) * ( rw(i+2,kl,lvl) - 3.* rw(i+1,kl,lvl)
     &                      + 3. * rw(i ,kl,lvl) -      rw(i-1,kl,lvl)))
      dxre(i) = volm * ( e2(i) * ( re(i+1,kl,lvl) -     re(i ,kl,lvl) )
     &                 - e4(i) * ( re(i+2,kl,lvl) - 3.* re(i+1,kl,lvl)
     &                      + 3. * re(i,kl,lvl) -       re(i-1,kl,lvl)))
      zaex    = zaexp
   41 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
c     zaexp    = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
c    &                    - p(il-2,kl) ) /
c    &           ( 2. * abs(p(ilp1,kl)) + 5. * abs(p(il  ,kl) )
c    &           + 4. * abs(p(il-1,kl)) +      abs(p(il-2,kl) ) )
      top      = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
     &                     -p(il-2,kl) )  
      bot1     = om*( 2. * abs ( p(ilp1,kl) ) + 5. * abs ( p(il,kl)   )
     &               + 4. * abs ( p(il-1,kl) ) +   abs ( p(il-2,kl) ) )
      bot2     = (1.-om)*(abs(p(ilp1,kl)-2.5*p(il,kl))+abs(2.5*p(il,kl)+
     *               +4.*p(il-1,kl)-p(il-2,kl)))
      bot=bot1+bot2
      zaexp    = top/bot
      e2(il)   = zkap2 * amax1( zaex,zaexp )
      e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 42 i=2,il
      p1(i,kl) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,kl) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,kl) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,kl) = dxre(i) - dxre(i-1) - dzre(i)
   42 continue
c
c**   ende  b l o c k  f
c
c
c**   fluesse durch die obere wand   ( rand )
c**   b l o c k  h
c
      do 44 i=2,il
c     zaezp(i) = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
c    &                    - p(i,kl-2) ) /
c    &           ( 2. * abs(p(i,klp1)) + 5. * abs(p(i,kl  ) )
c    &           + 4. * abs(p(i,kl-1)) +      abs(p(i,kl-2) ) )
      top      = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
     &                     -p(i,kl-2) )  
      bot1     = om*( 2. * abs ( p(i,klp1) ) + 5. * abs ( p(i,kl)   )
     &               + 4. * abs ( p(i,kl-1) ) + abs ( p(i,kl-2) ) )
      bot2     = (1.-om)*(abs(p(i,klp1)-2.5*p(i,kl))+abs(2.5*p(i,kl)+
     *               +4.*p(i,kl-1)-p(i,kl-2)))
      bot=bot1+bot2
      zaezp(i) = top/bot
      e2(i)    = zkap2 * amax1( zaez(i),zaezp(i) )
      e4(i)    =         amax1( 0.0,(zkap4-e2(i)) )
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   44 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 45 i=2,il
      p1(i,kl)  =  (p1(i,kl) + dzr(i) )
      p2(i,kl)  =  (p2(i,kl) + dzru(i))
      p4(i,kl)  =  (p4(i,kl) + dzrw(i))
      p5(i,kl)  =  (p5(i,kl) + dzre(i))
   45 continue
      return
      end
C***
C***
C***
      subroutine diss_yoonkwak
c
c      based on yoon-kwak formulation. experience with this is that 
c      it works for higher mach numbers but the residual is very 
c      oscillatory and hangs at much higher level of residual value
c
c      used for implicit residual smoothing with variable coefficients
c                 lambda*eps   statt    eps
c
c     lambda als mittelwert fuer beide richtungen
c
c
c
c***********************************************************************
c
c**   d i s s 2   ( 2d-version )                             22.01.1985
c
c        keine dissipativen fluesse uber die raender
c
c**   funktion :
c**     berechnung der numerischen dissipation
c
c**   aufruf :
c**     call diss2v
c
c**   aufgerufene routinen :
c**     keine
c
c**   input - parameter :
c**     common "consti"  --  integer-konstanten
c**     common "const"   --  real-konstanten
c**     common "meshc"   --  gitter-konstanten
c**     common "flow1"   --  flussgroessen
c
c**   output - parameter :
c**     common "flow1"   --  integer-konstanten
c
c***********************************************************************
c
c      implicit real*8(a-h,o-z)
      include 'param.h'
c
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'headc.h'
      include 'comm.h'
c
      dimension dxr(im1),dxru(im1),dxrw(im1),dxre(im1),
     &          dzr(2:im1),dzru(2:im1),dzrw(2:im1),dzre(2:im1)
      dimension e2(im1),e4(im1),
     &          zaez(2:im1),zaezp(2:im1)
      equivalence (f1,dxr),(f2,dxru),(f4,dxrw),(f5,dxre)
     &           ,(h1,dzr),(h2,dzru),(h4,dzrw),(h5,dzre)
c
	om=0.5
	sigma=0.67
c                                  eigenwerte i-richtung
c
      do  5 k=2,kl
      do  5 i=1,il
      ewi(i,k) =
     & .5*abs((u(i,k)+u(i+1,k))*sx1(i,k)+(w(i,k)+w(i+1,k))*sz1(i,k))
     & + sqrt((sx1(i,k)**2+sz1(i,k)**2)*(t(i,k)+t(i+1,k))*.5)/wmach
   5  continue
c                                  eigenwerte k-richtung
      do  6 k=1,kl
      do  6 i=2,il
      ewk(i,k) =
     & .5*abs((u(i,k)+u(i,k+1))*sx3(i,k)+(w(i,k)+w(i,k+1))*sz3(i,k))
     & + sqrt((sx3(i,k)**2+sz3(i,k)**2)*(t(i,k)+t(i,k+1))*.5)/wmach
   6  continue
c     ----------------- hypersonic trial ----------------
c
c      k = 1
c
c**   fluesse durch die untere wand   ( rand )
c**   b l o c k  h
c
      do 10 i=2,il
c     zaez(i)  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) /
c    &         ( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
      top  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) 
      bot=(1.-om)*(abs(p(i,3)-p(i,2))+abs(p(i,2)-p(i,1)))+
     1 om*( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
      zaez(i)=top/bot
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   10 continue
c
c**   ende  b l o c k  h
c
c**   grosse schleife ueber k
c
      do 20 k=2,kl-1
c
c
c**   i = 1
c
c**   fluesse durch die linke wand   ( rand )
c**   b l o c k  f
c
c     zaex    = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) /
c    &        ( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )
      top  = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) 
      bot=(1.-om)*(abs(p(3,k)-p(2,k))+abs(p(2,k)-p(1,k)))+
     1 om*( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )
      zaex=top/bot
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 31 i=2,il-1
c     zaexp     = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) /
c    &          ( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
      top  = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) 
      bot=(1.-om)*(abs(p(i+2,k)-p(i+1,k))+abs(p(i+1,k)-p(i,k)))+
     1 om*( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
      zaexp=top/bot
c
      volm = ewi(i,k)
      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm=volm*(1.+(volm1/volm)**sigma)
c++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	alp =volm*(e22+e44*zaexp)
        dmv =r (i  ,k,lvl)-r (i-1,k,lvl)
	dpv =r (i+1,k,lvl)-r (i  ,k,lvl)
	dppv=r (i+2,k,lvl)-r (i+1,k,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrr )
	dxr (i)=dxrr
        dmv =ru(i  ,k,lvl)-ru(i-1,k,lvl)
	dpv =ru(i+1,k,lvl)-ru(i  ,k,lvl)
	dppv=ru(i+2,k,lvl)-ru(i+1,k,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrur)
	dxru(i)=dxrur
        dmv =rw(i  ,k,lvl)-rw(i-1,k,lvl)
	dpv =rw(i+1,k,lvl)-rw(i  ,k,lvl)
	dppv=rw(i+2,k,lvl)-rw(i+1,k,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrwr)
	dxrw(i)=dxrwr
        dmv =re(i  ,k,lvl)-re(i-1,k,lvl)
	dpv =re(i+1,k,lvl)-re(i  ,k,lvl)
	dppv=re(i+2,k,lvl)-re(i+1,k,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrer)
	dxre(i)=dxrer
      zaex    = zaexp
   31 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
c     zaexp    = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
c    &                     -p(il-2,k) ) /
c    &               ( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
c    &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
      top      = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
     &                     -p(il-2,k) )  
c    pi,j
      bot1     = om*( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
     &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
c    p(tvd)i,j
      bot2     = (1.-om)*(abs(p(ilp1,k)-2.5*p(il,k))+abs(2.5*p(il,k)+
     *               +4.*p(il-1,k)-p(il-2,k)))
      bot=bot1+bot2
      zaexp    = top/bot
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 32 i=2,il
      p1(i,k) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,k) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,k) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,k) = dxre(i) - dxre(i-1) - dzre(i)
   32 continue
c
c
c**   fluesse in z-richtung
c**   b l o c k  h
c
      do 34 i=2,il
c     zaezp(i)= abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) /
c    &        ( abs (p(i,k+2)) + 2. * abs(p(i,k+1)) + abs(p(i,k)) )
      top  = abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) 
      bot=(1.-om)*(abs(p(i,k+2)-p(i,k+1))+abs(p(i,k+1)-p(i,k)))+
     1 om*( abs (p(i,k+2)) + 2. * abs (p(i,k+1)) + abs (p(i,k)) )
      zaezp(i)=top/bot
      volm = ewk(i,k)
c wrong      volm1 =0.25*(ewi(i,k)+ewi(i+1,k)+ewi(i,k-1)+ewi(i+1,k-1))
      volm1 =0.25*(ewi(i,k)+ewi(i-1,k)+ewi(i,k+1)+ewi(i-1,k+1))
      volm=volm*(1.+(volm1/volm)**sigma)
c++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	alp =volm*(e22+e44*zaezp(i))
        dmv =r (i,k  ,lvl)-r (i,k-1,lvl)
	dpv =r (i,k+1,lvl)-r (i,k  ,lvl)
	dppv=r (i,k+2,lvl)-r (i,k+1,lvl)
	call kwak(alp,dmv,dpv,dppv,dzrr )
	dzr (i)=dzrr
        dmv =ru(i,k  ,lvl)-ru(i,k-1,lvl)
	dpv =ru(i,k+1,lvl)-ru(i,k  ,lvl)
	dppv=ru(i,k+2,lvl)-ru(i,k+1,lvl)
	call kwak(alp,dmv,dpv,dppv,dzrur)
	dzru(i)=dzrur
        dmv =rw(i,k  ,lvl)-rw(i,k-1,lvl)
	dpv =rw(i,k+1,lvl)-rw(i,k  ,lvl)
	dppv=rw(i,k+2,lvl)-rw(i,k+1,lvl)
	call kwak(alp,dmv,dpv,dppv,dzrwr)
	dzrw(i)=dzrwr
        dmv =re(i,k  ,lvl)-re(i,k-1,lvl)
	dpv =re(i,k+1,lvl)-re(i,k  ,lvl)
	dppv=re(i,k+2,lvl)-re(i,k+1,lvl)
	call kwak(alp,dmv,dpv,dppv,dzrer)
	dzre(i)=dzrer
c++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      zaez(i)   = zaezp(i)
   34 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 35 i=2,il
      p1(i,k)   =  (p1(i,k) + dzr(i) )
      p2(i,k)   =  (p2(i,k) + dzru(i))
      p4(i,k)   =  (p4(i,k) + dzrw(i))
      p5(i,k)   =  (p5(i,k) + dzre(i))
   35 continue
c
c
c**   ende der grossen schleife ueber k
   20 continue
c
c**   k = kl
c
c**   i = 1
c
c**   fluss durch die linke wand   ( rand )
c**   b l o c k  f
c
c     zaex    = abs ( p(3,kl) - 2. * p(2,kl) + p(1,kl) ) /
c    &        ( abs (p(3,kl)) + 2. * abs (p(2,kl)) + abs (p(1,kl)) )
      top  = abs ( p(3,kl) - 2. * p(2,kl) + p(1,kl) ) 
      bot=(1.-om)*(abs(p(3,kl)-p(2,kl))+abs(p(2,kl)-p(1,kl)))+
     1 om*( abs ( p(3,kl) ) + 2. * abs ( p(2,kl) ) + abs ( p(1,kl) ) )
      zaex=top/bot
      dxr(1)  = 0.0
      dxru(1) = 0.0
      dxrw(1) = 0.0
      dxre(1) = 0.0
c
c**   ende  b l o c k  f
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c**   b l o c k  f
c
      do 41 i=2,il-1
c     zaexp   = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) /
c    &        ( abs(p(i+2,kl)) + 2. * abs(p(i+1,kl)) + abs(p(i,kl)) )
      top  = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) 
      bot=(1.-om)*(abs(p(i+2,kl)-p(i+1,kl))+abs(p(i+1,kl)-p(i,kl)))+
     1 om*(abs(p(i+2,kl)) + 2.*abs(p(i+1,kl)) + abs(p(i,kl)))
      zaexp=top/bot
      volm= ewi(i,kl)
c wrong      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm1 =0.25*(ewk(i,kl)+ewk(i+1,kl)+ewk(i,kl-1)+ewk(i+1,kl-1))
      volm=volm*(1.+(volm1/volm)**sigma)
c++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	alp =volm*(e22+e44*zaexp)
        dmv =r (i  ,kl,lvl)-r (i-1,kl,lvl)
	dpv =r (i+1,kl,lvl)-r (i  ,kl,lvl)
	dppv=r (i+2,kl,lvl)-r (i+1,kl,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrr )
	dxr (i)=dxrr
        dmv =ru(i  ,kl,lvl)-ru(i-1,kl,lvl)
	dpv =ru(i+1,kl,lvl)-ru(i  ,kl,lvl)
	dppv=ru(i+2,kl,lvl)-ru(i+1,kl,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrur)
	dxru(i)=dxrur
        dmv =rw(i  ,kl,lvl)-rw(i-1,kl,lvl)
	dpv =rw(i+1,kl,lvl)-rw(i  ,kl,lvl)
	dppv=rw(i+2,kl,lvl)-rw(i+1,kl,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrwr)
	dxrw(i)=dxrwr
        dmv =re(i  ,kl,lvl)-re(i-1,kl,lvl)
	dpv =re(i+1,kl,lvl)-re(i  ,kl,lvl)
	dppv=re(i+2,kl,lvl)-re(i+1,kl,lvl)
	call kwak(alp,dmv,dpv,dppv,dxrer)
	dxre(i)=dxrer
c++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      zaex    = zaexp
   41 continue
c
c**   ende  b l o c k  f
c
c**   ende der schleife ueber i
c
c**   i=il
c
c**   fluesse durch die rechte wand   ( rand )
c**   b l o c k  f
c
c     zaexp    = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
c    &                    - p(il-2,kl) ) /
c    &           ( 2. * abs(p(ilp1,kl)) + 5. * abs(p(il  ,kl) )
c    &           + 4. * abs(p(il-1,kl)) +      abs(p(il-2,kl) ) )
      top      = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
     &                     -p(il-2,kl) )  
      bot1     = om*( 2. * abs ( p(ilp1,kl) ) + 5. * abs ( p(il,kl)   )
     &               + 4. * abs ( p(il-1,kl) ) +   abs ( p(il-2,kl) ) )
      bot2     = (1.-om)*(abs(p(ilp1,kl)-2.5*p(il,kl))+abs(2.5*p(il,kl)+
     *               +4.*p(il-1,kl)-p(il-2,kl)))
      bot=bot1+bot2
      zaexp    = top/bot
      dxr(il)  = 0.0
      dxru(il) = 0.0
      dxrw(il) = 0.0
      dxre(il) = 0.0
c
c**   ende  b l o c k  f
c
c**   summation ueber vier elementseiten (rechts,links,vorne,unten)
      do 42 i=2,il
      p1(i,kl) = dxr(i)  - dxr(i-1)  - dzr(i)
      p2(i,kl) = dxru(i) - dxru(i-1) - dzru(i)
      p4(i,kl) = dxrw(i) - dxrw(i-1) - dzrw(i)
      p5(i,kl) = dxre(i) - dxre(i-1) - dzre(i)
   42 continue
c
c**   ende  b l o c k  f
c
c
c**   fluesse durch die obere wand   ( rand )
c**   b l o c k  h
c
      do 44 i=2,il
c     zaezp(i) = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
c    &                    - p(i,kl-2) ) /
c    &           ( 2. * abs(p(i,klp1)) + 5. * abs(p(i,kl  ) )
c    &           + 4. * abs(p(i,kl-1)) +      abs(p(i,kl-2) ) )
      top      = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
     &                     -p(i,kl-2) )  
      bot1     = om*( 2. * abs ( p(i,klp1) ) + 5. * abs ( p(i,kl)   )
     &               + 4. * abs ( p(i,kl-1) ) + abs ( p(i,kl-2) ) )
      bot2     = (1.-om)*(abs(p(i,klp1)-2.5*p(i,kl))+abs(2.5*p(i,kl)+
     *               +4.*p(i,kl-1)-p(i,kl-2)))
      bot=bot1+bot2
      zaezp(i) = top/bot
      dzr(i)   = 0.0
      dzru(i)  = 0.0
      dzrw(i)  = 0.0
      dzre(i)  = 0.0
   44 continue
c
c**   ende  b l o c k  h
c
c**   summation der restlichen zwei elementseiten ( hinten,oben )
c**   zu der alten summe
      do 45 i=2,il
      p1(i,kl)  =  (p1(i,kl) + dzr(i) )
      p2(i,kl)  =  (p2(i,kl) + dzru(i))
      p4(i,kl)  =  (p4(i,kl) + dzrw(i))
      p5(i,kl)  =  (p5(i,kl) + dzre(i))
   45 continue
c    		do 46 k=2,kl
c    		write(72,*)'------ k,lvl, =',k,lvl
c    		write(72,*)(p1(i,k),i=2,il)
c 46    continue
      return
      end
c***
c***
c***
	subroutine kwak(alp,dmv,dpv,dppv,dxv)
c eqn (2.5e)
	if (dpv.ne.0.) then
	   sigma=dmv/dpv
	 else
	   sigma=1.0
	endif
c eqn(2.5c)
	if (dppv.ne.0.) then
	   sigma1=dpv/dppv
	 else
	   sigma1=1.0
	endif
	phi=phif(sigma1)
c eqn(2.5d)
	if (sigma.ne.0.) then
	   psi=phif(1./sigma)
	 else
	   psi=1.0
	endif
c eqn(2.5b)
        dxv=alp*(2.*dpv-(phi*dppv+psi*dmv))
c	write(6,*)'alp,dmv,dpv,dppv,dxv',alp,dmv,dpv,dppv,dxv
c	write(6,*)'sigma,sigma1,phi,psi',sigma,sigma1,phi,psi
	return
	end
c***
c***
c***
	function phif(x)
c eqns(2.5c)
	phif=0.0
	if (x.ge.0.) phif=x
	if (x.gt.1.) phif=1.0
	return
	end
C***
C***
C***
      subroutine diss_matrix
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'headc.h'
      include 'comm.h'
      dimension dr(im1),dru(im1),drw(im1),dre(im1)
      dimension e2(im1),e4(im1)
      dimension sens(imax,kmax)
c
c        matrixvalued  only 2. order
c
c**   faktoren aus ocche.h
      condis= 0.
      zkap2 = 0.5
      zkap4 = 1./128.
      zkap4 = 1./32.
c
      wm2 = wmach*wmach
      con1 = .25
      c1 = condis
      c2 = 1.- condis
c
c**   grosse schleife ueber k
c
      do 10 k=2,kl
c
c**   b l o c k  f
c
c
c**   schleife ueber i
c
c**   fluesse in x-richtung
c
c      write(*,*) 'vor 20 k= ',k
      do 20 i=2,il
      sens(i,k)   = abs ( p(i+1,k) - 2. * p(i,k) + p(i-1,k) ) /
     &          ( abs (p(i+1,k)) + 2. * abs (p(i,k)) + abs (p(i-1,k)) )
 20   continue
      sens(1,k) = sens(2,k)
      sens(ilp1,k) = sens(il,k)
c
c      write(*,*) 'vor 21'
      do 21 i=2,il
      e2(i)  = zkap2*amax1(sens(i-1,k),sens(i,k),sens(i+1,k))
      e4(i)     =         amax1( 0.0,(zkap4-e2(i)) )
      dr(i)   = e4(i)*( r(i+1,k,lvl)-2.*r(i,k,lvl)+r(i-1,k,lvl) )
      dru(i)  = e4(i)*( ru(i+1,k,lvl)-2.*ru(i,k,lvl)+ru(i-1,k,lvl) )
      drw(i)  = e4(i)*( rw(i+1,k,lvl)-2.*rw(i,k,lvl)+rw(i-1,k,lvl) )
      dre(i)  = e4(i)*( re(i+1,k,lvl)-2.*re(i,k,lvl)+re(i-1,k,lvl) )
      qqi = ( u(i,k)*(sx1(i,k)+sx1(i-1,k))
     &     + w(i,k)*(sz1(i,k)+sz1(i-1,k)) )*.5
      c2 = t(i,k)/wm2
      s2 = ((sx1(i,k)+sx1(i-1,k))**2+(sz1(i,k)+sz1(i-1,k))**2)*.25
      ac = sqrt(c2 * s2)
c                      eigenvalues / spectralradius
      spec= abs(qqi) + ac
      qqi = ( u(i,k)*(sx3(i,k)+sx3(i,k-1))
     &     + w(i,k)*(sz3(i,k)+sz3(i,k-1)) )*.5
      s2 = ((sx3(i,k)+sx3(i,k-1))**2+(sz3(i,k)+sz3(i,k-1))**2)*.25
      ac = sqrt(c2 * s2)
      specq= abs(qqi) + ac
      spec = spec *(1.+ sqrt(specq/spec))
      dr (i)= spec*dr (i)
      dru(i)= spec*dru(i)
      drw(i)= spec*drw(i)
      dre(i)= spec*dre(i)
 21   continue
c      write(*,*) 'vor 22'
      do 22 i=2,il-1
      dr (i) = dr (i) - dr (i+1)
      dru(i) = dru(i) - dru(i+1)
      drw(i) = drw(i) - drw(i+1)
      dre(i) = dre(i) - dre(i+1)
 22    continue
       dr (1) = 0.0
       dru(1) = 0.0
       drw(1) = 0.0
       dre(1) = 0.0
       dr (il) = 0.0
       dru(il) = 0.0
       drw(il) = 0.0
       dre(il) = 0.0
c**   summation ueber zwei elementseiten  (4. order)
      do 23 i=2,il
      p1(i,k) = dr(i)  - dr(i-1)
      p2(i,k) = dru(i) - dru(i-1)
      p4(i,k) = drw(i) - drw(i-1)
      p5(i,k) = dre(i) - dre(i-1)
 23   continue
c
c      write(*,*) 'vor 30'
      do 30 i=2,il-1
c
      e2(i)= zkap2*amax1(sens(i-1,k),sens(i,k),sens(i+1,k),sens(i+2,k))
      qqi = ( (u(i,k)+u(i+1,k))*sx1(i,k)
     &        + (w(i,k)+w(i+1,k))*sz1(i,k) )*.5
      c2 = (t(i,k)+t(i+1,k))/wm2 *.5
      s2 = sx1(i,k)*sx1(i,k)+sz1(i,k)*sz1(i,k)
      ac = sqrt(c2 * s2)
      ew1= abs(qqi+ac)
      ew2= abs(qqi-ac)
      ew3= abs(qqi)
      spec= amax1(ew1,ew2,ew3)
      ew1= amax1(ew1,spec*con1)
      ew2= amax1(ew2,spec*con1)
      ew3= amax1(ew3,spec*con1)
      sg1= (ew1 + ew2)*.5
      sg2= (ew1 - ew2)*.5
      sac= sg2/ac
      sc2= (sg1-ew3)/c2
      sa2= (sg1-ew3)/s2
      um= 0.5*(u(i,k)+u(i+1,k))
      wm= 0.5*(w(i,k)+w(i+1,k))
      dr(i) = (r (i+1,k,lvl)-r (i,k,lvl))*e2(i)
      dru(i)= (ru(i+1,k,lvl)-ru(i,k,lvl))*e2(i)
      drw(i)= (rw(i+1,k,lvl)-rw(i,k,lvl))*e2(i)
      dre(i)= (re(i+1,k,lvl)-re(i,k,lvl))*e2(i)
      su1= gm1*( .5*(um*um+wm*wm)*dr(i) -um*dru(i) -wm*drw(i) +dre(i))
      su2= -qqi*dr(i) +sx1(i,k)*dru(i) +sz1(i,k)*drw(i)
      sua= sc2*su1+sac*su2
      sub= sac*su1+sa2*su2
      dr (i)= ew3*dr(i) + sua
      dru(i)= ew3*dru(i) +sua*um +sub*sx1(i,k)
      drw(i)= ew3*drw(i) +sua*wm +sub*sz1(i,k)
      hh = (re(i,k,lvl)+p(i,k)+re(i+1,k,lvl)+
     &      p(i+1,k))/(r(i,k,lvl)+r(i+1,k,lvl))
      dre(i)= ew3*dre(i) +sua* hh    +sub * qqi
 30   continue
c
       dr (1) = 0.0
       dru(1) = 0.0
       drw(1) = 0.0
       dre(1) = 0.0
       dr (il) = 0.0
       dru(il) = 0.0
       drw(il) = 0.0
       dre(il) = 0.0
c**   summation ueber zwei elementseiten  (2. order)
      do 31 i=2,il
      p1(i,k) = p1(i,k) + dr(i)  - dr(i-1)
      p2(i,k) = p2(i,k) + dru(i) - dru(i-1)
      p4(i,k) = p4(i,k) + drw(i) - drw(i-1)
      p5(i,k) = p5(i,k) + dre(i) - dre(i-1)
 31   continue
c      write(*,*) 'nach 30 k= ',k
c
c**   ende  b l o c k  f
c
c**   ende der grossen schleife ueber k
   10 continue
c
c**   b l o c k  h
c
      do 40 k=2,kl
      do 40 i=2,il
      sens(i,k)  = abs ( p(i,k+1) - 2. * p(i,k) + p(i,k-1) ) /
     &       ( abs(p(i,k+1)) + 2.*abs(p(i,k)) + abs(p(i,k-1)) )
   40 continue
      do 41 i=2,il
      sens(i,1) = sens(i,2)
      sens(i,klp1) = sens(i,kl)
 41   continue
c
c**   fluesse in z-richtung
c
      do 70 i =2,il
c
c**   b l o c k  h
c
c      write(*,*) 'vor 51 i= ',i
      do 51 k=2,kl
      e2(k) = zkap2*amax1(sens(i,k-1),sens(i,k),sens(i,k+1))
      e4(k)     =         amax1( 0.0,(zkap4-e2(k)) )
      dr(k)   = e4(k)*( r(i,k+1,lvl)-2.*r(i,k,lvl)+r(i,k-1,lvl) )
      dru(k)  = e4(k)*( ru(i,k+1,lvl)-2.*ru(i,k,lvl)+ru(i,k-1,lvl) )
      drw(k)  = e4(k)*( rw(i,k+1,lvl)-2.*rw(i,k,lvl)+rw(i,k-1,lvl) )
      dre(k)  = e4(k)*( re(i,k+1,lvl)-2.*re(i,k,lvl)+re(i,k-1,lvl) )
      qqk = ( u(i,k)*(sx3(i,k)+sx3(i,k-1))
     &     + w(i,k)*(sz3(i,k)+sz3(i,k-1)) )*.5
      c2 = t(i,k)/wm2
      s2 = ((sx3(i,k)+sx3(i,k-1))**2+(sz3(i,k)+sz3(i,k-1))**2)*.25
      ac = sqrt(c2 * s2)
      spec= abs(qqk) + ac
      qqk = ( u(i,k)*(sx1(i,k)+sx1(i-1,k))
     &     + w(i,k)*(sz1(i,k)+sz1(i-1,k)) )*.5
      s2 = ((sx1(i,k)+sx1(i-1,k))**2+(sz1(i,k)+sz1(i-1,k))**2)*.25
      ac = sqrt(c2 * s2)
      specq= abs(qqk) + ac
      spec = spec *(1.+sqrt(specq/spec))
      dr (k)= spec*dr(k)
      dru(k)= spec*dru(k)
      drw(k)= spec*drw(k)
      dre(k)= spec*dre(k)
 51   continue
      do 52 k=2,kl-1
      dr (k) = dr (k) - dr (k+1)
      dru(k) = dru(k) - dru(k+1)
      drw(k) = drw(k) - drw(k+1)
      dre(k) = dre(k) - dre(k+1)
 52    continue
c                   summation oben,unten (4.order)
       dr (1) = 0.0
       dru(1) = 0.0
       drw(1) = 0.0
       dre(1) = 0.0
       dr (kl) = 0.0
       dru(kl) = 0.0
       drw(kl) = 0.0
       dre(kl) = 0.0
c      write(*,*) 'vor 52 '
      do 53 k=2,kl
      p1(i,k) = p1(i,k) + dr(k)  - dr(k-1)
      p2(i,k) = p2(i,k) + dru(k) - dru(k-1)
      p4(i,k) = p4(i,k) + drw(k) - drw(k-1)
      p5(i,k) = p5(i,k) + dre(k) - dre(k-1)
 53   continue
c
c      write(*,*) 'vor 53'
      do 54 k=2,kl-1
      e2(k)= zkap2*amax1(sens(i,k-1),sens(i,k),sens(i,k+1),sens(i,k+2))
      qqk= ( (u(i,k)+u(i,k+1))*sx3(i,k)
     &        + (w(i,k)+w(i,k+1))*sz3(i,k) )*.5
      c2 = (t(i,k)+t(i,k+1))/wm2 *.5
      s2 = sx3(i,k)*sx3(i,k)+sz3(i,k)*sz3(i,k)
      ac = sqrt(c2 * s2)
      ew1= abs(qqk+ac)
      ew2= abs(qqk-ac)
      ew3= abs(qqk)
      spec= amax1(ew1,ew2,ew3)
      ew1= amax1(ew1,spec*con1)
      ew2= amax1(ew2,spec*con1)
      ew3= amax1(ew3,spec*con1)
      sg1= (ew1 + ew2)*.5
      sg2= (ew1 - ew2)*.5
      sac= sg2/ac
      sc2= (sg1-ew3)/c2
      sa2= (sg1-ew3)/s2
      um= 0.5*(u(i,k)+u(i,k+1))
      wm= 0.5*(w(i,k)+w(i,k+1))
      dr(k) = (r (i,k+1,lvl)-r (i,k,lvl))*e2(k)
      dru(k)= (ru(i,k+1,lvl)-ru(i,k,lvl))*e2(k)
      drw(k)= (rw(i,k+1,lvl)-rw(i,k,lvl))*e2(k)
      dre(k)= (re(i,k+1,lvl)-re(i,k,lvl))*e2(k)
      su1= gm1*( .5*(um*um+wm*wm)*dr(k) -um*dru(k) -wm*drw(k) +dre(k) )
      su2= -qqk*dr(k) +sx3(i,k)*dru(k) +sz3(i,k)*drw(k)
      sua= sc2*su1+sac*su2
      sub= sac*su1+sa2*su2
      dr (k)= ew3*dr(k)  + sua
      dru(k)= ew3*dru(k) +sua*um +sub*sx3(i,k)
      drw(k)= ew3*drw(k) +sua*wm +sub*sz3(i,k)
      hh = (re(i,k,lvl)+p(i,k)+re(i,k+1,lvl)+
     &      p(i,k+1))/(r(i,k,lvl)+r(i,k+1,lvl))
      dre(k)= ew3*dre(k) +sua* hh    +sub * qqk
 54   continue
c      write(*,*) 'nach 53 '
       dr (1) = 0.0
       dru(1) = 0.0
       drw(1) = 0.0
       dre(1) = 0.0
       dr (kl) = 0.0
       dru(kl) = 0.0
       drw(kl) = 0.0
       dre(kl) = 0.0
c
c**   ende  b l o c k  h
c
c**                         summation oben,unten (2.order)
c
      do 60 k=2,kl
c fuer die JP Singh Version:
c      evol = ddt(i,k)/vol(i,k,lvl)
      evol= 1.
      p1(i,k)   = evol * (p1(i,k) + dr(k)- dr(k-1))
      p2(i,k)   = evol * (p2(i,k) + dru(k)- dru(k-1))
      p4(i,k)   = evol * (p4(i,k) + drw(k)- drw(k-1))
      p5(i,k)   = evol * (p5(i,k) + dre(k)- dre(k-1))
 60   continue
c
c
c**   ende der grossen schleife ueber k
 70   continue
c
      return
      end
C***
C***
C***
      subroutine eddys
      include'param.h'
      include'orga.h'
      include'consti.h'
      include'const.h'
      include'meshc.h'
      include'flow1.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &             ,xvk(nbmax),xhk(nbmax)
      dimension duz(2:km1),dwx(2:km1),txz(2:km1)
      dimension             omega(2:km1)
     &         ,epsm(kmax),fturb(2:km1),abn1(2:km1),uabs(2:km1)
      if (isep.eq.1) then
        call granvil
        return
      endif
      do 90 i = 2,il
      do 90 k = 2,kl
      eps(i,k,lvl) = 0.0
      if(vol(i,k,lvl).lt.1.e-20)write(6,*)'eddy-vol zer,lv,i,k',lvl,i,k
   90 continue
	if (isep.eq.2) return
      if(nson(nb).ne.9) then
      do 100 ii = 2,il
      i=ii
      if(ii.le.ilp1/2) i=ilp1/2+2-ii
      xi = (xc(i,2)+xc(i,1))*.5
      zi = (zc(i,2)+zc(i,1))*.5
      if (xi.lt. xtrau(nb) .and. zc(i,kl).gt.0. ) goto 100
      if (xi.lt. xtral(nb) .and. zc(i,kl).lt.0. ) goto 100
      kenn = 0
      if (xi.gt.xhk(nb)) then
      kenn = 1
      end if
      flotk = float(1-kenn)
      if (kenn.eq.0) then
        if (vol(i,2,lvl).lt.1.e-20)write(6,*)'eddy-vol zero at i=',i
        abk = edre * (qmu(i,1)+qmu(i,2)) / vol(i,2,lvl)
        t13 = u(i,2)*sz3(i,1)-w(i,2)*sx3(i,1)
        tauw = sqrt(t13*t13)*abk
      end if
      do 111 k=2,kl
      km=k-1
      kp=k+1
      ip=i+1
      im=i-1
      duz(k) =
     &  u(ip,k)*sz1(i,k)+u(i,kp)*sz3(i,k)-
     &  u(im,k)*sz1(im,k)-u(i,km)*sz3(i,km)
      dwx(k) =
     &  w(ip,k)*sx1(i,k)+w(i,kp)*sx3(i,k)-
     &  w(im,k)*sx1(im,k)-w(i,km)*sx3(i,km)
      txz(k) = (duz(k) - dwx(k))
      abk = 1. / (2.*vol(i,k,lvl))
      omega(k) = sqrt(txz(k)*txz(k)) * abk
 111  continue
      if (kenn.eq.0) then
        taumax=tauw
        do 112 k=2,kl
        tau =qmu(i,k)*omega(k)*edre
        if(tau.gt.taumax) taumax=tau
 112    continue
        tauw= taumax
        do 120 k = 2,kl
        zpl = 2./(qmu(i,1)+qmu(i,2))*rein
     &      *sqrt((r(i,1,lvl)+r(i,2,lvl))/2.*tauw)
        abn1(k)  = sqrt((xc(i,k) - xi)**2
     &                 +(zc(i,k) - zi)**2)
        fturb(k) = 1. - flotk*exp(-abn1(k)*zpl/26.)
  120   continue
      else
        do 126 k=2,kl
        abn1(k)  = sqrt((xc(i,k) - xi)**2
     &                 +(zc(i,k) - zi)**2)
        fturb(k) = 1.
  126   continue
      end if
      do 130 k = 2,kl
      epsm(k) = omega(k)*fturb(k)*abn1(k)
      uabs(k) = sqrt(u(i,k)*u(i,k)+w(i,k)*w(i,k))
  130 continue
      kmax1 = 2
      fmax = 0.0
      umax = 0.0
      umin = 1000000.
      do 133 k = 2,kl
      if (fmax.lt.epsm(k)) then
      fmax = epsm(k)
      kmax1 = k
      endif
      if(abn1(k).gt.0.5*(xhk(nb)-xvk(nb))) then
      goto 134
      endif
 133  continue
 134  continue
      zmin = 0.
      kk=4
      if (kenn.eq.0) then
      do 131 k = kl,4,-1
      if (u(i,k).lt.0.0 ) goto 132
 131  continue
      k=4
 132  continue
      endif
      kk=k-2
      if (kk.gt.2) zmin =abn1(kk+2)
      do 135 k = 2,kl
      if (umax.lt.uabs(k)) then
      umax = uabs(k)
      endif
      if (umin.gt.uabs(k)) then
      umin = uabs(k)
      kmin=k
      endif
  135 continue
      if (abs(fmax).lt.1.e-08 ) then
        zmax = 0.1
        epso1 = 0.0
      else
        abn11    = xc(i,kmax1) - (xc(i,1)+xc(i,2))/2.
        abn33    = zc(i,kmax1) - (zc(i,1)+zc(i,2))/2.
        zmax     = sqrt(abn11*abn11+abn33*abn33)
        udif = umax - umin
         if (kenn.eq.0) udif = umax
        fwake1 = zmax*fmax
        fwake2 = 1.00*zmax*udif*udif/fmax
        fwake = amin1(fwake1,fwake2)
        if (kenn.eq.1) then
          fwake = fwake2
        end if
        epso1 = 0.0168*1.6*rein*fwake
      end if
      do 140 k = 2,kl
      eps(i,k,lvl)=(0.41*abn1(k)*fturb(k))**2*omega(k)*rein*r(i,k,lvl)
  140 continue
        do 150 k = 2,kl
        epso = epso1/(1.+5.5*(0.52*abn1(k)/zmax)**6)*r(i,k,lvl)
        kcross = k
        if (eps(i,k,lvl).ge.epso) goto 145
  150     continue
  145   continue
        do 155 k = kcross,kl
        eps(i,k,lvl) = epso1/(1.+5.5*(0.52*abn1(k)/zmax)**6)*r(i,k,lvl)
  155   continue
       do 166 k=2,kl
        eps(i,k,lvl) = min(eps(i,k,lvl),3000.)
  166  continue
      if (udif.lt.0.2) then
      if(i.gt.ilp1/2) then
        do 167 k=2,kl
        eps(i,k,lvl) = eps(i-1,k,lvl)
  167   continue
      else
        do 168 k=2,kl
        eps(i,k,lvl) = eps(i+1,k,lvl)
  168   continue
       endif
      endif
  100 continue
      ksm = 6
      do 171 ns=1,nseg(nb,3)
      l1b=2
      if(ns.gt.1) l1b=l1e+1
      l1e= amin0(lbijk(nb,3,ns),il)
      if (lbtyp(nb,3,ns).ne.300) then
       do 170 i=l1b,l1e
       eps(i,2,lvl) = .25*(eps(i,1,lvl)+2.*eps(i,2,lvl)+eps(i,3,lvl))
       do 170 k=3,ksm
       eps(i,k,lvl)=.25*(eps(i,k-1,lvl)+2.*eps(i,k,lvl)+eps(i,k+1,lvl))
  170  continue
        if (xc(l1b,2) .lt. xc(l1e,2) ) then
          do 180 i=l1b,l1e
          do 180 k=2,kl
          eps(i,k,lvl) = .7*eps(i-1,k,lvl) + .3*eps(i,k,lvl)
  180     continue
        else
          do 190 i=l1e,l1b,-1
          do 190 k=2,kl
          eps(i,k,lvl) = .7*eps(i+1,k,lvl) + .3*eps(i,k,lvl)
  190     continue
        end if
      end if
  171 continue
      else
      sm=float(klp1+1)/2.
      do 300 i=2,il
      deps = eps(i,klp1,lvl)-eps(i,1,lvl)
      dabs = sqrt((xc(i,klp1)-xc(i,1))**2+(zc(i,klp1)-zc(i,1))**2 )
      dd = deps/dabs
      do 300 k=2,kl
      za=0.3*(abs(k-sm)+i-1.5)
      ff=1.-exp(-za)
      dab = sqrt((xc(i,k)-xc(i,1))**2 + (zc(i,k)-zc(i,1))**2 )
      eps(i,k,lvl) = (eps(i,1,lvl) + dd*dab)  * ff
 300  continue
      endif
      do 200 lb=1,4
      do 200 ns=1,nseg(nb,lb)
      lbeg=2
      if(ns.gt.1) lbeg=lend+1
      lend= lbijk(nb,lb,ns)
      vor = 1.
      if (lbtyp(nb,lb,ns).eq.300) vor = -1.
      if (lbtyp(nb,lb,ns).ge.300) then
       goto (210,212,218,220), lb
  210   continue
        lend = amin0(lend,kl)
        do 211 k=lbeg,lend
        eps(1,k,lvl)    = vor * eps(2,k,lvl)
  211   continue
        goto 222
  212   continue
        lend = amin0(lend,kl)
        do 213 k=lbeg,lend
        eps(ilp1,k,lvl) = vor * eps(il,k,lvl)
  213   continue
        goto 222
  218   continue
        lend = amin0(lend,il)
        do 219 i=lbeg,lend
        eps(i,1,lvl)    = vor * eps(i,2,lvl)
  219   continue
        goto 222
  220   continue
        lend = amin0(lend,il)
        do 221 i=lbeg,lend
        eps(i,klp1,lvl) = vor * eps(i,kl,lvl)
  221   continue
  222   continue
       elseif (lbtyp(nb,lb,ns).ge.200) then
        if(lb .eq. 3) then
         lend = amin0(lend,il)
         do 226 i=lbeg,lend
          l = ilp1+1 - i
          eps(i,1,lvl) = eps(l,2,lvl)
 226     continue
        elseif (lb.eq.1) then
	  do 227 k=2,kl
 227	  eps(1,k,lvl)=eps(il,k,lvl)
        elseif (lb.eq.2) then
	  do 228 k=2,kl
 228	  eps(ilp1,k,lvl)=eps(2,k,lvl)
        endif
       endif
 200   continue
c      do 230 i = 1,ilp1
c      do 230 k = 1,klp1
c test wegen addition in step2 / Anregung Arnone
c      qmu(i,k) = qmu(i,k) + eps(i,k,lvl)
c  230 continue
      end
C***
C***
C***
      subroutine granvil
C
c     IMPLICIT REAL*8(A-H,O-Z)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      COMMON /EDDY/     XTRAU(NBMAX),XTRAL(NBMAX)
     &             ,XVK(NBMAX),XHK(NBMAX)
      DIMENSION DUZ(2:KM1),DWX(2:KM1),TXZ(2:KM1)
      DIMENSION             OMEGA(2:KM1)
C+++++++++++++++++++++++++  changed  +++++++++++++++++
     &         ,EPSM(KMAX),FTURB(2:KM1),ABN1(KM1),UABS(KM1)
C                                            +++       +++  
C++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
c
C**   EVALUATION OF EDDY-VISCOSITY 
C                           ONLY VALID FOR WALL/ WAKE <=> LB=5
C
C+++++++++++++++++++++++++  new  +++++++++++++++++
      abn1(1)=0.
      uabs(1)=0.
C+++++++++++++++++++++++++++++++++++++++++++++++++
c     if (nt.eq.ntmax) write(99,*) il-1,' ,x,z+,delt,del1,del2,del3 '
      DO 90 I = 2,IL
      DO 90 K = 2,KL
      EPS(I,K,lvl) = 0.0
   90 CONTINUE
C
      IF(NSON(NB).NE.9) THEN
      DO 100 I = 2,IL
      XI = (XC(I,2)+XC(I,1))*.5
      ZI = (ZC(I,2)+ZC(I,1))*.5
      IF (XI.LT. XTRAU(NB) .AND. ZC(I,KL).GT.0. ) GOTO 100
      IF (XI.LT. XTRAL(NB) .AND. ZC(I,KL).LT.0. ) GOTO 100
      KENN = 0
      IF (XI.GT.XHK(NB)) THEN
C                                 WAKE
c     if(nt.eq.1) write(6,*) ' wake for i= ',i,'x= ',xi
      KENN = 1
      END IF
      FLOTK = FLOAT(1-KENN)
C**  COMPUTATION OF WALL-SHEAR-STRESS
C+++++++++++++++++++++++++  new  +++++++++++++++++
       utau =0.
C+++++++++++++++++++++++++++++++++++++++++++++++++
      IF (KENN.EQ.0) THEN
C**                        COMPUTATION OF WALL-SHEAR-STRESS
        ABK = EDRE * (QMU(I,1)+QMU(I,2)) / VOL(I,2,lvl)
        T13 = U(I,2)*SZ3(I,1)-W(I,2)*SX3(I,1)
        TAUW = SQRT(T13*T13)*ABK
C+++++++++++++++++++++++++  new  +++++++++++++++++
        utau = sqrt(tauw/(r(i,1,lvl)+r(i,2,lvl))*2.)
C+++++++++++++++++++++++++++++++++++++++++++++++++
      END IF
C**  COMPUTATION OF VORTICITY
      DO 111 K=2,KL
      KM=K-1
      KP=K+1
      IP=I+1
      IM=I-1
      DUZ(K) =
     &  U(IP,K)*SZ1(I,K)+U(I,KP)*SZ3(I,K)-
     &  U(IM,K)*SZ1(IM,K)-U(I,KM)*SZ3(I,KM)
      DWX(K) =
     &  W(IP,K)*SX1(I,K)+W(I,KP)*SX3(I,K)-
     &  W(IM,K)*SX1(IM,K)-W(I,KM)*SX3(I,KM)
      TXZ(K) = (DUZ(K) - DWX(K))
      ABK = 1. / (2.*VOL(I,K,lvl))
      OMEGA(K) = SQRT(TXZ(K)*TXZ(K)) * ABK
 111  CONTINUE
C**  VAN DRIEST-FACTOR
      IF (KENN.EQ.0) THEN
C                                 TAUMAX
        TAUMAX=TAUW
        DO 112 K=2,KL
        TAU =QMU(I,K)*OMEGA(K)*EDRE
        IF(TAU.GT.TAUMAX) TAUMAX=TAU
 112    CONTINUE
        TAUW= TAUMAX
C       TAUW= 0.5 * (TAUW + TAUMAX)
        DO 120 K = 2,KL
        ZPL = 2./(QMU(I,1)+QMU(I,2))*REIN
     &      *SQRT((R(I,1,lvl)+R(I,2,lvl))/2.*TAUW)
        ABN1(K)  = SQRT((XC(I,K) - XI)**2
     &                 +(ZC(I,K) - ZI)**2)
        POWER = ABN1(K)*ZPL/26.
	IF (POWER.GT.50.) THEN
	TERM=0.0
	ELSE
	TERM=FLOTK*EXP(-POWER)
	ENDIF
        FTURB(K) = 1. - TERM
  120   CONTINUE
      ELSE
        DO 126 K=2,KL
        ABN1(K)  = SQRT((XC(I,K) - XI)**2
     &                 +(ZC(I,K) - ZI)**2)
        FTURB(K) = 1.
  126   CONTINUE
      END IF
C**   LENGTH SCALE OF BOUNDARY LAYER
      DO 130 K = 2,KL
      EPSM(K) = OMEGA(K)*FTURB(K)*ABN1(K)
      UABS(K) = SQRT(U(I,K)*U(I,K)+W(I,K)*W(I,K))
  130 CONTINUE
C**   SEARCH FOR FMAX,KMAX1,UMAX,UMIN
      KMAX1 = 2
      FMAX = 0.0
      UMAX = 0.0
      UMIN = 1000000.
C
      DO 133 K = 2,KL
      IF (FMAX.LT.EPSM(K)) THEN
      FMAX = EPSM(K)
      KMAX1 = K
      ENDIF
c     IF(ABN1(K).GT.0.5*(XHK(NB)-XVK(NB))) THEN
c     GOTO 134
c     ENDIF
 133  CONTINUE
 134  CONTINUE
C+++++++++++++++++++++++++++++++++++++++++++++++++++
C         search for umax umin is moved down
C+++++++++++++++++++++++++++++++++++++++++++++++++++
C               ZMIN SOLL ABLOESEBLASEN BERUECKSICHTIGEN
      ZMIN = 0.
      KK=4
      IF (KENN.EQ.0) THEN
      DO 131 K = KL,4,-1
      IF (U(I,K).LT.0.0 ) GOTO 132
 131  CONTINUE
      K=4
 132  CONTINUE
      ENDIF
      KK=K-2
      IF (KK.GT.2) ZMIN =ABN1(KK+2)
c
      IF (ABS(FMAX).LT.1.E-08 ) THEN
        ZMAX = 0.1
        EPSO1 = 0.0
C+++++++++++++++++++++++++  new  +++++++++++++++++
          ckleb= .52
          ccp= 1.6
C+++++++++++++++++++++++++++++++++++++++++++++++++
      ELSE
C       ZMAX     = ABN1(kmax1) - ZMIN
        ZMAX     = ABN1(kmax1)
C+++++++++++++++++++++++++  new  or changed +++++++++++++++++
      uamax = .0
      kamax = 2
      fn =2.2
C++++++++++++++ moved from above 
      DO 135 K = 2,KL
      IF (UMAX.LT.UABS(K) .and.abn1(k).lt.fn*abn1(kmax1)) THEN
      UMAX = UABS(K)
      kuma=k
      ENDIF
      IF (UMIN.GT.UABS(K)) THEN
      UMIN = UABS(K)
      KMIN=K
      ENDIF
  135 CONTINUE
C++++++++++++++ new
c                    Beta
        if(utau.ne.0.0) then
         k =kuma
         ds=sqrt((xc(i+1,k)-xc(i-1,k))**2+(zc(i+1,k)-zc(i-1,k))**2)
         ux=-(p(i+1,k)-p(i-1,k))/(ds*r(i,k,lvl)*uabs(k))
         bet=-zmax*ux/utau
          bet = max(-.112,bet)
         ckleb=2./3.-.01312/(.1724+bet)
         ccp= (3.-4.*ckleb)/(2*ckleb*(2.-3.*ckleb+ckleb**3))
        else
         ckleb=2./3.-.01312/.0604
         ccp= (3.-4.*ckleb)/(2*ckleb*(2.-3.*ckleb+ckleb**3))
        endif
c       if (nt.eq.4)
c     & write(6,*)'ux,bet,ckl,ccp',i,k,ux,bet,ckleb,ccp
C**  DETERMINATION OF THE OUTER VISCOSITY (ONLY A PART)
c       UDIF = UMAX - UMIN
c        IF (KENN.EQ.0) UDIF = UMAX
        UDIF = UMAX
        FWAKE1 = ZMAX*FMAX
        FWAKE2 = 1.00*ZMAX*UDIF*UDIF/FMAX
        FWAKE = AMIN1(FWAKE1,FWAKE2)
        IF (KENN.EQ.1) THEN
          FWAKE = FWAKE2
        END IF
        EPSO1 = 0.0168*ccp*REIN*FWAKE
C+++++++++++++++++++++++++++++++++++++++++++++++++
      END IF
CC    IF (KENN.EQ.0) THEN
C**                         DETERMINATION OF THE INNER VISCOSITY
        DO 140 K = 2,KL
      EPS(I,K,lvl) = (0.41*ABN1(K)*FTURB(K))**2*OMEGA(K)*REIN*R(I,K,lvl)
  140   CONTINUE
CC                      EDDY PROFILE IM WAKE AUCH GRENZSCHICHT ARTIG
CC                       WENN KENN=0 FALL COMMENTIERT
CC    IF (KENN.EQ.0) THEN
C       FT=1.
C       IF(FTURB(KK).GT.0.) FT=FTURB(KK)
C       DO 141 K = 2,KK
C       EPS(I,K,lvl) = EPS(I,KK,lvl)*(FTURB(K)/FT)**2
C       EPS(I,K,lvl) = EPS(I,KK,lvl)*(FTURB(K)/FT) *ABN1(K)/ABN1(KK)
C 141   CONTINUE
CC    END IF
C**  DETERMINATION OF FULL OUTER VISCOSITY AND COMPARISON WITH THE INNER
C       DO 150 K = KK,KL
        DO 150 K = 2,KL
C ORIGINAL B/L CKLEB=.3    STOCK/ HAASE ==> CKLEB=.52
        EPSO = EPSO1/(1.+5.5*(ckleb*ABN1(K)/ZMAX)**6)*R(I,K,lvl)
        KCROSS = K
        IF (EPS(I,K,lvl).GE.EPSO) GOTO 145
  150     CONTINUE
  145   CONTINUE
        DO 155 K = KCROSS,KL
        EPS(I,K,lvl) = EPSO1/(1.+5.5*(ckleb*ABN1(K)/ZMAX)**6)*R(I,K,lvl)
  155   CONTINUE
CC    ELSE
C       DO 165 K=2,KL
C       EPS(I,K,lvl) = EPSO1/(1.+5.5*(ckleb*ABN1(K)/ZMAX)**6)*R(I,K,lvl)
C 165   CONTINUE
CC    END IF
C
C                      RESTRICT EDDY FOR LARGE RE NUMBER CASES
c      DO 166 K=2,KL
c       EPS(I,K,lvl) = MIN(EPS(I,K,lvl),3000.)
c 166  CONTINUE
C
C        if WAKE PROFILE has only very small udif
      IF (kenn.eq.1.and.UDIF.LT.0.2) THEN
      IF(I.GT.ILP1/2) THEN
        DO 167 K=2,KL
        EPS(I,K,lvl) = EPS(I-1,K,lvl)
  167   CONTINUE
      ELSE
        DO 168 K=2,KL
        EPS(I,K,lvl) = EPS(I+1,K,lvl)
  168   CONTINUE
       ENDIF
      ENDIF
C
  100 CONTINUE
C                   +     
C**   SMOOTHING OF EDDY VISCOSITY ACROSS COMPUTATIONAL WAKE CENTER
C**                   I.E.    FOR SEGMENTS WITH LBTYB .NE. 300
      KSM = 6
      DO 171 NS=1,NSEG(NB,3)
      L1B=2
      IF(NS.GT.1) L1B=L1E+1
      L1E= AMIN0(LBIJK(NB,3,NS),IL)
      IF (LBTYP(NB,3,NS).NE.300) THEN
       DO 170 I=L1B,L1E
       EPS(I,2,lvl) = .25*(EPS(I,1,lvl)+2.*EPS(I,2,lvl)+EPS(I,3,lvl))
       DO 170 K=3,KSM
       EPS(I,K,lvl)=.25*(EPS(I,K-1,lvl)+2.*EPS(I,K,lvl)+EPS(I,K+1,lvl))
  170  CONTINUE
C**   RELAXING IN X-DIRECTION
        IF (XC(L1B,2) .LT. XC(L1E,2) ) THEN
          DO 180 I=L1B,L1E
          DO 180 K=2,KL
          EPS(I,K,lvl) = .7*EPS(I-1,K,lvl) + .3*EPS(I,K,lvl)
  180     CONTINUE
        ELSE
          DO 190 I=L1E,L1B,-1
          DO 190 K=2,KL
          EPS(I,K,lvl) = .7*EPS(I+1,K,lvl) + .3*EPS(I,K,lvl)
  190     CONTINUE
        END IF
      END IF
  171 CONTINUE
C
      ELSE
C                        CUT BLOCK / EPS LINEAR INTERPOLIERT
C NUR FUER SEHR SCHMALE BLOECKE INNERHALB DES WAKES
      SM=FLOAT(KLP1+1)/2.
      DO 300 I=2,IL
      DEPS = EPS(I,KLP1,lvl)-EPS(I,1,lvl)
      DABS = SQRT((XC(I,KLP1)-XC(I,1))**2+(ZC(I,KLP1)-ZC(I,1))**2 )
      DD = DEPS/DABS
      DO 300 K=2,KL
      ZA=0.3*(ABS(K-SM)+I-1.5)
      FF=1.-EXP(-ZA)
      DAB = SQRT((XC(I,K)-XC(I,1))**2 + (ZC(I,K)-ZC(I,1))**2 )
      EPS(I,K,lvl) = (EPS(I,1,lvl) + DD*DAB)  * FF
 300  CONTINUE
C
      ENDIF
C
C                  RANDBEDINGUNGEN
C
      DO 200 LB=1,4
      DO 200 NS=1,NSEG(NB,LB)
      LBEG=2
      IF(NS.GT.1) LBEG=LEND+1
      LEND= LBIJK(NB,LB,NS)
      VOR = 1.
      IF (LBTYP(NB,LB,NS).EQ.300) VOR = -1.
      IF (LBTYP(NB,LB,NS).GE.300) THEN
C
       GOTO (210,212,218,220), LB
  210   CONTINUE
        LEND = AMIN0(LEND,KL)
        DO 211 K=LBEG,LEND
        EPS(1,K,lvl)    = VOR * EPS(2,K,lvl)
  211   CONTINUE
        GOTO 222
C
  212   CONTINUE
        LEND = AMIN0(LEND,KL)
        DO 213 K=LBEG,LEND
        EPS(ILP1,K,lvl) = VOR * EPS(IL,K,lvl)
  213   CONTINUE
        GOTO 222
C
  218   CONTINUE
        LEND = AMIN0(LEND,IL)
        DO 219 I=LBEG,LEND
        EPS(I,1,lvl)    = VOR * EPS(I,2,lvl)
  219   CONTINUE
        GOTO 222
C
  220   CONTINUE
        LEND = AMIN0(LEND,IL)
        DO 221 I=LBEG,LEND
        EPS(I,KLP1,lvl) = VOR * EPS(I,KL,lvl)
  221   CONTINUE
C
  222   CONTINUE
C
       ELSEIF (LBTYP(NB,LB,NS).GE.200) THEN
        IF(LB .EQ. 3) THEN
         LEND = AMIN0(LEND,IL)
C
         DO 226 I=LBEG,LEND
          L = ILP1+1 - I
          EPS(I,1,lvl) = EPS(L,2,lvl)
 226     CONTINUE
C
        elseif (lb.eq.1) then
	  do 227 k=2,kl
 227	  eps(1,k,lvl)=eps(il,k,lvl)
        elseif (lb.eq.2) then
	  do 228 k=2,kl
 228	  eps(ilp1,k,lvl)=eps(2,k,lvl)
        endif
       endif
 200   continue
c      do 230 i = 1,ilp1
c      do 230 k = 1,klp1
c test wegen addition in step2 / Anregung Arnone
c      qmu(i,k) = qmu(i,k) + eps(i,k,lvl)
c  230 continue
      end
C
        ENDIF
       ENDIF
 200   CONTINUE
C
C**   EDDY-VISCOSITY DETERMINATION COMPLETED
C
      RETURN
      END
C***
C***
C***
      subroutine farfield
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'comm.h'
      dimension anx(ikmax),anz(ikmax)
      goto(10,20,50,60), lb
c	for lb=1
 10   continue
      do 11 k=lbeg,lend
      anz(k) = -sqrt ( sx1(1,k)**2 + sz1(1,k)**2 )
      anx(k) = sx1(1,k) / anz(k)
      anz(k) = sz1(1,k) / anz(k)
      u(1,k) = 2.*u(2,k) - u(3,k)
      w(1,k) = 2.*w(2,k) - w(3,k)
      t(1,k) = 2.*t(2,k) - t(3,k)
      qni = uinf   * anx(k) + winf   * anz(k)
      qne = u(1,k) * anx(k) + w(1,k) * anz(k)
      qn  = (qni + qne)*0.5 + (sqrt(t(1,k)) - 1.) / (gm1*wmach)
      	if (wmach.lt.1.) then
      abk = (sqrt(t(1,k))- 1.) / (wmach*gm1) +
     &                             0.5*(qne-qni)*cvmgt(1.,-1.,qn.le.0.)
      u(1,k) = cvmgt(uinf,u(1,k),qn.le.0.0) + abk*anx(k)
      w(1,k) = cvmgt(winf,w(1,k),qn.le.0.0) + abk*anz(k)
      t(1,k) = (( 1.+sqrt(t(1,k)) )*0.5 + gm1*wmach*0.25*(qne-qni))**2
      if(p(2,k).lt.1.e-20)write(6,*)'p(2,k) zero in farf,k,nb,lb,ns'
     &   ,k,nb,lb,ns
      abk    = pinf / p(2,k) * r(2,k,lvl)**gamma
      r(1,k,lvl) = ( t(1,k) * cvmgt(1.,abk,qn.le.0.0) )**(1./gm1)
	else
	if (qn.lt.0.) then
	w(1,k)=winf
	u(1,k)=uinf
	t(1,k)=1.
	r(1,k,lvl)=1.
	else
	u(1,k)=2.*u(2,k)-u(3,k)
	w(1,k)=2.*w(2,k)-w(3,k)
	t(1,k)=2.*t(2,k)-t(3,k)
	r(1,k,lvl)=2.*r(2,k,lvl)-r(3,k,lvl)
	endif
	endif
      p(1,k) = r(1,k,lvl) * t(1,k) * pinf
      ru(1,k,lvl) = r(1,k,lvl) * u(1,k)
      rw(1,k,lvl) = r(1,k,lvl) * w(1,k)
      re(1,k,lvl) = p(1,k)/gm1 + 0.5 * ( rw(1,k,lvl)*w(1,k)
     &                             + ru(1,k,lvl)*u(1,k) )
  11  continue
	r (1,1,lvl)=2.*r (2,2,lvl)-r (3,3,lvl)
	rw(1,1,lvl)=2.*rw(2,2,lvl)-rw(3,3,lvl)
	ru(1,1,lvl)=2.*ru(2,2,lvl)-ru(3,3,lvl)
	re(1,1,lvl)=2.*re(2,2,lvl)-re(3,3,lvl)
	p (1,1)=2.*p (2,2)-p (3,3)
	t (1,1)=2.*t (2,2)-t (3,3)
	u (1,1)=2.*u (2,2)-u (3,3)
	w (1,1)=2.*w (2,2)-w (3,3)
	r (1,klp1,lvl)=2.*r (2,kl,lvl)-r (3,kl-1,lvl)
	ru(1,klp1,lvl)=2.*ru(2,kl,lvl)-ru(3,kl-1,lvl)
	rw(1,klp1,lvl)=2.*rw(2,kl,lvl)-rw(3,kl-1,lvl)
	re(1,klp1,lvl)=2.*re(2,kl,lvl)-re(3,kl-1,lvl)
	p (1,klp1)=2.*p (2,kl)-p (3,kl-1)
	t (1,klp1)=2.*t (2,kl)-t (3,kl-1)
	w (1,klp1)=2.*w (2,kl)-w (3,kl-1)
	u (1,klp1)=2.*u (2,kl)-u (3,kl-1)
      return
c	for lb=2
 20   continue
      do 21 k=lbeg,lend
      anz(k) = sqrt ( sx1(il,k)**2 + sz1(il,k)**2 )
      if (anz(k).lt.1.e-20)write(6,*)'anz zero in farf(2),k,nb,lb,ns'
     & ,k,nb,lb,ns
      anx(k) = sx1(il,k) / anz(k)
      anz(k) = sz1(il,k) / anz(k)
      u(ilp1,k) = 2.*u(il,k) - u(il-1,k)
      w(ilp1,k) = 2.*w(il,k) - w(il-1,k)
      t(ilp1,k) = 2.*t(il,k) - t(il-1,k)
      qni = uinf      * anx(k) + winf      * anz(k)
      qne = u(ilp1,k) * anx(k) + w(ilp1,k) * anz(k)
      qn  = (qni + qne)*0.5 + (sqrt(t(ilp1,k)) - 1.)/(gm1*wmach)
      	if (wmach.lt.1.) then
      abk = (sqrt(t(ilp1,k))-1.) / (wmach*gm1) +
     &                             0.5*(qne-qni)*cvmgt(1.,-1.,qn.le.0.)
      u(ilp1,k) = cvmgt(uinf,u(ilp1,k),qn.le.0.0) + abk*anx(k)
      w(ilp1,k) = cvmgt(winf,w(ilp1,k),qn.le.0.0) + abk*anz(k)
      t(ilp1,k) =
     &        ((1.+sqrt(t(ilp1,k)))*0.5+gm1*wmach*0.25*(qne-qni))**2
      abk       = pinf / p(il,k) * r(il,k,lvl)**gamma
      r(ilp1,k,lvl) = ( t(ilp1,k) * cvmgt(1.,abk,qn.le.0.0) )**(1./gm1)
	else
	if (qn.lt.0.) then
	w(ilp1,k)=winf
	u(ilp1,k)=uinf
	t(ilp1,k)=1.
	r(ilp1,k,lvl)=1.
	else
	u(ilp1,k)=2.*u(il,k)-u(il-1,k)
	w(ilp1,k)=2.*w(il,k)-w(il-1,k)
	t(ilp1,k)=2.*t(il,k)-t(il-1,k)
	r(ilp1,k,lvl)=2.*r(il,k,lvl)-r(il-1,k,lvl)
	endif
	endif
      p(ilp1,k) = r(ilp1,k,lvl) * t(ilp1,k) * pinf
      ru(ilp1,k,lvl) = r(ilp1,k,lvl) * u(ilp1,k)
      rw(ilp1,k,lvl) = r(ilp1,k,lvl) * w(ilp1,k)
      re(ilp1,k,lvl) = p(ilp1,k)/gm1 + 0.5*(rw(ilp1,k,lvl) * w(ilp1,k)
     &                                + ru(ilp1,k,lvl) * u(ilp1,k) )
  21  continue
	r (ilp1,1,lvl)=2.*r (il,2,lvl)-r (il-1,3,lvl)
	ru(ilp1,1,lvl)=2.*ru(il,2,lvl)-ru(il-1,3,lvl)
	rw(ilp1,1,lvl)=2.*rw(il,2,lvl)-rw(il-1,3,lvl)
	re(ilp1,1,lvl)=2.*re(il,2,lvl)-re(il-1,3,lvl)
	p (ilp1,1)=2.*p (il,2)-p (il-1,3)
	t (ilp1,1)=2.*t (il,2)-t (il-1,3)
	u (ilp1,1)=2.*u (il,2)-u (il-1,3)
	w (ilp1,1)=2.*w (il,2)-w (il-1,3)
	r (ilp1,klp1,lvl)=2.*r (il,kl,lvl)-r (il-1,kl-1,lvl)
	ru(ilp1,klp1,lvl)=2.*ru(il,kl,lvl)-ru(il-1,kl-1,lvl)
	rw(ilp1,klp1,lvl)=2.*rw(il,kl,lvl)-rw(il-1,kl-1,lvl)
	re(ilp1,klp1,lvl)=2.*re(il,kl,lvl)-re(il-1,kl-1,lvl)
	p (ilp1,klp1)=2.*p (il,kl)-p (il-1,kl-1)
	t (ilp1,klp1)=2.*t (il,kl)-t (il-1,kl-1)
	u (ilp1,klp1)=2.*u (il,kl)-u (il-1,kl-1)
	w (ilp1,klp1)=2.*w (il,kl)-w (il-1,kl-1)
      r(ilp1,2,lvl)=2.*r(il,3,lvl)-r(il-1,4,lvl)
      p(ilp1,2)=2.*p(il,3)-p(il-1,4)
      return
c	for lb=3
 50   continue
      do 51 i=lbeg,lend
      anz(i) = -sqrt ( sx3(i,1)**2 + sz3(i,1)**2 )
      if (anz(i).lt.1.e-20)write(6,*)'anz zero in farf(3),i,nb,lb,ns'
     & ,i,nb,lb,ns
      anx(i) = sx3(i,1) / anz(i)
      anz(i) = sz3(i,1) / anz(i)
      u(i,1) = 2.*u(i,2) - u(i,3)
      w(i,1) = 2.*w(i,2) - w(i,3)
      t(i,1) = 2.*t(i,2) - t(i,3)
      qni =  uinf   * anx(i) + winf   * anz(i)
      qne =  u(i,1) * anx(i) + w(i,1) * anz(i)
      qn  = (qni + qne)*0.5 + (sqrt(t(i,1))- 1.)/(gm1*wmach)
      	if (wmach.lt.1.) then
      abk = (sqrt(t(i,1))-1.) / (wmach*gm1) +
     &                             0.5*(qne-qni)*cvmgt(1.,-1.,qn.le.0.)
      u(i,1) = cvmgt(uinf,u(i,1),qn.le.0.0) + abk*anz(i)
      w(i,1) = cvmgt(winf,w(i,1),qn.le.0.0) + abk*anz(i)
      t(i,1) = ((1.+sqrt(t(i,1)))*0.5+gm1*wmach*0.25*(qne-qni))**2
      abk    = pinf / p(i,2) * r(i,2,lvl)**gamma
      r(i,1,lvl) = ( t(i,1)*cvmgt(1.,abk,qn.le.0.0) )**(1./gm1)
	else
	if (qn.lt.0.) then
	w(i,1)=winf
	u(i,1)=uinf
	t(i,1)=1.
	r(i,1,lvl)=1.
	else
	u(i,1)=2.*u(i,2)-u(i,3)
	w(i,1)=2.*w(i,2)-w(i,3)
	t(i,1)=2.*t(i,2)-t(i,3)
	r(i,1,lvl)=2.*r(i,2,lvl)-r(i,3,lvl)
	endif
	endif
      p(i,1) = r(i,1,lvl) * t(i,1) * pinf
      ru(i,1,lvl) = r(i,1,lvl) * u(i,1)
      rw(i,1,lvl) = r(i,1,lvl) * w(i,1)
      re(i,1,lvl) = p(i,1)/gm1 + 0.5 * ( rw(i,1,lvl) * w(i,1)
     &                             + ru(i,1,lvl) * u(i,1) )
  51  continue
      return
c	for lb=4
 60   continue
      do 61 i=lbeg,lend
      anz(i) = sqrt ( sx3(i,kl)**2 + sz3(i,kl)**2 )
      if (anz(i).lt.1.e-20) then
      write (6,*) 'i i-1 kl ', i,i-1,kl
                           write(6,*)'anz zero in farf(4),i,nb,lb,ns'
     & ,i,nb,lb,ns
      endif
505   continue
      anx(i) = sx3(i,kl) / anz(i)
      anz(i) = sz3(i,kl) / anz(i)
       u(i,klp1) = 2.*u(i,kl) - u(i,kl-1)
       w(i,klp1) = 2.*w(i,kl) - w(i,kl-1)
       t(i,klp1) = 2.*t(i,kl) - t(i,kl-1)
       qni = uinf      * anx(i) + winf      * anz(i)
       qne = u(i,klp1) * anx(i) + w(i,klp1) * anz(i)
       qn  = (qni + qne)*0.5 + (sqrt(t(i,klp1)) - 1.)/(gm1*wmach)
      	if (wmach.lt.1.) then
      abk = (sqrt(t(i,klp1))-1.) / (wmach*gm1) +
     &                             0.5*(qne-qni)*cvmgt(1.,-1.,qn.le.0.)
      u(i,klp1) = cvmgt(uinf,u(i,klp1),qn.le.0.0) + abk*anx(i)
      w(i,klp1) = cvmgt(winf,w(i,klp1),qn.le.0.0) + abk*anz(i)
      t(i,klp1) =
     &        ((1.+sqrt(t(i,klp1)))*0.5+gm1*wmach*0.25*(qne-qni))**2
      abk       = pinf / p(i,kl) * r(i,kl,lvl)**gamma
      r(i,klp1,lvl) = (t(i,klp1)*cvmgt(1.,abk,qn.le.0.0) )**(1./gm1)
	else
	if (qn.lt.0.) then
	w(i,klp1)=winf
	u(i,klp1)=uinf
	t(i,klp1)=1.
	r(i,klp1,lvl)=1.
	else
	u(i,klp1)=2.*u(i,kl)-u(i,kl-1)
	w(i,klp1)=2.*w(i,kl)-w(i,kl-1)
	t(i,klp1)=2.*t(i,kl)-t(i,kl-1)
	r(i,klp1,lvl)=2.*r(i,kl,lvl)-r(i,kl-1,lvl)
	endif
	endif
      p(i,klp1) = r(i,klp1,lvl) * t(i,klp1) * pinf
      ru(i,klp1,lvl) = r(i,klp1,lvl) * u(i,klp1)
      rw(i,klp1,lvl) = r(i,klp1,lvl) * w(i,klp1)
      re(i,klp1,lvl) = p(i,klp1)/gm1 + 0.5*(rw(i,klp1,lvl) * w(i,klp1)
     &                                + ru(i,klp1,lvl) * u(i,klp1) )
  61  continue
c  the corner values updates were missing 
c  this was added on 16 April 1997. See its effect if any.
	r (1,klp1,lvl)=2.*r (2,kl,lvl)-r (3,kl-1,lvl)
	ru(1,klp1,lvl)=2.*ru(2,kl,lvl)-ru(3,kl-1,lvl)
	rw(1,klp1,lvl)=2.*rw(2,kl,lvl)-rw(3,kl-1,lvl)
	re(1,klp1,lvl)=2.*re(2,kl,lvl)-re(3,kl-1,lvl)
	p (1,klp1)=2.*p (2,kl)-p (3,kl-1)
	t (1,klp1)=2.*t (2,kl)-t (3,kl-1)
	u (1,klp1)=2.*u (2,kl)-u (3,kl-1)
	w (1,klp1)=2.*w (2,kl)-w (3,kl-1)
	r (ilp1,klp1,lvl)=2.*r (il,kl,lvl)-r (il-1,kl-1,lvl)
	ru(ilp1,klp1,lvl)=2.*ru(il,kl,lvl)-ru(il-1,kl-1,lvl)
	rw(ilp1,klp1,lvl)=2.*rw(il,kl,lvl)-rw(il-1,kl-1,lvl)
	re(ilp1,klp1,lvl)=2.*re(il,kl,lvl)-re(il-1,kl-1,lvl)
	p (ilp1,klp1)=2.*p (il,kl)-p (il-1,kl-1)
	t (ilp1,klp1)=2.*t (il,kl)-t (il-1,kl-1)
	u (ilp1,klp1)=2.*u (il,kl)-u (il-1,kl-1)
	w (ilp1,klp1)=2.*w (il,kl)-w (il-1,kl-1)
      return
      end
C***
C***
C***
      subroutine fivo2
      include 'param.h'
      include 'orga.h'
      include 'flow2.h'
      include 'meshc.h'
      include 'headc.h'
      include 'consti.h'
      dimension x(imax,kmax),z(imax,kmax)
      equivalence (x,ru0),(z,rw0)
      thri = 1./3.
      do 10 k=2,kl
      do 10 i=1,il
      r38x       = x(i,k-1) - x(i,k)
      r38z       = z(i,k-1) - z(i,k)
      r74x       = x(i,k)   - x(i,k-1)
      r74z       = z(i,k)   - z(i,k-1)
      sx1(i,k)   = 0.5 * ( r74z - r38z )
      sz1(i,k)   = 0.5 * ( r38x - r74x )
   10 continue
      do 20 k=2,kl
      do 20 i=2,il
      r27x       = x(i-1,k-1) - x(i,k)
      r27z       = z(i-1,k-1) - z(i,k)
      r63x       = x(i-1,k)   - x(i,k-1)
      r63z       = z(i-1,k)   - z(i,k-1)
      vol(i,k,lvl)   = 0.5 * ( r27z*r63x - r27x*r63z )
   20 continue
      do 30  k=1,kl
      do 30  i=2,il
      r75x       = x(i,k)   - x(i-1,k)
      r75z       = z(i,k)   - z(i-1,k)
      r68x       = x(i-1,k) - x(i,k)
      r68z       = z(i-1,k) - z(i,k)
      sx3(i,k)   = 0.5 * ( r68z - r75z )
      sz3(i,k)   = 0.5 * ( r75x - r68x )
   30 continue
      do 40 k=2,kl
      do 40 i=2,il
        if(vol(i,k,lvl).le. 0.0) then
         write(6,*)'n,x/z ',nb,i,k,vol(i,k,lvl)
         write(6,*) 'i  ,k   ',x(i  ,k  ),z(i  ,k  )
         write(6,*) 'i-1,k   ',x(i-1,k  ),z(i-1,k  )
         write(6,*) 'i  ,k-1 ',x(i  ,k-1),z(i  ,k-1)
         write(6,*) 'i-1,k-1 ',x(i-1,k-1),z(i-1,k-1)
         stop 'neg. vol'
        endif
   40 continue
      return
      end
C***
C***
C***
      subroutine forceb
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                 ,xvk(nbmax),xhk(nbmax)
      dimension txx(ikmax),txz(ikmax),tzz(ikmax)
      dimension fxb(nbmax),fzb(nbmax),areab(nbmax),nsub(nbmax)
      save fxb,fzb,areab,nsub
      fx = 0.0
      fz = 0.0
      area = 0.0
      do 100 lb=1,4
      do 100 ns=1,nseg(nb,lb)
      if (lbtyp(nb,lb,ns) .eq. 300) then
      lbeg = 2
      if (ns.gt.1) lbeg = lbijk(nb,lb,ns-1) +1
      lend = lbijk(nb,lb,ns)
      goto(10,20,50,60), lb
 10   continue
      lend = min(kl,lend)
      do 11 k=lbeg,lend
      abk = edre * (qmu(1,k)+qmu(2,k)) / vol(2,k,lvl)
      txx(k) = abk * z066 *
     &          ( 2. * u(2,k) * sx1(1,k) - w(2,k) * sz1(1,k) )
      tzz(k) = abk * z066 *
     &          ( 2. * w(2,k) * sz1(1,k) - u(2,k) * sx1(1,k) )
      txz(k) = abk * ( u(2,k) * sz1(1,k) + w(1,k) * sx1(1,k) )
  11  continue
      do 12 k=lbeg,lend
      fx = fx + (-(p(1,k) + p(2,k))*.5 + txx(k)) * sx1(1,k)
     &                                 + txz(k)  * sz1(1,k)
      fz = fz + (-(p(1,k) + p(2,k))*.5 + tzz(k)) * sz1(1,k)
     &                                 + txz(k)  * sx1(1,k)
      area = area + abs(sz1(1,k))
  12  continue
      goto 100
 20   continue
      lend = min(kl,lend)
      do 21 k=lbeg,lend
      abk = edre * (qmu(il,k)+qmu(ilp1,k)) / vol(il,k,lvl)
      txx(k) = abk * z066 *
     &        ( 2. * u(il,k) * sx1(il,k) - w(il,k) * sz1(il,k) )
      tzz(k) = abk * z066 *
     &        ( 2. * w(il,k) * sz1(il,k) - u(il,k) * sx1(il,k) )
      txz(k) = abk * (u(il,k) * sz1(il,k) + w(il,k) * sx1(il,k))
  21  continue
      do 22 k=lbeg,lend
      fx = fx + ( (p(ilp1,k) + p(il,k))*.5 + txx(k)) * sx1(il,k)
     &                                     + txz(k)  * sz1(il,k)
      fz = fz + ( (p(ilp1,k) + p(il,k))*.5 + tzz(k)) * sz1(il,k)
     &                                     + txz(k)  * sx1(il,k)
      area = area + abs(sz1(il,k))
  22  continue
      goto 100
 50   continue
      lend = min(il,lend)
      do 51 i=lbeg,lend
      abk = edre * (qmu(i,1)+qmu(i,2)) / vol(i,2,lvl)
      txx(i) = abk * z066 *
     &          ( 2. * u(i,2) * sx3(i,1) - w(i,2) * sz3(i,1) )
      tzz(i) = abk * z066 *
     &          ( 2. * w(i,2) * sz3(i,1) - u(i,2) * sx3(i,1) )
      txz(i) = abk * ( u(i,2) * sz3(i,1) + w(i,2) * sx3(i,1) )
  51  continue
      do 52 i=lbeg,lend
      fx = fx + (-(p(i,1) + p(i,2))*.5 + txx(i)) * sx3(i,1)
     &                                 + txz(i)  * sz3(i,1)
      fz = fz + (-(p(i,1) + p(i,2))*.5 + tzz(i)) * sz3(i,1)
     &                                 + txz(i)  * sx3(i,1)
      area = area + abs(sz3(i,1))
  52  continue
      goto 100
 60   continue
      lend = min(il,lend)
      do 61 i=lbeg,lend
      abk =  edre * (qmu(i,kl)+qmu(i,klp1)) / vol(i,kl,lvl)
      txx(i) = abk * z066 *
     &        ( 2. * u(i,kl) * sx3(i,kl) - w(i,kl) * sz3(i,kl) )
      tzz(i) = abk * z066 *
     &        ( 2. * w(i,kl) * sz3(i,kl) - u(i,kl) * sx3(i,kl) )
      txz(i) = abk * (u(i,kl) * sz3(i,kl) + w(i,kl) * sx3(i,kl))
  61  continue
      do 62 i=lbeg,lend
      fx = fx + (  (p(i,klp1) + p(i,kl)) *.5 + txx(i)) * sx3(i,kl)
     &                                           + txz(i)  * sz3(i,kl)
      fz = fz + (  (p(i,klp1) + p(i,kl)) *.5 + tzz(i)) * sz3(i,kl)
     &                                           + txz(i)  * sx3(i,kl)
      area = area + abs(sz3(i,kl))
  62  continue
      endif
 100  continue
      fxb(nb)   = fx
      fzb(nb)   = fz
      areab(nb) = area
      nsu  = 0
      do 130 k=2,kl
      do 130 i=2,il
      su = (u(i,k)**2+w(i,k)**2) / sqrt(t(i,k)) * wmach
      if (su .gt. 1.0) nsu=nsu+1
 130  continue
      nsub(nb) = nsu
      return
      entry forcet(nsup)
      area = 0.0
      fx   = 0.0
      fz   = 0.0
      nsup  = 0
      do 200 nb=1,nbmax
      area = area + areab(nb)
      fx   = fx + fxb(nb)
      fz   = fz + fzb(nb)
      nsup  = nsup + nsub(nb)
 200  continue
      fx = 4.*fx/area
      fz = 4.*fz/area
      co = uinf
      if (winf.lt.0.0) co=-co
      si = winf
      cl = fz*co - fx*si
      cd = fz*si + fx*co
      return
      end
C***
C***
C***
      subroutine get(ikmax,rrnd,urnd,wrnd,ernd,epsrnd,r1,r2,r3,r4,r5)
c      include 'implicit.h'
      dimension r1(ikmax),r2(ikmax),r3(ikmax),r4(ikmax),r5(ikmax)
      dimension rrnd   (ikmax)
      dimension urnd   (ikmax)
      dimension wrnd   (ikmax)
      dimension ernd   (ikmax)
      dimension epsrnd (ikmax)
      do 10 i=1,ikmax
      r1 (i) = rrnd   (i)
      r2 (i) = urnd   (i)
      r3 (i) = wrnd   (i)
      r4 (i) = ernd   (i)
      r5 (i) = epsrnd (i)
  10  continue
      end
C***
C***
C***
      subroutine headd
      include 'headc.h'
      hedx   = 'x-coordinates'
      hedz   = 'z-coordinates'
      hedxc  = 'central x-coordinates'
      hedzc  = 'central z-coordinates'
      hedr   = 'density'
      hedru  = 'u-flow density'
      hedrw  = 'w-flow density'
      hedre  = 'energy density'
      hedu   = 'u-velocity'
      hedw   = 'w-velocity'
      hedp   = 'pressure'
      hedt   = 'temperature'
      hedqmu = 'dynamic viscosity'
      hededy = 'eddy viscosity'
      hedrr  = 'r-residual'
      hedrru = 'ru-residual'
      hedrrw = 'rw-residual'
      hedrre = 're-residual'
      hedsx1 = 'surface normal sx1'
      hedsx3 = 'surface normal sx3'
      hedsz1 = 'surface normal sz1'
      hedsz3 = 'surface normal sz3'
      hedvol = 'volume'
      hedtau = 'cf - wall'
      hedpw  = 'p - wall'
      return
      end
C***
C***
C***
c*************************
      subroutine incorr
c*************************
      include 'param.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      character*15 form
      common /wform/ form
      lp1=lvl+1
      do 60 k=2,kl
      kk=k*2-1
      do 60 i=2,il
      ii=i*2-1
      vol1=vol(ii,kk,lp1)
      vol2=vol(ii,kk-1,lp1)
      vol3=vol(ii-1,kk-1,lp1)
      vol4=vol(ii-1,kk,lp1)
      volc=vol1+vol2+vol3+vol4
      rinj=r(ii,kk,lp1)*vol1+r(ii,kk-1,lp1)*vol2+
     & r(ii-1,kk-1,lp1)*vol3+r(ii-1,kk,lp1)*vol4
      rinj=rinj/volc
      ruinj=ru(ii,kk,lp1)*vol1+ru(ii,kk-1,lp1)*vol2+
     & ru(ii-1,kk-1,lp1)*vol3+ru(ii-1,kk,lp1)*vol4
      ruinj=ruinj/volc
      rwinj=rw(ii,kk,lp1)*vol1+rw(ii,kk-1,lp1)*vol2+
     & rw(ii-1,kk-1,lp1)*vol3+rw(ii-1,kk,lp1)*vol4
      rwinj=rwinj/volc
      reinj=re(ii,kk,lp1)*vol1+re(ii,kk-1,lp1)*vol2+
     & re(ii-1,kk-1,lp1)*vol3+re(ii-1,kk,lp1)*vol4
      reinj=reinj/volc
c new overshot protection 
      rui  = ruinj/rinj
      rwi  = rwinj/rinj
      pi   = amin1 (gm1 *( reinj- .5* (ruinj*rui+ rwinj*rwi)),ptot)
      rinj = amin1(rinj, rtot)
      ruinj= rui*rinj
      rwinj= rwi*rinj
      reinj= pi/gm1+ .5* (rui* ruinj + rwi* rwinj)
c overshot protection ends
      corr(i,k) = r (i,k,lvl) - rinj
      coru(i,k) = ru(i,k,lvl) - ruinj
      corw(i,k) = rw(i,k,lvl) - rwinj
      core(i,k) = re(i,k,lvl) - reinj
  60  continue
c      write (6,*)'Korrektur pur  ',il+1,kl+1
c      write(form(2:4),'(i3)') il+1
c      write(6,form) ((coru(ia,ie),ia=1,il+1),ie=1,kl+1)
      corxro  = 0.0
      corxre  = 0.0
      sum1    = 0.0
      sum4    = 0.0
      do 62 k=2,kl
      do 62 i=2,il
      cor1=corr(i,k)
      cor4=core(i,k)
      absc1=abs(cor1)
      absc4=abs(cor4)
      corxro=amax1(absc1,corxro)
      corxre=amax1(absc4,corxre)
      sum1=sum1+cor1*cor1
  62  sum4=sum4+cor4*cor4
      den=float(il-1)*(kl-1)
      if (den.lt.1.e-20) write(6,*)'main - corr-den zero,il,kl ',il,kl
      cnrm1=sqrt(sum1)/den
      cnrm4=sqrt(sum4)/den
c      write (6,63)lvl,corxro,corxre,cnrm1,cnrm4,il,kl
  63  format (7x,'lvl=',i2,2x,'mxcorr =',e15.6,2x,'mxcore =',e15.6,
     & 2x,'cornrmro=',e15.6,2x,'cornrmre=',e15.6,
     &2x,'il=',i4,2x,'kl=',i4)
c ------------- corrections on boundary zero ------------------
c     --------- see if this is necessary ------------------
c from JPS india82 / not necessary
      do 83 i=1,il+1
      corr(i,1)    = 0.0
      coru(i,1)    = 0.0
      corw(i,1)    = 0.0
      core(i,1)    = 0.0
      corr(i,kl+1) = 0.0
      coru(i,kl+1) = 0.0
      corw(i,kl+1) = 0.0
 83   core(i,kl+1) = 0.0
      do 84 k=1,kl+1
      corr(1,k)    = 0.0
      coru(1,k)    = 0.0
      corw(1,k)    = 0.0
      core(1,k)    = 0.0
      corr(il+1,k) = 0.0
      coru(il+1,k) = 0.0
      corw(il+1,k) = 0.0
 84   core(il+1,k) = 0.0
      end
C***
C***
C***
      subroutine indexing (wu,idu)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      character*72  pchar
      logical entry1
      integer ils(nbmax,imesh), kls(nbmax,imesh)
      integer lbijks(nbmax,4,maxseg,imesh)
      integer neibors(nbmax,4,maxseg,3,imesh)
      data entry1 /.true./
      ikcut = ikmax * 5
77    format (' variable  block nb  side lb  segmt ns  typ   value')
771   format (' ilb',     12x ,i3,28x ,i4)
772   format (' klb',     12x ,i3,28x ,i4)
773   format (' nson',    11x ,i3,28x ,i4)
774   format (' nson',    11x ,i3,28x ,i4,' default')
775   format (' nseg',    11x ,i3, 6x ,i3,19x ,i4)
776   format (' nseg',    11x ,i3, 6x ,i3,19x ,i4,' default')
777   format (' lbijk',   10x ,i3, 6x ,i3, 7x ,i3,9x ,i4)
778   format (' lbijk',   10x ,i3, 6x ,i3, 7x ,i3,9x ,
     &        i4,' default')
779   format (' lbtyp',   10x ,i3,6x ,i3,7x ,i3,9x ,i4)
780   format (' neibor',   9x ,i3,6x ,i3,7x ,i3,3x ,i2,4x ,i4)
781   format (' neibor',   9x ,i3,6x ,i3,7x ,i3,3x ,i2,4x ,
     &        i4,' default')
801   format (a72)
      if (entry1)  then
          write(6,*) 'indexing  Kanal ', 81
          do 10 nb=1,nbmax
          nson(nb) = 0
          do 10 lb=1,4
          lstor(nb,lb)   = 0
          nseg(nb,lb)    = 1
          lbijk(nb,lb,0) = 1
          do 10 ns=1,maxseg
          lbijk(nb,lb,ns)    = 0
          lbtyp(nb,lb,ns)    = -1
          neibor(nb,lb,ns,1) = 0
          neibor(nb,lb,ns,2) = 0
          neibor(nb,lb,ns,3) = 1
10        continue
          indk= 81
1         continue
          read(indk,801,end=100) pchar
          call charid (pchar)
          goto 1
100       continue
          rewind (indk)
          entry1= .false.
      elseif (idu.eq.0) then
c     coarsening
                 do 300 nb=1,nbmax
                   ils(nb,lvl+1)= ilb(nb)
                   kls(nb,lvl+1)= klb(nb)
                   ilb(nb)= ilb(nb)/2 +1
                   klb(nb)= klb(nb)/2+ 1
                 do 300 lb=1,4
                 do 300 ns=1,nseg(nb,lb)
                    lbijks(nb,lb,ns,lvl+1)= lbijk(nb,lb,ns)
                    neibors(nb,lb,ns,3,lvl+1)= neibor(nb,lb,ns,3)
                    if (lbijk(nb,lb,ns).ne.0) 
     &                  lbijk(nb,lb,ns)= lbijk(nb,lb,ns)/2+ 1
                    if (neibor(nb,lb,ns,3).ne.1)
     &                  neibor(nb,lb,ns,3)= neibor(nb,lb,ns,3)/2+ 1
300              continue
      else
c     prolongation
                 do 301 nb=1,nbmax
                   ilb(nb)= ils(nb,lvl)
                   klb(nb)= kls(nb,lvl)
                 do 301 lb=1,4
                 do 301 ns=1,nseg(nb,lb)
                   lbijk(nb,lb,ns)= lbijks(nb,lb,ns,lvl)
                   neibor(nb,lb,ns,3)= neibors(nb,lb,ns,3,lvl)
301              continue
      endif
c
      do 200 nb=1,nbmax
      if (ilb(nb).lt.1) then
      write (6,*) 'ilb(',nb,') not defined, stop'
      stop
      elseif (klb(nb).lt.1) then
      write (6,*) 'klb(',nb,') not defined, stop'
      stop
      endif
      do 200 lb=1,4
      do 200 ns=1,nseg(nb,lb)
      if (lbijk(nb,lb,ns).eq.0) then
        write(6,*) 'lbijk(',nb,lb,ns,') not defined, stop'
        stop
      elseif (lbtyp(nb,lb,ns).lt.0) then
        write(6,*) 'lbtyp(',nb,lb,ns,') not defined, stop'
        stop
      elseif (lbtyp(nb,lb,ns).lt.300) then
         if (neibor(nb,lb,ns,1).eq.0) then
           write(6,*) 'neibor(',nb,lb,ns,'1) not defined, stop'
           stop
         elseif (neibor(nb,lb,ns,2).eq.0) then
           write(6,*) 'neibor(',nb,lb,ns,'2) not defined, stop'
           stop
         endif
         neiblk = neibor(nb,lb,ns,1)
         do 202 nb1=1,nbmax
         do 202 lb1=1,4
         do 202 ns1=1,nseg(nb1,lb1)
         if (neibor(neiblk,lb1,ns1,1).eq.nb) goto 203
202      continue
         write(6,*) 'neiborblock of neibor(',nb,lb,ns,'1) not
     &               or uncorrectly defined, stop'
203      continue
      endif
200      continue
      do 20 nb=1,nbmax
      do 20 lb=1,4
      do 20 ns=1,nseg(nb,lb)
      if(lbtyp(nb,lb,ns).lt.100) lstor(nb,lb) = 1
  20  continue
c      write (6,*) 'indexing'
c write section
      if (nvcycl.eq.1) then
      write(6,*) 'number of blocks ', nbmax
      write(6,*) 'maximum number of segments ', maxseg
      do 30 nb=1,nbmax
      write(6,*)
      write(6,77)
      write(6,*)
      write(6,771) nb,ilb(nb)
      write(6,772) nb,klb(nb)
      if (nson(nb).ne.0) write(6,773) nb,nson(nb)
      if (nson(nb).eq.0) write(6,774) nb,nson(nb)
      do 30 lb=1,4
      write(6,*)
      if (nseg(nb,lb).ne.1) write(6,775) nb,lb,nseg(nb,lb)
      if (nseg(nb,lb).eq.1) write(6,776) nb,lb,nseg(nb,lb)
      ns=0
      if (lbijk(nb,lb,ns).ne.1) write(6,777) nb,lb,ns,lbijk(nb,lb,ns)
      if (lbijk(nb,lb,ns).eq.1) write(6,778) nb,lb,ns,lbijk(nb,lb,ns)
      do 30 ns=1,nseg(nb,lb)
      write(6,777) nb,lb,ns,lbijk(nb,lb,ns)
      write(6,779) nb,lb,ns,lbtyp(nb,lb,ns)
      if (lbtyp(nb,lb,ns).lt.300) then
         do 31 ityp=1,3
         nei = neibor(nb,lb,ns,ityp)
         if (ityp.lt.3) write(6,780) nb,lb,ns,ityp,nei
         if (ityp.eq.3.and.nei.ne.1) write(6,780) nb,lb,ns,ityp,nei
         if (ityp.eq.3.and.nei.eq.1) write(6,781) nb,lb,ns,ityp,nei
31       continue
      endif
30    continue
      endif
c write section ends
      do 35 nb=1,nbmax
      do 35 lb=1,4
      lende(nb,lb)=-9
      lanf(nb,lb)= 0
  35  continue
      nstart=1
      do 40 nb=1,nbmax
      do 45 lb=1,4
      lseg=0
      do 50 ns=1,nseg(nb,lb)
      if(lbtyp(nb,lb,ns).lt.100) then
      if(lseg.eq.1) goto 45
      if(lb.le.2) then
      lseg=1
      iside= klb(nb)+1
      lende(nb,lb)=nstart+iside-1
      lanf(nb,lb)=nstart
      nstart=lende(nb,lb)+1
      end if
      if(lb.ge.3) then
      lseg=1
      kside= ilb(nb)+1
      lende(nb,lb)=nstart+kside-1
      lanf(nb,lb)=nstart
      nstart=lende(nb,lb)+1
      go to 45
      end if
      end if
  50  continue
  45  continue
  40  continue
      do 60 nb= nbmax,1,-1
      do 60 lb= 4,1,-1
      if(lende(nb,lb).ge.0) then
      ianzah=lende(nb,lb)-lanf(nb,lb)+1
      write (6,*) ' kontroll- output fuer die umgestaltung der'
      write (6,*) ' randfelder (nach a. hilgenstock) : '
      write(iout,*)'block ',nb,' seite ',lb,' anfwert: ',lanf(nb,lb
     &),' endwert:',lende(nb,lb),' anzahl=',ianzah
      end if
      if(maxrnd.lt.lende(nb,lb)) then
      write(6,*) 'die anzahl maxrnd ist zu klein.'
      write(6,*) 'sie muesste ',lende(nb,lb),' sein, stop'
      write(iout,*) 'maximale zahl der randzellen ist zu klein'
     &,maxrnd
      stop
      end if
  60  continue
c      write(6,*)
c             write(6,*) 'indexing end'
      end
C***
C***
C***
      subroutine inflow
      stop 'inflow'
      end
C***
C***
C***
      subroutine init2x
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'erase.h'
      common /eddy/ xtrau(nbmax),xtral(nbmax),
     &              xvk(nbmax),xhk(nbmax)
      common/inout/ y1, y2, z1, z2, al, a(32,6)
c never used      common/druck/ uu(ikmax),p0(ikmax),pout(ikmax)
      character*15 form
      common /wform/ form
      rewind iflo1
      pi= 4.* atan(1.)
      do 1 k=1,kmax
      do 1 i=1,imax
      ddt(i,k) = 0.0
      do 1 li=1, lvmx
      eps(i,k,li) = 0.0
   1  continue
      do 2 l=1,ikmax
      epsb(l) = 0.0
   2  continue
      inr = 15
      if(inread.ne.0) then
           read(inr) pref,reref,ue,we
           write(iout,*) pref,reref,ue,we
      endif
      do 99 nb = 1,nbmax
      il   = ilb(nb)
      kl   = klb(nb)
      ilp1 = il+1
      klp1 = kl+1
      write(6,*) 'init:nb,il,kl ',nb,il,kl
cray        ll = length(ifgeo)
      if (inread.eq.0) then
          write(iout,*) ' start  :       scratch'
          irb= 0
         do 5 ns=1,nseg(nb,3)
         if (lbtyp(nb,3,ns).eq.300) irb= 1
5        continue
         do 10 k=1,klp1
         do 10 i=1,ilp1
            ff = 1.
            fj = 1.
          if (irb.eq.1 .and. nson(nb).gt.0) then
                ff = sqrt(abs(k-1.5)/15)
                ff = amin1(1.,ff)
              if(xc(i,2).gt.xhk(nb)) then
                   xxe= (xc(i,2)-xhk(nb)) / (xhk(nb)-xvk(nb))
                    ff = 1. + (ff-1.)*exp(-5.*xxe)
                    ff = amax1(0.,ff)
              endif
          endif
c ******* andere Besetzung von u
c      u(i,k)= (float(i)+float(k))* .1
c *******
          u(i,k) = uinf*amin1(1.,ff*fj)
          w(i,k) = winf
          t(i,k) = 1.
          r(i,k,lvl) = 1.
10      continue
        do 12 k=1,klp1
        do 12 i=1,ilp1
          ru(i,k,lvl) = r(i,k,lvl) * u(i,k)
          rw(i,k,lvl) = r(i,k,lvl) * w(i,k)
          p(i,k)  = t(i,k) * pinf * r(i,k,lvl)
          re(i,k,lvl) = p(i,k) / gm1 +
     &         0.5 * ( ru(i,k,lvl)**2 + rw(i,k,lvl)**2 ) / r(i,k,lvl)
12      continue
         call bcond2 ('iofswc')
      elseif(inread.eq.99)then
         call inter
      else
       if (inread.eq.1 .or. nb.lt.3) then
          read(inr) nn,ilr,klr
          write(6,*) ' daten ',nn,' block ',nb
          write(6,*) ilr,klr
        if (ilr.ne.ilp1 .or. klr.ne.klp1 ) then
               write(iout,*) 'netzpunktezahl nicht korrekt',ilr,klr
               stop 333
        endif
       write(6,*) ilp1,klp1
      read(inr) ((r(i,k,lvl),i=1,ilp1),k=1,klp1)
      read(inr) ((ru(i,k,lvl),i=1,ilp1),k=1,klp1)
      read(inr) ((rw(i,k,lvl),i=1,ilp1),k=1,klp1)
      read(inr) ((re(i,k,lvl),i=1,ilp1),k=1,klp1)
      read(inr) ((eps(i,k,lvl),i=1,ilp1),k=1,klp1)
       else
         ladd= 2*ikcut+1
         write(6,*) ' block data interpolated ',ladd
cray         call getwa(ifbc,rb(1),ladd,ikcut)
         write(6,*) ' getwa not available in this case, error'
         write(6,*) ' getwa ended  '
         do 35 i=1,ilp1
          l=iba+2-i
         r(i,1,lvl) = rb(l)
         ru(i,1,lvl) = rub(l)
         rw(i,1,lvl) = rwb(l)
         re(i,1,lvl) = reb(l)
         eps(i,1,lvl) = 0.
         l=ibe-1+i
         r(i,klp1,lvl)  = rb(l)
         ru(i,klp1,lvl) = rub(l)
         rw(i,klp1,lvl) = rwb(l)
         re(i,klp1,lvl) = reb(l)
         eps(i,klp1,lvl) = 0.
  35     continue
         write(6,*) ' bound.data stored '
      do 40 k=2,kl
      ff= float(k-1)/float(kl)
      do 40 i=1,ilp1
      r (i,k,lvl) = r(i,1,lvl)  + (r(i,klp1,lvl)  - r(i,1,lvl))  * ff
      ru(i,k,lvl) = ru(i,1,lvl) + (ru(i,klp1,lvl) - ru(i,1,lvl)) * ff
      rw(i,k,lvl) = rw(i,1,lvl) + (rw(i,klp1,lvl) - rw(i,1,lvl)) * ff
      re(i,k,lvl) = re(i,1,lvl) + (re(i,klp1,lvl) - re(i,1,lvl)) * ff
      eps(i,k,lvl) = 0.0
   40 continue
         write(6,*) ' interpolation ended'
       endif
               do 20 k=1,klp1
               do 20 i=1,ilp1
               u(i,k) = ru(i,k,lvl)/r(i,k,lvl)
               w(i,k) = rw(i,k,lvl)/r(i,k,lvl)
               p(i,k) = gm1 * ( re(i,k,lvl) - 0.5 *
     &            ( ru(i,k,lvl)**2 + rw(i,k,lvl)**2 ) / r(i,k,lvl) )
      p(i,k)  = p(i,k) * pinf / pref
      re(i,k,lvl) = p(i,k) / gm1 + 0.5 *
     &            ( u(i,k) * ru(i,k,lvl) + w(i,k) * rw(i,k,lvl) )
      t(i,k)  = p(i,k) * gama2 / r(i,k,lvl)

   20          continue
      endif
      if (numche.eq.1) then
      ntmax = 1
      write(6,*) 'ntmax wurde auf 1 gesetzt.'
      nbind = nb * 1000000
      do 30 k=1,klp1
      do 30 i=1,ilp1
      iind  = i * 1000
      index = nbind + iind + k
      xc(i,k) = float(index)
      zc(i,k) = float(index)
      u (i,k) = float(index)
      w (i,k) = float(index)
      p (i,k) = float(index)
      t (i,k) = float(index)
      re(i,k,lvl) = float(index)
      ru(i,k,lvl) = float(index)
      rw(i,k,lvl) = float(index)
   30 continue
      endif
cray      ll = length(iflo1)
      do 99 lb=1,4
      if (lstor(nb,lb) .eq. 1) then
         ladd = ((nb-1)*4 + lb-1)*ikcut +1
         goto (86,88,94,96), lb
  86     continue
         do 87 k=1,klp1
         rb(k)   = r(2,k,lvl)
         rub(k)  = ru(2,k,lvl)
         rwb(k)  = rw(2,k,lvl)
         reb(k)  = re(2,k,lvl)
         epsb(k) = eps(2,k,lvl)
  87     continue
         goto 98
  88     continue
         do 89 k=1,klp1
         rb(k)   = r(il,k,lvl)
         rub(k)  = ru(il,k,lvl)
         rwb(k)  = rw(il,k,lvl)
         reb(k)  = re(il,k,lvl)
         epsb(k) = eps(il,k,lvl)
  89     continue
         goto 98
  94     continue
         do 95 i=1,ilp1
         rb(i)   = r(i,2,lvl)
         rub(i)  = ru(i,2,lvl)
         rwb(i)  = rw(i,2,lvl)
         reb(i)  = re(i,2,lvl)
         epsb(i) = eps(i,2,lvl)
  95     continue
         goto 98
  96     continue
         do 97 i=1,ilp1
         rb(i)   = r(i,kl,lvl)
         rub(i)  = ru(i,kl,lvl)
         rwb(i)  = rw(i,kl,lvl)
         reb(i)  = re(i,kl,lvl)
         epsb(i) = eps(i,kl,lvl)
  97     continue
  98     continue
cray         call putwa(ifbc,rb(1),ladd,ikcut)
         if (lb.le.2) idim= klb(nb)+1
         if (lb.ge.3) idim= ilb(nb)+1
      is= lanf(nb,lb)
      call put(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
      endif
  99  continue
      rewind ifgeo
c      write (6,*)'init vor return ',il+1,kl+1,lvl
c       write(form(2:4),'(i3)') il+1
c       write(6,form) ((ru(ia,ie,lvl),ia=1,il+1),ie=1,kl+1)
      return
      end
C***
C***
C***
      subroutine inter
      stop 'inter'
      end
C***
C***
C***
      subroutine mesh2 (wu,idu)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'meshc.h'
      include 'headc.h'
      include 'const.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                   ,xvk(nbmax),  xhk(nbmax)
      dimension x(imax,kmax),z(imax,kmax)
      equivalence (x,ru0),(z,rw0)
      logical entry1
      data entry1 /.true./
      if (entry1) then
c       grid reading
        do 3 nb= 1, nbmax
        if (nbmax.eq.1) then
            ichan=40+lvmx+1
          if (iform.eq.1) then
c variation            read (ichan,*,err=1) il,kl
            read (ichan,*,err=1) il,kl,nbl
1           continue
            read(ichan,*) ((x(i,k),i=1,il),k=1,kl)
            read(ichan,*) ((z(i,k),i=1,il),k=1,kl)
            write (6,*) 'initial formatted mesh reading done'
            rewind ichan
          elseif (iform.eq.0) then
            read (ichan,err=2) il,kl,nbl
            goto 12
2           continue
            write (6,*) 'read il,kl,nbl  not done'
            rewind ichan
            read (ichan) il,kl
12          continue
            read(ichan) ((x(i,k),i=1,il),k=1,kl)
            read(ichan) ((z(i,k),i=1,il),k=1,kl)
            write (6,*) 'initial unformatted mesh reading done'
            rewind ichan
          else
            write (6,*) ' inappropriate definition of iform, stop'
            stop
        endif
        if(il.ne.ilb(nb) .or.kl.ne.klb(nb)) then
          write(6,*) 'nb,ilb,klb ',nb,ilb(nb),klb(nb),' not approbiate'
          write(iout,*) 'nbl,il,kl ',nbl,il,kl
        endif
c       grid coarsening starts
        in= il*2+ 1
        kn= kl*2+ 1
        do 500 li= lvmx,1,-1
                istep= 2** (lvmx-li)
                in= in/2+ 1
                kn= kn/2+ 1
                ichan= 40+ li
                write(ichan) in,kn,nbl
                write(ichan) ((x(i,k),i=1,il,istep),k=1,kl,istep)
                write(ichan) ((z(i,k),i=1,il,istep),k=1,kl,istep)
                rewind ichan
500     continue
c       grid coarsening ends
      else
         write (6,*) ' only single block grids assumed, stop'
         stop
      endif
c     store grid data - for internal use only
      write(18) nb,il,kl
      write(18) ((x(i,k),i=1,il),k=1,kl)
      write(18) ((z(i,k),i=1,il),k=1,kl)
3     continue
      endif
c
      entry1= .false.
      ichan=40+lvl
      do 5 nb = 1,nbmax
      if (nbmax.eq.1) then
                read (ichan) in,kn,nbl
                read (ichan) ((x(i,k),i=1,il),k=1,kl)
                read (ichan) ((z(i,k),i=1,il),k=1,kl)
                rewind ichan
c               write (6,*) ' mesh reading done'
      endif
      ilp1 = il+1
      klp1 = kl+1
      rewind ichan
cray      if (nb.gt.1) ll = length(iflo1)
      call fivo2
      call cent2
   5  continue
cray      ll = length(ifgeo)
      rewind ifgeo
      call centex
      do 50 nb = 1,nbmax
      do 50 lb = 1,4
      do 50 ns = 1,nseg(nb,lb)
       if(lbtyp(nb,lb,ns)/100.eq.1) then
          write(6,*) 'lbtyp(',nb,lb,ns,')= ',lbtyp(nb,lb,ns)
          lbtyp(nb,lb,ns) = lbtyp(nb,lb,ns) - 100
          write(6,*) '  changed to ',lbtyp(nb,lb,ns)
       endif
 50   continue
      end
C***
C***
C***
      subroutine normi(ff,variab)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'meshc.h'
      include 'flow2.h'
      dimension variab(imax,kmax),var(imax,kmax)
      dimension x(imax,kmax),z(imax,kmax)
      equivalence (x,ru0),(z,rw0),(var,re0)
      dimension s(4),va(4)
      do 10 k=1,kl
      kp1 = k + 1
      do 10 i=1,il
      ip1 = i + 1
      va(1) = variab(i  ,k  )
      s(1)  = sqrt((x(i  ,k  ) - xc(i  ,k  ))**2
     &            +(z(i  ,k  ) - zc(i  ,k  ))**2)
      va(2) = variab(ip1,k  )
      s(2)  = sqrt((x(i  ,k  ) - xc(ip1,k  ))**2
     &            +(z(i  ,k  ) - zc(ip1,k  ))**2)
      va(3) = variab(i  ,kp1)
      s(3)  = sqrt((x(i  ,k  ) - xc(i  ,kp1))**2
     &            +(z(i  ,k  ) - zc(i  ,kp1))**2)
      va(4) = variab(ip1,kp1)
      s(4)  = sqrt((x(i  ,k  ) - xc(ip1,kp1))**2
     &            +(z(i  ,k  ) - zc(ip1,kp1))**2)
      summev = va(1)/s(1) + va(2)/s(2) + va(3)/s(3) + va(4)/s(4)
      summes = 1./s(1) + 1./s(2) + 1./s(3) + 1./s(4)
      var(i,k) = summev / summes
  10  continue
      do 30 k=1,kl+1
      do 30 i=1,il+1
      variab(i,k) = ff * var(i,k)
  30  continue
      return
      end
C***
C***
C***
C     program ns2d_mg
c  verified with klo and ssmg for their respective 
c	ranges - 18 April 1994
c hier gibt's kein buffer
      include 'param.h'
      include 'flow1.h'
      include 'meshc.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      character*60 indexdat1,meshfil2,contin,contout,
     &             outfile,histfile,plotfile,cpfile,file18
      character*12 formmesh
      dimension iter(imesh), igam(imesh)
c additionals
      real*4 user,sys,ut0,st0,duser,dsys
      character*15 form
      common /wform/ form
c** Einstellungen *************************************************
c number of Runge- Kutta stages
      nrk= 5
c lvbot indicates the coarsest grid level used; 1 is the value used for MG
        lvbot= 1
c***********************************************************************
      form= '(   (f6.3,1h ))'
c***********************************************************************
      iin   = 9
      iout  = 6
      idatc = 10
      idate = 31
      idatf = 13
      iflo1 = 21
      iflo2 = 22
      ifgeo = 25
c     call etime(user,sys)
      st0=sys
      write(iout,*)'                 start time , user=',user
c
        call setnul (imax*kmax,resir )    
        call setnul (imax*kmax,resiru)
        call setnul (imax*kmax,resirw)
        call setnul (imax*kmax,resire)
c
      open(iin,file=   'input',
     &         form=   'formatted')
      read(iin,'(a60)') indexdat1
      read(iin,'(a60)') meshfil2
      read(iin,'(a60)') contin
      read(iin,'(a60)') contout
      read(iin,'(a60)') outfile
      read(iin,'(a60)') histfile
      read(iin,'(a60)') plotfile
      read(iin,'(a60)') cpfile
      read(iin,'(a12)') formmesh
      read(iin,'(a60)') file18
      write(iout,*) ' indexdat1 :',indexdat1
      write(iout,*) ' meshfil2 :',meshfil2
      write(iout,*) ' contin   :',contin
      write(iout,*) ' contout  :',contout
      write(iout,*) ' outfile  :',outfile
      write(iout,*) ' histfile :',histfile
      write(iout,*) ' plotfile :',plotfile
      write(iout,*) ' cpfile   :',cpfile
      write(iout,*) ' formmesh :',formmesh
      write(iout,*) ' file18   :',file18
        open(idatc,file=histfile,form='unformatted')
        open(81,file=indexdat1,form='formatted')
        open(idate,file=plotfile,form='unformatted')
        open(idatf,file=contout,form='unformatted')
        open(15,file=contin,form='unformatted')
      call reads
      call headd
        ikanal= 40+ lvmx+ 1
        if(formmesh.eq.'unformatted') iform= 0
        if(formmesh.eq.'formatted')   iform= 1
        open(ikanal,file=meshfil2,status='old',form=formmesh)
        open(18,status='scratch',form='unformatted')
c
        open(iflo1,status='scratch',form='unformatted')
        open(iflo2,status='scratch',form='unformatted')
        open(ifgeo,status='scratch',form='unformatted')
        open(99,file=cpfile,form='formatted')
      open(76,file='res1_pl',
     &              form='formatted')
      open(77,file='res12t_pl',
     &              form='formatted')
c     call etime(user,sys)
      ut0=user
      write(iout,*)'                time prior to cycling , user=',user
c     ** Zyklusart:  igam= 1 fuer V- cycle; igam= 2 fuer W- cycle
      ifmgh= mod(ifmg,10)
      ivwcyc= int(ifmg/10)
      ifmg= ifmgh
      write (6,*) 'ifmg, ivwcyc ',ifmg, ivwcyc
      do 1 ll= 1,lvmx
      igam(ll)= ivwcyc
1     continue
      wu=0
      nvcycl= 0
      lvl= lvmx
c*************** hier gehts los ***********************
c     idu=0: coarse /else: prolongate
      call indexing (wu,idu)
      call mesh2 (wu,idu)
c
c     loop over mg- cycles
      do 100 nvcycl=1, nvcymx+ 1
c
c     two grid iteration ?
c     ntmxdn indicates the number of cycles with two-grid iterations after
c     three and four grid  iterations are performed
      if (ntmxdn.gt.0) then
      if (nvcycl.eq.nvcymx- ntmxdn+1) then
        lvbot= lvmx-1
        ntmxdn= 0
      endif
      endif
c
      lvl= lvmx
      iter(lvmx)= igam(lvmx)
c     two grid iteration ends
c     down block
501   continue
      idu= iter(lvl)- igam(lvl)
c      write(6,*) 'idu= ', idu
      if (lvl.eq.lvmx) then
         call setnul (imesh*imax*kmax,fnr)
         call setnul (imesh*imax*kmax,fnru)
         call setnul (imesh*imax*kmax,fnrw)
         call setnul (imesh*imax*kmax,fnre)
         ires=0
      else
         call indexing (wu,idu)
         call mesh2 (wu,idu)
         ires=2
      endif
      do 76 nb=1,nbmax
       if (wu.ne.0..and.idu.eq.0) call bcond2 ('iofswc')
76    continue
      if (wu.eq.0..and.lvl.eq.lvmx) call init2x
c**************************
      ntmax=ntdown(lvl)
      if (nvcycl.gt.nvcymx) ntmax= ntmxla
      call solver (wu,ut0)
c**************************
      if (lvmx.eq.1.or.nvcycl.gt.nvcymx) goto 5050
503    continue
c if lvl not eq lowest level
      if (lvl.ne.lvbot) then
c         grseq
          if (wu.ne.0.)  call residu (kanflo,rmxro,rmxre,rnrmro,rnrmre)
          if (itest.eq.1) call coarse_old
          if (itest.eq.2) call coarse_new
          lvl= lvl-1
c fmg *stepping down first time ********
      if (lvl.gt.ifmg.and.wu.eq.0.) igam(lvl)= nvcymx
      iter(lvl)= igam(lvl)
c fmg ends  *******************
          goto 501
      endif
c     down block ends
c
c     up block
502   continue
c     grseq begin if-else-endif
      if (ifmg.eq.lvl) then
c continue with MG on lower levels
      igam(lvl)= ivwcyc
c refinr ready for use
      call refinr
      else
c            compute correction : corr= ( solver(q)- restriction (q) )
      call incorr
c              correction prolongation: linear interpolation
      call refint
c              correction smoothing
      call smooth
c     grseq ende if-else-endif
      endif
c
      lvl=lvl+1
      iter(lvl)= iter(lvl)-1
      idu= iter(lvl)- igam(lvl)
c      write(6,*) 'idu= ', idu
      call indexing (wu,idu)
      call mesh2 (wu,idu)
c     grseq begin if-else-endif
      if (ifmg.eq.lvl-1) then
         ifmg= ifmg+ 1
c     no updating but direct refinement of solution in refinr
      else
      write (6,*) 'solution updating  on finer grid'
      do 70 k=2,kl
      do 70 i=2,il
      r  (i,k,lvl) = r (i,k,lvl)+corr(i,k)
      ru (i,k,lvl) = ru(i,k,lvl)+coru(i,k)
      rw (i,k,lvl) = rw(i,k,lvl)+corw(i,k)
      re (i,k,lvl) = re(i,k,lvl)+core(i,k)
70    continue
      endif
c     grseq ende if-else-endif
c**   computation of the primitive variables ( introduced acc. JP Singh)
      do 45 k=2,kl
      do 45 i=2,il
      if (r(i,k,lvl).lt.1.e-10) stop 'main-after corr added'
      u(i,k)    = ru(i,k,lvl) / r(i,k,lvl)
      w(i,k)    = rw(i,k,lvl) / r(i,k,lvl)
      p(i,k)    = gm1 * ( re(i,k,lvl) - 0.5 * (ru(i,k,lvl)*u(i,k)
     &                                   + rw(i,k,lvl)*w(i,k)) )
      t(i,k)    = gama2 * p(i,k) / r(i,k,lvl)
c continue overshots
        t(i,k)  = amin1(t(i,k),ttot)
        p(i,k)  = amin1(p(i,k),ptot)
        r(i,k,lvl)  = amin1(r(i,k,lvl),rtot)
        ru(i,k,lvl) = u(i,k) * r(i,k,lvl)
        rw(i,k,lvl) = w(i,k) * r(i,k,lvl)
        if (abs(rw (i,k,lvl)).lt.1.E-18)  rw (i,k,lvl)= 0.
        re(i,k,lvl) = p(i,k)/gm1 + 0.5 * ( u(i,k) * ru(i,k,lvl)
     &                                   + w(i,k) * rw(i,k,lvl) )
c  overshots ends
   45 continue
c
      do 71 nb=1,nbmax
      if (lvl.ne.lvmx) call bcond2 ('iofswc')
71    continue
      rewind iflo1
      if (lvl.ne.lvmx) then
          ires=3
c         **************************
          ntmax=  ntup(lvl)
          if (lvl.eq.ifmg) ntmax=  ntdown(lvl)/4
          call solver (wu,ut0)
          write (6,*)'nach solver up  lvl,ntmax ', lvl,ntmax
c         **************************
          if (iter(lvl).eq.0) goto 502
          goto 503
      endif
      write (6,*)'v-cycle no',nvcycl, nvcycl,'  completed'
c     cycle loop ends
c grseq/ fmmg ends
      ifmg= 0
      do 12 ll= 1,lvmx
      igam(ll)= ivwcyc
12     continue
100   continue
c
      call forcet (nsuper)
      write (6,*)'lift,drag,supersonic pts.',cl,cd,nsuper
5050  call outplot
      call outcont
      write (6,*) 'program terminated normally'
c     call etime(user,sys)
      duser=user-ut0
      dsys=sys-st0
      write(iout,*)' total times: user=',duser,
     &               ' sys=',dsys,'total=',dsys+duser
      end
C***
C***
C***
      subroutine numprin(ia,ka,ie,ke,istart,kstart,ni,nk,
     &                   ir,imod,phi,head)
      dimension phi(ia:ie,ka:ke),h(12),ih(12)
      character*30 head
      write(6,200) head
  200 format(1h0,20('*-'),7x,a30,7x,20('*-'))
      ianz     = 1
      ih(ianz) = istart-1
    1 ista = ih(ianz)+1
      iw   = 0
      do 11 k=nk,kstart,-1
      ianz = 0
      do 12 i=ista,ni
      if(mod(i,imod).lt.ir) then
        ianz     = ianz+1
        h(ianz)  = phi(i,k)
        ih(ianz) = i
        if(ianz.ge.12) goto 2
      end if
   12 continue
    2 if(iw.eq.0) then
        write(6,202) (ih(l),l=1,ianz)
  202   format(1h0,'  i = ',i3,11i10)
        write(6,203)
  203   format('   k')
      end if
      write(6,204) k,(h(l),l=1,ianz)
  204 format(1x,i4,12(1h ,f9.0))
      iw = 1
   11 continue
      if((ih(ianz)+imod-ir).lt.ni) goto 1
      return
      end
C***
C***
C***
      subroutine outcont
      include 'param.h'
      include 'const.h'
      include 'orga.h'
      include 'consti.h'
      include 'meshc.h'
      include 'flow1.h'
      rewind idatf
      rewind iwflo
      write(idatf) pinf,rein,uinf,winf
      do 10 nb=1,nbmax
cray      ll   = length(iwflo)
      ilp1 = 1+ilb(nb)
      klp1 = 1+klb(nb)
c     do 1 k=1,kl
c     do 1 i=1,il
c     if (abs(ru(i,k,lvl)).lt.1.e-6) stop 'ru Null do 20'
c1     continue
      write(idatf) nb,ilp1,klp1
      write(idatf) ((r(i,k,lvl),i=1,ilp1),k=1,klp1)
      write(idatf) ((ru(i,k,lvl),i=1,ilp1),k=1,klp1)
      write(idatf) ((rw(i,k,lvl),i=1,ilp1),k=1,klp1)
      write(idatf) ((re(i,k,lvl),i=1,ilp1),k=1,klp1)
      write(idatf) ((eps(i,k,lvl),i=1,ilp1),k=1,klp1)
c      write(idatf)  r
c      write(idatf)  ru
c      write(idatf)  rw
c      write(idatf)  re
c      write(idatf)  eps
  10  continue
      write (6,*)'outcont to file ', idatf, 'over'
      rewind idatf
      rewind iwflo
      return
      end
C***
C***
C***
      subroutine outflow
      stop 'outflow'
      end
C***
C***
C***
      subroutine outplot 
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'flow2.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                   ,xvk(nbmax),  xhk(nbmax)
      dimension x(imax,kmax),z(imax,kmax)
      integer*4 nbc,ilc,klc
      rewind 18
      do 71 lauf= lvmx,lvl,-1
      read (18) nb,il,kl
      read (18) ((x(i,k),i=1,il),k=1,kl)
      read (18) ((z(i,k),i=1,il),k=1,kl)
71    continue
      write (6,*) 'rewind ifgeo ', ifgeo
      rewind ifgeo
      write(6,*) 'write plot data for comadi /x il,kl',il,kl
      do 4 nb=1,nbmax
      kan=30+nb
      write(6,*) '      rewind kan ',kan
      rewind kan
  4   continue
cray      ll = length(iwflo)
      write(6,*) '      rewind iwflo ',iwflo
      if (iwflo.ne.0) rewind iwflo
      write(6,*) '      rewind idate ',idate
      if (iwflo.ne.0)   rewind idate
      write(6,*) 'outplot - iwflo= ',iwflo
      call usscti(wmach,wmachc,1,1,ier)
      call usscti(rein,reinc,1,1,ier)
      call usscti(alfaa,alfc,1,1,ier)
      ianz  = imax*kmax
      do 10 nb=1,nbmax
      il    = ilb(nb)
      kl    = klb(nb)
      ilp1  = il + 1
      klp1  = kl + 1
      write(6,*) 'outplot - plot ',nb,il,kl
      call usicti(nb,nbc)  !,1,1,4,ier)
      call usicti(il,ilc)  !,1,1,4,ier)
      call usicti(kl,klc)  !,1,1,4,ier)
c test 1 block version
      idatt = 30 + nb+ 1
c
c ivn3ds     write(idatt) wmachc
c ivn3ds     write(idatt) reinc
c ivn3ds     write(idatt) alfc
c ivn3ds      write(idatt) nbc,ilc,klc
c comadi
      write(idatt,*) wmach,rein, alfaa,xtrau(nb),xtral(nb)
      write(idatt,*) ilc,klc
cray      ll = length(iwflo)
      do 11 k=1,klp1
      do 11 i=1,ilp1
      u(i,k) = ru(i,k,lvl) / r(i,k,lvl)
      w(i,k) = rw(i,k,lvl) / r(i,k,lvl)
      p(i,k) = gm1 * ( re(i,k,lvl) - 0.5 * (ru(i,k,lvl) * u(i,k) +
     &                                  rw(i,k,lvl) * w(i,k)) )
      t(i,k) = gama2 * p(i,k) / r(i,k,lvl)
  11  continue
cray      ll = length(ifgeo)
      if(nb.eq.1) then
       write(98,*) wmach,rein,alfaa,xtrau(nb),xtral(nb)
       if(nseg(1,3).eq.1) then
        l1=2
        l2=il
       else
        l1=iba
        l2=ibe+1
       endif
       write(98,*) l2+1-l1
       write(98,*) '      x                cp              cf        '
       do 20 i=l1,l2
       xw = (xc(i,1)+xc(i,2))*.5
       cp = (p(i,1)+p(i,2)-2.*pinf)
        abk = edre * (qmu(i,1)+qmu(i,2)) / vol(i,2,lvl)
        t13 = u(i,2)*sz3(i,1)-w(i,2)*sx3(i,1)
        tauw = sqrt(t13*t13)*abk
       cf = sign(tauw * 2.,u(i,2))
       write(98,101) xw,-cp,cf
  20   continue
  101 format(3e16.8)
      endif
cc +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	if (wmach.gt.1.0) then
	ih=ilp1/2
	write(6,*)'density jump along l.e. line'
	write(6,*) (xc(ih,k),r(ih,k,lvl),k=1,kl)
	write(6,*)'temp jump along l.e. line'
	write(6,*) (xc(ih,k),t(ih,k),k=1,kl)
	write(6,*)'pressure jump along l.e. line'
	write(6,*) (xc(ih,k),p(ih,k),k=1,kl)
	endif
cc +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c  write for line contour plt here
      call normi(1.,u)
      call normi(1.,w)
      call normi(1.,p)
      call normi(1.,t)
      call normi(1.,r)
      call convert(x,il,kl,idatt,ier)
      call convert(z,il,kl,idatt,ier)
      call convert(u,il,kl,idatt,ier)
      call convert(w,il,kl,idatt,ier)
      call convert(p,il,kl,idatt,ier)
      call convert(t,il,kl,idatt,ier)
      call convert(r,il,kl,idatt,ier)
c write for iris contours here
      call normi(1.,r)
      call normi(1.,ru)
      call normi(1.,rw)
      call normi(1.,re)
c	write(61,*) ((x(i,k),i=1,il,2),k=1,kl,2),
c    &              ((z(i,k),i=1,il,2),k=1,kl,2)
c	write(62,*) ((r(i,k,lvl),i=1,il,2),k=1,kl,2),
c    1              ((ru(i,k,lvl),i=1,il,2),k=1,kl,2),
c    1              ((rw(i,k,lvl),i=1,il,2),k=1,kl,2),
c    1              ((re(i,k,lvl),i=1,il,2),k=1,kl,2)
c     write(63,*) wmach,rein, alfaa,xtrau(nb),xtral(nb)
c	write(6,*)'iris data message:61-xy, 62-r,ru,rw,re, 63-IC'
c
      if(nb.eq.1) then
       write(99,*) wmach,rein,alfaa,xtrau(nb),xtral(nb)
       if(nseg(1,3).eq.1) then
        l1=1
        l2=il
       else
        l1=iba
        l2=ibe
       endif
       write(99,*) l2+1-l1
       write(99,100) (x(i,1),p(i,1),i=l1,l2)
      endif
  10  continue
 100  format(4e16.8)
      end
C***
C***
C***
      subroutine prin2d(ia,ka,ie,ke,istart,kstart,ni,nk,
     &                  ir,imod,phi,head)
      dimension phi(ia:ie,ka:ke),h(12),ih(12)
      character*30 head
      write(6,200) head
  200 format(1h0,20('*-'),7x,a30,7x,20('*-'))
      ianz     = 1
      ih(ianz) = istart-1
    1 ista = ih(ianz)+1
      iw   = 0
      do 11 k=nk,kstart,-1
      ianz = 0
      do 12 i=ista,ni
      if(mod(i,imod).lt.ir) then
        ianz     = ianz+1
        h(ianz)  = phi(i,k)
        ih(ianz) = i
        if(ianz.ge.12) goto 2
      end if
   12 continue
    2 if(iw.eq.0) then
        write(6,202) (ih(l),l=1,ianz)
  202   format(1h0,'  i = ',i4,11i10)
        write(6,203)
  203   format('   k')
      end if
      write(6,204) k,(h(l),l=1,ianz)
  204 format(1x,i4,12(1pe10.2))
      iw = 1
   11 continue
      if((ih(ianz)+imod-ir).lt.ni) goto 1
      return
      end
C***
C***
C***
      subroutine put(ikmax,rrnd,urnd,wrnd,ernd,epsrnd,r1,r2,r3,r4,r5)
c      include 'implicit.h'
      dimension r1(ikmax),r2(ikmax),r3(ikmax),r4(ikmax),r5(ikmax)
      dimension rrnd   (ikmax)
      dimension urnd   (ikmax)
      dimension wrnd   (ikmax)
      dimension ernd   (ikmax)
      dimension epsrnd (ikmax)
      do 10 i=1,ikmax
      rrnd   (i) = r1 (i)
      urnd   (i) = r2 (i)
      wrnd   (i) = r3 (i)
      ernd   (i) = r4 (i)
      epsrnd (i) = r5 (i)
  10  continue
      end
C***
C***
C***
      subroutine reads
      include 'param.h'
      include 'consti.h'
      include 'const.h'
      include 'flow1.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                   ,xvk(nbmax),  xhk(nbmax)
      z033 = 1. / 3.
      z066 = 2. / 3.
      z266 = 2. + 2./3.
      cl=0.
      write(iout,200) imax,kmax
  200 format(1h1,5x,'**********  startwerte  **********',//,
     &           5x,'max no. of mesh points       :  imax=  ',i5,
     &           4x,'kmax = ',i5)
      write(6,*) ' reads iin iout ', iin,iout
      read(iin,101) iba,ibe,istw,inode,knode,lvmx,ifmg
      write(6,*) 'ifmg= ', ifmg
  101 format(/,7i10)
      read(iin,101) nvcymx,ntmxdn,ntmxla,isfi,incr,icheck
      write(iout,201) iba,ibe,istw,inode,knode,lvmx,ntmxdn,ntmxla,nvcymx
  201 format(5x,'first and last point of body :    iba   = ',i5,
     &       5x,'ibe = ',i5,/,
     &       5x,'walltemperature or not       :    istw  = ',i5,/,
     &       5x,'node points in i-direction   :    inode = ',i5,/,
     &       5x,'node points in k-direction   :    knode = ',i5,/,
     &       5x,'number of mesh levels        :    nmesh = ',i5,/,
     &       5x,'number of t-steps down (not used):    ntmaxdn= ',i5,/,
     &       5x,'last number of t-steps on fine grid:    ntmaxla= ',i5,/,
     &       5x,'number of v-cycles           :   maxvcyc= ',i5)
      ibap = iba+1
      ibam = iba-1
      ibep = ibe+1
      ibem = ibe-1
      write(iout,202) isfi,incr,icheck
  202 format(5x,'switch for filter            :    isfi  = ',i5,/,
     &       5x,'output-parameter             :    incr  = ',i7,
     &       5x,'icheck = ',i5)
      read(iin,103) wmach,rein,pra,gamma,tw,st
  103 format(/,7e10.5)
      write(iout,203) wmach,rein,pra,gamma,tw,st
  203 format(5x,'mach-number                  :    wmach = ',e15.8,/,
     &       5x,'reynolds-number              :    rein  = ',e15.8,/,
     &       5x,'prandtl-number               :    pra   = ',e15.8,/,
     &       5x,'ratio of specific heats      :    gamma = ',e15.8,/,
     &       5x,'wall temperature             :    tw    = ',e15.8,/,
     &       5x,'sutherland-constant          :    st    = ',e15.8)
      gm1   = gamma - 1.
      gama2 = gamma*wmach*wmach
      pinf  = 1. / gama2
      ec    = gm1*wmach*wmach
      edpe  = 1. / (pra*ec)
      edre  = 1. / rein
      ed2re = 0.5*edre
      stp1  = st + 1.
c pout undefined if not read from iin:
      read(iin,104,err=7) alfaa,betay,pout,e22,e44
  104 format(/,5e10.5)
7     continue
      pi = 3.14159
      alf= alfaa*pi/180.
      uinf = cos(alf)
      winf = sin(alf)
      write(iout,204) alfaa,uinf,winf,pout
  204 format(5x,'angle of attack              :    alfa  = ',e15.8,/,
     &       5x,'u-infinity (dim.-less)       :    u-inf = ',e15.8,/,
     &       5x,'w-infinity (dim.-less)       :    w-inf = ',e15.8,/,
     &       5x,'pout                         :    pout  = ',e15.8,/)
      read(iin,105) grow,cfl,epsi,sigma,om
  105 format(/,5e10.5)
      write(iout,205) grow,cfl,epsi,sigma,om,e22,e44
  205 format(5x,'convergence-parameter        :    grow  = ',e15.8,/,
     &       5x,'cfl-number                   :    cfl   = ',e15.8,/,
     &       5x,'averaging parameter          :    epsi  = ',e15.8,/,
     &       5x,'exponent sigma in dissip.    :    sigma = ',e15.8,/,
     &       5x,'omega in dissip.tvd scheme   :    omega = ',e15.8,/,
     &       5x,'y-k diss factor e22          :    e22   = ',e15.8,/,
     &       5x,'y-k diss factor e44          :    e44   = ',e15.8/)
      read(iin,101) inread,itest,iform,iavg,isep,idis,irs
      write(iout,206) inread,itest,iform,iavg,isep,idis,irs
  206 format(5x,' read field data             :    read  = ',i5,/,
     &       5x,' test                        :    test  = ',i5,/,
     &       5x,' mesh formated               :    form  = ',i5,/,
     &       5x,' residue smoothing           :    iavg  = ',i5,/,
     &       5x,' granvil corr(=0 no, =1 yes) :    isep  = ',i5,/,
     &       5x,' dissip,n(1-json,2-ss,3-kw)  :    idis  = ',i5,/,
     &       5x,' oldirs=0, newirs=1          :    irs   = ',i5)
      read(iin,101) numche
      write(iout,*) 'speicherplatztest numche= ',numche
      if (numche.eq.1)
     &write(iout,*) 'es wird ein speicherplatztest durchgefuehrt'
      read(iin,106) (xvk(n),xhk(n),xtrau(n),xtral(n),n=1,nbmax)
      write(iout,107) (xvk(n),xhk(n),xtrau(n),xtral(n),n=1,nbmax)
  106 format(/,(20x,4e10.5))
  107 format(2x,'xvk(nb)=',f6.3,2x,'xhk(nb)=',f6.3,2x,'xtraup=',f6.3,
     1 2x,'xtralo=',f6.3)
  108 format(/6i5)
      read(iin,108) (ntdown(n),n=1,lvmx)
      read(iin,108) (ntup  (n),n=1,lvmx)
      write(iout,*) 'number of timesteps on mg- level down: '
      write(iout,*) (n,ntdown(n), n=1,lvmx)
      write(iout,*) 'number of timesteps on mg- level up  : '
      write(iout,*) (n,ntup  (n), n=1,lvmx)
      return
      end
C***
C***
C***
      subroutine refinr
      include 'param.h'
      include 'consti.h'
      include 'const.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'orga.h'
      include 'meshc.h'
c
      rewind kanflo
      do 11 nb=1,nbmax
c     call bio5 ('read',kanflo)
   11 continue
      inode=inode*2-1
      knode=knode*2-1
      lf=lvl+1
      il=inode
      kl=knode
      ilp1=il+1
      klp1=kl+1
      iba=iba*2-1
      ibe=ibe*2-1
      do 30 k=kl,1,-2
         kk= k/2+ 1
         do 30 i=il,1,-2
            ii= i/2+ 1
c fine level set
            r(i,k,lf)   = r  (ii,kk,lvl)
            ru(i,k,lf)  = ru (ii,kk,lvl)
            rw(i,k,lf)  = rw (ii,kk,lvl)
            re(i,k,lf)  = re (ii,kk,lvl)
            eps(i,k,lf) = eps(ii,kk,lvl)
30    continue
c       bilinear interpolation
c      call rbilin (il,kl,imax,kmax,r  (1,1,lf))
c      call rbilin (il,kl,imax,kmax,ru (1,1,lf))
c      call rbilin (il,kl,imax,kmax,rw (1,1,lf))
c      call rbilin (il,kl,imax,kmax,re (1,1,lf))
c      call rbilin (il,kl,imax,kmax,eps(1,1,lf))
c****************************
c     linear interpolation
      call rlilin (il,kl,imax,kmax,r  (1,1,lf))
      call rlilin (il,kl,imax,kmax,ru (1,1,lf))
      call rlilin (il,kl,imax,kmax,rw (1,1,lf))
      call rlilin (il,kl,imax,kmax,re (1,1,lf))
      call rlilin (il,kl,imax,kmax,eps(1,1,lf))
c****************************
      rewind iflo1
      do 46 nb=1,nbmax
  46  continue
cray      ll=length(iflo1)
      rewind kanflo
      rewind iflo1
      rewind iflo2
      rewind ifgeo
      rewind idatf
      end
C***
C***
C***
      subroutine refint
      include 'param.h'
      include 'consti.h'
      include 'const.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'orga.h'
      include 'meshc.h'
      lc=lvl
c      write(6,*) ' new refinement refint '
c      write(6,*) ' rewind kanflo in refine ', kanflo
      rewind kanflo
      do 11 nb=1,nbmax
   11 continue
cray      ll=length(kanflo)
      inode=inode*2-1
      knode=knode*2-1
      lf=lvl+1
      il=inode
      kl=knode
      ilp1=il+1
      klp1=kl+1
      iba=iba*2-1
      ibe=ibe*2-1
c      write (6,12) inode,knode,iba,ibe,imax,kmax
  12  format (/5x,'check these doubled parameters in refine'/,
     1 5x,'inode=',i4,3x,'knode=',i4,3x,'iba=',i4,3x,'ibe=',i4,3x/,
     2 'imax=',i4,3x,'kmax=',i4/)
      do 30 k=kl,1,-2
         kk= k/2+ 1
         do 30 i=il,1,-2
            ii= i/2+ 1
            corr(i,k)   = corr(ii,kk)
            coru(i,k)   = coru(ii,kk)
            corw(i,k)   = corw(ii,kk)
            core(i,k)   = core(ii,kk)
30    continue
c       bilinear interpolation
c      call rbilin (il,kl,imax,kmax,corr)
c      call rbilin (il,kl,imax,kmax,coru)
c      call rbilin (il,kl,imax,kmax,corw)
c      call rbilin (il,kl,imax,kmax,core)
c****************************
c     linear interpolation
      call rlilin (il,kl,imax,kmax,corr)
      call rlilin (il,kl,imax,kmax,coru)
      call rlilin (il,kl,imax,kmax,corw)
      call rlilin (il,kl,imax,kmax,core)
c Test
      call rlilin (il,kl,imax,kmax,epsx)
      call rlilin (il,kl,imax,kmax,epsy)
c****************************
      rewind iflo1
      do 46 nb=1,nbmax
  46  continue
cray      ll=length(iflo1)
      rewind kanflo
      rewind iflo1
      rewind iflo2
      rewind ifgeo
      rewind idatf
      end
C***
C***
C***
      subroutine residu (kflow,rmxro,rmxre,rnrmro,rnrmre)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'erase.h'
      common /eddy/ xtrau(nbmax),xtral(nbmax),
     &              xvk(nbmax),xhk(nbmax)
c      ntime=3
      ires=1
      ntt=1
c      write (6,*) 'residue',il,kl,nv,nvcycl,ntime,ires
cray      ll=length(ifgeo)
      rewind ifgeo
cray      ll = length(kflow)
      rewind kflow
cray      ll = length(iflo1)
      rewind iflo1
cray      ll = length(iflo2)
      rewind iflo2
      do 100  nb=1,nbmax
      il= ilb(nb)
      kl = klb(nb)
      ilp1 = il+1
      klp1 = kl+1
      ladold =0
      do 40 lb=1,4
      do 40 ns=1,nseg(nb,lb)
      lbt = lbtyp(nb,lb,ns)
      if (lbt.lt.100) then
         ms1 = 1 - 2*mod(lbt,10)
         lbeg = lbijk(nb,lb,0)
         if(ns.gt.1) lbeg = lbijk(nb,lb,ns-1) + 1
         lend = lbijk(nb,lb,ns)
      write(6,*)'check-lb,ns,lbijk,lbeg,lend',
     &  lb,ns,lbijk(nb,lb,ns),lbeg,lend
         nnb = neibor(nb,lb,ns,1)
         nlb = neibor(nb,lb,ns,2)
         lsb = neibor(nb,lb,ns,3)
         laddr = ( (nnb-1)*4 + (nlb-1) ) * ikcut + 1
         if (laddr.ne.ladold) then
cray            call getwa(ifbc,rb(1),laddr,ikcut)
         if (nlb.le.2) idim= klb(nnb)+1
         if (nlb.ge.3) idim= ilb(nnb)+1
      is= lanf(nnb,nlb)
      call get(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
            ladold = laddr
         endif
         goto (20,22,28,30), lb
  20     continue
         do 21 k=lbeg,lend
         l = lsb + ms1 * (k-lbeg)
         r(1,k,lvl)   = rb(l)
         ru(1,k,lvl)  = rub(l)
         rw(1,k,lvl)  = rwb(l)
         re(1,k,lvl)  = reb(l)
         eps(1,k,lvl) = epsb(l)
  21     continue
         goto 35
  22     continue
         do 23 k=lbeg,lend
         l = lsb + ms1 * (k-lbeg)
         r(ilp1,k,lvl)   = rb(l)
         ru(ilp1,k,lvl)  = rub(l)
         rw(ilp1,k,lvl)  = rwb(l)
         re(ilp1,k,lvl)  = reb(l)
         eps(ilp1,k,lvl) = epsb(l)
  23     continue
         goto 35
  28     continue
         do 29 i=lbeg,lend
         l = lsb + ms1 * (i-lbeg)
         r(i,1,lvl)   = rb(l)
         ru(i,1,lvl)  = rub(l)
         rw(i,1,lvl)  = rwb(l)
         re(i,1,lvl)  = reb(l)
         eps(i,1,lvl) = epsb(l)
  29     continue
         goto 35
  30     continue
         do 31 i=lbeg,lend
         l = lsb + ms1 * (i-lbeg)
         r(i,klp1,lvl)   = rb(l)
         ru(i,klp1,lvl)  = rub(l)
         rw(i,klp1,lvl)  = rwb(l)
         re(i,klp1,lvl)  = reb(l)
         eps(i,klp1,lvl) = epsb(l)
  31     continue
  35   continue

      endif
  40  continue
cray      ll = length(ifgeo)
c Aenderung
      nrkh= nrk
      nrk= 1
      if (nrkh.eq.5) call ruku5
      nrk= nrkh
c Aenderung Ende
1112  format (8e15.6)
c      goto 123
      sumro=0.0
      sumre=0.0
      rmxro=0.0
      rmxre=0.0
      do 100 k=2,kl
      do 100 i=2,il
      resro = resir(i,k)/vol(i,k,lvl)
      resre = resire(i,k)/vol(i,k,lvl)
      absro  = abs(resro)
      absre  = abs(resre)
      rmxro  = amax1(absro,rmxro)
      rmxre  = amax1(absre,rmxre)
      sumro  = sumro+resro*resro
 100  sumre  = sumre+resre*resre
      den    = float(il-1)*(kl-1)
      rnrmro = sqrt(sumro)/den
      rnrmre = sqrt(sumre)/den
      if (nvcycl.eq.1) then
          rxr= rmxro
          rxe= rmxre
          rnr= rnrmro
          rne= rnrmre
      endif
      rmxro= rmxro/ rxr
      rmxre= rmxre/ rxe
      rnrmro= rnrmro/ rnr
      rnrmre= rnrmre/ rne
c      write (6,50) lvl,rmxro,rmxre,rnrmro,rnrmre,il,kl
  50  format ('subres-lvl=',i2,2x,'resmxro=',e15.6,2x,'resmxen=',e15.6,
     &  2x,'rnormro=',e15.6,2x,'rnormeng=',e15.6,2x,'il=',i4,'kl=',i4)
123   continue
      rewind ifgeo
      rewind kflow
      return
      end
C***
C***
C***
c**************************************************************************
      subroutine rlilin (il,kl,imax,kmax,corr)
c**************************************************************************
c linear interpolation for correction refinement / 24.3.92
      dimension corr (imax,kmax)
      r4= 1./4.
c**************************
c i- direction
      do 40 k=3,kl,2
          corr(2,k)= r4* (5.* corr(3,k)- corr(5,k))
              do 41 i=3,il-4,2
                corr(i+1,k)= r4* (corr(i,k)+ 3.* corr(i+2,k))
                corr(i  ,k)= r4* (3.* corr(i,k)+ corr(i+2,k))
41        continue
          i= il-2
          corr(i+1,k)= r4* (corr(i,k)+ 3.* corr(i+2,k))
          ci         = r4* (3.* corr(i,k)+ corr(i+2,k))
          corr(i+2,k)= r4* (-corr(i,k)+ 5.* corr(i+2,k))
          corr(i  ,k)= ci
40      continue
c**************************
c k- direction
      do 50 i=2,il
          corr(i,2)= r4* (5.* corr(i,3)- corr(i,5))
              do 51 k=3,kl-4,2
                corr(i,k+1)= r4* (corr(i,k)+ 3.* corr(i,k+2))
                corr(i  ,k)= r4* (3.* corr(i,k)+ corr(i,k+2))
51        continue
          k= kl-2
          corr(i,k+1)= r4* (corr(i,k)+ 3.* corr(i,k+2))
          ck         = r4* (3.* corr(i,k)+ corr(i,k+2))
          corr(i,k+2)= r4* (-corr(i,k)+ 5.* corr(i,k+2))
          corr(i  ,k)= ck
50      continue
c Ecken neu / Test rlili3 **********************************
      corr(2,2)  = (3.* corr(2,3)+ 3.* corr(3,2)+
     &          2.*corr(3,3)) /8.
      corr(2,kl) = (3.* corr(2,kl-1)+ 3.*corr(3,kl)+
     &          2.*corr(3,kl-1))/8.
      corr(il,2) = (3.* corr(il-1,2)+ 3.*corr(il,3)+
     &          2.*corr(il-1,3))/8.
      corr(il,kl)=(3.*corr(il-1,kl)+3.*corr(il,kl-1)+
     &          2.*corr(il-1,kl-1))/8.
      end
C***
C***
C***
      subroutine ruku5
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'flow2.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                 ,xvk(nbmax),xhk(nbmax)
      dimension d1(2:im1,2:km1,3),d2(2:im1,2:km1,3),
     &          d4(2:im1,2:km1,3),d5(2:im1,2:km1,3)
      dimension                 v2(2:im1,2:km1),
     &          v4(2:im1,2:km1),v5(2:im1,2:km1)
      dimension ark(5),md(5),gam(3,3)
      character*15 form
      common /wform/ form
      data gam/9*0.0/
c      call setnul ((im1-1)*(km1-1)*3,d1)
c      call setnul ((im1-1)*(km1-1)*3,d2)
c      call setnul ((im1-1)*(km1-1)*3,d4)
c      call setnul ((im1-1)*(km1-1)*3,d5)
c      call setnul ((im1-1)*(km1-1),v2)
c      call setnul ((im1-1)*(km1-1),v4)
c      call setnul ((im1-1)*(km1-1),v5)
c md never used
      md(1)  = 1
      md(2)  = 0
      md(3)  = 1
      md(4)  = 0
      md(5)  = 1
      g3=.56
      g5=.44
      gam(1,1)=1.
      gam(2,1)=1.-g3
      gam(3,1)=(1.-g3)*(1.-g5)
      gam(2,2)=g3
      gam(3,2)=g3*(1.-g5)
      gam(3,3)=g5
      ark(1) = 1./4.
      ark(2) = 1./6.
      ark(3) = 3./8.
      ark(4) = 1./2.
      ark(5) = 1.
      ntt=1
         ttot= 1. + 0.2 * wmach*wmach
         ptot= pinf * ttot**3.5
         rtot= ptot * gama2/ttot
      do 40 nn=1,ntt
      if (ires.ne.1) then
          do 10 k=1,klp1
          do 10 i=1,ilp1
            r0(i,k)  = r(i,k,lvl)
            ru0(i,k) = ru(i,k,lvl)
            rw0(i,k) = rw(i,k,lvl)
            re0(i,k) = re(i,k,lvl)
  10      continue
      endif
      do 40 mrk=1,nrk
      f  = ark(mrk)
      if (ires.ne.1) then
          if(mrk.eq.1 ) then
           if (nson(nb).ne.0) then
            call visc2
            do 21 k=2,kl
            do 21 i=2,il
            v2(i,k) =  p2(i,k)
            v4(i,k) =  p4(i,k)
            v5(i,k) =  p5(i,k)
   21       continue
           end if
          end if
          if(mrk/2*2.ne.mrk ) then
          mm =(mrk+1)/2
            if (idis.eq.1) call diss_jameson
            if (idis.eq.2) call diss_swanson
            if (idis.eq.3) call diss_yoonkwak
            if (idis.eq.3) call diss_matrix
            do 20 k=2,kl
            do 20 i=2,il
              gew=1.
              d1(i,k,mm) = p1(i,k) * gew
              d2(i,k,mm) = p2(i,k) * gew
              d4(i,k,mm) = p4(i,k) * gew
              d5(i,k,mm) = p5(i,k) * gew
   20       continue
          end if
c change acc. JP starts: ires= 1; residual computation
      else
          f=1.0
          mm=3
c change acc. JP ends
      endif
      call space2
c******************* change acc. JPSINGH ****************
      if (nvcycl.eq.0.or.ires.eq.1) then
	   do 5 nr=1,3
	   do 5 mr=1,3
           gam(nr,mr)=0.0
5        continue
	endif
      if (nvcycl.eq.0) then
   	  if (mm.eq.1) gam(1,1)=1.0
	  if (mm.eq.2) gam(2,2)=1.0
    	  if (mm.eq.3) gam(3,3)=1.0
        endif
	if (ires.eq.1) gam(3,3)=1.0
c******************* change end
      do 24 k=2,kl
      do 24 i=2,il
      p1(i,k) = p1(i,k)
     &   -(gam(mm,1)*d1(i,k,1)+gam(mm,2)*d1(i,k,2)+gam(mm,3)*d1(i,k,3))
      p2(i,k) = p2(i,k)+v2(i,k)
     &   -(gam(mm,1)*d2(i,k,1)+gam(mm,2)*d2(i,k,2)+gam(mm,3)*d2(i,k,3))
      p4(i,k) = p4(i,k)+v4(i,k)
     &   -(gam(mm,1)*d4(i,k,1)+gam(mm,2)*d4(i,k,2)+gam(mm,3)*d4(i,k,3))
      p5(i,k) = p5(i,k)+v5(i,k)
     &   -(gam(mm,1)*d5(i,k,1)+gam(mm,2)*d5(i,k,2)+gam(mm,3)*d5(i,k,3))
24    continue
c 00 ir0-------------------------------------------------------------------
      if (ires.eq.0) then
c ----------------------------------------------------------------------
         do 250 k=2,kl
         do 250 i=2,il
             resir (i,k)=p1(i,k)
             resiru(i,k)=p2(i,k)
             resirw(i,k)=p4(i,k)
             resire(i,k)=p5(i,k)
250      continue
         goto 300
c 12 ir2-------------------------------------------------------------------
      elseif (ires.eq.2.and.mrk.eq.1.and.nt.eq.1) then
c ----------------------------------------------------------------------
c        define forcing functions
c        hold forcing function constant after first stage.
c
           do 251 k=2,kl
           do 251 i=2,il
              fnr (i,k,lvl)= resir (i,k)- p1(i,k)
              fnru(i,k,lvl)= resiru(i,k)- p2(i,k)
              fnrw(i,k,lvl)= resirw(i,k)- p4(i,k)
              fnre(i,k,lvl)= resire(i,k)- p5(i,k)
251        continue
c 31 ir1-------------------------------------------------------------------
      elseif (ires.eq.1) then
c ----------------------------------------------------------------------
         do 253 k=2,kl
         do 253 i=2,il
              resir (i,k)=fnr (i,k,lvl)+ p1(i,k)
              resiru(i,k)=fnru(i,k,lvl)+ p2(i,k)
              resirw(i,k)=fnrw(i,k,lvl)+ p4(i,k)
              resire(i,k)=fnre(i,k,lvl)+ p5(i,k)
253      continue
c      if (iavg.eq.1)  call avgres
         return
c ----------------------------------------------------------------------
      endif
c 00 12 20 x -----------------------------------------------------------
c ires= 2, 3
      do 254 k=2,kl
      do 254 i=2,il
              resir (i,k)=fnr (i,k,lvl)+ p1(i,k)
              resiru(i,k)=fnru(i,k,lvl)+ p2(i,k)
              resirw(i,k)=fnrw(i,k,lvl)+ p4(i,k)
              resire(i,k)=fnre(i,k,lvl)+ p5(i,k)
254   continue
300   continue
      if (iavg.eq.1) then
c         write (6,'(3(i5,f13.6))')  (i,resir(i,3),i=2,il) 
          call avgres
       endif
c       if (iavg.eq.1) call avgres
c      call aver (resir )
c      call aver (resiru)
c      call aver (resirw)
c      call aver (resire)
c
      do 255 k=2,kl
      do 255 i=2,il
      volm=vol(i,k,lvl)
      r (i,k,lvl) = r0 (i,k) - f* ddt(i,k)* resir (i,k)/ volm
	if(r(i,k,lvl).lt.1.e-10.and.nvcycl.le.1)r(i,k,lvl)=1. !throw
      ru(i,k,lvl) = ru0(i,k) - f* ddt(i,k)* resiru(i,k)/ volm
      rw(i,k,lvl) = rw0(i,k) - f* ddt(i,k)* resirw(i,k)/ volm
      re(i,k,lvl) = re0(i,k) - f* ddt(i,k)* resire(i,k)/ volm
      if (abs(rw (i,k,lvl)).lt.1.E-18)  rw (i,k,lvl)= 0.
        u(i,k)  = ru(i,k,lvl)/r(i,k,lvl)
        w(i,k)  = rw(i,k,lvl)/r(i,k,lvl)
       p(i,k)  = gm1 * ( re(i,k,lvl) - 0.5 * ( ru(i,k,lvl) * u(i,k)
     &                                    + rw(i,k,lvl) * w(i,k)) )
        t(i,k)  = gama2 * p(i,k) / r(i,k,lvl)
        t(i,k)  = amin1(t(i,k),ttot)
	if(t(i,k).lt.1.e-10.and.nvcycl.le.1)t(i,k)=1. !throw
        p(i,k)  = amin1(p(i,k),ptot)
	if(p(i,k).lt.1.e-10.and.nvcycl.le.1) !throw
     &    p(i,k)  = t(i,k) * pinf * r(i,k,lvl)    !  throw
        r(i,k,lvl)  = amin1(r(i,k,lvl),rtot)
        ru(i,k,lvl) = u(i,k) * r(i,k,lvl)
        rw(i,k,lvl) = w(i,k) * r(i,k,lvl)
      if (abs(rw (i,k,lvl)).lt.1.E-18)  rw (i,k,lvl)= 0.
        re(i,k,lvl) = p(i,k)/gm1 + 0.5 * ( u(i,k) * ru(i,k,lvl)
     &                                   + w(i,k) * rw(i,k,lvl) )
255   continue
      call bcond2 ('iofswc')
c
   40 continue
      end
C***
C***
C***
      subroutine setnul (max,xn)
      dimension xn(max)
      do 1 i=1,max
      xn(i) = 0.0
  1   continue
      end
C***
C***
C***
      subroutine smooft (corr)
      include 'param.h'
      include 'orga.h'
      dimension corr (imax,kmax)
      dimension c (imax,kmax)
      r16= 1./16.
c Ecken
      c (2,2)=       7.* corr(2,2)+       3.* corr(2,3)+ 
     &               3.* corr(3,3)+       3.* corr(3,2)
      c (2,kl)=      7.* corr(2,kl)+      3.* corr(2,kl-1)+ 
     &               3.* corr(3,kl-1)+    3.* corr(3,kl)
      c (il,kl)=     7.* corr(il,kl)+     3.* corr(il-1,kl)+ 
     &               3.* corr(il-1,kl-1)+ 3.* corr(il,kl-1)
      c (il,2)=      7.* corr(il,2)+      3.* corr(il,3)+ 
     &               3.* corr(il-1,3)+    3.* corr(il-1,2)
c Raender
      do 1 k=3,kl-1
      c (2   ,k)= 7.* corr(2,k  )    + 3.* corr(3,k  )+
     &            3.* corr(2,k+1)    + 3.* corr(3,k+1)
      c (il,k)=   7.* corr(il,k)   +   3.* corr(il-1,k  )+
     &            3.* corr(il,k+1) +   3.* corr(il-1,k+1)
1      continue
      do 2 i=3,il-1
      c (i   ,2)= 7.* corr(i,2  )    + 3.* corr(i+1,2  )+
     &            3.* corr(i,3  )    + 3.* corr(i+1,3  )
      c (i,kl)=   7.* corr(i,kl)   +   3.* corr(i+1,kl  )+
     &            3.* corr(i,kl-1)   + 3.* corr(i+1,kl-1  )
2      continue
c Mitte
      do 10 k=3,kl-1
      do 10 i=3,il-1
      c   (i,k)=corr(i-1,k-1)+corr(i+1,k-1)+corr(i-1,k+1)+corr(i+1,k+1)
     &     +2.*(corr(i-1,k  )+corr(i  ,k-1)+corr(i+1,k  )+corr(i  ,k+1))
     &     +4.* corr(i  ,k  )
10    continue
c Mittelung
      do 11 k=2,kl
      do 11 i=2,il
      corr(i,k)=c(i,k)* r16
11    continue
      end
C***
C***
C***
      subroutine smooth
      include 'param.h'
      include 'orga.h'
      include 'flow1.h'
c wenn refine benutzt wird:
c      call smoof (corr)
c      call smoof (coru)
c      call smoof (corw)
c      call smoof (core)
c wenn refint / upd 2,ikl benutzt wird:
      call smooft (corr)
      call smooft (coru)
      call smooft (corw)
      call smooft (core)
c implicit smoothing
c 
c      call smoavg (imax,kmax,il,kl,corr,epsx,epsy)
c      call smoavg (imax,kmax,il,kl,coru,epsx,epsy)
c      call smoavg (imax,kmax,il,kl,corw,epsx,epsy)
c      call smoavg (imax,kmax,il,kl,core,epsx,epsy)
      end
C***
C***
C***
      subroutine solver (wu,ut0)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'flow2.h'
      include 'erase.h'
      include 'headc.h'
      dimension  resr(imax,kmax),resru(imax,kmax),resrw(imax,kmax),
     &           resre(imax,kmax),res2(nbmax),res1(nbmax)
      common /eddy/ xtrau(nbmax),xtral(nbmax),
     &              xvk(nbmax),xhk(nbmax)
      character*15 form
      real*4 user,sys,ut0,ust0,swu
      common /wform/ form
      logical entry1
      logical lvplot
c true: res mit Bezugswert    false: res ohne Bezugswert
      data entry1 /.true./
c      data entry1 /.false./
      data  res1,res2/nbmax*0.0,nbmax*0.0/
      nt = 1
      mmax =imax*kmax
      ia=1
      ka=1
      ie=imax
      ke=kmax
      mm=1
      nn=1
      irflo = iflo2
      iwflo = iflo1
cray      ll = length(ifgeo)
      ust0= 0.
  1   continue
      rewind ifgeo
cray      ll = length(iflo1)
      rewind iflo1
cray      ll = length(iflo2)
      rewind iflo2
      if (irflo.eq.iflo2) then
        irflo = iflo1
        iwflo = iflo2
        ifbc = 30
        ifbcp =30
      else
        irflo = iflo2
        iwflo = iflo1
        ifbc = 30
        ifbcp =30
      endif
      kanflo=iwflo
      lvplot= .false.
c grseq
      if (ifmg.ne.0) then
          if (lvl.ne.1.and.wu.eq.0.) return
          if (ifmg.eq.lvl) ires= 0
          if (wu.eq.0.) ntmax= 400
      endif
c grseq ende
c      if (ntmax.eq.0) write (6,*) 'solver return ntmax=0 '
      if (ntmax.eq.0) return
      wu= wu+4.**float(lvl-lvmx)
      do 100  nb=1,nbmax
cray      ll = length(iwflo)
      il = ilb(nb)
      kl = klb(nb)
      ilp1 = il+1
      klp1 = kl+1
      ix=1
      kx=1
      iy=ilp1
      ky=klp1
cray      ll = length(irflo)
      ladold =0
      do 40 lb=1,4
      do 40 ns=1,nseg(nb,lb)
      lbt = lbtyp(nb,lb,ns)
      if (lbt.lt.100) then
         ms1 = 1 - 2*mod(lbt,10)
         lbeg = lbijk(nb,lb,0)
         if(ns.gt.1) lbeg = lbijk(nb,lb,ns-1) + 1
         lend = lbijk(nb,lb,ns)
         nnb = neibor(nb,lb,ns,1)
         nlb = neibor(nb,lb,ns,2)
         lsb = neibor(nb,lb,ns,3)
         laddr = ( (nnb-1)*4 + (nlb-1) ) * ikcut + 1
         if (laddr.ne.ladold) then
cray            call getwa(ifbc,rb(1),laddr,ikcut)
         if (nlb.le.2) idim= klb(nnb)+1
         if (nlb.ge.3) idim= ilb(nnb)+1
      is= lanf(nnb,nlb)
      call get(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
            ladold = laddr
         endif
         goto (20,22,28,30), lb
  20     continue
         do 21 k=lbeg,lend
         l = lsb + ms1 * (k-lbeg)
         r(1,k,lvl)   = rb(l)
         ru(1,k,lvl)  = rub(l)
         rw(1,k,lvl)  = rwb(l)
         re(1,k,lvl)  = reb(l)
         eps(1,k,lvl) = epsb(l)
  21     continue
         goto 35
  22     continue
         do 23 k=lbeg,lend
         l = lsb + ms1 * (k-lbeg)
         r(ilp1,k,lvl)   = rb(l)
         ru(ilp1,k,lvl)  = rub(l)
         rw(ilp1,k,lvl)  = rwb(l)
         re(ilp1,k,lvl)  = reb(l)
         eps(ilp1,k,lvl) = epsb(l)
  23     continue
         goto 35
  28     continue
         do 29 i=lbeg,lend
         l = lsb + ms1 * (i-lbeg)
         r(i,1,lvl)   = rb(l)
         ru(i,1,lvl)  = rub(l)
         rw(i,1,lvl)  = rwb(l)
         re(i,1,lvl)  = reb(l)
         eps(i,1,lvl) = epsb(l)
  29     continue
         goto 35
  30     continue
         do 31 i=lbeg,lend
         l = lsb + ms1 * (i-lbeg)
         r(i,klp1,lvl)   = rb(l)
         ru(i,klp1,lvl)  = rub(l)
         rw(i,klp1,lvl)  = rwb(l)
         re(i,klp1,lvl)  = reb(l)
         eps(i,klp1,lvl) = epsb(l)
  31     continue
  35   continue

      endif
  40  continue
      if(numche.eq.1) goto 999
      do 45 k=1,klp1
      do 45 i=1,ilp1
      if(r(i,k,lvl).lt.1.e-10.and.nvcycl.le.1)r(i,k,lvl)=1.  !throw
      if (r(i,k,lvl).lt.1.e-6) stop 'solv1'
      u(i,k)    = ru(i,k,lvl) / r(i,k,lvl)
      w(i,k)    = rw(i,k,lvl) / r(i,k,lvl)
      p(i,k)    = gm1 * ( re(i,k,lvl) - 0.5 * (ru(i,k,lvl)*u(i,k)
     &                                   + rw(i,k,lvl)*w(i,k)) )
      t(i,k)    = gama2 * p(i,k) / r(i,k,lvl)
      if(t(i,k).lt.1.e-10.and.nvcycl.le.1)t(i,k)=1.  !throw
	if(p(i,k).lt.1.e-10.and.nvcycl.le.1) !throw
     &    p(i,k)  = t(i,k) * pinf * r(i,k,lvl)    !  throw
   45 continue
cray      ll = length(ifgeo)
      call step2
      do 50 k=1,kmax
      do 50 i=1,imax
      resre(i,k) = 0.0
      resr(i,k)  = 0.0
  50  continue
      if (nrk.eq.5) call ruku5
      res1(nb) = 0.0
      res2(nb) = 0.0
      do 60 k=1,klp1
      do 60 i=1,ilp1
c dthilf=1: c      dthilf       = 1.
      dthilf       = 1. / ddt(i,k)
      resr(i,k)  = abs(r(i,k,lvl) - r0(i,k))  * dthilf
      resru(i,k) = abs(ru(i,k,lvl)- ru0(i,k)) * dthilf
      resrw(i,k) = abs(rw(i,k,lvl)- rw0(i,k)) * dthilf
      resre(i,k) = abs(re(i,k,lvl)- re0(i,k)) * dthilf / re0(i,k)
   60 continue
      snrm2 = 0.0
      resrmax = 0.0
      do 70 k=1,klp1
      do 70 i=1,ilp1
      snrm2 = snrm2 + resr(i,k)*resr(i,k)
      if (resr(i,k).gt. resrmax) then
          resrmax=resr(i,k)
          iresm=i
          kresm=k
      endif
70    continue
      if (nvcycl.eq.1.and.lvl.eq.1.and.nt.eq.1) reso= 1.
      res1(nb) = amax1 (1.e-10,resrmax)
      res2(nb) = sqrt(snrm2/(ilp1*klp1))
c
      if (entry1) then
          resmx0= res1(nb)
          resl20= res2(nb)
	  write(6,*)'resmx ans resl2 normalization',resmx0,resl20
          if (inread.eq.1) then
c            if (relmx.gt.0.) resmx0= relmx
c            if (rell2.gt.0.) resl20= rell2
          endif
          entry1= .false.
      else
          res1(nb)= res1(nb)/resmx0
          res2(nb)= res2(nb)/resl20
      endif
c
      write (76,*)  wu, res1(nb), nb,iresm,kresm
c     call etime(user,sys)
      if (ifmg.eq.1
     &  .or.(ifmg.eq.lvl.and.nt.eq.ntmax)
     &  .or.(lvl.eq.lvmx.and.
     &      (nt.eq.ntmax.or.nvcycl.gt.nvcymx))) lvplot= .true.
      if (lvplot) write (77,*)  user-ut0, res1(nb), res2(nb),nvcycl
      if (lvplot) write (79,*)  wu      , res1(nb), res2(nb),nvcycl
      if (lvmx.eq.1) write(79,*) wu,res1(nb),res2(nb)
      if (lvmx.eq.1) write(6,*) 'nt in solver',nt,res1(nb),res2(nb)
      swu= wu
C     write (0,*)
C    &            'wu,dt,lvl,ncyc,res1,abr ',
C    &             swu,user-ust0,lvl,nvcycl,res1(nb),abr
      rsmx= res1(nb)
      ust0= user
           call forceb
      if(mod(nt,1).eq.1) then
c     if(mod(nt,250).eq.1) then
c          write(6,*) '                        l2-norm res rho= ',res2(nb)
c      write(6,*) ' ***** l2- norm res rho= ', res2(nb)
      mre  = mres - 1
      k    = mre  / imax
      i    = mre  - (k*imax)
      i    = i + 1
      k    = k + 1
c        write(iout,*) 'i,k(maxresre) ',i,k
      end if
      if(mod(nt,incr).eq.icheck) then
               write(iout,201) nt,nb,res1(nb),res2(nb),dtt
  201          format(1h1,10x,'nt = ',i10,' nb =',i10,' res = ',e15.8,/,
     &                    39x,'res2 = ',e15.8,/,
     &                    34x,'minimal dt = ',e15.8)
      mre  = mres - 1
      k    = mre  / imax
      i    = mre  - (k*imax)
      i    = i + 1
      k    = k + 1
c      write(iout,*) '                           i,k(maxresre) ',i,k
c      write(iout,*) 'res(ru/rw/re):  ',resru(i,k),resrw(i,k),resre(i,k)
      ix =    1
      iy = ilp1
      kx =    1
      ky = klp1
      nn =    1
      mm =    1
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,r,hedr)
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,u,hedu)
           if(nson(nb).gt.0)
     &     call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,eps,hededy)
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,w,hedw)
      call prin2d(1,1,imax,kmax,1,1,ilp1,klp1,6,6,ddt,'    dt         ')
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,p,hedp)
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,t,hedt)
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,resr,hedrr)
           call prin2d(ia,ka,ie,ke,ix,kx,iy,ky,mm,nn,resrw,hedrrw)
      endif
  999 continue
      do 99 lb=1,4
      if (lstor(nb,lb) .eq. 1) then
         ladd = ((nb-1)*4 + lb-1)*ikcut +1
         goto (86,88,94,96), lb
  86     continue
         do 87 k=1,klp1
         rb(k)   = r(2,k,lvl)
         rub(k)  = ru(2,k,lvl)
         rwb(k)  = rw(2,k,lvl)
         reb(k)  = re(2,k,lvl)
         epsb(k) = eps(2,k,lvl)
  87     continue
         goto 98
  88     continue
         do 89 k=1,klp1
         rb(k)   = r(il,k,lvl)
         rub(k)  = ru(il,k,lvl)
         rwb(k)  = rw(il,k,lvl)
         reb(k)  = re(il,k,lvl)
         epsb(k) = eps(il,k,lvl)
  89     continue
         goto 98
  94     continue
         do 95 i=1,ilp1
         rb(i)   = r(i,2,lvl)
         rub(i)  = ru(i,2,lvl)
         rwb(i)  = rw(i,2,lvl)
         reb(i)  = re(i,2,lvl)
         epsb(i) = eps(i,2,lvl)
  95     continue
         goto 98
  96     continue
         do 97 i=1,ilp1
         rb(i)   = r(i,kl,lvl)
         rub(i)  = ru(i,kl,lvl)
         rwb(i)  = rw(i,kl,lvl)
         reb(i)  = re(i,kl,lvl)
         epsb(i) = eps(i,kl,lvl)
  97     continue
  98     continue
cray         call putwa(ifbcp,rb(1),ladd,ikcut)
         if (lb.le.2) idim= klb(nb)+1
         if (lb.ge.3) idim= ilb(nb)+1
      is= lanf(nb,lb)
      call put(idim,rrnd(is),urnd(is),wrnd(is),ernd(is),epsrnd(is),
     &               rb,rub,rwb,reb,epsb)
      endif
  99  continue
      if (numche.eq.1) then
      write(6,*) 'speicherplatztest fuer block ',nb
      call numprin(1,1,imax,kmax,ix,kx,iy,ky,mm,nn,ru,
     &            '   speicherplatztest  ')
      endif
 100  continue
      if (numche.eq.1) return
      call forcet(nsuper)
c      if(mod(nt,250).eq.1)
c     &  write(6,*) '      lift,drag,supersonic ',cl,cd,nsuper
      if (lvplot) write (75,*) wu,cl,cd
      if (lvmx.eq.1) write (75,*) wu,cl,cd
      lvplot= .false.
      res = 0.0
      mres = 0.0
      res2s = 0.0
      do 101 l=1,nbmax
      res = amax1(res1(l),res)
       mres = mres + (ilb(l)+1)*(klb(l)+1)
       res2s = (ilb(l)+1)*(klb(l)+1)*res2(l)*res2(l) + res2s
 101  continue
      res2(1) = sqrt(res2s/float(mres))
      write(idatc) nt,res,res2(1),cl,cd,nsuper
c       if (res.lt.1.e-2.and.nvcycl.eq.1.and.lvl.eq.2) goto 505
        if(nt.ge.ntmax) then
        else
            nt = nt+1
            goto 1
        end if
505   if  (lvl.eq.lvmx) write(iout,201) nt,nb,res,res2(1),dtt
      call forcet(nsuper)
      if  (lvl.eq.lvmx) write(6,*) 'lift,drag,supersonic ',cl,cd,nsuper
       rewind ifgeo
       rewind iwflo
       rewind irflo
c Schalter, damit in main abgebrochen wird
        if(lvl.eq.lvmx.and.res.lt.grow) nvcycl= nvcymx+1
      return
      end
C***
C***
C***
      subroutine space2
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'comm.h'
      dimension ra(im1),rua(im1),rwa(im1),rea(im1),pa(im1)
      k = 1
      do 15 i=2,il
      ra(i)  = 0.5 * (r(i,k+1,lvl)  + r(i,k,lvl) )
      rua(i) = 0.5 * (ru(i,k+1,lvl) + ru(i,k,lvl))
      rwa(i) = 0.5 * (rw(i,k+1,lvl) + rw(i,k,lvl))
      rea(i) = 0.5 * (re(i,k+1,lvl) + re(i,k,lvl))
      pa(i)  = 0.5 * (p(i,k+1)  + p(i,k) )
      h1(i)  = rua(i) * sx3(i,k) + rwa(i) * sz3(i,k)
      if(abs(ra(i)).lt.1.e-20)write(6,*)'ra(i) zero in space, i,k',i,k
      qq(i)  = h1(i) / ra(i)
      h2(i)  = rua(i) * qq(i) + sx3(i,k) * pa(i)
      h4(i)  = rwa(i) * qq(i) + sz3(i,k) * pa(i)
      h5(i)  = qq(i) * (rea(i) + pa(i))
   15 continue
      do 20 k=2,kl
      do 35 i=1,il
      ra(i)  = 0.5 * (r(i,k,lvl)  + r(i+1,k,lvl) )
      rua(i) = 0.5 * (ru(i,k,lvl) + ru(i+1,k,lvl))
      rwa(i) = 0.5 * (rw(i,k,lvl) + rw(i+1,k,lvl))
      rea(i) = 0.5 * (re(i,k,lvl) + re(i+1,k,lvl))
      pa(i)  = 0.5 * (p(i,k)  + p(i+1,k) )
      f1(i)  = rua(i) * sx1(i,k) + rwa(i) * sz1(i,k)
      if(abs(ra(i)).lt.1.e-20)write(6,*)'ra(i) zero in space, i,k',i,k
      qq(i)  = f1(i) / ra(i)
      f2(i)  = rua(i) * qq(i) + sx1(i,k) * pa(i)
      f4(i)  = rwa(i) * qq(i) + sz1(i,k) * pa(i)
      f5(i)  = qq(i) * (rea(i) + pa(i))
   35 continue
      do 39 i= 2,il
      p1(i,k) = f1(i) - f1(i-1) - h1(i)
      p2(i,k) = f2(i) - f2(i-1) - h2(i)
      p4(i,k) = f4(i) - f4(i-1) - h4(i)
      p5(i,k) = f5(i) - f5(i-1) - h5(i)
   39 continue
      do 55 i=2,il
      ra(i)  = 0.5 * (r(i,k+1,lvl)  + r(i,k,lvl) )
      rua(i) = 0.5 * (ru(i,k+1,lvl) + ru(i,k,lvl))
      rwa(i) = 0.5 * (rw(i,k+1,lvl) + rw(i,k,lvl))
      rea(i) = 0.5 * (re(i,k+1,lvl) + re(i,k,lvl))
      pa(i)  = 0.5 * (p(i,k+1)  + p(i,k) )
      h1(i)  = rua(i) * sx3(i,k)  + rwa(i) * sz3(i,k)
      if(abs(ra(i)).lt.1.e-20)write(6,*)'ra(i) zero in space, i,k',i,k
      qq(i)  = h1(i) / ra(i)
      h2(i)  = rua(i) * qq(i) + sx3(i,k) * pa(i)
      h4(i)  = rwa(i) * qq(i) + sz3(i,k) * pa(i)
      h5(i)  = qq(i) * (rea(i) + pa(i))
   55 continue
      do 60 i=2,il
      p1(i,k) = (p1(i,k) + h1(i))
      p2(i,k) = (p2(i,k) + h2(i))
      p4(i,k) = (p4(i,k) + h4(i))
      p5(i,k) = (p5(i,k) + h5(i))
   60 continue
   20 continue
      return
      end
C***
C***
C***
      subroutine step2
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      common /eddy/     xtrau(nbmax),xtral(nbmax),
     &                  xvk(nbmax),xhk(nbmax)
      dimension q1(2:im1,2:km1),q2(2:im1,2:km1),c(2:im1)
      equivalence (q1,p1),(q2,p2)
         do 1 k=1,klp1
         do 1 i=1,ilp1
         qmu(i,k) = t(i,k) * sqrt(t(i,k)) * stp1/( st+t(i,k) )
   1     continue
c**************** change acc. JPSINGH
         if (nson(nb).ne.0 .and. nson(nb).lt.100) then
            if (nvcycl.eq.0.or.
     &         (nvcycl.ge.1.and.lvl.eq.lvmx)) call eddys
         else
             do 2 k=1,klp1
             do 2 i=1,ilp1
             eps(i,k,lvl) = 0.0
   2         continue
         endif
      do 230 k=1,klp1
      do 230 i=1,ilp1
      qmu(i,k)= qmu(i,k)+ eps(i,k,lvl)
230    continue
      dtt = 1.0
      if (nrk.eq.4) h8  = sqrt(8.)
      if (nrk.eq.5) h8  = 4. 
c**************** change end
      hpr = 0.72*pra*rein/gamma
      do 10 k=2,kl
      do 10 i=2,il
      if (r(i,k,lvl).lt.1.e-20) write(6,*)'step2 - r is zero',i,k
      if (p(i,k).lt.1.e-20) write(6,*)'step2 - p is zero',i,k
      if (abs(u(i,k)).lt.1.e-20) write(6,*)'step2 - u is zero',i,k
      if (vol(i,k,lvl).lt.1.e-20) write(6,*)'step2 - vol is zero',i,k
      c(i) = sqrt( gamma *p(i,k)/r(i,k,lvl) )
      s1x = (sx1(i,k) + sx1(i-1,k))*0.5
      s1z = (sz1(i,k) + sz1(i-1,k))*0.5
      s3x = (sx3(i,k) + sx3(i,k-1))*0.5
      s3z = (sz3(i,k) + sz3(i,k-1))*0.5
      s1  = s1x**2 + s1z**2
      s3  = s3x**2 + s3z**2
      q1(i,k) = ( abs( u(i,k) * s1x + w(i,k) * s1z ) +
     &              abs( u(i,k) * s3x + w(i,k) * s3z ) +
     &            c(i)*( sqrt(s1) + sqrt(s3) ) ) / vol(i,k,lvl) / h8
      q2(i,k) = ( (s1 + s3) * qmu(i,k) / vol(i,k,lvl) / vol(i,k,lvl) )
     &                                 / ( hpr * r(i,k,lvl) )
      q1(i,k) = 1./( q1(i,k) + q2(i,k) * min(1,nson(nb)) )
   10 continue
      do 20 k=2,kl
      do 20 i=2,il
      dtt = amin1(dtt,q1(i,k))
   20 continue
      dtt  = dtt*cfl
      dtt1 = 10000.*dtt
      do 30 k=2,kl
      do 30 i=2,il
      ddt(i,k) = amin1(dtt1,q1(i,k)*cfl)
   30 continue
      do 40 i=2,il
      ddt(i,1)    = ddt(i,2)
      ddt(i,klp1) = ddt(i,kl)
   41 continue
   40 continue
      do 50 k=1,klp1
      ddt(1,k)    = ddt(2,k)
      ddt(ilp1,k) = ddt(il,k)
   50 continue
      return
      end
C***
C***
C***
      subroutine symm(lbt)
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      if (lbt.eq.1) then
           su = -1.
           sw =  1.
      elseif (lbt.eq.3) then
           su =  1.
           sw = -1.
      elseif (lbt.eq.99) then
           su =  1.
           sw =  1.
      else
           stop' 101 symm'
      endif
      goto(10,20,50,60), lb
 10   continue
      do 11 k=lbeg,lend
      t(1,k)  = t(2,k)
      p(1,k)  = p(2,k)
      u(1,k)  = su* u(2,k)
      w(1,k)  = sw* w(2,k)
      r(1,k,lvl)  = r(2,k,lvl)
      ru(1,k,lvl) = su* ru(2,k,lvl)
      rw(1,k,lvl) = sw* rw(2,k,lvl)
      re(1,k,lvl) = re(2,k,lvl)
  11  continue
      return
 20   continue
      do 21 k=lbeg,lend
      t(ilp1,k)  = t(il,k)
      p(ilp1,k)  = p(il,k)
      u(ilp1,k)  = su* u(il,k)
      w(ilp1,k)  = sw* w(il,k)
      r(ilp1,k,lvl)  = r(il,k,lvl)
      ru(ilp1,k,lvl) = su* ru(il,k,lvl)
      rw(ilp1,k,lvl) = sw* rw(il,k,lvl)
      re(ilp1,k,lvl) = re(il,k,lvl)
  21  continue
      return
 50   continue
      do 51 i=lbeg,lend
      t(i,1)  = t(i,2)
      p(i,1)  = p(i,2)
      u(i,1)  = su* u(i,2)
      w(i,1)  = sw* w(i,2)
      r(i,1,lvl)  = r(i,2,lvl)
      ru(i,1,lvl) = su* ru(i,2,lvl)
      rw(i,1,lvl) = sw* rw(i,2,lvl)
      re(i,1,lvl) = re(i,2,lvl)
  51  continue
      return
 60   continue
      do 61 i=lbeg,lend
      t(i,klp1)  = t(i,kl)
      p(i,klp1)  = p(i,kl)
      u(i,klp1)  = su* u(i,kl)
      w(i,klp1)  = sw* w(i,kl)
      r(i,klp1,lvl)  = r(i,kl,lvl)
      ru(i,klp1,lvl) = su* ru(i,kl,lvl)
      rw(i,klp1,lvl) = sw* rw(i,kl,lvl)
      re(i,klp1,lvl) = re(i,kl,lvl)
  61  continue
 100  continue
      return
      end
C***
C***
C***
      subroutine usicti (nl,nlc)  !,n,n,n,n)
      integer*4 nlc
      nlc= nl
cray- routine
      end
C***
C***
C***
      subroutine usscti (d1,d2,d3,d4,d5,d6)
cray- routine
      end
C***
C***
C***
      subroutine visc2
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      include 'comm.h'
      dimension dix2(im1),diz2(im1),diu2(im1),diw2(im1),dit2(im1),
     &          dkx2(im1),dkz2(im1),dku2(im1),dkw2(im1),dkt2(im1),
     &          dux(im1),duz(im1),dwx(im1),dwz(im1),
     &          txx(im1),txz(im1),tzz(im1),rua(im1),rwa(im1)
      dimension ua(im1),wa(im1)
      common /eddy/     xtrau(nbmax),xtral(nbmax)
     &                 ,xvk(nbmax),xhk(nbmax)
      equivalence (ua,rua),(wa,rwa)
      vpr = -ed2re * ( pra/0.9 - 1.0 )
      k = 1
      do 11 i=2,il
      dix2(i) = xc(i+1,k+1)+xc(i+1,k) - xc(i-1,k+1)-xc(i-1,k)
      diz2(i) = zc(i+1,k+1)+zc(i+1,k) - zc(i-1,k+1)-zc(i-1,k)
      diu2(i) = u(i+1,k+1) + u(i+1,k) - u(i-1,k+1) - u(i-1,k)
      diw2(i) = w(i+1,k+1) + w(i+1,k) - w(i-1,k+1) - w(i-1,k)
      dit2(i) = t(i+1,k+1) + t(i+1,k) - t(i-1,k+1) - t(i-1,k)
      dkx(i)  = xc(i,k+1) - xc(i,k)
      dkz(i)  = zc(i,k+1) - zc(i,k)
  11  continue
      do 12 i=2,il
      dku(i)  = u(i,k+1)  - u(i,k)
      dkw(i)  = w(i,k+1)  - w(i,k)
      dkt(i)  = t(i,k+1)  - t(i,k)
      ddd=dix2(i) * dkz(i) - dkx(i) * diz2(i) 
      if(abs(ddd).lt.1.e-20)write(6,*)'ddd12 visc,i,k,ddd',i,k,ddd
      qq(i)   = 1.    / ( dix2(i) * dkz(i) - dkx(i) * diz2(i) )
      dux(i)  = qq(i) * ( diu2(i) * dkz(i) - dku(i) * diz2(i) )
      dwx(i)  = qq(i) * ( diw2(i) * dkz(i) - dkw(i) * diz2(i) )
      dtx(i)  = qq(i) * ( dit2(i) * dkz(i) - dkt(i) * diz2(i) )
  12  continue
      do 13 i=2,il
      duz(i)  = qq(i) * ( dix2(i) * dku(i) - dkx(i) * diu2(i) )
      dwz(i)  = qq(i) * ( dix2(i) * dkw(i) - dkx(i) * diw2(i) )
      dtz(i)  = qq(i) * ( dix2(i) * dkt(i) - dkx(i) * dit2(i) )
   13 continue
      do 14 i=2,il
      qma(i) = -ed2re * (qmu(i,k) + qmu(i,k+1))
      txx(i) = z066 * qma(i) * (2.*dux(i)-dwz(i))
      tzz(i) = z066 * qma(i) * (2.*dwz(i)-dux(i))
      txz(i) =        qma(i) *    (duz(i)+dwx(i))
      ua(i)  = 0.5 * (u(i,k+1) + u(i,k) )
      wa(i)  = 0.5 * (w(i,k+1) + w(i,k) )
   14 continue
      do 15 i=2,il
      h2(i) = sx3(i,k) * txx(i) + sz3(i,k) * txz(i)
      h4(i) = sx3(i,k) * txz(i) + sz3(i,k) * tzz(i)
      h5(i) = ua(i) * ( txx(i) * sx3(i,k) + txz(i) * sz3(i,k) )
     &      + wa(i) * ( txz(i) * sx3(i,k) + tzz(i) * sz3(i,k) )
     &      + ( qma(i) + vpr *( eps(i,k,lvl)+eps(i,k+1,lvl))) * edpe *
     &                       (dtx(i)*sx3(i,k) + dtz(i)*sz3(i,k))
   15 continue
      do 20 k=2,kl
      do 31 i=1,il
      dix(i)  = xc(i+1,k) - xc(i,k)
      diz(i)  = zc(i+1,k) - zc(i,k)
      diu(i)  = u(i+1,k)  - u(i,k)
      diw(i)  = w(i+1,k)  - w(i,k)
      dit(i)  = t(i+1,k)  - t(i,k)
      dkx2(i) = xc(i+1,k+1) + xc(i,k+1) - xc(i+1,k-1) - xc(i,k-1)
      dkz2(i) = zc(i+1,k+1) + zc(i,k+1) - zc(i+1,k-1) - zc(i,k-1)
  31  continue
      do 32 i=1,il
      dku2(i) = u(i+1,k+1) + u(i,k+1) - u(i+1,k-1) - u(i,k-1)
      dkw2(i) = w(i+1,k+1) + w(i,k+1) - w(i+1,k-1) - w(i,k-1)
      dkt2(i) = t(i+1,k+1) + t(i,k+1) - t(i+1,k-1) - t(i,k-1)
      ddd=dix (i) * dkz2(i) - dkx2(i) * diz(i)
      if(abs(ddd).lt.1.e-20)write(6,*)'ddd12 visc,i,k,ddd',i,k,ddd
      qq(i)   = 1.    / ( dix (i) * dkz2(i) - dkx2(i) * diz(i) )
      dux(i)  = qq(i) * ( diu(i)  * dkz2(i) - dku2(i) * diz(i) )
      dwx(i)  = qq(i) * ( diw(i)  * dkz2(i) - dkw2(i) * diz(i) )
      dtx(i)  = qq(i) * ( dit(i)  * dkz2(i) - dkt2(i) * diz(i) )
  32  continue
      do 33 i=1,il
      duz(i)  = qq(i) * ( dix(i)  * dku2(i) - dkx2(i) * diu(i) )
      dwz(i)  = qq(i) * ( dix(i)  * dkw2(i) - dkx2(i) * diw(i) )
      dtz(i)  = qq(i) * ( dix(i)  * dkt2(i) - dkx2(i) * dit(i) )
   33 continue
      do 35 i=1,il
      qma(i) = -ed2re * (qmu(i,k) + qmu(i+1,k))
      txx(i) = z066 * qma(i) * (2.*dux(i)-dwz(i))
      tzz(i) = z066 * qma(i) * (2.*dwz(i)-dux(i))
      txz(i) =        qma(i) * (duz(i)+dwx(i))
      ua(i)  = 0.5 * (u(i,k) + u(i+1,k) )
      wa(i)  = 0.5 * (w(i,k) + w(i+1,k) )
  35  continue
      do 36 i=1,il
      f2(i)  = sx1(i,k)*txx(i) + sz1(i,k)*txz(i)
      f4(i)  = sx1(i,k)*txz(i) + sz1(i,k)*tzz(i)
      f5(i)  = ua(i) * ( txx(i) * sx1(i,k) + txz(i) * sz1(i,k) )
     &       + wa(i) * ( txz(i) * sx1(i,k) + tzz(i) * sz1(i,k))
     &       + (qma(i) + vpr * (eps(i,k,lvl) + eps(i+1,k,lvl))) * edpe *
     &                         ( dtx(i) * sx1(i,k) + dtz(i) * sz1(i,k) )
   36 continue
      do 39 i= 2,il
      p2(i,k) = f2(i) - f2(i-1) - h2(i)
      p4(i,k) = f4(i) - f4(i-1) - h4(i)
      p5(i,k) = f5(i) - f5(i-1) - h5(i)
   39 continue
      do 51 i=2,il
      dix2(i) = xc(i+1,k+1) + xc(i+1,k) - xc(i-1,k+1) - xc(i-1,k)
      diz2(i) = zc(i+1,k+1) + zc(i+1,k) - zc(i-1,k+1) - zc(i-1,k)
      diu2(i) = u(i+1,k+1)  + u(i+1,k)  - u(i-1,k+1)  - u(i-1,k)
      diw2(i) = w(i+1,k+1)  + w(i+1,k)  - w(i-1,k+1)  - w(i-1,k)
      dit2(i) = t(i+1,k+1)  + t(i+1,k)  - t(i-1,k+1)  - t(i-1,k)
      dkx(i)  = xc(i,k+1) - xc(i,k)
      dkz(i)  = zc(i,k+1) - zc(i,k)
  51  continue
      do 52 i=2,il
      dku(i)  = u(i,k+1)  - u(i,k)
      dkw(i)  = w(i,k+1)  - w(i,k)
      dkt(i)  = t(i,k+1)  - t(i,k)
      ddd= dix2(i) * dkz(i) - dkx(i) * diz2(i)
      if(abs(ddd).lt.1.e-20)write(6,*)'ddd12 visc,i,k,ddd',i,k,ddd
      qq(i)   = 1.    / ( dix2(i) * dkz(i) - dkx(i) * diz2(i) )
      dux(i)  = qq(i) * ( diu2(i) * dkz(i) - dku(i) * diz2(i) )
      dwx(i)  = qq(i) * ( diw2(i) * dkz(i) - dkw(i) * diz2(i) )
      dtx(i)  = qq(i) * ( dit2(i) * dkz(i) - dkt(i) * diz2(i) )
  52  continue
      do 53 i=2,il
      duz(i)  = qq(i) * ( dix2(i) * dku(i) - dkx(i) * diu2(i) )
      dwz(i)  = qq(i) * ( dix2(i) * dkw(i) - dkx(i) * diw2(i) )
      dtz(i)  = qq(i) * ( dix2(i) * dkt(i) - dkx(i) * dit2(i) )
   53 continue
      do 55 i=2,il
      qma(i) = -ed2re * (qmu(i,k) + qmu(i,k+1))
      txx(i) = z066 * qma(i) * (2.*dux(i)-dwz(i))
      tzz(i) = z066 * qma(i) * (2.*dwz(i)-dux(i))
      txz(i) =        qma(i) * (duz(i)+dwx(i))
      ua(i)  = 0.5 * (u(i,k+1) + u(i,k) )
      wa(i)  = 0.5 * (w(i,k+1) + w(i,k) )
  55  continue
      do 56 i=2,il
      h2(i) = sx3(i,k) * txx(i) + sz3(i,k) * txz(i)
      h4(i) = sx3(i,k) * txz(i) + sz3(i,k) * tzz(i)
      h5(i) = ua(i) * ( txx(i)*sx3(i,k) + txz(i)*sz3(i,k) )
     &      + wa(i) * ( txz(i)*sx3(i,k) + tzz(i)*sz3(i,k) )
     &       + (qma(i) + vpr *(eps(i,k,lvl) + eps(i,k+1,lvl))) * edpe *
     &       ( dtx(i) * sx3(i,k) + dtz(i) * sz3(i,k) )
   56 continue
      do 60 i=2,il
      p2(i,k) = (p2(i,k) + h2(i))
      p4(i,k) = (p4(i,k) + h4(i))
      p5(i,k) = (p5(i,k) + h5(i))
   60 continue
   20 continue
      return
      end
C***
C***
C***
      subroutine wallx
      include 'param.h'
      include 'orga.h'
      include 'consti.h'
      include 'const.h'
      include 'meshc.h'
      include 'flow1.h'
      if(nson(nb).gt.0) then
      goto(10,20,50,60), lb
 10   continue
      do 11 k=lbeg,lend
      u(1,k)  = - u(2,k)
      w(1,k)  = - w(2,k)
      if(istw.ne.0) then
        t(1,k)  = 2.*tw - t(2,k)
      else
        t(1,k) = t(2,k)
      end if
      p(1,k)  =  p(2,k)
      r(1,k,lvl) = p(1,k)*gama2/t(1,k)
      ru(1,k,lvl) = -ru(2,k,lvl)
      rw(1,k,lvl) = -rw(2,k,lvl)
      re(1,k,lvl) =  re(2,k,lvl)
  11  continue
      return
 20   continue
      do 21 k=lbeg,lend
      u(ilp1,k)  = - u(il,k)
      w(ilp1,k)  = - w(il,k)
      if(istw.ne.0) then
        t(ilp1,k)  = 2.*tw - t(il,k)
      else
        t(ilp1,k) = t(il,k)
      end if
      p(ilp1,k)  =  p(il,k)
      r(ilp1,k,lvl) = p(ilp1,k)*gama2/t(ilp1,k)
      ru(ilp1,k,lvl) = -ru(il,k,lvl)
      rw(ilp1,k,lvl) = -rw(il,k,lvl)
      re(ilp1,k,lvl) =  re(il,k,lvl)
  21  continue
      return
 50   continue
      do 51 i=lbeg,lend
      u(i,1)  = - u(i,2)
      w(i,1)  = - w(i,2)
      if(istw.ne.0) then
        t(i,1)  = 2.*tw - t(i,2)
      else
        t(i,1) = t(i,2)
      end if
      p(i,1)  =  p(i,2)
      r(i,1,lvl) = p(i,1)*gama2/t(i,1)
      ru(i,1,lvl) = -ru(i,2,lvl)
      rw(i,1,lvl) = -rw(i,2,lvl)
      re(i,1,lvl) =  re(i,2,lvl)
  51  continue
      return
 60   continue
      do 61 i=lbeg,lend
      u(i,klp1)  = - u(i,kl)
      w(i,klp1)  = - w(i,kl)
      if(istw.ne.0) then
        t(i,klp1)  = 2.*tw - t(i,kl)
      else
        t(i,klp1) = t(i,kl)
      end if
      p(i,klp1)  =  p(i,kl)
      r(i,klp1,lvl) = p(i,klp1)*gama2/t(i,klp1)
      ru(i,klp1,lvl) = -ru(i,kl,lvl)
      rw(i,klp1,lvl) = -rw(i,kl,lvl)
      re(i,klp1,lvl) =  re(i,kl,lvl)
  61  continue
      return
          else
c
c euler wall bc
      goto(110,120,150,160), lb
 110  continue
      stop 'eulwall lb=1'
 120  continue
      stop 'eulwall lb=2'
 150  continue
       do 151 i=lbeg,lend
        h1=sqrt((sx1(i,2)+sx1(i-1,2))**2+(sz1(i,2)+sz1(i-1,2))**2)*.5
        h2=sqrt((sx1(i,3)+sx1(i-1,3))**2+(sz1(i,3)+sz1(i-1,3))**2)*.5
        h2 = ( h1 + h2 )
        u(i,1)  =  u(i,2) * (1.+h1/h2) -  u(i,3) * h1/h2
        w(i,1)  =  w(i,2) * (1.+h1/h2) -  w(i,3) * h1/h2
        ru(i,1,lvl) = ru(i,2,lvl) * (1.+h1/h2) - ru(i,3,lvl) * h1/h2
        rw(i,1,lvl) = rw(i,2,lvl) * (1.+h1/h2) - rw(i,3,lvl) * h1/h2
        fak1    =    (  u(i,1)*sx3(i,1) +  w(i,1)*sz3(i,1) )
     &            / ( sx3(i,1)*sx3(i,1) + sz3(i,1)*sz3(i,1) )
        fak2    =    ( ru(i,1,lvl)*sx3(i,1) + rw(i,1,lvl)*sz3(i,1) )
     &            / ( sx3(i,1)*sx3(i,1) + sz3(i,1)*sz3(i,1) )
       u(i,1)  = 2.*(  u(i,1) - fak1*sx3(i,1) ) -  u(i,2)
       w(i,1)  = 2.*(  w(i,1) - fak1*sz3(i,1) ) -  w(i,2)
       ru(i,1,lvl) = 2.*( ru(i,1,lvl) - fak2*sx3(i,1) ) - ru(i,2,lvl)
c*** Kruemmungsradius dp= rho* (v tang) **2 / rad
c*********
       rw(i,1,lvl) = 2.*( rw(i,1,lvl) - fak2*sz3(i,1) ) - rw(i,2,lvl)
       p(i,1)  = 2.*( p(i,2)*(1.+h1/h2)-p(i,3)*h1/h2 ) - p(i,2)
      t(i,1)  =  p(i,1)*gama2/r(i,1,lvl)
      rv2     =  rw(i,1,lvl)*w(i,1) + ru(i,1,lvl)*u(i,1)
      r(i,1,lvl) = ( rw(i,1,lvl)*rw(i,1,lvl)
     &             + ru(i,1,lvl)*ru(i,1,lvl) )/rv2
      re(i,1,lvl) = p(i,1)/gm1 + 0.5 * rv2
  151 continue
      return
 160  continue
      stop 'eulwall lb=4'
          endif
      return
      end
C***
C***
C***
      subroutine wolke(ntlast)
      include 'param.h'
      include 'consti.h'
      dimension tnt(1000),res(1000)
      character*1 nchar
      ymin   = 1.e50
      ymax   = 1.e-50
      iteil  = 20
      itt    = ntlast/1000 + 1
      if (itt.gt.iteil) iteil=itt
      teil   = float(iteil)
      rewind(idatc)
      ntl    = ntlast/iteil* iteil
      ire    = ntlast-ntl
      r      = 0.0
      nt     = 0
      i      = 0
      do 10 k=1,ntl, iteil
      a      = 0.0
      tn     = 0.0
      do 11 j=1,iteil
      read(idatc) nt,r
      tn     = tn+ float(nt)
   11 a=a+r
      i      = i+1
      res(i) = alog10(a/teil)
      tnt(i) = tn/ teil
      ymin   = amin1(ymin,res(i))
      ymax   = amax1(ymax,res(i))
   10 continue
      a      = r
      tn     = float(nt)
      do 12 j=1,ire
      read(idatc) nt,r
      tn     = tn+ float(nt)
   12 a=a+r
      teil   = ire+1
      i      = i+1
      res(i) = alog10(a/teil)
      tnt(i) = tn/teil
      ymin   = amin1(ymin,res(i))
      ymax   = amax1(ymax,res(i))
      ntlast = i
      call wolke1(tnt(1),tnt(ntlast),ymin,ymax)
      do 20 i=1,ntlast
      call wolke3(tnt(i),res(i))
   20 continue
      call wolke4(1)
      return
      end
C***
C***
C***
      subroutine wolken
      dimension out(5)
      character*1 kblank,kstern,nchar,map(101,51)
      entry wolke1 (x1,x2,y1,y2)
      kblank = ' '
      kstern = '*'
      epsr   = 1.0e-7
      eps100 = 1.0e-36
      do 30 k1=1,101
      do 30 k2=1,51
      map(k1,k2) = kblank
   30 continue
      xu  = x1
      xo  = x2
      yu  = y1
      yo  = y2
      xu1 = xu+1.e-20
      yu1 = yu+1.e-20
      if (abs((xo-xu)/xu1).lt.epsr) write (6,200) xu,xo,epsr
200   format (' * * * warning * * * : the relative difference between',g
     &13.7,' and ',g12.7,' is less than ',g12.7)
      if (abs((yo-yu)/yu1).lt.epsr) write (6,200) yu,yo,epsr
      if (abs(xo-xu).lt.eps100) write (6,201) xu,xo,eps100
201   format (' * * * warning * * * : the absolute difference between',g
     &13.7,' and ',g12.7,' is less than ',g12.7)
      if (abs(yo-yu).lt.eps100) write (6,201) yu,yo,eps100
      return
      entry wolke2 (nchar)
      kstern = nchar
      return
      entry wolke3 (xin,yin)
      x  = xin
      y  = yin
      lx = int((x-xu)/(xo-xu)*100.0+1.5)
      ly = int((y-yu)/(yo-yu)*50.0+1.5)
      if (lx.ge.1.and.lx.le.101.and.ly.ge.1.and.ly.le.51) goto 1
      write (6,202) xin,yin
  202 format (1x,'der punkt mit den koordinatenwerten ',g12.7,' und ',g1
     &2.7,' liegt ausserhalb des zeichenbereichs')
      return
    1 map(lx,ly) = kstern
      return
      entry wolke4 (i)
      k = i+1
      write (6,203)
  203 format (1h1)
      goto (2,3), k
    2 write (6,204)
  204 format (20x,103(1h-))
      do 40 m1=1,51
      m2 = 52-m1
      write (6,205) (map(mm,m2),mm=1,101)
  205 format (20x,1hi,101a1,1hi)
   40 continue
      write (6,204)
      return
    3 write (6,206)
  206 format (20x,2hi+,4(24(1h-),1h+),1hi)
      do 50 m1=1,51
      m2 = 52-m1
      if (mod(m2,10).eq.1) goto 4
      write (6,205) (map(mm,m2),mm=1,101)
      goto 50
    4 m3 = m2-1
      sch = m3 / 50.0 * yo + ( 1.0 - m3 / 50.0 ) * yu
      write (6,207) sch,(map(mm,m2),mm=1,101)
  207 format (8x,f12.5,1h+,101a1,1h+)
   50 continue
      write (6,206)
      do 60 kk=1,5
      z1      = (5.0-kk)/4.0
      z2      = 1.0-z1
      out(kk) = z1*xu+z2*xo
   60 continue
      write (6,208) (out(kk),kk=1,5)
  208 format (14x,4(g12.5,13x),g12.5)
      return
      end
