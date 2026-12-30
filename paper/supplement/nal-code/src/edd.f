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
        epso = epso1/(1.+5.5*(0.3*abn1(k)/zmax)**6)*r(i,k,lvl)
        kcross = k
        if (eps(i,k,lvl).ge.epso) goto 145
  150     continue
  145   continue
        do 155 k = kcross,kl
        eps(i,k,lvl) = epso1/(1.+5.5*(0.30*abn1(k)/zmax)**6)*r(i,k,lvl)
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
        else
         stop 234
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
