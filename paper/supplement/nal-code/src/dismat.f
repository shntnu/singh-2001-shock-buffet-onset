      subroutine diss2m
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
