C***
      subroutine diss_cusp
c
c      based on Jameson's CUSP formulatin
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
c +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        beta  = 2.0
        power = 1.5
        q     = 3.0
        alpha = 0.625
        if (wmach.gt.5.0) alpha=1.0
	epsil = pout                    !(pout is unused variable)
        a0    = 0.25
        a2    = 1.5 - 2. * a0
        a4    = a0 - 0.5
c +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c Test
c      zkap2 = 0.25
      zkap2 = e22
c  --------------------------------- zkap4 changed approp. for mg.
c     if (nvcycl.eq.0) zkap4 = 1./128.
c     if (nvcycl.gt.0.and.nvcycl.le.10) zkap4=1./32.
c     if (nvcycl.gt.10) zkap4=1./64.
c     if (nvcycl.gt.40) zkap4=1./64.
      zkap4=1./e44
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
c ------------------------ JST, suppressed -----------------------------
c     zaez(i)  = abs ( p(i,3) - 2. * p(i,2) + p(i,1) ) /
c    &         ( abs ( p(i,3) ) + 2. * abs ( p(i,2) ) + abs ( p(i,1) ) )
c-----------------------------------------------------------------------

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
        top     = p(i,3) - 2. * p(i,2) + p(i,1)
        bot1    = abs(p(i,3)-p(i,2))+abs(p(i,2)-p(i,1))
        dif     = abs(zc(i,3)-zc(i,2))
        bot2    = epsil*(dif)**power
c       bot2    = epsil*(zc(i,2)-zc(i,1))**power
        grad    = top/(amax1(bot1,bot2,1.e-20))
        zaez(i) = (abs(grad))**q
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++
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
c ------------------------ JST, suppressed -----------------------------
c      zaex    = abs ( p(3,k) - 2. * p(2,k) + p(1,k) ) /
c     &        ( abs ( p(3,k) ) + 2. * abs ( p(2,k) ) + abs ( p(1,k) ) )

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
        top   = p(3,k) - 2. * p(2,k) + p(1,k)
        bot1  = abs(p(3,k)-p(2,k))+abs(p(2,k)-p(1,k))
        dif   = abs(xc(3,k)-xc(2,k))
        bot2  = epsil*(dif)**power
c       bot2  = epsil*(xc(2,k)-xc(1,k))**power
        grad  = top/(amax1(bot1,bot2,1.e-20))
        zaex  = (abs(grad))**q
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++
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
c ------------------------ JST, suppressed -----------------------------
c     zaexp     = abs ( p(i+2,k) - 2. * p(i+1,k) + p(i,k) ) /
c    &          ( abs (p(i+2,k)) + 2. * abs (p(i+1,k)) + abs (p(i,k)) )
c     e2(i)     = zkap2 * amax1( zaex,zaexp )
c     e4(i)     =         amax1( 0.0,(zkap4-e2(i)) )

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
      top   = p(i+2,k) - 2. * p(i+1,k) + p(i,k)
      bot1  = abs(p(i+2,k)-p(i+1,k))+abs(p(i+1,k)-p(i,k))
      dif   = abs(xc(i+2,k)-xc(i+1,k))
      bot2  = epsil*(dif)**power
c     bot2  = epsil*(xc(i+1,k)-xc(i  ,k))**power
      grad  = top/(amax1(bot1,bot2,1.e-20))
      zaexp = (abs(grad))**q
      rik   = amax1( zaex,zaexp)
      e2(i) = alpha*rik
      e4(i) = amax1( 0.0, 1.0-beta*rik )
c ++++++++++++++++++++++++++ ok ++++++++++++++++++++++++++++++++++++++++

       volm = ewi(i,k)
       volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
       volm=volm*(1.+(volm1/volm)**sigma)
c      dxr(i)  = volm * ( e2(i) * (  r(i+1,k,lvl) -   r(i ,k,lvl) )
c     &                 - e4(i) * (  r(i+2,k,lvl) - 3. * r(i+1,k,lvl)
c     &                       + 3. * r(i ,k,lvl) -    r(i-1,k,lvl) ) )

      ci      = sqrt (gamma*p(i,k)/r(i,k,lvl))
      cip1    = sqrt (gamma*p(i+1,k)/r(i+1,k,lvl))
      cface   = 0.5*(ci+cip1)
      em      = (u(i,k)*u(i,k)+w(i,k)*w(i,k))/ci
      if (abs(em).le.1.0) then
         fc   = a0 + a2 * em*em + a4 * em*em*em*em
         fp   = 0.5 * em * (3. - em*em)
      else
         fc   = abs(em)
         fp   = abs(em)/em
      endif
      dxr(i)  = e2(i) *  fc*cface*( r (i+1,k,lvl) -      r(i ,k,lvl)) 
     &                  - e4(i) * ( r (i+2,k,lvl) - 3. * r(i+1,k,lvl)
     &                       + 3. * r (i  ,k,lvl) -      r(i-1,k,lvl))
      dxru(i) = e2(i) * (fc*cface*( ru(i+1,k,lvl) -      ru(i ,k,lvl))
     &                     + fp * ( p (i+1,k)     -      p(i,k)))
     &                  - e4(i) * ( ru(i+2,k,lvl) - 3. * ru(i+1,k,lvl)
     &                       + 3. * ru(i  ,k,lvl) -      ru(i-1,k,lvl))
      dxrw(i) = e2(i) *  fc*cface*( rw(i+1,k,lvl) -      rw(i ,k,lvl) )
     &                  - e4(i) * ( rw(i+2,k,lvl) - 3. * rw(i+1,k,lvl)
     &                       + 3. * rw(i  ,k,lvl) -      rw(i-1,k,lvl))
      dxre(i) = e2(i) *  fc*cface*( re(i+1,k,lvl) -      re(i,k,lvl) )
     &                  - e4(i) * ( re(i+2,k,lvl) - 3. * re(i+1,k,lvl)
     &                       + 3. * re(i  ,k,lvl) -      re(i-1,k,lvl))
      zaex    = zaexp
	dxr (i) = volm*dxr (i)
	dxru(i) = volm*dxru(i)
	dxrw(i) = volm*dxrw(i)
	dxre(i) = volm*dxre(i)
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
c ---------------------- JST, suppressed --------------------------------
c     zaexp    = abs ( 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)
c    &                     -p(il-2,k) ) /
c    &               ( 2. * abs ( p(ilp1,k) ) + 5. * abs ( p(il,k)   )
c    &               + 4. * abs ( p(il-1,k) ) +      abs ( p(il-2,k) ) )
c     e2(il)   = zkap2 * amax1( zaex,zaexp )
c     e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
       top   = 2. * p(ilp1,k) - 5. * p(il,k) + 4. * p(il-1,k)-p(il-2,k)
       bot1  = abs(2.*p(ilp1,k)-2.5*p(il,k)-0.5*p(il-2,k))+
     &         abs(2.5*p(il,k)+0.5*p(il-2,k)-4.*p(il-1,k))
       dif   = abs(xc(ilp1,k)-xc(il,k))
       bot2  = epsil*(dif)**power
c      bot2  = epsil*(xc(il,k)-xc(il-1,k))**power
       grad  = top/(amax1(bot1,bot2,1.e-20))
       zaexp = (abs(grad))**q
       rik   = amax1( zaex,zaexp)
       e2(i) = alpha*rik
       e4(i) = amax1( 0.0, 1.0-beta*rik )
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++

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
c ------------------------- JST, suppressed ----------------------------
c     zaezp(i)= abs ( p(i,k+2) - 2. * p(i,k+1) + p(i,k) ) /
c    &        ( abs (p(i,k+2)) + 2. * abs(p(i,k+1)) + abs(p(i,k)) )
c     e2(i)   = zkap2 * amax1( zaez(i),zaezp(i) )
c     e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
      
      top   = p(i,k+2) - 2. * p(i,k+1) + p(i,k)
      bot1  = abs(p(i,k+2)-p(i,k+1))+abs(p(i,k+1)-p(i,k))
      dif   = abs(zc(i,k+2)-zc(i,k+1))
      bot2  = epsil*(dif)**power
c     bot2  = epsil*(zc(i,k+1)-zc(i,k  ))**power
      grad  = top/(amax1(bot1,bot2,1.e-20))
      zaezp(i) = (abs(grad))**q
      rik   = amax1( zaez(i),zaezp(i))
      e2(i) = alpha*rik
      e4(i) = amax1( 0.0, 1.0-beta*rik )
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++

      volm = ewk(i,k)
c wrong      volm1 =0.25*(ewi(i,k)+ewi(i+1,k)+ewi(i,k-1)+ewi(i+1,k-1))
      volm1 =0.25*(ewi(i,k)+ewi(i-1,k)+ewi(i,k+1)+ewi(i-1,k+1))
      volm=volm*(1.+(volm1/volm)**sigma)

      ck      = sqrt (gamma*p(i,k)/r(i,k,lvl))
      ckp1    = sqrt (gamma*p(i,k+1)/r(i,k+1,lvl))
      cface   = 0.5*(ck+ckp1)
      em      = (u(i,k)*u(i,k)+w(i,k)*w(i,k))/ck
      if (abs(em).le.1.0) then
         fc   = a0 + a2 * em*em + a4 * em*em*em*em
         fp   = 0.5 * em * (3. - em*em)
      else
         fc   = abs(em)
         fp   = abs(em)/em
      endif
      dzr(i)  = e2(i) *  fc*cface*( r (i,k+1,lvl) -      r(i,k,lvl ))
     &                  - e4(i) * ( r (i,k+2,lvl) - 3. * r(i,k+1,lvl)
     &                      + 3. *  r (i,k  ,lvl) -      r(i,k-1,lvl))
      dzru(i) = e2(i) *  fc*cface*( ru(i,k+1,lvl) -      ru(i,k ,lvl))
     &                  - e4(i) * ( ru(i,k+2,lvl) - 3. * ru(i,k+1,lvl)
     &                      + 3. *  ru(i,k  ,lvl) -      ru(i,k-1,lvl))
      dzrw(i) = e2(i) * (fc*cface*( rw(i,k+1,lvl) -      rw(i,k ,lvl))
     &                     + fp * ( p (i,k+1    ) -      p(i,k)))
     &                  - e4(i) * ( rw(i,k+2,lvl) - 3. * rw(i,k+1,lvl)
     &                      + 3.*   rw(i,k  ,lvl) -      rw(i,k-1,lvl))
      dzre(i) = e2(i) *  fc*cface*( re(i,k+1,lvl) -      re(i,k ,lvl) )
     &                  - e4(i) * ( re(i,k+2,lvl) - 3. * re(i,k+1,lvl)
     &                      + 3. *  re(i,k,lvl  ) -      re(i,k-1,lvl))
      zaez(i)   = zaezp(i)
	dzr (i) = volm*dzr (i)
	dzru(i) = volm*dzru(i)
	dzrw(i) = volm*dzrw(i)
	dzre(i) = volm*dzre(i)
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
c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
      top   = p(3,kl) - 2. * p(2,kl) + p(1,kl)
      bot1  = abs(p(3,kl)-p(2,kl))+abs(p(2,kl)-p(1,kl))
      dif   = abs(xc(3,kl)-xc(2,kl))
      bot2  = epsil*(dif)**power
c     bot2  = epsil*(xc(2,kl)-xc(1,kl))**power
      grad  = top/(amax1(bot1,bot2,1.e-20))
      zaex    = (abs(grad))**q
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++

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
c --------------------- JST, suppressed --------------------------------
c     zaexp   = abs ( p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl) ) /
c    &        ( abs(p(i+2,kl)) + 2. * abs(p(i+1,kl)) + abs(p(i,kl)) )
c     e2(i)   = zkap2 * amax1( zaex,zaexp )
c     e4(i)   =         amax1( 0.0,(zkap4-e2(i)) )
c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
      top   = p(i+2,kl) - 2. * p(i+1,kl) + p(i,kl)
      bot1  = abs(p(i+2,kl)-p(i+1,kl))+abs(p(i+1,kl)-p(i,kl))
      bot2  = abs(xc(i+1,kl)-xc(i,kl))
      bot2  = epsil*(dif)**power
      grad  = top/(amax1(bot1,bot2,1.e-20))
      zaexp = (abs(grad))**q
      rik   = amax1( zaex,zaexp)
      e2(i) = alpha*rik
      e4(i) = amax1( 0.0, 1.0-beta*rik )
c ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      volm= ewi(i,kl)
c wrong      volm1 =0.25*(ewk(i,k)+ewk(i+1,k)+ewk(i,k-1)+ewk(i+1,k-1))
      volm1 =0.25*(ewk(i,kl)+ewk(i+1,kl)+ewk(i,kl-1)+ewk(i+1,kl-1))
      volm=volm*(1.+(volm1/volm)**sigma)
      ci      = sqrt (gamma*p(i,k)/r(i,k,lvl))
      cip1    = sqrt (gamma*p(i+1,k)/r(i+1,k,lvl))
      cface   = 0.5*(ci+cip1)
      em      = (u(i,k)*u(i,k)+w(i,k)*w(i,k))/ci
      if (abs(em).le.1.0) then
         fc   = a0 + a2 * em*em + a4 * em*em*em*em
         fp   = 0.5 * em * (3. - em*em)
      else
         fc   = abs(em)
         fp   = abs(em)/em
      endif
      dxr(i)  = e2(i) *  fc*cface*(r (i+1,kl,lvl)  -     r(i ,kl,lvl))
     &                  - e4(i) * (r (i+2,kl,lvl)  - 3.* r(i+1,kl,lvl)
     &                      + 3. * r (i  ,kl,lvl)  -     r(i-1,kl,lvl))
      dxru(i) = e2(i) * (fc*cface*(ru(i+1,kl,lvl)  -     ru(i ,kl,lvl))
     &                     + fp * (p (i+1,k)       -     p(i,k)))
     &                  - e4(i) * (ru(i+2,kl,lvl)  - 3.* ru(i+1,kl,lvl)
     &                      + 3. * ru(i  ,kl,lvl)  -     ru(i-1,kl,lvl))
      dxrw(i) = e2(i) *  fc*cface*(rw(i+1,kl,lvl)  -     rw(i ,kl,lvl))
     &                  - e4(i) * (rw(i+2,kl,lvl)  - 3.* rw(i+1,kl,lvl)
     &                      + 3. * rw(i  ,kl,lvl)  -     rw(i-1,kl,lvl))
      dxre(i) = e2(i) *  fc*cface*(re(i+1,kl,lvl)  -     re(i ,kl,lvl))
     &                  - e4(i) * (re(i+2,kl,lvl)  - 3.* re(i+1,kl,lvl)
     &                      + 3. * re(i  ,kl,lvl)  -     re(i-1,kl,lvl))
      zaex    = zaexp
	dxr (i) = volm*dxr (i)
	dxru(i) = volm*dxru(i)
	dxrw(i) = volm*dxrw(i)
	dxre(i) = volm*dxre(i)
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
c --------------------- JST, suppressed --------------------------------
c     zaexp    = abs ( 2. * p(ilp1,kl) - 5. * p(il,kl) + 4. * p(il-1,kl)
c    &                    - p(il-2,kl) ) /
c    &           ( 2. * abs(p(ilp1,kl)) + 5. * abs(p(il  ,kl) )
c    &           + 4. * abs(p(il-1,kl)) +      abs(p(il-2,kl) ) )
c     e2(il)   = zkap2 * amax1( zaex,zaexp )
c     e4(il)   =         amax1( 0.0,(zkap4-e2(il)) )

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
       top   = 2.*p(ilp1,kl) - 5.*p(il,kl) + 4.* p(il-1,kl)-p(il-2,kl)
       bot1  = abs(2.*p(ilp1,kl)-2.5*p(il,kl)-0.5*p(il-2,kl))+
     &         abs(2.5*p(il,kl)+0.5*p(il-2,kl)-4.*p(il-1,kl))
       dif   = abs(xc(ilp1,kl)-xc(il,kl))
       bot2  = epsil*(dif)**power
c      bot2  = epsil*(xc(il,kl)-xc(il-1,kl))**power
       grad  = top/(amax1(bot1,bot2,1.e-20))
      zaexp  = (abs(grad))**q
      rik    = amax1( zaex,zaexp)
      e2(i)  = alpha*rik
      e4(i)  = amax1( 0.0, 1.0-beta*rik )
c +++++++++++++++++++++++++++ ok +++++++++++++++++++++++++++++++++++++++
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
c ---------------------- JST, suppressed -------------------------------
c     zaezp(i) = abs ( 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)
c    &                    - p(i,kl-2) ) /
c    &           ( 2. * abs(p(i,klp1)) + 5. * abs(p(i,kl  ) )
c    &           + 4. * abs(p(i,kl-1)) +      abs(p(i,kl-2) ) )
c     e2(i)    = zkap2 * amax1( zaez(i),zaezp(i) )
c     e4(i)    =         amax1( 0.0,(zkap4-e2(i)) )

c ++++++++++++++++++++++++++ new +++++++++++++++++++++++++++++++++++++++
      top    = 2. * p(i,klp1) - 5. * p(i,kl) + 4. * p(i,kl-1)-p(i,kl-2)
      bot1   = abs(2.*p(i,klp1)-2.5*p(i,kl)-0.5*p(i,kl-2))+
     &         abs(2.5*p(i,kl)+0.5*p(i,kl-2)-4.*p(i,kl-1))
      dif    = abs(zc(i,klp1)-zc(i,kl))
      bot2   = epsil*(dif)**power
      grad   = top/(amax1(bot1,bot2,1.e-20))
      zaezp(i) = (abs(grad))**q
      rik    = amax1( zaez(i),zaezp(i))
      e2(i)  = alpha*rik
      e4(i)  = amax1( 0.0, 1.0-beta*rik )
c ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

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
	p1minold=1.e+20
	p1maxold=1.e-20
	do 100 k=2,kl
	do 100 i=2,il
	p1min=amin1(p1(i,k),p1minold)
	p1max=amax1(p1(i,k),plmaxold)
	if (p1min.lt.p1minold) then
	   p1minold=p1min
	   imin1=i
	   kmin1=k
	endif
	if (p1max.lt.p1maxold) then
	   p1maxold=p1max
	   imax1=i
	   kmax1=k
	endif
100	continue
	write (6,*) 'minimun', i,k,p1min
	write (6,*) 'maximun', i,k,p1max
      end
