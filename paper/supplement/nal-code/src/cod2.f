c***
c***
c***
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
     *               4.*p(il-1,k)-p(il-2,k)))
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
     *               4.*p(il-1,kl)-p(il-2,kl)))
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
     *               4.*p(i,kl-1)-p(i,kl-2)))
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
