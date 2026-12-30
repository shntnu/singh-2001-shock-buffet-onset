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
      DO 100 II = 2,IL
      i=ii
      if (ii.le.ilp1/2) i=ilp1/2+2-ii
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
c       EPS(I,K,lvl) = MIN(EPS(I,K),3000.)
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
        ELSE
C
         STOP 234
C
        ENDIF
       ENDIF
 200   CONTINUE
C
C**   EDDY-VISCOSITY DETERMINATION COMPLETED
C
      RETURN
      END
