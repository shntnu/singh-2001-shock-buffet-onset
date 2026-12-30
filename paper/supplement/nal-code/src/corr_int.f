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
