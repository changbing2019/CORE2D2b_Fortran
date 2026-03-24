      subroutine dh(nodex)
c *****************************************************************************
c     SUBROUTINE DH: This calculates the activity coefficients of aqueous  
c     species, according to an extended Debye-Hückel formulation.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : NODEX
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      common/dhpara/alt(5),aht(5),blt(5),bht(5),dlt(5),dht(5),cco2(5)
      common/debye/a,b,bdot,str

      real*8 xx, xxp1, sgx, sga, acth2o, amolh2o, gamh2o,       ! JDM, 16/1/98
     1       acth2olog, amolh2olog, gamh2olog                   ! JDM, 16/1/98

      data amwh2o/18.0152/                                      ! JDM, 16/1/98. The molecular weight of H2O
c
c     Definition of the function used to calculate the A, B, and B-dot parameters of the D-H equation
c
      func(a1,a2,a3,a4,a5,y) = a1+(a2+(a3+(a4+a5*y)*y)*y)*y   !rj m03/09/97 a6=a5
 
      sum=0.0
c
c     Calculation of the ionic strength
c        
      do 200 i=1,npri+naqx
        if(i .eq. ne .or. i .eq. nw) goto 200
c        if (i .le. npri) then                               !jdm 5/5/98  In case of exchange reactions
c          do jj=1,len(trim(napri(i)))-1                     !jdm 5/5/98  they are not allowed to
c            if (napri(i)(jj:jj+1) .eq. 'xx') goto 200       !jdm 5/5/98  contribute to the ionic
c          enddo                                             !jdm 5/5/98  strength. 'xx' is a substring
c        else                                                !jdm 5/5/98  to identify any exchange species
c          do jj=1,len(trim(naaqx(i)))-1                     !jdm 5/5/98
c            if (naaqx(i-npri)(jj:jj+1) .eq. 'xx') goto 200  !jdm 5/5/98
c          enddo                                             !jdm 5/5/98
c        endif                                               !jdm 5/5/98
        sum=sum+z(i)*z(i)*ct(i)
200   continue

      str=0.5*sum

      if (nodex .eq. 0) then
        vecstr(1)=str            !jdm 6/4/98  This vector holds the ionic strength for each node
      else
        vecstr(nodex)=str
      endif

      if(str .lt. 0.0d0) then
        write(6,*) 'Node number ==========> ', nodex
	  write(6,*) 'Iteration over chem. => ', iterch
	  write(6,*) 'Iteration over trans.=> ', itertr
        write(6,*) 'Subroutine DH: str ==> ',str      !jdm 23/3/99
        do jj=1, npri
	    write(6,*) napri(jj), ct(jj)
        enddo
	  write(6,*)
      endif
      relstr=dsqrt(str)

c
c     The total solute in solution (for osmotic coef. of water)
c 
      sum=0.0

      do 220 i=1,npri+naqx
        if(i .eq. nw .or. i .eq. ne .or. i .eq. nd) goto 220
c        if (i .le. npri) then                                 !jdm 5/5/98 To avoid problems with
c          do jj=1,len(trim(napri(i)))-1                       !jdm 5/5/98 water activity, in the total
c            if (napri(i)(jj:jj+1) .eq. 'xx') goto 220         !jdm 5/5/98 ion concentration exchange
c          enddo                                               !jdm 5/5/98 species are not taken
c        else                                                  !jdm 5/5/98 into account. 'xx' is a substring
c          do jj=1,len(trim(naaqx(i)))-1                       !jdm 5/5/98 to identify any exchange species
c            if (naaqx(i-npri)(jj:jj+1) .eq. 'xx') goto 220    !jdm 5/5/98
c          enddo                                               !jdm 5/5/98
c        endif                                                 !jdm 5/5/98
        sum=sum+ct(i)
220   continue

      tots=sum
c
c     Calculation of the A, B and B-dot parameters of the D-H equation
c
      if (tc2 .le. 100.0d0) then
        a    = func(alt(1),alt(2),alt(3),alt(4),alt(5),tc2)
        b    = func(blt(1),blt(2),blt(3),blt(4),blt(5),tc2)
        bdot = func(dlt(1),dlt(2),dlt(3),dlt(4),dlt(5),tc2)
      else
        a    = func(aht(1),aht(2),aht(3),aht(4),aht(5),tc2)
        b    = func(bht(1),bht(2),bht(3),bht(4),bht(5),tc2)
        bdot = func(dht(1),dht(2),dht(3),dht(4),dht(5),tc2)
      endif
c
c     Activity coeficients: D-H bdot equation 
c
      do 400 i=1,npri+naqx
        gam=0.0d0
        if(i.eq.ne .or. i.eq.nw .or. i.eq.nd .or. i.eq.no2) goto 400
c        if (i .gt. npri) then                                 !jdm 5/5/98   For exchange species other
c          do jj=1,len(trim(naaqx(i)))-1                       !jdm 5/5/98   than the exchanger itself
c            if (naaqx(i-npri)(jj:jj+1) .eq. 'xx') then        !jdm 5/5/98   their activity coefficients
c              gamt(i)=1.0d0                                   !jdm 5/5/98   are set to one
c              goto 400                                        !jdm 5/5/98   'xx' is a substring to identify
c            endif                                             !jdm 5/5/98   any exchange species
c          enddo
c        endif
        gam=1.0+b*a0(i)*relstr
        gam=-a*z(i)*z(i)*relstr/gam
        gam=gam+bdot*str
        gamt(i)=10.0d0**gam
400   continue
c
c     Activity coefficient for co2(aq). After Drummond, 1981
c
c      tk=tc2+273.15
c     gamtco2=10.**( ( (cco2(1) + cco2(2)*tk + (cco2(3)/tk))*str)
c    1           - (cco2(4) + cco2(5)*tk) * (str/(1.+str)))
c
c     Activity coeficient for water: garrels and christ (1965)
c
         gamt(nw)= 1.0-0.018*tots
c        if (gamt(nw) .le. 0.0d0) gamt(nw)=1.0d0
c-------------------------------------------------------------------------
c       Activity coefficient of water. According to EQ3/6, pp. 38-42
c
c       str       :  ionic strength
c       relstr    :  square root of ionic strength
c       a         :  Debye-Hückel A parameter
c       b         :  Debye-Hückel B parameter
c       bdot      :  Debye-Hückel B-dot parameter
c       a0        :  Hard-core ionic radii of H2O
c       tots      :  Stoichiometric sum of solute molalities
c       acth2olog :  Log10 activity of water
c       acth2o    :  Activity of water
c       amolh2olog:  Log10 mole fraction of water
c       amolh2o   :  Mole fraction of water
c       gamh2o    :  Activity coefficient of water. If this option used, it must be changed to gamt(wt)
c       amwh2o    :  Molecular weight of water

c-------------------------------------------------------------------------
      xx = 4.0*b*relstr
      xxp1 = 1. + xx
      sgx = (3./(xx**3))*( xxp1 - (1./xxp1) - 2.*log(xxp1) )
      sga = tots/dlog(10.0d0)
      acth2olog = ( -sga + 2.*a*(str**1.5)*sgx/3. - bdot*str*str )/
     1         (1000./amwh2o)
      acth2o = 10.**(acth2olog)
      amolh2o = ( (1000./amwh2o) / ( ( 1000./amwh2o) + tots ) )
      amolh2olog = dlog10(amolh2o)
      gamh2o = acth2o/amolh2o
      gamh2olog = acth2olog - amolh2olog
c
c       activity coeficient for the electron
c

c      do 100 i=1,npri+naqx             !temporary assumption	 2002/09/13
c        gamt(i)=1.0d0
c100   continue



      if (ne .ne. 0) then               !JDM 2/1/98
        gamt(ne)=1.0d0
      endif                             !JDM 2/1/98

      if (no2 .ne. 0) then              !JDM 14/11/98
        gamt(no2)=1.0d0                 !JDM 14/11/98
      endif                             !JDM 14/11/98

      if (nxx .ne. 0) then
        gamt(nxx)=1.0d0
      endif
c
c       activity coeficient for the primary adsorbed species
c
      if (nd .ne. 0) then               !JDM 2/1/98
        gamt(nd)=1.0d0
      endif                             !JDM 2/1/98

      if (nodex .ne. 0) then
        do 500, i=1, NPRI+NAQX
          gamtx (i,nodex) = gamt(i)
  500   enddo
      else
        do 501, i=1, NPRI+NAQX
          gamtx (i,1) = gamt(i)
  501   enddo
      endif
c
c     Split the activity coef. into primary and complexes
c
      do i=1,npri
        gamp(i)=gamt(nbp(i))
      enddo
      do j=1,naqx
        gams(j)=gamt(nbs(j))
      enddo

      return
      end


      subroutine cs_cp
c *****************************************************************************
c     SUBROUTINE CS_CP: This subroutine calculates the concentration of secondary
c    species as a function of primary species.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
c                          ---rj
C        COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
C     1                 IWCOM(30),IWMIN(20),NWTS,NWTT,
C     2                 INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
C        common/iter/it
c                          ---rj

c
c       calculation of the conc. of aqueous complexes
c
      do 200 j=1,naqx
	  if(gams(j) .le. 0.0d0) write(6,105) naaqx(j)
        cs(j)=-dlog(gams(j))-eks(j)
        do 100 i=1,npri
	    if (cp(i) .le. 0.0d0) write (6,107) napri(i)
          if (gamp(i) .le. 0.0d0) write (6,108) napri(i)
          cs(j)=cs(j)+stqs(j,i)*(dlog(cp(i))+dlog(gamp(i)))
100     continue
        cs(j)=exp(cs(j))
200   continue

105   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')
107   format(/2x,'Concentration of species ',a15,' is .le. than 0.
     1 CS_CP')
108   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')

c       the total amount of solute
c        do 400 i=1,npri
c           u2(i)=cp(i)
c           do 300 j=1,naqx
c              u2(i)=u2(i)+stqs(j,i)*cs(j)
c300        continue
c400     continue
c        u2(nw)=55.508+cp(nw)-1.0
c
c       assign the cs and cp to the ct values
c
      do i=1,npri
        ct(nbp(i))=cp(i)
      end do
      do j=1,naqx
        ct(nbs(j))=cs(j)
      end do
c
c       total solute in solution (u2 order is the same as in base 1)
c
      do i=1,npri
        u2(i)=ct(i)
        do j=1,naqx
            u2(i)=u2(i)+stqb(j,i,1)*ct(npri+j)
        enddo
      enddo
      
      if (nh .ne. 0) then
        ph2=-dlog10(gamt(nh))-dlog10(ct(nh))
      endif

      return
      end
c
c-----------------------------------------------------------------------------
c
      subroutine dcs_dcp
c *****************************************************************************
c     SUBROUTINE DCS_DCP: This subroutine calculates the derivative of secondary 
c     species concentration as a function of the change in primary species.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
      
c	dimension dct(maqt,mpri),dcp(mpri,mpri)                        !10/nov goto common zh
c
c
c     the derivative of composition of prim.sp. with regards to pri.sp.
c
      do i=1,npri
        do j=1,npri
          dcp(i,j)=0.0D0
          if (i .eq. j) dcp(i,j)=1.0d0
        end do
      end do
c
c       the derivative of composition of sec species with regards to pri. sp.
c
      do 200 j=1,naqx
        do 200 i=1,npri
          dcs(j,i)=cs(j)*stqs(j,i)/cp(i)-cs(j)*dgams(j,i)/gams(j)
          do 200 k=1,npri
             dcs(j,i)=dcs(j,i)+cs(j)*stqs(j,k)*dgamp(k,i)/gamp(k)
200   continue
c
c       the derivative of ct (order of base 1)
c
      do k=1,npri
        do i=1,npri
          dct(nbp(i),k)= dcp(i,k)
        end do
        do j=1,naqx
          dct(nbs(j),k)= dcs(j,k)
        end do
      end do
c
c       the derivative of total amount of solute with regards to prim. sp.
c       preserving the intial order of base 1
c
      do k=1,npri
        do i=1,npri
          du2(i,k)=dct(i,k)
          do j=1,naqx
            du2(i,k)=du2(i,k)+stqb(j,i,1)*dct(npri+j,k)
          end do
        end do
      end do

      return
      end


      subroutine ddh_dcp
c *****************************************************************************
c     SUBROUTINE DDH_DCP: This subroutine calculates the derivative of activity 
c     coefficients as a function of the change in primary species.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      common/debye/a,b,bdot,str

      dimension dstr(mpri)


      if(str .lt. 0.0d0) write(6,*) 'DDH_DCP: str= ',str      !jdm 23/3/99


      relstr=dsqrt(str)
c
c     The derivative of the ionic strenght with regards to primary species
c
      do 300 i=1,npri
        if (i .eq. ne .or. i .eq. nw) go to 300
        dstr(i)= 0.5*zp(i)*zp(i)
        do 200 j=1,naqx
          dstr(i)=dstr(i)+zs(j)*zs(j)*dcs(j,i)
200     continue
300   continue
c
c     The derivative of gamp with regards to primary species
c
      do 600 i=1,npri+naqx
        if(i .eq. nw .or. i .eq. ne .or. i .eq. nd) go to 500
c
c       debye-huckel bdot equation
c
        den = 1.0+b*a0(i)*relstr
        den = den*den*2.0*relstr
        dum = a*z(i)*z(i)/den+bdot

        dum=-dlog(10.0d0)*gamt(i)*dum                         !JDM change of 2.3026 by dlog(10.d0)
        do 340 j=1,npri
340       dgamt(i,j)=dum*dstr(j)
          go to 600
500     continue
c       derivative of the activity coeficient of water and electron
cc        do 550 j=1,npri
cc           dgamt(i,j)=0.0
cc           if (i .eq. nw) then
cc             do k=1,npri+naqx
cc               dgamt(i,j)=dgamt(i,j)-0.018*dcs(k,j)
cc             end do
cc           end if
cc550     continue
600   continue        
c
c     Split the derivatives into dev. of aq. species/primary sp.
c      
c      do i=1,npri+naqx      !temporary assumption 2002/09/13
c        do j=1,npri+naqx 
c        dgamt(i,j)=0.0D0
c        enddo
c      enddo

      do i=1,npri
        do j=1,npri
          dgamp(i,j)=dgamt(nbp(i),j)
        enddo
      enddo

      do i=1,naqx
        do j=1,npri
          dgams(i,j)=dgamt(nbs(i),j)
        enddo
      enddo

      return
      end


      subroutine cmq_cp(node)
c *****************************************************************************
c     SUBROUTINE CMQ_CP: This subroutine calculates gas and mineral saturation
c     indices.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : NODE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      real*8 paig(ngas)
c
c     Ion activity product and saturation index: minerals
c
      do 200 m=1,nmin
        paim=0.0d0
        do 100 i=1,npri
	    if (cp(i) .le. 0.0d0) write (6,107) napri(i)
          if (gamp(i) .le. 0.0d0) write (6,108) napri(i)
          paim=paim+stqm(m,i)*(dlog(cp(i))+dlog(gamp(i)))
100     continue
        si2(m) = paim - ekm(m)
        si2(m) = exp( si2(m) )
        if (node .gt. 0) then                                        !jdm 13/4/98
          if (si2(m) .le. 0.0d0) write(6,780) namin(m),node          !jdm 17/6/99
          si2bis(m,node)  = dlog10(si2(m))                           !jdm 13/4/98
c         affinity(m,node)= dlog(si2(m))*rgas*(t0(node)+273.15)      !jdm 13/4/98
        endif                                                        !jdm 13/4/98
200   continue
107   format(/2x,'Concentration of species ',a15,' is .le. than 0.
     1 CMQ_CP')
108   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CMQ_CP')
780   format(/2X,'IAP/K of ',a15,' is less or equal to 0 in node ',
     1        i5,'. CMQ_CP')

c
c       Ion activity product: gases (cgnod= partial pressure)
c
      do j=1,ngas
          paig(j)=0.0d0
          do i=1,npri
	      if (cp(i) .le. 0.0d0) write (6,107) napri(i)
            if (gamp(i) .le. 0.0d0) write (6,108) napri(i)
            paig(j)=paig(j)+stqg(j,i)*(dlog(cp(i))+dlog(gamp(i)))
          enddo
          if (cgnod(node,j) .le. 0.0d0) then                     !jdm 12/9/98
c            sig2(j)=paig(j)-ekg(j)                              !jdm 12/9/98
            sig2(j)=0.0d0                              !jdm 12/9/98
            sig2(j)=exp(sig2(j))
          else
	      if(cgnod(node,j) .le. 0.0d0) write(6,109) nagas(j),node
            sig2(j)=paig(j)-dlog(cgnod(node,j))-ekg(j)
            sig2(j)=exp(sig2(j))
          endif
          cgnodbis(j,node)=exp(paig(j)-ekg(j))                   !jdm 17/6/98
      enddo
109   format(/2x,'Gas pressure of ',a15,' is .le. than 0. at node ',i5,
     1           '. CMQ_CP')

      return
      end


      subroutine dcmq_dcp(node)
c *****************************************************************************
c     SUBROUTINE DCMQ_DCP: This subroutine calculates the derivative of gas and
c     mineral saturation indices as a function of the change in primary species.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : NODE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
c
c       derivative of saturation index with regards to comp. of prim. sp.
c
      do 400 m=1,nmin
        do 400 i=1,npri
          dsi2(m,i)=si2(m)*stqm(m,i)/cp(i)
          do 400 k=1,npri
            dsi2(m,i)=dsi2(m,i)+si2(m)*stqm(m,k)*dgamp(k,i)/gamp(k)
400   continue
c
c     derivative for gases
c
      do j=1,ngas
        do i=1,npri
          dsig2(j,i)=sig2(j)*stqg(j,i)/cp(i)
          do k=1,npri
            dsig2(j,i)=dsig2(j,i)+sig2(j)*stqg(j,k)*dgamp(k,i)/gamp(k)
          enddo
        enddo
      enddo

      return
      end

c                                                                                                                                                                 
c----------cinetica(m12/04/1999 zhang)---------------------------------------------                                                                               
c                                                                                                                                                                 
        subroutine cmk_cp(dt,pold,inod)                                                                                                                           
c *****************************************************************************
c     SUBROUTINE cmk_cp: This subroutine calculates the dissolution/precipitation reacion rate
c
c     Written by   : 
c     Programmed by: 
c     Date         :
c     Modified   by: G.Zhang
c     Arguments    : dt,pold,inod
c     References   : C.Ayora
c     Comments     : 
c *****************************************************************************        
        include 'paramete.inc'                                                                                                                                    
        parameter (rgas1=8.31441d-003,year=3.1536d+7)    !rgas: KJ/Mol*K 28/oct/99 zh (1.98719cal/Mol*K,8.31440296d-003)                                          
        include 'common.inc'                                                                                                                                      
        common/wrikin/rmin(mnod,mmin)
        common/coupling/ut(mnod,mpri),r(mnod,mpri),icall(maxp)       !debug                                                                                       
        common/minkin/eafactor(mmin),deltamin(mmin,5)                                                                                                             
        dimension pold(mnod,mmin)                                                                                                                                 
c                                                                                                                                                                 
c                                                                                                                                                                 
        tk=tc2+273.15                                                                                                                                             
        eadum=(1.0d0/tk-1.0d0/298.15)/rgas1                                                                                                                       
c                                                                                                                                                                 
        do 200 i=1,nmin                                                                                                                                           
          if (imeq(i).eq.0) go to 200                                                                                                                             
c                                                                                                                                                                 
            if(SI2(I).LT.THRESH(I) .AND. POLD(INOD,I).LE.0.D0) then                                                                                               
              delta=0.0d0                                                                                                                                         
              goto 210                                                  !10/nov/99 kin zh                                                                                        
		  else if(SI2(I).LE.1.0 .AND. POLD(INOD,I).GT.0.D0) then                                                                                          
              SGN = -1.0D0                                                                                                                                        
            else                                                                                                                                                  
              SGN = 1.0                                                                                                                                           
              if (pold(inod,i).le.0.0d0.and.aream2(i).le.0.0d0)                                                                                                   
     +            aream2(i)=1.0d-2                                                                                                                                
            endif                                                                                                                                                 
c       temperature factor                                                                                                                                        
           eafactor(i)=-ea(i)*eadum                                                                                                                               
           delta=0.d0                                                                                                                                             
                                                                                                                                                                  
c mass of mineral (mol/dm3sol/time_unit), the time_unit is specified by user 10/nov/99 kin zh                                                                              
c
          do k=1,nkin(i)                                                                                                      
            deltamin(i,k)=0.d0                                                                                                                                    
            catal=0.0d0                                                                                                                                           
            do j=1,npri+naqx                                                                                                                                      
             catal=catal+pcat(i,k,j)*(dlog(ct(j))+dlog(gamt(j)))                                                                                                  
            end do                                                                                                                                                
		  catal=catal+pcat(i,k,npri+naqx+1)                                                                                                               
     +		  *dlog(10**(-1*ph(inod)))                                                                                                                        
            deltamin(i,k)= rk(i,k)*dexp(catal)                                                                                                                                                                 
            fdeltag= (dabs(si2(i)**dins(i,k)-1.d0))**fora(i,k)                                                                                                                                                                 
            deltak=deltamin(i,k)*fdeltag                                                                                                                          
            if (fora(i,k).ne.0.d0) deltak=deltak*sgn                                                                                                              
            delta=deltak+delta                                                                                                                                    
          dum = delta*dexp(eafactor(i))*aream(inod,i)*dt    !antes aream fue aream2 (6/oct/99)                                                                        
          end do                                                                                                                                                  
210       cm(i) = pold(inod,i)+dum
          rmin(inod,i)=dum/dt                                                                                                                                
          if (cm(i).lt.0.0) cm(i) = 0.0                                                                                                                           
200     continue                                                                                                                                                  
c                                                                                                                                                                 
        return                                                                                                                                                    
        end                                                                                                                                                       
c                                                                                                                                                                  
c-----------------------------------------------------------------------------   
c
      subroutine cx_ct(node)
c *****************************************************************************
c     SUBROUTINE CX_CT: This subroutine calculates the exchanger composition
c     from aqueous concentration.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa, J. Delgado
c     Arguments    : NODE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      dimension dum(mexc),bx(mexc),ekxold(mexc)
c
c       check for positive charge of exchangeble ions
c
      do 100 j=1,nexc
        if (z(nbx(j)) .le. 0.0) then
          write (*,990)
990       format (2x,'*** Error: check charge of exchageable cations')
          stop 'CORE-LE-2D stop. Abnormal exit: CX_CT'
        endif
100   continue
c
c       the exchange coeficient for primary adsorbate should be 1.0
c
c ------------------ rj inter  ----------------
        inddd=0
        do jjj=1,nexc
          if(aekx(jjj,2).eq.0.d0.and.aekx(jjj,3).eq.0.d0.and.
     c       aekx(jjj,4).eq.0.d0)then
             ekx(jjj)=aekx(jjj,1)
             inddd=inddd+1
          endif
        enddo

c ------------------ rj inter  ----------------
      if (nexc .gt. 0 .and. ekx(nx) .ne. 1.0.and.inddd.eq.nexc) then
         write (*,995)
995      format (2x,'*** Error: check exchange coef. for primary ads.')
         stop 'CORE-LE_2D stop. Abnormal exit: CX_CT'
      endif

        if(ind_c.eq.1)call select_coef(inddd,mexc,nexc,aekx,ceca,ekx)   !rj inter
        if(ind_c.ne.1)call select_coef(inddd,mexc,nexc,aekx,cx,ekx)     !rj inter
c
c       the terms of addition of total eq. fraction as a funtion of bx(nx)
c
2001  a1=0.0
      a2=0.0
      a3=0.0
c
c       Gaines-Thomas and Vanselow conventions
c
      if (iex.eq.1.or.iex.eq.2) then
        do 200 j=1,nexc
          dum(j)= ekx(j)**(-z(nbx(j)))*ct(nbx(j))*gamt(nbx(j))*
     +           (ct(nbx(nx))*gamt(nbx(nx)))**(-z(nbx(j))/z(nbx(nx)))
          if ((z(nbx(j))/z(nbx(nx))).eq.1.0) a1=a1+dum(j)
          if ((z(nbx(j))/z(nbx(nx))).eq.2.0) a2=a2+dum(j)
          if ((z(nbx(j))/z(nbx(nx))).eq.3.0) a3=a3+dum(j)
200     continue
c
c       resolution of: a1*bx(nx) + a2*bx(nx)**2 + a3*bx(nx)**3 - 1.0 = 0
c
        if (a3 .eq. 0.0) then
          if (a2 .eq. 0.0) then
            if(a1 .ne. 0.0) bx(nx)=1.0/a1
          else
            bx(nx)= (-a1+sqrt(a1*a1+4.0*a2))/2.0/a2
          endif
        else
          if (a1.eq.0.0.and.a2.eq.0.0) then
            bx(nx)= (1.0/a3)**(1.0/3.0)
          else
           p1=a1/a3
           p2=a2/a3
           p0=-1.0/a3
           call cubic (p2,p1,p0,z1,z2,z3)
           if(z1.gt.0.0.and.z1.lt.1.0.and.z2.gt.0.0.and.z2.lt.1.0.
     +       and.abs(z1-z2)/z1.gt.1.d-3) go to 2000
           if(z1.gt.0.0.and.z1.lt.1.0.and.z3.gt.0.0.and.z3.lt.1.0.
     +       and.abs(z1-z3)/z1.gt.1.d-3) go to 2000
           if(z3.gt.0.0.and.z3.lt.1.0.and.z2.gt.0.0.and.z2.lt.1.0.
     +       and.abs(z3-z2)/z3.gt.1.d-3) go to 2000
           bx(nx)=z1
           if(z2.gt.0.0.and.z2.lt.1.0) bx(nx)=z2
           if(z3.gt.0.0.and.z3.lt.1.0) bx(nx)=z3
          endif
        endif
      endif
c
c       Gapon convention
c
      if (iex.eq.3) then
	  do 500 j=1,nexc
          dum(j)= ekx(j)**(-1.0)
     +           *(ct(nbx(j))*gamt(nbx(j)))**(1.0/z(nbx(j)))
     +           *(ct(nbx(nx))*gamt(nbx(nx)))**(-1.0/z(nbx(nx)))
          a1=a1+dum(j)
500     continue
        bx(nx)=1.0/a1
      endif

        if (bx(nx).gt.1.0.or.bx(nx).lt.0.0) go to 2000
c
c       the rest of eq. fractions as function of bx(nx)
c
      do 300 j=1,nexc
        if (iex.eq.1.or.iex.eq.2) then
           bx(j)= dum(j)*bx(nx)**(z(nbx(j))/z(nbx(nx)))
        else
           bx(j)= dum(j)*bx(nx)
        end if
300   continue
c
c       conversion of bx (eq. fraction) into cx (mol solute ads/dm3 sol)
c       phi3 is equal to the total node porosity
c
      cecmol=cec2*2.65*(1-phi3)/(phi2*100.0)
c        cecmol=cec2*1650/phi2/100.0   !rj m1/04/98

	do 400 j=1,nexc
c
c       Gaines-Thomas and Gapon conventions
c
        if (iex.eq.1.or.iex.eq.3) cx(j)=bx(j)*cecmol/z(nbx(j))
c
c       Vanselow convention
c
        if (iex.eq.2) cx(j)=bx(j)*cecmol
400   continue
c -------------------- rj inter  ----------
        do iiik=1,nexc
           ekxold(iiik)=ekx(iiik)
        enddo

        call select_coef(inddd,mexc,nexc,aekx,bx,ekx)   !rj inter

        bbb=0.d0
        do iik=1,nexc
           aaa=2.d0*abs(ekxold(iik)-ekx(iik))/(ekxold(iik)+ekx(iik))
           if(aaa.gt.bbb)bbb=aaa
        enddo
        if(bbb.gt.0.05d0) goto 2001
c -------------------- rj inter  ----------
c      
	return

2000  write (*,2100) z1,z2,z3
2100  format(2x,'Error or ambiguity in ion exchange calc.',3e14.3)
      stop 'CORE-LE-2D stop. Abnormal exit: CX_CT'

      end


      subroutine select_coef(inddd,mexc,nexc,aekx,ccc,ekx)
c *****************************************************************************
c     SUBROUTINE SELECT_COEF: This calculates selectivity coefficients from isotherms.
c     Coeffiencients describing the isotherm are given in the input file.
c
c     Written by   : R. Juncosa
c     Programmed by: R. Juncosa
c     Date         :
c     Modified   by: 
c     Arguments    : INDDD
c                  : MEXC
c                  : NEXC
c                  : AEKX
c                  : CCC
c                  : EKX
c     References   :
c     Comments     : 
c *****************************************************************************

      implicit double precision (a-h,o-z)
      implicit integer (i-n)

c
c       calculation of selectivity coefficient from exchange isotherm
c
      dimension ccc(mexc),ekx(mexc),aekx(mexc,4)

      do j=1,nexc
        ekx(j)=aekx(j,1)+aekx(j,2)*ccc(j)+
     c         aekx(j,3)*ccc(j)**2+
     c         aekx(j,4)*ccc(j)**3
        if(inddd.ne.nexc)ekx(j)=dexp(ekx(j))
      enddo

      return
      end


      subroutine cubic (a,b,c,z1,z2,z3)
c *****************************************************************************
c     SUBROUTINE CUBIC: This subroutine calculates the real roots of a cubic 
c     equation (newton-raphson).
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : A
c                  : B
c                  : C
c                  : Z1
c                  : Z2
c                  : Z3
c     References   :
c     Comments     : 
c *****************************************************************************
      
	implicit double precision (a-h,o-z)
      implicit integer (i-n)
      
	z=1                                         !trial value
40    f=z*z*z+a*z*z+b*z+c
      h=f/(3*z*z+2*a*z+b)
      if(abs(h/z).le.1.0e-4) go to 90
      z=z-h
      go to 40
90    z1=z
      z=0.01                                    !second root trial
110   f=z*z*z+a*z*z+b*z+c
      h=f/(3*z*z+2*a*z+b)
      if(abs(h/z).le.1.0e-4) go to 160
      z=z-h
      go to 110
160   z2=z
170   z3=-a-z1-z2
      
	return
      end


      subroutine dcx_dcp(node)
c *****************************************************************************
c     SUBROUTINE DCX_DCP: This subroutine calculates the derivative of exchanger
c     composition as a function of the change in primary species
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : NODE
c     References   :
c     Comments     : 
c *****************************************************************************


      include 'paramete.inc'
      include 'common.inc'

      dimension cxold(mexc)
c
c       numerical derivative of cx respecte a cp
c       
      do 100 j=1,nexc
        cxold(j)=cx(j)
100	continue
      
	do 200 i=1,npri
        dd=cp(i)*1.0d-07
        cp(i)=cp(i)+dd
        ct(nbp(i))=cp(i)

        call cx_ct(node)

        do 150 j=1,nexc
          dcx(j,i)=(cx(j)-cxold(j))/dd
          cx(j)=cxold(j)
150     continue
        cp(i)=cp(i)-dd
        ct(nbp(i))=cp(i)
200   continue

      return
      end


	SUBROUTINE ADSORPTION(IT)
c *****************************************************************************
c     SUBROUTINE ADSORPTION: This subroutine Solve adsorption by Newton-Rapson 
c     iteration method
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c     References   :
c     Comments     : 
c *****************************************************************************

C
C     without stqd(K,NH)
C
C************ Solve adsorption by Newton-Rapson iteration method **************
C
      include 'paramete.inc'
      include 'common.inc'
      
	common/debye/a,b,bdot,str

	T=TC2+273.15
c
c-------------------------------------------------Double layer thickness (dm)
c
	CAPPAINV=3.05*1.0D-09/SQRT(STR)
c
c--------------------------------------------------------Calculate alpha term
c
	ADFACTOR=CAPPAINV*FARADAY/(EPSI*SUPADN2*RGAS*T)     !!!ALFA
c
c-------------------------Start iteration scheme for Delta(PHI) and Delta(S)
c
      S=CP(ND)
      ITERAD=0

299   CONTINUE

      ITERAD=ITERAD + 1
c
c----Call CD_CP to obtain the amount of surface complexes and potencial term
c
      CALL  CD_CP
      IF(ITERAD.EQ.1) DPHIP2=PHIP2NEW-PHIP2
C----------------------------Evaluate the terms for calculating new Delta(S)
      SUMY=0.0
	
      DO 420 K=1,NADS
	  SUMY=SUMY + CD(K)
420	CONTINUE
      
	FNA2=SUMY + S - TADS2
      SUMZY=0.0
	
      DO 440 K=1,NADS
	  SUMZY=SUMZY + ZD(K)*CD(K)
440	CONTINUE
C
c        SUMZHY=0.0
c	DO 450 K=1,NADS
c	   SUMZHY=SUMZHY + ZD(K)*CD(K)
c450	CONTINUE
C
      SUMNUY=0.0
	 
	DO 455 K=1,NADS
	  SUMNUY=SUMNUY + STQD(K,ND)*CD(K)
455	CONTINUE
c
c-------------------Calculate the new Delta(S) and restrict S to be positive 
c
      DS=-(SUMZY*DPHIP2+FNA2)/(SUMNUY/S+1.0)        ! calculate  Delta(S)
      S2=S/2.0
      
	IF(DS .LT. 0.0 .AND. ABS(DS) .GE.S2)  DS= -S2
      S=S + DS                                      ! determine  S
      DSRE=DS/S
c
c--------------------------Evaluate the terms for calculating new Delta(PHI)
c
      FNA1=PHIP2NEW + ADFACTOR*SUMZY
      SUMZHZY=0.0

	DO 460 K=1,NADS
	  SUMZHZY=SUMZHZY + ZD(K)*ZD(K)*CD(K)
460	CONTINUE

      SUMZNUY=0.0

      DO 456 K=1,NADS
        SUMZNUY=SUMZNUY + ZD(K)*STQD(K,ND)*CD(K)
456   CONTINUE
c
c-------------------------------------------Determine new Delta(PHI) and PHI
c
      DPHIP2=-(ADFACTOR*SUMZNUY*DS/S + FNA1)/(ADFACTOR*SUMZHZY +1.0)             ! caculate Delta (PHI)
      PHIP2NEW=PHIP2NEW + DPHIP2                  ! New PHI
      CP(ND)=S
      PHIP2=PHIP2NEW         
c
c------------------------------------------------------Convergence judgement
c
      IF(ITERAD.GT.MAXITPAD) THEN
        IF (IT .GT. 0) THEN  
           WRITE(9,500)
           WRITE(*,500)
500        FORMAT(/2X,'*** Error (convergence problem): Reduce time ', 
     1        'increment', /2X,'  or adjust convergence criteria',
     2        ' regarding solving adsorption')
           IRETURN=1
           RETURN 
        ELSE
          WRITE(9,505)
          WRITE(*,505)
505       FORMAT(/2X,'*** Error (convergence problem) in the',
     1         ' initialization of adsorption',
     2           /2X,'  adjust convergence criteria',
     3         ' regarding solving adsorption')
           STOP 'CORE-LE-2D stop. Abnormal exit: ADSORPTION'
        ENDIF
      ENDIF
      
	IF (ABS(DPHIP2).LE.TOLAD .AND. ABS(DSRE).LE.TOLAD) GOTO 499       
      
	GOTO 299   
c
c-----------------------Complete iteration scheme and call CD_CP and DCD_DCP
c
499   CALL CD_CP
      CALL DCD_DCP
          
      RETURN
      END


      subroutine cd_cp
c *****************************************************************************
c     SUBROUTINE CD_CP: This subroutine is used to obtain the amount of surface
c     complexes and the potencial term
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

C     without stqd(K,NH)
c
      include 'paramete.inc'
      include 'common.inc'
c
c------------------------------------calculate the amount of surface complexs
c
      do 400 k=1,nads
        cd(k)= -ekd(k)
        do 300 i=1,npri 
          cd(k)=cd(k)+stqd(k,i)*(dlog(cp(i))+dlog(gamp(i)))
300	  continue
        cd(k)=cd(k)+zd(k)*phip2
        cd(k)=exp(cd(k))
400   continue
c
c--------------------------------Calculate PHI depending on surface potencial 
c
      PHIP2NEW=0.0
	DO 20 K=1,NADS
  	  PHIP2NEW=PHIP2NEW - ADFACTOR*ZD(K)*CD(K)
20    CONTINUE

      return
      end


	SUBROUTINE ADSORPTION_kk(IT)
c *****************************************************************************
c     SUBROUTINE ADSORPTION_KK: This subroutine Solve adsorption by Newton-Rapson 
c     iteration method. Not currently used !!!!
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c     References   :
c     Comments     : 
c *****************************************************************************

C     with stqd(K,NH)
C
C************ Solve adsorption by Newton-Rapson iteration method **************
C
        include 'paramete.inc'
        include 'common.inc'
        common/debye/a,b,bdot,str
C
	T=TC2+273.15
C-------------------------------------------------Double layer thickness (dm)
	CAPPAINV=3.05*1.0D-09/SQRT(STR)
C--------------------------------------------------------Calculate alpha term
CCC	ADFACTOR=CAPPAINV*FARADAY/(EPSI*SUPADN2*RGAS*T)     !!!ALFA
	ADFACTOR=FARADAY/(0.0106*SUPADN2*RGAS*T)          ! for test
C-------------------------Start iteration scheme for Delta(PHI) and Delta(S)
        S=CP(ND)
        ITERAD=0
299     ITERAD=ITERAD + 1
C----Call CD_CP to obtain the amount of surface complexes and potencial term
        CALL  CD_CP
        IF(ITERAD.EQ.1)   DPHIP2=PHIP2NEW-PHIP2
C----------------------------Evaluate the terms for calculating new Delta(S)
        SUMY=0.0
	DO 420 K=1,NADS
	   SUMY=SUMY + CD(K)
420	CONTINUE
        FNA2=SUMY + S - TADS2
C
        SUMZY=0.0
	DO 440 K=1,NADS
	   SUMZY=SUMZY + ZD(K)*CD(K)
440	CONTINUE
C
        SUMZHY=0.0
	DO 450 K=1,NADS
	   SUMZHY=SUMZHY + STQD(K,NH)*CD(K)
450	CONTINUE
C
        SUMNUY=0.0
	DO 455 K=1,NADS
	   SUMNUY=SUMNUY + STQD(K,ND)*CD(K)
455	CONTINUE
C-------------------Calculate the new Delta(S) and restrict S to be positive 
        DS=-(SUMZHY*DPHIP2+FNA2)/(SUMNUY/S+1.0)        ! calculate  Delta(S)
        S2=S/2.0
        IF(DS .LT. 0.0 .AND. ABS(DS) .GE.S2)  DS= -S2
        S=S + DS                                      ! determine  S
        DSRE=DS/S
C--------------------------Evaluate the terms for calculating new Delta(PHI)
        FNA1=PHIP2NEW + ADFACTOR*SUMZY
C
        SUMZHZY=0.0
	DO 460 K=1,NADS
	   SUMZHZY=SUMZHZY + STQD(K,NH)*ZD(K)*CD(K)
460	CONTINUE
C
        SUMZNUY=0.0
        DO 456 K=1,NADS
           SUMZNUY=SUMZNUY + ZD(K)*STQD(K,ND)*CD(K)
456     CONTINUE
C-------------------------------------------Determine new Delta(PHI) and PHI
        DPHIP2=-(ADFACTOR*SUMZNUY*DS/S + FNA1)/
     1          (ADFACTOR*SUMZHZY +1.0)             ! caculate Delta (PHI)
        PHIP2NEW=PHIP2NEW + DPHIP2                  ! New PHI
        CP(ND)=S
        PHIP2=PHIP2NEW         
C------------------------------------------------------Convergence judgement
        IF(ITERAD.EQ.MAXITPAD) THEN
          IF (IT .GT. 0)      THEN  
            WRITE(9,500)
            WRITE(*,500)
500         FORMAT(/2X,'*** Error (convergence problem): Reduce time ', 
     1       'increment', /2X,'  or adjust convergence criteria',
     2        ' regarding solving adsorption')
            IRETURN=1
            RETURN 
                              ELSE
            WRITE(9,505)
            WRITE(*,505)
505         FORMAT(/2X,'*** Error (convergence problem) in the ',
     1                 'initialization of adsorption', 
     2             /2X,'  adjust convergence criteria',
     3                 ' regarding solving adsorption')
            STOP 'CORE-LE-2D stop. Abnormal exit: ADSORPTION_KK'
          END IF
        END IF
        IF(ABS(DPHIP2).LE.TOLAD .AND. ABS(DSRE).LE.TOLAD) GOTO 499       
        GOTO 299   
C-----------------------Complete iteration scheme and call CD_CP and DCD_DCP
499     CALL CD_CP
        CALL DCD_DCP
           
        RETURN
        END


        subroutine cd_cp_KK
c *****************************************************************************
c     SUBROUTINE CD_CP_KK: This subroutine is used to obtain the amount of surface
c     complexes and the potencial term. Not currently used !!!!
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

C
C     with stqd(K,NH) for test case
c
        include 'paramete.inc'
        include 'common.inc'
C------------------------------------calculate the amount of surface complexs
        do 400 k=1,nads
        cd(k)= -ekd(k)
        do 300 i=1,npri 
300     cd(k)=cd(k)+stqd(k,i)*(dlog(cp(i))+dlog(gamp(i)))
        cd(k)=cd(k)+stqd(k,nh)*phip2
        cd(k)=exp(cd(k))
400     continue
C--------------------------------Calculate PHI depending on surface potencial 
        PHIP2NEW=0.0
	DO 20 K=1,NADS
  	   PHIP2NEW=PHIP2NEW - ADFACTOR*ZD(K)*CD(K)
20      CONTINUE
C
        return
        end


      subroutine dcd_dcp
c *****************************************************************************
c     SUBROUTINE DCD_DCP: This subroutine calculates the derivative of sorbed
c     concentration as a function of primary species.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
c
c       the derivative of cd with regards to pri. sp.
c
      do 200 k=1,nads
        do 200 i=1,npri
          dcd(k,i)=cd(k)*stqd(k,i)/cp(i)
          do 200 j=1,npri
            dcd(k,i)=dcd(k,i)+cd(k)*stqd(k,j)*dgamp(j,i)/gamp(j)
200   continue

      return
      end


      subroutine ludcmp(a,n,np,indx,d)
c *****************************************************************************
c    SUBROUTINE LUDCMP: Given an NxN matrix A, with physical dimension NP, this 
c    routine replace it by its LU decomposition of a rowwise permutation of itself.
c    A and N are input. A is output also. INDX is an output vector which records
c    the row permutation effected by the partial pivoting; D is output as +/- 1 
c    depending on whether the number of the row interchanges was even or odd, 
c    respectively. This routine is used in combination with LUBKSB to solve linear
c    equations or invert a matrix
c
c     Written by   : T. Xu
c     Programmed by: Press et al. (1989)
c     Date         :
c     Modified   by:
c     Arguments    : A
c                  : N
c                  : NP
c                  : INDX
c                  : D
c     References   : Press et al. (1989) Numerical recipes. The art of scientific
c                    computing (Fortran version). Cambridge University Press,
c                    pp. 35-36
c     Comments     :
c *****************************************************************************

        implicit double precision(a-h,o-z)
	  implicit integer(i-n)
        parameter (nmax=100,tiny=1.0d-300)	!jdm change tiny=1.0de-20 by 1.0d-300

        dimension a(np,np),indx(np),vv(nmax)
        d=1.
        do 12 i=1,n
        aamax=0.
        do 11 j=1,n
          if (abs(a(i,j)) .gt. aamax) aamax=abs(a(i,j))
11      continue
        if (aamax .eq. 0.) pause 'singular matrix.'
        vv(i)=1./aamax
12    continue
      do 19 j=1,n
        if (j.gt.1) then
          do 14 i=1,j-1
            sum=a(i,j)
            if (i.gt.1)then
              do 13 k=1,i-1
                sum=sum-a(i,k)*a(k,j)
13            continue
              a(i,j)=sum
            endif
14        continue
        endif
        aamax=0.
        do 16 i=j,n
          sum=a(i,j)
          if (j.gt.1)then
            do 15 k=1,j-1
              sum=sum-a(i,k)*a(k,j)
15          continue
            a(i,j)=sum
          endif
          dum=vv(i)*abs(sum)
          if (dum.ge.aamax) then
            imax=i
            aamax=dum
          endif
16      continue
        if (j.ne.imax)then
          do 17 k=1,n
            dum=a(imax,k)
            a(imax,k)=a(j,k)
            a(j,k)=dum
17        continue
          d=-d
          vv(imax)=vv(j)
        endif
        indx(j)=imax
        if(j.ne.n)then
          if(a(j,j) .eq. 0.) a(j,j)=tiny
          dum=1./a(j,j)
          do 18 i=j+1,n
            a(i,j)=a(i,j)*dum
18        continue
        endif
19    continue
      if(a(n,n) .eq. 0.) a(n,n)=tiny
      return
      end


      subroutine lubksb(a,n,np,indx,b)
c *****************************************************************************
c    SUBROUTINE LUBKSB: Solves the set of N linear equations A.X=B. Here A is input,
c    not as the matrix A but rather as it LU decomposition, determined by the routine
c    LUDCMP. INDX is input as the permutation vector returned by LUDCMP.     
c    B is input as the right-hand side vector B, and returns with the solution  
c    vector X. A, N, NP, and INDX are not modified by this routine and can be left in 
c    place for successive calls with different right-hand sides B. This routine takes
c    into account the possibility that B will begin with many zero elements, so it
c    is efficient for use in matrix inversion.
c
c     Written by   : T. Xu
c     Programmed by: Press et al. (1989)
c     Date         :
c     Modified   by:
c     Arguments    : A
c                  : N
c                  : NP
c                  : INDX
c                  : B
c     References   : Press et al. (1989) Numerical recipes. The art of scientific
c                    computing (Fortran version). Cambridge University Press,
c                    pp. 37
c     Comments     :
c *****************************************************************************

	implicit double precision(a-h,o-z)
	implicit integer(i-n)
      dimension a(np,np),indx(np),b(np)
      ii=0
      do 12 i=1,n
        ll=indx(i)
        sum=b(ll)
        b(ll)=b(i)
        if (ii.ne.0) then
          do 11 j=ii,i-1
            sum=sum-a(i,j)*b(j)
11        continue
        else if (sum .ne. 0.) then
          ii=i
        endif
        b(i)=sum
12    continue
      do 14 i=n,1,-1
        sum=b(i)
        if(i.lt.n) then
          do 13 j=i+1,n
            sum=sum-a(i,j)*b(j)
13        continue
        endif
        b(i)=sum/a(i,i)
14    continue
      return
      end


	SUBROUTINE WRITEX2D(IT,TIMETOT,XX,Y,VOLUM,volum_ini,volum_exc,
     1                    BALUM,BALUM_D)
c *****************************************************************************
c     SUBROUTINE WRITEX2D: This subroutine writes code results per each node in case
c     the modeling performed is 2-D.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : IT
c                  : TIMETOT
c                  : XX
c                  : Y
c                  : VOLUM
c                  : VOLUM_INI
c                  : VOLUM_EXC
c                  : BALUM
c                  : BALUM_D
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)                  !RJ M02/04/97
      COMMON/WRIKIN/ RMIN(MAXP,MPRI)                                   !24/nov/99 kin zh
      DIMENSION XX(MAXP),SORP(MPRI),BALUM(MAXP),VOLUM(MAXP),Y(MAXP),
     1          BALUM_D(MAXP),BALUMM(MNOD,MPRI),AAA(MAXP),EXCHME(NEXC),
     1          volum_ini(maxp),volum_exc(maxp),aaaa(mmin),exctot(mexc)
C
C------------------------------------------Concentration versus node
C
      IF (IOWRITE(11) .EQ. 1) THEN
        WRITE (10,*)
        WRITE (10,321) TIMETOT
        WRITE (10,*)
        WRITE (10,107) (NAPRI(IWCOM(J)),J=1,NWCOM)
        WRITE (10,108) 
107     FORMAT('# Node       X(dm)         Y(dm)         I',8X,<NWCOM>
     1        (A10,3X))
108     FORMAT('#------------------------------------------')
        DO I=1,NNOD
          WRITE (10,115)I,XX(I),Y(I),VECSTR(I),(U(I,IWCOM(J)),J=1,NWCOM)
115       FORMAT (1X,I5,1X,2(E14.5,1X),1x,F8.6,2X,<NWCOM>(E10.4,3x))
        ENDDO
      ENDIF
C
C ------------------------------- RJ M19/11/97 --------------------
C
C      DO I=1,NWCOM
C        AAA(IWCOM(I))=0.D0
C      ENDDO
      DO I=1,NPRI
        AAA(I)=0.D0
      ENDDO

C      DO J=1,NWCOM
C        DO I=1,NNOD
C          BALUMM(I,IWCOM(J))=BALUM(I)*U(I,IWCOM(J))
C          AAA(IWCOM(J))=AAA(IWCOM(J))+BALUMM(I,IWCOM(J))
C        ENDDO
C      ENDDO
      DO J=1,NPRI
        DO I=1,NNOD
          BALUMM(I,J)=BALUM(I)*U(I,J)
          AAA(J)=AAA(J)+BALUMM(I,J)
	  ENDDO
      ENDDO

      BBB=0.D0
      DO I=1,NNOD
        BBB=BBB+VOLUM(I)
      ENDDO

      IF (IOWRITE(28) .EQ. 1) THEN
        WRITE(88,*)
        WRITE(88,321) TIMETOT
321     FORMAT('# Time ==> ',E12.5)
        WRITE(88,*)
	  IF (INODBAL .EQ. 1) THEN
          WRITE(88,318) (NAPRI(IWCOM(III)),III=1,NWCOM)
318       FORMAT('# Node   Distance(d        Y(dm)',6x, <NWCOM>(A10,2x))
          DO 319 II=1,NNOD,2
            WRITE(88,230) II,XX(II),Y(II),(BALUMM(II,IWCOM(JJ)),
     1                    JJ=1,NWCOM)
319       ENDDO
230       FORMAT (1X,I5,1X,2(E14.5,1X),1X,<NWCOM>(E9.3,3X))
        ENDIF

        WRITE(88,*)
        WRITE(88,324) BBB
        WRITE (88,322)
C        WRITE (88,323)(NAPRI(IWCOM(I)), AAA(IWCOM(I)),I=1,NWCOM)
        WRITE (88,323)(NAPRI(I), AAA(I),I=1,NPRI)
324     FORMAT('# Total water content ==> ', E10.4, 'dm3')
322     FORMAT('# Total mass content ===> ')
323     FORMAT('#         solute          ',A20,': ',E16.9)

	  IF (INODBAL .EQ. 1) THEN
          WRITE(88,*)
          WRITE(88,326)
          WRITE(88,327)
          WRITE(88,*)
          WRITE(88,328)
          WRITE(88,*)
326       FORMAT('# Nodal water content and nodal volume (dm3)')
327       FORMAT('#------------------------------------------')
328       FORMAT('# Node      X(dm)          Y(dm)',6x,'Water content',
     1           2x,'Nodal Volume')
          WRITE(88,329)(II,XX(II),Y(II),VOLUM(II),BALUM_D(II),
     1                  VOLUM(II)/BALUM_D(II), II=1,NNOD)
          WRITE(88,*)
329       FORMAT (1X,I5,1X,E14.5,1X,E14.5,4X,E10.4,4X,E10.4,4X,E10.4)
        ENDIF
      ENDIF
C --------------------------------- RJ M19/11/97 ---------------
C
C-----------------------------------------------------pH versus node
C      
      IF(IOWRITE(13) .EQ. 1) THEN
        IF(NH .GT. 0)  THEN
          WRITE (11,*)
          WRITE (11,321) TIMETOT
          WRITE (11,*)
          WRITE (11,111)
          WRITE(11,112)
111       FORMAT('# Node      X(dm)          Y(dm)       pH    T(C)')
112       FORMAT('#------------------------------------------------')
          WRITE (11,110) (I, XX(I),Y(I), PH(I), T0(I),I=1,NNOD)
110       FORMAT (1X,I5,1X,E14.5,1x,E14.5,1X,F6.3,1X,F6.2)
        ENDIF
      ENDIF
C
C----------------------------------Mineral precipitation versus node
C
      IF (NWMIN.GT.0) THEN
        IF (IOWRITE(15) .EQ. 1) THEN
          WRITE(12,*)
          WRITE(12,321) TIMETOT
          WRITE(12,*)
          WRITE(12,113) (NAMIN(IWMIN(J)),J=1,NWMIN)
          WRITE(12,114)

          IF (KLITER .EQ. 0) THEN
            DO I=1,NNOD
              WRITE (12,120) I, XX(I), Y(I),T0(I),
     1            ((P(I,IWMIN(J))-PINIT(I,IWMIN(J))),J=1,NWMIN)
	      ENDDO
	    ELSE
            DO I=1,NNOD
              WRITE (12,120) I, XX(I), Y(I),T0(I),
     1             ((P(I,IWMIN(J)) *volum_exc(i)- PINIT(I,IWMIN(J))*
     1              volum_ini(i) )/(balum_d(i)*1.65),J=1,NWMIN)
	      ENDDO
	    ENDIF

C
C-------------------------------- --kinetic reaction rate versus node
C
         IF(NMINKIN.GT.0) THEN
          WRITE(32,*)
          WRITE(32,321) TIMETOT
          WRITE(32,*)
          WRITE(32,113) (NAMIN(IWMIN(J)),J=1,NWMIN)          
          WRITE(32,118) (IMEQ(IWMIN(J)),J=1,NWMIN)

            DO I=1,NNOD
              WRITE(32,120) I, XX(I),Y(I),T0(I), 
     1             (RMIN(I,IWMIN(J)),J=1,NWMIN)
            ENDDO
          ENDIF
        ENDIF
C
C---------------------------------Total # of moles of mineral precipitated
C
        IF (IOWRITE(28) .EQ. 1) THEN
          DO II=1,NWMIN
   	      AAAA(II)=0.D0
	    ENDDO
          DO II=1,NNOD
            DO JJ=1,NWMIN
	        AAAA(JJ)=AAAA(JJ)+P(II,IWMIN(JJ))*VOLUM_EXC(II)-
     1                 VOLUM_INI(II)*PINIT(II,IWMIN(JJ))
     	      ENDDO
          ENDDO
          DO II=1,NWMIN
	      WRITE(88,325) NAMIN(II),AAAA(II)
          ENDDO
        ENDIF
  325   FORMAT ('#        mineral',10X,A20,': ',E16.9)
C
C----------------------------------Saturation index versus node
C
        IF (IOWRITE(24) .EQ. 1) THEN
          WRITE(26,*)                                                   !jdm 13/4/98
          WRITE(26,321) TIMETOT                                         !jdm 13/4/98
          WRITE(26,*)                                                   !jdm 13/4/98
          WRITE(26,113) (NAMIN(IWMIN(J)),J=1,NWMIN)                     !jdm 13/4/98
          WRITE(26,114)                                                 !jdm 13/4/98
          DO 124 I=1,NNOD
            WRITE(26,120) I,XX(I),Y(I),T0(I),(SI2BIS(J,I),J=1,NWMIN)    !jdm 13/4/98
124       CONTINUE
        ENDIF

113     FORMAT('# Node      X(dm)          Y(dm)       T(C)',6X,<NWMIN>
     1        (A12,3X))
114         FORMAT('#------------------------------------')
118     FORMAT('#----------------------------------','
     + Imeq=',<NWMIN>(I12,3x))
120     FORMAT(1X,I5,1x,2(E14.5,1x),1x,f6.2,1x,<NWMIN>(e12.4,3X))
      ENDIF
C
C-----------------------------------------------------pE versus node
C
      IF (IOWRITE(17) .EQ. 1) THEN
        IF(NO2 .GT. 0)  THEN
          WRITE (14,*)
          WRITE (14,321) TIMETOT
          WRITE (14,*)
          WRITE (14,213)
          WRITE (14,214)
213       FORMAT('# Node      X(dm)          Y(dm)      T(C)       pE',$,
     +    '       Eh(V)   LogfO2',/)
214       FORMAT('#--------------------------------------------------',$,
     +    '-------------------------',/)
          DO 215 I=1,NNOD
            ALGFO2=FLOGK(COEFO2,T0(I))
            ALGKEH=FLOGK(COEFEH,T0(I))
	      IF(C(I,NO2) .LE. 0.0D0) WRITE(6,470) I
	      IF(C(I,NW) .LE. 0.0D0) WRITE(6,471) I
            ALOGFO2X=DLOG10(C(I,NO2))-ALGFO2
            PE=(ALOGFO2X-4*PH(I)-2*DLOG10(C(I,NW))-ALGKEH)/4.0D0
            EH=PE*DLOG(10.0D0)*RGAS*(T0(I)+273.15)/FARADAY                 !JDM 03/3/98
            WRITE (14,210) I, XX(I), Y(I), T0(I),PE,EH,ALOGFO2X
210         FORMAT (1X,I5,1X,2(E14.5,1X),F6.2,1X,F10.5,2X,F8.5,2X,F10.5)     !JDM 03/3/98

215       CONTINUE
        ENDIF
      ENDIF
470   FORMAT(/2X,'Oxygen concentration in node ',i5, 'is .le. 0.',
     1           ' WRITEX2D')
471   FORMAT(/2X,'Water concentration in node ',i5, 'is .le. 0.',
     1           ' WRITEX2D')

C
C-----------------------------------------------Porosity versus node
C     WRITE (13,140) TIMETOT,ITERTR
C     WRITE (13,130) (XX(I),PHI(I)*1.D+2,I=1,NNOD)              !!!!
C     WRITE (13,130) (I,PHI(I),I=1,NNOD)                        !!!!
C130  FORMAT (I5,1E12.4)
C
C140FORMAT (/1X,'TIME= ',1E10.3,/1x,'****************')
C
C-----------------------------------Sorbed Concentration versus node
C
      IF(NEXC.GT.0 .OR. NADS.GT.0)  THEN
        IF (IOWRITE(19) .EQ. 1 .OR. IOWRITE(23) .EQ. 1) THEN
          IF (IOWRITE(19) .EQ. 1) THEN
            WRITE(24,*)
            WRITE (24,280) TIMETOT                                !JDM 7/4/98
            WRITE(24,*)                                           !JDM 7/4/98
            WRITE(24,311) (NAPRI(IWCOM(J)),J=1,NWCOM)             !JDM 7/4/98
            WRITE(24,287)                                         !JDM 7/4/98
          ENDIF

          IF (IOWRITE(23) .EQ. 1) THEN
            WRITE(72,*)
            IF (IEX .EQ. 2) THEN
              WRITE(72,314)
            ENDIF
            IF (IEX .EQ. 1) THEN
              WRITE(72,315)                               !JDM 7/4/98
            ENDIF
            IF (IEX .EQ. 3) THEN
              WRITE(72,330)                               !JDM 7/4/98
            ENDIF
            WRITE(72,*)
            WRITE (72,280) TIMETOT                        !JDM 7/4/98
            WRITE(72,*)                                   !JDM 7/4/98
            IF (IEX .EQ. 2) THEN
              WRITE(72,313) (NAEXC(J),J=1,NEXC)           !JDM 7/4/98
            ELSE
              WRITE(72,312) (NAEXC(J),J=1,NEXC)           !JDM 7/4/98
            ENDIF
            WRITE(72,289)                                 !JDM 7/4/98
          ENDIF

311       FORMAT('# Node      X(dm)          Y(dm)       T(C)',
     1           7X,<NWCOM>(A10,3X))   !JDM 7/4/98
312       FORMAT('# Node      X(dm)          Y(dm)       T(C)    CEC',            !JDM 7/4/98
     1           8X,<NEXC>(A10,1X))                                           !JDM 7/4/98
313       FORMAT('# Node      X(dm)          Y(dm)       T(C)    CEC',            !JDM 7/4/98
     1          8X,<NEXC>(A10,1X))                                            !JDM 7/4/98
314       FORMAT('# Vanselow convention (mmol/100 g soil, ',
     1           'CEC in meq/100 g)')
315       FORMAT('# Gaines-Thomas convention (meq/100 g soil)')
330       FORMAT('# Gapon convention (meq/100 g soil)')
287	    FORMAT('#-------------------------------------------')             !JDM 7/4/98
289	    FORMAT('#----------------------------------')                      !JDM 7/4/98
280	    FORMAT('# Time ==> ',E12.5)                                        !JDM 7/4/98

          NSEC1=NAQX+NMIN+NGAS
          NSEC2=NSEC1+NADS

          DO 320 I=1,NNOD
            CECCALC=0.0D0                                                   !JDM 7/4/98
            THETA=VOLUM(I)/BALUM_D(I)                                       !JDM 7/4/98
            DO 340 J=1,NPRI
              SORP(J)=0.0
              DO 360 K=1,NEXC
                SORP(J)=SORP(J)+STQB(NSEC2+K,J,1)*X(I,K)
                IF (NAPRI(J) .EQ. NAEXC(K)) THEN                           !JDM 7/4/98
                  IF (IEX .EQ. 2) THEN
                    EXCHME(K)=X(I,K)*THETA*100.0/((1-PHI(I))*2.65)         !JDM 7/4/98
                    CECCALC=CECCALC+EXCHME(K)                         !JDM 7/4/98
                  ELSE
                    EXCHME(K)=X(I,K)*Z(J)*THETA*100.0/((1-PHI(I))*2.65)    !JDM 7/4/98
                    CECCALC=CECCALC+EXCHME(K)                          !JDM 7/4/98
                  ENDIF
                ENDIF                                                      !JDM 7/4/98
360           CONTINUE
              DO 380 K=1,NADS
                SORP(J)=SORP(J)+STQB(NSEC1+K,J,1)*D(I,K)
380           CONTINUE
              IF(J.EQ.ND) SORP(ND)=SORP(ND)+C(I,ND)
340         CONTINUE
            IF (IOWRITE(19) .EQ. 1) THEN
              WRITE(24,281)I,XX(I),Y(I),T0(I),
     1                     (SORP(IWCOM(J1)),J1=1,NWCOM)
            ENDIF

            IF (IOWRITE(23) .EQ. 1) THEN
              IF (IEX .EQ. 2) THEN
                WRITE(72,288) I,XX(I),Y(I),T0(I),CECCALC,                  !JDM 7/4/98
     1                       (EXCHME(J2)/Z(nbx(J2)),J2=1,NEXC)            !JDM 7/4/98
              ELSE
                WRITE(72,288) I,XX(I),Y(I),T0(I),CECCALC,                  !JDM 7/4/98
     1                       (EXCHME(J2),J2=1,NEXC)                       !JDM 7/4/98

              ENDIF
            ENDIF
281         FORMAT(I5,1x,E14.5,1X,E14.5,1X,F6.2,3x,<NWCOM>(E10.4,3X))      !JDM 7/4/98
288         FORMAT(I5,1x,E14.5,1X,E14.5,1X,F6.2,1X,F8.4,1X,                !JDM 7/4/98
     1             <NEXC>(e14.4,1X))                                       !JDM 7/4/98
320       CONTINUE
        ENDIF
C
C----------------------------Total # of moles of primary species in the exchanger
C
        IF (IOWRITE(28) .EQ. 1) THEN
          DO II=1,NEXC
	      EXCTOT(II)=0.0D0
          ENDDO
          DO K=1,NEXC
            DO I=1,NNOD        
              EXCTOT(K)=EXCTOT(K)+X(I,K)*VOLUM_EXC(I)
            ENDDO
          ENDDO

	    DO KK=1,NEXC
            WRITE(88,337) NAEXC(KK),EXCTOT(KK)
  337	      FORMAT ('#       exchanger (mol)   ',A20,': ',
     1              E16.9)
	    ENDDO
        ENDIF
      ENDIF

      RETURN
      END


      SUBROUTINE WRITEX1d (IT,TIMETOT,XX,Y,VOLUM,volum_ini,
     1                     volum_exc, BALUM,BALUM_D)
c *****************************************************************************
c     SUBROUTINE WRITEX1D: This subroutine writes code results per each node in case
c     the modeling performed is 1-D.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : IT
c                  : TIMETOT
c                  : XX
c                  : Y
c                  : VOLUM
c                  : VOLUM_INI
c                  : VOLUM_EXC
c                  : BALUM
c                  : BALUM_D
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'PARAMETE.INC'
      INCLUDE 'COMMON.INC'
      
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)              !RJ M02/04/97
      COMMON/WRIKIN/ RMIN(MAXP,MPRI)                               !24/nov/99 kin zh
      DIMENSION XX(MAXP),SORP(MPRI),VOLUM(MAXP),Y(MAXP),BALUM(MAXP),
     1             BALUMM(MNOD,MPRI),AAA(MAXP),BALUM_D(MAXP),      !RJ M19/11/97
     2             EXCHME(NEXC),volum_ini(maxp),volum_exc(maxp),
	1             aaaa(mmin),exctot(mexc)
      
C	double 
C------------------------------- Dissolved concentration versus node ---------
C
      IF (IOWRITE(11) .EQ. 1) THEN
        WRITE (10,*)
        WRITE (10,321) TIMETOT
        WRITE (10,*)
        WRITE (10,107) (NAPRI(IWCOM(J)),J=1,NWCOM)
        WRITE (10,108)
107     FORMAT('# Node   Distance(dm)          I      T(C)',8X,
     1                                            <NWCOM>(A10,3X))
108     FORMAT('#--------------------------------------')

        DO I=1,NNOD,2
          WRITE(10,115)I,XX(I),VECSTR(I),T0(I),(U(I,IWCOM(J)),J=1,NWCOM)
115       FORMAT(1X,I5,2X,E14.5,4X,E10.4,1x,f6.2,4X,<NWCOM>(E10.4,3x))
        ENDDO
      ENDIF
C
C --------------------------- RJ M19/11/97 ----------------------
C
c      DO I=1,NWCOM
c        AAA(IWCOM(I))=0.D0
c      ENDDO
      DO I=1,NPRI
        AAA(I)=0.D0
	ENDDO

C      DO J=1,NWCOM
C        DO I=1,NNOD
C          BALUMM(I,IWCOM(J))=BALUM(I)*U(I,IWCOM(J))
C          AAA(IWCOM(J))=AAA(IWCOM(J))+BALUMM(I,IWCOM(J))
C        ENDDO
C      ENDDO
      DO J=1,NPRI
        DO I=1,NNOD
          BALUMM(I,J)=BALUM(I)*U(I,J)
          AAA(J)=AAA(J)+BALUMM(I,J)
        ENDDO

	ENDDO

      BBB=0.D0
      DO I=1,NNOD
        BBB=BBB+VOLUM(I)
      ENDDO

      IF (IOWRITE(28) .EQ. 1) THEN
        WRITE(88,*)
        WRITE(88,321) TIMETOT
321     FORMAT('# Time ==> ',E12.5)
        WRITE(88,*)
        IF(INODBAL .EQ. 1) THEN
          WRITE(88,318) (NAPRI(iwcom(I)),I=1,NWCOM)
318       FORMAT(1x,'# Node',4x,'Distance(dm) ',7x, <NWCOM>(A10,2x))

          DO 319 I=1,NNOD,2
            WRITE(88,100) I, XX(I), (BALUMM(I,IWCOM(J)), J=1,NWCOM)
100         FORMAT (1X,I5, 1x, E14.5 ,5x, <NWCOM>(E9.3, 3x))
319       ENDDO
        ENDIF
        WRITE(88,*)
        WRITE(88,324) BBB
        WRITE (88,322)
C        WRITE (88,323)(NAPRI(iwcom(I)), AAA(IWCOM(I)),I=1,NWCOM)
        WRITE (88,323)(NAPRI(I), AAA(I),I=1,NPRI)
324     FORMAT('# Total water content ==> ', E10.4, 'dm3')
322     FORMAT('# Total mass content ===> ')
323     FORMAT('#         solute          ',A20,': ',E16.9)
        
        IF(INODBAL .EQ. 1) THEN
          WRITE(88,*)
          WRITE(88,326)
          WRITE(88,327)
          WRITE(88,*)
          WRITE(88,328)
          WRITE(88,*)
326       FORMAT('# Nodal water content and Nodal volume (dm3)')
327       FORMAT('# ------------------------------------------')
328       FORMAT('# Node',4x,'Distance(dm) ',4x, 'Water content', 2x,
     1           'Nodal Volume')
          WRITE(88,329)(I,XX(I),VOLUM(I), BALUM_D(I), I=1,NNOD,2)
          WRITE(88,*)
329       FORMAT (1X,I5, 1x, E14.5, 7x, E10.4, 4x, E10.4)
        ENDIF
      ENDIF
C
C --------------------------- RJ M19/11/97 ----------------------
C
C-----------------------------pH versus node --------------------
C
      IF (IOWRITE(13) .EQ. 1) THEN
        IF(NH .GT. 0) THEN
          WRITE (11,*)
          WRITE (11,321) TIMETOT
          WRITE (11,*)
          WRITE (11,112)
          WRITE(11,111)
111       FORMAT('#------------------------------------')
112       FORMAT('# Node  Distance(dm)     pH    T(C)')

          WRITE (11,110) (I, XX(I), PH(I), T0(I),I=1,NNOD,2)
110       FORMAT (1X,I5,2X,E14.5, 2X,F6.3, 2X, F6.2)
        ENDIF
      ENDIF
C
C----------------------------------Mineral precipitation versus node
C
      IF (NWMIN.GT.0) THEN
        IF (IOWRITE(15) .EQ. 1) THEN
          WRITE(12,*)
          WRITE(12,321) TIMETOT
          WRITE(12,*)
          WRITE(12,113) (NAMIN(IWMIN(J)),J=1,NWMIN)
          WRITE(12,114)

          IF (KLITER .EQ. 0) THEN
            DO I=1,NNOD,2
              WRITE(12,120) I, XX(I), T0(I), 
     1             ((P(I,IWMIN(J))-PINIT(I,IWMIN(J))),J=1,NWMIN)
            ENDDO
	    ELSE
            DO I=1,NNOD,2
              WRITE(12,120) I, XX(I), T0(I), 
     1             ( (P(I,IWMIN(J)) *volum_exc(i)- PINIT(I,IWMIN(J))*
     1              volum_ini(i) )/(balum_d(i)*1.65),J=1,NWMIN)
            ENDDO
          ENDIF
C
C-------------------------------- --kinetic reaction rate versus node
C
         IF(NMINKIN.GT.0) THEN
          WRITE(32,*)
          WRITE(32,321) TIMETOT
          WRITE(32,*)
          WRITE(32,113) (NAMIN(IWMIN(J)),J=1,NWMIN)
          WRITE(32,118) (IMEQ(IWMIN(J)),J=1,NWMIN)

            DO I=1,NNOD,2
              WRITE(32,120) I, XX(I), T0(I), 
     1             (RMIN(I,IWMIN(J)),J=1,NWMIN)
            ENDDO
          ENDIF
        ENDIF
C
C---------------------------------Total # of moles of mineral precipitated
C

        IF (IOWRITE(28) .EQ. 1) THEN
          DO II=1,NWMIN
 	      AAAA(II)=0.D0
	    ENDDO
	    DO II=1,NNOD
            DO JJ=1,NWMIN
	        AAAA(JJ)=AAAA(JJ)+P(II,IWMIN(JJ))*VOLUM_EXC(II)-
     1        VOLUM_INI(II)*PINIT(II,IWMIN(JJ))
	      ENDDO
          ENDDO
          DO II=1,NWMIN
	      WRITE(88,325) NAMIN(II),AAAA(II)
          ENDDO
  325   FORMAT ('#        mineral',10X,A20,': ',E16.9)
        ENDIF
C
C----------------------------------Saturation index versus node
C
        IF (IOWRITE(24) .EQ. 1) THEN
          WRITE(26,*)                                              !jdm 13/4/98
          WRITE(26,321) TIMETOT                                    !jdm 13/4/98
          WRITE(26,*)                                              !jdm 13/4/98
          WRITE(26,113) (NAMIN(IWMIN(J)),J=1,NWMIN)                !jdm 13/4/98
          WRITE(26,114)                                            !jdm 13/4/98
          DO 124 I=1,NNOD,2
            WRITE(26,120) I,XX(I),T0(I),(SI2BIS(J,I), J=1,NWMIN)  !jdm 13/4/98
124       CONTINUE
        ENDIF
      ENDIF
114   FORMAT('#----------------------------------------------')
118   FORMAT('#-----------------------','Imeq=',<NWMIN>(I12,3x))
113   FORMAT('# Node  Distance(dm)   T(C)   ',4X,<NWMIN>(A12,3x))
120   FORMAT (1X,I5,2X,E14.5,2X,F6.2,2X,<NWMIN>(E12.4,3X))

C
C-----------------------------------------------------pE versus node
C
      IF (IOWRITE(17) .EQ. 1) THEN
        IF(NO2 .GT. 0)  THEN
          WRITE (14,*)
          WRITE (14,321) TIMETOT
          WRITE (14,*)
          WRITE (14,213)
          WRITE (14,214)
213       FORMAT('# Node    Distance(dm)     T(C)        pE',$,
     +    '       Eh(V)   LogfO2',/)
214       FORMAT('#----------------------------------------',$,
     +    '----------------------',/)

          DO 215 I=1,NNOD,2
            ALGFO2=FLOGK(COEFO2,T0(I))
            ALGKEH=FLOGK(COEFEH,T0(I))
	      IF(C(I,NO2) .LE. 0.0D0) WRITE(6,470) I
	      IF(C(I,NW) .LE. 0.0D0) WRITE(6,471) I
            ALOGFO2X=DLOG10(C(I,NO2))-ALGFO2
            PE=(ALOGFO2X-4*PH(I)-2*DLOG10(C(I,NW))-ALGKEH)/4.0D0
            EH=PE*DLOG(10.0D0)*RGAS*(T0(I)+273.15)/FARADAY                 !JDM 03/3/98
            WRITE (14,210) I, XX(I), T0(I),PE,EH,ALOGFO2X
210         FORMAT (1X,I5,2X,E14.5,3X,F7.3,2X,F10.5,2X,F8.5,2X,F10.5)             !JDM 03/3/98
215       CONTINUE
        ENDIF
      ENDIF
470   FORMAT(/2X,'Oxygen concentration in node ',i5, 'is .le. 0.',
     1           ' WRITEX1D')
471   FORMAT(/2X,'Water concentration in node ',i5, 'is .le. 0.',
     1           ' WRITEX1D')
C
C-----------------------------------------------Porosity versus node
C
C     WRITE (13,140) TIMETOT,ITERTR
C     WRITE (13,130) (XX(I),PHI(I)*1.D+2,I=1,NNOD)              !!!!
C     WRITE (13,130) (XX(I),PHI(I),I=1,NNOD,2)                  !!!!
C130  FORMAT (1E10.3,1E12.4)
C
C
C----------------------------------Sorbed Concentration versus node
C
      IF(NEXC.GT.0 .OR. NADS.GT.0) THEN
        IF (IOWRITE(19) .EQ. 1 .OR. IOWRITE(23) .EQ. 1) THEN
          IF (IOWRITE(19) .EQ. 1) THEN
            WRITE(24,*)
            WRITE(24,280) TIMETOT
            WRITE(24,*)
            WRITE(24,311) (NAPRI(IWCOM(J)),J=1,NWCOM)
            WRITE(24,287)
          ENDIF

          IF (IOWRITE(23) .EQ. 1) THEN
            WRITE(72,*)                                        !JDM 7/4/98
            IF (IEX .EQ. 2) THEN
              WRITE(72,314) 
            ENDIF
            IF (IEX .EQ. 1) THEN
              WRITE(72,315)                                    !JDM 7/4/98
            ENDIF
            IF (IEX .EQ. 3) THEN
              WRITE(72,330)                                     !JDM 7/4/98
            ENDIF
            WRITE(72,*)
            WRITE(72,280) TIMETOT                               !JDM 7/4/98 
            WRITE(72,*)                                         !JDM 7/4/98

            IF (IEX .EQ. 2) THEN
              WRITE(72,313) (NAEXC(J),J=1,NEXC)                 !JDM 7/4/98
            ELSE
              WRITE(72,312) (NAEXC(J),J=1,NEXC)                 !JDM 7/4/98
            ENDIF
            WRITE(72,287)                                       !JDM 7/4/98
          ENDIF
311       FORMAT('# Node      X(dm)          Y(dm)       T(C)',
     1          7x,<nwcom>(A10,3X))
312       FORMAT('# Node      X(dm)          Y(dm)       T(C)    CEC',
     1          8x,<NEXC>(A10,3X))    !JDM 7/4/98
313       FORMAT('# Node      X(dm)          Y(dm)       T(C)    TEC',
     1          8x,<NEXC>(A10,3X))    !JDM 7/4/98
314       FORMAT('# Vanselow convention (mmol/100 g soil)')
315       FORMAT('# Gaines-Thomas convention (meq/100 g soil)')
330       FORMAT('# Gapon convention (meq/100 g soil)')

287	    FORMAT('# --------------------------------------------')
280	    FORMAT('# Time ==> ',F12.3)

          NSEC1=NAQX+NMIN+NGAS
          NSEC2=NSEC1+NADS

          DO 320 I=1,NNOD,2
            CECCALC=0.0D0                                               !JDM 7/4/98
            THETA=VOLUM(I)/BALUM_D(I)                                   !JDM 7/4/98
            DO 340 J=1,NPRI
              SORP(J)=0.0
              DO 360 K=1,NEXC
                SORP(J)=SORP(J)+STQB(NSEC2+K,J,1)*X(I,K)
                IF (NAPRI(J) .EQ. NAEXC(K)) THEN                        !JDM 7/4/98
                  IF (IEX .EQ. 2) THEN
                    EXCHME(K)=X(I,K)*THETA*100.0/((1-PHI(I))*2.65)        !JDM 7/4/98
                    CECCALC=CECCALC+EXCHME(K)                         !JDM 7/4/98
                  ELSE
                    EXCHME(K)=X(I,K)*Z(J)*THETA*100.0/((1-PHI(I))*2.65)   !JDM 7/4/98
                    CECCALC=CECCALC+EXCHME(K)                         !JDM 7/4/98
                  ENDIF
                ENDIF                                                   !JDM 7/4/98
360           CONTINUE
              DO 380 K=1,NADS
                SORP(J)=SORP(J)+STQB(NSEC1+K,J,1)*D(I,K)
380           CONTINUE
              IF(J.EQ.ND) THEN
                SORP(ND)=SORP(ND)+C(I,ND)
	        ENDIF
340         CONTINUE
        
            IF (IOWRITE(19) .EQ. 1) THEN
              WRITE(24,281)I,XX(I),Y(I),T0(I),(SORP(IWCOM(J1)),
     1                     J1=1,NWCOM)
            ENDIF

            IF (IOWRITE(23) .EQ. 1) THEN
              IF (IEX .EQ. 2) THEN
                WRITE(72,288) I,XX(I),Y(I),T0(I),CECCALC,                    !JDM 7/4/98
     1                       (EXCHME(J2)/Z(nbx(J2)),J2=1,NEXC)             !JDM 7/4/98
              ELSE
                WRITE(72,288) I,XX(I),Y(I),T0(I),CECCALC,                    !JDM 7/4/98
     1                       (EXCHME(J2),J2=1,NEXC)                        !JDM 7/4/98
              ENDIF
            ENDIF
281         FORMAT(1X,I5,1x,E14.5,1X,E14.5,1X,F6.2,3x,<NWCOM>(E10.4,3X))
288         FORMAT(1X,I5,1x,E14.5,1X,E14.5,1X,F6.2,1X,F8.4,1X,               !JDM 7/4/98
     1             <NEXC>(e14.4,1X))           !JDM 7/4/98
320       CONTINUE
        ENDIF
C
C----------------------------Total # of moles of primary species in the exchanger
C
        IF (IOWRITE(28) .EQ. 1) THEN
          DO II=1,NEXC
	      EXCTOT(II)=0.0D0
          ENDDO

          DO K=1,NEXC
            DO I=1,NNOD        
              EXCTOT(K)=EXCTOT(K)+X(I,K)*VOLUM_EXC(I)
            ENDDO
	    ENDDO

          DO KK=1,NEXC
            WRITE(88,337) NAEXC(KK),EXCTOT(KK)
  337	      FORMAT ('#       exchanger (mol)   ',A20,': ',
     1              E16.9)
	    ENDDO
        ENDIF
      ENDIF

      RETURN
      END


      SUBROUTINE WRITET(IT,TIMETOT,XX,Y,LLL,volum_ini,volum_exc,balum_d
     1   	        ,VOLUM)
 
C       SUBROUTINE WRITET(IT,TIMETOT,XX,Y,LLL,volum_ini,volum_exc,balum_d,
C     1                  iwtype,niwtype)	 CBYANG MODIFIED mAR,11,2002



c *****************************************************************************
c     SUBROUTINE WRITET: This subroutine writes code results as a function of
c     timeD.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : IT
c                  : TIMETOT
c                  : XX
c                  : Y
c                  : LLL
c                  : VOLUM_INI
c                  : VOLUM_EXC
c                  : BALUM_D
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'PARAMETE.INC'
      INCLUDE 'COMMON.INC'

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
      COMMON/WRIKIN/RMIN(MNOD,MMIN)
      DIMENSION SORP(MPRI),XX(MAXP),Y(MAXP),volum_ini(maxp),
     1          volum_exc(maxp),balum_d(maxp),exchm(MPRI),VOLUM(MAXP)
      CHARACTER*15 GASEQ

C	INTEGER NODEID(NIWTYPE),LLL

      DUMMY=0.0D0

      IF (TIMETOT.EQ.0.0) THEN

C        DO J=1,NIWTYPE                                 !
C	    NODEID(J)=0									  !
C	  ENDDO											  !  cBYANG COMMMENT
                                                        !
C	  DO J=1,NIWTYPE								  !
C	    DO K=1,NWNOD								  !
C            IF (IZONEIW(IWNOD(K)) .EQ. J) THEN		  !
C               NODEID(J)=IWNOD(K)					  !
C	      ENDIF
C	    ENDDO
C          IF (IZONEIW(LLL) .EQ. J) IDNODE=NODEID(J)
C	  ENDDO

C        IF(IWTYPE .EQ. 1) THEN  !  YANG COMMENT MAR,11,2002


C
C-------------------- Total compound concentration vs. time ------------
C
          IF (IOWRITE(12) .EQ. 1) THEN
            WRITE(15,*)
            WRITE (15,336) NWCOM
            WRITE (15,335) NWNOD  !,NIWTYPE
            WRITE (15,317) (IWNOD(J), J=1,NWNOD)
            WRITE (15,*)
            WRITE(15,701) (NAPRI(IWCOM(J)),J=1,NWCOM)
            WRITE(15,704)
701         FORMAT('# Node    X(dm)      Y(dm)     T(C)     Time',6X,
     1             <NWCOM>(A10,1X))
704         FORMAT('#-----------------------------------------------')
          ENDIF

C
C-------------------- pH vs. time --------------------------------------
C
          IF(NH .GT.0) THEN
            IF (IOWRITE(14) .EQ. 1) THEN
              WRITE (16,*)
              WRITE (16,336) NPRI+NAQX+NGAS
              WRITE (16,335) NWNOD !,NIWTYPE
              WRITE (16,317) (IWNOD(J), J=1,NWNOD)
              WRITE (16,*)
              WRITE (16,113)
              WRITE (16,114)
113           FORMAT('# Node    X(dm)      Y(dm)      T(C)      Time',$,
     1               '         pH',/)
114           FORMAT('#---------------------------------------------',$,
     1               '-------------',/)
            ENDIF
          ENDIF
C
C-------------------- Mineral precipitated vs. time --------------------
C
          IF(NWMIN .GT. 0)  THEN
            IF (IOWRITE(16) .EQ. 1) THEN
              WRITE (17,*)                                                !JDM, 22/1/98
              WRITE (17,336) NWMIN
              WRITE (17,335) NWNOD !,NIWTYPE
              WRITE (17,317) (IWNOD(J), J=1,NWNOD)
              WRITE (17,*)
              WRITE (17,121) (NAMIN(IWMIN(J)),J=1,NWMIN)
              WRITE (17,122)
c
             IF(NMINKIN.GT.0) THEN
              WRITE (31,*)                                                !JDM, 22/1/98
              WRITE (31,336) NWMIN
              WRITE (31,335) NWNOD   !,NIWTYPE
              WRITE (31,317) (IWNOD(J), J=1,NWNOD)
              WRITE (31,*)
              WRITE (31,121) (NAMIN(IWMIN(J)),J=1,NWMIN)
              WRITE (31,123) (IMEQ(IWMIN(J)),J=1,NWMIN)
             ENDIF
            ENDIF
            IF (IOWRITE(25) .EQ. 1) THEN
              WRITE (27,*)                                                !jdm 13/4/98
              WRITE (27,336) NWMIN
              WRITE (27,335) NWNOD  !,NIWTYPE
              WRITE (27,317) (IWNOD(J), J=1,NWNOD)
              WRITE (27,*)
              WRITE (27,121) (NAMIN(IWMIN(J)),J=1,NWMIN)                  !jdm 13/4/98
              WRITE (27,122)                                              !jdm 13/4/98
            ENDIF
121         FORMAT('# Node    X(dm)      Y(dm)      T(C)     Time',7X,
     1               <nwmin>(A12,1x))
122         FORMAT('#----------------------------------------------')
123         FORMAT('#---------------------------------------',
     +             'Imeq=',<NWMIN>(I12,3x))
          ENDIF

C-------------------- pE vs. time --------------------------------------
C
          IF(NO2 .GT. 0) THEN
            IF(IOWRITE(18) .EQ. 1) THEN
              WRITE (19,*)
              WRITE (19,336) NPRI+NAQX+NGAS
              WRITE (19,335) NWNOD   !,NIWTYPE
              WRITE (19,317) (IWNOD(J), J=1,NWNOD)
              WRITE (19,*)
              WRITE (19,213)
              WRITE (19,214)
            ENDIF
213         FORMAT('# Node    X(dm)      Y(dm)      T(C)     Time  ',$,
     1      '      pE        Eh(V)   LogfO2',/)
214         FORMAT('#-----------------------------------------------',$,
     +      '--------------------------------',/)
          ENDIF
c
c------------------Para exchanger withe time-------------------------------
c

          IF(NEXC.GT.0 ) THEN
            IF (IOWRITE(28) .EQ. 1) THEN
              WRITE(78,*)
              WRITE(78,336) NEXC
              WRITE(78,335) NWNOD  !,NIWTYPE
              WRITE(78,317) (IWNOD(J), J=1,NWNOD)
              WRITE(78,*)
              WRITE(78,1090)(NAEXC(KK),KK=1,NEXC)
              WRITE(78,1091)
		   END IF
		END IF
1090        FORMAT('# Node    X(dm)      Y(dm)     T(C)       Time',7x,
     1              <NEXC>(a10,1x))
1091        FORMAT('#----------------------------------------------')

C
C------------------- Sorbed concentration vs. time ---------------------
C

          IF(NEXC.GT.0 .OR. NADS.GT.0) THEN
            IF (IOWRITE(20) .EQ. 1) THEN
              WRITE (29,*)
              WRITE (29,336) NWCOM
              WRITE (29,335) NWNOD  !,NIWTYPE
              WRITE (29,317) (IWNOD(J), J=1,NWNOD)
              WRITE (29,*)
              WRITE (29,1099)(NAPRI(IWCOM(J)),J=1,NWCOM)
              WRITE (29,1100)
            ENDIF
1099        FORMAT('# Node    X(dm)      Y(dm)     T(C)    Time',7x,
     1              <NWCOM>(a10,1x))
1100        FORMAT('#----------------------------------------------')
          ENDIF
C	  ENDIF   !  YANG COMMENT 


C
C-------------------- Secondary concentrations vs. time ------------
C
        IF(IOWRITE(22) .EQ. 1) THEN
C          IF(IWTYPE .EQ. 1) THEN
            NSPEC=NPRI+NAQX+NGAS
            IF (NO2 .GT. 0) THEN
              NSPEC=NSPEC+1
            ENDIF
            DO JJ=1,NPRI
              IF (NAPRI(JJ).EQ.'hco3-' .OR. NAPRI(JJ).EQ.'HCO3-') THEN
                IF (NO2 .GT. 0) NSPEC=NSPEC+2
                IF (NO2 .LE. 0) NSPEC=NSPEC+1
              ENDIF
            ENDDO
            WRITE (76,*)
            WRITE (76,336) NSPEC
            WRITE (76,335) NWNOD  !,NIWTYPE
            WRITE (76,317) (IWNOD(J), J=1,NWNOD)
            WRITE (76,*)
            WRITE (76,310) TIMETOT
            WRITE (76,*)
            WRITE (76,312)
            WRITE (76,413)
C          ELSE
C            WRITE (76,*)
C            WRITE (76,310) TIMETOT
C            WRITE (76,*)
C            WRITE (76,312)
C            WRITE (76,413)
C	    ENDIF
        ENDIF
      
	ENDIF   ! CBYANG COMMENT	    MAR 11, 2002
C
C------------------- Output vs. time for selected nodes -----------------
C
c      IF(TIMETOT .EQ. 0.0)  GO TO 500                            !JDM 22/1/98

      IF(TIMETOT .EQ. 0.0) THEN
C
C-------------------- Secondary concentrations vs. time ------------
C

        IF(IOWRITE(22) .EQ. 1) THEN
          DO JJ=1,NPRI+NAQX+NGAS                                                !JDM 22/1/98
            IF(JJ .LE. NPRI) THEN                                               !JDM 03/3/98
              IF(C(LLL,JJ).LE.0.0D0) WRITE(6,480) NAPRI(JJ),LLL
              IF(GAMTX(JJ,LLL).LE.0.0D0) WRITE(6,481) NAPRI(JJ),LLL
              WRITE(76,211) IDNODE, T0(LLL),TIMETOT,NAPRI(JJ),C(LLL,JJ),           !JDM 22/1/98
     1                      DLOG10(C(LLL,JJ)),GAMTX(JJ,LLL),                    !JDM 22/1/98
     2                      DLOG10(GAMTX(JJ,LLL)),C(LLL,JJ)*
     3                      GAMTX(JJ,LLL),                                      !JDM 22/1/98
     4                      DLOG10(C(LLL,JJ)*GAMTX(JJ,LLL))
            ELSEIF (JJ .LE. NPRI+NAQX) THEN                                     !JDM 03/3/98
              IF(C(LLL,JJ).LE.0.0D0) WRITE(6,480) NAAQX(JJ-NPRI),LLL
              IF(GAMTX(JJ,LLL).LE.0.0D0) WRITE(6,481) NAAQX(JJ-NPRI),LLL
              WRITE(76,211) IDNODE,T0(LLL),TIMETOT,NAAQX(JJ-NPRI),                 !JDM 22/1/98
     1                      C(LLL,JJ),DLOG10(C(LLL,JJ)),GAMTX(JJ,LLL),          !JDM 22/1/98
     2                      DLOG10(GAMTX(JJ,LLL)),C(LLL,JJ)*    
     3                      GAMTX(JJ,LLL),                                      !JDM 22/1/98
     4                      DLOG10(C(LLL,JJ)*GAMTX(JJ,LLL))
            ELSE
              IF(CGNODBIS(JJ-(NPRI+NAQX),LLL).LE.0.0D0) THEN
                WRITE(6,482) NAGAS(JJ-(NPRI+NAQX)),LLL
	        ENDIF
              WRITE(76,211) IDNODE,T0(LLL),TIMETOT,NAGAS(JJ-(NPRI+NAQX))
     1                      ,CGNODBIS(JJ-(NPRI+NAQX),LLL),
     1                      DLOG10(CGNODBIS(JJ-(NPRI+NAQX),LLL)),
	1                      G(LLL,JJ-(NPRI+NAQX)),CMG(JJ-(NPRI+NAQX))
            ENDIF                                                     !JDM 03/3/98
          ENDDO
          IF (NO2 .GT. 0) THEN                                        !JDM 16/11/98
            GASEQ='Hydrogen'                                          !JDM 16/11/98
            ALGH2=FLOGK(COEFH2,T0(LLL))                                 !JDM 16/11/98
            ALOGPH2=DLOG10(C(LLL,NW))-0.5*DLOG10(C(LLL,NO2))-ALGH2        !JDM 16/11/98
            WRITE(76,211) IDNODE,T0(LLL),TIMETOT,GASEQ,10**(ALOGPH2),
     1                    ALOGPH2   !JDM 16/11/98
          ENDIF                                                       !JDM 16/11/98
          DO JJ=1,NPRI                                                !JDM 16/11/98
            IF (NAPRI(JJ).EQ.'hco3-' .OR. NAPRI(JJ).EQ.'HCO3-') THEN  !JDM 16/11/98
              GASEQ='Carbon dioxide'                                  !JDM 16/11/98
              ALGCO2=FLOGK(COEFCO2,T0(LLL))                             !JDM 16/11/98
              ALOGPCO2=-PH(LLL)+DLOG10(C(LLL,JJ)*GAMTX(JJ,LLL))-            !JDM 16/11/98
     1                  DLOG10(C(LLL,NW))-ALGCO2                              !JDM 16/11/98
              WRITE(76,211) IDNODE,T0(LLL),TIMETOT,GASEQ,10**(ALOGPCO2),
     1                      ALOGPCO2     !JDM 16/11/98
              IF (NO2 .GT. 0) THEN                                          !JDM 16/11/98
                GASEQ='Methane'                                        !JDM 16/11/98
                ALGCH4=FLOGK(COEFCH4,T0(LLL))                            !JDM 16/11/98
                ALOGPCH4=-PH(LLL)+DLOG10(C(LLL,JJ)*GAMTX(JJ,LLL))+           !JDM 16/11/98
     1                    DLOG10(C(LLL,NW))-2*DLOG10(C(LLL,NO2))-ALGCH4    !JDM 16/11/98
                WRITE(76,211) IDNODE,T0(LLL),TIMETOT,GASEQ,            !JDM 16/11/98
     1                        10**(ALOGPCH4),ALOGPCH4                  !JDM 16/11/98
              ENDIF                                                    !JDM 16/11/98
            ENDIF                                                      !JDM 16/11/98
          ENDDO                                                        !JDM 16/11/98
        ENDIF
 211    FORMAT(1X,I5,2X,F6.2,2X,E11.4,2X,A15,1X,E11.4,2X,E11.4,2X, !JDM 22/1/98
     1          E12.6,2X,E11.4,2X,E11.4,2X,E11.4)                     !JDM 22/1/98
 310    FORMAT ('# Time ==> ',E11.4)
 312    FORMAT ('# Node',4X,'T(C)',5X,'Time',4X,'Species',7X,
     1 'Conc. (mol/l)',4X,
     2 'Log Conc.      Gamma      Log Gamma    Activity   Log Activity')
 413    FORMAT ('#-----------------------------------------------------
     1-----------------------------------------------------------------
     2---')
 336    FORMAT ('# Species / Minerals =======> ',I5)
 335    FORMAT ('# Total number of nodes ====> ',I5,1x,I5)
 317    FORMAT ('# Results given for nodes ==> ',
     +           <NWNOD>(I5,1X))
 480    FORMAT(/2X,'Concentration of species ',a10,' is .le. than 0',
     1             ' in node ',i5, '. WRITET')
 481    FORMAT(/2X,'Act. coefficient of species ',a10,' is .le. than 0',
     1             ' in node ',i5, '. WRITET')
 482    FORMAT(/2X,'Gas pressure of ',a10,' is .le. than 0',
     1             ' in node ',i5, '. WRITET')
      ENDIF

      IT0FLAG=0
      DO 300 INO=1,NWNOD
C        IF (TIMETOT .EQ. 0.0) THEN     !JDM 16/3/99
C	    NNG=LLL                      !JDM 16/3/99
C	    IF (IT0FLAG .EQ. 1) THEN
C	      GOTO 500
C C         ENDIF                    !JDM 16/3/99
C	  ELSE                           !JDM 16/3/99
	    IDNODE=IWNOD(INO)
          NNG=IWNOD(INO)
C	  ENDIF                          !JDM 16/3/99
C
C------------------- Total concentration vs. time -----------------------
C
        IF (IOWRITE(12) .EQ. 1) THEN
          WRITE(15,100) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1                            (U(NNG,IWCOM(I)),I=1,NWCOM)
        ENDIF
100     FORMAT(1X,I5,1X,2(E10.4,1X),1x,F6.2,1X,E11.4,1x,
     1                                  <NWCOM>(E10.4,1x))
C
C--------------------pH versus time---------------------------------------
C
        IF (NH.GT.0) THEN
          IF (IOWRITE(14) .EQ. 1) THEN
            WRITE(16,110) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,PH(NNG)
110         FORMAT(1X,I5,1X,2(E10.4,1X),1X,F6.2,1X,E11.4,5X,F7.3)
          ENDIF
        ENDIF 
C
C--------------------------------Mineral precipitation versus time
C
        IF (NWMIN.GT.0) THEN
C         WRITE (17,120) NNG,TIMETOT,(PTOT(NNG,IWMIN(I)),I=1,NWMIN)
          IF (IOWRITE(16) .EQ. 1) THEN
	      IF (KLITER .EQ. 0) THEN
              WRITE (17,120) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1            ((P(NNG,IWMIN(I))-PINIT(NNG,IWMIN(I))),I=1,NWMIN)
	      ELSE
              WRITE (17,120) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1        ((P(nng,IWMIN(J)) *volum_exc(nng)- PINIT(nng,IWMIN(J))*
     1              volum_ini(nng) )/(balum_d(nng)*1.65),J=1,NWMIN)
            ENDIF
            IF(NMINKIN.GT.0)
     1         WRITE(31,120) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1             (RMIN(NNG,IWMIN(J)),J=1,NWMIN)		 
c     1            ((P(NNG,IWMIN(I))-PINIT(NNG,IWMIN(I))),I=1,NWMIN)
          ENDIF
          IF (IOWRITE(25) .EQ. 1) THEN
            WRITE (27,120) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,         !jdm 13/4/98
     1                      (SI2BIS(I,NNG), I=1,NWMIN)                   !jdm 13/4/98
          ENDIF
120       FORMAT (1X,I5,1X,2(E10.4,1X),1X,F6.2,1X,E11.4,1X,
     1                                     <NWMIN>(E12.4,1X))
        ENDIF
C
C--------------------Concentration of secondary species and activity coefficients
C
        IF(IOWRITE(22) .EQ. 1 .AND. TIMETOT .NE. 0.0D0) THEN
          WRITE (76,*)
          WRITE (76,310) TIMETOT
          WRITE (76,*)
          WRITE (76,312)
          WRITE (76,413)
          DO JJ=1,NPRI+NAQX+NGAS                                        !JDM 22/1/98
            DO IJ=1,NNOD                                              !JDM 22/1/98
              IF(IJ.EQ.NNG) THEN                                      !JDM 22/1/98
                IF(JJ .LE. NPRI) THEN                                 !JDM 03/3/98
                  IF(C(IJ,JJ).LE.0.0D0) WRITE(6,480) NAPRI(JJ),IJ
                  IF(GAMTX(JJ,IJ).LE.0.0D0) WRITE(6,481) NAPRI(JJ),IJ
                  WRITE(76,212) IDNODE,T0(NNG),TIMETOT,NAPRI(JJ),        !JDM 22/1/98
     1                   C(IJ,JJ),DLOG10(C(IJ,JJ)),GAMTX(JJ,IJ),      !JDM 22/1/98
     2                   DLOG10(GAMTX(JJ,IJ)),C(IJ,JJ)*GAMTX(JJ,IJ),  !JDM 22/1/98
     3                   DLOG10(C(IJ,JJ)*GAMTX(JJ,IJ))                !JDM 22/1/98
                ELSEIF (JJ .LE. NPRI+NAQX) THEN                       !JDM 03/3/98
                  IF(C(IJ,JJ).LE.0.0D0) WRITE(6,480) NAAQX(JJ-NPRI),IJ
                  IF(GAMTX(JJ,IJ).LE.0.0D0) THEN
                    WRITE(6,481) NAAQX(JJ-NPRI),IJ
	            ENDIF
                  WRITE(76,212) IDNODE,T0(NNG),TIMETOT,NAAQX(JJ-NPRI),   !JDM 22/1/98
     1                   C(IJ,JJ),DLOG10(C(IJ,JJ)),GAMTX(JJ,IJ),      !JDM 22/1/98
     2                   DLOG10(GAMTX(JJ,IJ)),C(IJ,JJ)*GAMTX(JJ,IJ),  !JDM 22/1/98
     3                   DLOG10(C(IJ,JJ)*GAMTX(JJ,IJ))                !JDM 22/1/98
                ELSE
                  IF(CGNODBIS(JJ-(NPRI+NAQX),IJ).LE.0.0D0) THEN
                    WRITE(6,482) NAGAS(JJ-(NPRI+NAQX)),IJ
	            ENDIF
                  WRITE(76,212) IDNODE,T0(NNG),TIMETOT,
     1                          NAGAS(JJ-(NPRI+NAQX)),
     2                          CGNODBIS(JJ-(NPRI+NAQX),IJ),
     3                          DLOG10(CGNODBIS(JJ-(NPRI+NAQX),IJ)),
	4                          G(IJ,JJ-(NPRI+NAQX)),
     5                          CMG(JJ-(NPRI+NAQX))
                ENDIF                                                 !JDM 03/3/98
              ENDIF                                                   !JDM 22/1/98
            ENDDO                                                     !JDM 22/1/98
          ENDDO                                                       !JDM 22/1/98
          IF (NO2 .GT. 0) THEN                                        !JDM 16/11/98
            GASEQ='Hydrogen'                                          !JDM 16/11/98
            ALGH2=FLOGK(COEFH2,T0(NNG))                               !JDM 16/11/98
            ALOGPH2=DLOG10(C(NNG,NW))-0.5*DLOG10(C(NNG,NO2))-ALGH2    !JDM 16/11/98
            WRITE(76,212) NNG,T0(NNG),TIMETOT,GASEQ,10**(ALOGPH2),    !JDM 16/11/98
     1                    ALOGPH2                                     !JDM 16/11/98
          ENDIF                                                       !JDM 16/11/98
          DO JJ=1,NPRI                                                !JDM 16/11/98
            IF (NAPRI(JJ).EQ.'hco3-' .OR. NAPRI(JJ).EQ.'HCO3-') THEN  !JDM 16/11/98
              GASEQ='Carbon dioxide'                                  !JDM 16/11/98
              ALGCO2=FLOGK(COEFCO2,T0(NNG))                           !JDM 16/11/98
              ALOGPCO2=-PH(NNG)+DLOG10(C(NNG,JJ)*GAMTX(JJ,NNG))-      !JDM 16/11/98
     1                  DLOG10(C(NNG,NW))-ALGCO2                      !JDM 16/11/98
              WRITE(76,212) IDNODE,T0(NNG),TIMETOT,GASEQ,             !JDM 16/11/98
     1                      10**(ALOGPCO2),ALOGPCO2                   !JDM 16/11/98
              IF (NO2 .GT. 0) THEN                                    !JDM 16/11/98
                GASEQ='Methane'                                       !JDM 16/11/98
                ALGCH4=FLOGK(COEFCH4,T0(NNG))                         !JDM 16/11/98
                ALOGPCH4=-PH(NNG)+DLOG10(C(NNG,JJ)*GAMTX(JJ,NNG))+          !JDM 16/11/98
     1                    DLOG10(C(NNG,NW))-2*DLOG10(C(NNG,NO2))-ALGCH4     !JDM 16/11/98
                WRITE(76,212) IDNODE,T0(NNG),TIMETOT,GASEQ,           !JDM 16/11/98
     1                        10**(ALOGPCH4),ALOGPCH4                 !JDM 16/11/98
              ENDIF                                                   !JDM 16/11/98
            ENDIF                                                     !JDM 16/11/98
          ENDDO                                                       !JDM 16/11/98
        ENDIF                                                         !JDM 22/1/98
 212    FORMAT(1X,I5,2X,F6.2,2X,E11.4,2X,A15,1X,E11.4,2X,E11.4,2X,E12.6, !JDM 22/1/98
     1          2X,E11.4,2X,E11.4,2X,E11.4)                             !JDM 22/1/98

C
C---------------------------------------------------pE versus time
C
        IF (NO2.GT.0) THEN
          IF (IOWRITE(18) .EQ. 1) THEN
             ALGFO2=FLOGK(COEFO2,T0(NNG))
             ALGKEH=FLOGK(COEFEH,T0(NNG))
	       IF(C(NNG,NO2) .LE. 0.0D0) WRITE(6,470) NNG
	       IF(C(NNG,NW) .LE. 0.0D0) WRITE(6,471) NNG
             ALOGFO2X=DLOG10(C(NNG,NO2))-ALGFO2
             PE=(ALOGFO2X-4*PH(NNG)-2*DLOG10(C(NNG,NW))-ALGKEH)/4.0D0
             EH=PE*DLOG(10.0D0)*RGAS*(T0(NNG)+273.15)/FARADAY                 !JDM 03/3/98
            WRITE (19,210) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,PE,EH,
     +                     ALOGFO2X                                          !JDM 03/3/98
          ENDIF
210       FORMAT(1X,I5,1X,2(E10.4,1X),1X,F6.2,1X,E11.4,2X,F10.5,1X,F8.5,
     +           2X,F10.5)                                                   !JDM 03/3/98
        ENDIF 
470   FORMAT(/2X,'Oxygen concentration in node ',i5, 'is .le. 0.',
     1           ' WRITET')
471   FORMAT(/2X,'Water concentration in node ',i5, 'is .le. 0.',
     1           ' WRITET')


C
C---------------------------------------------Porosity versus time
C         WRITE (18,130) NNG,TIMETOT,PHI(NNG)
C         WRITE (18,130) TIMETOT,PHI(IWNOD)
C130      FORMAT (I5,1E10.3,1E12.4)
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C					   cbyang modified  11/03/2002 
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC


          IF(NEXC.GT.0) THEN
    	     IF (IOWRITE(28).EQ.1) THEN
            THETA=VOLUM(NNG)/BALUM_D(NNG)                                       !JDM 7/4/98
              DO 3601 K=1,NEXC
                  IF (IEX .EQ. 2) THEN
                     EXCHM(K)=X(NNG,K)*THETA*100.0/((1-PHI(NNG))*2.65)         !JDM 7/4/98
                   ELSE
                     EXCHM(K)=X(NNG,K)*Z(nbx(k))*THETA*100.0
     1				   /((1-PHI(NNG))*2.65)    !JDM 7/4/98
                  ENDIF
3601          CONTINUE
              IF (IEX .EQ. 2) THEN
	         WRITE(78,990)IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1          (exchm(K)/Z(nbx(k)),K=1,NEXC)
                  ELSE
	         WRITE(78,990)IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1          (exchm(K),K=1,NEXC)
              ENDIF
            ENDIF
	    ENDIF
C990         FORMAT(1X,I5,1X,2(E10.4,1X),1X,F6.2,1X,E11.4,1X,
C     1                                    <NEXC>(E10.4,1X))

990     FORMAT(I6,2F11.5,F8.2,E12.4,<NEXC>(E11.4))
	    
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc 		       
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


C---------------------------------Sorbed concentration versus time
C
        IF(NEXC.GT.0 .OR. NADS.GT.0) THEN
          IF (IOWRITE(20) .EQ. 1) THEN
            NSEC1=NAQX+NMIN+NGAS
            NSEC2=NSEC1+NADS
            DO 340 J=1,NPRI
              SORP(J)=0.0
              DO 360 K=1,NEXC
                SORP(J)=SORP(J)+STQB(NSEC2+K,J,1)*X(NNG,K)
360           CONTINUE
              DO 380 K=1,NADS
                SORP(J)=SORP(J)+STQB(NSEC1+K,J,1)*D(NNG,K)
380           CONTINUE
              IF(J.EQ.ND) SORP(ND)=SORP(ND)+C(NNG,ND)
340         CONTINUE
            WRITE (29,100) IDNODE,XX(NNG),Y(NNG),T0(NNG),TIMETOT,
     1                    (SORP(IWCOM(J1)),J1=1,NWCOM)
703         FORMAT(1X,I5,1X,2(E10.4,1X),1X,F6.2,1X,F11.4,1X,
     1                                    <NWCOM>(E10.4,1X))
          ENDIF
        ENDIF
	  IT0FLAG=1
300   CONTINUE

500   CONTINUE

      RETURN
      END


      SUBROUTINE WRITE_ITER (IT,TIME,NT,IOFLU,CPUTIME,CPUTOT)    !JDM 19/12/97
c *****************************************************************************
c     SUBROUTINE WRITE_ITER: This subroutine writes iteration information and other
c     statistics of the run.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : IT
c                  : TIME
c                  : NT
c                  : IOFLU
c                  : CPUTIME
c                  : CPUTOT
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
C---------------------------------------------------------------WRITE titles 
      IF (IOWRITE(21) .EQ. 1) THEN
        IF (IT .EQ. 0) THEN
          WRITE (39,100)
100       FORMAT(//10X,'---- Modelling Progress and iteration',
     1                 ' messages ----',        
     1    ///1X,'Meaning of variables in following table:',
     2     //1X,'  ITERFL ====> ITERations of solving FLow',
     3             ' (for unconfined aquifer or unsaturated zone)',
     4     /1X,'  ITERTR  ===> ITERations of solving TRansport',
     5     /1X,'  MAXITCH ===> MAXimum ITerations of solving',
     6                          ' whole CHemical system',
	6     /1X,'  MAXNODECH => NODe needing MAXimum number of CHemical',
     6                          ' iterations',
     7     /1X,'  AVERITCH ==> AVERage ITerations of solving',
     8                          ' whole CHemical system',
     9    /1X,'  MAXITAD ===> MAXimum ITerations of solving ADsorption',
     9    /1X,'  AVERITAD ==> AVERage ITerations of solving ADsorption')
          WRITE (39,110) NT
	    WRITE (39,*)
110       FORMAT(/'  NT=', I5, '    (Total number of time steps)' )
          WRITE (39,120)
120       FORMAT(/1X,' Step      Time    ITERFL    ITERTR   MAXITCH',
     1               ' MAXNODECH AVERITCH   MAXITAD AVERITAD',
     2           /1X,'---------------------------------------------',
     3               '--------------------------------------')
	  ENDIF
C
C---------------------------------------------------WRITE iteration messages
C
        IF(IOFLU.EQ.0 .AND. IT.GT.1)  ITERFL=0
        WRITE (39,140) IT,TIME,ITERFL,ITERTR,MAXITCH,MAXNODECH,      !JDM 16/4/99
     1                                AVERITCH,MAXITAD,AVERITAD    
140     FORMAT(1X,I5,E10.3,I10,I10,I10,I10,F9.3,I10,F9.3)             !JDM 16/4/99

      ENDIF

      CPUTOT=CPUTIME-CPUTOT                               !JDM 19/12/97

      IF (MOD(IT,10) .EQ. 0) THEN
        WRITE(*,160) IT, CPUTIME                         !JDM 19/12/97
        WRITE(*,*)
        IF (IT .NE. 0) THEN                              !JDM 17/12/97
          WRITE(*,161) CPUTOT/DFLOAT(IT)                 !JDM 17/12/97
          WRITE(*,162) DFLOAT(NT-IT)*CPUTOT/DFLOAT(IT)   !JDM 7/1/98
          WRITE(*,*)                                     !JDM 17/12/97
        ENDIF                                            !JDM 17/12/97

160     FORMAT(/2x,'Time step = ',I5,4x,'Elapsed CPU time       ==> ',  !JDM 17/12/97
     1          F12.3, ' seconds, from start')                          !JDM 17/12/97
161     FORMAT(23x,'Average iteration time ==> ',f12.3,' seconds')      !JDM 17/12/97
162     FORMAT(23x,'Finishing in about ======> ',f12.3,' seconds')
      ENDIF

      RETURN
      END


c      SUBROUTINE WRITE_MASS(IT,DT,TIME,CAUDAL,Q2,PORCIN,POR)
       SUBROUTINE WRITE_MASS(IT,DT,TIME,CAUDAL,Q2,idboc,
     1	     volum_exc,BALUM,nt)

c *****************************************************************************
c     SUBROUTINE WRITE_MASS: This subroutine calculates water and mass balances
c     in the system.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : DT
c                  : TIME
c                  : CAUDAL
c                  : Q2
c                  : PORCIN
c                  : POR
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
      COMMON/PERIOD/ TIMEINT(600), NSTEP(600),NTIMEINT   !RJ	
	DIMENSION  CAUDAL(MAXP),Q2(MAXP),SOLUTINP(MPRI),SOLUTOUT(MPRI),
     1           aaaa(mpri),volum_exc(maxp),BALUM(maxp),BALCONs(mpri),
     1	     BALCONl(mpri),ReErrT(mpri),ReErrL(mpri),  ! ReErrT(): calculate for the total mass
     1         idboc(maxp) 	                           !ReErrL(mpri): calculate for the liquid mass 
	Common/Err/ FirMassL(Mpri),FirMassS(Mpri)

	write(998,'("time is====",e15.5)')time  

C
C---------------------------------------Set variables to zero at the beginning
C
      IF (IT .EQ. 0)     THEN
        WATERINP= 0.0D0
        WATEROUT= 0.0D0
        DO 20 J=1,NPRI
          SOLUTINP(J)= 0.0D0
          SOLUTOUT(J)= 0.0D0
20      CONTINUE
      ENDIF
C---------------------------- Mass contributed by boundary and point recharge
      DO 40 I=1,NNOD
        DUM1= CAUDAL(I)*DT                
        IF (CAUDAL(I) .GT. 0.0) THEN
          WATERINP= WATERINP + DUM1
          IZONEB=IZONEBW(I)
         if(izoneb.ne.0) then
          DO 60 J=1,NPRI
            SOLUTINP(J)= SOLUTINP(J) + DUM1*UB(IZONEB,J)
60        CONTINUE
         endif
        ELSE
          if (idboc(i).ne.4) then         ! 2003-06-20
           DO J=1,NPRI
            SOLUTout(J)= SOLUTout(J) - DUM1*U(i,J)	   ! cbyang add here 2002-10-26
            enddo
            WATEROUT= WATEROUT - DUM1
          end if 
        ENDIF

c----------------------------------------------------------2003-06-20
c--------------------------for the prescribed mass flux boundary conditions
                           ! updated March 2003
         if (it.gt.0) then
           if (idboc(i).eq.3) then
	       Izoneb1=Izonebw(i)
             do j=1,npri
	        if (ub(izoneb1,j).gt.0d0) then
                 SOLUTINP(j)= SOLUTINP(j) + UB(IZONEB,j)*dt
                else
                 SOLUTout(j)= SOLUTout(j) - UB(IZONEB,j)*dt
               end if
             end do
            end if
         end if 


40    CONTINUE

	
C
C----------------------------------------- Mass contributed by areal recharge
C
      DO 140 I=1,NNOD
        DUM2= Q2(I)*DT                   ! Areal recharge
        IF (Q2(I) .GT. 0.0) THEN
          WATERINP= WATERINP + DUM2
          IZONER=IZONERW(I)
          IF(IZONER.NE.0) THEN
            DO 120 J=1,NPRI
              SOLUTINP(J)= SOLUTINP(J) + DUM2*UR(IZONER,J)
120         CONTINUE
          ENDIF
        ELSE      
            DO J=1,NPRI
              SOLUTout(J)= SOLUTout(J) - DUM2*U(I,J)
            end do 
          WATEROUT= WATEROUT - DUM2
        ENDIF
140   CONTINUE
C
C---------------------------------------------Write mass balance information 
C

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      IF (MOD(IT,NWXY) .NE. 0)  goto  299 

      DO J=1,Npri
         BALCONL(j)=0.D0
         BALCONS(j)=0.D0
      ENDDO

	! temp   modified  27/01/2002
      DO I=1,NPRI
        AAAa(I)=0.D0
	ENDDO

      DO J=1,NPRI
        DO I=1,NNOD
          AAAa(J)=AAAa(J)+BALUM(I)*U(I,J)
        ENDDO
	ENDDO
      
       do iii=1,npri
         balconL(iii)=balconL(iii)+aaaa(iii)
       enddo

c	if ((nt-it) .lt. nwxy) then ! record the Mass of solute at the last time 
c        do j=1, npri          
c	   ErsolutM(j)=aaaa(j)	 
c	  end do
c      end if 


      if(nmin.ne.0)then
       do iii=1,npri
         aaaa(iii)=0.d0
       enddo
       do ij=1,npri
        do ii=1,nnod
         do jk=1,nmin
           aaaa(ij)=aaaa(ij)+(p(ii,jk)*volum_exc(iI))*stqb(naqx+jk,ij,1)
         enddo
        enddo
       enddo

       do iii=1,npri
        balconS(iii)=balconS(iii)+aaaa(iii)
       enddo
      endif


      if(ngas.ne.0)then
       do iii=1,npri
         aaaa(iii)=0.d0
       enddo
       do ij=1,npri
        do ii=1,nnod
         do jk=1,ngas
            aaaa(ij)=aaaa(ij)+g(ii,jk)*volum_exc(iI)
     1              *stqb(naqx+nmin+jk,ij,1)
         enddo
        enddo
       enddo

       do iii=1,npri
         balconS(iii)=balconS(iii)+aaaa(iii)
       enddo

      endif

      if(nads.ne.0)then
       do iii=1,npri
         aaaa(iii)=0.d0
       enddo
       do ij=1,npri
        do ii=1,nnod
         do jk=1,nads
            aaaa(ij)=aaaa(ij)+d(ii,jk)*volum_exc(iI)
     1        *stqb(naqx+nmin+ngas+jk,ij,1)
         enddo
        enddo
       enddo

       do iii=1,npri
         balconS(iii)=balconS(iii)+aaaa(iii)
       enddo
      endif

      if(nexc.ne.0)then
       do iii=1,npri
         aaaa(iii)=0.d0
       enddo
       do ij=1,npri
        do ii=1,nnod
         do jk=1,nexc
            aaaa(ij)=aaaa(ij)+x(ii,jk)*volum_exc(iI)
     1        *stqb(naqx+nmin+ngas+nads+jk,ij,1)
         enddo
        enddo
       enddo

       do iii=1,npri
         balconS(iii)=balconS(iii)+aaaa(iii)
       enddo

      endif



       if (it .eq. 0) then 
	  do iii=1, npri
	    FirMassL(iii)=balconL(iii)
	    FirMassS(iii)=balconS(iii)
         end do
	 end if


ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!        Yang Modified  Feb 5, 2002

	if (it.ne.0) then	  ! the boudary is not output at initial time
        WATER1= WATERINP/1000.0    ! change unit to m**3
        WATER2= WATEROUT/1000.0
        IF (IOWRITE(28) .EQ. 1 ) THEN
          WRITE(88,240) WATER1
	    DO J=1,nwcom
	      WRITE(88,241) NAPRI(iwcom(J)),SOLUTINP(J)
	    ENDDO
  240     FORMAT('# Water entering (m**3)',23x,': ',e16.9)
  241     FORMAT('#  Mass entering (mol)',4x,a20,': ',e16.9)
          WRITE(88,242) WATER2
	    DO J=1,nwcom
	      WRITE(88,243) NAPRI(iwcom(J)),SOLUTOUT(J)
	    ENDDO
  242     FORMAT('#  Water leaving (m**3)',23x,': ',e16.9)
  243     FORMAT('#   Mass leaving (mol)',4x,a20,': ',e16.9)
         end if	!IF (IOWRITE(28) .EQ. 1 )
      end if   !(it.ne.0) then    

       
	   
       IF (IOWRITE(26) .EQ. 1 ) THEN  ! output total mass for each componet!ccccccccccccc 
          WRITE(28,*)
          WRITE(28,369) (NAPRI(I), I=1,Npri)
          WRITE(28,*)
369       FORMAT(25x, 'Time', 10x, <Npri>(A11,3x))


        WRITE(28,3711) Time, (BALCONL(J),J=1,Npri)
3711     FORMAT(E12.4,2x,'total solut in system=>', <npri>(E11.4,3x))
        WRITE(28,3712) TIme, (BALCONS(J),J=1,npri)
3712     FORMAT(E12.4,2x,'total solid in system=>', <npri>(E11.4,3x))
        WRITE(28,371) TIme, (BALCONs(J)+balconl(j),J=1,Npri)
371     FORMAT(E12.4,2x,'total mass in system==>', <npri>(E11.4,3x))
        WRITE(28,372)      (solutinp(J),J=1,npri)
372     FORMAT(14x,'total entering mass ==>', <npri>(E11.4,3x))
        WRITE(28,373) (solutout(J),J=1,npri)
373     FORMAT(14x,'total leaving  mass ==>',<npri>(E11.4,3x))
        write(28,*)
        WRITE(28,'("total water entering====>",f15.7)')waterinp
        WRITE(28,'("total water leaving=====>",f15.7)')waterout
        write(28,*)
c       ENDIF																!
	                                                                    !
ccccccccccccccccccccccccc For output file OUTnod.out                      !      
        do iii=1, npri
	      Deltboud=solutinp(iii)-solutout(iii)							!
            
	      if (firmassL(iii).ge.balconl(iii)) then
                FirmasLc=dabs(balconl(iii)-deltboud+
     + 			            balcons(iii)-firmasss(iii))
                firmasli=dabs(firmassl(iii))
                Summass=firmaslc+firmasli
	          Diffmass=dabs(firmasli-firmaslc)
	          ReErrL(iii)=(diffmass/summass)*200.0d0											!
               else
                FinmasL=dabs(firmassL(iii)+deltboud+
     +    	          FirmassS(iii)-balconS(iii))
                finmasfi=dabs(balconl(iii))
                Summass=finmasfi+finmasl
	          Diffmass=dabs(finmasl-finmasfi)
	          ReErrL(iii)=(diffmass/summass)*200.0d0											!
             end if 
	  end do      														!
	                                                                    !
        do iii=1, npri
	    Deltboud=solutinp(iii)-solutout(iii)							!
          TotMassi=dabs(firmassl(iii)+firmasss(iii))
	    TotMassF=dabs(balconl(iii)+balcons(iii))

          if (totmassi.ge.totmassF) then
             totmassic=dabs(totmassF-deltboud)
             Summass=totmassic+totmassi
	       Diffmass=dabs(totmassic-totmassi)
	       ReErrt(iii)=(diffmass/summass)*200.0d0											!
            else
             totmassfc=dabs(totmassi+deltboud)
             Summass=totmassfc+totmassf
	       Diffmass=dabs(totmassfc-totmassf)
	       ReErrt(iii)=(diffmass/summass)*200.0d0											!
		end if     
	  end do      														!

        if (ichkms.eq.1)  then 						!
          WRITE (28,3221)													!
          WRITE (28,3231)(NAPRI(I), min(ReErrL(i),ReErrT(I))
     +		              ,I=1,npri)					!
3221      FORMAT(//,2x,'-------Relative Error---------- %')	!
3231      FORMAT('  Total mass       ',A20,': ',f10.5)					!
        end if 															!

        if ((ichkms.eq.2) .or.(ichkms.eq.4)) then 						!
          WRITE (28,3222)													!
          WRITE (28,3232)(NAPRI(I), ReErrL(I),I=1,npri)					!
3222      FORMAT(//,2x,'-------Relative Error for Solute mass------ %')	!
3232      FORMAT('  Solute         ',A20,': ',f10.5)						!
	  end if															!
	   																	!
        if ((ichkms.eq.3) .or.(ichkms.eq.4)) then											!
          WRITE (28,3224)													!
          WRITE (28,3234)(NAPRI(I),ReErrT(i),I=1,npri)	!
3224      FORMAT(//,2x,'-------Relative Error Total mass------------ %')			!
3234      FORMAT(6x,A20,': ',f10.5)										!
	  end if															!
        write(28,*) 

	  end if	 !IF (IOWRITE(26) .EQ. 1 ) THEN 														!
c	 end if !if (it.ne.0) then																!
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
     
299   RETURN
      END






      SUBROUTINE CIEMAT_MASS(IT,DT,TIME,CAUDAL,Q2,BALUM,XX,Y)  !RJ M19/11/97
c *****************************************************************************
c     SUBROUTINE CIEMAT_MASS: This subroutine calculates water and mass balances
c     in the system.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : DT
c                  : TIME
c                  : CAUDAL
c                  : Q2
c                  : BALUM
c                  : XX
c                  : Y
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'PARAMETE.INC'
      INCLUDE 'COMMON.INC'
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
      DIMENSION  CAUDAL(MAXP),Q2(MAXP),SOLUTINP(MPRI),SOLUTOUT(MPRI)
      DIMENSION  BALUM(MAXP),BALCON(MPRI)    !RJ M19/11/97

C
C------------------ BALANCE DE MASA -- RJ M19/11/97 -------------
C
c      DO J=1,NWCOM
c        BALCON(IWCOM(J))=0.0D0
c      ENDDO
c
c      DO J=1,NWCOM
c        DO I=1,NNOD
c          BALCON(IWCOM(J))=BALCON(IWCOM(J))+BALUM(I)*U(I,IWCOM(J))
c        ENDDO
c      ENDDO

c      IF (IOWRITE(26) .EQ. 1) THEN
c        IF (IT.EQ.0) THEN
c          WRITE(28,*)
c          WRITE(28,370) (NAPRI(I), I=1,NWCOM)
c          WRITE(28,371) TIME, (BALCON(IWCOM(J)),J=1,NWCOM)
c        ELSE
c          WRITE(28,371) TIME, (BALCON(IWCOM(J)),J=1,NWCOM)
c        ENDIF
c      ENDIF
370   FORMAT(3x, '# Time', 8x, <NWCOM>(A10,3x))
371   FORMAT(E10.4,2x, <NWCOM>(E10.4,3x)) 
C
C------------------ MASS BALANCE -- RJ M19/11/97 -------------
C---------------------------------------Set variables to zero at the beginning
C
      WATER1 = 0.0D0
      IF (IT .EQ. 1) THEN
        WATERINP= 0.0D0
        WATEROUT= 0.0D0
        DO 20 J=1,NPRI
          SOLUTINP(J)= 0.0D0
          SOLUTOUT(J)= 0.0D0
20      CONTINUE
      ENDIF
C
C---------------------------- Mass contributed by boundary and point recharge
C
      IF(IT.NE.0) THEN                   !RJ M19/11/97
        DO 40 I=1,NNOD
          DUM1= CAUDAL(I)*DT
          IF (CAUDAL(I) .GT. 0.0D0) THEN
            WATERINP= WATERINP + DUM1
            IZONEB=IZONEBW(I)
           IF (izoneb .ne. 0) THEN
            DO 60 J=1,NPRI
              SOLUTINP(J)= SOLUTINP(J) + DUM1*UB(IZONEB,J)
60          CONTINUE
           ENDIF
          ELSE
            WATEROUT= WATEROUT - DUM1
            DO 80 J=1,NPRI
              SOLUTOUT(J)= SOLUTOUT(J) - DUM1*U(I,J)
80          CONTINUE
          ENDIF
40      CONTINUE
C
C----------------------------------------- Mass contributed by areal recharge
C
        DO 140 I=1,NNOD
          DUM2= Q2(I)*DT                   ! Areal recharge
          IF (Q2(I) .GT. 0.0D0) THEN
            WATERINP= WATERINP + DUM2
            IZONER=IZONERW(I)
            DO 120 J=1,NPRI
              SOLUTINP(J)= SOLUTINP(J) + DUM2*UR(IZONER,J)
120         CONTINUE
          ELSE
            WATEROUT= WATEROUT - DUM2
          ENDIF
140     CONTINUE
C
C---------------------------------------------Write mass balance information
C
        IF (IT.EQ.1) THEN
          IF (IOWRITE(8) .EQ. 1) THEN
            WATER1= WATERINP*1000.0D0                     ! change unit to cm**3
            WRITE (41,*)
            WRITE (41,113)
            WRITE (41,114)
113         FORMAT('#    Time      Water_input')
114         FORMAT('#---------------------------')
          ENDIF
        ENDIF

        IF (MOD(IT,NWTI) .NE. 0) GOTO 299
        IF (IOWRITE(8) .EQ. 1) THEN
          WATER1= WATERINP*1000.0                      ! change unit to cm**3
          WRITE(41,110) TIME,WATER1
110       FORMAT(E12.5,2X,E12.4)
        ENDIF
      ENDIF                                   !RJ M19/11/97

299   RETURN
      END
C
C-----------------------------------------------------------------------------
C
	SUBROUTINE READ_RESTART(IT,TIME0,H,T,IHEAT)
c *****************************************************************************
c     SUBROUTINE READ_RESTART: This subroutine reads restart data
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : TIME0
c                  : H
c                  : T
c                  : IHEAT
c     References   :
c     Comments     : 
c *****************************************************************************

        INCLUDE 'paramete.inc'
        INCLUDE 'COMMON.INC'
        DIMENSION  H(MAXP),T(MAXP)

      write(*,*) '   --> reading data for restarting the program'

      READ(21,*)                        ! time
      READ(21,'(E12.4)')   TIME0

      READ(21,*)                       ! Hydraulic head 
      READ(21,10)  (H(I),I=1,NNOD)  
10    FORMAT(5E12.4)

      IF(IHEAT.EQ.1)  THEN
         READ(21,*)                    ! Temperature
         READ(21,10)  (T(I),I=1,NNOD)
      END IF  

      READ(21,*)           ! Concentration of primary species 
      DO 20 I=1,NNOD
         READ(21,25)  (C(I,N),N=1,NPRI)
25       FORMAT(6E12.4)
20    CONTINUE       

      NAQT=NPRI + NAQX
      IF (NAQX .EQ. 0)  GO TO 59
      READ(21,*)           ! Concentration of secondary species
      DO 27 I=1,NNOD
         READ(21,28)  (C(I,N),N=NPRI+1,NAQT)
28       FORMAT(6E12.4)
27    CONTINUE
59    CONTINUE      
C-----------------------Calculate Total concentration of primary species 
      DO 400 L=1,NNOD
      DO 400 I=1,NPRI
	 U(L,I)=C(L,I)
	 DO 300 J=1,NAQX
	    U(L,I)=U(L,I)+STQB(J,I,1)*C(L,J+NPRI)
300	 CONTINUE
400   CONTINUE
C----------------------------------------Boundary (+ injecting) water solution
      IF(NBWTYPE .EQ. 0)  GOTO 79
      READ(21,*)      !    Boundary water concentration 
      DO 30 I=1,NBWTYPE
         READ(21,31)  (UB(I,N),N=1,NPRI)
31       FORMAT(6E12.4)
30    CONTINUE
C-------------------------------------------------Area recharge water solution
79    CONTINUE
      IF(NRWTYPE .EQ. 0)  GOTO 89
      READ(21,*)      !    Area water concentration 
      DO 32 I=1,NRWTYPE
         READ(21,33)  (UR(I,N),N=1,NPRI)
33       FORMAT(6E12.4)
32    CONTINUE
C---------------------------------------------------------------Mineral amount
89    CONTINUE
      IF(NMIN .EQ. 0)  GOTO 99
      READ(21,*)                      ! Initial mineral amount 
      DO 40 I=1,NNOD
         READ(21,45)  (PINIT(I,N),N=1,NMIN)
45       FORMAT(6E12.4)
40    CONTINUE       

ccc      DO 40 I=1,NNOD
ccc         READ(21,45)  (PTOT(I,N),N=1,NMIN)
ccc45       FORMAT(6E12.4)
ccc40    CONTINUE       
C
      READ(21,*)                      ! Current mineral amount 
      DO 50 I=1,NNOD
         READ(21,55)  (P(I,N),N=1,NMIN)
55       FORMAT(6E12.4)
50    CONTINUE       
C-------------------------------------------------------Gas partial pressure 
99    CONTINUE
      IF(NGAS .EQ. 0)  GOTO 109
      DO 140 I=1,NNOD
      DO 140 m=1,NGAS
         g(i,m)=100.0         ! Initial gas amount  
140   CONTINUE       
C
      READ(21,*)                      ! gas partial pressure 
      DO 150 I=1,NNOD
         READ(21,155)  (CGNOD(I,M),M=1,NGAS)
155       FORMAT(6E12.4)
150    CONTINUE       
C---------------------------------------------------------------Ion exchange
109   CONTINUE
      IF(NEXC .EQ. 0)  GOTO 199
      READ(21,*)                      ! CEC of ion exchange 
      READ(21,10)  (CEC(I),I=1,NNOD)
      READ(21,*)                  ! Exchange amount 
      DO 60 I=1,NNOD
         READ(21,65)  (X(I,N),N=1,NEXC)
65       FORMAT(6E12.4)
60    CONTINUE       
C-----------------------------------------------------------------Adsorption
199   CONTINUE
      IF(NADS .EQ. 0)  GOTO 299
      READ(21,*)                            ! Surface area 
      READ(21,10)  (SUPADN(I),I=1,NNOD)
      READ(21,*)                          ! Adsorption capacity 
      READ(21,10)  (TADS(I),I=1,NNOD)
      READ(21,*)                          ! Surface potential 
      READ(21,10)  (PHIP(I),I=1,NNOD)
      READ(21,*)                ! the amount of surface complexs 
      DO 70 I=1,NNOD
         READ(21,75)  (D(I,N),N=1,NADS)
75       FORMAT(6E12.4)
70    CONTINUE       
C
299   CONTINUE
      RETURN
      END


	SUBROUTINE WRITE_RESTART(IT,TIME,H,IHEAT,IOTPA,Y)
c *****************************************************************************
c     SUBROUTINE WRITE_RESTART: This subroutine writes restart data
c     in the system.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : TIME
c                  : H
c                  : IHEAT
c                  : IOTPA
c                  : Y
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
      DIMENSION  H(MAXP),Y(MAXP)

      WRITE(21,*)  '    Time :'
      WRITE(21,'(E12.4)')   TIME

      WRITE(21,*) 'Hydraulic (or pressure for unsaturated zone) head:'      
      IF (IOTPA .EQ. 2)       THEN
        DO 5 I=1,NNOD
          H(I)=H(I)-Y(I)       ! pressure head for unsaturated zone
5       CONTINUE
      ENDIF
      WRITE(21,10)  (H(I),I=1,NNOD)  
10    FORMAT(5E12.4)

      IF(IHEAT.EQ.1)  THEN
        WRITE(21,*)  '    Temperature :'
        WRITE(21,10)  (TC(I),I=1,NNOD)
      ENDIF  

      WRITE(21,*)  '    Concentration of primary species :'
      DO 20 I=1,NNOD
         WRITE(21,25)  (C(I,N),N=1,NPRI)
25       FORMAT(6E12.4)
20    CONTINUE       

      NAQT=NPRI + NAQX
      IF (NAQX .EQ. 0)  GO TO 59
      WRITE(21,*)  '    Concentration of secondary species :'
      DO 27 I=1,NNOD
         WRITE(21,28)  (C(I,N),N=NPRI+1,NAQT)
28       FORMAT(6E12.4)
27    CONTINUE
59    CONTINUE       
C----------------------------------------Boundary (+ injecting) water solution
      IF(NBWTYPE .EQ. 0)  GOTO 79
      WRITE(21,*)  '    Boundary water concentration :'
      DO 30 I=1,NBWTYPE
         WRITE(21,31)  (UB(I,N),N=1,NPRI)
31       FORMAT(6E12.4)
30    CONTINUE
C-------------------------------------------------Area recharge water solution
79    CONTINUE
      IF(NRWTYPE .EQ. 0)  GOTO 89
      WRITE(21,*)  '    Area water concentration :'
      DO 32 I=1,NRWTYPE
         WRITE(21,33)  (UR(I,N),N=1,NPRI)
33       FORMAT(6E12.4)
32    CONTINUE
C---------------------------------------------------------------Mineral amount
89    CONTINUE
      IF(NMIN .EQ. 0)  GOTO 99
      WRITE(21,*)  '    Initial mineral amount :'
      DO 40 I=1,NNOD
         WRITE(21,45)  (PINIT(I,N),N=1,NMIN)
45       FORMAT(6E12.4)
40    CONTINUE       

ccc      DO 40 I=1,NNOD
ccc         WRITE(21,45)  (PTOT(I,N),N=1,NMIN)
ccc45       FORMAT(6E12.4)
ccc40    CONTINUE       
C
      WRITE(21,*)  '    Current mineral amount :'
      DO 50 I=1,NNOD
         WRITE(21,55)  (P(I,N),N=1,NMIN)
55       FORMAT(6E12.4)
50    CONTINUE       
C-------------------------------------------------------Gas partial pressure 
99    CONTINUE
      IF(NGAS .EQ. 0)  GOTO 109
      WRITE(21,*)  '     gas partial pressure :' 
      DO 150 I=1,NNOD
         WRITE(21,155)  (CGNOD(I,M),M=1,NGAS)
155       FORMAT(6E12.4)
150    CONTINUE       
C---------------------------------------------------------------Ion exchange
109   CONTINUE
      IF(NEXC .EQ. 0)  GOTO 199
      WRITE(21,*)  '   CEC of ion exchange :'
      WRITE(21,10)  (CEC(I),I=1,NNOD)
      WRITE(21,*)  '    Exchange amount :'
      DO 60 I=1,NNOD
         WRITE(21,65)  (X(I,N),N=1,NEXC)
65       FORMAT(6E12.4)
60    CONTINUE       
C-----------------------------------------------------------------Adsorption
199   CONTINUE
      IF(NADS .EQ. 0)  GOTO 299
      WRITE(21,*)  '   Surface area :'
      WRITE(21,10)  (SUPADN(I),I=1,NNOD)
      WRITE(21,*)  '   Adsorption capacity :'
      WRITE(21,10)  (TADS(I),I=1,NNOD)
      WRITE(21,*)  '   Surface potential :'
      WRITE(21,10)  (PHIP(I),I=1,NNOD)
      WRITE(21,*)  '    ! The amount of surface complexs :'
      DO 70 I=1,NNOD
         WRITE(21,75)  (D(I,N),N=1,NADS)
75       FORMAT(6E12.4)
70    CONTINUE       

299   CONTINUE
      RETURN
      END