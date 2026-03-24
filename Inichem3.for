      subroutine init(nodewrite,volum_ini,volum_exc,volum,balum_d)
c *****************************************************************************
c     SUBROUTINE INIT: This subroutine read and initialize water compositions
c    (initial, boundary or recharge) from the input file.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado G. Zhang
c     Arguments    : NODEWRITE
c                  : VOLUM_INI
c                  : VOLUM_EXC
c                  : VOLUM
c                  : BALUM_D
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
      
      common/initial/  cguess(mpri),icon(mpri),nbim(mpri),nbig(mpri)
      common/boundvc/boundfc(30,600),nboundfc                       !vari. trans.  bound

      common/boundvc1/ ubv(mbound,mpri),iub(mbound,mpri),           !vari. solute boundary
     1                 urv(mrech,mpri),iur(mrech,mpri)
      common/boundvt/  tboundv(mbound),itbound(mbound),             !variable heat boundary
     1                 trpv(mrech),itrp(mrech),tfluxv(maxp)
      common/adsort/   xkd                                          !rj m07/04/97
      common/desin/    alamda(mpri,mpri)                            !rj 2/06/97
      common/initmin/areaminit(mnod,mmin),vfminit(mnod,mmin),       !10/nov/99 kin zh
     +    vfm(mnod,mmin),phinit(mnod)                               !10/nov/99 kin zh

      character*20 nadum(mmin),nadum2,nadum1
      character*100 label
      character*6 time_unit                                         !10/nov/99 kin zh                                  
      character*20 nagasdum(mgas),namindum(mmin)

      integer nodewrite

      dimension idum1(mexc),idum2(mexc),ICTOT(MPRI)
      dimension stqtdum(msec,mpri),vmindum(mmin),VOLUM(MAXP),
     +          BALUM_D(MAXP),volum_ini(maxp),volum_exc(maxp),
     +          ektcoefdum(msec,5),ektdum(msec),zddum(mads),
     +          stqt(msec,mpri),ektcoef(msec,5),ekt(msec),vol2(mmin)

      nodewrite=0
	strength=0.0d0
      time_unit='day'                                              !16/nov/99 kin zh 
      write(*,*) '   ==> reading chemical input data'
c
c     read control parameters of the chemical system
c
      read (1,'(a)',err=9001) label      !Title of the problem
      write (2,'(a)') label      
c
c     read debye-huckel parameters
c
      call dhparam
c
c     read aqueous species of the system
c
      read (1,'(a)',err=9002) label      !----------------------------
      write (2,'(a)') label
      read (1,'(a)',err=9002) label      !aqueous species of the system
      write (2,'(a)') label
      read (1,*,err=9002) tc2        !temp. to calculate the initial system
      write (2,8001) tc2
8001  format (1x,'Temperature: ',f6.2)
      read (1,'(a)',err=9002) label      !aqueous primary species
      write (2,'(a)') label
      read (1,'(a)',err=9012) label                !Desintegration
      write (2,'(a)') label
      read (1,*,err=9012) ndsi              !RJ 2/06/97
      write (2,776) ndsi                      !RJ 2/06/97
 776  format('Number of primary species: ',I5)
      read (1,'(a)',err=9012) label                !species
      write (2,'(a)') label

      i=0
130   continue
      i=i+1

      IF(MPRI .LT. (I-1)) THEN
        WRITE(2,35) 
        WRITE(*,35)
35      FORMAT(/1X,'*** Error: Number of primary species exceed',
     1         /1X,'maximum allowed by MPRI. - Change its given ',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'
      ENDIF

      read (1,*,err=9012) napri(i),(ALAMDA(i,ij),ij=i,ndsi)      !RJ 2/06/97

      if (napri(i).eq.'*') then                                  !RJ 4/06/97
        write (2,*) napri(i)                                     !RJ 2/06/97
      else 
        write (2,777) napri(i),(alamda(i,ij),ij=1,ndsi)          !RJ 4/06/97
777     format(1x,a10,5x,<ndsi>(f8.3,3x))                        !JDM 17/12/97  
      endif

      if (napri(i).eq.'*') then
         npri=i-1
         go to 120
      end if
      go to 130
c
c     read aqueous complexes
c
120   read (1,'(a)',err=9002) label                
      write (2,'(a)') label      
      j=0
132   continue
      j=j+1

      IF(MAQX .LT. (J-1)) THEN
        WRITE(2,45) 
        WRITE(*,45)
45      FORMAT(/1X,'*** Error: Number of secondary species exceed',
     1         /1X,'maximum allowed by MAQX. - Change its given ',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'
      ENDIF

      read (1,*,err=9002) naaqx(j)
      write (2,*) naaqx(j)

      if (naaqx(j).eq.'*') then
         naqx=j-1
         go to 122
      end if
      go to 132
122   continue
c
c     Read minerals
c
      read (1,'(a)',err=9003) label             !10/nov/99 kin zh                            
      write (2,'(a)') label                                                          
c      read (1,'(a)',err=9003) label            !mineral, imeq, idep...              
      m=0                                                                            
      nminkin=0                                 !10/nov/99 kin zh           
      nmineq=0                                  !10/nov/99 kin zh           
140   continue                                                                       
      m=m+1                                                                          
c                                                                                    
      IF(MMIN.LT.(M-1)) THEN                                                         
        WRITE(2,55)                                                                  
        WRITE(*,55)                                                                  
55      FORMAT(/1X,'*** Error: Number of minerals exceed maximum',                   
     1         /1X,'allowed by MMIN. - Change its given value in',                   
     2         /1X,'PARAMETE.INC and recompile CORE-LE',/)                           
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'                              
      ENDIF                                                                          
c
      read (1,121,err=9003) label                        !26/nov/99 kin zh
	if(label(2:2).eq.'*') namin(m)='*'                 !      .
 121  format(A100)                                       !      .
	call traname(namin(m),imeq(m),inew,label)          !      .                                                                                
c                                                        !      .
c      read (1,*,err=9003) namin(m),imeq(m)              !10/nov/99 kin zh  
c
      if(inew.ne.0) then                                 !26/nov/99 kin zh
      write (2,*) namin(m),imeq(m)                       !      . 
      else                                               !26/nov/99 kin zh
	write (2,*) namin(m)                               !      . 
	endif                                              !      .
c                                                        !      .                            
      if (namin(m).eq.'year') then                       !      .                                        
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .  
      end if                                             !      .  
c                                                        !      .
      if (namin(m).eq.'month') then                      !      .
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .
      end if                                             !      .
c                                                        !      .
      if (namin(m).eq.'day') then                        !      .
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .
      end if                                             !      .
c                                                        !      .
      if (namin(m).eq.'hour') then                       !      .
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .
      end if                                             !      .
c                                                        !      .
      if (namin(m).eq.'minute') then                     !      .
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .
      end if                                             !      .
c                                                        !      .
      if (namin(m).eq.'second') then                     !      .
      time_unit=namin(m)                                 !      .
      goto 140                                           !      .
      end if                                             !      .
c                                                        !      .
      if (namin(m).eq.'*') then                          !      .
c         nmin=m-1                                       !      .
         go to 150                                       !      .
      end if                                             !      .
                                                         !      .
      if (imeq(m).eq.0) then                             !      .
         nmineq=nmineq+1                                 !      .
       else                                              !      .
         nminkin=nminkin+1                               !      .
       endif                                             !      .
c                                                                                    
      go to 140                                          !10/nov/99 kin zh                              
c                                                                                    
150   continue                                                                       
c                                                                                    
      nmin=nmineq+nminkin                                !10/nov/99 kin zh  
c      read kinetic data from kinetics.dat                                            
      if (nminkin.gt.0) call datakin(time_unit)          !10/nov/99 kin zh  
c                                                                                    
c     read gases
c
      read (1,'(a)',err=9004) label                      !gases
      write (2,'(a)') label
      k=0
170   continue
      k=k+1
c
      IF(MGAS.LT.(K-1)) THEN
        WRITE(2,65)
        WRITE(*,65)
65      FORMAT(/1X,'*** Error: Number of gases exceed maximum',
     1         /1X,'allowed by MGAS. - Change its given value',
     2         /1X,'in PARAMETE.INC and recompile CORE-LE',/)
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'
      ENDIF
c
      read (1,*,err=9004) nagas(k)
      write (2,*) nagas(k)
      if (nagas(k).eq.'*') then
         ngas=k-1
         go to 190
      end if
      goto 170
190   continue

c      do kk=1,ngas
c        if (nagas(kk) .eq. 'oxygen') no2=kk
c      enddo
c
c     read surface complexes
c
      read (1,'(a)',err=9005) label                !surface complexes
      write (2,'(a)') label
      j=0
230   continue
      j=j+1

      IF(MADS.LT.(J-1)) THEN
        WRITE(2,75)
        WRITE(*,75)
75      FORMAT(/1X,'*** Error: Number of adsorbed species exceed',
     1         /1X,'maximum allowed by MADS. - Change its given',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'
      ENDIF

      read (1,*,err=9005) naads(j)
      write (2,*) naads(j)
      if (naads(j).eq.'*') then
        nads=j-1
        goto 220
      endif
      goto 230
220   continue
240   continue
c
c     keep values of nmin, ngas to the end of waters initialization
c
      nminold=nmin
      ngasold=ngas
c
c     stablishing initial set of stoich. coef. and logK values
c
      write (2,*)
      write (2,*) 'GENERAL CHEMICAL SYSTEM'

      call database
     +   (npri,naqx,nmin,ngas,nads,napri,naaqx,namin,nagas,naads,
     +   a0,z,ektcoef,ekt,stqt,vmin,zd)

      nsec=naqx+nmin+ngas+nads
c
c     initialization of pointer vector for primary sp. and aq. complexes
c
      do i=1,npri
         nbp(i)=i
      end do
      
      do j=1,naqx
         nbs(j)=npri+j
      end do
c
c     initialize the stoichiometric coef. and eq. constants
c
      do i=1,naqx
        eks(i)=ekt(i)
        do j=1,npri
          stqs(i,j)=stqt(i,j)
        enddo
      enddo

      nsec=naqx

      do i=1,nmin
        ekm(i)=ekt(nsec+i)
        do j=1,npri
          stqm(i,j)=stqt(nsec+i,j)
        enddo
      enddo

      nsec=nsec+nmin

      do i=1,ngas
        ekg(i)=ekt(nsec+i)
        do j=1,npri
          stqg(i,j)=stqt(nsec+i,j)
        enddo
      enddo

      nsec=nsec+ngas

      do i=1,nads
        ekd(i)=ekt(nsec+i)
        do j=1,npri
          stqd(i,j)=stqt(nsec+i,j)
        enddo
      enddo
c
c     create a permanent order for the names of aq. species 
c
      do i=1,npri
       naaqt(i)=napri(i)
      end do
      do j=1,naqx
       naaqt(npri+j)=naaqx(j)
      end do
c
c     indexing h2o, h, oh, xoh, and e- species:
c
      naqt=npri+naqx

      do i=1,naqt
        if( naaqt(i).eq.'h2o' .or. naaqt(i) .eq. 'H2O'   ) nw  = i         !11/nov/99  zh
        if( naaqt(i).eq.'h+'  .or. naaqt(i) .eq. 'H+'  ) nh  = i           !    .
        if( naaqt(i).eq.'oh-' .or. naaqt(i) .eq. 'OH-'  ) noh = i          !    .
        if( naaqt(i).eq.'e-'  .or. naaqt(i) .eq. 'E-'  ) ne  = i           !    .
        if( naaqt(i).eq.'o2(aq)' .or.naaqt(i) .eq.'O2(aq)') no2 = i        !jdm 14/11/98
        if( naaqt(i).eq.'co2(aq)'.or.naaqt(i) .eq.'CO2(aq)') nco2 = i      !lmp 11/11/99
        if( naaqt(i).eq.'h2(aq)' .or. naaqt(i) .eq. 'H2(aq)') nh2 = i      !lmp 11/11/99
        if( naaqt(i).eq.'xoh'  .or. naaqt(i) .eq. 'XOH' ) nd  = i          !    .
        if( naaqt(i).eq.'xx-'  .or. naaqt(i) .eq. 'XX-' ) nxx = i        !jdm 14/5/98 xx- is the prymary species for ion exchange
c        if( naaqt(i) .eq. 'co2(aq)') nco2= i
      enddo
c
c     read exchange cations of the system
c
      write (2,*)
      read (1,'(a)',err=9006) label  !exchange cations of the system
      write (2,'(a)') label
      read (1,'(a)',err=9006) label  !master    convention    ex.coef.
      write (2,'(a)') label
      i=0

      nsec=nsec+nads

330   continue
      i=i+1

      IF(MEXC.LT.(I-1)) THEN
        WRITE(2,85)
        WRITE(*,85)
85      FORMAT(/1X,'*** Error: Number of exchange species exceed',
     1         /1X,'maximum allowed by MEXC. - Change its given',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '    CORE-LE-2D stop. Abnormal exit: INIT'
      ENDIF

C      read (1,*,err=9006) naexc(i),idum1(i),idum2(i),ekx(i)
C      write (2,8009) naexc(i),idum1(i),idum2(i),ekx(i)
C8009  format (1x,a17,i3,11x,i3,10x,f6.2)
C
      read (1,*,err=9006) naexc(i),idum1(i),idum2(i),(aekx(i,j),j=1,4)   !rj in`
      write (2,8009) naexc(i),idum1(i),idum2(i),(aekx(i,j),j=1,4)         !rj i`
8009  format (1x,a17,i3,10x,i3,5x,4f9.4)                                !rj int`

      if (naexc(i).eq.'*') then
        nexc=i-1
        go to 320
      endif
      
      do j=1,npri
        if (napri(j).eq.naexc(i)) then
          nbx(i)=j
          do k=1,npri
            stqx(i,k)=0.0
            if (j.eq.k) stqx(i,k)=1.0
            stqt(nsec+i,k)=stqx(i,k)
          enddo
          ekt(nsec+i)=ekx(i)
          goto 335
        endif
      enddo

      do j=1,naqx
        if (naaqx(j).eq.naexc(i)) then 
          nbx(i)=npri+j
          do k=1,npri
            stqx(i,k)= stqt(nbx(i),k)
            stqt(nsec+i,k)=stqx(i,k)
          enddo 
          ekt(nsec+i)=ekx(i)
          go to 335
        endif
      enddo

335   continue
      if (z(nbx(i)) .le. 0.0) then
        write (*,336)
336     format(/1x,'*** Error: For the time being, only cation',
     1         /1x,'exchange can be performed with CORE-LE. You',
     2         /1x,'have selected either a neutral species or',
     3         /1x,'an anion for exchange. Correct it.',/)
        stop '    CORE-LE-2D stop. Abnormal exit: INIT'
      endif

      if (idum1(i) .eq. 1 .and. nx .ne. 0) then
        write (*,337)
337     format(/1x,'*** Error: For the time being, only primary',
     1         /1x,'cation species can participate of ion exchange',
     2         /1x,'in CORE-LE. You selected a non primary species',
     3         /1x,'to be exchanged. Correct it.',/)
        stop '    CORE-LE-2D stop. Abnormal exit: INIT'
      endif 

      if (idum1(i) .eq.1. and. nx .eq. 0) then
        nx=i
        iex=idum2(i)
      endif
      goto 330

320   continue
      do i=1,nexc
        if (idum2(i).ne.iex) write(*,*) 'Convention index assumed= ',iex
      enddo 

      nsec=nsec+nexc
c
c     assign the general chemical parameters to the first basis
c
      nbas=1
      do i=1,npri
        nbb(i,1)=nbp(i)
      enddo
      
      do i=1,naqx
        nbb(npri+i,1)=nbs(i)
      enddo

c      do i=1,nexc
c        nbxb(i,1)=nbx(i)
c      end do

      do j=1,nsec
        do i=1,npri
          stqb(j,i,1)=stqt(j,i)
        enddo
        ekb(j,1)=ekt(j)
        do k=1,5
          ekcoefb(j,k,1)=ektcoef(j,k)
        enddo
      enddo

      nwb(1)  = nw
      nhb(1)  = nh
      nohb(1) = noh
      neb(1)  = ne
      ndb(1)  = nd
c      nxb(1)=nx

      do k=1,nnod
        ibas(k)=1
      enddo   
c
c     read the initial water composition
c
      read (1,'(a)',err=9007) label
      write (2,'(a)') label
      read (1,'(a)',err=9007) label                   !water types
      write (2,'(a)') label      
      read (1,*,err=9001) niwtype,nbwtype,nrwtype     !number of initial, boundary and recharge waters
      write (2,8013) niwtype
      write (2,8014) nbwtype
      write (2,8015) nrwtype
8013  format (1x,'Number of initial water types                ==> ',i3)
8014  format (1x,'Number of boundary (+ injecting) water types ==> ',i3)
8015  format (1x,'Number of area recharge-water types          ==> ',i3)

      nnn=niwtype+nbwtype+nrwtype

      IF (IRESTART .EQ. 1)  GOTO 989

      IF(MBOUND.LT.NBWTYPE) THEN
        WRITE(2,95) 
        WRITE(*,95) 
95      FORMAT(/1X,'*** Error: Number of boundary waters exceed',
     1         /1X,'maximum allowed by MBOUND. - Change its given',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'               !JDM 15/1/98
      ENDIF

      IF(MRECH.LT.NRWTYPE) THEN
        WRITE(2,25) NRWTYPE
        WRITE(*,25) NRWTYPE
25      FORMAT(/1X,'*** Error: Number of recharge waters exceed',
     1         /1X,'maximum allowed by MRECH. - Change its given',
     2         /1X,'value in PARAMETE.INC and recompile CORE-LE',/)
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'               !JDM 15/1/98
      ENDIF

      MAXITCH  = 0        ! Maximum iterations of solving whole chemistry
      AVERITCH = 0.0
      COUNTCH  = 0.0

      do 300 ii=1,nnn
        read (1,*,err=9007) iwtype, tc2, ITC2
        write (2,*)
        write (2,8012) ii
        write (2,8011) tc2,ITC2
8012    format(1x, 'Water type                                   ==> ',
     1         i3)
8011    format(1x, 'Water temperature (C)                        ==> ',
     1         f7.2,
     1        /1x, 'Code of piecewise function (for input water) ==> ',
     1         I5)
        read (1,'(a)',err=9007) label
        write (2,'(a)') label

        CGUESS2= 0.D0                  !RJ 
        CTOT2  = 0.D0                      !RJ
        ncount = 0
        ifredox= 0

290     continue 
        read (1,*,err=9007) nadum2,icon2,cguess2,ctot2,nadum1,ICTOT2
        write (2,8005) nadum2,icon2,cguess2,ctot2,nadum1,ICTOT2
8005    format (1x,a8,3x,i1,5x,e10.3,3x,e10.3,3x,a12,1x,I8)
        if (nadum2.eq.'*') goto 275
        do j=1,npri
          if (napri(j) .eq. nadum2) then
            icon(j)=icon2
            cguess(j)=cguess2
            tt(j)=ctot2
            ICTOT(J)=ICTOT2
            nadum(j)=nadum1
            ncount=ncount+1
            goto 280
          endif
        enddo
280     goto 290

275     if (ncount .ne. npri) then
          write(*,276) IWTYPE
          write(2,276) IWTYPE
276       format('*** Error. The number of primary species read ',
     1           'for water number ',i4,' is less than the number',
     2           'of primary species defined in the problem')
          stop '          CORE-LE-2D stop. Abnormal exit: INIT'
        endif
c
c --------------------If not initializing boundary and recharge solutions
c
        if (inibound.eq.0 .and. ii.gt.niwtype ) then
          do j=1,npri
            u2(j)=tt(j)
          enddo
          if (ii.le.niwtype+nbwtype) go to 111
          if (ii.gt.niwtype+nbwtype) go to 112
        endif
c
c     count mineral and gas constraints
c
       im=0                                                 !rj m tianfu
       ig=0                                                 !rj m tianfu

        do i=1,npri
c       if (cguess(i).le.0.0d0.and.nadum2.ne.'xoh') then
c         write(*,*) 'error reading species and zone=',napri(i),iwtype
c         stop
c       endif

        if (icon(i).eq.4) then
          ifmineq=0
          if (nminold.eq.0) then
            write (2,7753) napri(i)
            write (*,7753) napri(i)
	      stop 'CORE-LE-2D stop. Abnormal exit: INIT'
          endif

          do jj=1,nminold
            if (nadum(i) .eq. namin(jj)) then
             ifmineq=1
             imin=jj   ! here cbyang modified Jan 25 2004
            end if 
          enddo

          if (ifmineq.ne.1) then
            write (2,7753) napri(i)
            write (*,7753) napri(i)
	      stop 'CORE-LE-2D stop. Abnormal exit: INIT'
          endif
          im=im+1 
          nbim(i)=imin    ! cbyang here Jan 25 2004
          namindum(im)=nadum(i)
        endif

        if (icon(i).eq.5) then
          ifgaseq=0
          if (ngasold.eq.0) then
            write (2,7753) napri(i)
            write (*,7753) napri(i)
	      stop 'CORE-LE-2D stop. Abnormal exit: INIT'
          endif

          if (nadum(i) .eq. 'o2(g)') ifredox=1
          do jj=1,ngasold
            if (nadum(i) .eq. nagas(jj)) then
              ifgaseq=1
              igi=jj 
            end if 
          enddo
         
          if (ifgaseq.ne.1) then
            write (2,7753) napri(i)
            write (*,7753) napri(i)
	      stop 'CORE-LE-2D stop. Abnormal exit: INIT'
          endif
          ig=ig+1
          nbig(i)=igi   ! cbyang here Jan 25, 2003
          nagasdum(ig)=nadum(i)
        endif

      enddo

c      nmin=im              !rj m tianfu
c      ngas=ig              !rj m tianfu
c      im=0              !rj m tianfu
c      ig=0              !rj m tianfu

      nadsdum=0
c
c     the special case of redox: o2(g) is needed for nrinit
c
c      do jj=1,ngasold
c        if (nagas(jj) .eq. 'o2(g)' .and. ifredox.eq.0) then
c          ngas=ngas+1
c          nagasdum(ngas)='o2(g)'
c        endif 
c      enddo

      if(im.eq.0.and.ig.eq.0) goto 129              !rj m tianfu
c
c     stablishing initial concentrations from constraints
c
      call database (npri,naqx,nmin,ngas,nadsdum,napri,naaqx,namin,        !jdm 13/2/98
     +    nagas,naads,a0,z,ektcoefdum,ektdum,stqtdum,vmindum,zddum) !jdm 13/2/98

c      call database (npri,naqx,nmin,ngas,nadsdum,napri,naaqx,namindum,
c     +    nagasdum,naads,a0,z,ektcoefdum,ektdum,stqtdum,vmindum,zddum)

c
c     initialize the stoichiometric coef. and eq. constants
c        do i=1,nmin              !rj m tianfu

      do i=1,im                 !rj m tianfu
        ekm(i)=ektdum(naqx+i)
        do j=1,npri
          stqm(i,j)=stqtdum(naqx+i,j)
        enddo
      enddo
c        do i=1,ngas              !rj m tianfu
      do i=1,ig              !rj m tianfu
        ekg(i)=ektdum(naqx+nmin+i)
        do j=1,npri
          stqg(i,j)=stqtdum(naqx+nmin+i,j)
        enddo
      enddo

129   continue                 !rj m tianfu
c
c     first guess
c
      kk=0
      if (nd .ne. 0) then                               !JDM 2/1/98
        if (cguess(nd).le.0.0d0) cguess(nd)=1.0d-10
      endif                                             !JDM 2/1/98

      do i=1,npri
        cp(i)=cguess(i)
        ct(i)=cguess(i)
        if (icon(i).eq.5) then
          kk=kk+1
          cginit(kk)=tt(i)
        endif
      enddo

      do j=1,naqx
        cs(j)=0.0d0
        ct(npri+j)=0.0d0
      enddo

      do n=1,nnod                        !jdm 16/3/99  Identify nodes belonging to different initial waters
       if (izoneiw(n).eq.iwtype) then    !jdm 16/3/99
         nodewrite=n                     !jdm 16/3/99
	  endif                            !jdm 16/3/99
	enddo                              !jdm 16/3/99

      call nrinit(nodewrite)

      strength=vecstr(nodewrite)         !jdm 16/3/99

      do j=1,naqx               !jdm
        csinit(j)=cs(j)         !jdm
      enddo                     !jdm

      IF(ITERCH .GT. MAXITCH) MAXITCH=ITERCH
      AVERITCH=AVERITCH+FLOAT(ITERCH)
      COUNTCH=COUNTCH+1.0
c
c     go to boundary waters
c
      if (ii.gt.niwtype .and. ii.le.niwtype+nbwtype) go to 111
      if (ii.gt.niwtype+nbwtype) go to 112
c
c     assign water parameters to each node
c     c= conc. of all aqueous species (mol/dm3 sol); u= total solute
c
      do n=1,nnod
       if (izoneiw(n).eq.iwtype) then 
         do i=1,npri
           c(n,i)=cp(i)
           u(n,i)=u2(i)
         enddo
         do j=1,naqx
          c(n,npri+j)=cs(j)
         enddo
         do kk=1,nmin
           if (si2(kk) .le. 0.0d0) write(6,780) namin(kk)    !jdm 17/6/99
           si2bis(kk,n)=dlog10(si2(kk))                           !jdm 17/6/98
         enddo                                                    !jdm 17/6/98

         ph(n)=ph2
         t0(n)=tc2
         tc(n)=tc2                                 !jdm 6/5/98
	   vecstr(n)=strength
        endif
      enddo

      write (*,797) ii
c      write (2,797) ii
  780 format(/2X,'IAP/K of ',a15,' is less or equal to 0. INIT')
  797 format(/2X,'Initial water succesfully initialized  ! ==> ',i2)

C      call writet(it,time,xx,y,nodewrite,volum_ini,volum_exc,balum_d,
C     1            iwtype,niwtype)                                             !jdm 16/3/99
                !  CBYANG MODIFIED mAR 11,2002

      goto 300
c
c     boundary waters
c
111   continue
      nnb=ii-niwtype
      
      do i=1,npri
        ub(nnb,i)=u2(i)
        IUB(NNB,I)=ICTOT(I)
      enddo
      tbound(nnb)=tc2

      if (inibound .ne. 0) then
        write (*,798) ii
  798   format(/2X,'Boundary water succesfully initialized ! ==> ',i2)
      endif

      goto 300
c
c     recharge waters
c
112   continue
      nnr=ii-(niwtype+nbwtype)
      do i=1,npri
        ur(nnr,i)=u2(i)
        IUR(NNB,I)=ICTOT(I)
      enddo
      trp(nnr)=tc2

      if (inibound .ne. 0) then
        write (*,799) ii
  799   format(/2X,'Recharge water succesfully initialized ! ==> ',i2)
      endif

300   continue

      AVERITCH=AVERITCH/COUNTCH
c
c     restitute nmin, ngas of the system
c
      nmin=nminold
      ngas=ngasold
c
c     types of mineral zones
c
      write (2,*)                                                                                
      read (1,'(a)',err=9008) label                !---------------------                        
      write (2,'(a)') label                                                                      
      read (1,'(a)',err=9008) label                !mineral  zones                               
      write (2,'(a)') label                                                                      
      read (1,*,err=9008) nmtype                   !number of mineral zones                      
      write (2,8016) nmtype                                                                      
8016  format (1x,'Total number of mineral zones= ',i3)                                           
      if (nmtype.eq.0) then                                                                      
        read (1,*,err=9008) imtype                                                               
        write (2,8006) imtype                                                                    
        read (1,'(a)',err=9008) label                                                            
        write (2,'(a)') label                                                                    
        read (1,*,err=9008) nadum2,voldum                                                        
        write (2,8007) nadum2,voldum                                                             
        go to 401                                                                                
      end if                                                                                     
                                                                                                 
      do 400 i=1,nmtype                                                                          
C24/7/96 Initialize vol2 and aream2                  !10/nov/99 kin zh                           
        do m=1,nmin                                  !      .                                    
          vol2(m)=0.0                                !      .                                    
          aream2(m)=0.0                              !      .                                    
        enddo                                        !10/nov/99 kin zh                           
        read (1,*,err=9008) imtype                                                               
        write (2,8006) imtype                                                                    
8006    format (1x, 'MINERAL ZONE= ',i3)                                                         
        read (1,'(a)',err=9008) label                                                            
        write (2,'(a)') label                                                                    
c
620     read (1,618,err=9008) label
618     format(a100)
  	  call traname2(inew,nadum2,voldum,areamdum,label)  !26/nov/99 kin zh
c                         
        if(inew.eq.0) then                           !26/nov/99 kin zh
        write (2,8118) nadum2,voldum                 !10/nov/99 kin zh                           
        else
        write (2,8007) nadum2,voldum,areamdum        !10/nov/99 kin zh                           
        endif
8007    format (1x,a12,2(f10.5,6x))
8118    format (1x,a12,f10.5)                        !26/nov/99 kin zh                                                                   
c
        if (nadum2.eq.'*') go to 630                                                             
        do m=1,nmin                                                                              
          if (namin(m).eq.nadum2) then                                                           
            vol2(m)=voldum                                                                       
            aream2(m)=areamdum                       !10/nov/99 kin zh                           
            volmintot=volmintot+vol2(m)              !10/nov/99 kin zh                           
          endif                                                                                  
        enddo                                                                                    
      go to 620                                                                                  
630   continue                                                                                   
c                                                                                                
c     assign mineral zone parameters to the nodes                                                
c     si=saturation index; p= mol min/dm3 sol; aream= dm2 mineral/dm3 sol                                
c                                                                                                
      do n=1,nnod                                                                                
        if (izonem(n).eq.imtype) then                                                            
          do m=1,nmin                                                                            
            IF(IOTPA2.NE.2)p(n,m)= vol2(m)/phi(n)/vmin(m)                  !jdm 03/3/98          
            IF(IOTPA2.EQ.2)p(n,m)= vol2(m)*BALUM_D(n)/VOLUM(n)/vmin(m)	 !jdm 03/3/98          
            pinit(n,m)=p(n,m)                                                                    
            aream(n,m)=aream2(m)*phi(n)                                    !10/nov/99 kin zh     
            areaminit(n,m)=aream(n,m)                                      !      .              
            vfm(n,m)=vol2(m)/volmintot*(1.0d0-phi(n))                      !      .              
            vfminit(n,m)=vfm(n,m)                                          !10/nov/99 kin zh     
          enddo                                                                                  
          phinit(n)=phi(n)                                                 !10/nov/99 kin zh     
        endif                                                                                    
      enddo                                                                                      
400   continue                                                                                   
c
c     valor de Kd      !RJ M07/04/97
c
401   read (1,'(a)',err=9011) label 
      write (2,'(a)') label                         !RJ M07/04/97

C      DO II=1,NPRI
        read (1,*,err=9011) label                   !valor de Kd      !RJ M07/04/97
        write (2,'(a)') label                       !RJ M07/04/97
        read (1,*,err=9011) xkd                     !RJ M07/04/97
        write (2,9999) xkd                          !RJ M07/04/97
C      ENDDO

9999  format (1x,'Kd = ',f7.5,1x)          !RJ M07/04/97
c
c     types of gas zones
c
498   continue

      do ii=1,ngas                             !jdm 4/11/98
        cg(ii)=0.0d0                           !jdm 4/11/98
      enddo                                    !jdm 4/11/98

	do i=1,nnod                              !jdm 4/11/98
        do j=1,ngas                            !jdm 4/11/98
          g(i,j)=0.0d0                         !jdm 4/11/98
          cgnod(i,j)=0.0d0                     !jdm 4/11/98
        enddo                                  !jdm 4/11/98
      enddo                                    !jdm 4/11/98

      write (2,*)
      read (1,'(a)',err=9018) label              !---------------------
      write (2,'(a)') label
      read (1,'(a)',err=9018) label              !gas zones
      write (2,'(a)') label
      read (1,*,err=9018) ngtype             !number of gas zones 
      write (2,917) ngtype
917   format (1x,'Total number of gas zones= ',i3)

      if (ngtype .eq. 0) then
        read (1,*,err=9018) igtype
        write (2,905) igtype
        read (1,'(a)',err=9018) label
        write (2,'(a)') label
        read (1,*,err=9018) nadum2,voldum
        write (2,*) nadum2,voldum
        goto 499
      endif

      do 403 i=1,ngtype
        read (1,*,err=9018) igtype
        write (2,905) igtype
905     format (1x, 'Gas zone= ',i3)
        read (1,'(a)',err=9018) label
        write (2,'(a)') label
621     read (1,*,err=9018) nadum2,voldum
        write (2,*) nadum2,voldum
        if (nadum2.eq.'*') goto 631
        do m=1,ngas
          if (nagas(m) .eq. nadum2) then
            cg(m)=voldum
          endif
        enddo
        goto 621
631     continue

c
c     assign gas zones parameters to the nodes
c     si=saturation index; g=initial gas amount, cg=gas partial p (bar)
c
        do n=1,nnod
          if (izoneg(n).eq.igtype) then
            do m=1,ngas
CC            g(n,m)= cg(m)*(1-phi(n))/phi(n)/vmin(m)
              if (cg(m) .ne. 0.0d0) then               !jdm 3/11/98
                g(n,m)= 100.0
                cgnod(n,m)=cg(m)
              endif                                    !jdm 3/11/98
            enddo
          endif
        enddo
403   continue
c
c     initial surface adsorption zones
c
499   continue
      read (1,'(a)',err=9009) label 
      write (2,'(a)') label
      read (1,*,err=9009) label                            !initial zones of adsorption
      write (2,'(a)') label
      read (1,*,err=9001) ndtype                           !number of sorption zones
      write (2,8017) ndtype
8017  format (1x,'Total number of adsorption zones= ',i3)
      read (1,'(a)',err=9009) label                        !zone,ex. capacity, rock density
      write (2,'(a)') label

      IF(NADS .GT. 0)  THEN
        MAXITAD=0                                          ! Maximum iterations of solving adsorption
        AVERITAD=0.0
        COUNTAD=0.0
      ENDIF

      do 700 k=1,ndtype
        read (1,*,err=9009) idtype,sadsdum,tads2
        write (2,8008) idtype,sadsdum,tads2
8008    format (1x,i3,11x,1e7.2,15x,1e7.2)
c
c       assign adsorption parameters to each node
c
        do 695 n=1,nnod
c
c       change of units of surface: m2/kg solid to dm2/dm3 sol
c       1-phi(n)= Vol solid/Vol tot
c
        if (iotpa2 .ne. 2) supadn2=sadsdum*1.0d+2*2.65*
     +                                               (1.0-phi(n))/phi(n)
        if (iotpa2 .eq. 2) supadn2=sadsdum*1.0d+2*2.65*
     +                                  (1.0-phi(n))*balum_d(n)/volum(n)       !jdm 03/3/98

c
c       conc. initial ads. complexes (mol/dm3 sol), phi2 actualized each iter.
c
         if (izoned(n).eq.idtype) then
           tads(n)=tads2
           if (tads2 .eq. 0.0)  then
             do j=1,nads
               d(n,j)=0.0
             enddo
             go to 695
           endif
           do i=1,npri
             cp(i)=c(n,i)
           enddo

           call dh(nodewrite)
c
c     Calculate initial guess of XOH
c
           PHIP2=0.0                    ! initial guess of potential term
C
           do 805 j=1,nads
             cd(j)= -ekd(j)
             do 350 ipr=1,npri
               if(ipr.eq.nd)  go to 350
               cd(j)=cd(j)+stqd(j,ipr)*(dlog(cp(ipr))+dlog(gamp(ipr)))
350          continue
             cd(j)=exp(cd(j))
805        continue
           SUMCDD=0.0
           DO 815 j=1,NADS
             SUMCDD = SUMCDD + CD(j)
815        CONTINUE
           CP(ND) = TADS2/(1.0+SUMCDD)

           call adsorption(it)

           IF(ITERAD.GT.MAXITAD)  MAXITAD=ITERAD
          
           AVERITAD=AVERITAD+FLOAT(ITERAD)
           COUNTAD=COUNTAD+1.0

           do j=1,nads
             d(n,j)=cd(j)
           enddo
           
           c(n,nd)=cp(nd)
           u(n,nd)=cp(nd)
           supadn(n)=supadn2
           phip(n)=phip2new
         endif
695      continue

700   continue

      IF(NDTYPE.GT.0)  AVERITAD=AVERITAD/COUNTAD
c
c     initial zones of cation exchange
c
      read (1,'(a)',err=9010) label  !------------------------------
      write (2,'(a)') label
      read (1,'(a)',err=9010) label  !initial zones of cation exchange
      write (2,'(a)') label
      read (1,*,err=9001) nxtype !number of exchange zones    
      write (2,8018) nxtype
8018  format (1x,'Total number of cation-exchange zones= ',i3)
      read (1,'(a)',err=9010) label  !zone,ex. capacity, rock density
      write (2,'(a)') label
      
      do 800 k=1,nxtype
C        read (1,*,err=9010) ixtype, cec2
C        write (2,8010) ixtype,cec2
C8010    format (1x,i3,11x,f5.2)
c       -------------- rj inter ------------
        read (1,*,err=9010) ixtype     ! rj inter
        write (2,8065)  ixtype        !rj inter
        cec2=0.d0                     ! rj inter
        ind_c=1                       !rj inter
        do iij=1,nexc
           read(1,*,err=9010) naexc2(iij),ceca(iij)        !rj inter
           write (2,8066)  naexc2(iij),ceca(iij)
           if(naexc2(iij).ne.naexc(iij))then
             write(6,*)' CHECK ORDER OF EXCHANGE CATIONS'
             STOP
           endif
           cec2=ceca(iij)+cec2
        enddo

        if(iex.eq.1)then               !rj inter
          do ii=1,nexc                 !rj inter
             ceca(ii)=ceca(ii)/cec2    !rj inter
          enddo                        !rj inter
        endif                          !rj inter

c       -------------- rj inter ------------
8065  format (1x,i3)
8066  format (1x,a20,11x,f6.3)
8010    format (1x,i3,11x,f5.2)
c
c       assign exchange parameters to each node
c
        do 795 n=1,nnod
          if (izonex(n).eq.ixtype) then
            cec(n)=cec2 
            if (cec2 .eq. 0.0) then
              do j=1,nexc
                x(n,j)=0.0
              enddo
              go to 795
            endif

c           for chemistry, and non saturated conditions, it is passed the volumetric
c           water content ( volum(n)/balum_d(n) ) instead the total porosity (phi(n) 
c           or phi2)

c            phi2=phi(n)

          if (iotpa2 .eq. 2) phi2=volum(n)/balum_d(n)   !jdm 03/3/98
            if (iotpa2 .ne. 2) phi2=phi(n)
            phi3=phi(n)
            do i=1,naqt
              ct(i)=c(n,i)
            enddo
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

	      call dh(n)   ! CB. yang add here 26-01-2002

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
            call cx_ct(n)

            do j=1,nexc
              x(n,j)=cx(j)
            enddo
          endif
795     continue

800   continue
      ind_c=0           !rj inter

      read (1,'(a)') label                !-------------
      write (2,'(a)') label
      read (1,*) nadum2               !end
c      write (2,*) label

      if (nadum2.eq.'end') then
        write (*,332)
        write (2,332)
332     FORMAT(/,4x,'==> read data complete',/)
      endif
      REWIND (UNIT=1)
989   CONTINUE
c----------initialization of activity coefficients 10/nov/99  zh--------------  
c                                                                                 
       do i=1,npri+naqx+ngas                         !10/nov/99  zh                                              
	 do j=1,nnod                                                              
	    gamtx(i,j)=1.0                             !      .       
	 enddo                                                                    
	 enddo                                         !10/nov/99  zh                           
c                                                                                 
c-------------------------------------------------------------------------------  
c                                                                                 
      RETURN

7753  format (/, 1x, 'Constraint not defined in the system,
     +                Species= ',a20)

9001  write(*,*) '*** Error reading chemical control parameters'
      write(2,*) '*** Error reading chemical control parameters'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'               !JDM 15/1/98
9002  write(2,*) '*** Error reading aqueous species of the system'
      write(*,*) '*** Error reading aqueous species of the system'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'               !JDM 15/1/98
9003  write(*,*) '*** Error reading minerals of the system'
      write(2,*) '*** Error reading minerals of the system'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9004  write(*,*) '*** Error reading gases of the system'
      write(2,*) '*** Error reading gases of the system'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9005  write(*,*) '*** Error reading surface complexes of the system'
      write(2,*) '*** Error reading surface complexes of the system'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9006  write(*,*) '*** Error reading exchangeble cations of the system'
      write(2,*) '*** Error reading exchangeble cations of the system'
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9007  write(*,*) '*** Error reading initial water zone=',iwtype
      write(2,*) '*** Error reading initial water zone=',iwtype
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9008  write(*,*) '*** Error reading initial mineral zone=',imtype
      write(2,*) '*** Error reading initial mineral zone=',imtype
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9018  write(*,*) '*** Error reading initial gas zone=',imtype
      write(2,*) '*** Error reading initial gas zone=',imtype
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9009  write(*,*) '*** Error reading initial surface adsorption zone ==>'
     1            ,idtype
      write(2,*) '*** Error reading initial surface adsorption zone ==>'
     1            ,idtype
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9010  write(*,*) '*** Error reading initial cation exchange zone ==>',
     1            ixtype
      write(2,*) '*** Error reading initial cation exchange zone ==>',
     1            ixtype
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9011  write(*,*) '*** Error reading Kd value'                                    !RJ M07/04/97
      write(2,*) '*** Error reading Kd value'                                    !RJ M07/04/97
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9012  write(*,*) '*** Error reading desintegration parameters'                !RJ M02/06/97
      write(2,*) '*** Error reading desintegration parameters'                !RJ M02/06/97
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 15/1/98
9013  write(*,*) '*** Error: Trying to fix a gas pressure with a gas 
     1not given'                                                                !JDM 21/10/98
      write(2,*) '*** Error: Trying to fix a gas pressure with a gas 
     1not given'                                                                !JDM 21/10/98
        STOP '          CORE-LE-2D stop. Abnormal exit: INIT'                   !JDM 21/10/98

      END

      subroutine nrinit(nodewrite)
c *****************************************************************************
c     SUBROUTINE NRINIT: This subroutine call the initial Newton-Raphson procedure
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by:
c     Arguments    : NODEWRITE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
      common/newton/amat(mtot,mtot),bmat(mtot),nmat

      dimension indx(mtot)

      facmax=0.5
      icount=0

   10 continue
C
C------------------Recovery DGAMP and DGAMS to zero for new type of water
C
      do i=1,npri
        do j=1,npri
           dgamp(i,j)=0.0d0
        enddo
      enddo

      do i=1,naqx
        do j=1,npri
           dgams(i,j)=0.0d0
        enddo
      enddo

      if (iowrite(29) .eq. 1) then
        OPEN(UNIT=50,FILE='Log1.out',STATUS='unknown')
      endif
      if (iowrite(30) .eq. 1) then
        OPEN(UNIT=51,FILE='Log2.out',STATUS='unknown')
      endif
C      if (iowrite(31) .eq. 1) then
C        OPEN(UNIT=52,FILE='Log3.out',STATUS='unknown')
C      endif

      do 800  k=1,maxitpch
        iterch=k
        call cheminit(nodewrite)
        call jacobinit
        call ludcmp (amat,nmat,mtot,indx,d)
        call lubksb (amat,nmat,mtot,indx,bmat)
c
c       actualizing unknowns and convergence criteria
c
        errmax=0.0

        do 350 i=1,npri
          errx=bmat(i)/cp(i)
          if (dabs(errx) .gt. errmax) errmax=dabs(errx)
350     continue

        if (errmax .gt. facmax) then
          do 360 i=1,npri
            bmat(i)= bmat(i)*facmax/errmax
360       continue
        endif

        do 370 i=1,npri
          cp(i)=cp(i)+bmat(i)
370     continue

C        if (iowrite(29) .or. iowrite(30) .or. iowrite(31) .eq. 1) then
        if (iowrite(29) .or. iowrite(30) .eq. 1) then
          if (it .ge. iterat .and. it .le. iterstop) then
	      indexR=0
            call writelog(it,amat,d,nodewrite,indexR)                   !jdm 22/4/98
          endif
        endif

        if (errmax .lt. tolch) then
          if (iowrite(29) .eq. 1) then
            close (UNIT=50)
          endif
          if (iowrite(30) .eq. 1) then
            close (UNIT=51)
          endif
C          if (iowrite(31) .eq. 1) then
C            close (UNIT=52)
C          endif
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do j=1,naqx
	  if(gams(j) .le. 0.0d0) write(6,105) naaqx(j)
        cs(j)=-dlog(gams(j))-eks(j)
        do i=1,npri
	    if (cp(i) .le. 0.0d0) write (6,107) napri(i)
          if (gamp(i) .le. 0.0d0) write (6,108) napri(i)
          cs(j)=cs(j)+stqs(j,i)*(dlog(cp(i))+dlog(gamp(i)))
         end do
        cs(j)=exp(cs(j))
      enddo 

105   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')
107   format(/2x,'Concentration of species ',a15,' is .le. than 0.
     1 CS_CP')
108   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc



         return
        endif

800   continue

      WRITE(9,895)
      WRITE(*,895)
895   FORMAT(/2X,'ERROR (convergence problem in initialization ',
     1   'of water composition)', /2X,'   Please adjust convergence',
     2   ' criteria regarding chemical iteration',/2x,' and initial',
     3   ' guess of concentration of primary species')
      stop '          CORE-LE-2D stop. Abnormal exit'
      end


      subroutine jacobinit
c *****************************************************************************
c     SUBROUTINE JACOBINIT: This subroutine constructs the Jacobian matrix for
c     the master species while setting the initial conditions.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by:
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
      
      common/newton/amat(mtot,mtot),bmat(mtot),nmat
      common/initial/cguess(mpri),icon(mpri),nbim(mpri),nbig(mpri)
c
c       initialize amat and bmat terms equal zero
c
      nmat=0
      test=0.0d0                                                     !JDM 21/1/96
      do i=1,npri
        do j=1,npri
          amat(i,j)=0.0d0
        enddo
        bmat(i)=0.0d0
      enddo
c
c       mass balance equations (npri)
c
      do 500 i=1,npri
        nmat=nmat+1
c
c       fixed total solute concentration
c
        if (icon(i).eq.1) then
          do j=1,npri
            amat(i,j)=du2(i,j)
          enddo
          bmat(i)=tt(i)-u2(i)
          go to 500
        endif
c
c          conc. of primary species fixed by charge balance
c
        if (icon(i).eq.2) then
          do j=1,npri
            amat(i,j)=zp(j)
            do k=1,naqx
              amat(i,j)=amat(i,j)+zs(k)*dcs(k,j)
            enddo
          enddo
          do ik=1,npri
            bmat(i)=bmat(i)-zp(ik)*cp(ik)
          enddo
          do k=1,naqx
            bmat(i)=bmat(i)-zs(k)*cs(k)
          enddo
          test=(-bmat(i)-zp(i)*cp(i))/zp(i)
          if (test.gt.0.0) goto 900
          goto 500
        endif
c
c          fixed activity
c
        if (icon(i).eq.3) then
          do j=1,npri
            amat(i,j)=cp(i)*dgamp(i,j)
            if (i.eq.j) amat(i,j)=amat(i,j)+gamp(i)
          enddo
          bmat(i)=tt(i)-cp(i)*gamp(i)
          goto 500
        endif
c
c          mineral equilibrium constraint
c
        if (icon(i).eq.4) then
          do j=1,npri
            amat(i,j)=dsi2(nbim(i),j)
          enddo
c          bmat(i)=-si2(nbim(i))+exp(ekm(nbim(i)))
          bmat(i)=-si2(nbim(i))+1.0d0                                !JDM 21/1/96, from C. Ayora
          goto 500
        endif
c
c          gas equilibrium constraint
c
        if (icon(i).eq.5) then
          do j=1,npri
            amat(i,j)=dsig2(nbig(i),j)
          enddo
c          bmat(i)=-sig2(nbig(i))+exp(ekg(nbig(i)))
          bmat(i)=-sig2(nbig(i))+1.0d0                               !JDM 21/1/96, from C. Ayora
          goto 500
        endif
500   continue

      if (nd.gt.0) then
        amat(nd,nd)=1.0
        bmat(nd)=0.0
      endif

      return

900   write(2,896)                                                   !JDM 21/1/96, from C. Ayora
      write(*,896)                                                   !JDM 21/1/96, from C. Ayora
896   format(/1X,'EXCESS OF CHARGE: use charge balance constraint',  !JDM 21/1/96, from C. Ayora
     1   ' with an ion of oposite charge')                           !JDM 21/1/96, from C. Ayora

      stop '          CORE-LE-2D stop. Abnormal exit'                !JDM 21/1/96
      end


      subroutine dhparam
c *****************************************************************************
c     SUBROUTINE DHPARAM: This subroutine stores data needed to calculate activity
c     coefficients.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by:
c     References   :
c     Comments     : 
c *****************************************************************************

c       temperature dependence of a,b and bdot of debye-huckel
c
      include 'paramete.inc'

      common/dhpara/alt(5),aht(5),blt(5),bht(5),dlt(5),dht(5),cco2(5)

      alt(1) =  4.913000000E-01
      alt(2) =  5.808571429E-04
      alt(3) =  5.527142857E-06
      alt(4) = -4.857142857E-09
      alt(5) =  0.000000000E+00

      blt(1) =  3.247000000E-01
      blt(2) =  1.309285714E-04
      blt(3) =  5.502380952E-07
      blt(4) = -1.095238095E-09
      blt(5) =  0.000000000E+00

      dlt(1) =  1.740000000E-02
      dlt(2) =  1.509047619E-03
      dlt(3) = -2.605904762E-05
      dlt(4) =  1.382857143E-07
      dlt(5) =  0.000000000E+00

      aht(1) =  6.440000000E-01
      aht(2) = -3.436166667E-03
      aht(3) =  4.408833333E-05
      aht(4) = -1.691333333E-07
      aht(5) =  2.766666667E-10

      bht(1) =  3.302000000E-01
      bht(2) = -1.650000000E-05
      bht(3) =  1.991666667E-06
      bht(4) = -7.400000000E-09
      bht(5) =  1.133333333E-11

      dht(1) =  1.090000000E-01
      dht(2) = -1.483333333E-03
      dht(3) =  1.173333333E-05
      dht(4) = -3.466666667E-08
      dht(5) =  2.666666667E-11

      cco2(1) =  -1.031200d0    ! JDM 16/1/98. This vector holds the coefficients
      cco2(2) =   0.012806d0    ! to calculate the activity coefficient of CO2, as well as
      cco2(3) = 255.900000d0    ! those of neutral nonpolar species, according to EQ3/6
      cco2(4) =   0.444500d0    ! Data from Drummond (1981), as given by Wolery (1992)
      cco2(5) =  -0.001606d0

      return
      end


      subroutine cheminit(nodewrite)
c *****************************************************************************
c     SUBROUTINE CHEMINIT: This subroutine call a series of other subroutines
c     performing geochemical calculations.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by:
c     Arguments    : NODEWRITE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      do i=1,npri
        zp(i)=z(nbp(i))
      enddo

      do i=1,naqx
        zs(i)=z(nbs(i))
      enddo

c      do i=1,3                                      !jdm 1/4/98
        call dh(nodewrite)
        call cs_cp
c      enddo                                         !jdm 1/4/98

C      do i=1,3                                      !jdm 1/4/98
        call dcs_dcp
        call ddh_dcp
C      enddo                                         !jdm 1/4/98

      call cmq_cp_init(nodewrite)
      call dcmq_dcp_init

796   continue

      return
      end


      subroutine cmq_cp_init(node)
c *****************************************************************************
c     SUBROUTINE CMQ_CP_INIT: This subroutine calculates gas and mineral 
c     saturation indices for the initial conditions.
c
c     Written by   : J. Delgado
c     Programmed by: J. Delgado
c     Date         :
c     Modified   by:
c     Arguments    : NODE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'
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
          if (si2(m) .le. 0.0d0) write(6,780) namin(m)               !jdm 17/6/99
          si2bis(m,node)  = dlog10(si2(m))                           !jdm 13/4/98
c         affinity(m,node)= dlog(si2(m))*rgas*(t0(node)+273.15)      !jdm 13/4/98
        endif                                                        !jdm 13/4/98
200   continue
107   format(/2x,'Concentration of species ',a15,' is .le. than 0.
     1 CMQ_CP_INIT')
108   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CMQ_CP_INIT')
780   format(/2X,'IAP/K of ',a15,' is less or equal to 0.',
     1        ' CMQ_CP_INIT')

c
c       Ion activity product: gases (cg= partial pressure)
c
      do j=1,ngas
        paig=0.0d0
        do i=1,npri
	    if (cp(i) .le. 0.0d0) write (6,107) napri(i)
          if (gamp(i) .le. 0.0d0) write (6,108) napri(i)
          paig=paig+stqg(j,i)*(dlog(cp(i))+dlog(gamp(i)))
        enddo

        if (cginit(j) .le. 0.0d0) then
          sig2(j)=0.0d0                              !jdm 12/9/98
          sig2(j)=exp(sig2(j))
        else
	    if(cginit(j) .le. 0.0d0) write(6,109) nagas(j)
          sig2(j)=paig-dlog(cginit(j))-ekg(j)
          sig2(j)=exp(sig2(j))
        endif
          do kk=1,nnod
            cgnodbis(j,kk)=exp(paig-ekg(j))        !jdm 17/6/98
          enddo
      enddo
109   format(/2x,'Initial gas pressure of ',a15,' is .le. than 0.
     1 CMQ_CP_INIT')

      return
      end


      subroutine dcmq_dcp_init
c *****************************************************************************
c     SUBROUTINE DCMQ_DCP_INIT: This subroutine calculates the derivatives of 
c     gas and mineral saturation indices with respect primary species.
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
c	derivative for gases
c
      do 600 j=1,ngas
        if (cginit(j) .le. 0.0d0) go to 600
        do 500 i=1,npri
          dsig2(j,i)=sig2(j)*stqg(j,i)/cp(i)
          do 500 k=1,npri
            dsig2(j,i)=dsig2(j,i)+sig2(j)*stqg(j,k)*dgamp(k,i)/gamp(k)
500       continue
600   continue

      return
      end
c
      subroutine traname(name,ieq,inew,label)
c *****************************************************************************
c     SUBROUTINE Traname: This subroutine translates the label to mineral name
c     and the kinetics indicator 
c
c     Written by   : G.zhang
c     Programmed by: G.zhang
c     Date         :
c     Modified   by: 
c     References   :
c     Comments     : 
c *****************************************************************************

        integer ieq
	  character*100 label
	  character*20 name
c
c 	   
        do i=100,3,-1
	    if(label(i:i).le.'9'.and.label(i:i).ge.'0'.
     +      and.label(i-1:i-1).eq.' ') then 
            if(label(i:i).eq.'0') then
                  ieq=0
            else
	            ieq=1
            endif
                  inew=1
	      goto 10
          endif
	    inew=0
          ieq=0
        enddo
c
 10     do i=1,100
	    if(label(i:i).ne.' '.and.label(i+1:i+1).eq.' ') then
	    name=label(2:i-1)
	    return
	    endif
        enddo
c
        return
        end
c
c**********************************************************************************
c
        subroutine traname2(inew,nadum2,voldum,areamdum,label)
c *****************************************************************************
c     SUBROUTINE Traname: This subroutine translates the label to mineral name
c     and Vol, Aream 
c
c     Written by   : G.zhang
c     Programmed by: G.zhang
c     Date         :
c     Modified   by: 
c     References   :
c     Comments     : 
c *****************************************************************************
c
        implicit double precision (a-h,o-z)
        implicit integer (i-n)
c
	  character*100 label
	  character*20 nadum2,nadum
c---------------------------------search the mineral name---------------
        do i=2,100
	  if(label(i:i).ne.' '.and.label(i+1:i+1).eq.' ') then
	  nadum2=label(2:i-1)
	  na=i
	  goto 10
	  endif
        enddo
c---------------------------------get the situ of vol and aream---------
 10     continue
	  nenum1=0.0d0
	  edum2=0.0d0
   	  areamdum=0.0d0
c
        inew=1
        nv1=0
	  nv2=0
	  ns=0
	  ne=0
	  ng=0
	  nd=0
        do i=na+1,100
        if(nv1.eq.0.and.label(i:i).eq.' '.and.
     +	 label(i+1:i+1).ne.' ' ) nv1=i+1
        if(nv2.eq.0.and.label(i+1:i+1).eq.' '.and.
     +	 label(i:i).ne.' ' ) nv2=i
        enddo
c
        do i=nv2+1,100
        if(ns.eq.0.and.label(i:i).eq.' '.and.
     +	 label(i+1:i+1).ne.' ' ) ns=i+1
	  if(label(i:i).eq.'.') nd=i
	  if(ne.eq.0.and.label(i:i).eq.'E'.or.label(i:i).eq.'e'.
     +     or.label(i:i).eq.'D'.or.label(i:i).eq.'d') ne=i
        enddo
c
        do i=100,nv2,-1
	  if(ng.eq.0.and.label(i:i).ne.' '.and.
     +  	 label(i+1:i+1).eq.' ') ng=i
	  enddo
c---------------------------------if kinetics is active?----------------
        if(ng.eq.nv2) then
	    inew=0
	    goto 40
	  endif
c---------------------------------reform the expone.--------------------
      if(ne.ne.0) then
        nsgn=1
        if(label(ne+1:ne+1).eq.'+') nsgn=1
	  if(label(ne+1:ne+1).eq.'-') nsgn=-1      
c
        len=0
	  nedum1=0.0
        do i=ng,ne+1,-1
		len=len+1             
          if(label(i:i).gt.'9'.or.label(i:i).lt.'0') goto 15
          call char_num(num,label(i:i))
          nedum1=nedum1+10**(len-1)*num    
 15     continue
        enddo		 
          nedum1=nsgn*nedum1
      else
	    nedum1=0
	endif		  
c---------------------------------reform the decimal part-----------------
 20   if(nd.ne.0) then
        len=0
        edum2=0.0d0
	  if(ne.eq.0) then
	    n=ng
        else 
	    n=ne-1
        endif
c
        do i=n,nd+1,-1
		len=len+1             
          call char_num(num,label(i:i))
          edum2=edum2+10**(len-1)*num
        enddo		 
          edum2=edum2*10.0**(-len)
      else
	    edum2=0.0
	endif		 
c---------------------------------reform the integer part-------------------
 30     if(nd.eq.0.and.ne.ne.0) n=ne-1
        if(nd.eq.0.and.ne.eq.0) n=ng
	  if(nd.ne.0.and.ne.eq.0) n=nd-1
	  if(nd.ne.0.and.ne.ne.0) n=nd-1 
        len=0
        nenum3=0.0
        do i=n,na,-1
 	    if(label(i:i).eq.' ') goto 45
		len=len+1             
          call char_num(num,label(i:i))
          nenum3=nenum3+10**(len-1)*num
	  enddo
c
c---------------------------------reform the areadum------------------------
c
 45	  areamdum=(nenum3+edum2)*10.0d0**nedum1
c
c---------------------------------read and reform Vol------------------------	  	   
c
 40     voldum=0.0d0
        len=0
        do i=nv2,nv1,-1
	    if(label(i:i).eq.'.') goto 50
		len=len+1             
          call char_num(num,label(i:i))
          voldum=voldum+10**(len-1)*num    
        enddo		 
 50     voldum=voldum*10.0d0**(-len)
c
        return
	  end
c
c*****************************************************************************
c
       SUBROUTINE CHAR_NUM(NUM,A)
c
c*****************************************************************************

C      This subtoutine is to transform a character to
C                                           a corresponding digit
C
c     Written by   : G.zhang
c     Programmed by: G.zhang
c     Date         :
c     Modified   by: 
c     References   :
c     Comments     : 
c *****************************************************************************
       CHARACTER A*1
       INTEGER NUM
       IF(A.EQ.'0') NUM=0
       IF(A.EQ.'1') NUM=1
       IF(A.EQ.'2') NUM=2
       IF(A.EQ.'3') NUM=3
       IF(A.EQ.'4') NUM=4
       IF(A.EQ.'5') NUM=5
       IF(A.EQ.'6') NUM=6
       IF(A.EQ.'7') NUM=7
       IF(A.EQ.'8') NUM=8
       IF(A.EQ.'9') NUM=9
       RETURN
       END

		      