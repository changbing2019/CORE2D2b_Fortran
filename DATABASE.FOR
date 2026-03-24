      subroutine database 
     +   (ncomp,ncmplx,mnrl,ngas,nads,namc,namcx,namrl,namg,naads,
     +   a0t,zt,ektcoef,ekt,stqt,vbar,zd)
c *****************************************************************************
c     SUBROUTINE DATABASE: This subroutine reads the thermodynamic database and  
c     performs several checks related with definition of the chemical system,
c     re-writting of reactions, etc. It also orders an independent set of chemical
c     reactions in terms of an arbitrary set of components.
c
c     Written by   : C.I. Steefel
c     Programmed by: C.I. Steefel
c     Date         : 1993 (C) COPYRIGHT
c     Modified   by: T. Xu, C. Ayora, R. Juncosa, J. Delgado
c     Arguments    : NCOMP
c                  : NCMPLX
c                  : MNRL
c                  : NGAS
c                  : NADS
c                  : NAMC
c                  : NAMCX
c                  : NAMRL
c                  : NAMG
c                  : NAADS
c                  : A0T
c                  : ZT
c                  : EKTCOEF
c                  : EKT
c                  : STQT
c                  : VBAR
c                  : ZD
c     References   :
c     Comments     : This subroutine initially belonged to the code 1DREACT
c                    by C. I. Steefel. 

c *****************************************************************************

c--------------------------------------------------Added by C. Ayora 1995--
      include 'paramete.inc'
      common/control/ibase,jtemp,njacob,iowrite(nfiles)
      common/physics/tc2,phi2(mnod)
      common/precission/eps                                     !jdm 15/6/98
      common/eh/alogkeh(8),alogfo2(8),coefeh(5),coefo2(5)
      common/gas/alogkch4(8),alogkco2(8),alogkh2(8),coefch4(5),
     1           coefco2(5),coefh2(5)

      character*20 name,nam,namc,namcx,namg,namrl,namsec,naads

      character*100 data1

      integer icheckprimary(ncomp),ichecksecondary(ncmplx),iflagspec,
     $        icheckmineral(mnrl),iflagmin,icheckgas(ngas),iflaggas,
     $        icheckads(nads),iflagads

      dimension stqt(msec,mpri),a0t(maqt),zt(maqt),ektcoef(msec,5),
     +     ekt(msec),zd(mads),naads(mads),indxads(mads)
c---------------------------------------------------------------------------

      dimension namrl(nm),alnk(nm),vbar(nm),smnrl(nc,nm),
     .   namg(ng),eqgas(ng),sgas(nc,ng),
     .   namcx(mspec),eqhom(mspec),
     .   namc(nc),shom(nc,mspec)

      dimension alogk0(ntmp),tempc(ntmp),vec(5,ntmp),bvec(5)
      dimension namsec(ndim+10),nam(50),indx(ndim),s(50)
      dimension indxpri(nc),indxsec(mspec),indxmin(nm),indxgas(ng)
      dimension alogk(ndim),a(ndim,ndim),b(ndim,nc),
     1               smat(ndim,ndim),ainv(ndim,ndim),y(ndim),
     2               w(ndim,ndim),alogKp(ndim),bb(ndim),coef0(ndim,5)

      dimension  coef(ndim,5)
      dimension  a0(nc),z(nc),ax0(mspec),zx(mspec)

c*********Added by Steefel, Nov. 24, 1991****************
      dimension smin(ndim,nc)
c********************************************************
      
c      data n0/ndim/,eps/1.d-12/,tk/273.15d0/,dln/2.3026/,data1/' '/
      data n0/ndim/,tk/273.15d0/,dln/2.3026/,data1/' '/

      data iprint/1/
      data iunit2,iunit5/2,5/

c     Log equilibrium constant for the reaction 2H2O = O2(g) + 4H+ + 4e-

      alogkeh(1) = -91.0448                    !jdm 14/3/99
      alogkeh(2) = -83.1049                    !jdm 14/3/99
      alogkeh(3) = -74.0534                    !jdm 14/3/99
      alogkeh(4) = -65.8641                    !jdm 14/3/99
      alogkeh(5) = -57.8929                    !jdm 14/3/99
      alogkeh(6) = -51.6848                    !jdm 14/3/99
      alogkeh(7) = -46.7256                    !jdm 14/3/99
      alogkeh(8) = -42.6828                    !jdm 14/3/99

c     Log equilibrium constant for the reaction O2(g) = O2(aq). It is used
c     to calculate logfO2, Eh, and pe from the dissolved concentration
c     of O2(aq), which is the primary species when dealing with redox.

      alogfo2(1) = -2.6567                    !jdm 14/3/99
      alogfo2(2) = -2.8983                    !jdm 14/3/99
      alogfo2(3) = -3.0633                    !jdm 14/3/99
      alogfo2(4) = -3.1076                    !jdm 14/3/99
      alogfo2(5) = -3.0354                    !jdm 14/3/99
      alogfo2(6) = -2.8742                    !jdm 14/3/99
      alogfo2(7) = -2.6488                    !jdm 14/3/99
      alogfo2(8) = -2.3537                    !jdm 14/3/99

c     Log equilibrium constants for CH4, CO2, and H2 (dissociation reactions). They are used 
c     to calculate gas partial pressures according to solute concentrations.

	alogkch4(1)= +155.2357                    !jdm 14/3/99
	alogkch4(2)= +141.2909                    !jdm 14/3/99
	alogkch4(3)= +125.0219                    !jdm 14/3/99
	alogkch4(4)= +109.9249                    !jdm 14/3/99
	alogkch4(5)=  +94.7907                    !jdm 14/3/99
	alogkch4(6)=  +82.5281                    !jdm 14/3/99
	alogkch4(7)=  +72.4209                    !jdm 14/3/99
	alogkch4(8)=  +63.6475                    !jdm 14/3/99

	alogkco2(1)=   -7.6765                    !jdm 14/3/99
	alogkco2(2)=   -7.8136                    !jdm 14/3/99
	alogkco2(3)=   -8.0527                    !jdm 14/3/99
	alogkco2(4)=   -8.3574                    !jdm 14/3/99
	alogkco2(5)=   -8.7692                    !jdm 14/3/99
	alogkco2(6)=   -9.2165                    !jdm 14/3/99
	alogkco2(7)=   -9.7202                    !jdm 14/3/99
	alogkco2(8)=  -10.3393                    !jdm 14/3/99

	alogkh2(1)=  +47.4693                    !jdm 14/3/99
	alogkh2(2)=  +43.0017                    !jdm 14/3/99
	alogkh2(3)=  +37.8322                    !jdm 14/3/99
	alogkh2(4)=  +33.0786                    !jdm 14/3/99
	alogkh2(5)=  +28.3653                    !jdm 14/3/99
	alogkh2(6)=  +24.6161                    !jdm 14/3/99
	alogkh2(7)=  +21.5520                    !jdm 14/3/99
	alogkh2(8)=  +18.9809                    !jdm 14/3/99

      TEMP=TC2

      do i=1,50
         s(i)=0.0d0
      enddo

      do i=1,ndim
        do j=1,ndim
          w(i,j)=0.0d0
          ainv(i,j)=0.0d0
          smat(i,j)=0.0d0
        enddo

        do k=1,nc
          b(i,k)=0.0d0
        enddo
        y(i)=0.0d0
      enddo

      do k=1,ncomp
	  icheckprimary(k)=0
	enddo

      do k=1,ncmplx
	  ichecksecondary(k)=0
	enddo

      do k=1,mnrl
	  icheckmineral(k)=0
	enddo

      do k=1,ngas
	  icheckgas(k)=0
	enddo

      do k=1,nads
	  icheckads(k)=0
	enddo
      
c
c     open appropriate database file
c
      write(iunit2,210)
      if (data1.ne.' ') then
        write(*,'(''   --> using chemical database: '',a)') data1
c        write(iunit2,'(''   --> using chemical database: '',a)') data1
        open(iunit5,file=data1,status='old',err=334)
      else 
        if (temp .eq. 25.d0 .and. jtemp .eq. 0) then
          write(*,323)
          write(iunit2,323)
323       format(4x,'==> using MASTER25.DAT database')
c          write (*,*)
          open(iunit5, file='master25.dat', status='old',err=334)
        else
          write(*,324)
          write(iunit2,324)
324       format(4x,'==> using MASTERTE.DAT database')
c          write (*,*)
          open(iunit5,file='masterte.dat', status='old',err=334)
        endif
      endif

      write(iunit2,210)

      nsec = ncmplx + mnrl + ngas + nads
      nbasis = 5
      iflgint = 0
      iflgck = 0

      do 601 j = 1, ncomp
        indxpri(j)=0
  601 continue

      do 602 j = 1, ncmplx
        indxsec(j)=0
  602 continue

      do 603 j = 1, mnrl
        indxmin(j)=0
  603 continue

      do 604 j = 1, ngas
        indxgas(j)=0
  604 continue
c
c     initialize matrix
c
      do 1 i = 1, ndim
        do 3 j = 1, nbasis
          coef(i,j) = 0.d0
    3   continue

        do 1 l = 1, ndim
          a(i,l) = 0.d0
    1 continue
    
c
c-----read data base
c
      read(iunit5,*,err = 6001) name,ntemp,(tempc(l),l=1,ntemp)
      if (ntemp .gt. ntmp) then
        write(*,*) '*** Error: Too many temperature points in database!'
        stop 'CORE-LE-2D stop. Abnormal exit: DATABASE'
      endif

      if (ntemp .gt. 1) then
        do 4 i = 1, ntemp
          vec(1,i) = dlog(tempc(i) + tk)
          vec(2,i) = 1.d0
          vec(3,i) = tempc(i) + tk
          vec(4,i) = 1.d0/(tempc(i) + tk)
          vec(5,i) = 1.d0/((tempc(i) + tk)*(tempc(i) + tk))
    4   continue

        do 7 j = 1, nbasis
          do 6 k = j, nbasis
            w(j,k) = 0.d0
            do 5 i = 1, ntemp
              w(j,k) = w(j,k) + vec(j,i)*vec(k,i)
    5       continue
            if (j .ne. k) w(k,j) = w(j,k)
    6     continue
    7   continue
    
        call ludcmp(w,nbasis,n0,indx,dd)

c        if (ntemp .gt. 1) then             !jdm 31/5/99
        call fit(n0,nbasis,ntemp,iflgint,alogkeh,w,coefeh,vec,indx,dd)
        call fit(n0,nbasis,ntemp,iflgint,alogfo2,w,coefo2,vec,indx,dd)
        call fit(n0,nbasis,ntemp,iflgint,alogkch4,w,coefch4,vec,indx,dd)
        call fit(n0,nbasis,ntemp,iflgint,alogkco2,w,coefco2,vec,indx,dd)
        call fit(n0,nbasis,ntemp,iflgint,alogkh2,w,coefh2,vec,indx,dd)
        alnKeh = flogk(coefeh,temp)
c
c  Next 2 lines never get called since ntemp always gt 1 here (Steefel)
c***********
      else if (ntemp .eq. 1) then
        do lkl=1,5                        !jdm 31/5/99
	    if (lkl .eq. 2) then            !jdm 31/5/99
	      coefeh(lkl) = alogkeh(2)      !jdm 31/5/99
            coefo2(lkl) = alogfo2(2)      !jdm 31/5/99
            coefch4(lkl)= alogkch4(2)     !jdm 31/5/99
            coefco2(lkl)= alogkco2(2)     !jdm 31/5/99
            coefh2(lkl) = alogkh2(2)      !jdm 31/5/99
	    else                            !jdm 31/5/99
	      coefeh(lkl) = 0.0d0           !jdm 31/5/99
            coefo2(lkl) = 0.0d0           !jdm 31/5/99
            coefch4(lkl)= 0.0d0           !jdm 31/5/99
            coefco2(lkl)= 0.0d0           !jdm 31/5/99
            coefh2(lkl) = 0.0d0           !jdm 31/5/99
	    endif                           !jdm 31/5/99
	  enddo                             !jdm 31/5/99
        alnKeh = alogkeh(2)
c***********
c        endif
      endif
c
c-----read block #1
c-----read and store reversible aqueous species properties
c
  500 continue
      read(iunit5,*,err=6002) name,aa0,zz
      if (iprint .eq. 2) write(iunit2,*) name
	if (name .eq. 'null') goto 501
	
      do 510 jj = 1, ncomp
	  jkkk = jj
        if (name .eq. namc(jj)) goto 530
  510 continue
	
      do 515 ii = 1, ncmplx
	  ikkk = ii
	  if (name .eq. namcx(ii)) goto 532
  515 continue

	goto 500

  530 continue
      write(iunit2,750) namc(jkkk)                   !jdm 14/4/99
  750	format('Primary species found ====> ',a20)       !jdm 14/4/99
      icheckprimary(jkkk)=1
	z(jkkk) = zz
	a0(jkkk) = aa0
	
      goto 500

  532 continue
c      icheckprimary(i)=1
      write(iunit2,751) namcx(ikkk)                                   !jdm 14/4/99
  751	format('Primary species switched into secondary species ==> ',a20)    !jdm 14/4/99
	zx(ikkk) = zz      ! In case that the species read will be equal to a secondary species of the problem
	ax0(ikkk) = aa0
	
      goto 500

  501 continue

c      do jj=1,ncomp                           !jdm  12/3/99
c	  if (icheckprimary(jj) .eq. 0) then    !jdm  12/3/99
c	    write(*,350) namc(jj)               !jdm  12/3/99
c	    write(iunit2,350) namc(jj)          !jdm  12/3/99
c	  endif                                 !jdm  12/3/99
c	enddo                                   !jdm  12/3/99

c  350 format('*** Primary species not found. Check spelling ==> ',a24)

c
c-----read block #2
c-----read and store reversible aqueous reactions
c
      nreac = 0
      
   30 continue

      read(iunit5,*,err=6003) nam(1),n,(s(i+1),nam(i+1), i = 1, n),
     1    (alogk0(l),l=1,ntemp),aa0,zz
      
	if (iprint .eq. 2) write(iunit2,*) nam(1)
	if (nam(1) .eq. 'null') goto 29

	s(1) = -1.0              ! stoichiometric coefficient of species nam(1)
c
c     ----decide if reaction occurs in chosen system by looking to the primary species with which it is made
c
      iflg = 0
      nct  = 0
      iflagspec = 0

      do jj=1,ncomp                         !jdm 12/3/99
        if (nam(1) .eq. namc(jj)) then      !jdm 12/3/99
         write(iunit2,752) namc(jj)                                     !jdm 14/4/99
  752    format('Secondary species switched into primary species ==> ',
     1           a20)                                                   !jdm 14/4/99
	    icheckprimary(jj)=1               !jdm 12/3/99
          iflagspec=1                       !jdm 12/3/99
          goto 289                          !jdm 12/3/99
	  endif                               !jdm 12/3/99
	enddo                                 !jdm 12/3/99

  289 continue

      do jj=1,ncmplx                        !jdm 12/3/99
        if (nam(1) .eq. namcx(jj)) then     !jdm 12/3/99
          write(iunit2,753) namcx(jj)                               !jdm 14/4/99
  753     format('Secondary species found ==> ',a20)                !jdm 14/4/99
	    ichecksecondary(jj)=1             !jdm 12/3/99
          iflagspec=1                       !jdm 12/3/99
          goto 290                          !jdm 12/3/99
	  endif                               !jdm 12/3/99
	enddo                                 !jdm 12/3/99

  290 continue                              !jdm 12/3/99
      
	do 300 k = 1, n+1
c
c       check for water
c
	  if (nam(k) .eq. 'H2O' .or. nam(k) .eq. 'h2o') then
	    nct = nct + 1
	    goto 300
        endif

	  do 301 j = 1, ncomp
	    if (nam(k) .eq. namc(j)) then
	      nct = nct + 1
            indxpri(j) = 1
	      if (k .eq. 1) then
	    	iflg = 1
		    jjkk = j
            endif
	      goto 300
          endif
  301   continue

	  do 302 i = 1, ncmplx
	    if (nam(k) .eq. namcx(i)) then
	      nct = nct + 1
            indxsec(i) = 1
	      if (k .eq. 1) then
	 	    iflg = 2
		    iikk = i
            endif
	      goto 300
          endif
  302   continue

	  do 303 ngs = 1, ngas
	    if (nam(k) .eq. namg(ngs)) then
	      nct = nct + 1
            indxgas(ngs) = 1
	      goto 300
          endif
  303   continue
c
c     ----species not found - skip reaction
c
        if (iflagspec .eq. 1) then
	    write (*,*)
	    write (*,360) nam(1)
	    write (*,361) (nam(kk), kk=2,n+1)
	    write (iunit2,*)
	    write (iunit2,360) nam(1)
	    write (iunit2,361) (trim (nam(kk)), kk=2,n+1)
  360     format ('Species made from components not defined ',
     $            'in your problem ==> ',a<len_trim(nam(1))>)
  361     format (5x,'==> ',<n+1>(a<len_trim(nam(kk))>,5x))
        endif

	  goto 30

  300 continue

      nreac = nreac + 1

	namsec(nreac) = nam(1)

      if (nct .ne. n+1) then
	  write(iunit2,*) '*** Error: Incomplete reaction in database: ',
     1              nreac,namsec(nreac)
	  write(*,*) '*** Error: Incomplete reaction in database: ',
     $              nreac,namsec(nreac)
	  stop 'CORE-LE-2D stop. Abnormal exit: DATABASE'
      endif

      if (ntemp .gt. 1) then
c        if (alogk0(1) .eq. 500.) then              ! jdm   11/3/99 
c          alogk0(1)=alogk0(2)                      ! jdm   11/3/99 
c	  endif                                      ! jdm   11/3/99 
c 	  do iiii=3,8
c	    if (alogk0(iiii) .eq. 500.) then           ! jdm   11/3/99   This should be satisfactory in most cases
c            alogk0(iiii)=alogk0(iiii-1)                ! jdm   11/3/99
c	    endif                                    ! jdm   11/3/99
c	  enddo                                      ! jdm   11/3/99

	  call fit(n0,nbasis,ntemp,iflgint,alogk0,w,bvec,vec,indx,dd)
	  if (iflgint .eq. 1) then
	    write(6,*)'*** Warning !! LogK extrapolated for species ',
     1                    namsec(nreac)
	    write(iunit2,*)'*** Warning !! LogK extrapolated for species ',
     1                    namsec(nreac)
          iflgint = 2
	  else if (iflgint .eq. 2) then
	    iflgint = 0
	  endif
	  do 60 j = 1, nbasis
	    coef0(nreac,j) = bvec(j)
   60   continue
	  alogk(nreac) = flogk(bvec,temp)
      elseif (ntemp .eq. 1) then
	  alogk(nreac) = alogk0(1)
      endif
	
	if (iflg .eq. 1) then
	  z(jjkk) = zz
	  a0(jjkk) = aa0
      elseif (iflg .eq. 2) then
	  zx(iikk) = zz
	  ax0(iikk) = aa0
	endif

c     ----rearrange reactions - check for primary species
	do 20 i = 1, n+1
	  do 10 j = 1, ncomp
	    if (nam(i) .eq. namc(j)) then
	      b(nreac,j) = s(i)
	      goto 20
          endif
   10   continue

c     ----check for secondary species

	  do 15 k = 1, ncmplx
	    if (nam(i) .eq. namcx(k)) then
	      a(nreac,k) = -s(i)
	      goto 20	
          endif
   15   continue

	  do 17 ngs = 1, ngas
	    if (nam(i) .eq. namg(ngs)) then
	      a(nreac,ncmplx+mnrl+ngs) = -s(i)
	      goto 20
          endif
   17   continue
   20 continue

      goto 30

   29 continue

      if (nreac .ne. ncmplx) iflgck = 1

c-----read block #3
c-----read and store mineral reactions

      nmat0 = nreac

  31  continue

      read(iunit5,*,err=6004) nam(1),vbar0,n,(s(i+1),nam(i+1),i=1,n),
     .    (alogk0(l),l=1,ntemp)
     
      if (iprint .eq. 2) write(iunit2,*) nam(1)
        s(1) = -1.
        nct = 0          
	iflagmin=0

	if (nam(1) .eq. 'null') goto 32

c     ----decide if reaction occurs in chosen system

      do jj=1,mnrl                          !jdm 12/3/99
        if (nam(1) .eq. namrl(jj)) then     !jdm 12/3/99
          write(iunit2,754) namrl(jj)       !jdm 14/4/99
  754     format('Mineral found ============> ',a20)  !jdm 14/4/99
	    icheckmineral(jj)=1               !jdm 12/3/99
          iflagmin=1                        !jdm 12/3/99
          goto 313                          !jdm 12/3/99
	  endif                               !jdm 12/3/99
	enddo                                 !jdm 12/3/99

  313 continue

        do 314 i = 1, n+1

c       check for water
	if (nam(i) .eq. 'H2O' .or. nam(i) .eq. 'h2o') then
	  nct = nct + 1
	  goto 314
        endif

        do 311 m = 1, mnrl
	  if (nam(i) .eq. namrl(m)) then
	    nct = nct + 1
            indxmin(m) = 1
	    mm = m
	    goto 314
          endif
  311   continue

        do 312 j = 1, ncomp
          if (nam(i) .eq. namc(j)) then
	    nct = nct + 1
            indxpri(j) = 1
            goto 314
          endif
  312   continue

	do 315 ix = 1, ncmplx
	  if (nam(i) .eq. namcx(ix)) then
	    nct = nct + 1
            indxsec(ix) = 1
	    goto 314
          endif
  315   continue

        do 316 ngs = 1, ngas
          if (nam(i) .eq. namg(ngs)) then
	    nct = nct + 1
            indxgas(ngs) = 1
	    goto 314
          endif
  316   continue

c     ----mineral not found - skip reaction
        if (iflagmin .eq. 1) then
	    write (*,*)
	    write (*,362) trim(nam(1))
	    write (*,361) (trim(nam(kk)), kk=2,n+1)
	    write (iunit2,*)
	    write (iunit2,362) trim(nam(1))
	    write (iunit2,361) (trim (nam(kk)), kk=2,n+1)
  362     format ('Mineral made from components not defined ',
     $            'in your problem ==> ',a<len_trim(nam(1))>)
        endif

	goto 31

  314   continue

        nreac = nreac + 1
      if (iprint .eq. 2) write(iunit2,*) nreac,nam(1)

        nmat = nmat0 + mm
	namsec(nmat) = nam(1)

      if (nct .ne. n+1) then
	  write(iunit2,*) '*** Error: Incomplete reaction in database: ',
     .                   nmat,namsec(nmat)
	  write(*,*) '*** Error: Incomplete reaction in database: ',nmat,
     .              namsec(nmat)
	  stop 'CORE-LE-2D stop. Abnormal exit: DATABASE'
      endif

      vbar(mm) = vbar0*1.d-3  ! Convert to dm**3/mole (Changed by C.Ayora)
      
      if (ntemp .gt. 1) then

c        if (alogk0(1) .eq. 500.) then              ! jdm   11/3/99
c          alogk0(1)=alogk0(2)                      ! jdm   11/3/99
c	  endif                                      ! jdm   11/3/99

c 	  do iiii=3,8
c	    if (alogk0(iiii) .eq. 500.) then           ! jdm   11/3/99   This should be satisfactory in most cases
c	      alogk0(iiii)=alogk0(iiii-1)                ! jdm   11/3/99
c	    endif                                    ! jdm   11/3/99
c	  enddo                                      ! jdm   11/3/99

	call fit(n0,nbasis,ntemp,iflgint,alogk0,w,bvec,vec,indx,dd)
	  
	if (iflgint .eq. 1) then
	  write(iunit2,*) '*** WARNING!! LogK extrapolated for mineral ',
     .                   namsec(nmat)
        iflgint = 2
	else if (iflgint .eq. 2) then
	  iflgint = 0
	endif
	  
	do 80 j = 1, nbasis
	  coef0(nmat,j) = bvec(j)
   80 continue
   
	alogk(nmat) = flogk(bvec,temp)
	
	else if (ntemp .eq. 1) then
	  alogk(nmat) = alogk0(1)
	endif
		
	a(nmat,nmat) = 1.

c     ----rearrange reactions - check for primary species
	do 21 i = 1, n
	  do 11 j = 1, ncomp
	    if (nam(i+1) .eq. namc(j)) then
	      b(nmat,j) = s(i+1)
	      goto 21
            endif
   11     continue

c     ----check for secondary species

          do 16 k = 1, ncmplx
            if (nam(i+1) .eq. namcx(k)) then
	      a(nmat,k) = -s(i+1)
	      goto 21
	    endif
   16     continue

	  do 18 ngs = 1, ngas
	    if (nam(i+1) .eq. namg(ngs)) then
	      a(nmat,ncmplx+mnrl+ngs) = -s(i+1)
	      goto 21
            endif
   18     continue

   21   continue

      goto 31

   32 continue

      if (nreac .ne. ncmplx+mnrl) iflgck = 1

c-----read block #4
c-----read and store gas reactions



   41 continue

      read(iunit5,*,err=6005) nam(1),vbargas,n,(s(i+1),nam(i+1),i=1,n),
     .(alogk0(l),l=1,ntemp)
      if (iprint .eq. 2) write(iunit2,*) nam(1)

	if (nam(1) .eq. 'null') goto 42

	nct = 0

	s(1) = -1.
	iflaggas=0

      do jj=1,ngas                          !jdm 12/3/99
        if (nam(1) .eq. namg(jj)) then      !jdm 12/3/99
          write(iunit2,755) namg(jj)       !jdm 14/4/99
  755     format('Gaseous species found ==> ',a20)  !jdm 14/4/99
	    icheckgas(jj)=1                   !jdm 12/3/99
          iflaggas=1                        !jdm 12/3/99
          goto 720                          !jdm 12/3/99
	  endif                               !jdm 12/3/99
	enddo                                 !jdm 12/3/99

  720 continue

c     ----decide if reaction occurs in chosen system

	do 51 i = 1, n+1

c       check for water
	  if (nam(i) .eq. 'H2O' .or. nam(i) .eq. 'h2o') then
	    nct = nct + 1
	    goto 51
          endif

	  do 411 ngs = 1, ngas
	    if (nam(i) .eq. namg(ngs)) then
	      nct = nct + 1
              indxgas(ngs) = 1
	      goto 51
	    endif
  411     continue

	  do 412 j = 1, ncomp
	    if (nam(i) .eq. namc(j)) then
	      nct = nct + 1
              indxpri(j) = 1
	      goto 51
            endif
  412     continue

	  do 413 ix = 1, ncmplx
	    if (nam(i) .eq. namcx(ix)) then
	      ixx = ix
	      nct = nct + 1
              indxsec(ix) = 1
	      goto 51
            endif
  413     continue

c       ----species not found - skip reaction
c
        if (iflaggas .eq. 1) then
	    write(*,*)
	    write (*,380) trim(nam(1))
	    write (*,361) (trim(nam(kk)), kk=2,n+1)
	    write(iunit2,*)
	    write (iunit2,380) trim(nam(1))
	    write (iunit2,361) (trim (nam(kk)), kk=2,n+1)
  380     format ('Gaseous species made from components not defined ',
     $            'in your problem ==> ',a<len_trim(nam(1))>)
        endif

        goto 41

   51   continue

	if (nct .ne. n+1) goto 41

        nreac = nreac + 1
	
      namsec(nreac) = nam(1)

      if (ntemp .gt. 1) then

c        if (alogk0(1) .eq. 500.) then              ! jdm   11/3/99
c          alogk0(1)=alogk0(2)                      ! jdm   11/3/99
c	  endif                                      ! jdm   11/3/99

c 	  do iiii=3,8
c	    if (alogk0(iiii) .eq. 500.) then           ! jdm   11/3/99   This should be satisfactory in most cases
c	      alogk0(iiii)=alogk0(iiii-1)                ! jdm   11/3/99
c	    endif                                    ! jdm   11/3/99
c	  enddo                                      ! jdm   11/3/99

	call fit(n0,nbasis,ntemp,iflgint,alogk0,w,bvec,vec,indx,dd)
	  
	if (iflgint .eq. 1) then
	  write(iunit2,*) '*** WARNING!! LogK extrapolated for species ',
     .                   namsec(nreac)
        iflgint = 2
	else if (iflgint .eq. 2) then
	  iflgint = 0
	endif

	do 92 j = 1, nbasis
	  coef0(nreac,j) = bvec(j)
   92 continue
   
	alogk(nreac) = flogk(bvec,temp)
	
	else if (ntemp .eq. 1) then
	  alogk(nreac) = alogk0(1)
	endif

	do 414 i = 1, n+1

c     ----rearrange reactions - check for primary species
	  do 53 j = 1, ncomp
	    if (nam(i) .eq. namc(j)) then
	      b(nreac,j) = s(i)
	      goto 414
            endif
   53     continue

c     ----check for secondary species

          do 56 k = 1, ncmplx
            if (nam(i) .eq. namcx(k)) then
	      a(nreac,k) = -s(i)
	      goto 414
	    endif
   56     continue

	  do 57 ngs = 1, ngas
	    if (nam(i) .eq. namg(ngs)) then
	      a(nreac,ncmplx+mnrl+ngs) = -s(i)
	      goto 414
            endif
   57     continue

  414   continue
	  
        goto 41

   42 continue
c----------------------------------------------------new from C.Ayora,1995--

c-----read block #5
c-----read and store reactions for surface adsorbed species 
      nds=1
1041  continue

      read(iunit5,*,err=6006) nam(1),n,(s(i+1),nam(i+1),i=1,n),
     .(alogk0(l),l=1,ntemp),zdum
      if (iprint .eq. 2) write(iunit2,*) nam(1)

	if (nam(1) .eq. 'null') goto 1042

	nct = 0

	s(1) = -1.
	iflagads=0

      do jj=1,nads                          !jdm 12/3/99
        if (nam(1) .eq. naads(jj)) then     !jdm 12/3/99
          write(iunit2,756) naads(jj)       !jdm 14/4/99
  756     format('Sorbed species found ==> ',a20)  !jdm 14/4/99
	    icheckads(jj)=1                   !jdm 12/3/99
          iflagads=1                        !jdm 12/3/99
          goto 730                          !jdm 12/3/99
	  endif                               !jdm 12/3/99
	enddo                                 !jdm 12/3/99

  730 continue

c     ----decide if reaction occurs in chosen system

	do 1051 i = 1, n+1

c       check for water
	  if (nam(i) .eq. 'H2O' .or. nam(i) .eq. 'h2o') then
	    nct = nct + 1
	    goto 1051
          endif

	  do 1411 ngs = 1, ngas
	    if (nam(i) .eq. namg(ngs)) then
	      nct = nct + 1
              indxgas(ngs) = 1
	      goto 1051
	    endif
 1411     continue

	  do 1412 j = 1, ncomp
	    if (nam(i) .eq. namc(j)) then
	      nct = nct + 1
              indxpri(j) = 1
	      goto 1051
            endif
 1412     continue

	  do 1413 ix = 1, ncmplx
	    if (nam(i) .eq. namcx(ix)) then
	      ixx = ix
	      nct = nct + 1
              indxsec(ix) = 1
	      goto 1051
            endif
 1413     continue

	  do ia = 1, nads
	    if (nam(i) .eq. naads(ia)) then
	      nct = nct + 1
              indxads(ia) = 1
              zd(nds)=zdum
	      goto 1051
            endif
          end do

c       ----species not found - skip reaction
c
        if (iflagads .eq. 1) then
	    write (*,*)
	    write (*,390) trim(nam(1))
	    write (*,361) (trim(nam(kk)), kk=2,n+1)
	    write (iunit2,*)
	    write (iunit2,390) trim(nam(1))
	    write (iunit2,361) (trim (nam(kk)), kk=2,n+1)
  390     format ('Adsorbed species made from components not defined ',
     $            'in your problem ==> ',a<len_trim(nam(1))>)
        endif

        goto 1041

1051    continue

	if (nct .ne. n+1) goto 1041

        nreac = nreac + 1
	
        namsec(nreac) = nam(1)

        if (ntemp .gt. 1) then

c        if (alogk0(1) .eq. 500.) then              ! jdm   11/3/99
c          alogk0(1)=alogk0(2)                      ! jdm   11/3/99
c	  endif                                      ! jdm   11/3/99

c 	  do iiii=3,8
c	    if (alogk0(iiii) .eq. 500.) then           ! jdm   11/3/99   This should be satisfactory in most cases
c	      alogk0(iiii)=alogk0(iiii-1)                ! jdm   11/3/99
c	    endif                                    ! jdm   11/3/99
c	  enddo                                      ! jdm   11/3/99

	call fit(n0,nbasis,ntemp,iflgint,alogk0,w,bvec,vec,indx,dd)
	  
	if (iflgint .eq. 1) then
	    write(iunit2,*) '*** WARNING!! LogK extrapolated for species '
     .                   ,namsec(nreac)
        iflgint = 2
	else if (iflgint .eq. 2) then
	  iflgint = 0
	endif

	do 1092 j = 1, nbasis
	  coef0(nreac,j) = bvec(j)
1092    continue
   
	alogk(nreac) = flogk(bvec,temp)
	
	else if (ntemp .eq. 1) then
	  alogk(nreac) = alogk0(1)
	endif

        a(nreac,nreac)=1.0

	do 1414 i = 1, n

c     ----rearrange reactions - check for primary species
	  do 1053 j = 1, ncomp
	    if (nam(i+1) .eq. namc(j)) then
	      b(nreac,j) = s(i+1)
	      goto 1414
            endif
1053     continue

c     ----check for secondary species

          do 1056 k = 1, ncmplx
            if (nam(i+1) .eq. namcx(k)) then
	      a(nreac,k) = -s(i+1)
	      goto 1414
	    endif
1056     continue

	  do 1057 ngs = 1, ngas
	    if (nam(i+1) .eq. namg(ngs)) then
	      a(nreac,ncmplx+mnrl+ngs) = -s(i+1)
	      goto 1414
            endif
1057     continue

1414    continue
	nds=nds+1  
        goto 1041

1042    continue

c----------------------------------------------------end from C.Ayora,1995--
      if (nreac .ne. ncmplx+mnrl+ngas+nads) iflgck = 1

c      write(iunit2,210)
c      write(iunit2,*) 'Primary Species          a0         valence'
c      do 111 j = 1, ncomp
c        write(iunit2,100) namc(j),a0(j),z(j)
c  111 continue
  100 format(' ',a20,2(1pe12.4))

c      write(iunit2,210)
c      write(iunit2,*) 'Secondary Species        a0         valence'
c      do 112 i = 1, ncmplx
c        write(iunit2,100) namcx(i),ax0(i),zx(i)
c  112 continue

c      write(iunit2,210)
c      write(iunit2,*) 'Minerals               molar vol.'
c      do 113 m = 1, mnrl
c	write(iunit2,100) namrl(m),vbar(m)
c  113 continue

      if (nreac .ne. nsec) then
c      write(iunit2,101) nreac,nsec
  101 format(' nreac =',i4,' nsec = ',i4)
      nn0 = nsec
	if (nreac .gt. nsec) nn0 = nreac
          do 119 i = 1, nn0
c            write(iunit2,1114) i,namsec(i)
  119     continue
           do mm=1,ncomp
	       write(*,*) namc(mm),icheckprimary(mm)
	     enddo
           do mm=1,ncmplx
	       write(*,*) namcx(mm),ichecksecondary(mm)
	     enddo
c          write(*,*) nreac
c          write(*,*) nsec
          goto 555 
        endif

 1114 format(' ',i3,2x,a20)

      if (iflgck.eq.1) goto 555

c     ----compute inverse matrix to [a]

        do 190 k = 1, nsec
          do 191 l = 1, nsec
            w(l,k) = a(l,k)
 191      continue
 190    continue
c       if (iprint .eq. 2) then
c        do 182 k = 1, nsec
c          write(iunit2,9999) namsec(k),(w(k,l),l=1,nsec)
c 9999     format(' 'a8,(' '25f6.2))
c  182   continue
c        do 181 k = 1, nsec
c          write(iunit2,9999) namsec(k),(b(k,j),j=1,ncomp)
c  181   continue
c	endif

	if (nsec .ne. 0) then						 !jdm  3/98
	  call ludcmp(w,nsec,n0,indx,dd)
	endif										 !jdm  3/98

      do 200 i = 1, nsec
        do 192 k = 1, nsec
	  y(k) = 0.
 	  if (k .eq. i) y(k) = 1.
          bb(k) = y(k)
 192    continue

        call lubksb(w,nsec,n0,indx,y)

        call mprove(a,w,nsec,n0,indx,bb,y)
        call mprove(a,w,nsec,n0,indx,bb,y)
        call mprove(a,w,nsec,n0,indx,bb,y)
        call mprove(a,w,nsec,n0,indx,bb,y)

        do 195 l = 1, nsec
          ainv(l,i) = y(l)
 195    continue
 200  continue

c     write(iunit2,106)
c     do 210 i = 1, nsec
c       write(iunit2,105) i,(ainv(i,l), l = 1, nsec)
c210  continue
 105  format(' ',i3,10(1pe13.6))
 106  format(/,' transformation matrix')

c     ----check inverse
      iflg = 0
      do 241 i = 1, nsec
	do 231 j = 1, nsec
	  sum = 0.
	  do 221 k = 1, nsec
	    sum = sum + ainv(i,k)*a(k,j)
  221   continue
        if (i.eq.j) then
	    if (sum .lt. 1.d0-eps .or. sum .gt. 1.d0+eps) then
	      write(*,*) 'identity check failed',i,j,sum
	      iflg = 1
c       	stop
	    endif
	  else if (i.ne.j) then
	    if (dabs(sum) .gt. eps) then
	    	write(*,*) 'identity check failed',i,j,sum
	        iflg = 1
c       	stop
	    endif
	  endif
	  smat(j,i) = sum
  231   continue
  241 continue

      if (iflg .eq. 1) then
	write(iunit2,107)
	do 251 i = 1, nsec
	  write(iunit2,105) i,(smat(j,i), j = 1, nsec)
 251    continue
 107    format(/,' identity check')

	  stop 'CORE-LE-2D stop. Abnormal exit: DATABASE'
      endif

c     ----compute new reaction coefficients and logK's
      do 240 i = 1, nsec
	do 230 j = 1, ncomp
	  sum = 0.
	  do 220 k = 1, nsec
	    sum = sum + ainv(i,k)*b(k,j)
  220     continue
	  smat(j,i) = sum
  230   continue
	alogsum = 0.
	do 222 ii = 1, nsec
	  alogsum = alogsum + ainv(i,ii)*alogK(ii)
	  if (ntemp.gt.1) then
	    do 223 j = 1, nbasis
	      coef(i,j) = coef(i,j) + ainv(i,ii)*coef0(ii,j)
  223       continue
          endif
  222   continue
	alogKp(i) = alogsum
  240 continue

c **************Added by Steefel, Nov.24, 1991*************

c  Construct [smin] from which all of the stoichiometric matrices
c  are derived 

      do I = 1,ncomp
        do I2 = 1,ncomp
          smin(I2,I) = 0.0
          if (I.eq.I2) smin(I2,I) = 1.0
        end do
      end do

      do IK = 1,ncmplx+mnrl+ngas
         IKK = IK + ncomp
         do I = 1,ncomp
           smin(IKK,I) = smat(I,IK)
         end do
      end do

c************************************************************
c-------------------------------------------Added C. Ayora 1995-------
c     The stoichiometric matrix of secondary species (aq. complexes,
c     minerals and gasos) without the primary species

      do ik= 1,ncmplx+mnrl+ngas+nads
         do i= 1,ncomp
           stqt(ik,i)= smat(i,ik)
         end do
      end do
c----------------------------------------------------------------------

c     ----construct submatrices shom, smnrl, sol.

      do 430 j = 1, ncomp
	 do 400 i = 1, ncmplx
	   shom(j,i) = smat(j,i)
  400    continue
	 do 410 m = 1, mnrl
	   mm = ncmplx + m
	   smnrl(j,m) = smat(j,mm)
  410    continue
	 do 425 ngs = 1, ngas
	   ngss = ncmplx + mnrl + ngs
	   sgas(j,ngs) = smat(j,ngss)
  425    continue
  430 continue

c     ----store logK's
      do 440 i = 1, ncmplx
	eqhom(i) = alogkp(i)
  440 continue
      do 450 m = 1, mnrl
	mm = ncmplx + m
	alnk(m) = alogkp(mm)
  450 continue
      do 465 ngs = 1, ngas
	ngss = ncmplx + mnrl + ngs
	eqgas(ngs) = alogkp(ngss)
  465 continue
c------------------------------------------------------------------------------
c	Added by C. Ayora (1995)
c	Interpolation coefficients for eq. constants (dimension=msec)
        do i=1,nsec
         do k=1,nbasis
           ektcoef(i,k)=coef(i,k)
         end do  
c       Equilibrium constant values: ln (dimension=msec)
c         ekt(i)=alogkp(i)*dln
         ekt(i)=alogkp(i)*dlog(10.0d0)
        end do
c	Aqueous species charge and D-H radium
        naqt=ncomp+ncmplx
         do j=1,ncomp
          a0t(j)=a0(j)
          zt(j)=z(j)
         end do
         do j=1,ncmplx
          a0t(ncomp+j)=ax0(j)
          zt(ncomp+j)=zx(j)
         end do
c
c     End of changes by C. Ayora, 1995
c------------------------------------------------------------------------------       
c     write out temperature interpolation coefficients
      if (ntemp .gt. 1) then
	write(iunit2,*)
      write(iunit2,*) 'Temperature interpolation coefficients:'
	write(iunit2,*)
	write(iunit2,7776)
	write(iunit2,8000)
 7776 format(26x,'Ln(TK)        1          TK        (TK)**-1',$,
     .'   (TK)**-2',/)
 8000	format(20x,'-------------------------------------------',$,
     .'------------------',/)
c
c------------------------------------------------------modified C.Ayora 1995--
c      if (iprint.eq.2) then
      do 777 i = 1, ncmplx
	  write(iunit2,7777) namcx(i),(coef(i,j),j=1,nbasis)
  777 continue
      do 778 i = 1, mnrl
	  write(iunit2,7777) namrl(i),(coef(ncmplx+i,j),j=1,nbasis)
  778 continue
      do 779 i = 1, ngas
	  write(iunit2,7777) namg(i),(coef(ncmplx+mnrl+i,j),j=1,nbasis)
  779 continue
      do 780 i = 1, nads
          write(iunit2,7777) naads(i),(coef(ncmplx+mnrl+ngas+i,j),
     +    j=1,nbasis)
  780 continue
c      end if
 7777 format(' ',a20,5(1pe12.4))
      endif
c------------------------------------------------end modified C.Ayora,1995--
      if (ncmplx .gt. 0) then
      if (iprint.eq.1) then
      write(iunit2,210)
      write(iunit2,*) 'Homogeneous Reactions'
	write(iunit2,*)
      write(iunit2,8002)
 8002	format(1x,'Species          Log K       ',$,
     .'      Stoichiometric coefficients',//)
	write(iunit2,*)
      write(iunit2,599) (namc(j),j=1,ncomp)
      do 610 i = 1, ncmplx
        write(iunit2,600) namcx(i),eqhom(i),(shom(j,i),j=1,ncomp)
  610 continue
      else
      write(iunit2,210)
      write(iunit2,*) '   Homogeneous Reactions'
      write(iunit2,*) 'Species         log K '  
      do i = 1, ncmplx
        write(iunit2,600) namcx(i),eqhom(i)
      end do
      endif
      endif

      if (mnrl.gt.0) then
      if (iprint.eq.1) then
	  write(iunit2,*)
        write(iunit2,*) 'Mineral Reactions'
	  write(iunit2,*)
        write(iunit2,8003)
 8003	format(1x,'Mineral          Log K       ',$,
     .'      Stoichiometric coefficients',//)
        write(iunit2,599) (namc(j),j=1,ncomp)
	iflgstop = 0
        do 615 m = 1, mnrl
          write(iunit2,600) namrl(m),alnk(m),(smnrl(j,m),j=1,ncomp)
	  if (vbar(m).eq.0.) then
	    iflgstop = 1
	    write(*,*) 'zero molar volume for mineral ',namrl(m)
	    write(iunit2,*) 'zero molar volume for mineral ',namrl(m)
          endif
  615   continue
      else
	  write(iunit2,*)
        write(iunit2,*) 'Mineral Reactions'
	  write(iunit2,*)
        write(iunit2,*) 'Mineral        log K ' 
	iflgstop = 0
        do m = 1, mnrl
          write(iunit2,600) namrl(m),alnk(m)
	  if (vbar(m).eq.0.) then
	    iflgstop = 1
	    write(*,*) 'zero molar volume for mineral ',namrl(m)
	    write(iunit2,*) 'zero molar volume for mineral ',namrl(m)
          endif
        end do
      endif
      endif

      if (ngas .gt. 0) then
      if (iprint.eq.1) then
	write(iunit2,*)
      write(iunit2,*) 'Gas Reactions'
	write(iunit2,*)
      write(iunit2,*) 'Gas          Log K      
     .     Stoichiometric coefficients'
      write(iunit2,599) (namc(j),j=1,ncomp)
      do 630 i = 1, ngas
	write(iunit2,600) namg(i),eqgas(i),(sgas(j,i),j=1,ncomp)
  630 continue
      else
      write(iunit2,210)
      write(iunit2,*) '     Gas Reactions'
      write(iunit2,*) 'Gas            log K'
      do i = 1, ngas
	write(iunit2,600) namg(i),eqgas(i)
      end do
      endif
      endif
c--------------------------------------------------new C. Ayora, 1995------

      if (nads .gt. 0) then
      if (iprint.eq.1) then
      write(iunit2,*) '     Surface Adsorption Reactions'
      write(iunit2,*) 'S.complex      log K      stoichiometric coef.'
      write(iunit2,599) (namc(j),j=1,ncomp)
      nnads=ncmplx+mnrl+ngas
      do 632 i = 1, nads
	write(iunit2,600) naads(i),alogkp(nnads+i),
     +   (stqt(nnads+i,j),j=1,ncomp)
  632 continue
      else
      write(iunit2,210)
      write(iunit2,*) '     Surface Adsorption Reactions'
      write(iunit2,*) 'S.complex      log K'
      do i = 1, nads
	write(iunit2,600) naads(i),alogkp(ncmplx+mnrl+ngas+i)
      end do
      endif
      endif
      write(iunit2,210)

c--------------------------------------------------end new -----------------	
  599 format(' ',27x,<ncomp>(a10,1x))
  210 format(1h )
  600 format(' ',a12,1pe12.4,<ncomp>(0pf7.2,4x))
  
c     close data file
      close(iunit5)

      return

6001  write(*,*) 'Error reading temperature data'
      stop 'CORE-LE abnormal exit: Check first line of database!'
6002  write(*,*) 'Error reading primary species: ',name
      stop 'CORE-LE abnormal exit: Check line in primary species block!'
6003  write(*,*) 'Error reading secondary species: ',nam(1)
      stop 'CORE-LE abnormal exit: Check line in 2nd species block!'
6004  write(*,*) 'Error reading minerals: ',nam(1)
      stop 'CORE-LE abnormal exit: Check line in minerals block!'
6005  write(*,*) 'Error reading gases: ',nam(1)
      stop 'CORE-LE abnormal exit: Check line in gases block!'
6006  write(*,*) 'Error reading adsorbed species: ',nam(1)
      stop 'CORE-LE abnormal exit: Check line in ads. species block!'
334   write(*,*) 'Error in opening database file: ',data1
      stop 'CORE-LE abnormal exit: Check availability of database file!'

555   continue

      write(iunit2,*)
      write(iunit2,*) '*** Error: number of reactions not equal to ',
     .                'number of secondary species!'
      write(iunit2,*)
	write(*,*)
      write(*,*) '*** Error: number of reactions not equal to ',
     .           'number of secondary species!'
      write(*,*)

      do j = 1, ncomp
        if (icheckprimary(j) .eq. 0) then                 !jdm 12/3/99
          write(iunit2,*) 'Primary species not found ====> ',namc(j)
          write(*,*) 'Primary species not found ====> ',namc(j)
        endif
      enddo

      do j = 1, ncmplx
        if (ichecksecondary(j) .eq. 0) then               !jdm 12/3/99
          write(iunit2,*) 'Secondary species not found ==> ',namcx(j)
          write(*,*) 'Secondary species not found ==> ',namcx(j)
        endif
      enddo
     
      do j = 1, mnrl
        if (icheckmineral(j) .eq. 0) then                  !jdm 12/3/99
          write(iunit2,*) 'Mineral not found ============> ',namrl(j)
          write(*,*) 'Mineral not found ============> ',namrl(j)
        endif
      enddo

      do j = 1, ngas
        if (icheckgas(j) .ne. 1) then
          write(iunit2,*) 'Gaseous species not found ====> ',namg(j)
          write(*,*) 'Gaseous species not found ====> ',namg(j)
        endif
      enddo

      do j = 1, nads
        if (icheckads(j) .ne. 1) then
          write(iunit2,*) 'Adsorbed species not found ===> ',naads(j)
          write(*,*) 'Adsorbed species not found ===> ',naads(j)
        endif
      enddo
  
      write (iunit2,*)
	write (*,*)
  
c            stop 'CORE-LE-2D stop. Abnormal exit: DATABASE'
      end


      subroutine fit(n0,nbasis,ntemp,iflgint,alogk0,w,bvec,vec,
     .indx,dd)
c *****************************************************************************
c     SUBROUTINE FIT: This subroutine calculates interpolation coefficients 
c     to be used in the calculation of equilibrium constants. The function used 
c     looks as follows:
c                       logK=A+B*T+C/T+D/
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: J. Delgado
c     Arguments    : N0
c                  : NBASIS
c                  : NTEMP
c                  : IFLGINT
c                  : ALOGK0
c                  : W
c                  : BVEC
c                  : VEC
c                  : INDX
c                  : DD
c     References   :
c     Comments     : 
c *****************************************************************************

      implicit double precision (a-h,o-z)
      implicit integer (i-n)

      dimension alogk0(ntemp),w(n0,n0),vec(5,ntemp),bvec(5),
     .indx(n0),iint(10)

      if (alogk0(1) .eq. 500.) then              ! jdm   11/3/99 
        alogk0(1)=alogk0(2)                      ! jdm   11/3/99 
        iflgint = 1                              ! jdm   01/6/99
      endif                                      ! jdm   11/3/99 
      do iiii=3,8
        if (alogk0(iiii) .eq. 500.) then         ! jdm   11/3/99   This should be satisfactory in most cases, but not always
          alogk0(iiii)=alogk0(iiii-1)            ! jdm   11/3/99
          iflgint = 1                            ! jdm   01/6/99
        endif                                    ! jdm   11/3/99
      enddo                                      ! jdm   11/3/99

      do 55 j = 1, nbasis
        bvec(j) = 0.d0
        do 50 i = 1, ntemp
c          if (alogk0(i) .lt. 500.) then                 ! jdm 2/6/99  Perhaps some logK could be higher than 500, 
                                                         ! but certainly its quite unlikely that it would be exactly equal to 500.
          if (alogk0(i) .ne. 500.) then                  ! jdm 2/6/99
            bvec(j) = bvec(j) + alogk0(i)*vec(j,i)
            iint(i) = 1
          else if (alogk0(i) .eq. 500.) then
            iflgint = 1
            iint(i) = 0
          endif
   50   continue
   55 continue

      if (iflgint .ge. 1) then
        do 7 j = 1, nbasis
        do 6 k = j, nbasis
          w(j,k) = 0.d0
          do 5 i = 1, ntemp
            if (iint(i) .eq. 1) then
              w(j,k) = w(j,k) + vec(j,i)*vec(k,i)
            endif
    5       continue
          if (j .ne. k) w(k,j) = w(j,k)
    6     continue
    7   continue
        call ludcmp(w,nbasis,n0,indx,dd)
      endif

      call lubksb(w,nbasis,n0,indx,bvec)
      
      return
      end

      double precision function flogk(b,t)
c *****************************************************************************
c     FUNCTION FLOGK: This function calculates the decimal logarithm of the 
c     equilibrium constantof any reaction at any given temperature. B is a vector
c     holding the interpolation coefficients (obtained in subroutine FIT) and T 
c     is the temperature (ºC) at which the logK is going to be calculated.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by:
c     Arguments    : B
C                  : T
c     References   :
c     Comments     :
c *****************************************************************************

      implicit double precision (a-h,o-z)
      dimension b(5)

      temp = t + 273.15
      flogk = b(1)*dlog(temp)
     .      + b(2)
     .      + b(3)*temp
     .      + b(4)/temp
     .      + b(5)/(temp*temp)
      return     
      end


      SUBROUTINE MPROVE(A,ALUD,N,NP,INDX,B,X)
c *****************************************************************************
c    SUBROUTINE MPROVE: Improves a solution vector X of the linear set of
c    equations A.X=B. The matrix A and the vectors B and X are input, as is the
c    dimension N. Also input is ALUD, the LU decomposition of A as returned by 
c    the subroutine LUDCMP, and the vector INDX also returned by that routine.
c    On output, only X is modified to an improved set of values.

c     Written by   : T. Xu
c     Programmed by: Press et al. (1989)
c     Date         :
c     Modified   by:
c     Arguments    : A
c                  : ALUD
c                  : N
c                  : NP
c                  : INDX
c                  : B
c                  : X
c     References   : Press et al. (1989) Numerical recipes. The art of scientific
c                    computing (Fortran version). Cambridge University Press,
c                    pp. 42-43
c     Comments     :
c *****************************************************************************

      include 'paramete.inc'
c     implicit double precision (a-h,o-z)					!JDM 2/1/98
	PARAMETER (NMAX=100)
      DIMENSION A(NP,NP),ALUD(NP,NP),INDX(N),B(N),X(N),R(NMAX)
c     REAL*8 SDP
      DO 12 I=1,N
        SDP=-B(I)
        DO 11 J=1,N
          SDP=SDP+DBLE(A(I,J))*DBLE(X(J))
11      CONTINUE
        R(I)=SDP
12    CONTINUE
      CALL LUBKSB(ALUD,N,NP,INDX,R)
      DO 13 I=1,N
        X(I)=X(I)-R(I)
13    CONTINUE
      RETURN
      END
c*****************************************************************
