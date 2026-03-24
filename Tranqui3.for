C
C         CORE-LE-2D  version 1.0 (PC and VAX version)          19/12/1997
C             for modeling reactive solute transport in variably saturated 
C                                  porous media
C
C                 developed by:
C
C         transport and reactions are coupled by direct substitution approach
C-----------------------------------------------------------------------------
C    Consisting of the following files:
C
C  TRANQUI3.FOR   --- main program and coupling part
C  TRAN3.FOR      --- flow, solute and heat transport
C  INICHEM3.FOR   --- read and initialization of chemical data
C  GEOCHEM3.FOR   --- chemical reactions
C  DATABASE.FOR   --- read database
C            CHECKBAS.FOR   --- base switch (not working)
C
C  PARAMETE.INC   --- dimension parameter statements that is included
C                         in above source files
C  COMMON.INC     --- common statements that is included in above 6 source files
C
C  MASTER25.DAT   --- data base for constant temperature (25 °C)
C  MASTERTE.DAT   --- data base for variable temperature (0-300 °C)
C
C-----------------------------------------------------------------------------
C
C                               CAPABILITIES:
C
C  Flow in 2-D horizontal plane for a confined or an unconfined aquifer
C  Flow in 2-D vertical plane for a confined aquifer or a variably 
C       saturated zone
C  Flow in 3-D exhibiting a symmetry with respect to vertical axis
C       for a confined aquifer or a variably saturated zone
C  Point recharge and area recharge
C  Inhomogeneous, anisotropic porous media
C  Steady-state or unsteady-state for water flow
C  Unsteady-state for solute and heat transport;
C  Finite element techniques for spatial discretization
C  Numerical scheme for time can be implicit or explicit or mixture
C
C  General types of boundary conditions for water flow, solute and heat trans.
C  Boundary and recharge conditions for water flow, solute and 
C       heat transport can vary in time period
C
C  Solute transport including advection, diffusion and dispersion
C  Heat transport including conduction, dispersion and convection
C
C  Chemical reaction incluing equilibrium aqueous complexation, acid-base,
C       redox, dissolution-precipitation (mineral and gas), cation exchange 
C       by constant charge model and adsorption by diffuse layer model
C  Chemical heterogenity, and constant or variable temperature (heat 
C       transport is included to update chemical constants)
C  Chemical constants are directly read from data base modified from EQ3/EQ6
C-----------------------------------------------------------------------------
C

      PROGRAM CORE_LE_2D                                            !JDM 5/9/97

      USE PORTLIB, ONLY: CLOCK,TIMEF,SYSTEM,FDATE       !PC specific   !JDM 5/9/97

      INCLUDE 'PARAMETE.INC'
      INCLUDE 'COMMON.INC'

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)   !RJ M02/04/97
      COMMON/PERIOD/ TIMEINT(600), NSTEP(600),NTIMEINT   !RJ
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
      COMMON/BOUNDVC/BOUNDFC(30,600),NBOUNDFC !vari. trans.  bound
      COMMON/ADSORT/ XKD   !RJ M07/04/97
      COMMON/DESIN/ ALAMDA(mpri,mpri) !RJ 2/06/97
      COMMON/iter/it
      
      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),SS(MAXQM),
     1           THICK(MAXE),RECH(MAXE),NODE(MAXE,3),MAT(MAXE),
     2           XX(MAXP),Y(MAXP),THICKK(MAXE),H0(MAXP),IDBH(MAXP),
     3           HP(MAXP),Q1(MAXP),H(MAXP),Q2(MAXP),AREA(MAXE),
     4           BC(MAXE,6),GFLW(MAXP,MAXB),PFLW(MAXP),volum_ini(maxp),
     5           GPTFLW(MAXP,MAXB),BFLW(MAXP),HTEM(MAXP),W(MAXP,MAXB),
     6           CAUDAL(MAXP),VOLUM(MAXP),POR(MAXQM),volum_exc(maxp),
     7           DFM(MAXQM),DSL(MAXQM),DST(MAXQM),DXX(MAXE),DXY(MAXE),
     8           DYY(MAXE),VD(MAXE,2),IDBOC(MAXP),ALFA(MAXP),
     9           BTRAS(MAXP,MPRI),BTRAS1(MAXP,MPRI),GTRA(MAXP,MAXB),
     9           PTRA(MAXP),densec(MAXQM),porcin(MAXQM),   !RJ M07/04/97
     9           PORSW_D(MAXE),PARAUNS2(5),
     1           PORSWD_OLD(maxe)                            !RJ M19/11/97

      DIMENSION  PORT(MAXQM),DFMT(MAXQM),DSLT(MAXQM),DSTT(MAXQM),   !Heat trans.
     1           DXXT(MAXE),DXYT(MAXE),DYYT(MAXE),GHET(MAXP,MAXB),
     2           PHET(MAXP,MAXB),BHET(MAXP),TFLUX(MAXP),IDBOT(MAXP),
     3           TP(MAXP),TALFA(MAXP),BALUM(MAXP),BALUM_D(MAXP)       !RJ M19/11/97

      DIMENSION  PARAUNS(MAXQM,5),PORSW(MAXE),PORTSW(MAXE),
     1           PKREL(MAXE),CONDSA(MAXE,6),BGRAV(MAXE,3)         ! Unsaturated
      
      DIMENSION  RECHV(MAXE),IRECH(MAXE),HPV(MAXP),Q1V(MAXP),
     1           IQ(MAXP),ROLD(MNOD,MPRI),UOLD(MNOD,MPRI),                                        ! variable flow boundary
     2           ITFLUX(MAXP)                                     ! variable heat boundary
      
      DIMENSION  WeTab(3,maxe),listne(maxp)                         ! upsteam weighting

      DIMENSION  IEXHAUST(MNOD,MMIN)     
      
      DIMENSION  VOLRET(MAXP),volum_old(maxp)                                       !RJ 09/06/97 RETARDO
C
C-------------Read general control (+ transport) input and output file names
C

      CHARACTER*30 INPUTtra,OUTtra, textout
      CHARACTER*24 TIMETOT1,TIMETOT2                               !JDM 5/9/97
      REAL*8       ELAPTIME,CPUTOT,CPUTIME,VOLUML,VOLUML_D,
     1             VOLUML_D1,EPS                                   !JDM 5/9/97

      INTEGER*4    ICLEARFILES,NODEWRITE,IDONE                     !JDM 5/9/97
      REAL*4       HOURS,MINUTES,SECONDS

      NODEWRITE=0
      ICLEARFILES = SYSTEM('CLS')                    !PC specific  !JDM 5/9/97
      IDONE=0

C     JDM 15/1/98 Start modification

      CALL FDATE(DAY)                                 !PC specific
C      CALL TIME(HOUR)                                !PC specific
      CALL FPERROR
      CALL FLPARS

c      write (6,*)
c      write (6,*)
c      write (6,*) '----------------------------------------------------'
c      write (6,9)  epsilon(eps)                      !PC specific
c      write (6,11) tiny(eps)                         !PC specific
c      write (6,15) huge(eps)                         !PC specific
c      write (6,*)
c      write (6,12) 
c      write (6,13) minexponent(eps)                  !PC specific
c      write (6,14) maxexponent(eps)                  !PC specific
c  9   format (1X, 'Machine epsilon          ==> ', E22.15E3)
c 11   format (1X, 'Smallest positive number ==> ', E22.15E3)
c 15   format (1X, 'Largest  positive number ==> ', E22.15E3)
c 12   format (1X, 'Exponent range:')
c 13   format (1X, '                    from ==> ', I5)
c 14   format (1X, '                   up to ==> ', SP, I5)
c      write (6,*) '----------------------------------------------------'
c      write (6,*)
c      write (6,*)

C JDM 15/1/98 End modification

      TIME     = 0.0D0
      CPUTOT   = 0.0D0
      VOLUML   = 0.0D0
      VOLUML_D = 0.0D0
      VOLUML_D1= 0.0D0
      NDE      = 0

c     Code identification strings (jdm 17/6/99
c -----------------------------------------------------------------
      CODE='CORE_LE_2D v.1.1a (28/11/1999)'
      WRITE(6,650)
      WRITE(6,*)
  650 FORMAT(5x,'CORE_LE_2D version 1.1a, generated on 28/11/1999')
c -----------------------------------------------------------------


      WRITE(*,5)
   5  FORMAT(/2X,'Type transport input file name  ==>  ',$)

C      INPUTtra='GEOMET.INP'
      READ(*,'(A30)') INPUTtra
      OPEN(UNIT=8,FILE=INPUTtra,STATUS='UNKNOWN')
      WRITE(*,6)
   6  FORMAT(/2X,'Type transport output file name ==>  ',$)
C      OUTtra  ='CHEQUEO.OUT'
      READ(*,'(A30)') OUTtra
      OPEN(UNIT=9,FILE=OUTtra,STATUS='UNKNOWN')
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      
c	OPEN(UNIT=100,FILE='MSblan.txt',STATUS='UNKNOWN')  ! Cbyang modified Feb 4, 2002
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      WRITE(9,907) TRIM(OUTtra),TRIM(DAY),TRIM(CODE)
  907 FORMAT('# ',A15,'. Generated on ',A24,' by ',A28)

      TIMETOT1=CLOCK()                               !PC specific  !JDM 5/9/97
      ELAPTIME=TIMEF()                               !PC specific  !JDM 5/9/97
C
C---------------------------------------READ input data of solute transport
C
      CALL  READTRA(IOFLU,IODIRE,IOTPA,HTEM,IHEAT,
     1            NELE,NMA,PK1,PK2,ANGLE,SS,RECH,THICK,POR,DFM,DSL,
     2            DST,NODE,MAT,XX,Y,IDBH,HP,Q1,ALFA,H0,IOFVC,VD,
     3            IDBOC,XITA1,XITA2,THICKK,PARAUNS,IRECH,IQ,densec,
     4            porcin,itprl, nt) !rj M06/03/97
C
C-----------------------------------------READ input data of heat transport
C
      IF(IHEAT.EQ.1) THEN
        CALL  READHEAT(MAXP,MAXQM,NNOD,NMA,POR,PORT,DFMT,DSLT,
     1                 DSTT,RHOCW,IDBOT,TP,TFLUX,TALFA,ITFLUX)
      ENDIF
C
C-------------------------Calculate geometric quantities of finite elements
C
      CALL ELE_CONSTANT(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NBAND,NMA,
     1         THICK,POR,NODE,MAT,XX,Y,BC,AREA,IERR)

C
C---------------------- Initial mass balance ----------------------
C
      DO L=1,NELE
         MATL=MAT(L)
         IF(IOTPA2 .EQ. 2) THEN
           DO  IPARA=1,5
             PARAUNS2(IPARA)=PARAUNS(MATL,IPARA)
           ENDDO
           I=NODE(L,1)
           J=NODE(L,2)
           K=NODE(L,3)
           HPE=(H0(I)+H0(J)+H0(K))/3.0        !pressure head in element
          
           IF(HPE .LT. -1.0D-10) THEN
             CALL  FUNCTION1_UNSAT(itprl,PARAUNS2,HPE,SR,PKRL,SW)  !rj M06/03/97
           ELSE
             SW=1.0
             PKRL=1.0
           END IF

           PORSW(L)=POR(MATL)*SW         ! porosity occupied by water
           PORSW_D(L)=PORCIN(MATL)*SW    ! porosity occupied by water
           PKREL(L)=PKRL                 ! relative conductivity
         ELSE
           PORSW(L)=POR(MATL)
           PORSW_D(L)=PORCIN(MATL)
         ENDIF
      ENDDO

      DO 35 MM=1,NNOD
        VOLUM(MM)  = 0.0D0
	  VOLUM_EXC(MM)=0.d0
        BALUM(MM)  = 0.0D0
        BALUM_D(MM)= 0.0D0
  35  CONTINUE

      DO 55 L=1,NELE
         VOLUML=AREA(L)*THICKK(L)*PORSW(L)
         VOLUML_D=AREA(L)*THICKK(L)*(PORSW(L)-POR(MAT(L))
     1              +PORCIN(MAT(L))+XKD*DENSEC(MAT(L)))
         VOLUMLdD=AREA(L)*THICKK(L)*(PORSW(L)-POR(MAT(L))
     1              +PORCIN(MAT(L)))
         VOLUML_D1=AREA(L)*THICKK(L)
         DO 60 L1=1,3
            MM=NODE(L,L1)
            volum_exc(mm)=volum_exc(MM)+volumldd/3.0
            VOLUM(MM)=VOLUM(MM)+VOLUML/3.0
            VOLUM_ini(MM)=VOLUM_ini(MM)+VOLUMLdd/3.0
            BALUM(MM)=BALUM(MM)+VOLUML_D/3.0
            BALUM_D(MM)=BALUM_D(MM)+VOLUML_D1/3.0
  60     CONTINUE
  55  CONTINUE

C------------------------Initialize the indicater of exhausted mineral------      
C-----------------IEXHAUST(i,l)=1, No exhausted, IEXHAUST(i,l)=0,exhuasted------  
      DO I=1,NNOD                                       !10/nov/99 kin zh       
	DO L=1,NMIN                                       !        .         
	IEXHAUST(I,L)=1                                   !        .         
	ENDDO                                             !        .         
	ENDDO                                             !10/nov/99 kin zh       
C
C-----------------------------------------READ and initialize chemical data
C
      CALL INIT(NODEWRITE,volum_ini,volum_exc,VOLUM,BALUM_D)
C
C---------------------------------------------------------Read restart data
C
      IF(IRESTART.EQ.1) THEN
        OPEN (UNIT=21,FILE='RESTART.DAT',STATUS='OLD')
        CALL READ_RESTART(IT,TIME0,H,T,IHEAT)
        TIME=TIME0
        CLOSE (UNIT=21)
      END IF

      CALL CIEMAT_MASS(IT,DT,TIME,CAUDAL,Q2,BALUM,XX,Y)
C
C-------------------------------------------------------Write initial data
C
      IF(NWDIM.EQ.1) CALL WRITEX1D(IT,TIME,XX,Y,VOLUM,volum_ini,
     1                    volum_exc,BALUM,BALUM_D)
      IF(NWDIM.EQ.2) CALL WRITEX2D(IT,TIME,XX,Y,VOLUM,volum_ini,
     1                    volum_exc,BALUM,BALUM_D)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC      
      CALL WRITET (IT,TIME,XX,Y,nodewrite,volum_ini,volum_exc, 
     1                 balum_d,VOLUM)   ! CBYANG ADDED HERE MAR 11,2002 
      CALL WRITE_MASS(0,0,0,CAUDAL,Q2,idboc,			   ! In oder to get the 
     1	         volum_exc,BALUM,nt) ! initial moles
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
                        !  Cbyang modified Feb 5, 2002

C      CALL WRITET (IT,TIME,XX,Y,nodewrite)             !JDM 16/3/99
C
C ---------------------- FIN calculo de masa inicial ----------------------
C----------------------- Write iteration information ----------------------
C

      CPUTIME = TIMEF()                                         !PC specific !JDM 7/9/97
      CALL WRITE_ITER (IT,TIME,NT,IOFLU, CPUTIME,CPUTOT)	      !JDM 19/12/97
C
C-----------------------------------------------------------------------------  
C--------------------------- STARTING MAIN LOOP IN TIME ----------------------
C-----------------------------------------------------------------------------
C
C              (Geochemistry loop is located in subroutine COUPLE)
C
      IT=0
      TIME=0.0
      IF(IRESTART.EQ.1) TIME=TIME0

      DO 400 ITIME=1,NTIMEINT
        DT=TIMEINT(ITIME)/NSTEP(ITIME)
        NSTEPI=NSTEP(ITIME)
        DO 400 ISTEP=1, NSTEPI
          TIME = TIME + DT
          IT   = IT   + 1

C
C-----------------------------Solve flow equation------------------
C

        IF(IOFLU .NE. 0 .OR. IT .EQ. 1) THEN
C
C-------------------------Update boundary and recharge conditions
C
          IF(NBOUNDFH .GT. 0 .AND. IOFLU .EQ. 1 .AND. ISTEP .EQ. 1) THEN
            CALL UPDATE_BOUNDH(MAXP,MAXE,NNOD,NELE,RECH,HP,Q1,
     1                                  RECHV,IRECH,HPV,Q1V,IQ)
          ENDIF
C
C----------------------Calculate areal recharge in terms of nodes
C
          IF((NBOUNDFH.GT.0 .AND. ISTEP.EQ.1) .OR. IT.EQ.1) THEN
            CALL  AREA_RECHARGE(MAXP,MAXE,NNOD,NELE,NODE,AREA,RECH,Q2)
          END IF

          DO II=1,NNOD                       !RJ M24/09/98
           VOLUM_OLD(II)=VOLUM_exc(II)         !RJ M24/09/98
          ENDDO                              !RJ M24/09/98

          DO II=1,NELE                       !RJ COURANT
            PORSWD_OLD(II)=PORSW_D(II)      !RJ COURANT
          ENDDO                              !RJ COURANT


          IF(IOTPA.EQ.0 .OR. IOTPA.EQ.1) THEN                          ! saturated flow
            CALL FLOW_SAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,NBAND,       
     1              NMA,PK1,PK2,ANGLE,SS,THICK,NODE,MAT,BC,AREA,GFLW,
     2              PFLW,GPTFLW,W,IDBH,Q1,Q2,HP,ALFA,BFLW,IT,DT,HTEM,       
     3              VOLUM,TIME,H0,H,THICKK,POR,XITA1,IOFLU,IOTPA,XX,Y,
     5              BALUM,volum_exc,PORCIN,BALUM_D,DENSEC,XKD,
     6              IOWRITE,NFILES)                               !rj M06/04/97
          ELSE                                                         ! Unsaturated flow
            CALL FLOW_UNSAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,
     1           NBAND,NMA,PK1,PK2,ANGLE,SS,THICK,NODE,MAT,BC,AREA,
     2           GFLW,PFLW,GPTFLW,W,IDBH,Q1,Q2,HP,ALFA,BFLW,
     3           IT,DT,HTEM,VOLUM,TIME,H0,H,THICKK,POR,XITA1,IOFLU,
     4           IOTPA,XX,Y,PARAUNS,CONDSA,BGRAV,PORSW,PKREL,ITPRL,
     5           BALUM,volum_exc,PORCIN,BALUM_D,DENSEC,PORSW_D,XKD,
     6           IOWRITE,nfiles)                               !rj M06/04/97
          ENDIF

           

        ENDIF
C
C------Calculate velocity and nodal caudal from boundary and point recharge  
C    
        IF(IOFLU.NE.0 .OR. IT.EQ.1)  THEN
          CALL VY_CAUDAL(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,PK1,PK2,ANGLE,
     1                   THICKK,MAT,H,BC,VD,Q1,ALFA,HP,CAUDAL,IDBH,NODE,
     2                   AREA,IOFVC,POR,PORSW,PKREL,IT,IOTPA)
        ENDIF
C
C-------------------------------------- RJ M17/02/98 ACTUALIZACION PORSW
C
        IF (IOFLU.EQ.0.AND.IOTPA.NE.2) THEN
          DO  IL=1,NELE
            MATL=MAT(IL)
            PORSW(IL)=POR(MATL)
            PORSW_D(IL)=PORCIN(MATL)
            PKREL(IL)=1.0
          ENDDO
        ENDIF

	  IF (IOTPA.NE.2) THEN
          DO  IL=1,NELE
            MATL=MAT(IL)
            PORSW(IL)=POR(MATL)
            PORSW_D(IL)=PORCIN(MATL)
            PKREL(IL)=1.0
          ENDDO
        ENDIF

C
C----------------------------------------------Call heat transport package
C
        IF(IHEAT.EQ.1) THEN
          CALL TT_HEAT(NELE,NMA,NBAND,TIME,IT,DT,THICKK,PORT,
     1                 DFMT,DSLT,DSTT,MAT,VD,DXXT,DXYT,DYYT,NODE,AREA,
     2                 BC,GHET,PHET,GPTFLW,BHET,IDBOT,TP,CAUDAL,Q2,W,
     3                 XITA2,IOFLU,RHOCW,XX,TFLUX,TALFA,ITFLUX,PORSW,
     4                 PORTSW,POR,Y)
        ENDIF
C
C-----------------------------------------Calculate dispersion coefficient
C      
        IF(IOFLU.NE.0 .OR. IT.EQ.1)  THEN
          CALL CC_DISP(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,THICKK,
     1              DFM,DSL,DST,MAT,VD,DXX,DXY,DYY,POR,PORSW,
     2              porcin)
        ENDIF
C------------------------Construct coefficient matrix for solute transport
      
        IF(IOFLU .NE. 0 .OR. IT .EQ. 1 .OR. 
     1                    (NBOUNDFC .GT. 0 .AND. ISTEP .EQ. 1)) THEN
C          do iii=1,nma                                                   !RJ M07/04/97
C            ret(iii)=((densec(iii)*xkd)/POR(iii))+(porcin(iii)/POR(iii)) !RJ M07/04/97
C          enddo                                                          !RJ M07/04/97
          DO ii=1,nele                                                    !RJ M07/04/97
            MATL=MAT(II)
           PORSW(II)=(PORSW(II)-POR(MATL)+PORCIN(MATL))+XKD*DENSEC(MATL)  ! factor de retardo
          ENDDO                                                         !RJ M07/04/97

          DO  MM=1,NNOD                                      !RJ 09/06/97
            VOLRET(MM)=1.0                                   !RJ 09/06/97
          ENDDO                                              !RJ 09/06/97

c         DO  L=1,NELE                                       !RJ 09/06/97
c           MATL=MAT(L)                                      !RJ 09/06/97
c           VORE=RET(MATL)                                   !RJ 09/06/97
c           DO  L1=1,3                                       !RJ 09/06/97
c              MM=NODE(L,L1)                                 !RJ 09/06/97
c              VOLRET(MM)=VOLRET(MM)+VORE/3.0                !RJ 09/06/97
c           ENDDO                                            !RJ 09/06/97
c        ENDDO                                               !RJ 09/06/97

          CALL CC_MATRIX(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NBAND,
     1              NMA,THICKK,PORSW,MAT,DXX,DXY,DYY,NODE,AREA,
     2              BC,VD,GTRA,PTRA)
C
C --- RJ M02/06/97 -------------------------------- inicio
C
c         CALL DESINTEGR(NBAND,NNOD,VOLUM,GTRA)

C --- RJ M02/06/97 -------------------------------- fin
C
C------------------- Modify matrix for upstream weighting of advection
C
          CALL Peclet(maxp,maxe,nnod,nele,XX,Y,node,Dxx,Dyy,Vd,Pecl)

c RJ courant number ..................................

          CALL Courant(maxp,maxe,nnod,nele,XX,Y,node,DT,PORSWD_OLD,
     1             PORSW_D,Vd,Cour)
        
C          IF(IT.EQ.1) THEN
C            CALL WRITE_PE_CO(IT,TIME,Pecl,Cour,IOWRITE,NFILES,IDONE)
C	      IDONE=1
C	    ENDIF

C          IF(MOD(IT,NWXY).EQ.0 .AND. IT .NE.1)  THEN 
C            CALL WRITE_PE_CO(IT,TIME,Pecl,Cour,IOWRITE,NFILES,IDONE)
C          ENDIF

C RJ end  ............................................

c          IF(PECL .GT. 2.0) THEN 
c            CALL CC_MATRIXup(MAXP,MAXE,MAXB,NNOD,NELE,NBAND,THICKK,
c     1                       NODE,AREA,BC,GTRA,VD,XX,Y,WeTAB,
c     2                       Dxx,Dyy,Dxy,listne,gptflw)
c          ENDIF
C
C--------------------------------------------- Modify matrix for Decay
C        CALL  CC_DECAY(NBAND,NNOD,MAXB,MAXP,GTRA,VOLUM,Retard,Kdecay)
C
        ENDIF
C
C-------------------------------Count solute transport boundary conditions
C---------------------------------Update boundary concentrations
C
        IF(NBOUNDFC .GT. 0 .AND. ISTEP .EQ. 1) THEN
           CALL  UPDATE_BOUNDC
        ENDIF

        IF(IOFLU .NE. 0 .OR. IT .EQ. 1 .OR. 
     1                    (NBOUNDFC .GT. 0 .AND. ISTEP .EQ. 1)) THEN
          CALL  CC_BOUND(NBAND,IDBOC,CAUDAL,Q2,GTRA,BTRAS,PORCIN,POR)
        ENDIF
C
C-----------Count initial conditions and capacity term of solute transport 
C
        CALL CC_INITIAL(NBAND,DT,IDBOC,BTRAS,BTRAS1,
     1            GTRA,PTRA,GPTFLW,W,XITA2)
C
C---------------Solve solute transport equations and couple with reactions
C
        CALL COUPLE(NBAND,IT,DT,W,BTRAS1,volum_old,VOLUM,
     1              volum_exc,VOLRET,GPTFLW,PTRA,IDBOC,
     1              XITA2,BALUM_D,TIME)                !RJ 09/06/97

        IF(IRETURN .EQ. 1) THEN
          TIME=TIME-DT
          GOTO 599
        ENDIF
C
C--------------------------Reset variables for next time step calculations
C
        CALL RESET(IDBOC,IEXHAUST,ROLD)                 !10/nov/99 kin zh
C
C-------------------------Write results (versus node) for given time steps
C
        IF(MOD(IT,NWXY).EQ.0) THEN 
          IF(NWDIM.EQ.1) CALL WRITEX1D(IT,TIME,XX,Y,VOLUM,volum_ini,
     1                    volum_exc,BALUM,BALUM_D) !RJ M19/11/97 
          IF(NWDIM.EQ.2) CALL WRITEX2D(IT,TIME,XX,Y,VOLUM,volum_ini,
     1                    volum_exc,BALUM,BALUM_D) !RJ M19/11/97
        ENDIF

        IF(MOD(IT,NWTI).EQ.0) THEN 
          CALL WRITET (IT,TIME,XX,Y,nodewrite,volum_ini,volum_exc,
     1                 balum_d,VOLUM)    !,ijk,jkl)  CBYANG MODIFIED HERE mAR 11,2002 !ijk and jkl are dummy variables jdm 16/6/99
        ENDIF

        IF(MOD(IT,NWTI).EQ.0) THEN
          CALL WRITE_PE_CO(IT,TIME,Pecl,Cour,IOWRITE,NFILES,IDONE)
	    IDONE=1
	  ENDIF

C        IF(MOD(IT,NWXY).EQ.0 .AND. IT .NE.1)  THEN 
C          CALL WRITE_PE_CO(IT,TIME,Pecl,Cour,IOWRITE,NFILES,IDONE)
C        ENDIF


C       ENDIF
C------------------------------Write results (versus time) for given nodes
C
C        IF(MOD(IT,NWTI) .EQ. 0)  THEN 
C          CALL WRITET (IT,TIME,XX,Y)
C        ENDIF
C
C------------------------Write modeling progress and iteration information
C
        CPUTIME = TIMEF()                            !PC specific  !JDM 7/9/97

        WRITE(*,223) NT-IT,IT, TIME, CPUTIME                                       !JDM 7/9/97
 223    FORMAT(5X,I5,4X,I5,5X,E14.8,6X,F9.2)                                          !JDM 7/9/97
        CALL WRITE_ITER (IT,TIME,NT,IOFLU, CPUTIME, CPUTOT)        !JDM 19/12/97
C
C-------------------------------------------Write mass balance information
C
        CALL WRITE_MASS(IT,DT,TIME,CAUDAL,Q2,idboc,volum_exc,BALUM,nt)
        CALL CIEMAT_MASS(IT,DT,TIME,CAUDAL,Q2,BALUM,XX,Y)   !RJ M04/04/97
C
      do inod=1,nnod
	if(idbh(inod).eq.3) then
       write(998,'(I7,2x,e15.5)')inod,caudal(inod)  ! Para escribir el caudal en nudos con condición mixta
      end if
	enddo 
400   CONTINUE

C-------------------------------------------------------------------------------
C---------------------------- ENDDING MAIN LOOP IN TIME ------------------------
C-------------------------------------------------------------------------------
C
C------------------------------------------------Write data to restart.dat
C
 599  CONTINUE
c599   OPEN (UNIT=21,FILE='Restart.dat',STATUS='unknown')
c      CALL WRITE_RESTART(IT,TIME,H,IHEAT,IOTPA,Y)
c      CLOSE (UNIT=21)                           !RESTART.DAT
C
C-------------------------------------------------------Close unit numbers
C
      CLOSE (UNIT=1)
      IF (IOWRITE(3) .EQ. 1)  CLOSE (UNIT=2)    !OUTCHE
      IF (IOWRITE(1) .EQ. 1)  CLOSE (UNIT=7)    !INPUTHET
      CLOSE (UNIT=8)                            !INPUTTRA
      CLOSE (UNIT=9)                            !OUTTRA
      IF (IOWRITE(11) .EQ. 1) CLOSE (UNIT=10)   !OUTSPX
      IF (IOWRITE(13) .EQ. 1) CLOSE (UNIT=11)   !OUTPHX
      IF (IOWRITE(15) .EQ. 1) CLOSE (UNIT=12)   !OUTMIX
      IF (IOWRITE(17) .EQ. 1) CLOSE (UNIT=14)   !OUTPEX
      IF (IOWRITE(12) .EQ. 1) CLOSE (UNIT=15)   !OUTSPT
      IF (IOWRITE(14) .EQ. 1) CLOSE (UNIT=16)   !OUTPHT
      IF (IOWRITE(16) .EQ. 1) CLOSE (UNIT=17)   !OUTMIT
      IF (IOWRITE(18) .EQ. 1) CLOSE (UNIT=19)   !OUTPET
      IF (IOWRITE(19) .EQ. 1) CLOSE (UNIT=24)   !OUTADX
C     CLOSE (UNIT=25)                           !OUTEXT
      IF (IOWRITE(24) .EQ. 1) CLOSE (UNIT=26)   !OUTSIX    !JDM 13/4/98
      IF (IOWRITE(25) .EQ. 1) CLOSE (UNIT=27)   !OUTSIT    !JDM 13/4/98
      IF (IOWRITE(26) .EQ. 1) CLOSE (UNIT=28)   !OUTMASOL  !JDM 19/12/97
      IF (IOWRITE(20) .EQ. 1) CLOSE (UNIT=29)   !OUTADT
      IF (IOWRITE(8)  .EQ. 1) CLOSE (UNIT=41)   !OUTWT
      IF (IOWRITE(4)  .EQ. 1) CLOSE (UNIT=61)   !OUTHX
      IF (IOWRITE(5)  .EQ. 1) CLOSE (UNIT=63)   !OUTHT
      IF (IOWRITE(6)  .EQ. 1) CLOSE (UNIT=71)   !OUTVT     !RJ M03/04/97
      IF (IOWRITE(23) .EQ. 1) CLOSE (UNIT=72)   !OUTEXX    !JDM 17/12/97
      IF (IOWRITE(7)  .EQ. 1) CLOSE (UNIT=75)   !OUTFT     !RJ M03/04/97
      IF (IOWRITE(22) .EQ. 1) CLOSE (UNIT=76)   !OUTCSEC   !JDM 17/12/97
      IF (IOWRITE(27) .EQ. 1) CLOSE (UNIT=78)   !OUTMPREC  !JDM 19/12/97
      IF (IOWRITE(9)  .EQ. 1) CLOSE (UNIT=81)   !OUTTEX
      IF (IOWRITE(10) .EQ. 1) CLOSE (UNIT=83)   !OUTTET
      IF (IOWRITE(28) .EQ. 1) CLOSE (UNIT=88)   !NODBAL    !JDM 19/12/97
      IF (IOWRITE(32) .EQ. 1) CLOSE (UNIT=89)   !OUTPECLET !JDM 30/03/99
c      IF (IOWRITE(33) .EQ. 1) CLOSE (UNIT=92)   !OUText     !Yang 11/03/2002


C-----------------------------------Time statistics of the run

      TIMETOT2=CLOCK()                               !PC specific  !JDM 5/9/97
      ELAPTIME=TIMEF()                               !PC specific  !JDM 5/9/97
      ICLEARFILES=SYSTEM('CLS')                      !PC specific  !JDM 5/9/97

      write(*,*)                                                   !JDM 5/9/97
      write(*,*)                                                   !JDM 5/9/97
      write(*,775) TIMETOT1                                        !JDM 5/9/97
      write(*,776) TIMETOT2                                        !JDM 5/9/97
      write(*,*)

      IF (IOWRITE(21) .EQ. 1) THEN
        write(39,*)                                                !JDM 5/9/97
        write(39,*)                                                !JDM 5/9/97
        write(39,775) TIMETOT1                                     !JDM 5/9/97
        write(39,776) TIMETOT2                                     !JDM 5/9/97
        write(39,*)
      ENDIF

      call time_stamp(elaptime, hours, minutes, seconds)           !JDM 7/9/97

      write(*,777) hours                                           !JDM 7/9/97
      write(*,778) minutes                                         !JDM 7/9/97
      write(*,779) seconds                                         !JDM 7/9/97

      IF (IOWRITE(21) .EQ. 1) THEN
        write(39,777) hours                                        !JDM 7/9/97
        write(39,778) minutes                                      !JDM 7/9/97
        write(39,779) seconds                                      !JDM 7/9/97
      ENDIF

 775  format(/2X,'Job started at   ==> ', A8, ' (local time)')    !JDM 5/9/97
 776  format(/2X,'Job finished at  ==> ', A8, ' (local time)')    !JDM 5/9/97
 777  format(/2X,'Elapsed CPU time ==> ', F4.0,'   hours')        !JDM 5/9/97
 778  format(/2X,'                 ==> ', F4.0,'   minutes')      !JDM 5/9/97
 779  format(/2X,'                 ==> ', F6.2,' seconds')        !JDM 5/9/97

      write(*,*)
      write(*,*)

      IF (IOWRITE(21) .EQ. 1) CLOSE (UNIT=39)

      CALL BEEPQQ(100,500)                          !PC specific  JDM 15/1/98

      STOP '                  CORE-LE-2D stop. Normal exit'	                  !JDM 5/9/97
      END


      subroutine assign (n,volum,balum_d)
c *****************************************************************************
c     SUBROUTINE ASSIGN: This subroutine assigns the chemical system according
c     to the base of primary species previously known for the node (n)
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : N
c                  : VOLUM
c                  : BALUM_D
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      dimension coef(5), volum(maxp), balum_d(maxp)

      nbas=ibas(n)
      tc2=tc(n)

      if (iotpa2 .ne. 2) phi2=phi(n)
      if (iotpa2 .eq. 2) phi2=volum(n)/balum_d(n)
      phi3=phi(n)

      do i=1,npri
        nbp(i)=nbb(i,nbas)
        zp(i)=z(nbp(i))
      end do

      do j=1,naqx
        nbs(j)=nbb(npri+j,nbas)
        zs(j)=z(nbs(j))
        eks(j)=ekb(j,nbas)
        if (itemp.eq.1) then
          do k=1,5
            coef(k)=ekcoefb(j,k,nbas)
          end do
          eks(j)=fek(coef,tc2)
        end if
        do i=1,npri
          stqs(j,i)=stqb(j,i,nbas)
        end do
      end do

      nsec=naqx

      do j=1,nmin
        ekm(j)=ekb(nsec+j,nbas)
        if (itemp.eq.1) then
          do k=1,5
            coef(k)=ekcoefb(nsec+j,k,nbas)
          end do
          ekm(j)=fek(coef,tc2)
        end if
        do i=1,npri
         stqm(j,i)=stqb(nsec+j,i,nbas)
        end do
      end do
      nsec=nsec+nmin

      do j=1,ngas
        ekg(j)=ekb(nsec+j,nbas)
        if (itemp.eq.1) then
          do k=1,5
            coef(k)=ekcoefb(nsec+j,k,nbas)
          end do
          ekg(j)=fek(coef,tc2)
        end if
        do i=1,npri
          stqg(j,i)=stqb(nsec+j,i,nbas)
        end do
      end do
      nsec=nsec+ngas

      do j=1,nads
        ekd(j)=ekb(nsec+j,nbas)
        if (itemp.eq.1) then
          do k=1,5
            coef(k)=ekcoefb(nsec+j,k,nbas)
          end do
          ekd(j)=fek(coef,tc2)
        end if
        do i=1,npri
          stqd(j,i)=stqb(nsec+j,i,nbas)
        end do
      end do
      nsec=nsec+nads

      do j=1,nexc
        ekx(j)=ekb(nsec+j,nbas)

C        if (itemp.eq.1) then                          !jdm 31/3/98 no se calcula la K 
C          do k=1,5									 ! de intercambio a T variable
C            coef(k)=ekcoefb(nsec+j,k,nbas)			 !jdm 31/3/98
C          end do										 !jdm 31/3/98
C          ekx(j)=fek(coef,tc2)						 !jdm 31/3/98
C        end if										 !jdm 31/3/98
        do i=1,npri
         stqx(j,i)=stqb(nsec+j,i,nbas)
        end do
      end do

      nw=nwb(nbas)
      nh=nhb(nbas)
      noh=nohb(nbas)
      ne=neb(nbas)
      nd=ndb(nbas)

      return
      end


      double precision function fek(coef,tc2)
c *****************************************************************************
c     FUNCTION FEK: This function calculates the equilibrion constant at any
c     temperature.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : COEF2
c                  : TC2
c     References   :
c     Comments     : 
c *****************************************************************************

      implicit double precision (a-h,o-z)

      dimension coef(5) 

      tk=tc2+273.15
      fek=coef(1)*dlog(tk)+coef(2)+coef(3)*tk+coef(4)/tk+coef(5)/tk/tk
      fek=fek*dlog(1.0d+1)

      return
      end


      SUBROUTINE COUPLE (NBAND,IT,DT,W,BTRAS1,volum_old,VOLUM,
     1                   volum_exc,VOLRET,
     1                   GPTFLW,PTRA,IDBOC,XITA2,balum_d,TIME)           !RJ 09/06/97
c *****************************************************************************
c     SUBROUTINE COUPLE: This subroutine couples flow and transport to the 
c     chemical calculations
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : NBAND
c                  : IT
c                  : DT
c                  : W
c                  : BTRAS1
c                  : VOLUM_OLD
c                  : VOLUM
c                  : VOLUM_EXC
c                  : VOLRET
c                  : GPTFLW
c                  : PTRA
c                  : IBDOC
c                  : XITA2
c                  : BALUM_D
c                  : TIME
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      common/coupling/ut(mnod,mpri),r(mnod,mpri),icall(maxp)
      common/matrit/alfa(mnod,mnod),beta(mnod)
      COMMON/DESIN/ ALAMDA(mpri,mpri)                        !RJ 2/06/97
C------------------RJ --------------------------------
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)        !RJ M02/04/97
C------------------RJ --------------------------------
      DIMENSION  GPTFLW(MAXP,MAXB),PTRA(MAXP),volum_old(maxp),
     1           CC(MAXP),IDBOC(MAXP),UTEM(MAXP,MPRI),BALUM_D(MAXP),
     2           W(MAXP,MAXB),BTRAS1(MAXP,MPRI),VOLUM(MAXP),
     3           VOLUM_EXC(MAXP),ROLD(MNOD,MPRI),BIC(MNOD,MPRI),
     4           VOLRET(MAXP),DATAPREC(MAXP,MMIN),DATACM(MAXP,MMIN),
     5           POLD(MNOD,MMIN),RKIN(MAXP,MPRI)                         !10/nov/99 kin zh
C
C-------------------------------Set zero for measuring number of iterations
C
      ITERTR   = 0        ! Counter of transport iterations
      MAXITCH  = 0        ! Maximum iterations of solving whole chemistry
      AVERITCH = 0.0
      COUNTCH  = 0.0
      MAXITAD  = 0        ! Maximum iterations of solving adsorption
      AVERITAD = 0.0
      COUNTAD  = 0.0
c--------------------------------------!nov/2001 cambio de sitio de pold --
C--------------------------------------!10/nov/99 kin zh--------------------      
c        DO I=1,NNOD                                                            
c          DO J=1,NMIN                                                          
c            POLD(I,J)=P(I,J)                                                 
c          ENDDO                                                                
c        ENDDO                                                                
C--------------------------------------!10/nov/99 kin zh---------------------      
c--------------------------------------!nov/2001 cambio de sitio de pold --
C
C----------------------------------------Give initial values or estimations
      IF(IT.EQ.1) THEN
        DO 721 I=1,NNOD
          DO 722 K=1,NPRI
            R(I,K)=0.D0
            UTEM(I,K)=U(I,K)
 722      CONTINUE
 721    CONTINUE
      ENDIF
C
C---------Reset ICALL array for sequential partly-iterative approach(SPIA)
C
      DO 727 I=1,NNOD
        ICALL(I)= 1
 727  CONTINUE


      DO II=1,NNOD
         DO JJ=1,NMIN
            P(II,JJ)=P(II,JJ)*VOLUM_OLD(II)/VOLUM_EXC(II)          
         ENDDO
         DO JJ=1,NEXC
            X(II,JJ)=X(II,JJ)*VOLUM_OLD(II)/VOLUM_EXC(II)          
         ENDDO
         DO JJ=1,NGAS
            G(II,JJ)=G(II,JJ)*VOLUM_OLD(II)/VOLUM_EXC(II)          
         ENDDO
         DO JJ=1,NADS
            D(II,JJ)=D(II,JJ)*VOLUM_OLD(II)/VOLUM_EXC(II)          
         ENDDO
      ENDDO

c--------------------------------------!nov/2001 cambio de sitio de pold --
C--------------------------------------!10/nov/99 kin zh--------------------      
        DO I=1,NNOD                                                            
          DO J=1,NMIN                                                          
            POLD(I,J)=P(I,J)                                                 
          ENDDO                                                                
        ENDDO                                                                
C--------------------------------------!10/nov/99 kin zh---------------------      
c--------------------------------------!nov/2001 cambio de sitio de pold --

C
C-------------Add source or sink term due to reactions to independent term
C
      if (iowrite(31).eq.1) then
        open(unit=52,file='Log3.out',status='unknown')
      endif

1100  ITERTR=ITERTR+1
      DO 740 K=1,NPRI

C        IF(K.EQ.ND) GOTO 740            ! AD is not subject to transport

        SUMLAM=0.0D0                               !RJ M03/06/97

        DO IJ=K+1,NPRI                             !RJ M03/06/97
          SUMLAM=SUMLAM+ALAMDA(K,IJ)               !RJ M03/06/97
        ENDDO                                      !RJ M03/06/97

        SUMDT=SUMLAM*DT                            !RJ M03/06/97

        DO 740 I=1,NNOD

          UT(I,K)=BTRAS1(I,K)
            IF(IDBOC(I) .NE. 1) THEN
c              UT(I,K)=UT(I,K)+VOLUM(I)*R(I,K)
             UT(I,K)=UT(I,K)+R(I,K)+RKIN(I,K)      !10/nov/99 kin zh
             ROLD(I,K)=R(I,K)+RKIN(I,K)            !RJ BALANCE DE MASA
            ENDIF

            IF(SUMDT .LT. 1.D0) THEN                       !RJ M03/06/97
              UT(I,K)=UT(I,K)-VOLUM(I)*SUMLAM*UTEM(I,K)*
     1                VOLRET(I)                            !RJ M03/06/97
              DO IJ=1,K                                    !RJ M03/06/97
                UT(I,K)=UT(I,K)+VOLUM(I)*ALAMDA(IJ,K)
     1                  *UTEM(I,IJ)*VOLRET(I)              !RJ M03/06/97
              ENDDO                                        !RJ M03/06/97
            ENDIF                                          !RJ M03/06/97

 740    CONTINUE
C
C------------------LU substitution for Solving solute transport equations 
C
      DO 750 K=1,NPRI
        DO 760 I=1,NNOD
          CC(I)=UT(I,K)
 760    CONTINUE
C
C-------------------Directly calculate solution if explicit
C
        IF(XITA2 .EQ. 0.0) THEN
          DO 763 I=1,NNOD
            IF(IDBOC(I).NE.1) THEN
              CC(I)=CC(I)*DT/PTRA(I)
            ENDIF
 763      CONTINUE
          GO TO 799
        ENDIF
C
C--------------------------------------Call LU substitution
C
        CALL LU_SUBS(GPTFLW,NNOD,NBAND,CC,W,MAXP,MAXB)

 799    DO 770 I=1,NNOD
          UT(I,K)=CC(I)
 770    CONTINUE
 750  CONTINUE

      ERRUmax=0.0d+00
      ERRUMASmax  = 0.0D+00
      ERRUDUME  = 0.0D+00
      DFVOL  = 0.0D+00
      BIM=0.
            INODO=0
            IMPR=0
C
C---------------------------------------------------------------------------
C-------------------------- START GEOCHEMISTRY LOOP ------------------------
C---------------------------------------------------------------------------
C
      DO 1000 I=1,NNOD

        ERRU  = 0.0D+00
        ERRUMAS  = 0.0D+00
        DIFFVOL  = 0.0D+00

        IF(IDBOC(I).EQ.1) GO TO 1000              !jdm cojo 4/8/99

        IF(ISPIA.EQ.1 .AND. ICALL(I).EQ.0) GO TO 1000  ! the SPIA approach

C---------------------------------------------------------------------------
C       The total amount of solute in the mass balance, including solute
C       transported in solution, adsorbed (ion exchange) and precipitated
C       assign chemical system according to the base of primary
C       species previously known for the node

        CALL ASSIGN(i,volum,balum_d)
c
c       Assign the chemical parameters of a node to a
c
        NAQT=NPRI+NAQX

        DO 500 N=1,NPRI
c
c       The total solute in solution modified by transport
c
          TT(N)=UT(I,N)
c
c         Assign parameters from the node and chemical system
c
          nsec=naqx

          do m=1,nmin
            tt(n)=tt(n)+stqb(nsec+m,n,1)*p(i,m)
          end do

          nsec=nsec+nmin

          do m=1,ngas
            tt(n)=tt(n)+stqb(nsec+m,n,1)*g(i,m)
          end do

          nsec=nsec+ngas

          do k=1,nads
            tt(n)=tt(n)+stqb(nsec+k,n,1)*d(i,k)
          end do

          nsec=nsec+nads

          do k=1,nexc
           tt(n)=tt(n)+stqb(nsec+k,n,1)*x(i,k)
          end do

500     continue

          do n=1,naqt
            ct(n)=c(i,n)
          enddo

          do n=1,npri
            cp(n)=c(i,nbp(n))
          enddo

          do n=1,naqx
            cs(n)=c(i,nbs(n))
          enddo

        do m=1,nmin                                                                   
          cm(m)= p(i,m)                                              
          aream2(m)=aream(i,m)         !10/nov/99 kin zh
        enddo                                                        

        do m=1,ngas
          cmg(m)= g(i,m)
        enddo

        do k=1,nexc
          cx(k)=x(i,k)
        enddo

        CEC2=CEC(I)

        IF (IOTPA2.NE.2) PHI2=PHI(I)
        IF (IOTPA2.EQ.2) PHI2=VOLUM(I)/BALUM_D(I)     !JDM 03/3/98
        PHI3=PHI(I)
        DO 680 K=1,NADS
          CD(K)=D(I,K)
680     CONTINUE

        phip2= phip(i)
        tads2= tads(i)
        supadn2=supadn(i)
C
C----------------------------------Call geochemical subroutine for each node
C
        CALL NEWTONEQ (IT,I,TIME)
        IF(IRETURN .EQ. 1) RETURN
        IF(ITERCH .GT. MAXITCH) THEN          !JDM 16/4/99
          MAXITCH=ITERCH                      !JDM 16/4/99
	    MAXNODECH=I                         !JDM 16/4/99
	  ENDIF                                 !JDM 16/4/99
        AVERITCH=AVERITCH+FLOAT(ITERCH)
        COUNTCH=COUNTCH+1.0  
C----------------------------------- !10/nov/99 kin zh-----------------       
c       kinetic option                                                       
        if(nminkin.gt.0) then                                                
          call cmq_cp(i)                                                     
          call cmk_cp(dt,pold,i)                                             
          endif                                                              
c       equilibrium and kinetic option                                       
C----------------------------------- !10/nov/99 kin zh-----------------       
C       the variation of primary species due to prec-dis. and ion exch.
C
        DO 700 n=1,npri
c                                                                                            
          nsec=naqx                                                                          
c       equilibrium and kinetic option               !10/nov/99 kin zh              
c                                                                                            
	    rkin(i,n)=0.0                              !source term for kinetics (zhang)     
c                                                                                            
          do 720 m=1,nmin                            !Calculating and accumulating           
           if(imeq(m).gt.0) then                                                             
            dum=(cm(m)-pold(i,m))*volum_exc(i)       !the sourece term over each mineral     
            rkin(i,n)=rkin(i,n)-stqb(nsec+m,n,1)*dum/dt !Source contributed by kinetics      
	     else                                                                            
            dum=(cm(m)-p(i,m))*volum_exc(I)               
	      r(i,n)=r(i,n)-stqb(nsec+m,n,1)*dum/dt    !Source contributed by                
           endif                                     !equilibrium process                    
720       continue                                   !10/nov/99 kin zh              

          nsec=nsec+nmin

          do 723 m=1,ngas
            dum=(cmg(m)-g(i,m))*volum_exc(i)
            r(i,n)=r(i,n)-stqb(nsec+m,n,1)*dum/dt
723       continue

          nsec=nsec+ngas

          do 762 k=1,nads
c           dum=cd(k)-d(i,k)
            dum=(cd(k)-d(i,k))*volum_exc(i)
            r(i,n)=r(i,n)-stqb(nsec+k,n,1)*dum/dt
762       continue

C          nsec=nsec+ngas+nads
          nsec=nsec+nads

          do 765 k=1,nexc
c           dum=cx(k)-x(i,k)
            dum=(cx(k)-x(i,k))*volum_exc(i)
            r(i,n)=r(i,n)-stqb(nsec+k,n,1)*dum/dt
            bic(i,n)=stqb(nsec+k,n,1)*dum/dt
            if(bic(i,n).gt.bim)bim=bic(i,n)
765       continue

700     continue
c
c       assign the values to the node
c
        do 800 n=1,npri
          c(i,nbp(n))=cp(n)
800     continue

        do 810 n=1,naqx
          c(i,nbs(n))=cs(n)
810     continue

        ph(i)=ph2

        do 820 m=1,nmin
          si(i,m)=si2(m)
c         if (imeq(m).eq.0) p(i,m)=cm(m)
          p(i,m)=cm(m)
c         if (imeq(m).eq.1) p(i,m)=p(i,m)+cm(m)
820     continue

        do 821 m=1,ngas
          g(i,m)=cmg(m)
821     continue

        do 830 k=1,nexc
          x(i,k)=cx(k)
830     continue

        do 840 k=1,nads
          d(i,k)=cd(k)
840     continue

        phip(i)= phip2new

C
C-----------------------Search for minimum relative concentration difference
C
        DO 805 N=1,NPRI
           DIFF=DABS(U2(N)-UTEM(I,N))
           DIFFVOL=DIFF*VOLUM_EXC(I)/DT

           DIFFMAS=DABS(R(I,N)-ROLD(I,N))         !RJ BALANCE DE MASA
           DUME=DABS(R(I,N)-ROLD(I,N))         !RJ BALANCE DE MASA

           DUM=(DABS(U2(N))+DABS(UTEM(I,N)))/2.0

           DUMMAS=(R(I,N)+ROLD(I,N))/2.

           IF(DUM .GE. 1.0D-25) DIFF=DIFF/DUM
           IF(DUMMAS .GE. 1.0D-25) DIFFMAS=DIFFMAS/DUMMAS
           IF(DIFF .GT. ERRU) ERRU=DIFF
           IF(DUME .GT. ERRUDUME) ERRUDUME=DUME
           IF(DIFF .GT. ERRUmax) ERRUmax=DIFF
           IF(DIFFVOL .GT. DFVOL) DFVOL=DIFFVOL
           IF(DIFFMAS .GT. ERRUMAS) ERRUMAS=DIFFMAS
           IF(DIFFMAS .GT. ERRUMASmax)THEN
              ERRUMASmax=DIFFMAS
              INODO=I
              IMPR=N
           ENDIF

           UTEM(I,N)=U2(N)
805     CONTINUE

C        IF(ERRU .LE. TOLTR.AND.ERRUMAS.LE.0.01) ICALL(I)= 0    ! for the SPIA approach
        IF(ERRU .LE. TOLTR) ICALL(I)= 0    ! for the SPIA approach

1000  CONTINUE

C
C---------------------------------------------------------------------------
C-------------------------- END GEOCHEMISTRY LOOP ------------------------
C---------------------------------------------------------------------------
C

      IF(MAXITPTR .EQ. 1) GO TO 889         ! for SNIA approach

      IF(NMIN.EQ.0 .AND. NEXC.EQ.0 .AND. NADS.EQ.0) GO TO 889
      IF(ITERTR.GT.MAXITPTR) THEN
        WRITE(9,900) TIME,IT,I,ITERTR,MAXITPTR-1,ITERCH,MAXITPCH,ITERAD,
     1               MAXITAD
        WRITE(*,900) TIME,IT,I,ITERTR,MAXITPTR,ITERCH,MAXITPCH,ITERAD,
     1               MAXITAD
900     FORMAT(/2X,'*** Error:  Transport convergence problem ***',
     1         /2X,'  - Action: a) Reduce time increment or', 
	2         /2X,'            b) Change relative tolerance',//,
     3         '                    Time       ==> ',F12.8,/,
	4         '                    Time step  ==> ',I5,/,
     5         '                    Node       ==> ',I5,/,
     6         '  # Iterations over Transport  ==> ',I5,1X,I5,/,
     7         '  # Iterations over Chemistry  ==> ',I5,1X,I5,/,
     8         '  # Iterations over Adsorption ==> ',I5,1X,I5,/)
        IRETURN=1
        STOP 'CORE-LE-2D stop. Abnormal exit: COUPLE'
      ENDIF

      IF(ERRUmax .GT. TOLTR) THEN
        if (iowrite(31) .eq. 1) then
          if (it .ge. iterat .and. it .le. iterstop) then
	      indexR=1
            call writelog(it,amat,bmat,node,indexR)                   !jdm 22/4/98
          endif
        endif
        GOTO 1100
      ELSE
        if (iowrite(31) .eq. 1) then
          close (UNIT=52)
        endif
      ENDIF

889   AVERITCH=AVERITCH/COUNTCH

      IF(NADS.GT.0)  AVERITAD=AVERITAD/COUNTAD
C
c        write(78,*)'Time: ',time
c        do i=1,nnod
c          write(78,*)time,(pinit(1,m), p(1,m),pinit(1,m)-p(1,m),
c     1               m=1,nmin)
c     1                dataprec(1,m),m=1,nmin)
c        enddo
c        write(78,*)

      RETURN
      END


      subroutine newtoneq (it,node,time)
c *****************************************************************************
c     SUBROUTINE NEWTONEQ: This subroutine performs the Newton-Raphson iteration
c     to solve the chemistry in each node.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : NODE
c                  : TIME
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      common/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)   !RJ M02/04/97
      common/matrix/ amat(mnr,mnr),bmat(mnr),isat(mmin),mout(mmin),
     +               nmat,nsat

      dimension indx(mnr),cpold(mpri),csold(maqx)

      facmax=0.5

      if (NAQX.EQ.0 .AND. NMIN.EQ.0 .AND. NEXC.EQ.0 .AND. NADS.EQ.0)
     1                            FACMAX=1000.0
      icount=0
      kjacob=0

c
c       keep old values in case restart iteration if negative mineral
c
      do i=1,npri
        cpold(i)=cp(i)
      enddo

      do i=1,naqx
        csold(i)=cs(i)
      enddo

10    continue

      do i=1,npri
        do j=1,npri
           dgamp(i,j)=0.0d0
        end do
      enddo

      do i=1,naqx
        do j=1,npri
           dgams(i,j)=0.0d0
        enddo
      enddo

      if (iowrite(29) .eq. 1) then
        open(unit=50,file='Log1.out',status='unknown')
      endif
      if (iowrite(30) .eq. 1) then
        open(unit=51,file='Log2.out',status='unknown')
      endif
c      if (iowrite(31).eq.1) then
c        open(unit=52,file='Log3.out',status='unknown')
c      endif

      do 800  k=1,maxitpch

        iterch=k

        kjacob=kjacob+1
c
c       actualize jacobian
c       if (k.eq.1.or.kjacob.eq.njacob) then
c
        call chemeq(it,node)

        if(ireturn .eq. 1) return
        call jacobeq

        kjacob=0
C        end if

ccc     check for base switch
cc        if (iswitch.eq.2)  call checkbase (node)
C------------Modify coefficient matrix to work with relative concentrations


        DO I=1,NPRI
CC        DO 115 I=1,NMAT
          DO J=1,NPRI
            AMAT(I,J)=AMAT(I,J)*CP(J)
          ENDDO
        ENDDO
c
C-----------------------------------------------------------Call LU solver
c
        call ludcmp (amat,nmat,mnr,indx,dd)
        call lubksb (amat,nmat,mnr,indx,bmat)
c
C-----------------Recovery relative concentration increment to absolute one
c
        DO I=1,NPRI
CC        DO 325 I=1,NMAT
          BMAT(I)=BMAT(I)*CP(I)
        ENDDO
C
c       actualizing unknowns and convergence criteria
c
        errmax=0.0

        do i=1,npri
          errx=bmat(i)/cp(i)
          if (dabs(errx) .gt. errmax) errmax=dabs(errx)
        enddo

        if (errmax .gt. facmax) then
          do i=1,nmat
            bmat(i)= bmat(i)*facmax/errmax
          enddo
        endif

        do i=1,npri
          cp(i)=cp(i)+bmat(i)
        enddo

c
c       actualize mol mineral
c
        ERRMAXP=0.
        do m=1,nsat
          cm(isat(m))=cm(isat(m))+bmat(npri+m)
        IF(BMAT(NPRI+M).GT.ERRMAXP)ERRMAXP=BMAT(NPRI+M)
        enddo
c
c       actualize mol gas
c

        do m=1,ngas
c          if (cgnod(node,m) .ne. 0.0d0) then            !jdm 3/11/1998
            cmg(m)=cmg(m)+bmat(npri+nsat+m)
c          endif                                      !jdm 3/11/1998
        enddo

        if (iowrite(29) .or. iowrite(30) .eq. 1) then
           if (it .ge. iterat .and. it .le. iterstop) then
	       indexR=0
             call writelog(it,amat,bmat,node,indexR)                   !jdm 22/4/98
           endif
        endif

        if (errmax.lt.tolch.AND.ERRMAXP.LT.1.E-10) then
          if (iowrite(29) .eq. 1) then
            close (UNIT=50)
          endif
          if (iowrite(30) .eq. 1) then
            close (UNIT=51)
          endif
C          if (iowrite(31) .eq. 1) then
C            close (UNIT=52)
C          endif
          goto 900
        endif

800   continue

      IF (ITERCH .EQ. MAXITPCH) THEN
        WRITE(*,895) time,it,node,itertr,maxitptr,iterch,maxitpch,
     1               iterad,maxitad
        WRITE(2,895) time,it,node,itertr,iterch,iterad
        WRITE(9,895) time,it,node,itertr,iterch,iterad
895     FORMAT(/2X,'*** Error:  Geochemistry convergence problem ***',
     1         /2X,'  - Action: a) Reduce time increment or', 
	2         /2X,'            b) Change relative tolerance',//,
     3         '                    Time       ==> ',F14.8,/,
	4         '                    Time step  ==> ',I5,/,
     5         '                    Node       ==> ',I5,/,
     6         '  # Iterations over Transport  ==> ',I5,1X,I5,/,
     7         '  # Iterations over Chemistry  ==> ',I5,1X,I5,/,
     8         '  # Iterations over Adsorption ==> ',I5,1X,I5,/)
        IRETURN =1
        STOP 'CORE-LE-2D stop. Abnormal exit: NEWTONEQ'
      ENDIF
c
c       in case of negative mols of mineral remove it from matrix
c
900   do 500 m=1,nsat
        if (cm(isat(m)) .lt. 1.0d-15) then
           mout(isat(m))=1
           cm(isat(m))=0.0d0
           do 450 i=1,npri
             cp(i)=cpold(i)
450        continue

           do 460 i=1,naqx
             cs(i)=csold(i)
460        continue
           goto 10
        endif
500   continue

      do 950 m=1,nmin
        mout(m)=0
950   continue
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      do j=1,naqx													   !
	  if(gams(j) .le. 0.0d0) write(6,105) naaqx(j)				   !
        cs(j)=-dlog(gams(j))-eks(j)								   !
        do i=1,npri												   !  Update the Cs
	    if (cp(i) .le. 0.0d0) write (6,107) napri(i)			   !
          if (gamp(i) .le. 0.0d0) write (6,108) napri(i)			   !
          cs(j)=cs(j)+stqs(j,i)*(dlog(cp(i))+dlog(gamp(i)))		   !
         end do													   !
        cs(j)=exp(cs(j))											   !
      enddo 														   !
	                                                               !
105   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')
107   format(/2x,'Concentration of species ',a15,' is .le. than 0.
     1 CS_CP')
108   format(/2x,'Act. coefficient of species ',a15,' is .le. than 0.
     1 CS_CP')
      do i=1,npri
        ct(nbp(i))=cp(i)
      end do
      do j=1,naqx
        ct(nbs(j))=cs(j)
      end do

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
 
 
      return
      end


      subroutine jacobeq
c *****************************************************************************
c     SUBROUTINE JACOBEQ: This subroutine construct the jacobian matrix used   
c     during the Newton-Raphson iterations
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
        common/coupling/ut(mnod,mpri),r(mnod,mpri),icall(maxp)
        common/matrix/amat(mnr,mnr),bmat(mnr),isat(mmin),mout(mmin),
     +    nmat,nsat
c
c       extension of the matrix with saturated minerals
        nmat=npri
        nsat=0
c       test for saturated and existing minerals
        do 850 m=1,nmin
         if(imeq(M).eq.0) then                                   !10/nov/99 kin zh 
           if(si2(m).le.1.0d0.and.cm(m).lt.1.0d-15.or.mout(m).eq.1) then                    
             cm(m)=0.0d0                                                                    
             goto 850                                                                       
           endif                                                                            
c       flag to keep track of saturated phases                                              
          nmat=nmat+1                                                                       
          nsat=nsat+1                                                                       
          isat(nsat)=m                                                                      
         endif                                                   !10/nov/99 kin zh 
850     continue

        nmat=nmat+ngas
        ntot=npri+nmin+ngas
        nsec1= naqx+nmin+ngas
        nsec2= nsec1+nads
c
c       initialize amat and bmat terms equal zero
c
        do 200 i=1,ntot
          do 100 j=1,ntot
            amat(i,j)=0.0d0
100       continue
            bmat(i)=0.0d0
200     continue
c
c       mass balance equations (npri)
c       the alpha terms
c
        do 300 i=1,npri
          do 300 j=1,npri
            amat(i,j)=du2(i,j)
            do 250 k=1,nexc
              amat(i,j)=amat(i,j)+stqb(nsec2+k,i,1)*dcx(k,j)
250         continue
            do 270 k=1,nads
              amat(i,j)=amat(i,j)+stqb(nsec1+k,i,1)*dcd(k,j)
270         continue
300     continue
c
c       the independent term (npri)
c
        do 500 i=1,npri
          bmat(i)=u2(i)-tt(i)
          do 400 m=1,nmin
            bmat(i)=bmat(i)+stqb(naqx+m,i,1)*cm(m)
400       continue

          do 401 m=1,ngas
            bmat(i)=bmat(i)+stqb(naqx+nmin+m,i,1)*cmg(m)
401       continue

          do 450 k=1,nexc
            bmat(i)=bmat(i)+stqb(nsec2+k,i,1)*cx(k)
450       continue
          do 470 k=1,nads
            bmat(i)=bmat(i)+stqb(nsec1+k,i,1)*cd(k)
470       continue
          bmat(i)=-bmat(i)
500     continue
c
c       the alpha terms (nsat)
c
        do 900 i=npri+1,npri+nsat
          m=isat(i-npri)
          do 900 j=1,npri
CC          amat(i,j)=dsi2(m,j)
            amat(i,j)=stqm(m,j)
900     continue

        do 1100 i=1,npri
          do 1100 j=npri+1,npri+nsat
            m=isat(j-npri)
            amat(i,j)=stqm(m,i)
1100    continue
c
c       the alpha terms (ngas)
c
        do 901 i=npri+nsat+1,nmat
          m=i-(npri+nsat)
          do 901 j=1,npri
CC         amat(i,j)=dsig2(m,j)
           amat(i,j)=stqg(m,j)
901     continue

        do 1101 i=1,npri
          do 1101 j=npri+nsat+1,nmat
            m=j-(npri+nsat)
            amat(i,j)=stqg(m,i)
1101    continue
c
c       the independent term (nsat)
C
        do 1300 i=npri+1,npri+nsat
          m=isat(i-npri)
          bmat(i)=-(si2(m)-1.0d0)
1300    continue
c
c       the independent term (ngas)
c
        do 1303 i=npri+nsat+1,nmat
          m=i-(npri+nsat)
          bmat(i)=-(sig2(m)-1.0d0)
1303    continue

c
c       modify matrix for adsorption (the same effect as do not include 
c       the adsorption in the matrix)
c
        if (nd .gt. 0) then
          do j=1,nmat
            amat(nd,j)= 0.0d0
          end do
          amat(nd,nd)=1.0d0
          bmat(nd)=0.0d0
        end if

        return
        end


      subroutine chemeq(it,node)
c *****************************************************************************
c     SUBROUTINE CHEMEQ: This subroutine calls one by one a set of additional
c     subroutines within each Newton-Raphson cycle.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : IT
c                  : NODE
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      NGAMM=1
      IF(IT .LE. 4) NGAMM=3
c      do 10 i=1,NGAMM                         !JDM

      call dh(node)
      call ddh_dcp
      call cs_cp
c10    continue                                !JDM
c      do i=1,3                                !JDM
      call dcs_dcp
      call ddh_dcp
c      enddo                                   !JDM

      if (nmin.gt. 0 .or. ngas .gt. 0) then    !JDM
        call cmq_cp(node)
        call dcmq_dcp(node)
      endif

      if (nexc.gt.0) then
        if (cec2 .eq. 0.0) then
          do k=1,nexc
            cx(k)=0.0
          enddo
          goto 795
        endif
        call cx_ct(node)
        call dcx_dcp(node)
      endif
795   continue

      if (nads.gt.0) then
        if (tads2 .eq. 0.0) then
          do k=1,nads
            cd(k)=0.0
          enddo
          goto 895
        endif
        call adsorption(it)
        IF(IRETURN .EQ. 1) RETURN
        IF(ITERAD.GT.MAXITAD) MAXITAD=ITERAD
        AVERITAD=AVERITAD+FLOAT(ITERAD)
        COUNTAD=COUNTAD+1.0
      ENDIF
895   continue

      return
      end


      subroutine reset(idboc,iexhuast,rold)
c *****************************************************************************
c     SUBROUTINE RESET: 
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: G. Zhang
c     Arguments    : IDBOC
c                  : ROLD
c     References   :
c     Comments     : 
c *****************************************************************************

      include 'paramete.inc'
      include 'common.inc'

      common/coupling/ut(mnod,mpri),r(mnod,mpri),icall(maxp)

      common/initmin/areaminit(mnod,mmin),vfminit(mnod,mmin),     !10/nov/99 kin zh
     +    vfm(mnod,mmin),phinit(mnod)                         

      dimension pold(mnod,mmin),idboc(maxp),vfmold(mnod,mmin),
     +    phiold(mnod),iexhaust(mnod,nmin),rold(mnod,mpri)        !10/nov/99 kin zh           
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97

      naqt=naqx+npri

      do 2000 i=1,nnod
        nbas=ibas(i)
c
c       actualize the chemistry
c
        if (nw.eq.0) then                       !jdm 18/2/99
          scale=1.0
	  else                                    !jdm 18/2/98
          scale=1.0              ! here bug1

c          scale=55.508/(55.508+c(i,nw)-1.0)
	  endif                                   !jdm 18/2/98

        do 400 n=1,naqt
          if(n .eq. nhb(nbas))  goto 400
          if(n .eq. neb(nbas))  goto 400
          if(n .eq. ndb(nbas))  goto 400
          if(n .eq. nohb(nbas)) goto 400
          c(i,n)=c(i,n)*scale
          if(n .eq. nwb(nbas)) c(i,n)= 1.0d0
400     continue
        do 600 n=1,npri
          rold(i,n)=r(i,n)
          r(i,n)=0.0d0
          u(i,n)=c(i,n)
          do 500 j=1,naqx
500         u(i,n)= u(i,n)+stqb(j,n,1)*c(i,npri+j)
600     continue
c ------rewriteed by zhang for kinetics-----------------------------------                  
c       actualize the physical parameters                                                
          goto 2000
       IF ((IOTPA2.NE.2) .and.(NWMIN.ne.0)) then   !  Cbyang modified 4 Feb 2002 
	  
	  deltavol=0.0                                                                     
        do 700 l=1,nmin                                                                  
c          if (kp.eq.0) THEN                                                             
            pold(i,l)=pinit(i,l)                                                         
            vfmold(i,l)=vfminit(i,l)                                                     
c          end if                                                                        
           if (p(i,l).le.0.0) p(i,l)=0.0d0                                               
           deltavol=deltavol+(p(i,l)-pold(i,l))*vmin(l)*phi(i)                           
c           pold(i,l)=p(i,l)                                                             
700     continue                                                                         
c        kp=1                                                                            
         phiold(i)=phi(i)                                                                
         phi(i)=phinit(i)-deltavol                 !25/oct/99,zh phiinit(i)<==phi(i)     
C                                                                                        
C----------Update properties of minerals-------------------------------                  
C                                                                                        
        do 800 l=1,nmin                                                                  
           vdum=(p(i,l)-pold(i,l))*vmin(l)*phi(i)                                        
           vfm(i,l)=vfmold(i,l)+vdum                                                     
C                                                                                        
C----------Checking the exhausted mineral--------------------------------                
C                                                                                        
         if(dabs(vfm(i,l)).eq.0.0d0.and.iexhaust(i,l).eq.1) then                         
	      write(*,898) namin(l),i,vdum,vfmold(i,l),vfm(i,l)                          
		  iexhaust(i,l)=0                                                        
	   else                                                                          
	      iexhaust(i,l)=1                                                            
	   endif                                                                         
C	                                                                                 
 898     format(4x,'mineral',2x,A12,2x,'at node:',I4,2x,'is exhausted',                  
     +      2x,'vdum=',F8.5,2x,'vfmold=',F8.5,2x,'vfm=',F8.5)                            
C                                                                                        
C-----------area primary mineral---------------------------------------                  
C                                                                                        
           if (vfminit(i,l).gt.1.0d-5) then                                              
              if ((p(i,l)-pold(i,l)).lt.0.0d0)                                           
     +          aream(i,l)=areaminit(i,l)*(phi(i)/phinit(i)                              
     +          *vfm(i,l)/vfminit(i,l))**(2.0d0/3.0d0)                                   
              if ((p(i,l)-pold(i,l)).gt.0.0d0)                                           
     +          aream(i,l)=areaminit(i,l)*(phi(i)/phinit(i))                             
     +          **(2.0d0/3.0d0)                                                          
C                                                                                        
C-----------area secondary mineral-------------------------------------                  
C                                                                                        
           else                                                                          
              if ((p(i,l)-pold(i,l)).lt.0.0d0)                                           
     +          aream(i,l)=areaminit(i,l)*(phi(i)/phinit(i)                              
     +          *vfm(i,l))**(2.0d0/3.0d0)                                                
              if ((p(i,l)-pold(i,l)).gt.0.0d0)                                           
     +          aream(i,l)=areaminit(i,l)*(phi(i)/phinit(i))                             
     +          **(2.0d0/3.0d0)                                                          
           end if                                                                        
           pold(i,l)=p(i,l)                                                              
           vfmold(i,l)=vfm(i,l)                                                          
800     continue                                                                         
 	 end if      !  Cb Yang Modified  Feb 4,2002
c --------------------------!10/nov/99 kin zh------------ -----------------                        
c 
2000  continue

      DO 280 I=1,NNOD
        IF(IDBOC(I).EQ.1) THEN
          II=IZONEBW(I)
c          IF (II .NE. 0) THEN
            DO 320 K=1,NPRI
              IF(K.EQ.ND) GOTO 320
              U(I,K)=UB(II,K)
320         CONTINUE
c          ENDIF
        ENDIF
280   CONTINUE 

      return
      end


      subroutine time_stamp(elaptime, hours, minutes, seconds)
c *****************************************************************************
c     SUBROUTINE TIME_STAMP: Translates elapsed CPU time (in seconds) into hours, 
c     minutes, and seconds
c
c     Written by   : J. Delgado
c     Programmed by: J. Delgado
c     Date         : 15/1/98
c     Modified   by:
c     Arguments    : ELAPTIME
c                  : HOURS
c                  : MINUTES
c                  : SECONDS
c     References   : 
c     Comments     :
c *****************************************************************************

      real*8 elaptime
      real*4 hours, minutes, seconds

      if (elaptime .lt. 60.0) then
        hours=0.0
        minutes=0.0
        seconds=elaptime
      elseif (elaptime .lt. 3600.) then
        hours=0.0
        minutes=aint(elaptime/60.0)
        seconds=elaptime-(minutes*60.0)
      else
        hours=aint(elaptime/3600.0)
        remainseconds=elaptime-(hours*3600.0)
        if (remainseconds .lt. 60.0) then
          minutes=0.0
          seconds=remainseconds
        else
          minutes=aint(remainseconds/60.0)
          seconds=remainseconds-(minutes*60.0)
        endif
      endif
      return
      end


      subroutine FPERROR
c *****************************************************************************
c     SUBROUTINE FPERROR: Check for the Intel Pentium floating point flawn.
c
c     Written by   : J. Delgado
c     Programmed by: Microsoft Co.
c     Date         : 15/1/98
c     Modified   by:
c     Arguments    :
c     References   : Fortran PowerStation Programmer's Guide, pp. 550-551
c     Comments     :
c *****************************************************************************

      COMMON /divide_check/ op1, op2                      !JDM 15/1/98 Variables to check Pentium floating point flawn

      REAL(8) op1, op2                                    !JDM 15/1/98 Variables to check Pentium floating point flawn
      DATA op1 /3145727.0/, op2 /4195835.0/               !JDM 15/1/98 Variables to check Pentium floating point flawn

      WRITE (6,*)
      WRITE (6,*)
      IF( op2/op1 > 1.3338 ) THEN                                         !JDM 15/1/98
      WRITE (6,*)'  ---------------------------------------------------'
      WRITE (6,*)'    Intel Pentium floating point flawn test ==> OK   '
      WRITE (6,*)'  ---------------------------------------------------'
        ELSE                                                              !JDM 15/1/98
      WRITE (6,*)'  ---------------------------------------------------'
      WRITE (6,*)'   Intel Pentium floating point flawn test ==> ERROR '  !JDM 15/1/98
      WRITE (6,*)
      WRITE (6,*)'     According to Fortran Power Station Programmer''s'
      WRITE (6,*)'   Guide (pp. 550 - 551) your math processor appears '
      WRITE (6,*)'   to have floating point problems.  We recommend to '
      WRITE (6,*)'   run CORE-LE-2D in some other computer.            '
      WRITE (6,*)'  ---------------------------------------------------'
        WRITE (6,*)
        WRITE (6,*)
        STOP '          CORE-LE-2D stop. Abnormal exit: FPERROR'	      !JDM 15/1/98
      ENDIF
      RETURN
      END


      SUBROUTINE WRITELOG(IT,AMAT,BMAT,NODE,INDEXR)
c *****************************************************************************
c     SUBROUTINE WRITELOG: Write information on iteration before crashing. The log
c     files can be reordered with the aid of the code REORDER
c
c     Written by   : J. Delgado
c     Programmed by: J. Delgado
c     Date         : 15/1/98
c     Modified   by:
c     Arguments    : IT
c                  : AMAT
c                  : BMAT
c                  : NODE
c                  : INDEXR
c     References   : 
c     Comments     : Log1, Log2, and Log3 files are diagnostic files used
c                    to try to decipher the problems occurred during a CORE-LE
c                    run
c *****************************************************************************

      INCLUDE 'PARAMETE.INC'
      INCLUDE 'COMMON.INC'

      COMMON/COUPLING/UT(MNOD,MPRI),R(MNOD,MPRI),ICALL(MAXP)
    
      INTEGER NODE,indexR

      DIMENSION AMAT(MTOT,MTOT),ROLDD(MNOD,MPRI),UTOLDD(MNOD,MPRI),
     1          BMAT(MTOT),EXCHME(MEXC)

      IF (NODE .EQ. 0) NODE=1
      IF(IOWRITE(29) .EQ. 1 .AND. INDEXR .EQ. 0) THEN
        IF (ITERCH .EQ. 1) THEN
          WRITE (50,1080) DAY
          WRITE(50,1000) IT
          WRITE(50,1010) NODE
          WRITE(50,*)
          WRITE(50,1050)
          WRITE(50,1060)
          DO JJ=1,NPRI+NAQX+NGAS
            IF(JJ .LE. NPRI) THEN                                       !JDM 03/3/98
              WRITE(50,1020) ITERCH,NAPRI(JJ),CT(JJ),GAMTX(JJ,NODE),
     1                      VECSTR(NODE),CT(JJ)*GAMTX(JJ,NODE)          !JDM 22/1/98
            ELSEIF (JJ .LE. NPRI+NAQX) THEN                             !JDM 03/3/98
              WRITE(50,1020)ITERCH,NAAQX(JJ-NPRI),CT(JJ),GAMTX(JJ,NODE),
     1                      VECSTR(NODE),CT(JJ)*GAMTX(JJ,NODE)          !JDM 22/1/98
            ELSE
              WRITE(50,1040) ITERCH,NAGAS(JJ-(NPRI+NAQX)),
     1                       CGNODBIS(JJ-(NPRI+NAQX),NODE)
            ENDIF                                                       !JDM 03/3/98
          ENDDO                                                         !JDM 22/1/98
        ELSE
          DO JJ=1,NPRI+NAQX+NGAS                                        !JDM 22/1/98
            IF(JJ .LE. NPRI) THEN                                       !JDM 03/3/98
              WRITE(50,1020) ITERCH,NAPRI(JJ),CT(JJ),GAMTX(JJ,NODE),
     1                      VECSTR(NODE),CT(JJ)*GAMTX(JJ,NODE)          !JDM 22/1/98
            ELSEIF (JJ .LE. NPRI+NAQX) THEN                             !JDM 03/3/98
              WRITE(50,1020) ITERCH,NAAQX(JJ-NPRI),CT(JJ),
     1                       GAMTX(JJ,NODE),VECSTR(NODE),
     2                       CT(JJ)*GAMTX(JJ,NODE)                      !JDM 22/1/98
            ELSE
              WRITE(50,1040) ITERCH,NAGAS(JJ-(NPRI+NAQX)),
     1                       CGNODBIS(JJ-(NPRI+NAQX),NODE)
            ENDIF                                                       !JDM 03/3/98
          ENDDO                                                         !JDM 22/1/98
        ENDIF
C        CECCALC=0.0D0                                               !JDM 7/4/98
C        DO J=1,NPRI
C          DO K=1,NEXC
C            IF (NAPRI(J) .EQ. NAEXC(K)) THEN                        !JDM 7/4/98
C              IF (IEX .EQ. 2) THEN
C                EXCHME(K)=X(node,K)*phi(node)*100.0/((1-PHI(node))*2.65)        !JDM 7/4/98
C                CECCALC=CECCALC+(X(node,K)/Z(J))                         !JDM 7/4/98
C              ELSE
C                EXCHME(K)=X(node,K)*Z(J)*phi(node)*100./
C     x                    ((1-PHI(node))*2.65)   !JDM 7/4/98
C                CECCALC=CECCALC+(X(node,K)*Z(J))                         !JDM 7/4/98
C              ENDIF
C            ENDIF                                                   !JDM 7/4/98
C          ENDDO
C        ENDDO
C        CECCALC=CECCALC*phi(node)*100.0/((1-PHI(node))*2.65)
C        IF (IEX .EQ. 2) THEN
C          DO J=1,NEXC
C            WRITE(50,288) ITERCH,TRIM(NAEXC(J))//'X',EXCHME(J)/Z(NBX(J))
C          ENDDO
C        ELSE
C          DO J=1,NEXC
C            WRITE(50,288) ITERCH,TRIM(NAEXC(J))//'X',EXCHME(J)                        !JDM 7/4/98
C          ENDDO
C        ENDIF
C288     FORMAT(I5,1X,A15,F10.4)           !JDM 7/4/98

      ENDIF

      IF (IOWRITE(30) .EQ. 1 .AND. INDEXR .EQ. 0) THEN
        IF (ITERCH .EQ. 1) THEN
          WRITE(51,1081) DAY
          WRITE(51,1000) IT
          WRITE(51,1010) NODE
          WRITE(51,*)
          WRITE(51,1070) (NAMIN(J), J=1,NMIN)
          WRITE(51,*)
          WRITE(51,1030) ITERCH,(SI2BIS(JJ,NODE), JJ=1,NMIN)
        ELSE
          WRITE(51,1030) ITERCH,(SI2BIS(JJ,NODE), JJ=1,NMIN)
        ENDIF
      ENDIF

      IF (IOWRITE(31) .EQ. 1 .AND. INDEXR .EQ. 1) THEN
        IF (ITERTR .EQ. 1) THEN
          WRITE(52,1082) DAY
          WRITE(52,1000) IT
          WRITE(52,1010) NODE
          WRITE(52,*)
          IF (TRIM(SELECTR) .EQ. 'R') THEN
            WRITE(52,1013)
          ELSE
            WRITE(52,1014)
          ENDIF
          WRITE(52,*)
          WRITE(52,1011) NNOD
          WRITE(52,1012) NPRI
          WRITE(52,*)
          WRITE(52,1090) (NAPRI(I), I=1,NPRI) 
          DO J=1,NPRI
            DO K=1,NNOD
              ROLDD(K,J)=0.0D0
              UTOLDD(K,J)=0.0D0
            ENDDO
          ENDDO
        ENDIF
        IF (TRIM(SELECTR) .EQ. 'R') THEN
          DO J=1,NNOD
            WRITE(52,1091) ITERTR,J,ICALL(J),
     1                     (R(J,K)-ROLDD(J,K), K=1,NPRI)
          ENDDO
          DO J=1,NPRI
            DO K=1,NNOD
              ROLDD(K,J)=R(K,J)
            ENDDO
          ENDDO
        ELSE
          DO J=1,NNOD
            WRITE(52,1091) ITERTR,J,ICALL(J),
     1                     (UT(J,K)-UTOLDD(J,K), K=1,NPRI)
          ENDDO
          DO J=1,NPRI
            DO K=1,NNOD
              UTOLDD(K,J)=UT(K,J)
            ENDDO
          ENDDO
        ENDIF

C        JJ2=0
C        DO I=1,NPRI
C          XXMAX=0.0d0
C          DO JJ=1,NPRI
C            IF (DABS(AMAT(I,JJ)) .GT. XXMAX) THEN
C              XXMAX=DABS(AMAT(I,JJ))
C              JJ2=JJ
C            ENDIF
C          ENDDO
C          WRITE(52,446)I,NAPRI(I),NAPRI(JJ2),XXMAX,DABS(AMAT(I,I)),
C     +                 BMAT(I)
C        ENDDO
C        WRITE(52,*)
      ENDIF

445   FORMAT(<NPRI>(E10.4,1X))
446   FORMAT('Line: ', I5,1X,A10,1X,A10,1X,E12.4,1X,E12.4,E12.4)
1000  FORMAT('# IT   ===> ',I5)
1010  FORMAT('# Node ===> ',I5)
1011  FORMAT('# Number of nodes ==> ',I5)
1012  FORMAT('# Master species ===> ',I5)
1013  FORMAT('# Sink/Source term (R)')
1014  FORMAT('# Total solute affected by transport (UT)')
1020  FORMAT(I5, 1X, A15, 1X, E12.5, 2X, E12.5, 2X, F12.6, 2X, E14.6)
1030  FORMAT(I5,1x,<NMIN>(E12.4,4X))
1040  FORMAT(I5,1X,A15,1X,E12.4,2X,E12.4,2X,F12.6)
1050  FORMAT ('#     Species',9X, 'Conc.(mol/l)',2X,'   Gamma    ',2x,
     +          'Ionic Stren.',2x,'   Activity   ')
1060  FORMAT ('# ----------------------------------------------------',$
     +          ,'-------------------------------',/)
1070  FORMAT('#',6x,<NMIN>(A15,1X))
1080  FORMAT('# Log1.OUT. Generated on ==> ',a24)
1081  FORMAT('# Log2.OUT. Generated on ==> ',a24)
1082  FORMAT('# Log3.OUT. Generated on ==> ',a24)
1090  FORMAT('# TR   Node I  ',<npri>(a15,1x))
1091  FORMAT(I5,1X,I5,1X,I1,1X,<NPRI>(E15.8,1X))

      RETURN
      END


      subroutine flpars
c ** ***************************************************************************
c     SUBROUTINE FLPARS: This routine has been borrowed from EQLIB 7.2a, R161.
c     It calculates: 
c       eps    = the real*8 machine epsilon
c       eps10  = 10*eps
c       eps100 = 100*eps
c       smpos  = smallest positive real*8 number
c       smp10  = 10*smpos
c       smp100 = 100*smpos
c       irang  = int ( -log (smpos ) ): exponent range
c
c     Written by   : T.J. Weare
c     Programmed by: T.J. Weare
c     Date         : 10/10/90
c     Modified   by: J. Delgado
c     Arguments    :
c     References   : Wolery, T. J., 1992, EQ3/6, A Software Package for Geochemical
c                    Modeling of Aqueous Systems: Package Overview and Installation
c                    Guide (Version 7.0), UCRL-MA-110662-PT-I, Lawrence Livermore
c                    National Laboratory, Livermore, California.
c     Comments     :
c *****************************************************************************

      implicit double precision (a-h,o-z)
      implicit integer (i-n)

      common/precission/eps                                     !jdm 15/6/98

      data i1/1/,j1/1/
c
c     set loop parameters.  setting n=31 would be more efficient,
c     but does not work because 2**31 is returned as a negative
c     number (at least on a ridge 32 computer).
c
	real*8 eps,enum,precic,small,etest,snum,smpos,eps10,eps100,smp10,
     +       smp100,x10,al10
	integer n,n1,idiv,irang,ixltxp,ixutxp

      precic=0.0D0
	small=0.D0
      n=31
      n1=n+1

c       find eps

      enum=1.0
      eps=enum
      do 10 i=1,n
	  idiv=2**(n1-i)
        do 5 j=1,100
	    enum=enum/idiv
          etest=i1+enum
	    etest=etest-j1
	    if (etest.gt.0.) then
	      eps=enum
            goto 5
          else
	      enum=eps
            go to 10
          endif
    5   continue
   10 continue

c        find smpos

      snum=eps
	smpos=snum
      do 20 i=1,n
        idiv=2**(n1-i)
        do 15 j=1,100
          snum=snum/idiv
	    if (snum.gt.0.) then
            smpos=snum
            go to 15
          else
	      snum=smpos
            go to 20  
	  endif
15      continue
        write (6,*)
        write (6,*) smpos          !jdm. I don't know why but, if you remove this sentence, it crashes
20    continue                     !     while compiling. At least with DF 5.0

      if (eps .le. smpos) then

	  write (6,*)
	  write (6,*)
	  write(6,*)'----------------------------------------------------'
	  write(6,*)'  The  machine epsilon is less than or equal to the '
	  write (6,*)'smallest positive number: '
	  write (6,*)
	  write (6,9)  eps
	  write (6,11) smpos
	  write (6,*)
	  write (6,*)'         The compiler is too clever !!!'
	  write(6,*)'----------------------------------------------------'
	  write (6,*)
	  write (6,*)
100	  format (1X, 'Machine epsilon          ==> ', E22.15E3) 
101     format (1X, 'Smallest positive number ==> ', E22.15E3)

	  stop '        CORE-LE-2D stop. Abnormal exit: FLPARS'	      !JDM 15/1/98
      endif

      eps10=10*eps
	eps100=100*eps
      smp10=10*smpos
	smp100=100*smpos
c
c     calculate the exponent range
c
      irang=int(-log10(smpos))
c
c     calculate natural log of 10.
c
      x10=10.
      al10=log(x10)
c
c     calculate parameters required for routine texp
c
      ixltxp=-irang
	ixutxp=irang
	idum=nint(0.9*irang)
      idum=min(300,idum)
      efac=al10*idum
      yutxp=exp(efac)

	write(6,*)
	write(6,*)
	write(6,*)'  ----------------------------------------------------'
	write(6,9)  eps
	write(6,11) smpos
	write(6,*)
	write(6,12) 
	write(6,13) ixutxp
	write(6,14) ixltxp
  9	format (3X, 'Machine epsilon          ==> ', E22.15E3) 
 11   format (3X, 'Smallest positive number ==> ', E22.15E3)
 12   format (3X, 'Exponent range:')
 13   format (3X, '                    from ==> ', I4)
 14   format (3X, '                   up to ==> ', SP, I4)
	write(6,*)'  ----------------------------------------------------'
	write(6,*)

	call chump(eps,irang)

	return
      end


      subroutine chump(eps,irang)
c *****************************************************************************
c     SUBROUTINE CHUMP: This routine has been borrowed from EQLIB 7.2a, R161.
c     It test the adequacy of exponent range and machine precission for the 
c     calculations to be performed.
c     Tolerances can be changed in the variables contained in the data sentence
c     (epstst and irgtst)
c
c     Written by   : T.J. Weare
c     Programmed by: T.J. Weare
c     Date         : 10/10/90
c     Modified   by: J. Delgado
c     Arguments    : EPS
c                  : IRANG
c     References   : Wolery, T. J., 1992, EQ3/6, A Software Package for Geochemical
c                    Modeling of Aqueous Systems: Package Overview and Installation
c                    Guide (Version 7.0), UCRL-MA-110662-PT-I, Lawrence Livermore
c                    National Laboratory, Livermore, California.
c     Comments     :
c *****************************************************************************

      data epstst/1.e-14/,irgtst/100/
	logical qwarn
	real*8 eps
      qwarn=.false.

      if (eps .gt. epstst) then
	  write (6,*)
	  write (6,*)
	  write(6,*)' ---------------------------------------------------'
        write (6,1007) eps, epstst
 1007   format(5x,'***** WARNING - Have insufficient floating',
     $  /4x,'point epsilon = ',1pe12.5,'. This should be no',
     $  /4x,'greater than ',1pe12.5,'.',/
     $  /8x,' You need a more powerful computer !!!')
	  write(6,*)' ---------------------------------------------------'
	  write (6,*)
	  write (6,*)
        qwarn=.true.
      endif

      if (irang.lt.irgtst) then
	  write (6,*)
	  write (6,*)
	  write(6,*)' ---------------------------------------------------'
        write (6,1008) irang,irgtst
 1008   format(5x,'***** WARNING -  Have insufficient floating',
     $  /4x,'point exponent range = +/- ',i4,'. This should be',
     $  /4x,'at least +/- ',i4,' to run this code.',/
     $  /4x,'You may need a more powerful computer or you may'
     $  /4x,'need to recompile with a special option.')
	  write(6,*)' ---------------------------------------------------'
	  write (6,*)
	  write (6,*)
        if (irang.ge.37 .and. irang.le.39) then
  	    write (6,*)
	    write (6,*)
	  write(6,*)' ---------------------------------------------------'
          write (6,1010)
 1010     format(5x,'***** NOTE -  This computer appears to be a VAX.',
     $    /1x,'VAX. If you run under VMS, try recompiling with the ',
     $    /1x,'G_FLOATING option. This will increase the exponent',
     $    /1x,'range to +/- 308. Some older VAXes do not have the',
     $    /1x,'hardware to implement this option. Also, there',
     $    /1x,'appears to be no equivalent to the G_FLOATING option',
     $    /1x,'on VAXes running under ULTRIX. If you are, forced to',
     $    /1x,'run with the current floating point parameters,',
     $    /1x,'consider investing in a new computer.')
	  write(6,*)' ---------------------------------------------------'
	    write (6,*)
	    write (6,*)
        endif
        qwarn=.true.
      endif

      if (qwarn) then
	  write (6,*)
	  write (6,*)
	  write(6,*)' ---------------------------------------------------'
        write (6,1020)
 1020   format(5x,'***** WARNING - Will continue execution, but:' /,
     $  /4x,'You may encounter floating point overflows !!!')
	  write(6,*)' ---------------------------------------------------'
	  write (6,*)
	  write (6,*)

      endif

	return
      end


	SUBROUTINE WRITE_PE_CO(IT,TIME,Pecl,Cour,IOWRITE,NFILES,IDONE)
c *****************************************************************************
c     SUBROUTINE WRITE_PE_CO: This routine write the biggest Peclet and Courant
c     dimensionless numbers, for a given element and time step. Results are dumped
c     to logical unit #89 (OUTPeclet.out).
c
c     Written by   : R. Juncosa
c     Programmed by: R. Juncosa
c     Date         : 01/03/99
c     Modified   by:  
c     Arguments    : IT
c                  : TIME
c                  : PECL
c                  : COUR
c                  : IOWRITE
c                  : NFILES
c                  : IDONE
c     References   : 
c
c     Comments     :
c *****************************************************************************

      implicit double precision (a-h,o-z)
      implicit integer (i-n)

      INTEGER IOWRITE(NFILES),IDONE

      IF (IOWRITE(32) .EQ. 1) THEN
        IF(IDONE .EQ. 0) THEN
          WRITE(89,*)
          WRITE(89,174)
          WRITE(89,141)
174       FORMAT('#       Time         # Peclet         # Courant ')
141       FORMAT('#-----------------------------------------------')
        ENDIF
        WRITE(89,345)TIME,PECL,COUR
	ENDIF
345   FORMAT(E15.8,1X,E15.5,1X,E15.5)

      RETURN
      END