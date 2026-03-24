
c---------------------------------------------------------------------------
c      !rj m10/04/97 cambio para poder escribir los valores de t y h
c       en cada tiempo
c---------------------------------------------------------------------------
C     TRAN.FOR
C     Part of TRANQUI for water flow, solute and heat transport  
C
      SUBROUTINE READTRA(IOFLU,IODIRE,IOTPA,HTEM,IHEAT,
     1           NELE,NMA,PK1,PK2,ANGLE,SS,RECH,THICK,POR,DFM,
     2           DSL,DST,NODE,MAT,XX,Y,IDBH,HP,Q1,ALFA,H0,IOFVC,
     3           VD,IDBOC,XITA1,XITA2,THICKK,PARAUNS,IRECH,IQ,DENSEC,
     4           PORCIN,ITPRL,NT)                                       !RJ M06/03/97             
c *****************************************************************************
c     SUBROUTINE READTRA: This subroutine reads the transport input file
c    
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa, J. Delgado
c     Arguments    : IOFLU
c                  : IODIRE
c                  : IOTPA
c                  : HTEM
c                  : IHEAT
c                  : NELE
c                  : NMA
c                  : PK1
c                  : PK2
c                  : ANGLE
c                  : SS
c                  : RECH
c                  : THICK
c                  : POR
c                  : DFM
c                  : DSL
c                  : DST
c                  : NODE
c                  : MAT
c                  : XX
c                  : Y
c                  : IDBH
c                  : HP
c                  : Q1
c                  : ALFA
c                  : H0
c                  : IOFVC
c                  : VD
c                  : IDBOC
c                  : XITA1
c                  : XITA2
c                  : THICKK
c                  : PARAUNS
c                  : IRECH
c                  : IQ
c                  : DENSEC
c                  : PORCIN
c                  : ITPRL
c                  : NT
c     References   :
c     Comments     : 
c *****************************************************************************

       INCLUDE 'PARAMETE.INC'
       INCLUDE 'COMMON.INC'
       CHARACTER*82 TITLE
       CHARACTER*30 INPUTche,OUTche, INPUThet, OUThx,OUTht,       ! file names
     1             OUTtex,OUTtet, OUTspx,OUTspt, OUTmix,OUTmit, 
     2             OUTphx,OUTpht, OUTpex,OUTpet, OUTadx,OUTadt,
     3             OUTiter,OUTvt,OUTft,OUTwt,OUTcsec,OUTexx,
	4             OUTsix,OUTsit,OUTmasol,OUTmprec,NODBAL,OUTpeclet,
	5             outext  
	 CHARACTER*20 LOG1,LOG2,LOG3

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)         !RJ M02/04/97

      COMMON/PERIOD/ TIMEINT(600), NSTEP(600),NTIMEINT    !RJ
      COMMON/DRAINAGE/PARANOD(50,5),WIDTH(50),NODFE(50),NFREE

      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound

      COMMON/BOUNDVC/BOUNDFC(30,600),NBOUNDFC !vari. trans.  bound
	Common/Err/ FirTOMa(Mpri)   ! Cb Yang Feb 4 2002

      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),SS(MAXQM),
     1           THICK(MAXE),MAT(MAXE),NODE(MAXE,3),XX(MAXP),
     2           Y(MAXP),HTEM(MAXP),H0(MAXP),IDBH(MAXP),
     3           HP(MAXP),Q1(MAXP),ALFA(MAXP),POR(MAXQM),DFM(MAXQM),
     4           DSL(MAXQM),DST(MAXQM),IDBOC(MAXP),RECH(MAXE),
     5           VD(MAXE,2),THICKK(MAXE),
     6           PARAUNS(MAXQM,5),                             ! Unsaturated
     7           IRECH(MAXE),IQ(MAXP),      ! variable flow boundary
     8           densec(MAXQM),porcin(MAXQM)           !RJ M07/04/97

      WRITE(*,*)
      WRITE(*,*) '   ==> reading general and transport input data'
C--------------------------------------------------------Read the title card

      READ(8,*)
      READ(8,'(A76)') TITLE
      WRITE(9,14) TITLE
14    FORMAT(/1X,76('*')/1X,A76/1X,76('*')/)
      WRITE(9,15)
15    FORMAT(/17X,'****** Writing of flow & transport Input ******'/)        
C
C--------------Read option variables for flow and transport and general control
C
      READ(8,*)
      READ(8,'(3I5,2F10.3,2I5)')   IOTPA,IOFLU,IODIM,XITA1,XITA2,
     1                                           IHEAT,IRESTART
      WRITE(9,20)
20    FORMAT(/1X,'Options for flow, transport and general control',
     1       /1X,'-----------------------------------------------')

      IOTPA2=IOTPA
C	IOTPA2=0                             !JDM COJO!!!!!!!!!!!!!!!!!!!
      IF(IOTPA .EQ. 0) THEN
	  WRITE(9,524)
524     FORMAT(2X,'Aquifer type =====>  CONFINED           (IOTPA = 0)')
      ELSE IF(IOTPA .EQ. 1) THEN
	  WRITE(9,525)
525     FORMAT(2X,'Aquifer type =====>  UNCONFINED         (IOTPA = 1)')
      ELSE IF(IOTPA .EQ. 2) THEN
        WRITE(9,526)
526     FORMAT(2X,'Aquifer type =====>  UNSATURATED ZONE   (IOTPA = 2)')
      ELSE
	  WRITE(9,*)' Error: IOTPA values only can be 0, 1, or 2 '
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
	END IF

      IF(IOFLU.EQ.0) THEN
        WRITE(9,25)
25      FORMAT(2X,'Flow Regime ======>  STEADY-STATE       (IOFLU = 0)')
      ELSE
        WRITE(9,30)
30      FORMAT(2X,'Flow Regime ======>  UNSTEADY-STATE     (IOFLU = 1)')
      ENDIF

      IF(IODIM.EQ.2) THEN
        WRITE(9,31)
31      FORMAT(2X,'Flow Dimension ===>  TWO                (IODIM = 2)')
      ELSE
        WRITE(9,32)
32      FORMAT(2X,'Flow Dimension ===>  THREE, with axisymmetric flow')        
      ENDIF

      IF(IOFLU.EQ.0) GOTO 399
      IF(XITA1.EQ.1.0) THEN
        WRITE(9,50)
50      FORMAT(2X,'Numerical scheme for solving flow equation ======> ',
     1            'IMPLICIT    (XITA1 = 1.0)')
      ELSE IF(XITA1.EQ.0.0) THEN
        WRITE(9,60)
60      FORMAT(2X,'Numerical scheme for solving flow equation ======> ',
     1            'EXPLICIT    (XITA1 = 0.0)')
      ELSE
        WRITE(9,70) XITA1
70      FORMAT(2X,'Numerical scheme for solving flow equation ======> ',
     1            'Mixture     (XITA1 =',F5.2,')')
      ENDIF

399   IF(XITA2.EQ.1.0) THEN
        WRITE(9,80)
80      FORMAT(2X,'Numerical scheme for solving transport equation => ',
     1            'IMPLICIT    (XITA2 = 1.0)')
      ELSE IF(XITA2.EQ.0.0) THEN
        WRITE(9,90)
90      FORMAT(2X,'Numerical scheme for solving transport equation => ',
     1            'EXPLICIT    (XITA2 = 0.0)')
      ELSE
        WRITE(9,100) XITA2
100     FORMAT(2X,'Numerical scheme for solving transport equation ==> ',
     1            'Mixture     (XITA2 =',F5.2,')')
      ENDIF

      IF(IHEAT.EQ.0) THEN
        WRITE(9,101)
101     FORMAT(2X,'Heat transport ===>  NOT CONSIDERED     (IHEAT = 0)')
      ELSE
        WRITE(9,102)
102     FORMAT(2X,'Heat transport ===>  CONSIDERED         (IHEAT = 1)', 
     1        /20X,'Input of heat package is needed  !!!')
      ENDIF

      IF(IRESTART.EQ.0) THEN
        WRITE(9,103)
103     FORMAT(2X,'Restart ==========>  NO                 (IRESTART ',
     1            '= 0)')
                        ELSE
        WRITE(9,104)
104     FORMAT(2X,'Restart ==========>  YES                (IRESTART ',
     1            '= 1)')
      ENDIF
C
C-----------------Read option variables for controlling chemical calculations
C
      READ(8,*)
      WRITE(9,352)
352   FORMAT(/1X,'Options for controlling chemical calculations',
     1       /1X,'---------------------------------------------')
      READ(8,362)  ISPIA,INIBOUND
362   FORMAT(2I5)

      IF(ISPIA .EQ. 0) THEN
        WRITE(9,353)
353     FORMAT(2X,'SPIA approach ===> NO                   (ISPIA = 0)')         
      ELSE IF(ISPIA .EQ. 1) THEN
        WRITE(9,354)
354     FORMAT(2X,'SPIA approach ===> YES                  (ISPIA = 1)')         
      ENDIF
C
      IF(INIBOUND .EQ. 0) THEN
        WRITE(9,356)
356     FORMAT(2X,'Init. boundary and ',
     1            'recharge solutions? ==> NO         (INIBOUND = 0)')          
      ELSE IF(INIBOUND .EQ. 1) THEN
        WRITE(9,357)
357     FORMAT(2X,'Init. boundary and ',
     1            'recharge solutions? ==> YES        (INIBOUND = 1)')         
      END IF
C
c        ISWITCH=0                              !rj m20/11/97
c        itemp=1                                !rj m20/11/97
c        NJACOb=1                               !rj m20/11/97
CC      WRITE(9,372) ISWITCH, NJACOb
CC372   FORMAT(2X,'Base switch option (0=no, 1=yes)       =',I5,
CC     1      /2X,'Number of iteration to update Jacobian =',I5)
C------------------------------------------Read input and output file names
      READ(8,*)
      WRITE(9,7)
7     FORMAT(/1X,'Input and output file names',
     1       /1X,'---------------------------')

      READ(8,'(I5,A30)')  IOWRITE(1),INPUThet       ! heat transport input
      WRITE(9,'(I5,A30)') IOWRITE(1),INPUThet
	IF(IOWRITE(1) .EQ. 1) THEN
        OPEN(UNIT=7,FILE=INPUThet,STATUS='unknown')
	ENDIF

      READ(8,'(I5,A30)')  IOWRITE(2),INPUTche       ! chemical input
      WRITE(9,'(I5,A30)') IOWRITE(2),INPUTche
      OPEN(UNIT=1,FILE=INPUTche,STATUS='unknown')

      READ(8,'(I5,A20)')  IOWRITE(3),OUTche         ! chemical output
      WRITE(9,'(I5,A20)') IOWRITE(3),OUTche
      IF(IOWRITE(3) .EQ. 1) THEN
        OPEN(UNIT=2,FILE=OUTche,STATUS='unknown')

        WRITE(2,900) TRIM(OUTCHE),TRIM(DAY),TRIM(CODE)
        WRITE(2,*)
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(4),OUThx          ! Hydraulic head VS. space
      WRITE(9,'(I5,A20)') IOWRITE(4),OUThx
c     IF(IOWRITE(4) .EQ. 1) THEN
        OPEN(UNIT=61,FILE=OUThx,STATUS='unknown')
        WRITE(61,900) TRIM(OUTHX),TRIM(DAY),TRIM(CODE)
        WRITE(61,*)
        WRITE(61,*) '#----------------------------------#'
        WRITE(61,*) '# Hydraulic head vs. distance (dm) #'
        WRITE(61,*) '#----------------------------------#'
        WRITE(61,*)
c     ENDIF

      READ(8,'(I5,A20)')  IOWRITE(5),OUTht          ! Hydraulic head VS. time
      WRITE(9,'(I5,A20)') IOWRITE(5),OUTht
      IF (IOFLU .NE. 0) THEN
        IF(IOWRITE(5) .EQ. 1) THEN
          OPEN(UNIT=63,FILE=OUTht,STATUS='unknown')
          WRITE(63,900) TRIM(OUTHT),TRIM(DAY),TRIM(CODE)
          WRITE(63,*)
          WRITE(63,*) '#---------------------------------------------#'
          WRITE(63,*) '# Hydraulic head vs. time (dm), in give nodes #'
          WRITE(63,*) '#---------------------------------------------#'
          WRITE(63,*)
        ENDIF
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(6),OUTvt          ! Water Volume VS. time  RJ M02/04/97
      WRITE(9,'(I5,A20)') IOWRITE(6),OUTvt             !RJ M02/04/97
c      IF(IOWRITE(6) .EQ. 1) THEN
        OPEN(UNIT=71,FILE=OUTvt,STATUS='unknown')    !RJ M02/04/97
        WRITE(71,900) TRIM(OUTVT),TRIM(DAY),TRIM(CODE)
c        WRITE(71,*)
c        WRITE(71,*) '#------------------------------#'
c        WRITE(71,*) '# Water volume vs. time (dm^3) #'
c        WRITE(71,*) '#------------------------------#'
c     ENDIF

      READ(8,'(I5,A20)')  IOWRITE(7),OUTft          ! Water Flow VS. time  RJ M02/04/97
      WRITE(9,'(I5,A20)') IOWRITE(7),OUTft             !RJ M02/04/97
C      IF(IOWRITE(7) .EQ. 1) THEN
C        OPEN(UNIT=75,FILE=OUTft,STATUS='unknown')    !RJ M02/04/97
C        WRITE(75,900) TRIM(OUTFT),TRIM(DAY),TRIM(CODE)
C        WRITE(75,*)
C        WRITE(75,*) '#-------------------------#'
C        WRITE(75,*) '# Water flow vs. distance #'
C        WRITE(75,*) '#-------------------------#'
C      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(8),OUTwt          ! Water Flow(ciemat) VS. time  RJ M02/04/97
      WRITE(9,'(I5,A20)') IOWRITE(8),OUTwt             !RJ M02/04/97
      IF(IOWRITE(8) .EQ. 1) THEN
        OPEN(UNIT=41,FILE=OUTwt,STATUS='unknown')    !RJ M02/04/97
        WRITE(41,900) TRIM(OUTWT),TRIM(DAY),TRIM(CODE)
        WRITE(41,*)
        WRITE(41,*) '#----------------------------------#'
        WRITE(41,*) '# Total water flow vs. time (dm^3) #'
        WRITE(41,*) '#----------------------------------#'
      ENDIF

      READ(8,'(I5,A20)') IOWRITE(9),OUTtex         ! Temperature VS. space
      WRITE(9,'(I5,A20)') IOWRITE(9),OUTtex
      IF(IOWRITE(9) .EQ. 1) THEN
        OPEN(UNIT=81,FILE=OUTtex,STATUS='unknown')
        WRITE(81,900) TRIM(OUTTEX),TRIM(DAY),TRIM(CODE)
        WRITE(81,*)
        WRITE(81,*) '#--------------------------#'
        WRITE(81,*) '# Temperature vs. distance #'
        WRITE(81,*) '#--------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(10),OUTtet         ! Temperature VS. time
      WRITE(9,'(I5,A20)') IOWRITE(10),OUTtet
      IF(IOWRITE(10) .EQ. 1) THEN
        OPEN(UNIT=83,FILE=OUTtet,STATUS='unknown')
        WRITE(83,900) TRIM(OUTTET),TRIM(DAY),TRIM(CODE)
        WRITE(83,*)
        WRITE(83,*) '#--------------------------------------#'
        WRITE(83,*) '# Temperature vs. time, in given nodes #'
        WRITE(83,*) '#--------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(11),OUTspx         ! concentration VS. space
      WRITE(9,'(I5,A20)') IOWRITE(11),OUTspx
      IF(IOWRITE(11) .EQ. 1) THEN
        OPEN(UNIT=10,FILE=OUTspx,STATUS='unknown')
        WRITE(10,900) TRIM(OUTSPX),TRIM(DAY),TRIM(CODE)
        WRITE(10,*)
        WRITE(10,*) '#--------------------------------------------#'
        WRITE(10,*) '# Total component concentration vs. distance #'
        WRITE(10,*) '#--------------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(12),OUTspt         ! concentration VS. time
      WRITE(9,'(I5,A20)') IOWRITE(12),OUTspt
      IF(IOWRITE(12) .EQ. 1) THEN
        OPEN(UNIT=15,FILE=OUTspt,STATUS='unknown')
        WRITE(15,900) TRIM(OUTSPT),TRIM(DAY),TRIM(CODE)
        WRITE(15,*)
        WRITE(15,*) '#----------------------------------------#'
        WRITE(15,*) '# Total component concentration vs. time #'
        WRITE(15,*) '#----------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(13),OUTphx         ! pH VS. space
      WRITE(9,'(I5,A20)') IOWRITE(13),OUTphx
      IF(IOWRITE(13) .EQ. 1) THEN
        OPEN(UNIT=11,FILE=OUTphx,STATUS='unknown')
        WRITE(11,900) TRIM(OUTPHX),TRIM(DAY),TRIM(CODE)
        WRITE(11,*)
        WRITE(11,*) '#---------------------------#'
        WRITE(11,*) '# pH evolution vs. distance #'
        WRITE(11,*) '#---------------------------#'
      ENDIF

      READ(8,'(I5,A20)') IOWRITE(14),OUTpht         ! pH VS. time
      WRITE(9,'(I5,A20)') IOWRITE(14),OUTpht
      IF(IOWRITE(14) .EQ. 1) THEN
        OPEN(UNIT=16,FILE=OUTpht,STATUS='unknown')
        WRITE(16,900) TRIM(OUTPHT),TRIM(DAY),TRIM(CODE)
        WRITE(16,*)
        WRITE(16,*) '#-----------------------#'
        WRITE(16,*) '# pH evolution vs. time #'
        WRITE(16,*) '#-----------------------#'
      ENDIF

      READ(8,'(I5,A20,I5)')  IOWRITE(15),OUTmix,kliter         ! mineral preci. VS. space
	IF (KLITER .EQ. 0) THEN
        WRITE(9,910) IOWRITE(15),OUTmix
	ELSE
        WRITE(9,911) IOWRITE(15),OUTmix
	ENDIF
      IF(IOWRITE(15) .EQ. 1) THEN
        OPEN(UNIT=12,FILE=OUTmix,STATUS='unknown')
        WRITE(12,900) TRIM(OUTMIX),TRIM(DAY),TRIM(CODE)
        WRITE(12,*)
        WRITE(12,*)'#-------------------------------------------#'
        WRITE(12,*)'# Mineral precipitated vs. distance (mol/l) #'
        WRITE(12,*)'#-------------------------------------------#'
        OPEN(UNIT=32,FILE='OUTrax.OUT',STATUS='unknown')
        WRITE(32,900) TRIM('OUTrax.OUT'),TRIM(DAY),TRIM(CODE)
        WRITE(32,*)
        WRITE(32,*)'#------------------------------------------------#'
        WRITE(32,*)'# Kin. Re.rate of mineral vs. distance (mol/T/L) #'
        WRITE(32,*)'#------------------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(16),OUTmit         ! mineral preci. VS. time
      WRITE(9,'(I5,A20)') IOWRITE(16),OUTmit
      IF(IOWRITE(16) .EQ. 1) THEN
        OPEN(UNIT=17,FILE=OUTmit,STATUS='unknown')
        WRITE(17,900) TRIM(OUTMIT),TRIM(DAY),TRIM(CODE)
        WRITE(17,*)
        WRITE(17,*) '#------------------------------------------------#'
        WRITE(17,*) '# Moles of mineral precipitated vs. time (mol/l) #'
        WRITE(17,*) '#------------------------------------------------#'
        OPEN(UNIT=31,FILE='OUTrat.OUT',STATUS='unknown')
        WRITE(31,900) TRIM('OUTrat.OUT'),TRIM(DAY),TRIM(CODE)
        WRITE(31,*)
        WRITE(31,*) '#------------------------------------------------#'
        WRITE(31,*) '# Kin. Reac. rate of minerals vs. time (mol/T/L) #'
        WRITE(31,*) '#------------------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)') IOWRITE(17),OUTpex         ! pE VS. space
      WRITE(9,'(I5,A20)')IOWRITE(17),OUTpex
      IF(IOWRITE(17) .EQ. 1) THEN
        OPEN(UNIT=14,FILE=OUTpex,STATUS='unknown')
        WRITE(14,900) TRIM(OUTPEX),TRIM(DAY),TRIM(CODE)
        WRITE(14,*)
        WRITE(14,*) '#------------------------------------#'
        WRITE(14,*) '# Water redox evolution vs. distance #'
        WRITE(14,*) '#------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(18),OUTpet         ! pE VS. time
      WRITE(9,'(I5,A20)') IOWRITE(18),OUTpet
      IF(IOWRITE(18) .EQ. 1) THEN
        OPEN(UNIT=19,FILE=OUTpet,STATUS='unknown')
        WRITE(19,900) TRIM(OUTPET),TRIM(DAY),TRIM(CODE)
        WRITE(19,*)
        WRITE(19,*) '#--------------------------------#'
        WRITE(19,*) '# Water redox evolution vs. time #'
        WRITE(19,*) '#--------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(19),OUTadx         ! sorbed concen. VS. space
      WRITE(9,'(I5,A20)') IOWRITE(19),OUTadx
      IF(IOWRITE(19) .EQ. 1) THEN
        OPEN(UNIT=24,FILE=OUTadx,STATUS='unknown')
        WRITE(24,900) TRIM(OUTADX),TRIM(DAY),TRIM(CODE)
        WRITE(24,*)
        WRITE(24,*) '#-------------------------------------------#'
        WRITE(24,*) '# Sorbed concentration vs. distance (mol/l) #'
        WRITE(24,*) '#-------------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(20),OUTadt         ! sorbed concen. VS. time
      WRITE(9,'(I5,A20)') IOWRITE(20),OUTadt
      IF(IOWRITE(20) .EQ. 1) THEN
        OPEN(UNIT=29,FILE=OUTadt,STATUS='unknown')
        WRITE(29,900) TRIM(OUTADT),TRIM(DAY),TRIM(CODE)
        WRITE(29,*)
        WRITE(29,*) '#---------------------------------------#'
        WRITE(29,*) '# Sorbed concentration vs. time (mol/l) #'
        WRITE(29,*) '#---------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(21),OUTiter        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(21),OUTiter
      IF(IOWRITE(21) .EQ. 1) THEN
        OPEN(UNIT=39,FILE=OUTiter,STATUS='unknown')
        WRITE(39,900) TRIM(OUTITER),TRIM(DAY),TRIM(CODE)
        WRITE(39,*)
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(22),OUTcsec        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(22),OUTcsec
      IF(IOWRITE(22) .EQ. 1) THEN
        OPEN(UNIT=76,FILE=OUTcsec,STATUS='unknown')   !secondary species concentration
        WRITE(76,900) TRIM(OUTCSEC),TRIM(DAY),TRIM(CODE)
        WRITE(76,*)
        WRITE(76,*) '# --------------------------------------#'
        WRITE(76,*) '# Aqueous species concentration (mol/l) #'
        WRITE(76,*) '# --------------------------------------#'
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(23),OUTexx        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(23),OUTexx
      IF(IOWRITE(23) .EQ. 1) THEN
        OPEN(UNIT=72,FILE=OUTexx,STATUS='unknown')	!exchange complex vs. distance
        WRITE(72,900) TRIM(OUTEXX),TRIM(DAY),TRIM(CODE)
        WRITE(72,*)
        WRITE(72,*) '#-----------------------------------------#'
        WRITE(72,*) '# Exchange complex evolution vs. distance #'
        WRITE(72,*) '#-----------------------------------------#'
      ENDIF
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c                  Cbyang modified  Mar 11,2002
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c      READ(8,'(I5,A20)')  IOWRITE(33),OUText        ! iteration information
c      WRITE(9,'(I5,A20)') IOWRITE(33),OUText
c      IF(IOWRITE(33) .EQ. 1) THEN
c        OPEN(UNIT=92,FILE=OUText,STATUS='unknown')	!exchange complex vs. time
c        WRITE(92,900) TRIM(OUTEXX),TRIM(DAY),TRIM(CODE)
c        WRITE(92,*)
c        WRITE(92,*) '#-----------------------------------------#'
c        WRITE(92,*) '#    Exchange complex evolution vs. time  #'
c        WRITE(92,*) '#-----------------------------------------#'
c      ENDIF

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      READ(8,'(I5,A20)')  IOWRITE(24),OUTsix        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(24),OUTsix
      IF(IOWRITE(24) .EQ. 1) THEN
        OPEN(UNIT=26,FILE=OUTsix,STATUS='unknown')    !Saturation indexes vs. distance
        WRITE(26,900) TRIM(OUTSIX),TRIM(DAY),TRIM(CODE)
        WRITE(26,*)
        WRITE(26,*) '#---------------------------------#'         !jdm 13/4/98
        WRITE(26,*) '# Saturation indices vs. distance #'         !jdm 13/4/98
        WRITE(26,*) '#---------------------------------#'         !jdm 13/4/98
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(25),OUTsit        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(25),OUTsit
      IF(IOWRITE(25) .EQ. 1) THEN
        OPEN(UNIT=27,FILE=OUTsit,STATUS='unknown')    !Saturation indexes vs. time
        WRITE(27,900) TRIM(OUTSIT),TRIM(DAY),TRIM(CODE)
        WRITE(27,*)
        WRITE(27,*) '#-----------------------------#'            !jdm 13/4/98
        WRITE(27,*) '# Saturation indices vs. time #'            !jdm 13/4/98
        WRITE(27,*) '#-----------------------------#'            !jdm 13/4/98
      ENDIF

      READ(8,'(I5,A20,i5)')  IOWRITE(26),OUTmasol,ichkMs        ! iteration information
      WRITE(9,'(I5,A20,i5)') IOWRITE(26),OUTmasol,ichkms		  ! Add the indictor
      IF(IOWRITE(26) .EQ. 1) THEN								  ! parameter(ichkMs)
        OPEN(UNIT=28,FILE=OUTmasol,STATUS='unknown')			  ! to calculate the relative error 
        WRITE(28,900) TRIM(OUTMASOL),TRIM(DAY),TRIM(CODE)		  !for different ways:
        WRITE(28,*)											  !ichkMs=0 calculate the relative error for total mass in system
        WRITE(28,*) '#--------------------------------#'         !jdm 13/4/98
        WRITE(28,*) '# Solute mass balance check (kg) #'         !jdm 13/4/98
        WRITE(28,*) '#--------------------------------#'         !jdm 13/4/98
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(27),OUTmprec        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(27),OUTmprec		 ! change to output the exchanger
      IF(IOWRITE(27) .EQ. 1) THEN						  ! verus time  
        OPEN(UNIT=78,FILE=OUTmprec,STATUS='unknown')
        WRITE(78,900) TRIM(OUTMPREC),TRIM(DAY),TRIM(CODE)
        WRITE(78,*)
        WRITE(78,*) '#----------------------------------#'      !jdm 13/4/98
        WRITE(78,*) '# Mass of mineral diss./prec. (kg) #'      !jdm 13/4/98
        WRITE(78,*) '# exchanger Verus time #'                 !jdm 13/4/98      
C        WRITE(78,*) '#----------------------------------#'      !jdm 13/4/98
      ENDIF

CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
c      READ(8,'(I5,A20,I5)')  IOWRITE(28),NODBAL,INODBAL		   !
c	IF (INODBAL .EQ. 0) THEN								   !
c        WRITE(9,906) IOWRITE(28),NODBAL						   ! Add the indictor
c	ELSE													   ! parameter(ichkMs)
c	  WRITE(9,907) IOWRITE(28),NODBAL						   ! to calculate the relative error 
c	ENDIF													   ! for different ways:
CC---------------------------------------------------------------! ichkMs=0 calculate the relative error for total mass in system
      READ(8,'(I5,A20,I5)') IOWRITE(28),NODBAL,INODBAL           ! IchkMs=1 calculate the relative error for liquid solute
	IF (INODBAL .EQ. 0) THEN								   ! ichkMs=2 output the maxium relative error between the two above
        WRITE(9,906) IOWRITE(28),NODBAL       			       ! Ichkms=3 output the two relative errors.
	ELSE													   ! ichkMs default value is 0
	  WRITE(9,907) IOWRITE(28),NODBAL       	   		       ! Cbyang, modified, feb 13, 2002
	ENDIF													   ! move to outmasol.out
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC


      IF(IOWRITE(28) .EQ. 1) THEN
        OPEN(UNIT=88,FILE=NODBAL, STATUS='unknown')    !Nodal mass and volume balances
        WRITE(88,900) TRIM(NODBAL),TRIM(DAY),TRIM(CODE)
        WRITE(88,*)
        WRITE(88,*) '#----------------------------------#'       !jdm 13/4/98
        WRITE(88,*) '# Nodal balances (mass and volume) #'       !jdm 13/4/98
        WRITE(88,*) '#----------------------------------#'       !jdm 13/4/98
      ENDIF

      READ(8,'(I5,A20)')  IOWRITE(32),OUTpeclet        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(32),OUTpeclet
      IF(IOWRITE(32) .EQ. 1) THEN
        OPEN(UNIT=89,FILE=OUTpeclet,STATUS='unknown')
        WRITE(89,900) TRIM(OUTpeclet),TRIM(DAY),TRIM(CODE)
        WRITE(89,*)
        WRITE(89,*) '#------------------------------------------#'      !jdm 13/4/98
        WRITE(89,*) '# Dimensionless Peclet and Courant numbers #'      !jdm 13/4/98
        WRITE(89,*) '#------------------------------------------#'      !jdm 13/4/98
      ENDIF

      READ(8,'(I5,A20,I5,I5)')  IOWRITE(29),LOG1,ITERAT,ITERSTOP        ! iteration information
      WRITE(9,905) IOWRITE(29),LOG1,ITERAT,ITERSTOP

      READ(8,'(I5,A20)')  IOWRITE(30),LOG2        ! iteration information
      WRITE(9,'(I5,A20)') IOWRITE(30),LOG2

      READ(8,'(I5,A20,4X,A1)')  IOWRITE(31),LOG3,SELECTR        ! iteration information
	IF (SELECTR .EQ. 'R') THEN
        WRITE(9,908) IOWRITE(31),LOG3
	ELSE
        WRITE(9,909) IOWRITE(31),LOG3
      ENDIF
  905 FORMAT(I5,A20,'Writing between time steps',I5,' and',i5)
  906 FORMAT(I5,A20,'Only total mass balance will be printed',2x,
     1              '(INODBAL = 0)')
  907 FORMAT(I5,A20,'Full mass balance information',12x,
     1              '(INODBAL <> 0)')
  908 FORMAT(I5,A20,'Writing sink/source term, R',14x,'(SELECTR = R)')
  909 FORMAT(I5,A20,'Total solute affected by transport, UT',3x,
     1              '(SELECTR <> R)')
  910 FORMAT(I5,A20,'Writing mol mineral/dm3 solution      ',3x,
     1              '(KLITER = 0)')
  911 FORMAT(I5,A20,'Writing mol mineral/kg soil           ',3x,
     1              '(KLITER <> 0)')
  900 FORMAT('# ',A15,'. Generated on ',A24,' by ',A28)

C
C------------------------------------------------- Read dimension variables 
C
      READ(8,*)
      READ(8,'(4I5)') NNOD,NELE,NMA,NTIMEINT
      WRITE(9,110)
110   FORMAT(/1X,'Dimensioning variables',
     1       /1X,'----------------------')
      WRITE(9,120) NNOD,NELE,NMA,NTIMEINT
120   FORMAT(2X, 'Number of nodes                 =',I5,4x,'(NNOD)',
     1       /2x,'Number of elements              =',I5,4x,'(NELE)',
     2       /2X,'Number of materials             =',I5,4x,'(NMA)',
     3       /2X,'Number of time periods          =',I5,4x,'(NTIMEINT)')
C
C---------------------------------Check upper limitations of adjustable arrays
C
      NERROR=0
      IF(MAXP.LT.NNOD) THEN
        NERROR=NERROR+1 
        WRITE(9,161) NNOD
        WRITE(*,161) NNOD
161     FORMAT(/1X,'*** Error: The number of nodes in the simulation',
     1         /1X,'    is greater than the maximum allowed by MAXP ',
     1         /1X,'    (or MNOD). Reduce the size of the mesh or re-',
     2         /1X,'    compile CORE-LE with MAXP greater than ',I4) 
      ENDIF

      IF(MAXE.LT.NELE) THEN 
        NERROR=NERROR+1 
        WRITE(9,163) NELE
        WRITE(*,163) NELE
163     FORMAT(/1X,'*** Error: The number of elements in the current',
     1         /1X,'    simulation is greater than the maximum allowed',
     1         /1X,'    by MAXE. Reduce the size of the mesh or re-',
     2         /1X,'    compile CORE-LE with MAXE greater than ',I4)  
      ENDIF

      IF(MAXQM.LT.NMA) THEN 
        NERROR=NERROR+1 
        WRITE(9,165) NMA
        WRITE(*,165) NMA
165     FORMAT(/1X,'*** Error: The number of material zones in the',
     1         /1X,'    current simulation is greater than the maximum',
     1         /1X,'    allowed by MAXQM. Reduce the complexity of the',
     2         /1X,'    problem or re-compile CORE-LE with MAXQM',
     3         /1X,'    greater than ',I4) 
      ENDIF

      IF(NTIMEINT.GT.600) THEN   !RJ 
        NERROR=NERROR+1 
        WRITE(9,167) 
        WRITE(*,167) 
167     FORMAT(/1X,'*** Error: Array dimension relating to time',
     1         /1X,' period should be greater than 50') 
      ENDIF

      IF(NERROR.GT.0) THEN
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF
C
C----------------------------------------Read data related to time periods
C
      READ(8,*)
      WRITE(9,150)
150   FORMAT(/1X,'Data related to time periods',
     1       /1X,'----------------------------')
      WRITE(9,160)
160   FORMAT(2X,'  No.     Time         Nsteps')
      DO 162 I=1,NTIMEINT
        READ(8,'(I5,e10.2,I10)') ITI,TIMEINT(I),NSTEP(I)	!jm 18/12/97
        WRITE(9,'(2X,I5,1x,e12.6,1x,I10)') ITI,TIMEINT(I),NSTEP(I)	!jm 18/12/97
162   CONTINUE

      NT=0
	Totime=0
      DO 264 I=1,NTIMEINT
         NT= NT + NSTEP(I)
C	   Totime=Totime+ TIMEINT(I)
264   CONTINUE   
C
C----------Read number of piecewise functions for variable boundary conditions
C
      READ(8,*)
      READ(8,'(2I5)') NBOUNDFH,NBOUNDFC
      WRITE(9,805)
805   FORMAT(/1X,'Number of piecewise functions for variable boundary',         
     1       /1X,'---------------------------------------------------')
      WRITE(9,815) NBOUNDFH,NBOUNDFC
815   FORMAT(2X, 'Groundwater flow            ==> ',I5,4X,'(NBOUNDFH)',
     1      /2X, 'Transport (solute and heat) ==> ',I5,4X,'(NBOUNDFC)')

      IF(IOFLU.EQ.0 .AND. NBOUNDFH.NE.0) THEN 
        WRITE(9,816) 
        WRITE(*,816) 
816     FORMAT(/1X,'*** Error: NBOUNDFH must be zero ',
     1         /1X,'  for steady-state flow regime') 
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF

      IF(NBOUNDFH .GT. 30 .OR. NBOUNDFC .GT. 30 ) THEN 
        WRITE(9,817) 
        WRITE(*,817) 
817     FORMAT(/1X,'*** Error: Array dimension relating to variable',
     1         /1X,' boundary should be greater than 30') 
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF
c
C------Read functions for flow boundary conditions (+ point and area recharge)
c
      IF(NBOUNDFH.EQ.0)  GO TO 849
      READ(8,*)
      WRITE(9,825)
825   FORMAT(/1X,'Piecewise functions for variable flow boundaries',         
     1       /1X,'------------------------------------------------')         
      DO IBOUNDFH=1,NBOUNDFH            !rj
        READ (8,'(I5)')  INB           !rj
        WRITE (9,'(I5)') INB           !rj

        DO J=1,NTIMEINT           !rj
          READ (8,*) BOUNDFH(INB,J)           !rj
          WRITE (9,'(E10.4)') BOUNDFH(INB,J)           !rj
        ENDDO           !rj
      ENDDO           !rj

c      DO 831 I=1,NBOUNDFH
c         READ(8,829)  INB,(BOUNDFH(INB,J),J=1,NTIMEINT)
829      FORMAT(I5,10F10.0)
c         WRITE(9,845) INB,(BOUNDFH(INB,J),J=1,NTIMEINT)        
845      FORMAT(/2x,I5,10F14.2)
c831   CONTINUE
C
849   CONTINUE
C------Read functions for flow boundary conditions (+ point and area recharge)
      IF(NBOUNDFC.EQ.0)  GO TO 869
      READ(8,*)
      WRITE(9,855)
855   FORMAT(/1X,'Piecewise functions for transport boundaries',      
     1       /1X,'--------------------------------------------')         
      DO 865 I=1,NBOUNDFC
c         READ(8,829)   INB,(BOUNDFC(INB,J),J=1,NTIMEINT)	 
c         WRITE(9,845)  INB,(BOUNDFC(INB,J),J=1,NTIMEINT)  
    
        read(8,'(i5)')inb								  !RJ
	  write(9,'(i5)')inb								  !RJ

	  do ii=1,ntimeint								  !RJ
	    read(8,*)boundfc(inb,ii)				  !RJ
	    write(9,'(f10.4)')boundfc(inb,ii)			  !RJ
	  enddo

865   CONTINUE
C
869   CONTINUE
C---------------------------------Read parameters of the aquifer materials
      READ(8,*)
      WRITE(9,170)
      WRITE(9,*)
170   FORMAT(/1X,'Parameters of aquifer materials',
     1       /1X,'-------------------------------')
      WRITE(9,180)
180   FORMAT(2X,'  No.     PK1        PK2      ANGLE         SS',
     1        '        POR        DFM        DSL        DST      DENS',
     1        'EC     PORCIN',
     2      /2X,'-------------------------------------------------',
     3          '-------------------------------------------------',
     4          '-----------------')                                        !RJ M07/04/97
      DO 190 I=1,NMA
        READ(8,200)   IA,PK1(IA),PK2(IA),ANGLE(IA),SS(IA),
     1                   POR(IA),DFM(IA),DSL(IA),DST(IA),densec(ia),
     2                   porcin(ia)                       !RJ M07/04/97
200     FORMAT(I5,10E9.2)     
        WRITE(9,210)  IA,PK1(IA),PK2(IA),ANGLE(IA),SS(IA),
     1                  POR(IA),DFM(IA),DSL(IA),DST(IA),densec(ia),
     2                   porcin(ia)                       !RJ M07/04/97        
210     FORMAT(2X,I5,10E11.4)
190   CONTINUE
C
C----Read unsaturated parameters for retention and conductivity functions
C
      IF(IOTPA .EQ. 2)  THEN
        READ(8,*)
        WRITE(9,571)
571     FORMAT(/1X,'Unsaturated parameters for experimental functions',
     1         /1X,'-------------------------------------------------')
        DO 572 I=1,NMA                                    !RJ M07/04/97
           READ(8,573)  IA,ITPRL, (PARAUNS(I,J),J=1,5)   ! Sr, Ss, m and alpha
573        FORMAT(2I5,5d9.2)                              !RJ M07/04/97
           WRITE(9,574)  IA,ITPRL, (PARAUNS(I,J),J=1,5)   !RJ M07/04/97
574        FORMAT(2X,2I5,5E9.2)                           !RJ M07/04/97
572     CONTINUE
      END IF
C
C------------------------Read default values for data related to elements
C
      READ(8,*)
      WRITE(9,215)
	WRITE(9,*)
215   FORMAT(/1X,'Default values for data related to elements',
     1       /1X,'-------------------------------------------')
      WRITE(9,216)
216   FORMAT(2X,'                     MAT     THICK      RECH    IRECH',         
     1      /2X,'                    ----- ---------- ---------- -----')

      READ(8,217) MATDF,THICKDF,RECHDF,IRECHDF
217   FORMAT(I5,2F10.3,I5)
      WRITE(9,218)  MATDF,THICKDF,RECHDF,IRECHDF
218   FORMAT(22X,I5,1X,2(E10.3,1X),I5)          
C
C-------------------------------------------Read data related to elements     
C
      READ(8,*)
      WRITE(9,220)
	WRITE(9,*)
220   FORMAT(/1X,'Data related to elements',
     1       /1X,'------------------------')
      WRITE(9,230)
230   FORMAT(2X,' No.   I    J    K   MAT    THICK     RECH   IRECH',
     1      /2X,'--------------------------------------------------')       

      L=1
2060  READ(8,250) IE,NODE(IE,1),NODE(IE,2),NODE(IE,3),
     1                MAT(IE),THICK(IE),RECH(IE),IRECH(IE)
250   FORMAT(5I5,2F10.0,I5)     
      IF (IE.LT.L .OR. IE.GT.NELE) THEN
        WRITE(9,2030) IE
        WRITE(*,2030) IE
2030    FORMAT(1X,'*** Error: Card of element',I5,'is out of domain')
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      ENDIF

      DO 2031 I=1,3
        IF (NODE(IE,I).LE.0 .OR. NODE(IE,I).GT.NNOD) THEN
          WRITE(9,2032) IE,I,NODE(IE,I)
          WRITE(*,2032) IE,I,NODE(IE,I)
2032      FORMAT('***Error: In element',I5,' the ',I1,'th node can not',
     1           ' be ', I5)        
	   STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
         END IF
2031  CONTINUE

      IF (IE.LE.L) GOTO 2080

      INC1=(NODE(IE,1)-NODE(L-1,1))/(IE-L+1)
      INC2=(NODE(IE,2)-NODE(L-1,2))/(IE-L+1)
      INC3=(NODE(IE,3)-NODE(L-1,3))/(IE-L+1)
      IF((IE-L+1)*INC1 .NE. (NODE(IE,1)-NODE(L-1,1)) .OR.
     1  (IE-L+1)*INC2 .NE. (NODE(IE,2)-NODE(L-1,2)) .OR.
     2  (IE-L+1)*INC3 .NE. (NODE(IE,3)-NODE(L-1,3))) THEN
        WRITE(9,2033) L-1,IE
        WRITE(*,2033) L-1,IE
2033    FORMAT('*** Error: Can not generate nodes'/
     1         '        between element',I5,' and',I5)
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF
C
C--------------------------------------Generate missing elements
C
2075  NODE(L,1)=NODE(L-1,1)+INC1
      NODE(L,2)=NODE(L-1,2)+INC2
      NODE(L,3)=NODE(L-1,3)+INC3
      MAT(L)=MAT(L-1)
      THICK(L)=THICK(L-1)
      RECH(L)=RECH(L-1)
      IRECH(L)=IRECH(L-1)
C
C---------------------------------------------Get default values
C
2080  IF(MAT(L).EQ.0) MAT(L)=MATDF
      IF(THICK(L).EQ.0.0) THICK(L)=THICKDF
	IF(RECH(L).EQ.0.0) RECH(L)=RECHDF
      IF(IRECH(L).EQ.0.0) IRECH(L)=IRECHDF

      WRITE(9,260) L,NODE(L,1),NODE(L,2),NODE(L,3),
     1                MAT(L),THICK(L),RECH(L),IRECH(L)
260   FORMAT(2X,5I5,2E10.3,I5)

      IF (MAT(L).LT.1 .OR. MAT(L).GT.NMA) THEN
         WRITE(9,2034) L
         WRITE(*,2034) L
2034     FORMAT('*** Error: The code of aquifer parameter zone is ', 
     1                         'out of limitations in element',I5)
	   STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF

      L=L+1
      IF (IE-L) 2090,2080,2075
2090  IF (L.LE.NELE) GOTO 2060
C
C----------------------------------------------Transform porosity to nodes
C
      DO 272 I=1,NNOD
        PHI(I)=0.D0
        IDBOC(I)=0
272   CONTINUE
      DO 280 L=1,NELE
        MATL=MAT(L)
        DO 290 L1=1,3  
          I=NODE(L,L1)
          PHI(I)=PHI(I)+POR(MATL)
          IDBOC(I)=IDBOC(I)+1
290     CONTINUE
280   CONTINUE
      DO 282 I=1,NNOD
        PHI(I)=PHI(I)/IDBOC(I)
282   CONTINUE
C
C-----------------------------Read default values for data related to nodes
C
      READ(8,*)
      WRITE(9,295)
	WRITE(9,*)
295   FORMAT(/1X,'Default values for data related to nodes',
     1       /1X,'----------------------------------------')
      WRITE(9,296)
296   FORMAT('                        IH     HP',
     1    '     Q1   ALFA IQ        H0 IC IW BW RW MI GS AD EX',     
     2     /,'                       ----------',
     3    '--------------------------- -----------------------')      
      READ(8,297)   IDBHDF,HPDF,Q1DF,ALFADF,IQDF,H0DF,IDBOCDF,
     1                      IIWDF,IBWDF,IRWDF,IMIDF,IGSDF,IADDF,IEXDF
297   FORMAT(    I3,F7.0,F7.0,F7.0,I3,F10.0,8I3)
      WRITE(9,298)  IDBHDF,HPDF,Q1DF,ALFADF,IQDF,H0DF,IDBOCDF,
     1                      IIWDF,IBWDF,IRWDF,IMIDF,IGSDF,IADDF,IEXDF
298   FORMAT(23X,I3,F7.2,F7.2,F7.2,I3,F10.1,8I3)
C
C------------------------------------------------Read data related to nodes
C
      READ(8,*)
      WRITE(9,300)
	WRITE(9,*)
300   FORMAT(/1X,'Data related to nodes',
     1       /1X,'---------------------')
      WRITE(9,301)
301   FORMAT(/2X,'-- Variable identification --',
     1        /2X,'IH => IDBH       IC => IDBOC',
     3        /2X,'IW => IZONEIW    BW => IZONEBW',
     4        /2X,'RW => IZONERW    MI => IZONEM',
     5        /2X,'GS => IZONEG     AD => IZONED',
     7        /2X,'EX => IZONEX',/)
      WRITE(9,310)
310   FORMAT('  No.      X           Y      IH      HP           Q1   ',
     1       '       ALFA     IQ     H0       IC IW BW RW MI GS AD EX',
     2     /,'--------------------------------------------------------',
     3       '------------------------------ ------------------------')

C      MAXICHEM=0
      L=1
1060  READ(8,330) IP,XX(IP),Y(IP),IDBH(IP),HP(IP),Q1(IP),
     1      ALFA(IP),IQ(IP),H0(IP),IDBOC(IP),IZONEIW(IP),IZONEBW(IP),
     2      IZONERW(IP),IZONEM(IP),IZONEG(IP),IZONED(IP),IZONEX(IP)
330   FORMAT(I5,2F10.0,I3,F7.0,F7.0,F7.0,I3,F7.0,8I3)
      DIFF=IP+1-L
      IF (IP.LT.L)  THEN
         WRITE(9,2020) IP
         WRITE(*,2020) IP
2020     FORMAT('*** Error: Node',I5,' is out of range')
	   STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF
      IF (IP.LE.L) GOTO 1080
      DX=(XX(IP)-XX(L-1))/DIFF
      DY=(Y(IP)-Y(L-1))/DIFF
C
C-----------------------------------------Generate missing nodes
C
1075  XX(L)=XX(L-1)+DX
      Y(L)=Y(L-1)+DY
      IDBH(L)=IDBH(L-1)
      HP(L)=HP(L-1)
      Q1(L)=Q1(L-1)
      ALFA(L)=ALFA(L-1)
      IQ(L)=IQ(L-1)
      H0(L)=H0(L-1)
      IDBOC(L)=IDBOC(L-1)
      IZONEIW(L)=IZONEIW(L-1)
      IZONEBW(L)=IZONEBW(L-1)
      IZONERW(L)=IZONERW(L-1)
      IZONEM(L)=IZONEM(L-1)
      IZONEG(L)=IZONEG(L-1)
      IZONED(L)=IZONED(L-1)
      IZONEX(L)=IZONEX(L-1)
C
C---------------------------------------------Get default values
C
1080  IF(IDBH(L).EQ.0)    IDBH(L)=IDBHDF
      IF(HP(L).EQ.0D0)    HP(L)=HPDF
      IF(Q1(L).EQ.0D0)    Q1(L)=Q1DF
      IF(ALFA(L).EQ.0D0)  ALFA(L)=ALFADF
      IF(IQ(L).EQ.0D0)    IQ(L)=IQDF
      IF(H0(L).EQ.0D0)    H0(L)=H0DF
      IF(IDBOC(L).EQ.0)   IDBOC(L)=IDBOCDF
      IF(IZONEIW(L).EQ.0) IZONEIW(L)=IIWDF
      IF(IZONEBW(L).EQ.0) IZONEBW(L)=IBWDF
      IF(IZONERW(L).EQ.0) IZONERW(L)=IRWDF
      IF(IZONEM(L).EQ.0)  IZONEM(L)=IMIDF
      IF(IZONEG(L).EQ.0)  IZONEG(L)=IGSDF
      IF(IZONED(L).EQ.0)  IZONED(L)=IADDF
      IF(IZONEX(L).EQ.0)  IZONEX(L)=IEXDF

      WRITE(9,340) L,XX(L),Y(L),IDBH(L),HP(L),Q1(L),
     1            ALFA(L),IQ(L),H0(L),IDBOC(L),IZONEIW(L),IZONEBW(L),
     2            IZONERW(L),IZONEM(L),IZONEG(L),IZONED(L),IZONEX(L)
340   FORMAT(I5,2E12.5,I3,3(E12.5,1X),I3,E12.5,1X,8I3)
C
C-------------------------------------Check errors
C
      NERROR=0
      IF (IDBH(L).LT.0 .OR. IDBH(L).GT.4) THEN
        WRITE(9,2054) L
        WRITE(*,2054) L
2054    FORMAT('*** Error: Flow boundary code is out of limitations ', 
     1                                          'in element',I5)
        NERROR=NERROR+1
      END IF
      IF (IDBOC(L).LT.0 .OR. IDBOC(L).GT.4) THEN
        WRITE(9,2056) L
        WRITE(*,2056) L
2056    FORMAT('*** Error: Solute boundary code is out of limitations',          
     1                                         ' in element',I5)
        NERROR=NERROR+1
      END IF

      if(idboc(l).eq.4.and.q1(l).gt.0) then
        WRITE(9,2057) L
        WRITE(*,2057) L
2057    FORMAT('*** Error: if Solute boundary code is 4, we need',          
     1        ' the negative value for inflow',I5)
        NERROR=NERROR+1
      END IF



      IF(NERROR.GT.0) THEN
	  STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      END IF
C     
C      IF(ICHEM(L) .GT. MAXICHEM)  MAXICHEM=ICHEM(L)      
C-----------------------------------------      
      L=L+1
      IF (IP-L) 1090,1080,1075
1090  IF (L.LE.NNOD) GOTO 1060
C
C      IF(MAXICHEM .NE. NCHEM)  THEN
C         WRITE(9,2059) 
C         WRITE(*,2059) 
C2059     FORMAT(' Error: There are something wrong with chemical',
C     1    ' system code',/'    or number of chemical system zones')
c	   STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
C      END IF
C
      DO 342 I=1,NNOD
        HTEM(I)=H0(I)
342   CONTINUE
C
C--------------Read two neighbour nodes of each free  drainage boundary node
C
      NFREE=0                ! Count number of free drainage nodes
      DO 810 I=1,NNOD
        IF(IDBH(I) .EQ. 4)  NFREE = NFREE+1
810   CONTINUE

      IF(NFREE.EQ.0)  GO TO 799

      IF(NFREE.GT.50) THEN 
        WRITE(9,811) NFREE
        WRITE(*,811) NFREE
811     FORMAT(/2X,'*** Error: Upper limitation of arrays relating to',
     1   ' free drainage nodes',/3x,' should be greater than____',I5) 
      END IF
      
      READ(8,*)
      WRITE(9,821)
821   FORMAT(/1X,'Two neighbour nodes of each free drainage node:',
     1       /1X,'*****************************---**************',
     2      //2X,'   NODF  NODF1  NODF2')
      DO 830 I=1,NFREE
         READ(8,'(3I5)') NODF, NODF1, NODF2
         WRITE(9,837)    NODF, NODF1, NODF2
837      FORMAT(2X,3I7)
         NODFE(I)= NODF     ! Pointer of free drainage node
C
C------Calculate free drainage WIDTH of each free drainage node
C
         IF(NODF1.EQ.0)   THEN
            WIDTH1=0.0
            GO TO 791
         END IF
         WIDTH1= (XX(NODF1)-XX(NODF))**2

	  if(width1 .lt. 0.0d0) write(6,*) 'ELE_CONSTANT: width1= ',width1    !jdm 23/3/99

         WIDTH1= 0.5*SQRT(WIDTH1)
791      CONTINUE
         IF(NODF2.EQ.0)   THEN
            WIDTH2=0.0
            GO TO 792
         END IF
         WIDTH2= (XX(NODF2)-XX(NODF))**2

	  if(width2.lt.0.0d0) write(6,*) 'ELE_CONSTANT: width2= ',width2    !jdm 23/3/99

         WIDTH2= 0.5*SQRT(WIDTH2)
792      CONTINUE
         WIDTH(I)= WIDTH1 + WIDTH2
830   CONTINUE       

799   CONTINUE       
C
C-----------------------------------Read data related with convergence criteria
C
      READ(8,*)
      WRITE(9,350)
350   FORMAT(/1X,'Data for convergence criteria',
     1       /1X,'-----------------------------')
      READ(8,360)  MAXITPFL,TOLFL,MAXITPTR,TOLTR,MAXITPCH,TOLCH,
     1             MAXITPAD,TOLAD
360   FORMAT(I5,E10.3,I5,E10.3,I5,E10.3,I5,E10.3)
      WRITE(9,370) MAXITPFL,TOLFL,MAXITPTR,TOLTR,MAXITPCH,TOLCH,
     1             MAXITPAD,TOLAD
370   FORMAT(2X,'Maximum iterations for solving flow ========>',I5,
     1           7x,'(MAXITPFL)',
     1      /2X,'Relative tolerance for solving flow ========>',E10.3,
     2           2x,'(TOLFL)',
     2      /2X,'Maximum iterations for solving transport ===>',I5,
     3           7x,'(MAXITPTR)',
     3      /2X,'Relative tolerance for solving transport ===>',E10.3,
     4           2x,'(TOLTR)',
     4      /2X,'Maximum iterations for the chemical system =>',I5,
     5           7x,'(MAXITPCH)',
     5      /2X,'Relative tolerance for the chemical system =>',E10.3,
     6           2x,'(TOLCH)',
     6      /2X,'Maximum iterations for solving adsorption ==>',I5,
     7           7x,'(MAXITPAD)',
     7      /2X,'Relative tolerance for solving adsorption ==>',E10.3,
     8           2x,'(TOLAD)')        
C
C------------------------------------Read data related to jacobian matrix 
C
      READ(8,*)
      WRITE(9,361)
361   FORMAT(/1X,'Data to Jacobian matrix',
     1       /1X,'-----------------------')
      READ(8,363)  ISWITCH, ITEMP, NJACOB
363   FORMAT(3I5)
      WRITE(9,372) ISWITCH, ITEMP, NJACOB
372   FORMAT(2X,'Base switch option (0=no, 1=yes) ===========>',I5,7x,
     1          '(ISWITCH)',
     1      /2X,'Number thermal options =====================>',I5,7x,
     1          '(ITEMP)',
     1      /2X,'Number of iterations to update Jacobian ====>',I5,7x,
     1          '(NJACOB)')
C
C------------------------------------Read data related to writing control 
C
      READ(8,*)
      WRITE(9,380)
380   FORMAT(/1X,'Data to writing control variables',
     1       /1X,'---------------------------------')
      READ(8,'(10I5)') NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,
     1                INDMAT,NVOL,NWTV  !RJ M02/04/97
      WRITE(9,390)    NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,
     1                INDMAT,NVOL,NWTV  !RJ M02/04/97
390   FORMAT(2X,'Space writing frequency =============>',I5,15x,'(NWXY)',
     1    /2X,'Dimensionality ======================>',I5,15x,'(NWDIM)',
     2    /2X,'Time writing frequency ==============>',I5,15x,'(NWTI)',
     3    /2X,'Total # of nodes for writing ========>',I5,15x,'(NWNOD)',
     4    /2X,'Total # of components for writing ===>',I5,15x,'(NWCOM)',
     5    /2X,'Total # of minerals for writing =====>',I5,15x,'(NWMIN)',
     5    /2X,'Aquifer material zone number for ',
     5    /2X,'which time evolution of water flow',
     5    /2X,'will be printed =====================>',I5,15x,'(INDMAT)',     !RJ M02/04/97
     6    /2X,'Total # of nodes for which time', 
     6    /2X,'evolution of water flow will be ',
     6    /2X,'printed =============================>',I5,15x,'(NVOL)',       !RJ M02/04/97
     7    /2X,'Writing frecuency in time (NVOL) ====>',I5,15x,'(NWTV)')       !RJ M02/04/97

      NWTS=NT/NWXY
      NWTS=NWTS+1
C      IF(NWXY.NE.1) NWTS=NWTS+1
      NWTT=NT/NWTI

      IF((INDMAT .NE. 0 .OR. NVOL .NE. 0) .AND. NWTV .EQ. 0) THEN      !RJ M19/11/97
         WRITE(9,2061) NWTV                    !RJ M19/11/97
         WRITE(*,2061) NWTV                          !RJ M19/11/97 
2061     FORMAT('*** Error: NWTV cannot be zero if NVOL or INDMAT are',
     1          'equal to 0. NWTV = ',I5)      !RJ M19/11/97
	   STOP 'CORE-LE-2D stop. Abnormal exit: READTRA'
      ENDIF                                    !RJ M19/11/97

      IF (INDMAT .NE. 0) THEN
        WRITE(71,*)
        WRITE(71,*) '#--------------------------------------------',
     1              '---------#'
        WRITE(71,2062) INDMAT
        WRITE(71,*) '#--------------------------------------------',
     2              '---------#'
      ENDIF

	IF (NVOL .NE. 0) THEN
        WRITE(71,*)
        WRITE(71,*) '#----- ---------------------------------------#'
        WRITE(71,*) '# Water volume vs. time (dm^3) in given nodes #'
        WRITE(71,*) '#---------------------------------------------#'
      ENDIF

2062  FORMAT(' # Water volume vs. time (dm^3) in Material zone ',I5,
     1       ' #')

      IF(NWTV.NE.0) NWTTV=NT/NWTV           !RJ M02/04/97


C      NWTT=NWTT+1
C      IF(NWTI.NE.1) NWTT=NWTT+1
C---------------------------------------------------------------
      IF(NWNOD.NE.0)THEN
      READ(8,*)
      READ(8,'(<nwnod>(I5))') (IWNOD(I),I=1,NWNOD)
      WRITE(9,400) (IWNOD(I),I=1,NWNOD)
400   FORMAT(/2X,'Node numbers for writing in time: ',10x,<nwnod>(I5))
      ENDIF
C
C---------------------------------------------------------------
C
      IF(NVOL .NE. 0) THEN                                            !RJ M02/04/97
        READ(8,*)                                                     !RJ M02/04/97
        READ(8,'(<nvol>(I5))') (INVOL(I),I=1,NVOL)                    !RJ M02/04/97
        WRITE(9,401) (INVOL(I),I=1,NVOL)                              !RJ M02/04/97
401     FORMAT(/2X,'Node numbers for writing in time (nvol): ',
     1         <nvol>(I5))                                            !RJ M02/04/97
      ENDIF                                                           !RJ M02/04/97
C
C---------------------------------------------------------------
C
      IF(NWCOM.NE.0)THEN
        READ(8,*)
        READ(8,'(<nwcom>(I5))') (IWCOM(I),I=1,NWCOM)
        WRITE(9,410) (IWCOM(I),I=1,NWCOM)
410     FORMAT(/2X,'Components for writing: ',13x,<nwcom>(I5))
      ENDIF
C
C---------------------------------------------------------------
C
      IF(NWMIN.NE.0)  THEN
         READ(8,*)
         READ(8,'(<nwmin>(I5))') (IWMIN(I),I=1,NWMIN)
         WRITE(9,420) (IWMIN(I),I=1,NWMIN)
420      FORMAT(/2X,'Minerals for writing: ',15x,<nwmin>(I5))
      ENDIF
C-------------------------------------------------------------For mesh plot
cc      WRITE(43,450)
cc450   FORMAT('_SPX.DAT'//////)
cc      NECON=NNOD+NELE-1
cc      WRITE(43,460) NNOD,NELE,NWNOD,NECON
cc460   FORMAT(3I5,'    0',I5/'     0.000')
cc      DO 462 IP=1,NNOD 
cc         WRITE(43,470) IP,XX(IP),Y(IP),IDBOC(IP)
cc470      FORMAT(I5,2F10.1,I2,' 0         0         0')
cc462   CONTINUE
ccC
cc      DO 472 NUM=1,NELE 
cc         WRITE(43,18) NUM,(NODE(NUM,I),I=1,3),NODE(NUM,3),MAT(NUM),
cc     1                             MAT(NUM),MAT(NUM),MAT(NUM) 
cc18       FORMAT(9I4)
cc472   CONTINUE
C-----------------------------------------------------Thickness of aquifer
c                 !rj m09/04/97
c      DO IP=1,NNOD                              ! for CIEMAT
c         XX(IP)= XX(IP)/10.0                    ! to dm
c         Y(IP) = Y(IP)/10.0
c      END DO                  !rj m09/04/97

      DO 700 L=1,NELE
         THICKK(L)=THICK(L)
700   CONTINUE
C      IF (IODIM.EQ.2 .AND. IOTPA.EQ.2) THEN
C         DO 720 L=1,NELE
C            THICKK(L)=1.0
C720      CONTINUE
C      ENDIF
C
C-------------------------------Calculate circle thickness for radial flow
C
      IF (IODIM.EQ.3) THEN
         DO 740 L=1,NELE
            I=NODE(L,1)
            J=NODE(L,2)
            K=NODE(L,3)
            AVERXX= (XX(I)+XX(J)+XX(K))/3.0
            THICKK(L)=2.0*3.141593*AVERXX
740      CONTINUE
      ENDIF

      RETURN
      END


      SUBROUTINE ELE_CONSTANT(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NBAND,
     1           NMA,THICK,POR,NODE,MAT,XX,Y,BC,AREA,IERR)
c *****************************************************************************
c     SUBROUTINE ELE_CONSTANT: This subroutine Search for width of band and calculate 
c     geometric data of the elements
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : MAXP
c                  : MAXE
c                  : MAXB
c                  : MAXQM
c                  : NNOD
c                  : NELE
c                  : NBAND
c                  : NMA
c                  : THICK
c                  : POR
c                  : NODE
c                  : MAT
c                  : XX
c                  : Y
c                  : BC
c                  : AREA
c                  : IERR
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
	IMPLICIT INTEGER(I-N)
      DIMENSION  POR(MAXQM),THICK(MAXE),NODE(MAXE,3),MAT(MAXE),
     1           XX(MAXP),Y(MAXP),AREA(MAXE),BC(MAXE,6)
      NBAND=0
      DO 200 L=1,NELE
         I=NODE(L,1)          
         J=NODE(L,2)
         K=NODE(L,3)
C
C-------------------------------------------------Search for width of band
C
         IJ=ABS(I-J)
         JK=ABS(J-K)
         KI=ABS(K-I)
         MAXBAND=MAX(IJ,JK,KI)
         IF(MAXBAND.GT.NBAND) NBAND=MAXBAND
200   CONTINUE
      NBANDS=NBAND+1                   !Seminand
      NBANDT=2*NBAND+1                 !Band
C
C-------------------------Check upper limitation of array related to NBANDT
C
      IF(MAXB.LT.NBANDT) THEN
          WRITE(9,10) NBANDT
          WRITE(*,10) NBANDT
10        FORMAT(/1X,'*** Error: MAXB (parameter of adjustable array)',
     1           /1X,'  should be greater than ',I3/)
	   STOP 'CORE-LE-2D stop. Abnormal exit: ELE_CONSTANT'
      ENDIF
C
C-------------------------------------------------------------------------
C
      IERR=0
      DO 220 L=1,NELE
C
C------------------------------------------- Calculate the area of element
C
         I=NODE(L,1)          
         J=NODE(L,2)
         K=NODE(L,3)
         AREA(L)=0.5*(XX(I)*Y(J)-XX(J)*Y(I)
     1               +XX(K)*Y(I)-XX(I)*Y(K)
     2               +XX(J)*Y(K)-XX(K)*Y(J))
         IF(AREA(L) .LE. 0.D0) THEN 
                        IERR=IERR+1
         ENDIF
C
C-------------------Calculate spatial derivative of interpolation function
C
         BC(L,1)=0.5*(Y(J)-Y(K))/AREA(L)      
         BC(L,2)=0.5*(Y(K)-Y(I))/AREA(L)
         BC(L,3)=0.5*(Y(I)-Y(J))/AREA(L)
         BC(L,4)=0.5*(XX(K)-XX(J))/AREA(L)
         BC(L,5)=0.5*(XX(I)-XX(K))/AREA(L)
         BC(L,6)=0.5*(XX(J)-XX(I))/AREA(L)
220   CONTINUE
C
C--------------------------------------------------------------Check errors
C
      IF(IERR.GT.0)  THEN
          WRITE(9,60) IERR
          WRITE(*,60) IERR
60        FORMAT(/2X,'*** Error: There are',I3,1X,'elements that have ' 
     1        ,'Negative area',/4x,'Please check the number of '
     2        ,'elements or node coordinates'/)
	   STOP 'CORE-LE-2D stop. Abnormal exit: ELE_CONSTANT'
      ENDIF   
C
C---------------------------------Write band width and the area of element
C
      WRITE(9,20)
20    FORMAT(//13X,'******* Writing of intermediate Results ********')     
      WRITE(9,30) NBANDS,NBANDT
30    FORMAT(/2X,'Semiband=',I4,6x,'Band=',I4) 
      WRITE(9,40)
40    FORMAT(/26X,'Area of Elements'/
     1         26X,'-----------------')
      WRITE(9,50) (AREA(I),I=1,NELE)
50    FORMAT(2X,5E12.3)

      RETURN
      END


      SUBROUTINE  UPDATE_BOUNDH(MAXP,MAXE,NNOD,NELE,RECH,HP,Q1,
     1                                       RECHV,IRECH,HPV,Q1V,IQ)       
c *****************************************************************************
c     SUBROUTINE UPDATE_BOUNDH: This subroutine update boundary and recharge 
c     conditions when they vary in time period****
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : MAXP
c                  : MAXE
c                  : NNOD
c                  : NELE
c                  : RECH
c                  : HP
c                  : Q1
c                  : RECHV
c                  : IRECH
c                  : HPV
c                  : Q1V
c                  : IQ
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
      DIMENSION  RECH(MAXE),HP(MAXP),Q1(MAXP),RECHV(MAXE),       
     1                IRECH(MAXE),HPV(MAXP),Q1V(MAXP),IQ(MAXP)   
C
C------------Storage the basis boundary and recharge vectors for permanent use
C
      IF(ITIME.EQ.1) THEN
         DO 20 I=1,NNOD
            HPV(I)=HP(I)
		  Q1V(I)=Q1(I)                         ! For point recharge
20       CONTINUE
         DO 40 L=1,NELE
            RECHV(L)=RECH(L)                     ! For area recharge
40       CONTINUE
      END IF
C
C-------------Update boundary and point and area recharge at each time period 
C
      DO 60 I=1,NNOD
         IQF=IQ(I)
         IF(IQF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 93
         END IF
         WEIGHT=BOUNDFH(IQF,ITIME)
93       HP(I)=HPV(I)*WEIGHT
         Q1(I)=Q1V(I)*WEIGHT                    ! For point recharge
60    CONTINUE
      DO 80 L=1,NELE
         IRECHF=IRECH(L)                       
         IF(IRECHF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 95
         END IF
         WEIGHT=BOUNDFH(IRECHF,ITIME)
95       RECH(L)=RECHV(L)*WEIGHT                ! For area recharge
80    CONTINUE

      RETURN
      END


      SUBROUTINE  UPDATE_BOUNDC       
c *****************************************************************************
c     SUBROUTINE UPDATE_BOUNDC: This subroutine updates boundary and recharge 
c     concentrations when they vary in time period
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
      COMMON/BOUNDVC/BOUNDFC(30,600),NBOUNDFC !vari. trans.  bound
      COMMON/BOUNDVC1/ ubv(mbound,mpri),iub(mbound,mpri), !vari. solute bound.
     1                 urv(mrech,mpri), iur(mrech,mpri)
C
C------------Storgae the basis boundary and recharge conce. for permanent use
C
      IF(ITIME.EQ.1) THEN
         DO 20 I=1,NBWTYPE
         DO 20 J=1,NPRI
           UBV(I,J)=UB(I,J)       ! For boundary point recharge concen.
20       CONTINUE

         DO 40 I=1,NRWTYPE
         DO 40 J=1,NPRI
           URV(I,J)=UR(I,J)       ! For areal recharge concentrations
40       CONTINUE
      END IF 
C
C-------------Update boundary and recharge concentrations at each time period 
C
      DO 60 I=1,NBWTYPE
      DO 60 J=1,NPRI
         IUBF=IUB(I,J)
	   IF(IUBF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 93
         END IF
         WEIGHT=BOUNDFC(IUBF,ITIME)
93       UB(I,J)=UBV(I,J)*WEIGHT  ! For boundary and point recharge concen.
60    CONTINUE

      DO 80 I=1,NRWTYPE
      DO 80 J=1,NPRI
         IURF =IUR(I,J)
         IF(IURF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 95
         END IF
         WEIGHT=BOUNDFC(IURF,ITIME)
95       UR(I,J)=URV(I,J)*WEIGHT    ! For areal recharge concentrations
80    CONTINUE

      RETURN
      END


      SUBROUTINE  UPDATE_BOUNDT(TFLUX,ITFLUX,TP,IDBOT)       
c *****************************************************************************
c     SUBROUTINE UPDATE_BOUNDC: This subroutine updates boundary and recharge 
c     for heat transport when they vary in time period
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : TFLUX
c                  : ITFLUX
c                  : TP
c                  : IDBOT
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'
      INCLUDE 'COMMON.INC'
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
      COMMON/BOUNDVC/BOUNDFC(30,600),NBOUNDFC !vari. trans.  bound
      COMMON/BOUNDVT/ TBOUNDV(MBOUND),ITBOUND(MBOUND), !variable heat boundary
     1                TRPV(MRECH),    ITRP(MRECH),
     2                TFLUXV(MAXP)
      DIMENSION   TFLUX(MAXP),ITFLUX(MAXP),TP(MAXP),IDBOT(MAXP)
C
C------------Storgae the basis boundary and recharge temp. for permanent use
C
      IF(ITIME.EQ.1) THEN
         DO 20 I=1,NBWTYPE
           TBOUNDV(I)=TBOUND(I)  ! For boundary and point recharge tempe.
20       CONTINUE

         DO 40 I=1,NRWTYPE
           TRPV(I)=TRP(I)        ! For areal recharge temperatures
40       CONTINUE

         DO 50 I=1,NNOD
           TFLUXV(I)=TFLUX(I)    ! For heat flux from thermal sources
50       CONTINUE                !   (not associated with water) 

         DO 55 I=1,NNOD
            IF (IDBOT(I).EQ.1 .OR. IDBOT(I).EQ.3)   THEN
               TFLUXV(I)=TP(I)  ! For prescribed T.
            END IF
55       CONTINUE               
      END IF 
C
C-----------------Update boundary and recharge conditions at each time period 
C
      DO 60 I=1,NBWTYPE
         ITBOUNDF=ITBOUND(I)
         IF(ITBOUNDF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 93
         END IF
         WEIGHT=BOUNDFC(ITBOUNDF,ITIME)
93       TBOUND(I)=TBOUNDV(I)*WEIGHT  ! For boundary and point recharge tempe.
60    CONTINUE

      DO 80 I=1,NRWTYPE
         ITRPF=ITRP(I)
         IF(ITRPF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 95
         END IF
         WEIGHT=BOUNDFC(ITRPF,ITIME)
95       TRP(I)=TRPV(I)*WEIGHT     ! For areal recharge temperatures
80    CONTINUE

      DO 90 I=1,NNOD
         ITFLUXF=ITFLUX(I)
         IF(ITFLUXF.EQ.0) THEN
            WEIGHT=1.0
            GO TO 97
         END IF
         WEIGHT=BOUNDFC(ITFLUXF,ITIME)
97       TFLUX(I)=TFLUXV(I)*WEIGHT     ! For heat source
90    CONTINUE

      DO 100 I=1,NNOD
         IF (IDBOT(I).EQ.1 .OR. IDBOT(I).EQ.3)  THEN  
            ITFLUXF=ITFLUX(I)
            IF(ITFLUXF.EQ.0) THEN
               WEIGHT=1.0
               GO TO 107
            END IF
            WEIGHT=BOUNDFC(ITFLUXF,ITIME)
107         TP(I)=TFLUXV(I)*WEIGHT     ! For prescribed temperature
         END IF
100    CONTINUE

      RETURN
      END


      SUBROUTINE AREA_RECHARGE(MAXP,MAXE,NNOD,NELE,
     1                                 NODE,AREA,RECH,Q2)
c *****************************************************************************
c     SUBROUTINE AREA_RECHARGE: 
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : MAXP
c                  : MAXE
c                  : NNOD
c                  : NELE
c                  : NODE
c                  : AREA
c                  : RECH
c                  : Q2
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION NODE(MAXE,3),AREA(MAXE),RECH(MAXE),Q2(MAXP)
C
C----------------------------------------Distribute area recharge to nodes
C
      DO 200 I=1,NNOD
            Q2(I)=0.0
200   CONTINUE
      DO 220 L=1,NELE
         DO 230 L1=1,3
            I=NODE(L,L1)
            Q2(I)=Q2(I)+AREA(L)*RECH(L)/3.0
230      CONTINUE
220   CONTINUE

      RETURN
      END


      SUBROUTINE FLOW_SAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,NBAND,         
     1           NMA,PK1,PK2,ANGLE,SS,THICK,NODE,MAT,BC,AREA,GFLW,PFLW,
     2           GPTFLW,W,IDBH,Q1,Q2,HP,ALFA,BFLW,IT,DT,HTEM,
     3           VOLUM,TIME,H0,H,THICKK,POR,XITA1,IOFLU,IOTPA,XX,Y,
     4           BALUM,volum_exc,PORCIN,BALUM_D,DENSEC,XKD,
     5           IOWRITE,NFILES)                        !RJ M19/11/97
c *****************************************************************************
c     SUBROUTINE FLOW_SAT: 
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
     
      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
     
      COMMON/CONVERGENCE/ MAXITPFL,MAXITPTR,MAXITPCH,MAXITPAD,
     1                    TOLFL,   TOLTR,   TOLCH,   TOLAD        
     
        common/iteration/averitch,averitad,countad,iterfl,itermod,
     +         itertr,iterch,maxitch,iterad,maxitad
     
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
     
      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),SS(MAXQM),
     1           THICK(MAXE),THICKK(MAXE),NODE(MAXE,3),VOLUMIT(MAXP),
     2           MAT(MAXE),AREA(MAXE),VOLUM(MAXP),BC(MAXE,6),XX(MAXP),
     3           GFLW(MAXP,MAXB),PFLW(MAXP),GPTFLW(MAXP,MAXB),
     4           Q1(MAXP),Q2(MAXP),HP(MAXP),IDBH(MAXP),BFLW(MAXP),
     5           ALFA(MAXP),POR(MAXQM),H0(MAXP),HTEM(MAXP),H(MAXP),
     6           NCONT(MAXP),BALUM(MAXP),BALUM_D(MAXP),PORCIN(MAXQM),
     7           DENSEC(MAXQM),W(MAXP,MAXB),volum_exc(maxp)

	INTEGER IOWRITE(NFILES)
C
C----------------------------------------------------------------------------
      ITERFL=0
99    DIFFMAX=0.D0
C---------------------------------Update thickness for unconfined aquifer
      ITERFL=ITERFL+1
      IF (IOTPA.EQ.1) THEN
         DO 10 L=1,NELE
            I=NODE(L,1)          
            J=NODE(L,2)
            K=NODE(L,3)
            THICKK(L)=(HTEM(I)+HTEM(J)+HTEM(K))/3.0 - THICK(L)
10       CONTINUE
      END IF
C----------------------------------------------------------------------------
      IF (IOTPA.EQ.0)     THEN                      ! for confined aquifer
         IF((NBOUNDFH.GT.0 .AND. ISTEP.EQ.1) .OR. IT.EQ.1)  THEN
C--------------------------------Calculate conductance and storage matrice
            CALL  HH_MATRIX(MAXP,MAXE,MAXB,MAXQM,IOTPA,NNOD,NELE,NBAND,        
     1          NMA,PK1,PK2,ANGLE,SS,THICKK,NODE,MAT,BC,AREA,GFLW,PFLW)
C-----------------------------------------------Count boundary conditions
            CALL  HH_BOUND(MAXP,MAXB,NNOD,NBAND,IDBH,
     1                                Q1,Q2,HP,ALFA,GFLW,BFLW)      
         END IF
                          ELSE                      ! for unconfined aquifer
            CALL  HH_MATRIX(MAXP,MAXE,MAXB,MAXQM,IOTPA,NNOD,NELE,NBAND,
     1          NMA,PK1,PK2,ANGLE,SS,THICKK,NODE,MAT,BC,AREA,GFLW,PFLW)
            CALL  HH_BOUND(MAXP,MAXB,NNOD,NBAND,IDBH,
     1                                Q1,Q2,HP,ALFA,GFLW,BFLW)      
      END IF
C---------------------Count storage and initial condition, solve eauation
      CALL  HH_SOLVE(IOFLU,MAXP,MAXTS,MAXB,NNOD,NBAND,IT,DT,
     1          TIME,IDBH,BFLW,H0,H,GFLW,PFLW,GPTFLW,W,XITA1)  
C
      IF (IOTPA .EQ. 0)  GO TO 88    
C-----------------------------Convergence criteria for unconfined aquifer
      DO 20 I=1,NNOD
         DIFF=DABS(H(I)-HTEM(I))
         TOT=(DABS(H(I))+DABS(HTEM(I)))/2.0
         IF (TOT .GE. 1.0D-15) DIFF=DIFF/TOT
         IF (DIFF .GT. DIFFMAX)  DIFFMAX=DIFF
         HTEM(I)=H(I)
20    CONTINUE
      IF(ITERAD.GT.MAXITPAD) THEN
          WRITE(9,500)
          WRITE(*,500)
500       FORMAT(/2X,'*** ERROR (convergence problem): Reduce time ', 
     1     'increment', /2X,'  or adjust convergence criteria',
     2      ' regarding flow iteration')
	   STOP 'CORE-LE-2D stop. Abnormal exit: FLOW_SAT'
      ENDIF
      IF (DIFFMAX. GT. TOLFL)  GO TO 99
C---------------------------------Update thickness for unconfined aquifer
      IF (IOTPA.EQ.1) THEN
         DO 30 L=1,NELE
            I=NODE(L,1)          
            J=NODE(L,2)
            K=NODE(L,3)
            THICKK(L)=(H(I)+H(J)+H(K))/3.0 - THICK(L)
30       CONTINUE
      END IF
C-----------------------------------------Distribute water volume to nodes
88    DO 35 MM=1,NNOD
         VOLUM(MM)=0.D0
         VOLUM_exc(MM)=0.D0
         BALUM(MM)=0.D0                    !RJ M19/11/97
         BALUM_D(MM)=0.D0                                     !RJ M19/11/97
         IF(IT.EQ.1)VOLUMIT(MM)=0.D0                          !RJ M03/04/97
35    CONTINUE
      DO 40 L=1,NELE
         MATL=MAT(L)
         VOLUML=AREA(L)*THICKK(L)*POR(MATL)                    !RJ M19/11/97
         VOLUML_D=AREA(L)*THICKK(L)*(PORCIN(MATL)+
	1              DENSEC(MATL)*XKD)                    !RJ M19/11/97
         VOLUMLdD=AREA(L)*THICKK(L)*PORCIN(MATL) 
         VOLUML_D1=AREA(L)*THICKK(L)
         VOLUMLIT=VOLUML                                      !RJ M19/11/97
         DO 60 L1=1,3
            MM=NODE(L,L1)
            VOLUM(MM)=VOLUM(MM)+VOLUML/3.0 
            VOLUM_exc(MM)=VOLUM_exc(MM)+VOLUMLdd/3.0 
            BALUM(MM)=BALUM(MM)+VOLUML_D/3.0           !RJ M19/11/97
            BALUM_D(MM)=BALUM_D(MM)+VOLUML_D1/3.0               !RJ M19/11/97 
            IF(IT.EQ.1)VOLUMIT(MM)=VOLUMIT(MM)+VOLUMLIT/3.0     !RJ M03/04/97
60       CONTINUE
40    CONTINUE

C-------------------------- RJ M19/11/97 -----------------------------
      IF(INDMAT.NE.0)THEN                    !RJ M19/11/97
       VOLUMTOT=0.D0                                           !RJ M02/04/97
       VOLUMTOTIT=0.D0                                         !RJ M02/04/97
       DO L=1,NELE                                            !RJ M02/04/97
         DO L1=1,3                                            !RJ M02/04/97
            MM=NODE(L,L1)                                     !RJ M02/04/97
            NCONT(MM)=NCONT(MM)+1                             !RJ M02/04/97
            IF (MAT(L).EQ.INDMAT) THEN                        !RJ M03/04/97
             IF(NCONT(MM).EQ.1)VOLUMTOT=VOLUMTOT+VOLUM(MM)    !RJ M02/04/97             
             IF(IT.EQ.1.AND.NCONT(MM).EQ.1) VOLUMTOTIT=
     1        VOLUMTOTIT+VOLUMIT(MM)                          !RJ M03/04/97
            ENDIF                                             !RJ M03/04/97
         ENDDO
       ENDDO
      ENDIF                                                   !RJ M19/11/97     

C--------------------------------------write heads versus space and time
      CALL  HH_WRITE(MAXP,MAXB,NNOD,IT,TIME,H0,H,IOFLU,XX,Y,GFLW,
     1           VOLUM,VOLUMTOT,VOLUMIT,VOLUMTOTIT,NBAND,
     +           iowrite,NFILES)
C
      RETURN
      END


      SUBROUTINE HH_MATRIX(MAXP,MAXE,MAXB,MAXQM,IOTPA,NNOD,NELE,NBAND,          
     1         NMA,PK1,PK2,ANGLE,SS,THICKK,NODE,MAT,BC,AREA,GFLW,PFLW)
c *****************************************************************************
c     SUBROUTINE HH_MATRIX: This subroutine Construct conductance and storage 
c     matrices of flow
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),SS(MAXQM),
     1           THICKK(MAXE),NODE(MAXE,3),MAT(MAXE),AREA(MAXE), 
     2           BC(MAXE,6),GFLW(MAXP,MAXB),PFLW(MAXP)
      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C---------------------------------------------Give initial values of matrice
      DO 210 I=1,NNOD
         PFLW(I)=0D0
      DO 210 J=1,NBANDT
         GFLW(I,J)=0D0
210   CONTINUE
C--------------------------------------------------------------------------
      DO 220 L=1,NELE
         AREATH=AREA(L)*THICKK(L)
         MATL=MAT(L)
         AREAS=AREA(L)*SS(MATL)
         IF(IOTPA.EQ.0) AREAS=AREAS*THICKK(L)
C----------------------------------------------------Tensor of permeability
         ANG=ANGLE(MATL)
         ANG=ANG*3.1415926/180.0
         SINA=SIN(ANG)
         COSA=COS(ANG)
         SIN2=SINA*SINA
         COS2=COSA*COSA
         PKXX=PK1(MATL)*COS2+PK2(MATL)*SIN2
         PKYY=PK1(MATL)*SIN2+PK2(MATL)*COS2
         PKXY=(PK1(MATL)-PK2(MATL))*SINA*COSA
C
         DO 230 L1=1,3
            B1=BC(L,L1)
            LL1=L1+3
            C1=BC(L,LL1)
            MM=NODE(L,L1)
C-------------------------------------------------Constract storage matrix
            PFLW(MM)=PFLW(MM)+AREAS/3.
         DO 230 L2=1,3
            B2=BC(L,L2)
            LL2=L2+3
            C2=BC(L,LL2)
            NN=NODE(L,L2)
            NN1=NBANDS+NN-MM
C---------------------------------------------Construct conductance matrix
            GFLW(MM,NN1)=GFLW(MM,NN1)+AREATH*
     1             (PKXX*B1*B2+ PKXY*(B1*C2+B2*C1) +PKYY*C1*C2)
230      CONTINUE
220   CONTINUE
C
      RETURN
      END


      SUBROUTINE  HH_BOUND(MAXP,MAXB,NNOD,NBAND,IDBH,
     1                     Q1,Q2,HP,ALFA,GFLW,BFLW)
c *****************************************************************************
c     SUBROUTINE HH_BOUND: This subroutine counts flow boundary conditions
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION Q1(MAXP),Q2(MAXP),HP(MAXP),GFLW(MAXP,MAXB),
     1          IDBH(MAXP),BFLW(MAXP),ALFA(MAXP)  
C
      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C
        DO 300 I=1,NNOD
         BFLW(I)=Q2(I)
         IF(IDBH(I).EQ.1) THEN
            DO 310 J=1,NBANDT
               GFLW(I,J)=0D0
310         CONTINUE
            GFLW(I,NBANDS)=1D0+00
            BFLW(I)=HP(I)
         ELSE IF(IDBH(I).EQ.3) THEN
            GFLW(I,NBANDS)=GFLW(I,NBANDS)+ALFA(I) 
            BFLW(I)=BFLW(I)+ALFA(I)*HP(I)
                               ELSE
            BFLW(I)=BFLW(I)+Q1(I)
         ENDIF
300   CONTINUE
C
      RETURN
      END    

      
      SUBROUTINE  HH_SOLVE(IOFLU,MAXP,MAXTS,MAXB,NNOD,NBAND,IT,DT,
     1                 TIME,IDBH,BFLW,H0,H,GFLW,PFLW,GPTFLW,W,XITA1)
c *****************************************************************************
c     SUBROUTINE HH_SOLVE: This subroutine counts storage and initial conditions
c     of flow and solves the flow equation
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION    BFLW(MAXP),H0(MAXP),H(MAXP),IDBH(MAXP),W(MAXP,MAXB),
     1             GFLW(MAXP,MAXB),PFLW(MAXP),GPTFLW(MAXP,MAXB)  
      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C---------------------------Get values from HH_BOUND for coefficient matrix
      DO 180 I=1,NNOD
      DO 180 J=1,NBANDT
         GPTFLW(I,J)=GFLW(I,J)
180   CONTINUE
C------------------ Multiple numerical scheme factor for coefficient matrix
      IF(IOFLU.EQ.1 .AND. XITA1.LT.1.0) THEN
         DO 190 I=1,NNOD
            IF(IDBH(I).NE.1) THEN
               DO 195 J=1,NBANDT
                  GPTFLW(I,J)=XITA1*GPTFLW(I,J)
195            CONTINUE
            ENDIF 
190      CONTINUE
      ENDIF
C------------------------------------Add storage term to coefficient matrix    
      IF(IOFLU.EQ.1) THEN
        DO 200 I=1,NNOD
          IF(IDBH(I).NE.1) THEN
            GPTFLW(I,NBANDS)=GPTFLW(I,NBANDS)+PFLW(I)/DT
          ENDIF 
200     CONTINUE
      ENDIF
C-----------------------------Get values from HH_BOUND for independent term
      DO 205 I=1,NNOD
         H(I)=BFLW(I)
205   CONTINUE
C--------------------------Count numerical scheme for independent term 
      IF(IOFLU.EQ.1 .AND. XITA1.LT.1.0) THEN
         XITA11=(1-XITA1)
         DO 210 I=1,NNOD
            IF(IDBH(I).NE.1) THEN
               DO 215 J=1,NBANDT
                  J1=J+I-NBANDS
                  H(I)=H(I)-XITA11*GFLW(I,J)*H0(J1)
215            CONTINUE
            ENDIF 
210      CONTINUE
      ENDIF
C
C--------------Count initial head for independent term of linear equations
C
      IF(IOFLU.EQ.1) THEN
         DO 220 I=1,NNOD      
            IF(IDBH(I).NE.1) THEN
               H(I)=H(I)+PFLW(I)*H0(I)/DT
            ENDIF
220      CONTINUE
      ENDIF
C-------------------------------------------Solve linear equations of flow
C-----------Directly calculate solution if explicit scheme
C
      IF(IOFLU.EQ.1 .AND. XITA1.EQ.0.0) THEN
         DO 230 I=1,NNOD
            IF(IDBH(I).NE.1) THEN
               H(I)=H(I)*DT/PFLW(I)
            ENDIF
230      CONTINUE
         GO TO 299
      ENDIF
C---------------------------------------------call solver
      CALL SOLVER(GPTFLW,NNOD,NBAND,H,W,MAXP,MAXB)
C
299   RETURN
      END


      SUBROUTINE HH_WRITE(MAXP,MAXB,NNOD,IT,TIME,H0,H,IOFLU,XX,Y,GFLW,
     1                    VOLUM,VOLUMTOT,VOLUMIT,VOLUMTOTIT,NBAND,
     2                    iowrite,NFILES)
c *****************************************************************************
c     SUBROUTINE HH_WRITE: This subroutine writes head versus space and time.
c     It also resets heads for next step calcualtion
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

C      INCLUDE 'PARAMETE.INC'

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)

      DIMENSION H0(MAXP),H(MAXP),XX(MAXP),Y(MAXP)
      DIMENSION VOLUM(MAXP),VOLUMIT(MAXP),NUMERFIL(MAXP),
     1          ALM(MAXP,10),NUMERNO(MAXP,10),GFLW(MAXP,MAXB)

      INTEGER IOWRITE(NFILES)

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     1               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97

c      common/control/iswitch,itemp,njacob,iowrite(nfiles)

C
C---------------------------------Write head vs. space -----------------
C
      IF(IT.EQ.1 .OR. MOD(IT,NWti).EQ.0) THEN    !rj m10/04/97      
        IF (IOWRITE(4) .EQ. 1) THEN
	    WRITE(61,10) TIME
	    WRITE(61,*)

10        FORMAT('# Time ==> ',E12.5)
          IF(NWDIM.EQ.2)  THEN
            WRITE(61,*)  '# Node       X(dm)        Y(dm)        Head'
            WRITE(61,*)  '# -------------------------------------------'
            DO I=1,NNOD
              WRITE(61,20)  I,XX(I),Y(I),H(I)
20            FORMAT(1X,I5,1X,3(E14.6))
            ENDDO
	      WRITE(61,*)
          ELSE
            WRITE(61,*)  '#  Distance(dm)      Head'
            WRITE(61,*)  '# ---------------------------'
            DO I=1,NNOD,2
              WRITE(61,17) XX(I),H(I)
17            FORMAT(E14.6,1X,E14.6)
            ENDDO
	      WRITE(61,*)
          ENDIF
	  ENDIF
      ENDIF

C
C---------------------------------------------------Write heads in time
C
      IF (IOFLU .EQ. 1) THEN
        IF(IT.EQ.1 .OR. MOD(IT,NWTI).EQ.0) THEN
	    IF(IOWRITE(5) .EQ. 1) THEN
            IF(IT.EQ.1) THEN
              WRITE(63,30)  (IWNOD(I),I=1,NWNOD)
	        WRITE(63,*) '#-------------------------------------'
c30            FORMAT('      Time',<NWNOD>('        Head'),
c     2             /,'          ',<NWNOD>('   Node:',I4))
30            FORMAT('#     Time',<NWNOD>('        ',I4))


	        WRITE(63,40) (H0(IWNOD(I)),I=1,NWNOD)
40            FORMAT(' 0.000E+00',<NWNOD>(E14.6))
            ENDIF
            WRITE(63,50) TIME,(H(IWNOD(I)),I=1,NWNOD)
50          FORMAT(E12.6,<NWNOD>(E14.6))
	    ENDIF
        ENDIF
      ENDIF
C
C----------------------------- RJ M19/11/97 -------------------------
C
      IF(NVOL.NE.0)THEN                                       !RJ M03/04/97
        NBANDT=2*NBAND+1                                         !RJ M03/04/97
        NBANDS=NBAND+1                                           !RJ M03/04/97
        IF(IT.EQ.1.OR.MOD(IT,NWTV).EQ.0) THEN                  !RJ M03/04/97
            DO MM=1,NVOL                                         !RJ M03/04/97
               NCONTADOR=0                                       !RJ M03/04/97
               DO MMN=1,NNOD                                     !RJ M03/04/97
                 DO MMB=1,NBANDT                                 !RJ M03/04/97
                   NUMFIL=MMB+MMN-NBANDS                         !RJ M03/04/97
                   IF(INVOL(MM).EQ.NUMFIL)THEN                   !RJ M03/04/97
                     IF(GFLW(MMN,MMB).NE.0.D0)THEN               !RJ M03/04/97
                       NCONTADOR=NCONTADOR+1                     !RJ M03/04/97
                       NUMERNO(NUMFIL,NCONTADOR)=MMN             !RJ M03/04/97
                       NUMERFIL(NUMFIL)=NCONTADOR                !RJ M03/04/97
                       ALM(NUMFIL,NCONTADOR)=GFLW(MMN,MMB)       !RJ M03/04/97
     1                         *(H(MMN)-H(NUMFIL))               !RJ M03/04/97
                     ENDIF                                       !RJ M03/04/97
                   ENDIF                                         !RJ M03/04/97
                 ENDDO                                           !RJ M03/04/97
               ENDDO                                             !RJ M03/04/97
            ENDDO                                                !RJ M03/04/97
C            IF(IT.EQ.1)  THEN                                    !RJ M02/04/97
C               WRITE(75,28) NWTTV,NVOL                           !RJ M02/04/97
C28     FORMAT(13x,'Time evolution of water flow in given nodes (dm^3/d)',  !RJ M02/04/97
C     1                //'NWTTV=',I4,' (Number of steps for writing)',      !RJ M02/04/97
C     2                 /'NVOL=',I4,' (Number of nodes for writing)')       !RJ M02/04/97
c               WRITE(75,33) (INVOL(I),I=1,NVOL)
C               WRITE(75,33) ((invol(i),(NUMERNO(INVOL(I),J)),
C     1             J=1,NUMERFIL(INVOL(I))),i=1,NVOL)                !RJ M02/04/97
C33             FORMAT(/'          ',6('       Nodes')/,             !RJ M02/04/97
C     1                '      Time',12I6)                            !RJ M02/04/97
c34             FORMAT('      Node',6I6)                            !RJ M02/04/97
C               WRITE(75,43) (VOLUMIT(INVOL(I)),I=1,NVOL)           !RJ M02/04/97
C43             FORMAT(' 0.000E+00',10E12.4)                        !RJ M02/04/97
C            END IF                                                  !RJ M03/04/97
C            WRITE(75,53) TIME,((ALM(INVOL(I),J),
C     6              J=1,NUMERFIL(INVOL(I))),i=1,nvol)               !RJ M02/04/97
C53          FORMAT(E10.3,6E12.4)                                    !RJ M02/04/97
        ENDIF                                                      !RJ M02/04/97
C
C---------------------------------------------------Write water volume in time 
C
        IF (IT.EQ.1 .OR. MOD(IT,NWTV).EQ.0) THEN                 !RJ M02/04/97
          IF (IOWRITE(6) .EQ. 1) THEN
            IF(IT.EQ.1) THEN                                     !RJ M02/04/97
c	    WRITE(71,26) NWTTV,NVOL                            !RJ M02/04/97
c6            FORMAT(13x,'Water volume in given nodes (dm^3)',  !RJ M02/04/97
c    1          //'NWTTV=',I4,' (Number of steps for writing)',      !RJ M02/04/97
c    2           /'NVOL=',I4,' (Number of nodes for writing)')       !RJ M02/04/97
              WRITE(71,31) (INVOL(I),I=1,NVOL)                     !RJ M02/04/97
              write(71,*) '# ----------------------------------'
31            FORMAT('#     Time',<nvol>(7x,i5))                  !jdm 4/6/99

c31            FORMAT(/'          ',2('        Node')/,             !RJ M02/04/97
c     1                '      Time',5I12)                            !RJ M02/04/97

              WRITE(71,41) (VOLUMIT(INVOL(I)),I=1,NVOL)            !RJ M02/04/97
41            FORMAT(' 0.000E+00',<nvol>(E12.4))                          !RJ M02/04/97
            ENDIF                                                  !RJ M02/04/97
            WRITE(71,51) TIME,(VOLUM(INVOL(I)),I=1,NVOL)            !RJ M02/04/97
51          FORMAT(E10.3,<nvol>(E12.4))                                    !RJ M02/04/97
	    ENDIF
        ENDIF                                                    !RJ M02/04/97
      ELSEIF (INDMAT.NE.0) THEN                   !RJ M02/04/97
        IF (IT.EQ.1.OR.MOD(IT,NWTV).EQ.0) THEN                   !RJ M02/04/97
          IF (IOWRITE(6) .EQ. 1) THEN
            IF(IT.EQ.1) THEN                                       !RJ M02/04/97
c             WRITE(71,27) NWTTV,INDMAT                            !RJ M02/04/97
c7            FORMAT(13x,'Water volume in material (dm^3)', !RJ M02/04/97
c    1             //'NWTTV=',I4,' (Number of steps for writing)',    !RJ M02/04/97
c    2              /'MAT=',I4,' (Material number for writing)')      !RJ M02/04/97
              WRITE(71,32)                                         !RJ M02/04/97
              write(71,*) '# ----------------------------------'
32            FORMAT(/'      Time','    Material')                 !RJ M02/04/97
              WRITE(71,42) VOLUMTOTIT                              !RJ M02/04/97
42            FORMAT(' 0.000E+00',1x,E16.10)                         !RJ M02/04/97
            ENDIF                                                  !RJ M02/04/97
            WRITE(71,52) TIME,VOLUMTOT                              !RJ M02/04/97
52          FORMAT(E10.3,1x,E16.10)                                   !RJ M02/04/97
          ENDIF
        ENDIF                                                    !RJ M02/04/97
      ENDIF
C
CCC-------------Recover the heads to initial state for next step calculation
C
      DO 240 I=1,NNOD
         H0(I)=H(I)
240   CONTINUE

      RETURN
      END


      SUBROUTINE  FLOW_UNSAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,
     1             NBAND,NMA,PK1,PK2,ANGLE,SS,THICK,NODE,MAT,BC,AREA,
     2             GFLW,PFLW,GPTFLW,W,IDBH,Q1,Q2,HP,ALFA,BFLW,
     3             IT,DT,HTEM,VOLUM,TIME,H0,H,THICKK,POR,XITA1,IOFLU,
     4             IOTPA,XX,Y,PARAUNS,CONDSA,BGRAV,PORSW,PKREL,ITPRL,
     5             BALUM,volum_exc,PORCIN,BALUM_D,DENSEC,PORSW_D,XKD,
     6             IOWRITE,nfiles)   !RJ M07/04/97
c *****************************************************************************
c     SUBROUTINE FLOW_UNSAT: Formulate the unsaturated flow by Newton iteration
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)

      DIMENSION  THICK(MAXE),THICKK(MAXE),NODE(MAXE,3),BFLW(MAXP),
     1     GPTFLW(MAXP,MAXB),POR(MAXQM),H0(MAXP),H(MAXP),Q2(MAXP),
     2     IDBH(MAXP),MAT(MAXE),XX(MAXP),Y(MAXP),HTEM(MAXP),
     3     PORSW(MAXE),PKREL(MAXE),PARAUNS(MAXQM,5),CONDSA(MAXE,6),
     4     BGRAV(MAXE,3),AREA(MAXE),VOLUM(MAXP),HP(MAXP),BC(MAXE,6),
     5     VOLUMIT(MAXP),NCONT(MAXP),BALUM(MAXP),Q1(MAXP),DENSEC(MAXQM),  !RJ M03/04/97
	6	 GFLW(MAXP,MAXB),PFLW(MAXP),ALFA(MAXP),SS(MAXQM),
	7	 PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),W(MAXP,MAXB),
     8        volum_exc(maxp)

      DIMENSION  PARAUNS2(5),PORSWIT(MAXE),PKRELIT(MAXE)         !RJ M03/04/97
      DIMENSION PORSW_D(MAXE),PORCIN(MAXQM),BALUM_D(MAXP)

	INTEGER IOWRITE(NFILES)

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     2               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)    !RJ M02/04/97
      COMMON/CONVERGENCE/ MAXITPFL,MAXITPTR,MAXITPCH,MAXITPAD,
     1                    TOLFL,   TOLTR,   TOLCH,   TOLAD
        common/iteration/averitch,averitad,countad,iterfl,itermod,
     +         itertr,iterch,maxitch,iterad,maxitad
      COMMON/DRAINAGE/ PARANOD(50,5),WIDTH(50),NODFE(50),NFREE
      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound

C        common/control/iswitch,itemp,njacob,iowrite(nfiles)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C---------------Conductance and gravity terms at saturated state (constant)
C----------------- flux at saturated state for free drainage boundary nodes
      IF(IT.EQ.1)     THEN
         CALL  CONDUCT_SAT(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NMA,
     1          THICKK,PK1,PK2,ANGLE,NODE,MAT,BC,AREA,CONDSA,BGRAV)

         IF(NFREE.GT.0)        THEN
            CALL  DRAINAGE_BOUND1(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,
     1              GFLW,PFLW,PK1,PK2,ANGLE,PARAUNS,NODE,MAT,THICKK)
         END IF

      END IF
C---------------------------------------Give initial guess of pressure head
      DO 120 I=1,NNOD
         IF(IDBH(I) .EQ. 1) H0(I)=HP(I)
         H(I)=H0(I)
120   CONTINUE
C---------------------------Execute iteration method to solve unsaturated flow
      FACMAX= 0.5
      ITERFL=0
99    CONTINUE
      DIFFMAX=0.0
      ITERFL=ITERFL+1
C-----------------Solve unsaturated flow by Newton-Rapson iteration method
      CALL  NEWTON_UNSAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,
     1              NBAND,NMA,NODE,MAT,AREA,GFLW,PFLW,GPTFLW,IDBH,Q1,
     2              HP,ALFA,BFLW,IT,DT,HTEM,H0,H,POR,XITA1,IOFLU,SS,
     3             Y,PARAUNS,CONDSA,BGRAV,THICKK,Q2,PKREL,ITERFL,ITPRL)   !RJ M07/04/97
C--------------------------------------------------Solve Jacobian equation
      CALL SOLVER(GPTFLW,NNOD,NBAND,BFLW,W,MAXP,MAXB)
C-----------------------------------------------------Convergence criteria
      DO 140 I=1,NNOD
         DIFF=DABS(BFLW(I))
         TOT=DABS(H(I))
         IF (TOT .GE. 1.0D-15) DIFF=DIFF/TOT
         IF (DIFF .GT. DIFFMAX)  DIFFMAX=DIFF
         H(I)=H(I)+BFLW(I)                     ! update pressure head
140   CONTINUE
C-----------------------------------------------------------------------------
      IF (ITERFL. GE. MAXITPFL)  GO TO 199
      IF (DIFFMAX. GT. TOLFL)  GO TO 99
C--------Determine the water content and relative conductivity in each element
199   CONTINUE
      DO 160 L=1,NELE
         MATL=MAT(L)
         DO 180 IPARA=1,5
            PARAUNS2(IPARA)=PARAUNS(MATL,IPARA)
180      CONTINUE
         I=NODE(L,1)
         J=NODE(L,2)
         K=NODE(L,3)
         HPE=(H(I)+H(J)+H(K))/3.0        !pressure head in element
         IF(IT.EQ.1) THEN                                       !RJ M03/04/97
            HPEIT=(H0(I)+H0(J)+H0(K))/3.0                       !RJ M03/04/97
            IF(HPEIT .LT. -1.0D-10)       THEN                  !RJ M03/04/97
              CALL FUNCTION1_UNSAT(ITPRL,PARAUNS2,HPEIT      
     6                  ,SR,PKRLIT,SWIT)                        !RJ M03/04/97
                                    ELSE                        !RJ M03/04/97
              SWIT=1.0                                          !RJ M03/04/97
              PKRLIT=1.0                                        !RJ M03/04/97
            END IF                                              !RJ M03/04/97
            PORSWIT(L)=POR(MATL)*SWIT                           !RJ M03/04/97
            PKRELIT(L)=PKRLIT                                   !RJ M03/04/97
         ENDIF                                                  !RJ M03/04/97
         IF(HPE .LT. -1.0D-10)       THEN
            CALL  FUNCTION1_UNSAT(ITPRL,PARAUNS2,HPE,SR,PKRL,SW)   !RJ M07/04/97        
                                    ELSE
            SW=1.0
            PKRL=1.0
         END IF
         PORSW(L)=POR(MATL)*SW    ! porosity occupied by water
         PORSW_D(L)=PORCIN(MATL)*SW    ! porosity occupied by water
         PKREL(L)=PKRL              ! relative conductivity
160   CONTINUE
C--------------------------------------------Distribute water volume to nodes
      DO 35 MM=1,NNOD
         VOLUM(MM)=0D0
         VOLUM_exc(mm)=0.d0
         BALUM(MM)=0D0                             !RJ M19/11/97
         BALUM_D(MM)=0D0                             !RJ M19/11/97
         NCONT(MM)=0
         IF(IT.EQ.1)VOLUMIT(MM)=0.D0                          !RJ M03/04/97
35    CONTINUE
      VOLUMTOT=0.D0                                           !RJ M02/04/97
      VOLUMTOTIT=0.D0                                         !RJ M02/04/97
      DO 55 L=1,NELE
         VOLUML=AREA(L)*THICKK(L)*PORSW(L)
         VOLUML_D=AREA(L)*THICKK(L)*(PORSW(L)-POR(MAT(L))
	1            +PORCIN(MAT(L))+XKD*DENSEC(MAT(L)))            !RJ M19/11/97
         VOLUMLdD=AREA(L)*THICKK(L)*(PORSW(L)-POR(MAT(L))
     1            +PORCIN(MAT(L)))
         VOLUML_D1=AREA(L)*THICKK(L)                             !RJ M19/11/97
         IF(IT.EQ.1) VOLUMLIT=AREA(L)*THICKK(L)*PORSWIT(L)    !RJ M03/04/97
         DO 60 L1=1,3
            MM=NODE(L,L1)
            VOLUM(MM)=VOLUM(MM)+VOLUML/3.0
            VOLUM_exc(MM)=VOLUM_exc(MM)+VOLUMLdd/3.0
            BALUM(MM)=BALUM(MM)+VOLUML_D/3.0                    !RJ M19/11/97
            BALUM_D(MM)=BALUM_D(MM)+VOLUML_D1/3.0                    !RJ M19/11/97
         IF(IT.EQ.1) VOLUMIT(MM)=VOLUMIT(MM)+VOLUMLIT/3.0     !RJ M03/04/97
60       CONTINUE
55    CONTINUE
      IF(INDMAT.NE.0)THEN                    !RJ M19/11/97
       DO L=1,NELE                                            !RJ M02/04/97
         DO L1=1,3                                            !RJ M02/04/97
            MM=NODE(L,L1)                                     !RJ M02/04/97
            NCONT(MM)=NCONT(MM)+1                             !RJ M02/04/97
            IF (MAT(L).EQ.INDMAT) THEN                        !RJ M03/04/97
             IF(NCONT(MM).EQ.1)VOLUMTOT=VOLUMTOT+VOLUM(MM)    !RJ M02/04/97             
             IF(IT.EQ.1.AND.NCONT(MM).EQ.1) VOLUMTOTIT=
     1        VOLUMTOTIT+VOLUMIT(MM)                          !RJ M03/04/97
            ENDIF                                             !RJ M03/04/97
         ENDDO
       ENDDO
      ENDIF                                                   !RJ M19/11/97     
C---------------------------------------------Write results and Reset H to H0
      CALL   WRITEFl_UNSAT(MAXP,MAXE,MAXQM,MAXB,NNOD,NELE,
     1               IT,TIME,H0,H,IOFLU,ITERFL,GFLW,PFLW,NODE,
     2               MAT,xx,PARAUNS,Y,POR,ITPRL,VOLUM,VOLUMTOT,
     3               VOLUMIT,VOLUMTOTIT,NBAND,IOWRITE,nfiles)                !RJ M02/04/97

C----------------------------------Add elevation head to pressure head 
      DO 300 I=1,NNOD
         H(I)= H(I) + Y(I)
300   CONTINUE

      RETURN
      END


      SUBROUTINE CONDUCT_SAT(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NMA,
     1        THICKK,PK1,PK2,ANGLE,NODE,MAT,BC,AREA,CONDSA,BGRAV)
c *****************************************************************************
c     SUBROUTINE CONDUCT_SAT: This subroutine constructs the hydraulic 
c     conductance matrix at saturated state
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),NODE(MAXE,3),
     1           MAT(MAXE),AREA(MAXE), BC(MAXE,6),CONDSA(MAXE,6),
     2           BGRAV(MAXE,3),THICKK(MAXE)

      DO 100 L=1,NELE
         MATL=MAT(L)
C-------------------------------------------Tensor of hydraulic conductivity
         ANG=ANGLE(MATL)
         ANG=ANG*3.1415926/180.0
         SINA=SIN(ANG)
         COSA=COS(ANG)
         SIN2=SINA*SINA
         COS2=COSA*COSA
         PKXX=PK1(MATL)*COS2+PK2(MATL)*SIN2
         PKYY=PK1(MATL)*SIN2+PK2(MATL)*COS2
         PKXY=(PK1(MATL)-PK2(MATL))*SINA*COSA
         I=NODE(L,1)
         J=NODE(L,2)
         K=NODE(L,3)
         BI=BC(L,1)
         BJ=BC(L,2)
         BK=BC(L,3)
         CI=BC(L,4)
         CJ=BC(L,5)
         CK=BC(L,6)
C--------------------------------------------------------Conductance matrix
         CONDSA(L,1)=(PKXX*BI*BI +PKXY*2.0*BI*CI +PKYY*CI*CI)
     1                     *THICKK(L)*AREA(L)
         CONDSA(L,2)=(PKXX*BJ*BJ +PKXY*2.0*BJ*CJ +PKYY*CJ*CJ)
     1                     *THICKK(L)*AREA(L)
         CONDSA(L,3)=(PKXX*BK*BK +PKXY*2.0*BK*CK +PKYY*CK*CK)
     1                     *THICKK(L)*AREA(L)
         CONDSA(L,4)=(PKXX*BI*BJ +PKXY*(BI*CJ+BJ*CI) +PKYY*CI*CJ)
     1                     *THICKK(L)*AREA(L)
         CONDSA(L,5)=(PKXX*BJ*BK +PKXY*(BJ*CK+BK*CJ) +PKYY*CJ*CK)
     1                     *THICKK(L)*AREA(L)
         CONDSA(L,6)=(PKXX*BK*BI +PKXY*(BK*CI+BI*CK) +PKYY*CK*CI)      
     1                     *THICKK(L)*AREA(L)

         BGRAV(L,1)= (PKYY*CI +PKXY*BI)*THICKK(L)*AREA(L)
         BGRAV(L,2)= (PKYY*CJ +PKXY*BJ)*THICKK(L)*AREA(L)
         BGRAV(L,3)= (PKYY*CK +PKXY*BK)*THICKK(L)*AREA(L)
100   CONTINUE

      RETURN
      END


      SUBROUTINE  DRAINAGE_BOUND1(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,
     1              GFLW,PFLW,PK1,PK2,ANGLE,PARAUNS,NODE,MAT,THICKK)
c *****************************************************************************
c     SUBROUTINE DRAINAGE_BOUND1: This subroutine calculates water flux at saturated 
c     state for each free drainage boundary node. Calcalte unsaturated parameters in
c     terms of node.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      COMMON/DRAINAGE/ PARANOD(50,5),WIDTH(50),NODFE(50),NFREE
      DIMENSION  PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),NODE(MAXE,3),
     1             MAT(MAXE),PARAUNS(MAXQM,5),GFLW(MAXP,MAXB),
     2             PFLW(MAXP),THICKK(MAXE)
C
C---------------------------Calcalte saturated conductivity in terms of node
      DO 100 I=1,NNOD
         DO 110 J=1,5
            GFLW(I,J)=0.0      ! temporary store PK1,PK2,ANGLE THICKK in node
110      CONTINUE
         PFLW(I)=0.0           ! counter
100   CONTINUE
      DO 120 L=1,NELE
         MATL=MAT(L)
         DO 140 L1=1,3  
            I=NODE(L,L1)
            GFLW(I,1)=GFLW(I,1)+PK1(MATL)
            GFLW(I,2)=GFLW(I,2)+PK2(MATL)
            GFLW(I,3)=GFLW(I,3)+ANGLE(MATL)
            GFLW(I,4)=GFLW(I,4)+THICKK(L)
            PFLW(I)=PFLW(I)+1.0
140      CONTINUE
120   CONTINUE
      DO 160 I=1,NNOD
         GFLW(I,1)=GFLW(I,1)/PFLW(I)
         GFLW(I,2)=GFLW(I,2)/PFLW(I)
         GFLW(I,3)=GFLW(I,3)/PFLW(I)
         GFLW(I,4)=GFLW(I,4)/PFLW(I)
160   CONTINUE
C----------- Calculate water flux at saturated state for each drainage node
      DO 170 I=1,NFREE
         NODF=NODFE(I)
         PK1NOD= GFLW(NODF,1)
         PK2NOD= GFLW(NODF,2)
         ANGNOD= GFLW(NODF,3)
         THICKNOD= GFLW(NODF,4)
         ANGNOD=ANGNOD*3.1415926/180.0
         SINA=SIN(ANGNOD)
         COSA=COS(ANGNOD)
         SIN2=SINA*SINA
         COS2=COSA*COSA
         PKXX=PK1NOD*COS2+PK2NOD*SIN2
         PKYY=PK1NOD*SIN2+PK2NOD*COS2
         PKXY=(PK1NOD-PK2NOD)*SINA*COSA
C
         WIDTH(I)= WIDTH(I)*THICKNOD*PKYY    ! Water flux in node
170   CONTINUE
C--------------------------Calcalte unsaturated parameters in terms of node
      DO 200 I=1,NNOD
         DO 210 J=1,5
            GFLW(I,J)=0.0    ! Temporary store unsaturated parameters in node
210      CONTINUE
         PFLW(I)=0.0         ! counter
200   CONTINUE
      DO 220 L=1,NELE
         MATL=MAT(L)
          DO 240 L1=1,3  
            I=NODE(L,L1)
            DO 250 J=1,5
               GFLW(I,J)=GFLW(I,J)+PARAUNS(MATL,J)
250         CONTINUE
            PFLW(I)=PFLW(I)+1.0
240       CONTINUE
220   CONTINUE
      DO 260 I=1,NNOD
         DO 270 J=1,5
            GFLW(I,J)=GFLW(I,J)/PFLW(I)
270      CONTINUE
260   CONTINUE

      DO 280 I=1,NFREE
         NODF=NODFE(I)
      DO 280 J=1,5
         PARANOD(I,J)=GFLW(NODF,J)
280   CONTINUE

      RETURN
      END


      SUBROUTINE  FUNCTION1_UNSAT(ITPRL,PARAUNS2,HPE,SR,PKR,SW)   !RJ M07/04/97        
c *****************************************************************************
c     SUBROUTINE FUNCTION1_UNSAT: This subroutine calculates Retention curve and
c     relative conductivity
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER(I-N)
      DIMENSION  PARAUNS2(5)
C
C------------------------------------------------------------Assign constants
C
      Sr=PARAUNS2(1)           ! residual saturation index
      Ss=PARAUNS2(2)           ! residual saturation index
      cm=PARAUNS2(3)           ! constant m
      cn=1.0/(1.0-cm)           ! constant n
      a=PARAUNS2(4)            ! constant alpha   (Positive)
      Pc=DABS(HPE)             ! absolute value of pressure head
C
C----------------------------------------------------Saturation degree (index)
C
      DUM1=1.0+(a*Pc)**cn
      Sw=Sr+(Ss-Sr)*DUM1**(-cm)
      IF(Sw .GT. 0.999)             THEN    !!!!
         Sw=1.0
         PKr=1.0
         GO TO 99
      END IF
      Se=(Sw-Sr)/(Ss-Sr)
C
C--------------------------------------------------------Relative conductivity
C
      if(itprl.eq.1)then                        !rj M06/03/97
        DUM2=1.0 - (1- Se**(1.0/cm))**cm

	  if(Se .lt. 0.0d0) write(6,*) 'FUNCTION1_UNSAT: Se= ',Se    !jdm 23/3/99

        PKr=DSQRT(Se)*DUM2*DUM2
      else if(itprl.eq.2) then                  !rj M06/03/97
        Pkr=Se**3.0                             !rj M06/03/97
      endif                                     !rj M06/03/97

99    CONTINUE
      RETURN
      END


      SUBROUTINE FUNCTION2_UNSAT(ITPRL,PARAUNS2,HPE,SR,PKR,SW,
     1                                            DSW,DSW2,DPKR)         !rj M06/03/97
c *****************************************************************************
c     SUBROUTINE FUNCTION2_UNSAT: This subroutine calculates retention curve and
c     relative conductivity. Calculate derivatives.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER(I-N)
      DIMENSION  PARAUNS2(5)
C
C------------------------------------------------------------Assign constants
C
      Sr=PARAUNS2(1)           ! residual saturation index
      Ss=PARAUNS2(2)           ! residual saturation index
      cm=PARAUNS2(3)           ! constant m
      cn=1.0/(1.0-cm)           ! constant n
      a=PARAUNS2(4)            ! constant alpha   (Positive)
      Pc=DABS(HPE)             ! absolute value of pressure head
C
C----------------------------------------------------Saturation degree (index)
C
      DUM1=1.0+(a*Pc)**cn
      Sw=Sr+(Ss-Sr)*DUM1**(-cm)
      IF(Sw .GT. 0.999)             THEN    !!!!
         Sw=1.0
         PKr=1.0
         DSw=0.0 
         DSw2=0.0
         DPKr=0.0
         GO TO 99
      END IF
      Se=(Sw-Sr)/(Ss-Sr)
C
C--------------------------------------------------------Relative conductivity
C
      if(itprl.eq.1) then                       !rj M06/03/97
        DUM2=1.0 - (1- Se**(1.0/cm))**cm

	  if(Se .lt. 0.0d0) write(6,*) 'FUNCTION2_UNSAT: Se= ',Se    !jdm 23/3/99

        PKr=DSQRT(Se)*DUM2*DUM2
      else if(itprl.eq.2) then                  !rj M06/03/97
        Pkr=Se**3.0                             !rj M06/03/97
      endif                                     !rj M06/03/97
C
C----------------Derivative of saturation degree with respect to pressure head
C
      an=cn*(a**cn)
	sran= (Ss-Sr) *(cm*an)
      DSw=Sran *(Pc**(cn-1.0)) *(DUM1**(-cm-1.0))                 !First order
      DSw2=DSw *((cm+1.0)*an *(Pc**(cn-1))/DUM1-(cn-1.0)/Pc)      !Second order
C
C--------Derivative of relative conductivity with respect to saturation degree
C
      if(itprl.eq.1) then                       !rj M06/03/97
        cm2=0.5 + (1.0-cm)/cm
        Se1=Se**cm2
        Se2=(1.0-Se**(1.0/cm))**(cm-1.0)
        DPKrSw=(1.0/(Ss-Sr)) *(0.5*PKr/Se + 2.0*Se1*Se2*DUM2)
      else if(itprl.eq.2) then                  !rj M06/03/97
        DPKrSw=(1.0/(Ss-Sr))*3.0*Se**2.0        !rj M06/03/97
      endif                                     !rj M06/03/97
C
C------------Derivative of relative conductivity with respect to pressure head
C
      DPKr=DPKrSw * DSw

99    CONTINUE
      RETURN
      END


      SUBROUTINE  NEWTON_UNSAT(MAXP,MAXE,MAXB,MAXQM,MAXTS,NNOD,NELE,
     1              NBAND,NMA,NODE,MAT,AREA,GFLW,PFLW,GPTFLW,IDBH,Q1,
     2              HP,ALFA,BFLW,IT,DT,HTEM,H0,H,POR,XITA1,IOFLU,SS,
     3             Y,PARAUNS,CONDSA,BGRAV,THICKK,Q2,PKREL,ITERFL,ITPRL) !rj M06/03/97
c *****************************************************************************
c     SUBROUTINE NEWTON_UNSAT: This subroutine constructs the Jacobian matrix and 
c     independent term for unsaturated flow
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION  NODE(MAXE,3),MAT(MAXE),AREA(MAXE),GFLW(MAXP,MAXB),
     1           PFLW(MAXP),GPTFLW(MAXP,MAXB),Q1(MAXP),HP(MAXP),
     2           IDBH(MAXP),BFLW(MAXP),ALFA(MAXP),POR(MAXQM),       
     3           H0(MAXP),HTEM(MAXP),H(MAXP),Y(MAXP),
     4           PARAUNS(MAXQM,5),CONDSA(MAXE,6),BGRAV(MAXE,3),
     5           SS(MAXQM),THICKK(MAXE),Q2(MAXP),PKREL(MAXE)
      DIMENSION  PARAUNS2(5)
      COMMON/DRAINAGE/ PARANOD(50,5),WIDTH(50),NODFE(50),NFREE
     
      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C-----------Calculate pressure head according to mixture time discretization
      DO 100 I=1,NNOD
         HTEM(I)=(1-XITA1)*H0(I) + XITA1*H(I)
100   CONTINUE
C------------------------------------------Recovery matrice to initial state
      DO 110 I=1,NNOD
         PFLW(I)=0.0
         BFLW(I)=0.0
        DO 110 J=1,NBANDT
         GFLW(I,J)=0.0
         GPTFLW(I,J)=0.0
110   CONTINUE
C--------------------------Loop in elements for constructing jacobian matrix
      DO 120 L=1,NELE
         MATL=MAT(L)
C-----Determine relative conductivity, saturation and their derivatives
         DO 140 IPARA=1,5
            PARAUNS2(IPARA)=PARAUNS(MATL,IPARA)
140      CONTINUE
         I=NODE(L,1)
         J=NODE(L,2)
         K=NODE(L,3)
         HPE=(HTEM(I)+HTEM(J)+HTEM(K))/3.0   !pressure head in element
         IF(HPE .LT. -1.0D-10)       THEN
         CALL FUNCTION2_UNSAT(ITPRL,PARAUNS2,HPE,SR,
     1                 PKRL,SW,DSW,DSW2,DPKRL)          !rj M06/03/97    
                                ELSE
            PKRL=1.0
            DPKRL=0.0
            SW=1.0
            DSW=0.0
            DSW2=0.0
         END IF
	   PKREL(L)=PKRL
C-------------------------determine the position in global band matrix 
         I12=NBANDS-I+J
         I21=NBANDS-J+I
         I13=NBANDS-I+K
         I31=NBANDS-K+I
         I23=NBANDS-J+K
         I32=NBANDS-K+J
C-----------------------------------------Assemble conductance matrix

         GFLW(I,NBANDS)=GFLW(I,NBANDS) + PKRL*CONDSA(L,1)
         GFLW(J,NBANDS)=GFLW(J,NBANDS) + PKRL*CONDSA(L,2)
         GFLW(K,NBANDS)=GFLW(K,NBANDS) + PKRL*CONDSA(L,3)
	   GFLW(I,I12)=GFLW(I,I12) + PKRL*CONDSA(L,4)
         GFLW(J,I23)=GFLW(J,I23) + PKRL*CONDSA(L,5)
         GFLW(K,I31)=GFLW(K,I31) + PKRL*CONDSA(L,6)
         GFLW(J,I21)=GFLW(I,I12)       
         GFLW(K,I32)=GFLW(J,I23)       
         GFLW(I,I13)=GFLW(K,I31)       
C-------------------------------------------Calculate storage vector
         IF(IOFLU .EQ. 1)     THEN
            STOCAP=(POR(MATL)*DSW +SW*SS(MATL))*THICKK(L)*AREA(L)/3.0           
            PFLW(I)=PFLW(I) + STOCAP         
            PFLW(J)=PFLW(J) + STOCAP         
            PFLW(K)=PFLW(K) + STOCAP
         END IF
C--------Count elevation to independent term of normal flow equation
         BFLW(I)=BFLW(I) - PKRL*BGRAV(L,1)         
         BFLW(J)=BFLW(J) - PKRL*BGRAV(L,2)         
         BFLW(K)=BFLW(K) - PKRL*BGRAV(L,3)
C----------Add  derivative  of conductance matrix to Jacobian matrix
C------------------Add derivative of storage term to Jacobian matrix
C----------Substruct derivative of gravity term from Jacobian matrix
C-------------for ist row in the element:
         DGE1 = CONDSA(L,1)*HTEM(I) +            ! derivative  of conductance
     1          CONDSA(L,4)*HTEM(J) + CONDSA(L,6)*HTEM(K) 
         DGE1 = DPKRL*DGE1/3.0
         DPE1 = (POR(MATL)*DSW2 +DSW*SS(MATL))      ! derivative of storage
     1          *(H(I)-H0(I))*THICKK(L)*AREA(L)/(9.0*DT)        
         IF(IOFLU .EQ. 0)   DPE1=0.0
         DBE1 = DPKRL*BGRAV(L,1)/3.0                ! derivative of gravity
         SUM1 = XITA1*(DGE1 + DPE1 + DBE1)          ! summing the three terms 

         GPTFLW(I,NBANDS) = GPTFLW(I,NBANDS) + SUM1 
         GPTFLW(I,I12)    = GPTFLW(I,I12)    + SUM1     
         GPTFLW(I,I13)    = GPTFLW(I,I13)    + SUM1     
C-------------for jth row in the element :
         DGE2 = CONDSA(L,4)*HTEM(I) + 
     1          CONDSA(L,2)*HTEM(J) + CONDSA(L,5)*HTEM(K) 
         DGE2 = DPKRL*DGE2/3.0
         DPE2 = (POR(MATL)*DSW2 +DSW*SS(MATL))
     1          *(H(J)-H0(J))*THICKK(L)*AREA(L)/(9.0*DT)        
         IF(IOFLU .EQ. 0)   DPE2=0.0
         DBE2 = DPKRL*BGRAV(L,2)/3.0
         SUM2 = XITA1*(DGE2 + DPE2 + DBE2)
 
         GPTFLW(J,I21)    = GPTFLW(J,I21)    + SUM2   
         GPTFLW(J,NBANDS) = GPTFLW(J,NBANDS) + SUM2
         GPTFLW(J,I23)    = GPTFLW(J,I23)    + SUM2
C-------------for kth row in the element:
         DGE3 = CONDSA(L,6)*HTEM(I) + 
     1          CONDSA(L,5)*HTEM(J) + CONDSA(L,3)*HTEM(K) 
         DGE3 = DPKRL*DGE3/3.0
         DPE3 = (POR(MATL)*DSW2 +DSW*SS(MATL))
     1          *(H(K)-H0(K))*THICKK(L)*AREA(L)/(9.0*DT)        
         IF(IOFLU .EQ. 0)   DPE3=0.0
         DBE3 = DPKRL*BGRAV(L,3)/3.0
         SUM3 = XITA1*(DGE3 + DPE3 + DBE3)

         GPTFLW(K,I31)    = GPTFLW(K,I31)    + SUM3
         GPTFLW(K,I32)    = GPTFLW(K,I32)    + SUM3  
         GPTFLW(K,NBANDS) = GPTFLW(K,NBANDS) + SUM3
C--------------------------------------------------------------------------
120   CONTINUE
C-------------Add conductance and storage matrix to Jacobian matrix
      DO 160 I=1,NNOD
         DO 180 J=1,NBANDT
            GPTFLW(I,J)=GPTFLW(I,J) + XITA1*GFLW(I,J)       
180      CONTINUE
         IF(IOFLU .EQ. 0)     GO TO 160
         GPTFLW(I,NBANDS)=GPTFLW(I,NBANDS) + PFLW(I)/DT
160   CONTINUE
C----------------------------Calculate independent term of Jacobian equation
      DO 200 I=1,NNOD
         DO 220 J=1,NBANDT
            J1=J+I-NBANDS
	      IF (J1 .GT. 0) THEN                                !jdm 27/3/98
              BFLW(I)=BFLW(I) - GFLW(I,J)*HTEM(J1)
	      ENDIF												 !jdm 27/3/98
220      CONTINUE          
         IF(IOFLU .EQ. 0)     GO TO 200
         BFLW(I)=BFLW(I) - PFLW(I)*(H(I)-H0(I))/DT
200   CONTINUE
C--------Modify Jacobian matrix and independent term for boundary conditions
C---------------------------------------Free drainage boundary
      IF (NFREE .GE. 1)               THEN
         CALL  DRAINAGE_BOUND2(ITPRL,MAXP,NNOD,H,Q1) !rj M06/03/97
      END IF
C--------------------------------------------other boundaries                 
      DO 240 I=1,NNOD
         BFLW(I)=BFLW(I)+Q2(I)              ! add root water uptake
         IF(IDBH(I).EQ.1)             THEN
            BFLW(I)=0.0
            DO 260 J=1,NBANDT
               GPTFLW(I,J)=0.0 
260         CONTINUE
            GPTFLW(I,NBANDS)=1.0
         ELSE IF(IDBH(I).EQ.2)        THEN
            BFLW(I)=BFLW(I)+Q1(I)
         ELSE IF(IDBH(I).EQ.4)        THEN
            BFLW(I)=BFLW(I)+Q1(I)
         ELSE IF(IDBH(I).EQ.3)        THEN
            BFLW(I)=BFLW(I) - ALFA(I)*(HTEM(I)+Y(I)-HP(I))
         END IF
240   CONTINUE
C
      RETURN
      END


      SUBROUTINE  DRAINAGE_BOUND2(ITPRL,MAXP,NNOD,H,Q1) !rj M06/03/97
c *****************************************************************************
c     SUBROUTINE DRAINAGE_BOUND2: This subroutine calculates water flux for each
c     free drainage boundary node 
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      COMMON/DRAINAGE/ PARANOD(50,5),WIDTH(50),NODFE(50),NFREE
      DIMENSION  H(MAXP),Q1(MAXP),PARAUNS2(5)

      DO 100 I=1,NFREE
         NODF=NODFE(I)
         DO 120 J=1,5
            PARAUNS2(J)= PARANOD(I,J)
120      CONTINUE
         HI= H(NODF)
         CALL  FUNCTION1_UNSAT(ITPRL,PARAUNS2,HI,SR,PKR,SW) !rj M06/03/97        
         Q1(NODF)= -WIDTH(I)*PKR
100   CONTINUE

      RETURN
      END


      SUBROUTINE  WRITEFl_UNSAT(MAXP,MAXE,MAXQM,MAXB,NNOD,NELE,
     1               IT,TIME,H0,H,IOFLU,ITERFL,GFLW,PFLW,NODE,
     2               MAT,xx,PARAUNS,Y,POR,ITPRL,VOLUM,VOLUMTOT,
     3               VOLUMIT,VOLUMTOTIT,NBAND,IOWRITE,nfiles)                   !RJ M02/04/97
c *****************************************************************************
c     SUBROUTINE WRITEFL_UNSAT: This subroutine Write pressure head versus node 
c     and time. Reset heads for next step calculation.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

C      INCLUDE 'PARAMETE.INC'
	
      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)


C        common/control/iswitch,itemp,njacob,iowrite(nfiles)
      
C	common/control/iswitch,itemp,njacob,iowrite(nfiles)

      DIMENSION  H0(MAXP),H(MAXP),GFLW(MAXP,MAXB),PFLW(MAXP),Y(MAXP),
     1           NODE(MAXE,3),MAT(MAXE),PARAUNS(MAXQM,5),POR(MAXQM)
      DIMENSION  PARAUNS2(5),VOLUM(MAXP),VOLUMIT(MAXP),NUMERFIL(MAXP)
     1           ,ALM(MAXP,10),NUMERNO(MAXP,10),xx(maxp)                  !RJ M03/04/97

	INTEGER IOWRITE(NFILES)

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     1               INDMAT,NVOL,NWTV,NWTTV,INVOL(50)    !RJ M02/04/97

      IF (IOFLU.EQ.1) THEN
       IF(NVOL.NE.0)THEN                                       !RJ M03/04/97
        NBANDT=2*NBAND+1                                         !RJ M03/04/97
        NBANDS=NBAND+1                                           !RJ M03/04/97
        IF(IT.EQ.1.OR.MOD(IT,NWXY).EQ.0) THEN                  !RJ M03/04/97
            DO MM=1,NVOL                                         !RJ M03/04/97
               NCONTADOR=0                                       !RJ M03/04/97
               DO MMN=1,NNOD                                     !RJ M03/04/97
                 DO MMB=1,NBANDT                                 !RJ M03/04/97
                   NUMFIL=MMB+MMN-NBANDS                         !RJ M03/04/97
                   IF(INVOL(MM).EQ.NUMFIL)THEN                   !RJ M03/04/97
                     IF(GFLW(MMN,MMB).NE.0.D0)THEN               !RJ M03/04/97
                       NCONTADOR=NCONTADOR+1                     !RJ M03/04/97
                       NUMERNO(NUMFIL,NCONTADOR)=MMN             !RJ M03/04/97
                       NUMERFIL(NUMFIL)=NCONTADOR                !RJ M03/04/97
                       ALM(NUMFIL,NCONTADOR)=GFLW(MMN,MMB)       !RJ M03/04/97
     1                         *(H(MMN)-H(NUMFIL))               !RJ M03/04/97
                     ENDIF                                       !RJ M03/04/97
                   ENDIF                                         !RJ M03/04/97
                 ENDDO                                           !RJ M03/04/97
               ENDDO                                             !RJ M03/04/97
            ENDDO                                                !RJ M03/04/97
c            IF(IT.EQ.1)  THEN                                    !RJ M02/04/97
C               WRITE(75,28) NWTTV,NVOL                           !RJ M02/04/97
c28     FORMAT(13x,'Time evolution of water flow in given nodes (dm^3/d)',  !RJ M02/04/97
c     1                //'NWTTV=',I4,' (Number of steps for writing)',      !RJ M02/04/97
c     2                 /'NVOL=',I4,' (Number of nodes for writing)')       !RJ M02/04/97
c               WRITE(75,33) (INVOL(I),I=1,NVOL)
c               WRITE(75,33) ((invol(i),(NUMERNO(INVOL(I),J)),
c     1             J=1,NUMERFIL(INVOL(I))),i=1,NVOL)                !RJ M02/04/97
c33             FORMAT(/'          ',6('       Nodes')/,             !RJ M02/04/97
c     1                '      Time',12I6)                            !RJ M02/04/97
c34             FORMAT('      Node',6I6)                            !RJ M02/04/97
C               WRITE(75,43) (VOLUMIT(INVOL(I)),I=1,NVOL)           !RJ M02/04/97
C43             FORMAT(' 0.000E+00',10E12.4)                        !RJ M02/04/97
c            END IF                                                  !RJ M03/04/97
c            WRITE(75,53) TIME,((ALM(INVOL(I),J),
c     6              J=1,NUMERFIL(INVOL(I))),i=1,nvol)               !RJ M02/04/97
c53          FORMAT(E10.3,6E12.4)                                    !RJ M02/04/97
        END IF                                                      !RJ M02/04/97
       ENDIF                                                        !RJ M02/04/97
      ENDIF                                                         !RJ M03/04/97

C---------------------------------------------------Write heads in space 
      IF(IT.EQ.1 .OR. MOD(IT,NWXY).EQ.0) THEN
C
C--------Transform parameters regarding unsaturated zones to nodes
C
        DO 200 I=1,NNOD
          DO 210 J=1,5
            GFLW(I,J)=0.0      ! unsaturated parameters in node
210       CONTINUE
          PFLW(I)=0.0           ! counter
200     CONTINUE
        DO 220 L=1,NELE
          MATL=MAT(L)
          DO 240 L1=1,3  
            I=NODE(L,L1)
            DO 250 J=1,5
               GFLW(I,J)=GFLW(I,J)+PARAUNS(MATL,J)
250         CONTINUE
            PFLW(I)=PFLW(I)+1.0
240       CONTINUE
220     CONTINUE
        DO 260 I=1,NNOD
          DO 270 J=1,5
            GFLW(I,J)=GFLW(I,J)/PFLW(I)
270       CONTINUE
260     CONTINUE
C
C--------------------------Determine saturation index in each node
C
        DO 300 I=1,NNOD
          DO 320 IPARA=1,5
            PARAUNS2(IPARA)=GFLW(I,IPARA)
320       CONTINUE
          HI=H(I)
          IF(HI .LT. -1.0D-10) THEN
            CALL FUNCTION1_UNSAT(ITPRL,PARAUNS2,HI,SR,PKRL,SW) !rj M06/03/97        
          ELSE
            SW=1.0
          ENDIF
          PFLW(I)=SW               ! saturation index in node
300     CONTINUE
C
C---------------------------------------------------------------
C
c        IF(NWDIM.EQ.2) THEN
c	    IF (IOWRITE(4) .EQ. 1) THEN
c            WRITE(61,10) TIME,ITERFL
c10          FORMAT(/'Pressure Heads and Saturation at time',E10.3,6X,        
c     1              'Iterations=',I3,/' Node  Pres.-Head  Saturation')
c            DO 340 I=1,NNOD
c              WRITE(61,20)  I,H(I),PFLW(I)
c20            FORMAT(I5,2E14.6)
c340         CONTINUE         
c	    ENDIF

        IF ((IOWRITE(4) .EQ. 1).and.(NWDIM.EQ.2)) THEN
	    WRITE(61,10) TIME
	    WRITE(61,*)
10        FORMAT('# Time ==> ',E12.5)
            WRITE(61,*)  '# Node       X(dm)        Y(dm)        Head'
            WRITE(61,*)  '# -------------------------------------------'
            DO I=1,NNOD
              WRITE(61,20)  I,XX(I),Y(I),H(I),PFLW(I)
20            FORMAT(1X,I5,1X,4(E14.6))
            ENDDO
	      WRITE(61,*)
        end if   
        if((IOWRITE(4) .EQ. 1).and.(NWDIM.EQ.1)) THEN
            WRITE(61,11) TIME,ITERFL
11          FORMAT(/'Saturation Degree at time',E10.3,6X,
     1              'Iterations=',I3,/'Saturation     Depth')
            DO 16 I=1,NNOD,4
              POROSITY=POR(1)
              WATERC=POROSITY*PFLW(I)
              WRITE(61,17)  WATERC,Y(I)
17            FORMAT(E10.3,E14.6)
16          CONTINUE
	    ENDIF
       end if  
C
C---------------------------------------------------Write heads in time
C
      IF (IOFLU.EQ.1) THEN
        IF(IT.EQ.1.OR.MOD(IT,NWTI).EQ.0) THEN
	    IF (IOWRITE(5) .EQ. 1) THEN
            IF(IT.EQ.1) THEN
c              WRITE(63,25) NWTT,NWNOD
c25          FORMAT(13x,'Time evolution of pressure head in given nodes',       
c     1               //'NWTT=',I4,' (Number of steps for writing)',
c     2                /'NWNOD=',I4,' (Number of nodes for writing)')
              WRITE(63,30) (IWNOD(I),I=1,NWNOD)
	        write(63,*) '#---------------------------------------'
30            FORMAT(/'#     Time',<nwnod>(7x,i5))                     !jdm 4/6/99
              WRITE(63,40) (H0(IWNOD(I)),I=1,NWNOD)
40            FORMAT(' 0.000E+00',<nwnod>(E12.4))
            ENDIF
            WRITE(63,50) TIME,(H(IWNOD(I)),I=1,NWNOD)
50          FORMAT(E10.3,<nwnod>(E12.4))
	    ENDIF
        ENDIF
C
C---------------------------------------------------Write water volume in time 
C
        IF(NVOL.NE.0)THEN                                      !RJ M02/04/97
          IF(IT.EQ.1.OR.MOD(IT,NWTV).EQ.0) THEN                 !RJ M02/04/97
		  IF (IOWRITE(6) .EQ. 1) THEN
              IF(IT.EQ.1)  THEN                                     !RJ M02/04/97
                WRITE(71,26) NWTTV,NVOL                            !RJ M02/04/97
26              FORMAT(13x,'Water volume in given nodes (dm^3)',  !RJ M02/04/97
     1          //'NWTTV=',I4,' (Number of steps for writing)',      !RJ M02/04/97
     2           /'NVOL=',I4,' (Number of nodes for writing)')       !RJ M02/04/97
                WRITE(71,31) (INVOL(I),I=1,NVOL)                     !RJ M02/04/97
31              FORMAT(/'          ',2('        Node')/,             !RJ M02/04/97
     1                  '      Time',5I12)                            !RJ M02/04/97
                WRITE(71,41) (VOLUMIT(INVOL(I)),I=1,NVOL)            !RJ M02/04/97
41              FORMAT(' 0.000E+00',5E12.4)                          !RJ M02/04/97
              ENDIF                                                  !RJ M02/04/97
              WRITE(71,51) TIME,(VOLUM(INVOL(I)),I=1,NVOL)            !RJ M02/04/97
51            FORMAT(E10.3,5E12.4)                                    !RJ M02/04/97
	      ENDIF
          ENDIF                                                    !RJ M02/04/97
        ELSEIF(INDMAT.NE.0) THEN                   !RJ M02/04/97
          IF(IT.EQ.1 .OR. MOD(IT,NWTV).EQ.0) THEN                   !RJ M02/04/97
	      IF (IOWRITE(6) .EQ. 1) THEN
              IF(IT.EQ.1) THEN                                       !RJ M02/04/97
                WRITE(71,27) NWTTV,INDMAT                            !RJ M02/04/97
27              FORMAT(13x,'Water volume in material (dm^3)', !RJ M02/04/97
     1         //'NWTTV=',I4,' (Number of steps for writing)',    !RJ M02/04/97
     2          /'MAT=',I4,' (Material number for writing)')      !RJ M02/04/97
                WRITE(71,32) INDMAT                                  !RJ M02/04/97
32              FORMAT(/'          ',1('    Material')/,             !RJ M02/04/97
     1                  '      Time',1I12)                            !RJ M02/04/97
                WRITE(71,42) VOLUMTOTIT                              !RJ M02/04/97
42              FORMAT(' 0.000E+00',1x,1E16.10)                         !RJ M02/04/97
              ENDIF                                                  !RJ M02/04/97
              WRITE(71,52) TIME,VOLUMTOT                              !RJ M02/04/97
52            FORMAT(E10.3,1x,1E16.10)                                   !RJ M02/04/97
	      ENDIF 
          ENDIF                                                    !RJ M02/04/97
        ENDIF                                                      !RJ M02/04/97
      ENDIF
C
CCC-------------Recover the heads to initial state for next step calculation
C
      DO 360 I=1,NNOD
        H0(I)=H(I)
360   CONTINUE

      RETURN
      END


      SUBROUTINE VY_CAUDAL(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,PK1,PK2,
     1           ANGLE,THICKK,MAT,H,BC,VD,Q1,ALFA,HP,CAUDAL,
     2           IDBH,NODE,AREA,IOFVC,POR,PORSW,PKREL,IT,IOTPA)     
c *****************************************************************************
c     SUBROUTINE VY_CAUDAL: This subroutine calculates velocity and hydrodynamic
c     dispersion coefficient.Calculate flow flux due to prescribed heads
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION VD(MAXE,2),H(MAXP),PK1(MAXQM),PK2(MAXQM),ANGLE(MAXQM),
     1          THICKK(MAXE),BC(MAXE,6),NODE(MAXE,3),Q1(MAXP),
     2       ALFA(MAXP),MAT(MAXE),IDBH(MAXP),AREA(MAXE),CAUDAL(MAXP),
     3       HP(MAXP),PKREL(MAXE),POR(MAXQM),PORSW(MAXE)
C-----------------------Water content and relative conductivity for aquifers
      IF (IT.EQ.1 .AND. IOTPA.NE.2) THEN
         DO 50 L=1,NELE
            MATL=MAT(L)
            PORSW(L)=POR(MATL)
            PKREL(L)=1.0
50       CONTINUE
      END IF
C--------------------------------------------------------------------------
      DO 640 I=1,NNOD
        CAUDAL(I)=Q1(I)
        CAUDAL(I)=CAUDAL(I)+ALFA(I)*(HP(I)-H(I))
640   CONTINUE
      DO 600 L=1,NELE
C-------------------------------------------------------Calculate velocity 
C---------------------------Calculate hydraulic conductivity tensor
         MATL=MAT(L)
         ANG=ANGLE(MATL)
         ANG=ANG*3.1415926/180.0
         SINA=SIN(ANG)
         COSA=COS(ANG)
         SIN2=SINA*SINA
         COS2=COSA*COSA
         PKXX=PKREL(L)*(PK1(MATL)*COS2+ PK2(MATL)*SIN2)
         PKYY=PKREL(L)*(PK1(MATL)*SIN2+ PK2(MATL)*COS2)
         PKXY=PKREL(L)*(PK1(MATL)-PK2(MATL))*SINA*COSA
C--------------------------------------------------------------
         I=NODE(L,1)
         J=NODE(L,2)
         K=NODE(L,3)
         BI=BC(L,1)
         BJ=BC(L,2)
         BK=BC(L,3)
         CI=BC(L,4)
         CJ=BC(L,5)
         CK=BC(L,6)
         V1=BI*H(I)+BJ*H(J)+BK*H(K)
         V2=CI*H(I)+CJ*H(J)+CK*H(K)
         VD(L,1)=-(PKXX*V1+PKXY*V2)
         VD(L,2)=-(PKXY*V1+PKYY*V2)
699      VD(L,1)=VD(L,1)
         VD(L,2)=VD(L,2)
C-----------Calculate flow flux due to prescribed heads and mixture boundary
         AREATH=AREA(L)*THICKK(L)
         EMIJ=(PKXX*BI*BJ +PKXY*(BI*CJ+CI*BJ) +PKYY*CI*CJ)*AREATH
         EMIK=(PKXX*BI*BK +PKXY*(BI*CK+CI*BK) +PKYY*CI*CK)*AREATH
         EMJK=(PKXX*BJ*BK +PKXY*(BJ*CK+CJ*BK) +PKYY*CJ*CK)*AREATH
         IF(IDBH(I).EQ.1) THEN
           CAUDAL(I)=CAUDAL(I) -EMIJ*(H(I)-H(J)) -EMIK*(H(I)-H(K))
         END IF
         IF(IDBH(J).EQ.1) THEN
           CAUDAL(J)=CAUDAL(J) -EMIJ*(H(J)-H(I)) -EMJK*(H(J)-H(K))
         ENDIF
         IF(IDBH(K).EQ.1) THEN
           CAUDAL(K)=CAUDAL(K) -EMJK*(H(K)-H(J)) -EMIK*(H(K)-H(I))
         END IF
600   CONTINUE

      RETURN
      END


      SUBROUTINE CC_DISP(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,THICKK,
     1                   DFM,DSL,DST,MAT,VD,DXX,DXY,DYY,POR,PORSW,
     2                   porcin)     
c *****************************************************************************
c     SUBROUTINE CC_DISP: This subroutine calculates solute dispersion coefficient
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION DFM(MAXQM),DSL(MAXQM),DST(MAXQM),
     1          THICKK(MAXE),MAT(MAXE),POR(MAXQM),PORSW(MAXE),
     2          VD(MAXE,2),DXX(MAXE),DXY(MAXE),DYY(MAXE),porcin(maxqm)

      DO 600 L=1,NELE
         MATL=MAT(L)

c ---------------- influencia de la porosidad accesible en -------------
c ---------------- la tortuosdidad y el coef. de difusion --------------

c         TORTU=PORSW(L)**(7.0/3.0)/(POR(MATL)*POR(MATL))    ! tortuosity
c         DFML=TORTU*DFM(MATL)*PORSW(L)

c         TORTU=(porcin(matl)*PORSW(L)/por(matl))**(7.0/3.0)
c     1        /(POR(MATL)*POR(MATL))                         ! tortuosity
        TORTU=(PORSW(L)+porCIN(matl)-POR(MATL))**(7.0/3.0)
     1        /(POR(MATL)*POR(MATL))                         ! tortuosity
C         DFML=TORTU*DFM(MATL)*PORSW(L)*porcin(matl)/por(matl)
         DFML=TORTU*DFM(MATL)*(PORSW(L)+porcin(matl)-por(matl))

C-----------------------------------------------------------------------

         QX2=VD(L,1)*VD(L,1)     
         QY2=VD(L,2)*VD(L,2)
         QXY=VD(L,1)*VD(L,2)

	  if(QX2+QY2 .lt. 0.0d0) write(6,*) 'CC_DISP: QX2+QY2= ',QX2+QY2    !jdm 23/3/99

         QNOR=DSQRT(QX2+QY2)
         IF(QNOR .GT. 1.0D-20) THEN
            QX2=QX2/QNOR
            QY2=QY2/QNOR
            QXY=QXY/QNOR
                               ELSE
            WRITE(9,680)
680         FORMAT(1X,'Warning: Velocity is zero,', /1x,'   so ',
     1 'diffusion coefficient has to be greater than a certain value') 
            VD(L,1)=0.0D+00
            VD(L,2)=0.0D+00
            QX2=0.0D+00
            QY2=0.0D+00
            QXY=0.0D+00
         END IF
         DXX(L)=DFML+DSL(MATL)*QX2+DST(MATL)*QY2     
         DYY(L)=DFML+DST(MATL)*QX2+DSL(MATL)*QY2
         DXY(L)=(DSL(MATL)-DST(MATL))*QXY
600   CONTINUE

      RETURN
      END   


      SUBROUTINE CC_MATRIX(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NBAND,
     1                 NMA,THICKK,PORSW,MAT,DXX,DXY,DYY,NODE,AREA,
     2                 BC,VD,GTRA,PTRA)
c *****************************************************************************
c     SUBROUTINE CC_MATRIX: This subroutine calculates matrix for solute transport
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION  THICKK(MAXE),PORSW(MAXE),MAT(MAXE),DXX(MAXE),
     1           DXY(MAXE),DYY(MAXE),BC(MAXE,6),VD(MAXE,2),
     2           AREA(MAXE),NODE(MAXE,3),GTRA(MAXP,MAXB),
     3           PTRA(MAXP),PORCIN(MAXQM),POR(MAXQM)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C---------------------------------------------Give initial values of matrice
      DO 600 I=1,NNOD
         PTRA(I)=0D0
      DO 600 J=1,NBANDT
         GTRA(I,J)=0D0
600   CONTINUE
C-------------------------------------------------------Do loop in elements
      DO 650 L=1,NELE
         RCRR=THICKK(L)*PORSW(L)*AREA(L)
         I=NODE(L,1)       
         J=NODE(L,2)       
         K=NODE(L,3)
         BI=BC(L,1)       
         BJ=BC(L,2)       
         BK=BC(L,3)       
         CI=BC(L,4)       
         CJ=BC(L,5)       
         CK=BC(L,6)
C-----------------------------------------------------------Storage matrix
         PTRA(I)=PTRA(I)+RCRR/3.
         PTRA(J)=PTRA(J)+RCRR/3.
         PTRA(K)=PTRA(K)+RCRR/3.
C------------------------------------------------Calculate dispersion term
         DISP12=(DXX(L)*BI*BJ+DYY(L)*CI*CJ+
     1              DXY(L)*(BI*CJ+BJ*CI))*AREA(L)*THICKK(L)
         DISP13=(DXX(L)*BI*BK+DYY(L)*CI*CK+
     1              DXY(L)*(BI*CK+BK*CI))*AREA(L)*THICKK(L)       
         DISP23=(DXX(L)*BJ*BK+DYY(L)*CJ*CK+
     1              DXY(L)*(BJ*CK+BK*CJ))*AREA(L)*THICKK(L)
C------------------------------------------------ Calculate advection term
         VDX=VD(L,1)
	   VDY=VD(L,2)
         ADVE1=(BI*VDX+CI*VDY)*AREA(L)*THICKK(L)/3.0
         ADVE2=(BJ*VDX+CJ*VDY)*AREA(L)*THICKK(L)/3.0
         ADVE3=(BK*VDX+CK*VDY)*AREA(L)*THICKK(L)/3.0
C--------------------------------Position the terms in band storage matrix
         I12=NBANDS-I+J
         I21=NBANDS-J+I
         I13=NBANDS-I+K
         I31=NBANDS-K+I
         I23=NBANDS-J+K
         I32=NBANDS-K+J
C------------------------------------------------Asemble the global matrix
         GTRA(I,I12)=GTRA(I,I12)+DISP12+ADVE2
         GTRA(J,I21)=GTRA(J,I21)+DISP12+ADVE1
         GTRA(I,I13)=GTRA(I,I13)+DISP13+ADVE3
         GTRA(K,I31)=GTRA(K,I31)+DISP13+ADVE1
         GTRA(J,I23)=GTRA(J,I23)+DISP23+ADVE3
         GTRA(K,I32)=GTRA(K,I32)+DISP23+ADVE2
         GTRA(I,NBANDS)=GTRA(I,NBANDS)-DISP12-DISP13+ADVE1
         GTRA(J,NBANDS)=GTRA(J,NBANDS)-DISP12-DISP23+ADVE2
         GTRA(K,NBANDS)=GTRA(K,NBANDS)-DISP13-DISP23+ADVE3
650   CONTINUE
C
      RETURN
      END


      SUBROUTINE CC_MATRIXup(MAXP,MAXE,MAXB,NNOD,NELE,NBAND,
     1                    THICKK,NODE,AREA,BC,GTRA,VD,XX,Y,WeTAB,
     2                    Dxx,Dyy,Dxy,listne,gptflw)
c *****************************************************************************
c     SUBROUTINE CC_MATRIXup: This subroutine modifies coefficient matrix for 
c     upstream weighting of advection
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION THICKK(MAXE),BC(MAXE,6),VD(MAXE,2),AREA(MAXE),
     1          NODE(MAXE,3),GTRA(MAXP,MAXB),Bi(3),Ci(3),Wx(3),
     2          Wy(3),WeTab(3,maxe),gptflw(MAXP,MAXB),XX(MAXP),Y(MAXP),
	3		  DXX(MAXE),DXY(MAXE),DYY(MAXE),listne(maxp)
	4

C
      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C-----------------------------------------Calculate upstream weighing factors
      call  WeFact(maxp,maxe,maxb,nnod,nele,xx,y,node,
     1      WeTab,vd,Dxx,Dyy,Dxy,listne,gptflw)
C----------------------------------------------------------------------------
      do 100 n=1,nele
         i=node(n,1)
         j=node(n,2)
         l=node(n,3)
         Vx1=gptflw(i,1)
         Vx2=gptflw(j,1)
         Vx3=gptflw(l,1)
         Vy1=gptflw(i,2)
         Vy2=gptflw(j,2)
         Vy3=gptflw(l,2)
         BI(1)=BC(n,1)       
         BI(2)=BC(n,2)       
         BI(3)=BC(n,3)       
         CI(1)=BC(n,4)       
         CI(2)=BC(n,5)       
         CI(3)=BC(n,6)
         W1=WeTab(1,n)
         W2=WeTab(2,n)
         W3=WeTab(3,n)

         Wx(1)=2.*Vx1*(W2-W3)+Vx2*(W2-2.*W3)+Vx3*(2.*W2-W3)
         Wx(2)=Vx1*(2.*W3-W1)+2.*Vx2*(W3-W1)+Vx3*(W3-2.*W1)
         Wx(3)=Vx1*(W1-2.*W2)+Vx2*(2.*W1-W2)+2.*Vx3*(W1-W2)
         Wy(1)=2.*Vy1*(W2-W3)+Vy2*(W2-2.*W3)+Vy3*(2.*W2-W3)
         Wy(2)=Vy1*(2.*W3-W1)+2.*Vy2*(W3-W1)+Vy3*(W3-2.*W1)
         Wy(3)=Vy1*(W1-2.*W2)+Vy2*(2.*W1-W2)+2.*Vy3*(W1-W2)

         do 120 j1=1,3
            mm=node(n,j1)
         do 140 j2=1,3
            nn=node(n,j2)
            nn1=nbands+nn-mm
            Gtra(mm,nn1)=Gtra(mm,nn1) + thickk(n)*area(n)*
     +                        (Bi(j2)/20.*Wx(j1)+Ci(j2)/20.*Wy(j1))
140      continue 
120      continue 
100   continue 
C
      return
      end


      subroutine WeFact(maxp,maxe,maxb,nnod,nele,xx,y,node,
     1        WeTab,vd,Dxx,Dyy,Dxy,listne,gptflw)
c *****************************************************************************
c     SUBROUTINE WeFact: This subroutine calculates upstream weighting factors
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      dimension xx(maxp),y(maxp),node(maxe,3),vd(maxe,2),Dxx(maxe),
     2     Dyy(maxe),Dxy(maxe),WeTab(3,maxe),Beta(3),List(3),
     3     listne(maxp),gptflw(MAXP,MAXB)
C
C-------------------- Calculate flow velocity and dispersion in terms of nodes
      DO 100 I=1,NNOD
         LISTNE(I)=0         ! Number of elememts around each node
         gptflw(I,1)=0.0     ! store Vx in terms of node
         gptflw(I,2)=0.0     !       Vy
         gptflw(I,3)=0.0     !       Dxx
         gptflw(I,4)=0.0     !       Dyy  
         gptflw(I,5)=0.0     !       Dxy  
100   CONTINUE
      DO 120 L=1,NELE
          DO 140 L1=1,3  
            I=NODE(L,L1)
            gptflw(I,1)=gptflw(I,1) + VD(L,1)
            gptflw(I,2)=gptflw(I,2) + VD(L,2)
            gptflw(I,3)=gptflw(I,3) + Dxx(L)
            gptflw(I,4)=gptflw(I,4) + Dyy(L)
            gptflw(I,5)=gptflw(I,5) + Dxy(L)
            LISTNE(I)=LISTNE(I)+1
140       CONTINUE
120   CONTINUE

      DO 160 I=1,NNOD
         COUNTER=FLOAT(LISTNE(I))
         gptflw(I,1)=gptflw(I,1)/COUNTER
         gptflw(I,2)=gptflw(I,2)/COUNTER
         gptflw(I,3)=gptflw(I,3)/COUNTER
         gptflw(I,4)=gptflw(I,4)/COUNTER
         gptflw(I,5)=gptflw(I,5)/COUNTER
160   CONTINUE
C---------------------------------------- Calculate upstream weighing factors 
      do 13 l=1,nele
          M1=node(l,1)
          M2=node(l,2)
          M3=node(l,3)
          A=y(M2)-y(M1)
          B=xx(M2)-xx(M1)
          Beta(1)=atan2(A,B)
          A=y(M3)-y(M2)
          B=xx(M3)-xx(M2)
          Beta(2)=atan2(A,B)
          A=y(M1)-y(M3)
          B=xx(M1)-xx(M3)
          Beta(3)=atan2(A,B)
          List(1)=M1
          List(2)=M2
          List(3)=M3
          do 11 j=1,3
            k=j-1
            if(k.eq.0) k=3
            WeTab(k,l)=0.
            M1=List(j)
            jp1=j+1
            if(j.eq.3) jp1=1
            M2=List(jp1)
            Vxx=(gptflw(M1,1)+gptflw(M2,1))/2.
            Vyy=(gptflw(M1,2)+gptflw(M2,2))/2.
            if(abs(Vxx).lt.1.e-30.and.abs(Vyy).lt.1.e-30) goto 11
            BetaV=atan2(Vyy,Vxx)
            Delta=abs(BetaV-Beta(j))
            if(Delta.gt.0.314.and.abs(Delta-3.1416).gt.0.314) goto 11

	      if((xx(M2)-xx(M1))**2+(y(M2)-y(M1))**2 .lt. 0.0d0) then
              write(6,*) 'WeFact: (xx(M2)-xx(M1))**2+(y(M2)-y(M1))**2 ',
     1               (xx(M2)-xx(M1))**2+(y(M2)-y(M1))**2    !jdm 23/3/99
	      endif

            ALeng=sqrt((xx(M2)-xx(M1))**2+(y(M2)-y(M1))**2)
            CBeta=cos(Beta(j))
            SBeta=sin(Beta(j))
            Val=Vxx*CBeta+Vyy*SBeta

	      if(Vxx*Vxx+Vyy*Vyy .lt. 0.0d0) then
              write (6,*) 'WeFact: Vxx*Vxx+Vyy*Vyy ',
     1               Vxx*Vxx+Vyy*Vyy    !jdm 23/3/99
	      endif

            VV=sqrt(Vxx*Vxx+Vyy*Vyy)
            DLL=(gptflw(M1,3)+gptflw(M2,3))/2.0
            DTT=(gptflw(M1,4)+gptflw(M2,4))/2.0
            DLT=(gptflw(M1,5)+gptflw(M2,5))/2.0
            DAL=abs(DLL*CBeta*CBeta+2.0*CBeta*SBeta*DLT+DTT*SBeta*SBeta)
            Vel=VAL*ALeng
            Disp=2.0*DAL
            aa=11.0
            if(Disp.gt.0.) aa=abs(Vel/Disp)
            if(Disp.lt.1.e-30.or.abs(Vel).lt.0.001*VV.or.aa.gt.10.) then
              if(abs(Vel).lt.0.001*VV) WeTab(k,l)=0.0
              if(Vel.gt.0.001*VV) WeTab(k,l)=1.0
              if(Vel.lt.-0.001*VV) WeTab(k,l)=-1.0
            else
              dum=Vel/Disp 
              dum1=(exp(dum)-exp(-dum))/(exp(dum)+exp(-dum))
              WeTab(k,l)=1.0/dum1 - Disp/Vel
            end if
11        continue
13    continue

      return
      end


      subroutine Peclet(maxp,maxe,nnod,nele,XX,Y,node,Dxx,Dyy,Vd,Pecl)       
c *****************************************************************************
c     SUBROUTINE Peclet: This subroutine calculates the maximum local Peclet number
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      dimension xx(maxp),y(maxp),Dxx(maxe),Dyy(maxe),Vd(maxe,2),
     +          node(maxe,3)
C
      Pecl=0.0
      do 100 n=1,nele
          i=node(n,1)
          j=node(n,2)
          l=node(n,3)
          C1=abs(xx(l)-xx(j))
          C2=abs(xx(i)-xx(l))
          C3=abs(xx(j)-xx(i))
          B1=abs(y(j)-y(l))
          B2=abs(y(l)-y(i))
          B3=abs(y(i)-y(j))
          delX=max(C1,C2,C3)
          delY=max(B1,B2,B3)
          if(Dxx(n) .gt. 0.0) PecX=abs(Vd(n,1))*delX/Dxx(n)
          if(Dyy(n) .gt. 0.0) PecY=abs(Vd(n,2))*delY/Dyy(n)
          Pecl=max(Pecl,PecX,PecY)
100    continue

      return
      end


      SUBROUTINE CC_DECAY(NBAND,NNOD,MAXB,MAXP,GTRA,VOLUM,
     1                                      Retard,Kdecay)
c *****************************************************************************
c     SUBROUTINE CC_DECAY: This subroutine counts decay for coefficient matrix
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION  GTRA(MAXP,MAXB),VOLUM(MAXP)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C------------------------------------------Count decay for coefficient matrix
      Retard=1.0               ! retard factor   >=1
      Kdecay=0.1               ! decay coefficient

      DO 630 I=1,NNOD
         GTRA(I,NBANDS)=GTRA(I,NBANDS)+VOLUM(I)*Retard*Kdecay
630   CONTINUE

      RETURN
      END


      SUBROUTINE CC_BOUND(NBAND,IDBOC,CAUDAL,Q2,GTRA,BTRAS,
     1                    PORCIN,POR)
c *****************************************************************************
c     SUBROUTINE CC_BOUND: This subroutine counts dboundary conditions for 
c     solute transport
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

       include 'paramete.inc'
       INCLUDE 'COMMON.INC'
       DIMENSION  GTRA(MAXP,MAXB),BTRAS(MAXP,MPRI),
     1           IDBOC(MAXP),CAUDAL(MAXP),Q2(MAXP),
     2           PORCIN(MAXQM),POR(MAXQM)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C--------------------------Count boundary conditions for coefficient matrix
      DO 630 I=1,NNOD
        GTRA(I,NBANDS)=GTRA(I,NBANDS)+Q2(I)
630   CONTINUE

      DO 600 I=1,NNOD
        IF(IDBOC(I).EQ.1) THEN
          DO 610 II=1,NBANDT
610         GTRA(I,II)=0.D+00
            GTRA(I,NBANDS)=1.D+00
        ELSE IF(IDBOC(I).EQ.2 .AND. CAUDAL(I).GT.0D0) THEN
          GTRA(I,NBANDS)=GTRA(I,NBANDS)+CAUDAL(I)
        else if (idboc(i).eq.4.and.caudal(i).le.0d0) then  ! here 2003-06-20 
          GTRA(i,NBANDS)=GTRA(i,NBANDS)+CAUDAL(I)
        ENDIF 
600   CONTINUE
C-----------------------------Count boundary conditions for independent term
      DO 650 K=1,NPRI
C        IF(K.EQ.ND)   GOTO 650         !  AD is not subject to transport
        DO 660 I=1,NNOD
            II=IZONERW(I)
C	      IF (II .NE. 0) THEN
              BTRAS(I,K)=0D0
              IF(Q2(I).GT.0D0) THEN
                BTRAS(I,K)=Q2(I)*UR(II,K)
              ENDIF
C	      ENDIF
660     CONTINUE
650   CONTINUE

      DO 615 K=1,NPRI
C        IF(K.EQ.ND)   GOTO 615         !  AD is not subject to transport
        DO 620 I=1,NNOD
           II=IZONEBW(I)
c           IF(II .NE. 0) THEN
	       IF(IDBOC(I).EQ.1) THEN
               BTRAS(I,K)=UB(II,K)
             ELSE IF(IDBOC(I).EQ.3) THEN
               BTRAS(I,K)=BTRAS(I,K)+UB(II,K)
             ELSE IF(CAUDAL(I).GT.0D0) THEN
               BTRAS(I,K)=BTRAS(I,K)+CAUDAL(I)*UB(II,K)
             ENDIF
c	     ENDIF
620     CONTINUE
615   CONTINUE

      RETURN
      END
         
                        
      SUBROUTINE  CC_INITIAL(NBAND,DT,IDBOC,BTRAS,BTRAS1,
     1               GTRA,PTRA,GPTFLW,W,XITA2)
c *****************************************************************************
c     SUBROUTINE CC_INITIAL: This subroutine counts storage term and initial 
c     concentration. LU Discomposition.
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

       include 'paramete.inc'
       INCLUDE 'COMMON.INC'
      DIMENSION  GTRA(MAXP,MAXB),PTRA(MAXP),
     1           GPTFLW(MAXP,MAXB),IDBOC(MAXP),BTRAS(MAXP,MPRI),
     2           BTRAS1(MAXP,MPRI),W(MAXP,MAXB)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C-----------------Get value from boundary subroutine for coeffocient matrix
      DO 580 I=1,NNOD
      DO 580 J=1,NBANDT
         GPTFLW(I,J)=GTRA(I,J)
580   CONTINUE
C-------------------Multiple numerical scheme factor for coefficient matrix
      IF(XITA2.LT.1.0) THEN
         DO 590 I=1,NNOD
            IF(IDBOC(I).NE.1) THEN
               DO 600 J=1,NBANDT
                  GPTFLW(I,J)=XITA2*GPTFLW(I,J)
600            CONTINUE
            ENDIF 
590      CONTINUE
      ENDIF
C-----------------------------------Add storage term to coefficient matrix
   
       DO 620 I=1,NNOD
            IF(IDBOC(I).NE.1) THEN
               GPTFLW(I,NBANDS)=GPTFLW(I,NBANDS)+PTRA(I)/DT
			ENDIF

620      CONTINUE

C ----------------------------------LU discomposition of coefficient matrix

       CALL LU_DISC(GPTFLW,NNOD,NBAND,W,MAXP,MAXB)
C-----------------Get values from boundary subroutine for independent term
      DO 200 K=1,NPRI
C      IF(K.EQ.ND)   GOTO 200         !  AD is not subject to transport
      DO 200 I=1,NNOD
           BTRAS1(I,K)=BTRAS(I,K)
200   CONTINUE
C---------------------Modify independent term with numerical scheme factor
      IF(XITA2.LT.1.0) THEN
        XITA21=(1-XITA2)
        DO 205 K=1,NPRI
C           IF(K.EQ.ND)   GOTO 205         !  AD is not subject to transport
           DO 210 I=1,NNOD
             IF(IDBOC(I).NE.1) THEN
               DO 215 J=1,NBANDT
                 J1=J+I-NBANDS
                 BTRAS1(I,K)=BTRAS1(I,K) - XITA21*GTRA(I,J)*U(J1,K)
215            CONTINUE
             ENDIF 
210        CONTINUE
205     CONTINUE
      ENDIF
C-------------------------Count initial concentration for independent term
      DO 625 K=1,NPRI
C           IF(K.EQ.ND)   GOTO 625         !  AD is not subject to transport
        DO 630 I=1,NNOD
           IF(IDBOC(I).NE.1)  THEN
              BTRAS1(I,K)=BTRAS1(I,K)+U(I,K)*PTRA(I)/DT
           ENDIF
630     CONTINUE
625   CONTINUE
C
      RETURN
      END


      SUBROUTINE SOLVER (A,N,NB,B,W,MAXP,MAXB)
c *****************************************************************************
c     SUBROUTINE SOLVER: LU discomposition for solving flow equation
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION A(MAXP,MAXB),B(MAXP),W(MAXP,MAXB)
C
      NB1=NB+1
C----------------------------------------------------------LU discomposition
      DO 10 I=1,N
         DO 20 J=1,NB
            L=NB+J
            DO 30 K=I+1,MIN(N,I+J+NB1-1)
               M=I-K+NB1
               IF (M.EQ.0) GOTO 20
               W(K,M)=A(K,M)/A(I,NB1)
               A(K,L)=A(K,L)-W(K,M)*A(I,J+NB1)
               L=L-1
               IF (L.EQ.0) GOTO 20
30          CONTINUE
20       CONTINUE
10    CONTINUE
C--------------------------------------------------Preliminary substitution 
      DO 40 I=1,N
         S=B(I)
         DO 50 J=MAX(1,I-NB),I-1
            K=J+NB1-I
            S=S-W(I,K)*B(J)
50       CONTINUE
         B(I)=S
40    CONTINUE
C---------------------------------------------------------Final substitution 
      DO 60 I=N,1,-1
         S=B(I)
         DO 70 J=I+1,MIN(I+NB,N)
            L=J-I+NB1
            S=S-A(I,L)*B(J)
70       CONTINUE
         B(I)=S/A(I,NB1)
60    CONTINUE

      RETURN
      END


      SUBROUTINE LU_DISC(A,N,NB,W,MAXP,MAXB)
c *****************************************************************************
c     SUBROUTINE LU_DISC: LU discomposition(only) for solving transport equations
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: R. Juncosa
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION A(MAXP,MAXB),W(MAXP,MAXB)
c      open(1000,FILE='lu_debug.txt',STATUS='unknown')
      NB1=NB+1
      DO 15 I=1,N
         DO 25 J=1,NB
            L=NB+J
            DO 35 K=I+1,MIN(N,I+J+NB1-1)
               M=I-K+NB1
               IF (M.EQ.0) GOTO 25
               W(K,M)=A(K,M)/A(I,NB1)
               A(K,L)=A(K,L)-W(K,M)*A(I,J+NB1)
c               write(1000,2000) I,J,K,M,L,W(K,M),A(K,L),
c     !          A(I,J+NB1),A(I,NB1)
               
               L=L-1
               IF (L.EQ.0) GOTO 25
35          CONTINUE
25       CONTINUE
15    CONTINUE
2000  format('I=',I3,', J=',i3,', K=',i3,' M=',i3,' L=',i3,
     !                   ',W(K,M)=',e12.5,',A(K,L)-',e12.5,
     !          ', A(I,J+NB1)-',e12.5,', A(I,NB1)=',e12.5)  
      RETURN
      END


      SUBROUTINE LU_SUBS(A,N,NB,B,W,MAXP,MAXB)
c *****************************************************************************
c     SUBROUTINE LU_SUBS: LU substitution for solving transport equations
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      DIMENSION A(MAXP,MAXB),B(MAXP),W(MAXP,MAXB)
C
      NB1=NB+1
C--------------------------------------------------Preliminary substitution 
      DO 45 I=1,N
         S=B(I)
         DO 55 J=MAX(1,I-NB),I-1
            K=J+NB1-I
            S=S-W(I,K)*B(J)
55       CONTINUE
         B(I)=S
45    CONTINUE
C--------------------------------------------------------Final substitution
      DO 65 I=N,1,-1
         S=B(I)
         DO 75 J=I+1,MIN(I+NB,N)
            L=J-I+NB1
            S=S-A(I,L)*B(J)
75       CONTINUE
         B(I)=S/A(I,NB1)
65    CONTINUE

      RETURN
      END


CC------------------------Heat package-----------------------------------------


      SUBROUTINE READHEAT(MAXP,MAXQM,NNOD,NMA,POR,PORT,DFMT,DSLT,
     1               DSTT,RHOCW,IDBOT,TP,TFLUX,TALFA,ITFLUX)         
c *****************************************************************************
c     SUBROUTINE READHEAT: Read and initilize input data regarding heat transport
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      COMMON/NHEAT/ ITLAMBM(10)                      !RJ M07/04/97
      COMMON/RHEAT/ AMBDM(10),AMBWM(10),TINM(10)     !RJ M07/04/97
      DIMENSION  PORT(MAXQM),DFMT(MAXQM),DSLT(MAXQM),IDBOT(MAXP),
     1  DSTT(MAXQM),POR(MAXQM),TFLUX(MAXP),ITFLUX(MAXP),TP(MAXP),
     2  TALFA(MAXP)
C-------------------------------Read Water density and specific heat capacity
      READ(7,*)
      WRITE(9,140)
140   FORMAT(///1X,'Water parameters regarding heat transport:',
     1         /1X,'******************************************')
      READ(7,'(2F10.0)')  RHOW,CATW
      WRITE(9,150)       RHOW,CATW
150   FORMAT(2X,'Water density          =',F10.2,
     1      /2x,'Specific heat capacity =',F10.2)        

      RHOCW=RHOW*CATW      
C----------------------------Read aquifer parameters regarding heat transport
      READ(7,*)
      WRITE(9,170)
170   FORMAT(/1X,'Aquifer parameters regarding heat transport:',
     1       /1X,'********************************************')
	       WRITE(9,180)
180   FORMAT(2X,'  No.      RHOS      CATS ITLAMB   LAMBDA0',         !RJ M07/04/97
     1       '     LAMBD     LAMBW       TIN      DSLT',
     1       '      DSTT',
     2      /2X,'  ---       ---       --- ------       ---',
     3       '       ---       ---       ---       ---',
     1       '       ---')                                            !RJ M07/04/97
      DO 190 I=1,NMA
        READ(7,200)   IA,RHOS,CATS,ITLAMB,AMBDA0,AMBD,AMBW,TIN,
     1                DSLT(IA),DSTT(IA)                                !RJ M07/04/97
200     FORMAT(I5,2F10.0,I5,6F10.0)                                    !RJ M07/04/97
        WRITE(9,210)  IA,RHOS,CATS,ITLAMB,AMBDA0,AMBD,AMBW,TIN,
     1                DSLT(IA),DSTT(IA)                                !RJ M07/04/97
210     FORMAT(2X,I5,2F10.2,I7,3F10.2,3F10.2)                          !RJ M07/04/97
C------------------------------------Initialization
        RHOCS=RHOS*CATS
        RATIO=RHOCS/RHOCW
        PORT(I)=(1-POR(I))*RATIO
        IF(ITLAMB.EQ.1) DFMT(I)=AMBDA0/RHOCW                           !RJ M07/04/97
        IF(ITLAMB.EQ.2) DFMT(I)=1.D0/RHOCW                             !RJ M07/04/97
        AMBDM(I)=AMBD                                                  !RJ M07/04/97  
        AMBWM(I)=AMBW                                                  !RJ M07/04/97  
        TINM(I)=TIN                                                    !RJ M07/04/97  
        ITLAMBM(I)=ITLAMB                                              !RJ M07/04/97
190   CONTINUE
C-----------------------Read default value for heat flux not carried by water
      READ(7,*)
      READ(7,'(I5,3F10.0,I5)') IDBOTDF,TPDF,TFLUXDF,TALFADF,ITFLUXDF
      WRITE(9,300)             IDBOTDF,TPDF,TFLUXDF,TALFADF,ITFLUXDF
300   FORMAT(/1X,'Default value of boundary type of heat transp. =',
     1 I6   ,/1X,'Default value of prescribed temperature        =',
     2 F10.2,/1X,'Default value of heat flux not carried by water=',
     3 F10.2,/1X,'Default value of heat conducta. for mixture Bound.=',       
     4 F10.2,/1X,'Default value of code of piecewise function =',I6)        
C-----------------------------------Read data related to nodes for heat flux
      READ(7,*)
      WRITE(9,400)
400   FORMAT(/1X,'heat flux not carried by water for nodes:',
     1       /1X,'*****************************************')
      WRITE(9,405)
405   FORMAT(2X,'  No. IDBOT        TP    TFLUX     TALFA    ITFLUX',
     1      /2X,'   -- -----        --    -----     -----    ------')

      L=1  
410   READ(7,470)  IP,IDBOT(IP),TP(IP),TFLUX(IP),TALFA(IP),ITFLUX(IP)
470   FORMAT(2I5,3F10.0,I5)
420   CONTINUE
      L=L+1
      IF(L.LT.IP)                 THEN
         IDBOT(L)=IDBOT(L-1)
         TP(L)   =TP(L-1)
         TFLUX(L)=TFLUX(L-1)
         TALFA(L)=TALFA(L-1)
         ITFLUX(L)=ITFLUX(L-1)
                                  ELSE
         L=IP
      END IF
      IF(IDBOT(L).EQ. 0)    IDBOT(L)=IDBOTDF
      IF(TP(L)   .EQ.0.0)   TP(L)=TPDF
      IF(TFLUX(L).EQ.0.0)   TFLUX(L)=TFLUXDF
      IF(TALFA(L).EQ.0.0)   TALFA(L)=TALFADF
      IF(ITFLUX(L).EQ.0.0)  ITFLUX(L)=ITFLUXDF

      WRITE(9,520) L,IDBOT(L),TP(L),TFLUX(L),TALFA(L),ITFLUX(L)
520   FORMAT(2X,2I5,3F10.2,I10)

      IF(L.LT.IP)  GOTO 420
      IF(IP.LT.NNOD)  GOTO 410

C      DO I=1,NNOD                          ! for CIEMAT
C         TFLUX(I)=TFLUX(I)*0.8
C      END DO
C----------------------------------------------------------------------------
      RETURN
      END


      SUBROUTINE  TT_HEAT(NELE,NMA,NBAND,TIME,IT,DT,THICKK,PORT,
     1            DFMT,DSLT,DSTT,MAT,VD,DXXT,DXYT,DYYT,NODE,AREA,
     2            BC,GHET,PHET,GPTFLW,BHET,IDBOT,TP,CAUDAL,Q2,W,
     3            XITA2,IOFLU,RHOCW,XX,TFLUX,TALFA,ITFLUX,PORSW,
     4            PORTSW,POR,Y)                                    !rj m14/04/97
c *****************************************************************************
c     SUBROUTINE TT_HEAT: Calculate heat transport
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE  'paramete.inc'

        common/transport/phi(mnod),izoneiw(mnod),izonebw(mnod),
     +     izonerw(mnod),izonem(mnod),izoneg(mnod),izoned(mnod),
     +     izonex(mnod),nnod

      COMMON/heattran/t(mnod),t0(mnod),tbound(mbound),trp(mrech)

      COMMON/BOUNDVH/BOUNDFH(30,600),ITIME,ISTEP,NBOUNDFH !rj variable flow bound
      
      COMMON/BOUNDVC/BOUNDFC(30,600),NBOUNDFC !vari. trans.  bound
      
	DIMENSION GHET(MAXP,MAXB),PHET(MAXP),GPTFLW(MAXP,MAXB),
     1            BHET(MAXP),DXXT(MAXE),DXYT(MAXE),DYYT(MAXE),
     2            CAUDAL(MAXP),Q2(MAXP),MAT(MAXE),por(maxqm),   !rj m14/04/97
     3            PORT(MAXQM),PORSW(MAXE),PORTSW(MAXE),NODE(MAXE,3),        
     4            thickk(maxe),vd(maxe,2),area(maxe),BC(MAXE,6),
	5            TFLUX(MAXP),ITFLUX(MAXP),IDBOT(MAXP),TP(MAXP),
     6            TALFA(MAXP),W(MAXP,MAXB),DFMT(MAXQM),  !JDM 13/1/98 idboc(maxp) eliminated because unused
     7            DSLT(MAXQM),DSTT(MAXQM),XX(MAXP),Y(MAXP)

C
C----------------------------------------------------------------------------
C
      IF(IT.EQ.1 .OR. IOFLU.EQ.1) THEN
        CALL  TT_DISP(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,THICKK,DFMT,DSLT,
     1                DSTT,MAT,VD,DXXT,DXYT,DYYT,PORSW,por)         !RJ M07/04/97
        DO 300 L=1,NELE
          MATL=MAT(L)
          PORTSW(L)= PORSW(L) + PORT(MATL)     ! heat storage term
300     CONTINUE
      ENDIF
C
C----------------------------Construct matrix----------------------
C
      IF(IOFLU.NE.0 .OR. IT.EQ.1 .OR.
     1                    (NBOUNDFC.GT.0 .AND. ISTEP.EQ.1) ) THEN
        CALL CC_MATRIX(MAXP,MAXE,MAXB,MAXQM,NNOD,NELE,NBAND,NMA,THICKK,
     1                 PORTSW,MAT,DXXT,DXYT,DYYT,NODE,AREA,BC,VD,GHET,
     2                 PHET)
      ENDIF
C
C-------------------------------------------------Calculate boundary heat flux
C-------------------------Update heat boundary and recharge conditons
C
      IF(NBOUNDFC.GT.0 .AND. ISTEP.EQ.1)   THEN
        CALL UPDATE_BOUNDT(TFLUX,ITFLUX,TP,IDBOT)
      ENDIF
C
C--------------------------------------------------------------------
C
      IF(IOFLU.NE.0 .OR. IT.EQ.1 .OR.
     1                    (NBOUNDFC.GT.0 .AND. ISTEP.EQ.1)) THEN
        CALL TT_BOUND(NMA,NBAND,IDBOT,TP,CAUDAL,Q2,RHOCW,
     1                GHET,BHET,TFLUX,TALFA)
      ENDIF

      CALL TT_SOLVE(NBAND,TIME,IT,DT,IDBOT,BHET,GHET,
     1              PHET,GPTFLW,W,XITA2,XX,Y)

      RETURN
      END


      SUBROUTINE TT_DISP(MAXP,MAXE,MAXQM,NNOD,NELE,NMA,THICKK,
     1                   DFMT,DSLT,DSTT,MAT,VD,DXX,DXY,DYY,PORSW,por)      !RJ M07/04/97    
c *****************************************************************************
c     SUBROUTINE TT_DISP: Calculate heat dispersion coefficient
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      COMMON/NHEAT/ ITLAMBM(10)                      !RJ M07/04/97
      COMMON/RHEAT/ AMBDM(10),AMBWM(10),TINM(10)     !RJ M07/04/97
      DIMENSION DFMT(MAXQM),DSLT(MAXQM),DSTT(MAXQM),
     1          THICKK(MAXE),MAT(MAXE),PORSW(MAXE),por(maxqm),       !RJ M07/04/97
     2          VD(MAXE,2),DXX(MAXE),DXY(MAXE),DYY(MAXE)

      DO 600 L=1,NELE
         MATL=MAT(L)
         IF(ITLAMBM(MATL).EQ.1)THEN                           !RJ M07/04/97
            DFMTL=DFMT(MATL)
         ELSEIF(ITLAMBM(MATL).EQ.2)THEN                       !RJ M07/04/97
            AUX1=(PORSW(L)/por(matl))**TINM(MATL)                     !RJ M07/04/97
            AUX2=(1-(PORSW(L)/por(matl)))**(1.D0/TINM(MATL))          !RJ M07/04/97
            DFMTL=DFMT(MATL)*(AMBDM(MATL)**AUX2)*
     1            (AMBWM(MATL)**AUX1)                !RJ M07/04/97 
            DFMTL=DFMTL*86400.*0.1/4.184             !RJ M10/04/97 cal/dm d 0C
         ENDIF                                       !RJ M07/04/97

         QX2=VD(L,1)*VD(L,1)     
         QY2=VD(L,2)*VD(L,2)
         QXY=VD(L,1)*VD(L,2)

         if(qx2+qy2 .lt. 0.0d0) write(6,*) 'TT_DISP: QX2+QY2: ',QX2+QY2   !jdm 23/3/99

         QNOR=DSQRT(QX2+QY2)
         IF(QNOR .GT. 1.0D-30) THEN
            QX2=QX2/QNOR
            QY2=QY2/QNOR
            QXY=QXY/QNOR
                               ELSE
            VD(L,1)=0.0D+00
            VD(L,2)=0.0D+00
            QX2=0.0D+00
            QY2=0.0D+00
            QXY=0.0D+00
         END IF
         DXX(L)=DFMTL+DSLT(MATL)*QX2+DSTT(MATL)*QY2     
         DYY(L)=DFMTL+DSTT(MATL)*QX2+DSLT(MATL)*QY2
         DXY(L)=(DSLT(MATL)-DSTT(MATL))*QXY
600   CONTINUE

      RETURN
      END   


      SUBROUTINE TT_BOUND(NMA,NBAND,IDBOT,TP,CAUDAL,Q2,RHOCW,GTRA,BTRA,
     1                    TFLUX,TALFA)
c *****************************************************************************
c     SUBROUTINE TT_BOUND: Count boundary conditions for heat transport
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE  'paramete.inc' 
      
        common/transport/phi(mnod),izoneiw(mnod),izonebw(mnod),
     +     izonerw(mnod),izonem(mnod),izoneg(mnod),izoned(mnod),
     +     izonex(mnod),nnod
      COMMON/heattran/t(mnod),t0(mnod),tbound(mbound),trp(mrech)

      DIMENSION  GTRA(MAXP,MAXB),BTRA(MAXP),TFLUX(MAXP),TALFA(MAXP),
     1           IDBOT(MAXP),TP(MAXP),CAUDAL(MAXP),Q2(MAXP)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C
C--------------------------Count boundary conditions for coefficient matrix
C
      DO 630 I=1,NNOD
        IF(Q2(I).GT.0D0) THEN
          GTRA(I,NBANDS)=GTRA(I,NBANDS)+Q2(I)  ! With areal recharge
        ENDIF 
630   CONTINUE

      DO 635 I=1,NNOD
        IF(CAUDAL(I).GT.0D0) THEN
          GTRA(I,NBANDS)=GTRA(I,NBANDS)+CAUDAL(I) ! With point recharge
        ENDIF 
635   CONTINUE

      DO 600 I=1,NNOD
        IF(IDBOT(I).EQ.1) THEN
          DO 610 II=1,NBANDT
610         GTRA(I,II)=0.D+00
            GTRA(I,NBANDS)=1.D+00
        ELSEIF(IDBOT(I).EQ.3) THEN
            GTRA(I,NBANDS)=GTRA(I,NBANDS) +TALFA(I)/RHOCW
        ENDIF 
600   CONTINUE
C
C-----------------------------Count boundary conditions for independent term
C
      DO 660 I=1,NNOD
        BTRA(I)=0.0
        IF(Q2(I).GT.0D0) THEN
          II=IZONERW(I)
          BTRA(I)=Q2(I)*TRP(II)      ! With areal recharge
        ENDIF
660   CONTINUE

      DO 665 I=1,NNOD
        IF(CAUDAL(I).GT.0D0) THEN
          II=IZONEBW(I)
c	    IF(II .NE. 0) THEN
            BTRA(I)=BTRA(I)+CAUDAL(I)*TBOUND(II)  ! With point recharge
          ENDIF
c        ENDIF
665   CONTINUE

      DO 620 I=1,NNOD
        IF(IDBOT(I).EQ.1) THEN
          BTRA(I)=TP(I)
        ELSEIF(IDBOT(I).EQ.2) THEN
          BTRA(I)=BTRA(I) + TFLUX(I)/RHOCW
        ELSEIF(IDBOT(I).EQ.3) THEN
          BTRA(I)=BTRA(I)+TALFA(I)*TP(I)/RHOCW
        ENDIF
620   CONTINUE

      RETURN
      END
         
                        
      SUBROUTINE TT_SOLVE(NBAND,TIME,IT,DT,IDBOC,BTRA,GTRA,PTRA,
     1                    GPTFLW,W,XITA2,XX,Y)
c *****************************************************************************
c     SUBROUTINE TT_SOLVE: Count storage term and initial concentration for heat 
c     transport. LU Discomposition for solving heat transport equation
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc' 
      
        common/transport/phi(mnod),izoneiw(mnod),izonebw(mnod),
     +     izonerw(mnod),izonem(mnod),izoneg(mnod),izoned(mnod),
     +     izonex(mnod),nnod
      
	COMMON/heattran/t(mnod),t0(mnod),tbound(mbound),trp(mrech)

      DIMENSION GTRA(MAXP,MAXB),PTRA(MAXP),XX(MAXP),Y(MAXP),IDBOC(MAXP),
	1          GPTFLW(MAXP,MAXB),BTRA(MAXP),W(MAXP,MAXB)

      NBANDS=NBAND+1
      NBANDT=2*NBAND+1
C
C-----------------Get value from boundary subroutine for coeffocient matrix
C
      DO 580 I=1,NNOD
        DO 580 J=1,NBANDT
          GPTFLW(I,J)=GTRA(I,J)
580   CONTINUE
C
C-------------------Multiple numerical scheme factor for coefficient matrix
C
      IF(XITA2.LT.1.0) THEN
        DO 590 I=1,NNOD
          IF(IDBOC(I).NE.1) THEN
            DO 600 J=1,NBANDT
              GPTFLW(I,J)=XITA2*GPTFLW(I,J)
600         CONTINUE
          ENDIF 
590     CONTINUE
      ENDIF
C
C-----------------------------------Add storage term to coefficient matrix
C
      DO 620 I=1,NNOD
        IF(IDBOC(I).NE.1) THEN
          GPTFLW(I,NBANDS)=GPTFLW(I,NBANDS)+PTRA(I)/DT
        ENDIF
620   CONTINUE
C
C----------------------------------LU discomposition of coefficient matrix
C
      CALL LU_DISC(GPTFLW,NNOD,NBAND,W,MAXP,MAXB)
C
C-----------------Get values from boundary subroutine for independent term
C
      DO 200 I=1,NNOD
        T(I)=BTRA(I)
200   CONTINUE
C
C---------------------Modify independent term with numerical scheme factor
C
      IF(XITA2.LT.1.0) THEN
        XITA21=(1-XITA2)
        DO 210 I=1,NNOD
          IF(IDBOC(I).NE.1) THEN
            DO 215 J=1,NBANDT
              J1=J+I-NBANDS
              T(I)=T(I) - XITA21*GTRA(I,J)*T0(J1)
215         CONTINUE
          ENDIF 
210     CONTINUE
      ENDIF
C
C-------------------------Count initial concentration for independent term
C
      DO 630 I=1,NNOD
        IF(IDBOC(I).NE.1)  THEN
          T(I)=T(I)+T0(I)*PTRA(I)/DT
        ENDIF
630   CONTINUE
C
C-------------------------------------------------Solve transport equation
C---------------------Directly calculate solution if explicit
C
      IF(XITA2 .EQ. 0.0)  THEN
        DO 763 I=1,NNOD
          IF(IDBOC(I).NE.1) THEN
            T(I)=T(I)*DT/PTRA(I)
          ENDIF
763     CONTINUE
        GOTO 799
      ENDIF
C
C--------------------------------------------LU substitution
C
      CALL LU_SUBS(GPTFLW,NNOD,NBAND,T,W,MAXP,MAXB)

799   CALL TT_WRITE(IT,TIME,XX,Y)
      
	RETURN
      END

	  	  
	SUBROUTINE  TT_WRITE(IT,TIME,XX,Y)
c *****************************************************************************
c     SUBROUTINE TT_WRITE: Write temperature versus space and in time and
c     reset temperature for next step calcualtion
c
c     Written by   : T. Xu
c     Programmed by: T. Xu
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      INCLUDE 'paramete.inc'

        common/transport/phi(mnod),izoneiw(mnod),izonebw(mnod),
     +     izonerw(mnod),izonem(mnod),izoneg(mnod),izoned(mnod),
     +     izonex(mnod),nnod

      COMMON/heattran/t(mnod),t0(mnod),tbound(mbound),trp(mrech)

      COMMON/WRICON/ NWXY,NWDIM,NWTI,NWNOD,NWCOM,NWMIN,IWNOD(30),
     1               IWCOM(30),IWMIN(20),NWTS,NWTT,
     1               INDMAT,NVOL,NWTV,NWTTV,INVOL(50) !RJ M02/04/97
	
      COMMON/control/iswitch,itemp,njacob,iowrite(nfiles)     !JDM 14/4/98

      DIMENSION XX(MAXP),Y(MAXP)

C
C------------------------------------------------ Write temperature in node 
C
	IF (IOWRITE(9) .EQ. 1) THEN
        IF(IT.EQ.1.OR.MOD(IT,NWti).EQ.0) THEN     !rj m10/04/97     
	
          WRITE(81,*)
     
          IF (IT .EQ. 1) THEN 
		  WRITE(81,11) '0.000'
	    ELSE
		  WRITE(81,10) TIME
	    ENDIF
	
          WRITE(81,*)
      
	    IF(NWDIM.EQ.2) THEN
            WRITE(81,13)
	      WRITE(81,14)
            DO 15 I=1,NNOD
              IF (IT .EQ. 1) THEN 
                WRITE(81,20) I,XX(I),Y(I),T0(I)
	        ELSE
                WRITE(81,20) I,XX(I),Y(I),T(I)
	        ENDIF
15          CONTINUE
          ELSE
            WRITE(81,13)
	      WRITE(81,14)
            DO 16 I=1,NNOD,2
              IF (IT .EQ. 1) THEN 
                WRITE(81,20) I,XX(I),Y(I),T0(I)
	        ELSE
                WRITE(81,20) I,XX(I),Y(I),T(I)
	        ENDIF
16          CONTINUE
          ENDIF

	  ENDIF
      ENDIF

10    FORMAT('#Time ===> ',F10.3)
11    FORMAT('#Time ===> ',A5)
13	FORMAT('# Node       X(dm)         Y(dm)       T(C)')
14    FORMAT('#-------------------------------------------')
20    FORMAT(I5,1x,2(E14.5,1x),f7.2)
C
C-----------------------------------------------Write temperature in time
C
      IF (IOWRITE(10) .EQ. 1) THEN
	  IF(IT.EQ.1.OR.MOD(IT,NWTI).EQ.0) THEN
          IF(IT.EQ. 1) THEN
            WRITE(83,30) (IWNOD(I),I=1,NWNOD)
30          FORMAT(/'          ',<NWNOD>(' Node/T(C)  ')/,
     1              '#   Time  ',2X,<NWNOD>(I5,7X))
            WRITE(83,49) (T0(IWNOD(I)),I=1,NWNOD)
          ENDIF
          WRITE(83,50) TIME,(T(IWNOD(I)),I=1,NWNOD)
49		FORMAT('     0.000',1X,<NWNOD>(F7.2,5X))
50        FORMAT(F10.3,1X,<NWNOD>(F7.2,5X))
        ENDIF
	ENDIF
C
C-------Recover the temperatures to initial state for next step calculation
C
      DO 240 I=1,NNOD
        T0(I)=T(I)
240   CONTINUE

      RETURN
      END

C ------------ RJ 2/06/97 --------------------------------
C      SUBROUTINE  DESINTEGR(NBAND,NNOD,VOLUM,GTRA)
C
C  Subrutina de calculo de desintegracion -------------------
C
C      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
C      include 'paramete.inc'
C      include 'common.inc'
C      COMMON/DESIN/ ALAMDA(mpri,mpri) !RJ 2/06/97
C      DIMENSION  GTRA(MAXP,MAXB),VOLUM(MAXP)
C             
C      NBANDS=NBAND+1
C      NBANDT=2*NBAND+1
C      DO I=1,NNOD
C           GTRA(I,NBANDS)=GTRA(I,NBANDS)+Q2(I)  ! With areal recharge
C      CONTINUE

C RJ CALCULATE THE COURANT NUMBER 


      subroutine Courant(maxp,maxe,nnod,nele,XX,Y,node,DT,PORSWD_OLD,
     1           PORSW_D,Vd,Cour)       
c *****************************************************************************
c     SUBROUTINE Courant: Calculate the maximum local Courant
c
c     Written by   : R. Juncosa
c     Programmed by: R. Juncosa
c     Date         :
c     Modified   by: 
c     Arguments    : 
c     References   :
c     Comments     : 
c *****************************************************************************

      IMPLICIT DOUBLE PRECISION(A-H,O-Z),INTEGER(I-N)
      dimension xx(maxp),y(maxp),Vd(maxe,2),PORSWD_OLD(MAXE),
     +          node(maxe,3),PORSW_D(MAXE)
C
      Cour=0.0
      do 100 n=1,nele
          i=node(n,1)
          j=node(n,2)
          l=node(n,3)
          C1=abs(xx(l)-xx(j))
          C2=abs(xx(i)-xx(l))
          C3=abs(xx(j)-xx(i))
          B1=abs(y(j)-y(l))
          B2=abs(y(l)-y(i))
          B3=abs(y(i)-y(j))
          delX=max(C1,C2,C3)
          delY=max(B1,B2,B3)
          CouX=abs(Vd(n,1))*DT*2./(delX*(porswd_old(n)+porsw_d(n)))
          CouY=abs(Vd(n,2))*DT*2./(delY*(porswd_old(n)+porsw_d(n)))
          Cour=max(Cour,CouX,CouY)
100    continue
C
      return
      end

c rj           courant number ******************************** end ***
