      implicit double precision (a-h,o-z)
      implicit integer (i-n)
	parameter (mpri=35,maqx=75,maqt=mpri+maqx,mmin=19,mgas=5,
     +   mexc=6,mads=5,msec=maqx+mmin+mgas+mexc+mads,mtot=mpri+msec,
     +   nc=mpri,nm=mmin,ng=mgas,ndim=mtot,mspec=maqx,ntmp=8,mbas=10,
     +   mnr=mpri+mmin+mgas+2,nfiles=50,
     +   maxnpr=mpri,maxnse=maqx,maxnmi=mmin,maxnex=mexc,maxnad=mads)       
	parameter (faraday=96485.3090D0, rgas=8.314510D0, epsi=7.08D-11)
	parameter (mnod=4000,mbound=10,mrech=10,nrk=10,                   !10/nov  nrk is new zh
     +   maxp=mnod,maxe=10000,maxb=300,maxqm=10)

c	parameter (mnod=3000,mbound=10,mrech=10,nrk=10,                   !10/nov  nrk is new zh
c     +   maxp=mnod,maxe=4000,maxb=500,maxqm=10)


C
C---------------Explanation of the above array dimension variables-----------
C
C        MAXP=MNOD        Maximum number of nodes
C        MAXE             Maximum number of triangular elements
C        MAXB             Maximum width of band
C        MAXQM            Maximum number of aquifer material zones
C        MPRI=NC          Maximum number of primary species
C        MAQX=MAXNSE      Maximum number of secondry species
C        MMIN=NM          Maximum number of minerals
C        MGAS=NG          Maximum number of gases
C        MEXC             Maximum number of exchangable species
C        MADS             Maximum number of adsorbed species
C        MBASE            Maximum number of bases
C        MBOUND           Maximum number of boundary (+ injecting) water types
C        MRECH            Maximum number of area recharge water types
C        NRK              Maximum number of kinetic reactions for minerals
C
C---------------------------------------------------------------------------
