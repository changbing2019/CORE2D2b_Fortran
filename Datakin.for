        subroutine datakin(time_unit)                   !m09/02/99 (zhang)
c *****************************************************************************
c     SUBROUTINE datakin(time_unit): This subroutine read and assign kinetic parameters 
c
c     Written by   : 
c     Programmed by: 
c     Date         :
c     Modified   by: G.Zhang
c     Arguments    : time_unit
c     References   : C.Ayora
c     Comments     : 
c *****************************************************************************        
c
        include 'paramete.inc'
        include 'common.inc'
        dimension nacatdum(10,5),pcatdum(10,5),rkdum(10),dinsdum(10),
     +    foradum(10),ncatdum(10),icount(mmin)
        character*20 namedum,nacatdum
        character*80 reference,label 
        character*6 time_unit
c-------------------------------------------------------
c
        if(time_unit.eq.'year') timedum=365.0d0*24.0d0*60.0d0*60 !14/04/99 (zhang)
        if(time_unit.eq.'month') timedum=30.0d0*24.0d0*60.0d0*60 !14/04/99 (zhang)
        if(time_unit.eq.'day') timedum=24.0d0*60.0d0*60          !14/04/99 (zhang)
        if(time_unit.eq.'hour') timedum=60.0d0*60                !09/02/99 (zhang)
        if(time_unit.eq.'minute') timedum=60                     !09/02/99 (zhang)
        if(time_unit.eq.'second') timedum=1                      !09/02/99 (zhang)
c
c  open kinetic data file
        open(unit=126,file='kinetics.dat',status='old',err=5000)
c        open(26,file='[k_retaco.tranqui.tranki.program.tkproof]
c     .        kinetics.dat',status='old',err=5000)
        write (*,'(A58,A6)') 
     +   '          --> reading database kinetics. The time unit is ',     !09/02/99 (zhang)
     +   time_unit                                                         !09/02/99 (zhang)
        write (2,*)
        write (2,*) '           --> used database kinetics'
        write (2,'(A45,A6)') 
     +   '            The time unit of this problem is ',time_unit         !09/02/99 (zhang)
        write (2,*)
c
c  read  database
        read (126,'(a)') label
        mincount=0
20      continue
        if (mincount.ge.nminkin) go to 4000
        read (126,*,err=5001) namedum,nkindum,eadum,threshdum,reference
        if (namedum.eq.'null') go to 4000
        do k=1,nkindum
        read (126,*,err=5002) rkdum(k),dinsdum(k),foradum(k),ncatdum(k),
     +   (nacatdum(k,kk),pcatdum(k,kk),kk=1,ncatdum(k))
        end do

c  assign kinetic values to minerals  
c        write(121,*)  
        do 100 m=1,nmin        
	    if (imeq(m).eq.0) go to 100
          if (namedum.eq.namin(m)) then
            mincount=mincount+1
            icount(m)=1
            write (2,6001) namedum,nkindum,eadum,threshdum,reference
              nkin(m)=nkindum
              ea(m)=eadum
              thresh(m)=threshdum
            do k=1,nkindum
              if (ncatdum(k).eq.0)
     +        write (2,6003) rkdum(k),dinsdum(k),foradum(k),ncatdum(k)
              if (ncatdum(k).gt.0)
     +        write (2,6002) rkdum(k),dinsdum(k),foradum(k),ncatdum(k),
     +        (nacatdum(k,kk),pcatdum(k,kk),kk=1,ncatdum(k))
              rk(m,k)=rkdum(k)*timedum*1.0d-2                     !in mol/dm2/specific time unit (zhang)
              dins(m,k)=dinsdum(k)
              fora(m,k)=foradum(k)
            do 50 kk=1,ncatdum(k)
              do j=1,npri+naqx
		    pcat(m,k,j)=0.0                                       !2/nov/99 zh               
              if (j.le.npri.and.nacatdum(k,kk).eq.napri(j)) then    !28/oct/99 zh antes es naaqt()
              pcat(m,k,j)=pcatdum(k,kk)
              go to 50
              end if
              if (j.gt.npri.and.nacatdum(k,kk).eq.naaqx(j-npri)) then !28/oct/99 zh antes es naaqt()
              pcat(m,k,j)=pcatdum(k,kk)
              go to 50
              end if
             end do
c
	     if(nacatdum(k,kk).eq.'pH') then                    !2/nov/99 zh (acount for writting 'H+' or 'h+' in 'pH')
		    pcat(m,k,npri+naqx+1)=pcatdum(k,kk)             !2/nov/99 zh catalytical effection of pH(the same with H+ or h+
           else                                               !           :
		    pcat(m,k,npri+naqx+1)=0.0                       !2/nov/99 zh catalytical effection of pH
			goto 50                                         !           :
		 endif	                                            !           :
		 if(nacatdum(k,kk).eq.'Eh') then                    !           :
		    pcat(m,k,npri+naqx+2)=pcatdum(k,kk)             !2/nov/99 zh catalytical effection of Eh  
           else                                               !           :
		    pcat(m,k,npri+naqx+2)=0.0                       !2/nov/99 zh catalytical effection of Eh
			goto 50                                         !           :
	     endif		                                        !2/nov/99 zh
c
           write (*,*) 'catalyst is not aq.species: ',nacatdum(k,kk)
c
           stop 
50        continue
         end do
        end if   
100     continue

        go to 20
4000    continue

c       check all minerals are in the kinetic database
        do m=1,nmin
          if (imeq(m).gt.0.and.icount(m).eq.0) then
          write (*,*) ' mineral missing in kinetics.dat:',namin(m)        
          write (2,*)
          write (2,*) ' mineral missing in kinetics.dat:',namin(m)        
          stop
          end if
       end do

        close (unit=126)
        return

5000    write (*,*) ' error opening kinetics.dat: stop'
        stop
5001    write (*,*) ' error reading kinetics.dat: stop'
        stop
5002    write (*,*) 'error reading mineral ',namedum,': stop'
        stop
6001    format (/,1x,a10,2x,i1,2x,f6.2,2x,f6.2,4x,a60)
6002    format (13x,e9.2,2f6.2,2x,i2,<ncatdum(k)>(2x,a8,2x,f4.2))
6003    format (13x,e9.2,2f6.2,2x,i2)
        end

