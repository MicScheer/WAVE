*CMZ :          23/12/2026  11.03.06  by  Michael Scheer
*CMZ :  4.02/01 26/10/2025  10.56.06  by  Michael Scheer
*CMZ :  4.02/00 11/03/2025  13.14.19  by  Michael Scheer
*CMZ :  4.01/07 02/05/2024  11.53.53  by  Michael Scheer
*CMZ :  4.01/03 12/06/2023  11.10.19  by  Michael Scheer
*CMZ :  4.00/17 15/11/2022  10.11.12  by  Michael Scheer
*CMZ :  4.00/15 14/03/2022  09.02.26  by  Michael Scheer
*CMZ :  4.00/06 05/12/2019  13.19.05  by  Michael Scheer
*CMZ :  4.00/04 05/08/2019  14.06.21  by  Michael Scheer
*CMZ :  4.00/02 12/04/2019  14.50.24  by  Michael Scheer
*CMZ :  3.08/01 02/04/2019  12.40.27  by  Michael Scheer
*CMZ :  3.07/01 29/03/2019  15.44.29  by  Michael Scheer
*CMZ :  3.03/02 02/03/2016  10.29.09  by  Michael Scheer
*CMZ :  3.02/00 28/08/2014  08.52.10  by  Michael Scheer
*CMZ :  3.00/00 11/03/2013  15.12.11  by  Michael Scheer
*CMZ :  2.66/11 25/10/2012  15.10.37  by  Michael Scheer
*CMZ :  2.66/10 04/05/2010  11.49.38  by  Michael Scheer
*CMZ :  2.66/09 29/04/2010  11.46.31  by  Michael Scheer
*-- Author :    Michael Scheer   17/03/2010
      subroutine wpamp
*KEEP,gplhint.
!******************************************************************************
!
!      Copyright 2013 Helmholtz-Zentrum Berlin (HZB)
!      Hahn-Meitner-Platz 1
!      D-14109 Berlin
!      Germany
!
!      Author Michael Scheer, Michael.Scheer@Helmholtz-Berlin.de
!
! -----------------------------------------------------------------------
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy (wave_gpl.txt) of the GNU General Public
!    License along with this program.
!    If not, see <http://www.gnu.org/licenses/>.
!
!    Dieses Programm ist Freie Software: Sie koennen es unter den Bedingungen
!    der GNU General Public License, wie von der Free Software Foundation,
!    Version 3 der Lizenz oder (nach Ihrer Option) jeder spaeteren
!    veroeffentlichten Version, weiterverbreiten und/oder modifizieren.
!
!    Dieses Programm wird in der Hoffnung, dass es nuetzlich sein wird, aber
!    OHNE JEDE GEWAEHRLEISTUNG, bereitgestellt; sogar ohne die implizite
!    Gewaehrleistung der MARKTFAEHIGKEIT oder EIGNUNG FueR EINEN BESTIMMTEN ZWECK.
!    Siehe die GNU General Public License fuer weitere Details.
!
!    Sie sollten eine Kopie (wave_gpl.txt) der GNU General Public License
!    zusammen mit diesem Programm erhalten haben. Wenn nicht,
!    siehe <http://www.gnu.org/licenses/>.
!
!******************************************************************************
*KEND.

*KEEP,trackf90u.
      include 'trackf90u.cmn'
*KEEP,spectf90u.
      include 'spectf90u.cmn'
*KEEP,sourcef90u.
      include 'sourcef90u.cmn'
*KEEP,observf90u.
      include 'observf90u.cmn'
*KEEP,reargf90u.
      include 'reargf90u.cmn'
*KEEP,wfoldf90u.
      include 'wfoldf90u.cmn'
*KEEP,afreqf90u.
      include 'afreqf90u.cmn'
*KEEP,amplif90u.
      include 'amplif90u.cmn'
*KEND.

      use bunchmod
      use clustermod
      use mhbook_mod
      !use waveenv
      use uradphasemod

      IMPLICIT NONE

*KEEP,cmpara.
      include 'cmpara.cmn'
*KEEP,contrl.
      include 'contrl.cmn'
*KEEP,myfiles.
      include 'myfiles.cmn'
*KEEP,track.
      include 'track.cmn'
*KEEP,optic.
      include 'optic.cmn'
*KEEP,sourcef90.
      include 'sourcef90.cmn'
*KEEP,freqs.
      include 'freqs.cmn'
*KEEP,observf90.
      include 'observf90.cmn'
*KEEP,spect.
      include 'spect.cmn'
*KEEP,specdip.
      include 'specdip.cmn'
*KEEP,colli.
      include 'colli.cmn'
*KEEP,wfoldf90.
      include 'wfoldf90.cmn'
*KEEP,wusem.
      include 'wusem.cmn'
*KEEP,ampli.
      include 'ampli.cmn'
*KEEP,uservar.
      include 'uservar.cmn'
*KEEP,phycon.
      include 'phycon.cmn'
*KEEP,primkin.
      include 'primkin.cmn'
*KEEP,strings.
      include 'strings.cmn'
*KEEP,waveenv.
      include 'waveenv.cmn'
*KEND.

      double complex ef(3)

      double precision rmax2,rabs2,rea1,rea2,wpspecnoro,specnoro,bunnoro,
     &  s1,s2,s3,s4,pow,powt,buno,dw,stok(4)

      real*8 corrins,cbu !NIDBUNCH

      real xpho

      integer kfreq,iobsv,jcode,jfreq,jobsv,lastch,ifrmx,iobmx,njobs,ijob,
     &  ifirstch,jliobfr,islash,i,iexist,lun,lun98,nrad,mrad(nobsv+1,mthreads),kalloerr,
     &  lunaphotot,lunaeletot,lunapho,lunaele,kpho,npho,lobsv,lbunch,lbunchtot

      integer iutil_fexist

      character(2048) chfile,cline
      character(256) cstat,cjobnum
      character cslash

      equivalence (cslash,islash)

      wpspecnor=0.0d0


      if (nsource.ne.1) then
        write(6,*)
     &    ' '
        write(6,*)
     &    '*** Error in WPAMP: More then one source not allowd for WPAMP ***'
        write(6,*)
     &    '          *** Program WAVE aborted ***'
        write(lungfo,*)
     &    ' '
        write(lungfo,*)
     &    '*** Error in WPAMP: More then one source not allowd for WPAMP ***'
        write(lungfo,*)
     &    '          *** Program WAVE aborted ***'
        stop
      endif

      if (icluster.gt.0) then

        write(lungfo,*)
        write(lungfo,*)'     WPAMP: Processing spawned runs'
        write(lungfo,*)'     (If some information is missing, please check wave.out of spawned '
     &    //'runs, i.e. ....stage.1/wave.out etc.)'
        write(lungfo,*)

        call util_string_trim(trim(chwavedir),ifirstch,lastch)

        deallocate(nrad_u,stat=kalloerr)
        allocate(nrad_u(nobsv+1))
        nrad_u=0

        njobs=0
        reaima=0.0d0
        spec=0.0d0
        specpow=0.0d0

        corrins=dble(nwinstances)/dble(nwgood)

        callutil_break

        if (corrins.ne.1.0d0) then
          print*,""
          print*,"*** Warning in WPAMP: NOT ALL INSTANCES HAVE FINISHED CORRECTLY: BE CAREFUL, "
     &      //"ESPECIALLY WITH NORMALIZATION!!"
          print*,""
          write(lungfo,*)""
          write(lungfo,*)"*** Warning in WPAMP: NOT ALL INSTANCES HAVE FINISHED CORRECTLY: BE "
     &      //"CAREFUL, ESPECIALLY WITH NORMALIZATION!!"
          write(lungfo,*)""
        endif

        if (istokes.ne.0) stokes=0.0d0

c        if (igenpho.ne.0.and.iphase.ne.0) then
        if (igenpho.ne.0) then
          deallocate(photons_u,stat=kalloerr)
          deallocate(propweights_u,stat=kalloerr)
          deallocate(electrons_u,stat=kalloerr)
          if (ipin.eq.3.or.igenpho.eq.-3) then
            allocate(photons_u(nbunch*nfreq*9),propweights_u(nbunch+1))
          else
            allocate(photons_u(nbunch*nobsv*nfreq*9),propweights_u(nobsv*nbunch+1))
          endif
          allocate(electrons_u(nbunch*5))
          photons_u=0.0
          electrons_u=0.0
          propweights_u=0.0
        endif

        npho=1
        kpho=1

        do njobs=1,nwinstances

          if (iwstat(njobs).ne.0) cycle

          write(cjobnum,*)njobs

          chfile=chwavedir(ifirstch:lastch)//
     &      '/.stage.'//trim(adjustl(cjobnum))//
     &      '/ampgenpho.pho'

          if (iutil_fexist(trim(chfile)).eq.1.and.igenpho.ne.0) then

            if (iphase.eq.0) then

              if (lunaphotot.eq.0) then
                open(newunit=lunaphotot,file='ampgenpho.pho')
                write(cline,*) icode
                cline(1:1)='*'
                cline=trim(cline) // ' ' // trim(code)
                write(lunaphotot,'(a)') trim(cline)
                write(lunaphotot,'(a)') '* Egam x y z yp zp S0 S1 S2 S3 Weight'
                flush(lunaphotot)
              endif

            endif

            open(newunit=lunapho,file=trim(chfile))
            read(lunapho,'(a)') cline
            read(lunapho,'(a)') cline
            do while (.true.)
              if (iphase.ne.0) then
                read(lunapho,*,end=9) photons_u(kpho+5),xpho,
     &            photons_u(kpho+1:kpho+4),
     &            photons_u(kpho+6:kpho+8),
     &            propweights_u(npho)
                npho=npho+1
                kpho=kpho+9
              else
                read(lunapho,'(a)',end=9) cline
                write(lunaphotot,'(a)') trim(cline)
              endif
            enddo
9           continue
            close(lunapho)
            flush(lunaphotot)

          endif !fexist

          chfile=chwavedir(ifirstch:lastch)//
     &      '/.stage.'//trim(adjustl(cjobnum))//
     &      '/ampgenpho.elc'

          if (iutil_fexist(trim(chfile)).eq.1.and.igenpho.ne.0) then

            if (lunaeletot.eq.0) then
              open(newunit=lunaeletot,file='ampgenpho.elc')
              write(cline,*) icode
              cline(1:1)='*'
              cline=trim(cline) // ' ' // trim(code)
              write(lunaeletot,'(a)') trim(cline)
              write(lunaeletot,'(a)') '* i E y z yp zp'
            endif
            open(newunit=lunaele,file=trim(chfile))
            read(lunaele,'(a)') cline
            read(lunaele,'(a)') cline
            do while (.true.)
              read(lunaele,'(a)',end=91) cline
              write(lunaeletot,'(a)') trim(cline)
            enddo
91          close(lunaele)

            flush(lunaeletot)

          endif

          chfile=
     &      chwavedir(ifirstch:lastch)//
     &      '/.stage.'//trim(adjustl(cjobnum))//
     &      '/wave_cluster.dat'

          open(newunit=lun,file=chfile(1:len_trim(chfile)),status='unknown',
     &      err=99)

          read(lun,*)jcode

          read(lun,*) lobsv,lbunch
          lbunchtot=lbunchtot+lbunch

          do iobsv=1,lobsv+1
            read(lun,*) nrad
            nrad_u(iobsv)=nrad_u(iobsv)+nrad
            mrad(iobsv,njobs)=nrad
          enddo

          if (ibunch.ne.0) then

            if (nbunch.eq.1.and.neinbunch.ne.1) then

              do kfreq=1,nfreq
                do iobsv=1,nobsv

                  iobfr=iobsv+nobsv*(kfreq-1)

                  read(lun,*)
     &              jfreq,jobsv

                  if (jfreq.ne.kfreq.or.jobsv.ne.iobsv) then
                    write(lungfo,*)
     &                '*** Error in WPAMP: Bad photon enery or observation point ***'
                    write(6,*)
     &                '*** Error in WPAMP: Bad photon enery or observation point ***'
                    stop '*** Program WAVE aborted ***'
                  endif

                  do i=1,10
                    read(lun,*)rea1,rea2
                    reaima(i,1,iobfr)=rea1+reaima(i,1,iobfr)
                    reaima(i,2,iobfr)=rea2+reaima(i,2,iobfr)
                  enddo

                enddo !iobsv
              enddo !kfreq

              do iobsv=1,nobsv
                read(lun,*)pow
                specpow(iobsv)=specpow(iobsv)+pow*corrins
              enddo

              read(lun,*) wpspecnor,bunnor

              if (njobs.eq.1) then
                read(lun,*)ecsour(1:4,nsource)
                read(lun,*)ecmax(nsource),speccut
              endif

              close(lun)

              dw=(wpspecnoro-wpspecnor)/(wpspecnor+wpspecnoro)

              if (njobs.gt.1.and.Abs(dw).gt.1.0e-12) then
                print*,
     &            '*** Warning in WPAMP: Different normalizations on files ***'
                print*,"Deviation:",sngl(dw)
              else
                wpspecnoro=wpspecnor
              endif

            else if (nbunch.gt.1) then

              do kfreq=1,nfreq
                do iobsv=1,nobsv

                  iliobfr=nsource+nsource*(iobsv-1+nobsv*(kfreq-1))
                  read(lun,*)jliobfr

                  if (jliobfr.ne.iliobfr) then
                    write(lungfo,*)
     &                '*** Error in WPAMP: Bad photon enery or observation point ***'
                    write(6,*)
     &                '*** Error in WPAMP: Bad photon enery or observation point ***'
                    stop '*** Program WAVE aborted ***'
                  endif

                  cbu=1.0d0/mrad(iobsv,njobs)*lbunch

                  read(lun,*)rea1
                  spec(iliobfr)=spec(iliobfr)+rea1*corrins*cbu

                  if (istokes.ne.0) then
                    iobfr=iobsv+nobsv*(kfreq-1)
                    read(lun,*)s1,s2,s3,s4
                    stokes(1,iobfr)=stokes(1,iobfr)+s1*corrins*cbu
                    stokes(2,iobfr)=stokes(2,iobfr)+s2*corrins*cbu
                    stokes(3,iobfr)=stokes(3,iobfr)+s3*corrins*cbu
                    stokes(4,iobfr)=stokes(4,iobfr)+s4*corrins*cbu
                  endif

                enddo !iobsv
              enddo !kfreq

              do kfreq=1,nfreq
                do iobsv=1,nobsv
                  iobfr=iobsv+nobsv*(kfreq-1)
                  do i=1,10
                    read(lun,*)rea1,rea2
                    reaima(i,1,iobfr)=rea1+reaima(i,1,iobfr)
                    reaima(i,2,iobfr)=rea2+reaima(i,2,iobfr)
                  enddo
                enddo !iobsv
              enddo !kfreq

              do iobsv=1,nobsv
                read(lun,*)pow
                specpow(iobsv)=specpow(iobsv)+pow
              enddo

              read(lun,*)specnor,bunnor

              if (njobs.eq.1) then
                read(lun,*)ecsour(1:4,nsource)
                read(lun,*)ecmax(nsource),speccut
              endif

              close(lun)

              if (njobs.gt.1.and.(specnor.ne.specnoro.or.bunnor.ne.bunnoro))
     &          stop
     &          '*** Error in WPAMP: Different normalizations on files ***'

              specnoro=specnor
              bunnoro=bunnor

            endif !neinbunch

c          else

          endif !(ibunch.ne.0) then

        enddo !njobs

        if (igenpho.ne.0) then
          flush(lunaphotot)
          flush(lunaeletot)
          close(lunaphotot)
          close(lunaeletot)
        endif

        npho=npho-1
        kpho=kpho-9

        write(lungfo,*)

        if (nbunch.eq.1.and.neinbunch.ne.1) then
          reaima=reaima/sqrt(dble(nwgood))
          do kfreq=1,nfreq
            do iobsv=1,nobsv
              iliobfr=nsource+nsource*(iobsv-1+nobsv*(kfreq-1))
              ef=dcmplx(reaima(1:3,1,iliobfr),reaima(1:3,2,iliobfr))
              call util_e_to_stokes(ef,wpspecnor,stok)
              spec(iliobfr)=spec(iliobfr)+stok(1)*corrins
              if (istokes.ne.0 .and. nrad_u(iobsv).ne.0) then
                stokes(1,iliobfr)=stokes(1,iliobfr)+stok(1)*corrins/nrad_u(iobsv)/mthreads
                stokes(2,iliobfr)=stokes(2,iliobfr)+stok(2)*corrins/nrad_u(iobsv)/mthreads
                stokes(3,iliobfr)=stokes(3,iliobfr)+stok(3)*corrins/nrad_u(iobsv)/mthreads
                stokes(4,iliobfr)=stokes(4,iliobfr)+stok(4)*corrins/nrad_u(iobsv)/mthreads
              endif
            enddo !iobsv
          enddo !kfreq
        else if (nbunch.gt.1) then
          spec=spec/nwgood
          spectot=spec
          if (istokes.ne.0) stokes=stokes/nwgood
          specpow=specpow/nwgood

        endif

c 2.5.2024        call wpafreq

      else if (icluster.lt.0) then

        print*,""
        print*," Writing wave_cluster.dat"
        print*,""

        open(newunit=lun,file='wave_cluster.dat',status='unknown')

        write(lun,*)icode
        write(lun,*)nobsv,nbunch

        do iobsv=1,nobsv+1
          write(lun,*) nrad_u(iobsv)
        enddo

        callutil_break

        if (iclubun.eq.1.and.neinbunch.ne.1) then

          do kfreq=1,nfreq
            do iobsv=1,nobsv

              iobfr=iobsv+nobsv*(kfreq-1)

              write(lun,*)
     &          kfreq,iobsv

              do i=1,10
                write(lun,*) reaima(i,1,iobfr),reaima(i,2,iobfr)
              enddo

              rabs2=
     &          reaima(1,1,iobfr)**2+
     &          reaima(1,2,iobfr)**2+
     &          reaima(2,1,iobfr)**2+
     &          reaima(2,2,iobfr)**2+
     &          reaima(3,1,iobfr)**2+
     &          reaima(3,2,iobfr)**2

              if(rabs2.gt.rmax2) then
                rmax2=rabs2
                ifrmx=kfreq
                iobmx=iobsv
              endif

            enddo !iobsv
          enddo !kfreq

          if (rmax2.gt.0.0d0) then

            wpspecnor=spec(iobmx+nobsv*(ifrmx-1))/rmax2
            write(lun,*) wpspecnor,bunnor

          else
            write(lun,*)0.0d0
          endif

        else if (iclubun.gt.1) then
          do kfreq=1,nfreq
            do iobsv=1,nobsv

              iliobfr=nsource+nsource*(iobsv-1+nobsv*(kfreq-1))
              write(lun,*)iliobfr
              write(lun,*)spec(iliobfr)

              if (istokes.ne.0) then
                iobfr=iobsv+nobsv*(kfreq-1)
                write(lun,*)stokes(1,iobfr),stokes(2,iobfr),
     &            stokes(3,iobfr),stokes(4,iobfr)
              endif

            enddo !iobsv
          enddo !kfreq

          do kfreq=1,nfreq
            do iobsv=1,nobsv
                iobfr=iobsv+nobsv*(kfreq-1)
                do i=1,10
                  write(lun,*)reaima(i,1:2,iobfr)
                enddo
            enddo !iobsv
          enddo !kfreq

          do iobsv=1,nobsv
            write(lun,*)specpow(iobsv)
          enddo

          write(lun,*) specnor,bunnor

        endif !(nbunch.eq.1) then

        write(lun,*)ecsour(1:4,nsource)
        write(lun,*)ecmax(nsource),speccut

        flush(lun)
        close(lun)

      endif !icluster

      return

99    write(lungfo,*)
     &  '*** Error in WPAMP: File not found'
      write(6,*)
     &  '*** Error in WPAMP: File not found'
      stop '*** Program WAVE aborted ***'

      end
