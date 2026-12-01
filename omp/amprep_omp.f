*CMZ :          22/11/2026  18.21.12  by  Michael Scheer
*CMZ :  4.03/00 07/09/2026  06.06.54  by  Michael Scheer
*CMZ :  4.02/01 11/12/2025  15.57.00  by  Michael Scheer
*CMZ :  4.02/00 28/08/2025  11.50.10  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  13.26.19  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  15.12.26  by  Michael Scheer
*CMZ :  4.01/00 11/02/2023  16.38.29  by  Michael Scheer
*CMZ :  4.00/17 05/12/2022  10.30.41  by  Michael Scheer
*CMZ :  4.00/16 17/09/2022  15.46.32  by  Michael Scheer
*CMZ :  4.00/15 02/06/2022  09.45.10  by  Michael Scheer
*CMZ :  4.00/11 28/06/2021  10.33.06  by  Michael Scheer
*-- Author : Michael Scheer
      subroutine amprep_omp

! Interface WAVE -> urad_phase

*KEEP,trackf90u.
      include 'trackf90u.cmn'
*KEEP,spectf90u.
      include 'spectf90u.cmn'
*KEND.

      use sourcef90
      use observf90
      use afreqf90
      use bunchmod
      use uradphasemod
      use omp_lib

      implicit none

*KEEP,datetime.
      include 'datetime.cmn'
*KEEP,contrl.
      include 'contrl.cmn'
*KEEP,cmpara.
      include 'cmpara.cmn'
*KEEP,track.
      include 'track.cmn'
*KEEP,track0.
      include 'track0.cmn'
*KEEP,spect.
      include 'spect.cmn'
*KEEP,observ.
      include 'observ.cmn'
*KEEP,sourcef90.
      include 'sourcef90.cmn'
*KEEP,freqs.
      include 'freqs.cmn'
*KEEP,ampli.
      include 'ampli.cmn'
*KEEP,ellip.
      include 'ellip.cmn'
*KEEP,wfoldf90.
      include 'wfoldf90.cmn'
*KEEP,optic.
      include 'optic.cmn'
*KEEP,b0scglob.
      include 'b0scglob.cmn'
*KEEP,depola.
      include 'depola.cmn'
*KEEP,phasef90.
      include 'phasef90.cmn'
*KEEP,phycon.
      include 'phycon.cmn'
*KEEP,uservar.
      include 'uservar.cmn'
*KEND.

      real, dimension(:), allocatable:: photons,propweights

      double precision step,sigzp,sigz,sigyp,sigy,perlen,shift,ephmin,ephmax,
     &  ebeam,disp,dispp,curr,beffh,beffv,pherror,pw,ph,xbeta,s0threshd,
     &  beth,alphh,betv,alphv,de,disph,dispph,dispv,disppv,specnor_si,dzprop,dyprop

      real y,z,yp,zp,zpg,zpel,zg,zel,yg,ypg,yel,ypel,dpp

      integer :: modewave=1,icohere,nelec,neleco,noranone,modebunch,npinz,npiny,
     &  modepin,modepino,modesphere,nper,nepho,l,lunapho,lunaele,ihbuncho,
     &  ndimapho=9,iepho,i,ndimpho,npho,kalloerr,iobsv,kfreq,iz,iy,iobs

      character(2048) comlin
      character(64) c64

      SPECNOR_SI= !merke/synchrotron_radiation.txt
     &  dmycur ! Strom
     &  /echarge1/hbar1*clight1/PI1*EPS01
     &  *banwid !BW

      modewave=1
      ifixphase_u=1

      step=1.0d0/dble(myinum)*1000.0d0

      perlen=phrperl*1000.0d0
      shift=phrshift*1000.0d0
      beffv=phrb0v
      beffh=phrb0h
      nper=kampli

      nepho=nfreq
      ephmin=freq(1)
      ephmax=freq(nfreq)

      if (rpinsph.gt.0.0d0) modesphere=1

      if (ipin.ne.0) then
        npiny=nobsvy
        npinz=nobsvz
      else
        npiny=1
        npinz=1
      endif

c      if (ipin.eq.3) then
c        ph=pinh*1000.0d0
c        pw=pinw*1000.0d0
c      else
        ph=(obsv(2,nobsv)-obsv(2,1))*1000.0d0
        pw=(obsv(3,nobsv)-obsv(3,1))*1000.0d0
c      endif

      xbeta=phrxbeta
      beth=phrbetah
      alphh=phralphah
      disph=phrdisph
      dispph=phrdispph

      betv=phrbetav
      alphv=phralphav
      dispv=phrdispv
      disppv=phrdisppv

      de=phrespread
      pherror=phrerror

      bunchlen=phrbunlen
      modebunch=iubunch

      igenpho_u=igenpho
      phgshift_u=phgshift

      if (ibunch.eq.0) then

        icohere=0
        nelec=1
        noranone=1
        modepin=0

        if (ifold.ne.0) then
          if (ifold.ne.1) then
            write(6,*) ''
            write(6,*) '--- Warning in ampre_omp: IFOLD set, but not 1, setting it to 1 ---'
            write(lungfo,*)''
            write(lungfo,*)'--- Warning in ampre_omp: IFOLD set, but not 1, setting it to 1 ---'
            ifold=1
          endif
        endif

        deallocate(photons_u,propweights_u,stat=kalloerr)
        allocate(photons_u(9*nobsv*nfreq),propweights_u((nobsv*nfreq)+1))
        photons_u=0.0
        propweights_u=0.0

      else

        if (nbunch.gt.1.and.neinbunch.gt.1) then
          write(6,*) '*** Error in ampre_omp: Both, NBUNCH and NEINBUNCH > 1. This is not allowed here.'
          print*
          write(lungfo,*)'*** Error in ampre_omp: Both, NBUNCH and NEINBUNCH > 1. This is not allowed here.'
          stop "*** Program WAVE terminated ***"
        endif

        if (neinbunch.gt.1) then
          icohere=1
          nelec=max(neinbunch,nelec)
        else
          icohere=0
          nelec=max(nbunch,nelec)
        endif

        if (ibunch.eq.-1) then
          noranone=1
        else
          noranone=0
        endif

        if (ipin.eq.0.or.ipin.eq.1) then
          modepin=0
        else
          modepin=1
        endif

        allocate(photons_u(9*nelec*nfreq),propweights_u(nelec*nfreq+1))
        photons_u=0.0
        propweights_u=0.0

      endif !ibunch

      modepino=modepin
      ihbuncho=ihbunch
      neleco=nelec

      if (igenpho.ne.0.and.iphase.ne.0) then

        modepin=0
        modepin_u=0
        nelec_u=1
        nelec=1
        emith_u=0.0d0
        emitv_u=0.0d0
        espread_u=0.0d0
        Ifieldprop_u = 0
        ihbunch=0
        ihbunch_u=0
        igenpho_u=0

c        call urad_amprep(modewave)
        call urad_phase(
     &    mthreads,nelec,noranone,icohere,modebunch,bunchlen,bunchcharge,ihbunch,
     &    perlen,shift,nper,beffv,beffh,
     &    dmyenergy,dmycur,step,nlpoi,
     &    pincen*1000.0d0,pw,ph,npiny,npinz,modepin,modesphere,
     &    nepho,ephmin,ephmax,banwid,
     &    xbeta,beth,alphh,betv,alphv,de,phremith,phremitv,
     &    disph,dispph,dispv,disppv,
     &    modeph,pherror,phgshift,modewave
     &    )

        if (iphfold.ne.0) then
          write(lungfo,*)""
          write(lungfo,*)"     *** Warning in amprep_omp: IPHFOLD is not zero will be ignored ***"
          write(lungfo,*)""
          write(6,*)""
          write(6,*)"     *** Warning in amprep_omp: IPHFOLD is not zero will be ignored ***"
          write(6,*)""
        endif

        if (mphasey.eq.-9999) then
          write(lungfo,*)""
          write(lungfo,*)"     *** Warning in amprep_omp: MPHASEY=-9999 will be ignored ***"
          write(lungfo,*)""
          write(6,*)""
          write(6,*)"     *** Warning in amprep_omp: MPHASEY=-9999 will be ignored ***"
          write(6,*)""
        endif

        if (mphasez.eq.-9999) then
          write(lungfo,*)""
          write(lungfo,*)"     *** Warning in amprep_omp: MPHASEZ=-9999 will be ignored ***"
          write(lungfo,*)""
          write(6,*)""
          write(6,*)"     *** Warning in amprep_omp: MPHASEZ=-9999 will be ignored ***"
          write(6,*)""
        endif

        mphasey=max(nphasey,mphasey)
        mphasez=max(nphasez,mphasez)

        npinzprop_u=mphasez
        npinyprop_u=mphasey
        nobsvprop_u=npinzprop_u*npinyprop_u
        pinxprop_u=phcenx
        pinwprop_u=phceny
        pinhprop_u=phcenz
        pinhprop_u=phhig
        pinwprop_u=phwid

        callutil_break

        spec(:)=stokes_u(1,:)

        stokes=stokes_u

        do iobsv=1,nobsv
          do iepho=1,nepho
            iobfr=iobsv+nobsv*(iepho-1)
            reaima(1:3,1,iobfr)=dreal(arad_u(1:3,iobfr))
            reaima(1:3,2,iobfr)=dimag(arad_u(1:3,iobfr))
            reaima(6:8,1,iobfr)=dreal(arad_u(4:6,iobfr))
            reaima(6:8,2,iobfr)=dimag(arad_u(4:6,iobfr))
c            iy=iobsv/npiny+1
c            iz=iobsv-(iy-1)*nobsvz
c            write(77,*) iz,iy,obsv(:,iobsv),reaima(3,1:2,iobfr)
          enddo
        enddo

c        flush(77)

        modusspect=9
        call phase_omp

c        call urad_phase_prop_classic(mthreads_u)
c        stokesprop_u=stokesprop_u*specnor_si/1.0d6

        modepin=modepino
        modepin_u=modepino
        nelec=neleco
        ihbunch=ihbuncho
        nelec_u=nelec
        emith_u=phremith
        emitv_u=phremitv
        espread_u=espread
        igenpho_u=igenpho

      endif

      call urad_phase(
     &  mthreads,nelec,noranone,icohere,modebunch,bunchlen,bunchcharge,ihbunch,
     &  perlen,shift,nper,beffv,beffh,
     &  dmyenergy,dmycur,step,nlpoi,
     &  pincen*1000.0d0,pw,ph,npiny,npinz,modepin,modesphere,
     &  nepho,ephmin,ephmax,banwid,
     &  xbeta,beth,alphh,betv,alphv,de,phremith,phremitv,
     &  disph,dispph,dispv,disppv,
     &  modeph,pherror,phgshift,modewave
     &  )

      !print*,"amprep_omp",photons_u(1)

      stokes_u=stokes_u*1.0d6
      arad_u=arad_u*1.0d3
      pow_u=pow_u*1.0d6

      if (ibunch.ne.0) then

        if(ihbunch.ne.0.and.igenpho.eq.0) then
          fbunch_u(4:14,:)=fbunch_u(4:14,:)/1000.0d0
          fbunch_u(17:19,:)=fbunch_u(17:19,:)/1000.0d0
          fbunch_u(22:26,:)=fbunch_u(22:26,:)*1.0d6
          fbunch_u(30:41,:)=fbunch_u(30:41,:)*1.0d3
        endif

        stokes_u=stokes_u/nbunch
        arad_u=arad_u/nbunch
        pow_u=pow_u/nbunch

      endif

      callutil_break

      if (igenpho.ne.0) then

        ndimpho=size(photons_u)
        npho=ndimpho/9

        allocate(photons(ndimpho),propweights(size(propweights_u)))

        s0threshd=dble(s0thresh)

        call urad_source_folded_photons(nelec,iphase,nepho,ndimpho,npho,
     &    photons,propweights,s0threshd)

        open(newunit=lunapho,file='ampgenpho.pho')
        comlin='* ampgenpho.pho'
        write(lunapho,'(a)') trim(comlin)
        comlin='* Egam x y z yp zp S0 S1 S2 S3 Weight'
        write(lunapho,'(a)') trim(comlin)

        npho=0
        do l=1,int(size(photons)),9
          npho=npho+1
          yg=photons(l+1)/1000.
          zg=photons(l+2)/1000.
          ypg=photons(l+3)/1000.
          zpg=photons(l+4)/1000.
          if (iphase.eq.0) then
            write(lunapho,*)
     &        photons(l:l),pincen(1),yg,zg,ypg,zpg,
     &        photons(l+5:l+8),'1.0'
          else
c            if (abs(zg).le.phwid/2.0d0.and.abs(yg).le.phhig/2.0d) then
              write(lunapho,*)
     &          photons(l:l),pincen(1),yg,zg,ypg,zpg,
     &          photons(l+5:l+8),propweights(npho)
c            endif
          endif
        enddo

        if (electrons_u(1).ne.-9999.) then

          open(newunit=lunaele,file='ampgenpho.elc')
          comlin='* ampgenpho.elc'
          write(lunaele,'(a)') trim(comlin)
          comlin='* i y z yp zp E'
          write(lunaele,'(a)') trim(comlin)

          do l=1,size(electrons_u),5
            if (electrons_u(l).eq.-9999.) then
              exit
            endif
            yel=electrons_u(l)*1000.
            zel=electrons_u(l+1)*1000.
            ypel=electrons_u(l+2)*1000.
            zpel=electrons_u(l+3)*1000.
            dpp=electrons_u(l+4)
            write(lunaele,*) l,dmyenergy*(1.0+dpp),yel,zel,ypel,zpel
          enddo
        endif

      endif !(igenpho.gt.0)

      return
      end
