*CMZ :          01/12/2026  15.23.03  by  Michael Scheer
*CMZ :  4.03/00 08/09/2026  12.41.50  by  Michael Scheer
*CMZ :  4.02/01 31/08/2026  07.37.54  by  Michael Scheer
*CMZ :  4.02/00 13/09/2025  10.16.17  by  Michael Scheer
*CMZ :  4.01/07 13/08/2024  10.11.51  by  Michael Scheer
*CMZ :  4.01/05 26/04/2024  10.49.56  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  15.30.57  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  17.13.05  by  Michael Scheer
*CMZ :  4.01/00 21/02/2023  16.51.29  by  Michael Scheer
*-- Author : Michael Scheer

      subroutine urad_get_photons(
     &  nelec,noranone,
     &  perlen,shift,nper,beffv,beffh,
     &  nharm,harm,
     &  ebeam,curr,step,
     &  pinx,piny,pinz,pinw,pinh,npiny,npinz,modepin,
     &  nepho,ephmin,ephmax,
     &  xbeta,betah,alphah,betav,alphav,espread,emith,emitv,
     &  disph,dispph,dispv,disppv,
     &  modeph,pherror,phgshift,modewave,
     &  ifieldprop,npinzprop,npinyprop,
     &  pinxprop,pinwprop,pinhprop,
     &  ndimpho,npho,photons,propweights,s0thresh)

      use omp_lib
      use uradphasemod

      implicit none

*KEEP,phyconparam.
      include 'phyconparam.cmn'
*KEND.

      complex*16 rea(3),expsh

      real*8
     &  perlen,shift,
     &  beffv,beffh,harm,
     &  ebeam,curr,step,
     &  pinx,piny,pinz,pinw,pinh,
     &  ephmin,ephmax,
     &  xbeta,betah,alphah,betav,alphav,espread,emith,emitv,
     &  disph,dispph,dispv,disppv,
     &  pherror,phgshift,
     &  pinxprop,pinwprop,pinhprop,
     &  df,z,zmin,dz,y,ymin,dy,dyprop,dzprop,
     &  wlen1,rhv,perl,park,harm1,gamma,b0eff,s0thresh

      integer nelec,noranone,nper,npiny,npinz,modepin,nepho,modeph,ifieldprop,iepho,modewave,nharm,
     &  i,iz,iy,k,ierr,iobs,icbrill,ifrq,iobfr,ndimpho,nobsvprop,npinzprop,npinyprop,l,npho,
     &  iobrf

      integer :: igenpho=1

      integer ModeRan,ihbunch !All grid points (zero) or Nelec random grid points (not zero)

      real photons(9*npho),propweights(npho)

      real s0ran(3)

      real*8 :: SPECNOR_SI = 5.0007272079722076d+39

      moderan=1
      icluster_u=0

      igenpho_u=igenpho

      ebeam_u=ebeam
      gamma_u=ebeam_u/emassg1

      if (modewave.eq.-1) mthreads_u=OMP_GET_MAX_THREADS()
      !mthreads_u=1
      !print*,"mthreads!!"

      npinzo_u=npinz
      npinyo_u=npiny

      nelec_u=nelec
      noranone_u=noranone
      icohere_u=0
      bunchlen_u=0.0d0
      bunchcharge_u=0.0d0

      if (modewave.eq.-1) ihbunch_u=0
      ihbunch=ihbunch_u

      if (nharm.gt.0.and.harm.gt.0.0d0) then

        gamma=ebeam/emassg1

        harm1=harm/nharm
        wlen1=wtoe1/abs(harm/nharm)

        perl=perlen/1000.0d0
        park=2.0d0*(wlen1/(perl*1.0d9/2.0d0/gamma**2)-1.0d0)

        if (park.lt.0.0d0) then
          write(6,*)
     &      '*** Error in urad_get_photons_main:'
          write(6,*)
     &      'Inconsistent values of nharm, harm, and perlen'
          write(6,*)' '
          stop
        endif

        park=sqrt(park)
        b0eff=park/(echarge1*perl/(2.*pi1*emasskg1*clight1))

        if (beffh.eq.0.0d0.and.beffv.ne.0d0) then
          beffv=beffv/abs(beffv)*b0eff
        else if (beffv.eq.0.0d0.and.beffh.ne.0d0) then
          beffh=beffh/abs(beffh)*b0eff
        else
          rhv=beffh/beffv
          beffh=b0eff/sqrt(1.0d0+1.0d0/rhv**2)*beffh/abs(beffh)
          beffv=beffh/rhv
        endif
      endif

      perlen_u=perlen/1000.0d0
      shift_u=shift/1000.0d0
      nper_u=nper
      beffv_u=beffv
      beffh_u=beffh

      step_u=step/1000.0d0
      nstep_u=max(1,nint(perlen_u/step_u))

      curr_u=curr

      pincen_u=[pinx,piny,pinz]/1000.d0
      pinw_u=pinw/1000.0d0
      pinh_u=pinh/1000.0d0
      npiny_u=npiny
      npinz_u=npinz
      modepin_u=modepin

      ephmin_u=ephmin
      ephmax_u=ephmax
      banwid_u=0.001d0
      nepho_u=nepho

      npiny_u=max(1,npiny_u)
      npinz_u=max(1,npinz_u)

      phgshift_u=0.0d0

      nobsv_u=npiny_u*npinz_u
      nobsv_u=npiny_u*npinz_u

      deallocate(arad_u,stat=ierr)
      deallocate(epho_u,stat=ierr)
      deallocate(obsv_u,stat=ierr)
      deallocate(specpow_u,stat=ierr)
      deallocate(stokes_u,stat=ierr)
      deallocate(pow_u,stat=ierr)
      deallocate(nrad_u,stat=ierr)
      deallocate(photons_u,stat=ierr)
      deallocate(electrons_u,stat=ierr)
      deallocate(fbunch_u,stat=ierr)

      allocate(arad_u(6,nobsv_u*nepho_u))
      allocate(epho_u(nepho_u))
      allocate(obsv_u(3,nobsv_u))
      kalloobsv_u=nobsv_u
      allocate(specpow_u(nobsv_u))
      allocate(stokes_u(4,nobsv_u*nepho_u))
      kallostokes_u=nobsv_u*nepho_u
      allocate(pow_u(nobsv_u))
      allocate(nrad_u(nobsv_u+1))
      allocate(photons_u(9*npho))
      allocate(electrons_u(5*nelec_u))
      if (ihbunch_u.gt.0) then
        allocate(fbunch_u(41,(nelec_u/ihbunch_u+1)*nepho_u))
      endif

      photons_u=0.0
      arad_u=(0.0d,0.0d0)
      specpow_u=0.0d0
      stokes_u=0.0d0
      pow_u=0.0d0
      nrad_u=0

      !allutil_break

      if (npiny_u.eq.1) then
        dy=0.0d0
        ymin=pincen_u(2)
      else
        dy=pinh_u/(npiny_u-1)
        ymin=pincen_u(2)-pinh_u/2.0d0
      endif

      if (npinz_u.eq.1) then
        dz=0.0d0
        zmin=pincen_u(3)
      else
        dz=pinw_u/(npinz_u-1)
        zmin=pincen_u(3)-pinw_u/2.0d0
      endif

      iobs=0
      y=ymin-dy
      do iy=1,npiny_u
        y=y+dy
        z=zmin-dz
        if (abs(y).le.1.0d-15) y=0.0d0
        do iz=1,npinz_u
          iobs=iobs+1
          z=z+dz
          if (abs(z).le.1.0d-15) z=0.0d0
          obsv_u(1,iobs)=pincen_u(1)
          obsv_u(2,iobs)=y
          obsv_u(3,iobs)=z
        enddo
      enddo

      nepho_u=max(1,nepho_u)

      if (nepho_u.gt.1) then
        df=(ephmax-ephmin)/(nepho_u-1)
        do i=1,nepho_u
          epho_u(i)=ephmin+(i-1)*df
        enddo
      else
        epho_u(1)=(ephmin+ephmax)/2.0d0
      endif

      xbeta_u=xbeta
      betah_u=betah
      alphah_u=alphah
      betav_u=betav
      alphav_u=alphav
      emith_u=emith/1.0d9
      emitv_u=emitv/1.0d9
      disph_u=disph
      dispph_u=dispph
      dispv_u=dispv
      dispph_u=disppv
      espread_u=espread

      modeph_u=modeph
      pherror_u=pherror

      if (ifieldprop.ne.0) then
        nobsvprop=npinzprop*npinyprop
        npinzprop_u=npinzprop
        npinyprop_u=npinyprop
        nobsvprop_u=nobsvprop
        pinxprop_u=pinxprop
        pinwprop_u=pinwprop
        pinhprop_u=pinhprop
        deallocate(obsvzprop_u,obsvyprop_u,obsvprop_u,aradprop_u,stokesprop_u,stat=ierr)
        allocate(
     &    obsvzprop_u(npinzprop),obsvyprop_u(npinyprop),obsvprop_u(3,nobsvprop),
     &    aradprop_u(6,nobsvprop*nepho),stokesprop_u(4,nobsvprop*nepho))
        aradprop_u=(0.0d0,0.0d0)
        stokesprop_u=0.0d0
        !all util_break
        dyprop=pinhprop/dble(max(1,npinyprop-1))/1000.0d0
        dzprop=pinwprop/dble(max(1,npinzprop-1))/1000.0d0
        obsvyprop_u(1)=-pinhprop/2.0d0/1000.0d0
        do iy=2,npinyprop
          obsvyprop_u(iy)=obsvyprop_u(iy-1)+dyprop
          if (abs(obsvyprop_u(iy)).lt.1.0d-12) obsvyprop_u(iy)=0.0d0
        enddo
        obsvzprop_u(1)=-pinwprop/2.0d0/1000.0d0
        do iz=2,npinzprop
          obsvzprop_u(iz)=obsvzprop_u(iz-1)+dzprop
          if (abs(obsvzprop_u(iz)).lt.1.0d-12) obsvzprop_u(iz)=0.0d0
        enddo
        iobs=0
        do iy=1,npinyprop
          do iz=1,npinzprop
            iobs=iobs+1
            obsvprop_u(1,iobs)=pinxprop/1000.0d0
            obsvprop_u(2,iobs)=obsvyprop_u(iy)
            obsvprop_u(3,iobs)=obsvzprop_u(iz)
          enddo
        enddo
        !all util_break
        if (modepin.ne.0) then
          modepin_u=0
          nelec_u=1
          emith_u=0.0d0
          emitv_u=0.0d0
          espread_u=0.0d0
          Ifieldprop_u = 0
          ihbunch_u=0
          call urad_amprep(modewave)
          call urad_phase_prop_classic(mthreads_u)
          stokesprop_u=stokesprop_u*specnor_si/1.0d6
          modepin_u=1
          nelec_u=nelec
          emith_u=emith/1.0d9
          emitv_u=emitv/1.0d9
          espread_u=espread
        endif
      endif

      ihbunch_u=ihbunch

      call urad_amprep(modewave)

      stokes_u=stokes_u/1.0d6

      nelec=nelec_u

      call urad_source_folded_photons(nelec,ifieldprop,nepho,ndimpho,npho,photons,propweights,
     &  s0thresh)

      ihbunch_u=ihbunch

      end
