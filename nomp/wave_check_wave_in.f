*CMZ :          14/12/2026  13.48.18  by  Michael Scheer
*-- Author : Michael Scheer
      SUBROUTINE wave_check_wave_in(chfile)

*KEEP,GPLHINT.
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
*KEEP,spectf90u.
      include 'spectf90u.cmn'
*KEEP,sourcef90u.
      include 'sourcef90u.cmn'
*KEEP,observf90u.
      include 'observf90u.cmn'
*KEEP,wfoldf90u.
      include 'wfoldf90u.cmn'
*KEEP,trackf90u.
      include 'trackf90u.cmn'
*KEEP,wbetaf90u.
      include 'wbetaf90u.cmn'
*KEEP,bpolymagf90u.
      include 'bpolymagf90u.cmn'
*KEEP,bwpolyederf90u.
      include 'bwpolyederf90u.cmn'
*KEND.

      use omp_lib
      use ompmod
      use bunchmod
      use clustermod
      use f1k
      !use waveenv
      use fbtabzymod
      !use waveenv

      IMPLICIT NONE

*KEEP,wvers.
      include 'wvers.cmn'
*KEEP,datetime.
      include 'datetime.cmn'
*KEND.

      integer lunstat
      character(2048) chfile

*KEEP,cmpara.
      include 'cmpara.cmn'
*KEEP,pawcmn.
*KEEP,contrl.
      include 'contrl.cmn'
*KEEP,b0scglob.
      include 'b0scglob.cmn'
*KEEP,myfiles.
      include 'myfiles.cmn'
*KEEP,optic.
      include 'optic.cmn'
*KEEP,bfeld.
      include 'bfeld.cmn'
*KEEP,mgsqc.
      include 'mgsqc.cmn'
*KEEP,halbach.
      include 'halbach.cmn'
*KEEP,halbasy.
      include 'halbasy.cmn'
*KEEP,undugap.
      include 'undugap.cmn'
*KEEP,fourier.
      include 'fourier.cmn'
*KEEP,tranpo.
      include 'tranpo.cmn'
*KEEP,depola.
      include 'depola.cmn'
*KEEP,wlsopt.
      include 'wlsopt.cmn'
*KEEP,track.
      include 'track.cmn'
*KEEP,betawls.
      include 'betawls.cmn'
*KEEP,wbetaf90.
      include 'wbetaf90.cmn'
*KEEP,phycon.
      include 'phycon.cmn'
*KEEP,colli.
      include 'colli.cmn'
*KEEP,reargf90.
      include 'reargf90.cmn'
*KEEP,sourcef90.
      include 'sourcef90.cmn'
*KEEP,spect.
      include 'spect.cmn'
*KEEP,wfoldf90.
      include 'wfoldf90.cmn'
*KEEP,observf90.
      include 'observf90.cmn'
*KEEP,freqs.
      include 'freqs.cmn'
*KEEP,ucross.
      include 'ucross.cmn'
*KEEP,ellip.
      include 'ellip.cmn'
*KEEP,ellana.
      include 'ellana.cmn'
*KEEP,wbtab.
      include 'wbtab.cmn'
*KEEP,uservar.
      include 'uservar.cmn'
*KEEP,klotz.
      include 'klotz.cmn'
*KEEP,modulator.
      include 'modulator.cmn'
*KEEP,bmap.
      include 'bmap.cmn'
*KEEP,bamwls.
      include 'bamwls.cmn'
*KEEP,bpoly3d.
      include 'bpoly3d.cmn'
*KEEP,bpoly2dh.
      include 'bpoly2dh.cmn'
*KEEP,bpharm.
      include 'bpharm.cmn'
*KEEP,bpoly3dg.
      include 'bpoly3dg.cmn'
*KEEP,bhelm.
      include 'bhelm.cmn'
*KEEP,tralin.
      include 'tralin.cmn'
*KEEP,phasetrack.
      include 'phasetrack.cmn'
*KEEP,specdip.
      include 'specdip.cmn'
*KEEP,bforce.
      include 'bforce.cmn'
*KEEP,phasef90.
      include 'phasef90.cmn'
*KEEP,ampli.
      include 'ampli.cmn'
*KEEP,berror.
      include 'berror.cmn'
*KEEP,cmzsel.
      include 'cmzsel.cmn'
*KEEP,genesis.
      include 'genesis.cmn'
*KEEP,track0.
      include 'track0.cmn'
*KEEP,primkin.
      include 'primkin.cmn'
*KEEP,efield.
      include 'efield.cmn'
*KEEP,photon.
      include 'photon.cmn'
*KEND.
c+seq,gseed,if=grndm.
*KEEP,random.
      include 'random.cmn'
*KEEP,ustep.
      include 'ustep.cmn'
*KEEP,whbook.
      include 'whbook.cmn'
*KEEP,undumagc.
      include 'undumagc.cmn'
*KEEP,waveenv.
      include 'waveenv.cmn'
*KEEP,genpho.
      include 'genpho.cmn'
*KEND.

      integer irootmode
      character(32) c32

C--- LOGICAL UNITS
      LUNGFI=15

*KEEP,setf1k.
      include 'setf1k.cmn'
*KEND.

      open(newunit=lunstat,file='wave_in.tst')
      write(lunstat,*) '-1'
      flush(lunstat)
      close(lunstat)

      OPEN (UNIT=LUNGFI,FILE=trim(chfile),STATUS='OLD')

      IF(IBHELM.NE.0 ) READ(LUNGFI, BBHELM )
      READ(LUNGFI, BBFELD )
      READ(LUNGFI, HALBACH )
      READ(LUNGFI, HALBASY )
      READ(LUNGFI, undugapn)
      READ(LUNGFI, UCROSSN )
      READ(LUNGFI, ELLIPN )
      READ(LUNGFI, ELLANAN )
      READ(LUNGFI, FOURIER )
      if (ifourbtabzy.ne.0) READ(LUNGFI, fbtabzyn )
      READ(LUNGFI, DEPOLA )
      READ(LUNGFI, WLSOPTN )
      READ(LUNGFI, TRALINN )
      READ(LUNGFI, PHASETRACKN )
      READ(LUNGFI, OPTIK )
      READ(LUNGFI, TRANPON )
      READ(LUNGFI, COLLIN )
      READ(LUNGFI, SPECTN )
      READ(LUNGFI, WFOLDN )
      READ(LUNGFI, PINHOLE )
      READ(LUNGFI, WBTABN )
      READ(LUNGFI, RECN )
      READ(LUNGFI, MODUN )
      READ(LUNGFI,unduhybridn)
      READ(LUNGFI,undumagn)
      IF (KBPOLYMAG.GT.0) THEN
        READ(LUNGFI,POLYMAGN)
      ENDIF
      READ(LUNGFI, BMAPN )
      IF (KBAMWLS.NE.0) READ(LUNGFI, BAMWLSN )
      READ(LUNGFI, BPOLY3DN )
      READ(LUNGFI, BPOLY2DHN )
      READ(LUNGFI, BPHARMN )
      READ(LUNGFI, BGRIDN )
      READ(LUNGFI, SPECDIPN )

      IF (IBFORCE.NE.0) THEN
        READ(LUNGFI,BFORCN)
      ENDIF

      READ(LUNGFI,PHASEN) !wg pghshift
      READ(LUNGFI,AMPLIN)
      READ(LUNGFI,ROIN)
      READ(LUNGFI,USERN)
      CLOSE (LUNGFI)

      open(newunit=lunstat,file='wave_in.tst')
      write(lunstat,*) '1'
      flush(lunstat)
      close(lunstat)

      return
      END
