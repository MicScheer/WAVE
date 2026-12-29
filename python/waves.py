#!/usr/bin/env python

##############################################################################
#
#      Copyright 2013 Helmholtz-Zentrum Berlin (HZB)
#      Hahn-Meitner-Platz 1
#      D-14109 Berlin
#      Germany
#
#      Author Michael Scheer, Michael.Scheer@Helmholtz-Berlin.de
#
# -----------------------------------------------------------------------
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy (wave_gpl.txt) of the GNU General Public
#    License along with this program.
#    If not, see <http://www.gnu.org/licenses/>.
#
#    Dieses Programm ist Freie Software: Sie koennen es unter den Bedingungen
#    der GNU General Public License, wie von der Free Software Foundation,
#    Version 3 der Lizenz oder (nach Ihrer Option) jeder spaeteren
#    veroeffentlichten Version, weiterverbreiten und/oder modifizieren.
#
#    Dieses Programm wird in der Hoffnung, dass es nuetzlich sein wird, aber
#    OHNE JEDE GEWAEHRLEISTUNG, bereitgestellt; sogar ohne die implizite
#    Gewaehrleistung der MARKTFAEHIGKEIT oder EIGNUNG FueR EINEN BESTIMMTEN ZWECK.
#    Siehe die GNU General Public License fuer weitere Details.
#
#    Sie sollten eine Kopie (wave_gpl.txt) der GNU General Public License
#    zusammen mit diesem Programm erhalten haben. Wenn nicht,
#    siehe <http://www.gnu.org/licenses/>.
#
##############################################################################

# +PATCH,//WAVES/PYTHON
# +DECK,waves,T=PYTHON.

#!/usr/bin/env python

# +PATCH,//WAVES/PYTHON
# +KEEP,imports,T=PYTHON.

import subprocess, glob, os, sys, time, re, fileinput, shutil, platform, copy

import matplotlib as mpl
mpl.use('TkAgg')

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits import mplot3d
from matplotlib import cm #color maps

from tkinter import *
from tkinter.font import Font
import tkinter as tk
from tkinter import ttk

from math import *

import numpy as np
import pandas as pd

from scipy import stats
from scipy import special
from scipy import interpolate
from scipy.stats import *
from scipy.interpolate import interp1d
from scipy.spatial import ConvexHull, convex_hull_plot_2d

from PIL import Image

from copy import *
###################################################

# +PATCH,//WAVES/PYTHON
# +KEEP,mshutil,T=PYTHON.


global Klold, Nold, Xa1old, Xanold

Klold = 1
Nold = -99
Xa1old = -9999.
Xanold = -9999.

import numpy as np

def pe2(x):
  try: return '{:.2e}'.format(float(x))
  except: return x
def pe3(x):
  try: return '{:.3e}'.format(float(x))
  except: return x
def pe4(x):
  try: return '{:.4e}'.format(float(x))
  except: return x
def pe5(x):
  try: return '{:.5e}'.format(float(x))
  except: return x
def pe6(x):
  try: return '{:.6e}'.format(float(x))
  except: return x
def pe7(x):
  try: return '{:.7e}'.format(float(x))
  except: return x
def pe8(x):
  try: return '{:.8e}'.format(float(x))
  except: return x
def pe9(x):
  try: return '{:.9e}'.format(float(x))
  except: return x
def pe10(x):
  try: return '{:.10e}'.format(float(x))
  except: return x

def pg2(x):
  try: return '{:.2g}'.format(float(x))
  except: return x
def pg3(x):
  try: return '{:.3g}'.format(float(x))
  except: return x
def pg4(x):
  try: return '{:.4g}'.format(float(x))
  except: return x
def pg5(x):
  return '{:.5g}'.format(float(x))
#  try: return '{:.5g}'.format(float(x))
#  except: return x
def pg6(x):
  try: return '{:.6g}'.format(float(x))
  except: return x
def pg7(x):
  try: return '{:.7g}'.format(float(x))
  except: return x
def pg8(x):
  try: return '{:.8g}'.format(float(x))
  except: return x
def pg9(x):
  try: return '{:.9g}'.format(float(x))
  except: return x
def pg10(x):
  try: return '{:.10g}'.format(float(x))
  except: return x

def readfloat(s,default=-9999):
  print(s)
  ans = input()
  if ans == '': return default
  else: return float(ans)
#enddef

def readint(s,default=-9999):
  print(s)
  ans = input()
  if ans == '': return default
  else: return int(float(ans))
#enddef

def printnl(line=''):
  print("\n",line,"\n")
#enddef printnl()

def set_console_title(console='Python'):
#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  Console = console

  if platform.system() == 'Linux':
    sys.stdout.write("\x1b]2;" + console + "\x07")
  elif platform.system() == 'Windows':
    #ctypes.windll.kernel32.SetConsoleTitleW(console)
    os.system("title "+console)
  #endif

#enddef set_console_title()

def util_spline_coef_periodic(x,y):

  """
c--- calculates spline coefficients for periodic function
c--- the interval must be closed, i.e. x(n)-x(1)=periodlength and y(n)=y(1)

c--   input:

c-       n: number of x,y-values, must be at least five
c-       x: array of x-values
c-       y: array of y-values

c--   ouput:

c-       ypp:   spline-coefficients
c-     ifail:   error status

c--   workingspace: aa(n),bb(n),cc(n),c(n),cn(n)
  """
  n = len(x)

  ypp =  np.zeros_like(x)

  aa = np.zeros_like(x)
  bb = np.zeros_like(x)
  cc = np.zeros_like(x)
  c  = np.zeros_like(x)
  cn = np.zeros_like(x)

  if n < 5:
    ifail=-1
    return ifail, ypp
  #endif

  ymax=0.0
  ya = abs(y)
  ymax = ya.max()

  n -= 1 # now n is last index

  if abs(y[n]-y[0])/ymax > 1.0e-9:
    ifail=-2
    return ifail, yp
  else:
    y[0]=(y[n]+y[0])/2.0
    y[n]=y[0]
  #endif

  #cn=0.0 #letzte Spalte der Matrix

  n1=n-1
  n2=n-2

  aa[0]=(x[n]-x[n1])/6.e0
  bb[0]=(x[1]-x[0]+(x[n]-x[n1]))/3.e0
  cc[0]=(x[1]-x[0])/6.e0
  c[0]=(y[1]-y[0])/(x[1]-x[0])-(y[n]-y[n1])/(x[n]-x[n1])

  for j in range(1,n):
    #do j=2,n1
    aa[j]=(x[j]-x[j-1])/6.0
    bb[j]=(x[j+1]-x[j-1])/3.0
    cc[j]=(x[j+1]-x[j])/6.0
    c[j]=(y[j+1]-y[j])/(x[j+1]-x[j])-(y[j]-y[j-1])/(x[j]-x[j-1])
    #print(j,aa[j],bb[j],cc[j],c[j])
    #print(j,x[j],y[j])
  #enddo #j

  # Auf Dreiecksmatrix bringen

  # Oberste Zeile

  cc[0]=cc[0]/bb[0]
  aa[0]=aa[0]/bb[0]
  c[0] = c[0]/bb[0]
  bb[0]=1.0

  # 2. Zeile, d.h. die erste regulaere, cn[j] ist die letzte Spalte der Matrix

  bb[1]=bb[1]/aa[1]
  cc[1]=cc[1]/aa[1]
  c[1] = c[1]/aa[1]
  aa[1]=1.0

  aa[1]=0.0
  bb[1]=bb[1]-cc[0]
  cn[1]=-aa[0]
  c[1] = c[1]-c[0]

  cc[1]=cc[1]/bb[1]
  cn[1]=cn[1]/bb[1]
  c[1] = c[1]/bb[1]

  bb[1]=1.0

  # Nun die hoeheren bis n-3

  for j in range(2,n-3):
    #do j=3,n-3

    bb[j]=bb[j]/aa[j]
    cc[j]=cc[j]/aa[j]
    c[j] = c[j]/aa[j]

    aa[j]=0.0
    bb[j]=bb[j]-cc[j-1]
    cn[j]=-cn[j-1]
    c[j] = c[j]-c[j-1]

    cc[j]=cc[j]/bb[j]
    cn[j]=cn[j]/bb[j]
    c[j] = c[j]/bb[j]

    bb[j]=1.0

  #enddo

  # vorletzte Zeile

  bb[n2]=bb[n2]/aa[n2]
  cc[n2]=cc[n2]/aa[n2]
  c[n2] = c[n2]/aa[n2]
  aa[n2]=1.0

  aa[n2]=0.0
  bb[n2]=bb[n2]-cc[n2-1]
  cc[n2]=cc[n2]-cn[n2-1]
  c[n2] = c[n2]-c[n2-1]

  cc[n2]=cc[n2]/bb[n2]
  c[n2] = c[n2]/bb[n2]

  bb[n2]=1.0

  # Letzte Zeile

  ypp[n2]=aa[n1]/cc[n1]
  ypp[n1]=bb[n1]/cc[n1]
  c[n1]=c[n1]/cc[n1]
  cc[n1]=1.0
  ypp[0]=cc[n1]

  # Oberste Zeile abziehen

  ypp[0]=0.0
  ypp[1]=-cc[0]
  ypp[n1]=ypp[n1]-aa[0]
  c[n1]=c[n1]-c[0]

  for j in range(1,n1):
    #do j=2,n2

    c[n1]=c[n1]/ypp[j]
    ypp=ypp/ypp[j]

    ypp[j]=ypp[j]-bb[j]
    ypp[j+1]=ypp[j+1]-cc[j]
    ypp[n1]=ypp[n1]-cn[j]
    c[n1]=c[n1]-c[j]

  #enddo

  c[n1]=c[n1]/ypp[n1]

  # Ernten

  ypp[n1]=c[n1]

  # Vorletzte Zeile

  bb[n2]=bb[n2]/cc[n2]
  c[n2]=c[n2]/cc[n2]
  cc[n2]=1.0

  c[n2]=c[n2]-c[n1]
  cc[n2]=0.0

  c[n2]=c[n2]/bb[n2]
  bb[n2]=1.0

  ypp[n2]=c[n2]

  # Letzte Spale nullen und normieren, letzte und vorletzte sind bereits fertig

  bb[0]=bb[0]/aa[0]
  cc[0]=cc[0]/aa[0]
  c[0]=c[0]/aa[0]
  aa[0]=1.0

  c[0]=c[0]-c[n1]
  aa[0]=0.0

  cc[0]=cc[0]/bb[0]
  c[0]=c[0]/bb[0]
  bb[0]=1.0


  # Regulaere Zeilen
  for j in range(1,n-3):
    #do j=2,n-3

    bb[j]=bb[j]/cn[j]
    cc[j]=cc[j]/cn[j]
    c[j]=c[j]/cn[j]
    cn[j]=1.0

    c[j]=c[j]-c[n1]
    cn[j]=0.0

    cc[j]=cc[j]/bb[j]
    c[j]=c[j]/bb[j]
    bb[j]=1.0

  #enddo

  j=n-2
  while j > 1:
    j -= 1
    #do j=n-3,2,-1
    ypp[j]=c[j]-cc[j]*ypp[j+1]
  #enddo

  ypp[0]=(c[0]-cc[0]*ypp[1]-aa[0]*ypp[n1])/bb[0]
  ypp[n]=ypp[0]

  ifail=0

  return ifail, ypp
#enddef util_spline_coef_periodic(x,y)

def util_spline_inter(xa,ya,y2a,x,mode):


  global Klold, Nold, Xa1old, Xanold


  """
C---  INTERPOLATES Y(X) VIA SPLINE

C--   INPUT:

C-       XA:   ARRAY OF X-VALUES
C-       YA:   ARRAY OF Y-VALUES
C-       YA2:  ARRAY SPLINE COEFFICIENTS
C-       X: Y(X) IS CALCULATED
C-       MODE: CONTROL FLAG:
C-             MODE.GE.0: USE VALUES OF LAST CALL TO START WITH
C-             MODE.LT.0: NEW INITIALIZATION

C--   OUTPUT: Y(X), DY/DX(X), D2Y/DX2(X)

  """
  y = None
  yp = None
  ypp = None

  n = len(xa) - 1

  eps=abs(xa[n]-xa[0])/1.0e10
  xx=x

  if xa[0] > xa[n]:
    print('*** Error in util_spline_inter: x-values must be in ascending order ***')
    Quit()
  #endif xa[0] > xa[n]:

  if xx < xa[0] and xx > xa[0]-eps:
    xx=xa[0]
  elif xx > xa[n] and xx < xa[n]+eps:
    xx=xa[n]
  #endif

  if xx < xa[0] or xx > xa[n]:
    print('xa[0], xa[n]:',xa[0], xa[n])
    print('x:',x)
    print('*** Error in util_spline_inter: x out of range ***')
    return y,yp,ypp
  #endif

  if mode < 0 or Klold >= n:
    klo=0
  elif Nold == n and  xa[0] == Xa1old and  xa[n] == Xanold and  xx > xa[Klold]:
    klo=Klold
  else:
    klo=0
  #endif

  if xx < xa[klo+1]:
    khi=klo+1
  else:
    khi=n
    while (khi-klo) > 1:
      k=int((khi+klo)/2)
      if xa[k] > xx:
        khi=k
      else:
        klo=k
      #endif
    #endwhile
  #endif

  h=xa[khi]-xa[klo]

  if h <= 0.0:
    print('*** error in util_spline_inter: bad input ***')
    return y,yp,ypp
  #endif

  a=(xa[khi]-xx)/h
  b=(xx-xa[klo])/h

  yl = ya[klo]
  yh = ya[khi]
  y2l = y2a[klo]
  y2h = y2a[khi]

  y = a*yl+b*yh+(a*(a+1.)*(a-1.)*y2l+b*(b+1.)*(b-1.)*y2h)*(h**2)/6.
  yp = (yh-yl)/h+((3.0*b*b-1.0)*y2h-(3.0*a*a-1.0)*y2l)/6.0*h
  ypp = y2l + (y2h-y2l)/h*(xx-xa[klo])

  Klold=klo
  Nold=n
  Xa1old=xa[0]
  Xanold=xa[n]

  return y,yp,ypp

#enddef util_spline_inter(xa,ya,y2a,x,y,mode)

def util_spline_coef(x,y,yp1=9999.,ypn=9999.):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  """
C--- calculates spline coefficients

C--   input:

C-       x: array of x-values
C-       y: array of y-values
C-       yp1:  second derivative at first x-value
C-       ypn:  second derivative at last x-value

C--   ouput:

C-       y2:   spline-coefficients

C--   workingspace: aa(n),bb(n),cc(n),c(n)
  """
  n = len(x)

  y2 = np.zeros_like(x)

  aa = np.zeros_like(x)
  bb = np.zeros_like(x)
  cc = np.zeros_like(x)
  c  = np.zeros_like(x)

  ifail = 0

  if n < 3 :
      if abs(yp1) == 9999.0 :
          y2[0]=0.0
      else:
          y2[0]=yp1
      #endif
      if abs(ypn) == 9999.0 :
          y2[n-1]=0.0
      else:
          y2[n-1]=ypn
      #endif
      return ifail, y2
  #endif

  if abs(yp1) == 9999.0 :
      xx=x[0:3]
      yy=y[0:3]
      a, yp, opt, kfail = util_parabel(xx,yy)
      if kfail == 0 or kfail == 2:
          y2[0]=2.0*a[2]
      else:
          y2[0]=0.0
      #endif
  else:
      y2[0]=yp1
  #endif

  if abs(ypn) == 9999.0 :
      xx=x[-3:]
      yy=y[-3:]
      a, yp, opt, kfail = util_parabel(xx,yy)
      if kfail == 0 or kfail == 2:
          y2[n-1]=2.0*a[2]
      else:
          y2[n-1]=0.0
      #endif
  else:
      y2[n-1]=ypn
  #endif

  c[0]=y2[0]
  c[n-1]=y2[n-1]

  bb[0]=1.0
  cc[0]=0.0
  cc[n-1]=1.0

  j=1
  while j < n-1:
    if x[j+1] == x[j] :
      print('*** error in util_spline_coef: intervall of zero length')
      print('j, x[j], x[j+1]:',j,x[j],x[j+1])
      return -1
    #endif
    aa[j]=(x[j]-x[j-1])/6.0
    bb[j]=(x[j+1]-x[j-1])/3.0
    cc[j]=(x[j+1]-x[j])/6.0
    c[j]=(y[j+1]-y[j])/(x[j+1]-x[j])-(y[j]-y[j-1])/(x[j]-x[j-1])
    j += 1
  #enddo !j

  j = 0
  while j < n - 2:
  #do j=2,n-1

    j += 1

    bb[j]=bb[j]-aa[j]*cc[j-1]
    c[j]= c[j]-aa[j]* c[j-1]
    #aa[j]=aa[j]-aa[j]*bb[j-1]

    cc[j]=cc[j]/bb[j]
    c[j]= c[j]/bb[j]
    bb[j]=1.0

  #enddo !j

  j = n - 1
  while j > 1:
  #do j=n-1,2,-1
    j -= 1
    y2[j]=c[j]-cc[j]*y2[j+1]
    if abs(y2[j]) < 1.0e-15: y2[j]=0.0
  #enddo
  #endwhile j > 2

  return ifail, y2

#enddef util_spline_coeff(x,y,yp1=9999.,ypn=9999.)

def Quit(*args, delay=0):
  #reakpoint()
  nargs =  len(args)

  text = ''
  for i in range(nargs):
    text += str(args[i]) + " "
  #endif

  if delay > 0:

    if len(text):
      print("\n",text, "\nWaiting",delay," seconds before kill")
      #time.sleep(delay)
    else:
      print("\nWaiting",delay," seconds before kill")
      #time.sleep(delay)
    #endif len(text):

    set_console_title(os.getcwd())

    if platform.system() == 'Windows':
      stat = os.system("sleep " + str(delay) + " && taskkill /F /PID " + str(os.getpid()) + " &")
    else:
      stat = os.system("sleep " + str(delay) + " && kill " + str(os.getpid()) + " &")
    #endif platform.system() == 'Windows'

  elif delay < 0:
    return
  else:
    print("\n",text)
    set_console_title(os.getcwd())
    if platform.system() == 'Windows':
      stat = os.system("taskkill /F /PID " + str(os.getpid()))
    else:
      stat = os.system("kill " + str(os.getpid()))
    #endif platform.system() == 'Windows'

#enddef Quit(text = '', delay=0)

def exit(text = ''): Quit(text)

def Wexit(ew=''):
  if type(ew) == str:
    Quit(ew)
  else:
    Quit()

def qwait(delay=3):
  Quit("",delay)

def sleep(isec):
  time.sleep(isec)

def wait(isec=1000,text='waiting'):
  if text: print("--- ",text," for ",isec," seconds ---")
  time.sleep(isec)

def util_parabel(xin,yin):

  """
  C--- CALCULATES A(1),A(2),A(3), THE DERIVATIVES YP(X(1)),YP(X(2)),YP(X(3)),
  C    AND THE EXTREMUM (XOPT,A(XOPT)) OF PARABOLA Y=A1+A2*X+A3*X**2
  C    FROM COORDINATES OF THE THREE POINTS (X(1),Y(1)),(X(2),Y(2)),(X(3),Y(3))
  C
  """

  #reakpoint()
  a = [-9999.,-9999.,-9999.]
  yp = [-9999.,-9999.,-9999.]
  opt = [-9999.,-9999.]
  ifail = 0

# calculate f=a0+a1*(x-x0)+a2*(x-x0)**2
#  = a0 + a1*x - a0*x0 + a2*x**2 - 2*a2*x*x0 + a2*x0**2
#  = a0 + (a2*x0 -a0)*x0 + (a1 - 2*a2*x0 )*x+ a2*x**2

# change system: (x0,s0)->(0,0), i.e.
# calculate f=a1*dx+a2*dx**2
#  df/dx=a1+2*a2*dx_max =! 0, dx_max=-a1/2/a2

  #print("util_parabel:",xin,"\n",yin)
  xy = pd.DataFrame(columns=['x','y'])
  xy.x = xin
  xy.y = yin
  xy = xy.sort_values(by='x')

  x = xy.x
  y = xy.y

  x.index = range(len(x))
  y.index = range(len(y))

  x0=x[1]
  f0=y[1]

  fm=y[0]-f0
  fp=y[2]-f0

  dxm=x[0]-x0
  dxp=x[2]-x0

  # fm=a1*dxm+a2*dxm**2
  # fp=a1*dxp+a2*dxp**2

  # (dxm dxm2) (a1) = (y[0])
  # (dxp dxp2) (a2) = (y[2])

  dxm2=dxm*dxm
  dxp2=dxp*dxp

  det=dxm*dxp2-dxp*dxm2

  if det != 0.0:
    a1=(fm*dxp2-fp*dxm2)/det
    a2=(fp*dxm-fm*dxp)/det
  else:
    ifail=1
    return a,yp,opt,ifail
  #endif

  if a2 != 0.0:
    dxmax=-a1/(2.0*a2)
    dymax=(a1+a2*dxmax)*dxmax
    opt[0]=x0+dxmax
    opt[1]=f0+dymax
  #endif

  # calculate f=f0+a1*dx+a2*dx**2
  # = a1*x - a1*x0 + a2*x**2 + a2*x0**2 - 2*a2*x*x0
  #  f = f0 + (a2*x0 -a1)*x0 + (a1 - 2*a2*x0 )*x+ a2*x**2

  a22=2.0*a2

  a[0]=f0 + (a2*x0 -a1)*x0
  a[1]=a1 - a22*x0
  a[2]=a2

  # calculate yp=a1+2*a2*dx

  yp[0]=a1+a22*dxm
  yp[1]=a1
  yp[2]=a1+a22*dxp

  if opt[0] <= min(xin) or opt[0] >= max(xin): ifail = 2

  return a,yp,opt,ifail
#enddef util_parabel(xin,yin)
def util_eqn(a,b):

  x = []
  istat = 0

  npar = len(b)
  nrow = len(a)

  if nrow < 1:
    istat = -1
    return istat,x
  #endif nrow < 1

  ncolumn = len(a[0])
  if nrow != ncolumn:
    istat = -2
    return istat,x
  #endif nrow < 1

  if nrow != npar:
    istat = -3
    return istat,x
  #endif nrow < 1

  x = np.linalg.solve(a,b)
  return istat,x

#enddef util_eqn(a,b)

def util_linear_fit_data(datapoints,fitfun):

  istat = 0
  param = np.array(1)

  nffun = len(fitfun[0][0])
  nfpoi = len(fitfun)
  npar = len(fitfun[0])
  nfun = len(datapoints[0])
  npoi = len(datapoints)

 # print(npar,nfun,npoi)
 # print(fitfun)
 # print(len(fitfun))

  a=np.zeros([npar,npar], dtype = 'float')
  param=np.zeros([npar], dtype = 'float')

  if len(fitfun) != npoi:
    print("*** Error in util_linear_fit_data: Number of functions differ for datapoints and fit-functions")
    istat = 1
    return istat, param
  #endif

  if nffun != nfun:
    print("*** Error in util_linear_fit_data: Number of functions differ for datapoints and fit-functions")
    istat = 1
    return istat, param
  #endif

#  print(datapoints)

  for ipar in range(npar):
    for ifun in range(nfun):
      for ipoi in range(npoi):
        param[ipar] += datapoints[ipoi][ifun] * fitfun[ipoi][ipar][ifun]
        #print(ipoi,ipar,ifun, datapoints[ipoi][ifun],fitfun[ipoi][ipar][ifun])
      #endfor ipoi in range(npoi)
    #endfor ifun in range(nfun)
  #endfor ipar in range(npar)

  for jpar in range(npar):
    for ipar in range(npar):
      for ifun in range(nfun):
        for ipoi in range(npoi):
          a[ipar][jpar] += fitfun[ipoi][ipar][ifun] * fitfun[ipoi][jpar][ifun]
        #endfor ipoi in range(npoi)
      #endfor ifun in range(nfun)
    #endfor ipar in range(npar)
  #endfor jpar in range(npar)

  param = np.linalg.solve(a,param)

  return istat,param

#endif

def util_vnorm(v):
  vn = 0
  for i in range(len(v)): vn += v[i]*v[i]
  return np.sqrt(vn)
#enddef util_vnorm

def util_rotate(cen,vrot,phi,vin,eps=1.0e-10):


      istat=0
      rm = [[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]]

      if phi == 0.0:
        vout=vin
        return istat, vout,rm
      #endif

      vlen=util_vnorm(vrot)

      if vlen == 0.0:
        vout=vin
        istat=1
        return istat, vout,rm
      #endif

      o = vrot/vlen

      s = np.sin(phi)
      c = np.cos(phi)

      c1 = 1.0 - c

      rm11 = o[0] * o[0] * c1 + c
      rm22 = o[1] * o[1] * c1 + c
      rm33 = o[2] * o[2] * c1 + c

      rm12 = o[0] * o[1] * c1 - o[2] * s
      rm13 = o[0] * o[2] * c1 + o[1] * s

      rm21 = o[0] * o[1] * c1 + o[2] * s
      rm23 = o[1] * o[2] * c1 - o[0] * s

      rm31 = o[0] * o[2] * c1 - o[1] * s
      rm32 = o[1] * o[2] * c1 + o[0] * s

      r = np.array(vin) - np.array(cen)

      vout1 = rm11 * r[0] + rm12 * r[1] + rm13 * r[2] + cen[0]
      vout2 = rm21 * r[0] + rm22 * r[1] + rm23 * r[2] + cen[1]
      vout3 = rm31 * r[0] + rm32 * r[1] + rm33 * r[2] + cen[2]

      rm = [[rm11,rm12,rm13],[rm21,rm22,rm23],[rm31,rm32,rm33]]
      vout = [vout1,vout2,vout3]

      if eps:
        for i in range(3):
          if abs(vout[i]) < eps: vout[i] = 0.0
          for j in range(3):
            if abs(rm[i][j]) < eps: rm[i][j] = 0.0
          #endfor
        #endfor
      #endif

      return istat,vout,rm
#def util_rotate(cen,vrot,phi,vin,vout,istat)

def evnm(eg): return wtoe1/eg
def nmev(wl): return wtoe1/wl

def fsize(cfile):
  return os.stat(cfile).st_size
#endif

def fexist(f):
  import os
  if os.path.exists(f): return True
  return False
#enddef

def fwrite(F,*args):

  nargs =  len(args)

  text = ''
  for i in range(nargs-1):
    text += str(args[i]) + " "
  #endif
  text += str(args[nargs-1]) + "\n"
  F.write(text)
#enddef

def util_determinante(a):
  return np.linalg.det(a)
#enddef

def util_solve(a,x):
  return np.linalg.solve(a,x)
#enddef

def util_break(s=''):
  print('Util_break:',s)
#enddef

global WavesMode
WavesMode = None

global Wdirs, Wfiles, Wfile, Wcode, Wrun \
,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
,WflowExp, WfhigExp, WnfrqExp, Wkamp \
,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, \
Kcode, Kebeam, Kcurr \
,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot, Lastwin \
,FiggeoEph, Ioverview,WclipE,Kpreload
global IzCut,IyCut
#global Sepp

Kpreload = True

Wfiles = []
Wdirs = []

Wiesel = -1.
Wesel = -1.
Wener = []
Wfd = []

Vfd = None

TextIn = ''
LastPlot = []
Lastwin = ''
FiggeoEph = ""
Koverview = 0
Icalloverview = 0

WclipE = 1

IsameCanvas = 0
# Histograms and Ntuples
global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
Nmin, Nmax, Nmean, Nrms, Nsum, Nxopt, Nyopt, Nlook, \
TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
H1ILast, NiLast, NWeightLast,NSelectLast,NVarlisLast,H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
NxHbook2,NyHbook2

Tdf = type(pd.DataFrame())
nt = pd.DataFrame([],columns=['x'])
exec("global TpdS; TpdS = type(nt.x)")

NVarlisLast = ''
NSelectLast = ''
NWeightLast = 'none'

NxHbook2 = 255
NyHbook2 = 255

Tfig = None
Figman = None
Tax2d = None
Tax3d = None

H1h = None
H1 = []
H1head = []
Hdir = []
Ndir = 0
Kdir = 0
Cdir = ''

H1HLast = None

H2h = None
H2 = []
H2head = []

Ntup = []
Nctup = []
Ncind = []
H1ind = []
H2ind = []
Nind = []
Nhead = []

Nh1 = 0
Nh2 = 0

Nntup = 0
Nnctup = 0

H1Last = None
H2Last = None

H1h = None
H2h = None
N = None

Ind = -1
IndLast = -1

H1I = -1
H2I = -1
H1ILast = -1
H2ILast = -1

N = None
Nsel = None
NLast = None

Ni = -1
NiLast = -1

Nlines = 0
Ncolon = 0

TnpFloat64 = type(np.exp(0.0))
Tnpcmpl128 = type(np.exp(complex(0.0,0.0)))

#+PATCH,//WAVES/PYTHON
#+KEEP,plotglobal,T=PYTHON.

import matplotlib as mpl

global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, \
XtermGeo, Figs,Fig,Ax, Figgeoms, \
Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8,\
Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, \
Kplots, Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Legend, CanButId, CanButIds, \
Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Icmap, \
MarkerSize, MarkerType, MarkerColor, \
Markersize, Markertype, Markercolor, \
Fillstyle, FillStyle, WaveFilePrefix,WaveDump, \
Mode3d,Mode3D, Mode2d,Mode2D, \
Textcolor,Linestyle, Linewidth, Linecolor, Author, \
Histcolor, Histedgecolor, HistEdgeColor, Histbarwidth, Kdate, Kstat, Kfit, \
Icont3d, Iboxes, Inoempty, Iclosed, Itrisurf, Iscatter, Iscat3d, Iscat2d, \
Ifill1d, TitPad, Xtitle, Ytitle, \
YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Surfcolors, Cmaps, Colors, Linestyles, Markertypes, \
LexpX,LexpY,LexpRot,LexpPow, Xstat, XStat, XFit, YFit, Xfit, Yfit, Ystat, YStat, \
GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d,\
GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d,\
AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles, Dummy,\
ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax, ZoomZmin,ZoomZmax,Tdate, TdateOv, Trun, TrunOv, \
LogX, LogY, LogZ, NxbBinMax, Khdeleted,WisLinux, Waveplot, \
Mrun, Mcomment, Mdate, ROFx, ROFy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid,KyAxis,KxAxis,KzAxis,Kbox, \
FillColor,Ishow,Kcolorbar,kcolorbar


FillColor = 'none'

NxBinMax = 0
Khdeleted =0

Tdate = None
TdateOv = None
Trun = None
TrunOv = None

WaveFilePrefix = 'wave_plot_'

ZoomXmin = -1.e30
ZoomXmax = 1.e30
ZoomYmin = -1.e30
ZoomYmax = 1.e30
ZoomZmin = -1.e30
ZoomZmax = 1.e30
LogX = 0
LogY = 0
LogZ = 0

Console = 'wavesPython'
FirstConsole = 1

Figgeom = ""
Figgeom2 = ""
FiggeomR = ""
FiggeomL = ""
XtermGeo = ""
Figgeoms = []

Fwidth= 500
Fheight = 300
Fxoff = 10
Fyoff = 10

Kdate = False
Kstat = False
Kfit = False

Ktitles = 1
Kecho = 1
Kdump = True
Kpdf = True
Ndump = 0
Npdf = 0

Author = ''

Waveplot = None
Mrun = None
Mcomment = None
Mdate = None
ROFx = 0.03
ROFy = 0.95

fcfg = ''
if WavesMode == 'WAVES' or WavesMode == 'WPLOT' or WavesMode == 'WSHOP': fcfg = 'waveplot.cfg'
elif WavesMode == 'UNDUMAG': fcfg = 'undugui.cfg'
else:
  if fexist('waveplot.cfg'):
    WavesMode = 'WAVES'
    fcfg = 'waveplot.cfg'
  else:
    fcfg = 'ntupplot.cfg'
  #endif
#endif

YFit = 0.8
Yfit = 0.8
Xfit = 0.75
XFit = 0.75

YStat = 0.8
Ystat = 0.8
Xstat = 0.05
XStat = 0.05

if fcfg != '' and os.path.exists(fcfg):

  wcon = open(fcfg,"r")

  while True:
    line = wcon.readline()
    if not len(line): break
    line = line.split('!')
    line = line[0].strip()
    words = line.split(':')
    if words[0] == 'Kstat':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kstat = True
      else: Kstat = False
    if words[0] == 'Kfit':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kstat = True
      else: KFit = False
    elif words[0] == 'Kbeam':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kbeam = True
      else: Kbeam = False
    elif words[0] == 'Kcurr':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kcurr = True
      else: Kcurr = False
    elif words[0] == 'Kcode':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kcode = True
      else: Kcode = False
    elif words[0] == 'Kecho':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kecho = True
      else: Kecho = False
    elif words[0] == 'Kpreload':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kpreload = True
      else: Kpreload = False
    elif words[0] == 'Koverview':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Ioverview = True
      else: Ioverview = False
    elif words[0] == 'Kgrid':
      if words[1].upper().strip() == 'FALSE' or words[1].upper().strip() == 'NO' or words[1].strip() == '0': Kgrid = False
      else: Kgrid = True
    elif words[0] == 'Kdate':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kdate = True
      else: Kdate = False
    elif words[0] == 'Kdump':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kdate = True
      else: Kdump = False
    elif words[0] == 'Kpdf':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Kdate = True
      else: Kpdf = False
    elif words[0] == 'xFit': XFit = float(words[1])
    elif words[0] == 'yFit': YFit = float(words[1])
    elif words[0] == 'xStat': XStat = float(words[1])
    elif words[0] == 'yStat': YStat = float(words[1])
    elif words[0] == 'ROFx': ROFx = float(words[1])
    elif words[0] == 'ROFy': ROFy = float(words[1])
    elif words[0] == 'Kconsole':
      if words[1].upper().strip() == 'TRUE' or words[1].upper().strip() == 'YES' or words[1].strip() == '1': Igetconsole = True
      else: Igetconsole = False
    elif words[0] == 'Author':
      if len(words) > 1: Author = words[1].strip()
  #endwhile True

  wcon.close()

else:
  Ioverview = 1
  Author = 'USER'
  Kfit = False
  Kstat = False
  Kecho = False
  Kbeam = True
  Kcurr = True
  Kdate = True
  Kpdf = True
  Kdump = True
  #Krun = True

#endif os.path.exists(".waveplot_config")

if Author.lower().strip() == 'user':

  try: Author = os.environ['USER']
  except:
    try: Author = os.environ['USERNAME']
    except:
      try: Author = os.getcwd()
      except: pass

  if Author != '':
    Al = list(Author)
    Al[0] = Al[0].upper()
    Author = ''
    for c in Al: Author += c
#endif Author.lower().strip() == 'user'

Kplots = list(np.linspace(1,1000,1000)*0)
Nwins = 0
Fig = None
Ax = None
Figs = []
Nfigs = 0
IsameGlobal = 0
Ifill1d = 0

TitPad = 12

GtitFontSize = 'large'
TitFontSize = 'large'
AtitFontSize = 11
AtitFontSize3d = AtitFontSize
AxisLabelSize = 10
TextFontSize = 11
DateFontSize = 9
StatFontSize = -9
AxisTitleDist = 6. # distance of title from axis
AxisTitleDist3d = 5. # distance of title from axis
Axistitledist3d = 5. # distance of title from axis
AxisLabelDist3d = 1. # distance of tick-labels from axis
AxisLabelDist = 5. # distance of tick-labels from axis

NXtick = -9
NXtick3d = 9

Xtitle = 0.5
Ytitle = 1.03
YTitle = 1.03
YGtitle = 1.03
Ygtitle = 1.03

x_of_xlab = 0.5
y_of_xlab = -0.15

x_of_ylab = 0.5
y_of_ylab = 0.5

Itight = 0
Zones = []
Nxzone = 0
Nyzone = 0
Kzone = 0
Axes = []

Icmap = 1
CMap=None
CMap='winter'
CMap='hot'
CMap='autumn'
CMap='summer'
CMap='magma'
CMap='plasma'
CMap='RdPu'
CMap = 'copper'
CMap = 'rainbow'
CMap='jet'
Cmaps = ['none','autumn','copper','jet','hot','magma','plasma','rainbow','RdPu','summer','viridis','winter']
Cmap = CMap
Tcmap = mpl.colorbar.Colorbar

Mode3D = 'surf'
Mode2D = '!'

Surfcolor='salmon'
Surfcolor = 'red'
Surfcolor = 'navajowhite'
Surfcolor = 'mediumspringgreen'

Ispline = 0

Linecolor = 'red'
Linewidth = 1.
Markersize = 4.
Markercolor = 'red'
Linestyle = 'solid'
Markertype = 'o'
Fillstyle = 'full'
FillStyle = 'full'

LineColor = 'red'
LineWidth = 1.
MarkerSize = 6.
MarkerColor = 'red'
LineStyle = 'solid'
MarkerType = 'o'

Textcolor = 'black'

Histbarwidth = 1.
Histcolor = 'yellow'
HistEdgeColor = 'blue'
Histedgecolor = 'blue'

Klegend = 0
Igetconsole = True

Imarker = 0
Ihist = 0
Iprof = 0
Ispline = 0
Isame = 0
Iscatter = 0
Iscat2d = 0
Iscat3d = 0
Icont3d = 0
Itrisurf = 0
Iclosed = 0
Iboxes = 0
Inoempty = 0
Ierr = 0
Inoerr = 0
Isurf = 0
Iline = 0
Iinter = 0
Ifill1d = 0
Xtit = ''
Ytit = ''
Ztit = ''
Ptit = ''
Gtit = ''
Colors = ['black','red','blue','green','cyan','magenta','gray','yellow', 'white']
Surfcolors = ['none','blue','cyan','gray','green','navajowhite','magenta','mediumspringgreen','red','salmon','yellow']
Linestyles = ['none','dashed','dotted','dashdot','solid']
Markertypes = ['none','.','o','v','s','*','^','<','>','+','P','x','X']
Tightpad = 2.5
Xtightpad = 0.5
Ytightpad = 1.0
ColorbarPad = '!'
LeftMargin = 0.12
RightMargin = 0.92
TopMargin = 0.86
BottomMargin = 0.13
#ScaleSizeX = 1.4143 # for savefig in printfig to adjust aspect ratio
ScaleSizeX = 1. # for savefig in printfig to adjust aspect ratio
ScaleSizeY = 1. # for savefig in printfig to adjust aspect ratio
Xspace = 0.4
Yspace = 0.5
LexpX = 0.
LexpY = 0.05
LexpRot = 'horizontal'
LexpPow = 2
Kgrid = True
Kbox = True
KxAxis = True
KyAxis = True
KzAxis = True

CanButIds = []
CanButId = 0

Hull2D = []
Hull3D = []
Hull3DList = []
THull3D = type(Hull3D)
Ishow = 1

Kcolorbar = []
for i in range(1001): Kcolorbar.append(0)
kcolorbar = 0

#+PATCH,//WAVES/PYTHON
#+KEEP,nxyzglobal,T=PYTHON.
global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv,Nx,Nxy,Nxyz
N1 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N2 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N3 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N4 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N5 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N6 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N7 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N8 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
N9 = pd.DataFrame(columns=['x','y','z','s','t','bx','by','bz','b'])
Nv = pd.DataFrame(columns=['x'])
Nx = pd.DataFrame(columns=['x'])
Nxy = pd.DataFrame(columns=['x','y'])
Nxy = pd.DataFrame(columns=['x','y'])
Nxyz = pd.DataFrame(columns=['x','y','z'])

#CanButIds = []
#CanButId = 0
#Legend = []

Mode3ds = ['none','scatter','boxes','cont3d','hist','inter','surf','trisurf']
global \
Wave, Root, WaveOut, Editor, WinGeo, \
Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, ClearCanvas,DictVars, \
Warnings, DictMaps
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobal,T=PYTHON.
global Istatus, WarningText, ErrorText, Gdebug, Platform, System, Uname

Istatus = 0
WarningText = ''
ErrorText = ''

Platform = platform.platform().upper()
System = platform.system().upper()

if System != 'WINDOWS':
    os.system('uname > .uname')
    fun = open('.uname','r')
    Uname = fun.readline().strip()
    System = Uname[0:5].upper()
#if System != 'WINDOWS':

Gdebug = 0

#+seq,m_hbook.
#+seq,mhb_to_pylist.

def debug(kmenu=None,kitem=None):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  pass
#  print("\n\n debug::kmenu,kitem",kmenu,kitem,SMitem[kmenu])
#  print("\n\n debug::kmenu,kitem",kmenu,kitem)
#enddef debug(kmenu,kitem)
def sysprint(cline):
    # For unknown resents the print buffer is not flush before system calls. This is a workaround.
    scom = "echo " + cline.strip()
    istat = os.system(scom)
#enddef sysprint(cline)
# begin of mhb_to_pylist in waveplot
# +PATCH,//WAVES/PYTHON
# +KEEP,mhb_to_pylist,T=PYTHON.

#+seq,mhbimports.
#+seq,waveglobal.
#+seq,mhbglobal.

#import m_hbook
#from m_hbook import *

Wrun = -1
Wfile = 0

#-------------------------------------------------------
def set_clip_e(clipe=1):
  global ClipE,WclipE
  ClipE = clipe
  WclipE = clipe
#def set_clip_e(clipe=1)
def get_clip_e():
  global ClipE
  return ClipE
#def get_clip_e

def mhb_to_pylist(fmh = 'WAVE.mhb', Debug = 0):

  global Kpreload

#+seq,mhbglobind.

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2

  Wnfrq = 0
  Wispe = 0
  Wibun = 0
  Wisto = 0
  Wbeta = 0
  Wibri = 0
  Wifol = 0
  Wiefo = 0
  Wipin = 0
  Wigph = 0
  Wkamp = 0

  #reakpoint()

  if not os.path.exists(fmh):
    print("\n File ",fmh," not found, nothing to plot...\n")
    if Kpreload == True: return -9999
    else: return -1
  #endif

  print("\n --- Checking status of WAVE run ")

  try:
    ft = open('wave.status','r')
    istat = int(ft.readline().strip())
    if istat:
      print("*** Warning: Bad status of last WAVE run, be careful!")
  #endtry
  except:
    print("*** Warning: File wave.status not found, be careful!")
  #endtry

  print("\n --- Reading ",fmh)
  #reakpoint()

  Wfile = fmh
  Wfiles.append(Wfile)
  Fdir = Wfile

  if WisLinux:
    words = fmh.split("/")
  else:
    words = fmh.split('\\')
  #endif

  mhb_mkdir(words[-1])

  H1head = Hdir[Kdir][6]
  H1 = Hdir[Kdir][7]

  H2head = Hdir[Kdir][8]
  H2 = Hdir[Kdir][9]

  Nhead = Hdir[Kdir][10]

  Ntup = Hdir[Kdir][11]
  Nctup = Hdir[Kdir][12]

  Nind = Hdir[Kdir][13]
  Ncind = Hdir[Kdir][14]
  H1ind = Hdir[Kdir][15]
  H2ind = Hdir[Kdir][16]

  fmhb = open(fmh,'r')

  Nline = 0

  global Nhisterr
  Nhisterr=0
  #reakpoint()
  while 1:

    Nline += 1

    line = fmhb.readline() # first line is comment
    if Nline == 1 and line[3] == 'E': Nhisterr=1

    if Debug > 0: print(line)

    if not line:
      break

    line = fmhb.readline()
    if Debug > 0: print(line)

    sitems = line.split('!',1)

    if Debug > 1: print("sitems: ",sitems)

    items = sitems[0].split()

    if Debug > 1: print("items: ",items)

    idh = int(items[0])
    kind = int(items[1])

    if Debug > 0: print("id, kind: ",idh," ",kind)

    if kind == 1:

#      Debug = 1
      ntitlen = fmhb.readline()
      tit = fmhb.readline()
      sitems = tit.split('$')
      tit = sitems[0]

      if Debug > 0: print(tit)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nx = int(items[0])
      xmin = float(items[1])
      xmax = float(items[2])

      if nx == 1:
        dx = (xmax-xmin)
      else:
        dx = (xmax-xmin)/nx
      #endif nx == 1:

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nent = int(items[0])
      sum = float(items[1])

      if Debug > 0: print("nent, sum: ",nent," ",sum)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      mean = float(items[0])
      rms = float(items[1])

      if Debug > 0: print("mean, rms: ",mean," ",rms)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nunder = int(items[0])
      nover = int(items[1])

      if Debug > 0: print("number of under- and overflows: ",nunder," ",nover)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      under = float(items[0])
      over = float(items[1])

      if Debug > 0: print("under- and overflows: ",under," ",over)

      cont1 = []
      contmn = 1.0e90
      contmx = -1.0e90
      sumsq = 0
      sumx = 0.0
      sumx2 = 0.0

#15.10.2019      for i in range(nent):
      for i in range(nx):
        line = fmhb.readline()
        items = line.split()
        ix = int(items[0])
        x = float(items[1])
        c = float(items[2])
        sumx+=x
        sumx2+=x*x
        sumsq+=c*c
        if c < contmn: contmn=c
        if c > contmx: contmx=c
        if Nhisterr:
          ave = float(items[3])
          sig = float(items[4])
          hs2 = float(items[5])
          if ave: ents = c/ave
          else: ents=0.0
          if Debug > 0: print("ix, x, cont, ave, sig, sum2: ",ix," ",x," ",c, " ", ave," ",sig, " ", hs2)
        else:
          ave = c
          sig = 0.0
          hs2 = c*c
          ents = 1.0
          if Debug > 0: print("ix, x, cont: ",ix," ",x," ",c)
        #endif
        cont1.append([ix,x,c,ave,sig,hs2,ents])
      #endfor i in range():

      ny = 0
      name = "h"+str(idh)
      head1 = [name,tit,nx,xmin,xmax,dx,ny,contmn,contmx,nent,sum,sumsq,\
      mean,rms,nunder,nover,under,over,sumx,sumx2,0]

      ifound = -1
      nh1 = Nh1

      sumx = 0.0
      sumx2 = 0.0

      for i in range(nh1):
        h1h = H1head[i]
        if h1h[0] == idh:
          ifound = i
          break
      #endfor i in range(Nh1):

      if ifound >= 0:
        H1head[ifound] = head1
        H1[ifound] = cont1
      else:
        Nh1+=1
        H1head.append(head1)
        cont1 = pd.DataFrame(cont1,columns=['ix','x','y','ave','ey','y2','n'])
        H1.append(cont1)
        if idh == 1:
          Wcode = head1[1].strip()
          Wrun = int(H1[0].y[1])
      #endif ifound:

      H1ind.append(name)

    elif kind == 2:

      ntitlen = fmhb.readline()
      tit = fmhb.readline()
      sitems = tit.split('$')
      tit = sitems[0]

      if Debug > 0: print(tit)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nx = int(items[0])
      xmin = float(items[1])
      xmax = float(items[2])
      dx = (xmax-xmin)/nx

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      ny = int(items[0])
      ymin = float(items[1])
      ymax = float(items[2])
      dy = (ymax-ymin)/ny

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nent = int(items[0])
      sum = float(items[1])

      if Debug > 0: print("nent, sum: ",nent," ",sum)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      meanx = float(items[0])
      rmsx = float(items[1])

      if Debug > 0: print("mean and rms in x: ",meanx," ",rmsx)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      meany = float(items[0])
      rmsy = float(items[1])

      if Debug > 0: print("mean, rms: ",meany," ",rmsy)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nunderx = int(items[0])
      noverx = int(items[1])

      if Debug > 0: print("number of under- and overflows in x: ",nunder," ",nover)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      underx = float(items[0])
      overx = float(items[1])

      if Debug > 0: print("under- and overflows in x: ",underx," ",overx)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nundery = int(items[0])
      novery = int(items[1])

      if Debug > 0: print("number of under- and overflows in y: ",
                          nundery," ",novery)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      undery = float(items[0])
      overy = float(items[1])

      if Debug > 0: print("under- and overflows in y: ",undery," ",overy)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nunderxuy = int(items[0])
      noverxuy = int(items[1])

      if Debug > 0: print("number of under- and overflows in x for underflows in y: ",
                          nunderxuy," ",noverxuy)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      underxuy = float(items[0])
      overxuy = float(items[1])

      if Debug > 0: print("under- and overflows in x for underflows in y: ",
                          underxuy," ",overxuy)

      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      nunderxoy = int(items[0])
      noverxoy = int(items[1])

      if Debug > 0: print("number of under- and overflows in x for overflows in y: ",
                          nunderxoy," ",noverxoy)
      line = fmhb.readline()
      if Debug > 1: print(line)
      sitems = line.split('!',1)
      items = sitems[0].split()

      underxoy = float(items[0])
      overxoy = float(items[1])

      if Debug > 0: print("under- and overflows in x for overflows in y: ",
                          underxoy," ",overxoy)

      cont2 = []
      contmn = 1.0e90
      contmx = -1.0e90
      sumx = 0.0
      sumx2 = 0.0
      sumy = 0.0
      sumy2 = 0.0
#15.10.2019      for i in range(nent):
      for i in range(nx*ny):
        line = fmhb.readline()
        items = line.split()
        ix = int(items[0])
        iy = int(items[1])
        x = float(items[2])
        sumx+=x
        sumx2+=x*x
        y = float(items[3])
        sumy+=y
        sumy2+=y*y
        c = float(items[4])
        if c < contmn: contmn=c
        if c > contmx: contmx=c
        if Debug > 0: print("ix, iy, x, y, cont: ",ix," ",iy," ",x," ",y," ",c)
        cont2.append([ix,iy,x,y,c,c,0.0,c*c,1])
      #endfor i in range():

      name = "h"+str(idh)
      head2 = [name,tit, # 0 1
               nx,xmin,xmax,dx, # 2 3 4 5
               ny,ymin,ymax,dy, # 6 7 8 9
               nent, contmn,contmx, sum,meanx,rmsx,meany,rmsy, # 10 11 12 13 14 15 16 17
               nunderx,noverx,undery,overy,  # 18 19 20 21
               nundery, novery, undery, overy, # 22 23 24 25
               nunderxuy, noverxuy, underxuy, overxuy, # 26 27 28 29
               nunderxoy, noverxoy, underxoy, overxoy, # 30 31 32 33
               sumx, sumx2, sumy, sumy2, 0 # 34 35 36 37 38
      ]

      ifound = -1
      nh2 = Nh2

      for i in range(nh2):
        h2h = H2head[i]
        if h2h[0] == idh:
          ifound = i
          break
      #endfor i in range(Nh2):

      if ifound >= 0:
        H2head[ifound] = head2
        H2[ifound] = cont2
      else:
        Nh2+=1
        cont2 = pd.DataFrame(cont2,columns=['ix','iy','x','y','z','ave','ez','z2','n'])
        H2head.append(head2)
        H2.append(cont2)
      #endif ifound:

      H2ind.append(name)

    elif kind == 3:

      name = "n"+str(idh)
#      if idh == 30: #reakpoint()

      headnt = [Nntup,name]

      line = fmhb.readline() # title length
      line = fmhb.readline() # title
      line = line.strip()
      if line[-1] == '$': line = line[:-1] # strip trailing $
      headnt.append(line)
      line = fmhb.readline()
      items = line.split()

      nvar = int(items[1])
      line = fmhb.readline() # directory

      headnt.append(nvar)

      names = []
      for i in range(nvar):
        line = fmhb.readline()
        sitems = line.split('!',1)
        items = sitems[0].split()
        nam = items[0]
        s0 = sitems[0]
        if nam == 'pow':
          nam = 'power'
          s0 = nam + "     " + items[1] + "      " + items[2]
        names.append(nam)
        headnt.append(s0)
      #endfor i in range(nvar):

      line = fmhb.readline()
      items = line.split()

      nent = int(items[0])
      headnt.append(nent)

      Nhead.append(headnt)

      contnt = []

      for i in range(nent):
        line = fmhb.readline() #entry number
        #assume max 5 items per data line
        n = 0
        event = []
        while n < nvar:
          line = fmhb.readline() # data line
          items = line.split()
          ni=len(items)
          n+=ni
          for k in range(ni):
            event.append(float(items[k]))
          #endfor k in range(ni)
        #endwhile n < nvar:
        contnt.append(event)
      #endfor i in range(nent):

      contnt = pd.DataFrame(contnt,columns=names)

      Ntup.append(contnt)
      Nind.append(name)

      Nntup+=1

    elif kind == 4:

      name = "nc"+str(idh)
      headct = [name]

      line = fmhb.readline() # title length
      line = fmhb.readline() # title
      line = line.strip()
      line = line[0:len(line)-1] # strip trailing $
      headct.append(line)

      # skip obsolete PAW stuff
      line = fmhb.readline()
      items = line.split()
      nvar = int(items[1])
      line = fmhb.readline() # directory

      for i in range(nvar):
        line = fmhb.readline() # skip it
      #endfor i in range(nvar):

      line = fmhb.readline() # skip it
      items = line.split()
      nent = int(items[0])

      contct = []

      for i in range(nent):
        line = fmhb.readline()
        contct.append(line.strip())
      #end for i in range(nent):

      Nnctup+=1
      #mhb.append([headct,contct])
      Nctup.append([headct,contct])
      Ncind.append(name)

    else:
      print("*** Error in mhb_to_pylist, Bad kind: ",kind)
      break
      #return -1
    #endif kind:

  #endwhile 1:

  fmhb.close()

  n222 = nget('n222')
  wave_input_parameters()

  #reakpoint()

  if n222.ispe.max():

    if n222.iwig.max() > 0:
      nwig = ncread("nwig","kpol:iz:iy:itz:ity:iegam:egam:z:y:tz:ty:ezr:ezi:eyr:eyi:wig:fdzy:fdtzty",'wigner.wav')
      if n222.iwef.max():
        nwef = ncread("nwef","kpol:iz:iy:itz:ity:iegam:egam:z:y:tz:ty:ezr:ezi:eyr:eyi:wig:fdzy:fdtzty",'wigner.wef')
      #endif
    #endif

    if Wigph:
      if not nexist("namppho"):
        readnamppho()
      else:
        namppho = nget("namppho")
      #endif
      if not nexist("nampele"):
        readnampele()
      else:
        nampele = nget("nampele")
      #endif
    #endif

  #endif ispec

  #Hdir[Kdir][0] = fmh
  Hdir[Kdir][1] = Ndir
  Hdir[Kdir][2] = Nh1
  Hdir[Kdir][3] = Nh2
  Hdir[Kdir][4] = Nntup
  Hdir[Kdir][5] = Nnctup

  Wdirs.append(Hdir[Kdir][0])

  print("\n Run number: ", Wrun)
  print(" User comment: ", Wcode,"\n")

  if nexist("n3700"):
    n3700 = nget("n3700")
    esel()
    WflowExp = n3700.ener.min()
    WfhigExp = n3700.ener.max()
    WnfrqExp = n3700.iene.max()
  #endif

  mhb_cd(Wdirs[-1])


  return 0

#enddef mhb_to_pylist

def end(sec=3, text=''):
  if text == '':
    print("--- Terminating in ",sec," seconds ---")
  else:
    print(text)
  time.sleep(sec)
  if platform.system() == 'Windows':
    stat = os.system("taskkill /F /PID " + str(os.getpid()))
  else:
    stat = os.system("kill " + str(os.getpid()))
  #endif platform.system() == 'Windows'
#enddef end():

def nbx(xmin=1., xmax=-1, plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nbx, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nbx',xmin,xmax,plopt]
  if getecho(): s = "nbx(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)
  #setwin(Lastwin)

  nplot('n10','x:bx',select=sel,plopt=plopt,legend='Bx')
  Lastwin = window_get_title()

  txyz('long. mag. field along trajectory','long. coord. x[m]','long. field Bx[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nbx(xmin=1., xmax=-1.,scalex=1., scaleby=1.):

def store_kdump_kpdf():
  global KdumpStore, KpdfStore, Kdump, Kpdf
  KdumpStore = Kdump
  KpdfStore = Kpdf
#enddef store_kdump_kpdf()

def restore_kdump_kpdf():
  global KdumpStore, KpdfStore, Kdump, Kpdf
  Kdump = KdumpStore
  Kpdf = KpdfStore
#enddef store_kdump_kpdf()

def nbybz(xmin=1., xmax=-1., plopt='line'):

  ktit = Ktitles
  kled = Klegend.get()

  opttitles(0)
  optlegend(1)

  kstat = getstat()
  optstat(False)

  nby(xmin,xmax,plopt)

  setlinecolor('b')
  nbz(xmin,xmax,plopt+'same')
  setlinecolor()

  opttitles(ktit)
  txyz('Magnetic field along trajectory','long. coord. [m]','mag. fields By and Bz [T]')
  optlegend(kled)

  LastPlot = ['nbybz',xmin,xmax,plopt]
  if getecho(): s = "nbybz(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  optstat(kstat)

#def nbybz(xmin=1., xmax=-1., plopt='line')

def hcs0123(key='s0123', plopt='2d', Tit='!', xTit='!', yTit='!'):

  if getecho(): s = "hcs0123(key='" + key + "', plopt='" + plopt \
  + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit + "')"; print(s)

  ktit = Ktitles
  kled = Klegend.get()
  optlegend(1)
  kstat = getstat()
  optstat(False)

  if xTit == '!': xTit="photon energy [eV]"
  x = Wselx; y = Wsely*1000.; z = Wselz*1000.
  bw = Wbw * 100.

  if key.lower() == 's0123' or key.lower() == 's':

    if Tit == "!":
      Tit = "Density of S0, S1, S2 and S3\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
      #endif
    #endif

    sethistcolor('black')
    hcfluxden("s0",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("s1",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("s2",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("s3",plopt + 'same',"","","")

    plt.legend(['S0','S1','S2','S3'])

  elif key.lower() == 's0123f' or key.lower() == 'sf' or key.lower() == 'sf0123':

    if Tit == "!":
      Tit = "Dens. of S0, S1, S2 and S3 with emittance\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("s0f",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("s1f",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("s2f",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("s3f",plopt + 'same',"","","")

    plt.legend(['S0','S1','S2','S3'])

  elif key.lower() == 's0123e' or key.lower() == 'se' or key.lower() == 'se0123':

    if Tit == "!":
      Tit = "Dens. of S0, S1, S2 and S3 with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("s0e",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("s1e",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("s2e",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("s3e",plopt + 'same',"","","")

    plt.legend(['S0','S1','S2','S3'])

  elif key.lower() == 's0123ef' or key.lower() == 'sef' or key.lower() == 'sef0123' \
  or key.lower() == 's0123fe' or key.lower() == 'sfe' or key.lower() == 'sfe0123':

    if Tit == "!":
      Tit = "Dens. of S0, S1, S2 and S3 with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("s0ef",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("s1ef",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("s2ef",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("s3ef",plopt + 'same',"","","")

    plt.legend(['S0','S1','S2','S3'])

  elif key.lower() == 'p0123' or key.lower() == 'p':

    if Tit == "!":
      Tit = "Pola. P0, P1, P2, P3\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!": yTit = 'Degree of polarization'

    sethistcolor('black')
    hcfluxden("p0",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("p1",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("p2",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("p3",plopt + 'same',"","","")

    plt.legend(['P0','P1','P2','P3'])

  elif key.lower() == 'p0123f' or key.lower() == 'pf' or key.lower() == 'pf0123':

    if Tit == "!":
      Tit = "Pola. P0, P1, P2 and P3 with emittance\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!": yTit = 'Degree of polarization'

    sethistcolor('black')
    hcfluxden("p0f",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("p1f",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("p2f",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("p3f",plopt + 'same',"","","")

    plt.legend(['P0','P1','P2','P3'])

  elif key.lower() == 'p0123e' or key.lower() == 'pe' or key.lower() == 'pe0123':

    if Tit == "!":
      Tit = "Pola. P0, P1, P2, and P3 with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!": yTit = 'Degree of polarization'

    sethistcolor('black')
    hcfluxden("p0e",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("p1e",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("p2e",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("p3e",plopt + 'same',"","","")

    plt.legend(['P0','P1','P2','P3'])

  elif key.lower() == 'p0123ef' or key.lower() == 'pef' or key.lower() == 'pef0123' \
  or key.lower() == 'p0123fe' or key.lower() == 'pfe' or key.lower() == 'pfe0123':

    if Tit == "!":
      Tit = "Pola. P0, P1, P2 and P3 with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!": yTit = 'Degree of polarization'

    sethistcolor('black')
    hcfluxden("p0ef",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("p1ef",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("p2ef",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("p3ef",plopt + 'same',"","","")

    plt.legend(['P0','P1','P2','P3'])

  elif key.lower() == 'm0123' or key.lower() == 'm':

    if Tit == "!":
      Tit = "S0*P0**2, S0*P1**2, S0*P2**2, S0*P3**3\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("m0",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("m1",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("m2",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("m3",plopt + 'same',"","","")

    plt.legend(['S0*P0**2','S0*P1**2','S0*P2**2','S0*P3**2'])

  elif key.lower() == 'm0123f' or key.lower() == 'mf' or key.lower() == 'mf0123':

    if Tit == "!":
      Tit = "S0*P0**2, S0*P1**2, S0*P2**2, S0*P3**3 with emittance\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("m0f",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("m1f",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("m2f",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("m3f",plopt + 'same',"","","")

    plt.legend(['S0*P0**2','S0*P1**2','S0*P2**2','S0*P3**2'])

  elif key.lower() == 'm0123e' or key.lower() == 'me' or key.lower() == 'me0123':

    if Tit == "!":
      Tit = "S0*P0**2, S0*P1**2, S0*P2**2, S0*P3**3 with e-spread \nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("m0e",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("m1e",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("m2e",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("m3e",plopt + 'same',"","","")

    plt.legend(['S0*P0**2','S0*P1**2','S0*P2**2','S0*P3**2'])

  elif key.lower() == 'm0123ef' or key.lower() == 'mef' or key.lower() == 'mef0123' \
  or key.lower() == 'm0123fe' or key.lower() == 'mfe' or key.lower() == 'mfe0123':

    if Tit == "!":
      Tit = "S0*P0**2, S0*P1**2, S0*P2**2, S0*P3**3 with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

    sethistcolor('black')
    hcfluxden("m0ef",plopt,Tit,xTit,yTit)
    sethistcolor('b')
    hcfluxden("m1ef",plopt + 'same',"","","")
    sethistcolor('g')
    hcfluxden("m2ef",plopt + 'same',"","","")
    sethistcolor('r')
    hcfluxden("m3ef",plopt + 'same',"","","")

    plt.legend(['S0*P0**2','S0*P1**2','S0*P2**2','S0*P3**2'])

  #endif key == 'fd' or key == 's0'

  setlinecolor()
  optlegend(kled)
  optstat(True)

  LastPlot = ['hc20123',plopt,Tit,xTit,yTit]

#def hcs0123(key='fd', plopt='2d', Tit='!', xTit='!', yTit='!')

def nypzp(xmin=1., xmax=-1., plopt='line'):

  ktit = Ktitles
  kled = Klegend.get()
  opttitles(0)
  optlegend(1)
  nzp(xmin,xmax,plopt)
  setlinecolor('b')
  nyp(xmin,xmax,plopt+'same')
  setlinecolor()
  opttitles(ktit)
  txyz('Hori. and vert. projection of slopes','long. coord. [m]',"slopes z' and y' [mrad]")
  optlegend(kled)

  LastPlot = ['nypzp',xmin,xmax,plopt]
  if getecho(): s = "nyz(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

#def nypzp(xmin=1., xmax=-1., plopt='line')

def nyz(xmin=1., xmax=-1., plopt='line'):

  if not nexist('n10'):
    print("Nothing to plot in nyz, there is no N-tuple n10!")
    return
  #endif

  if getecho(): s = "nyz(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nminmax('n10','y','',0)
  scaley = 1.0e3
  uny = "[mm]"

  kstat = getstat()
  optstat(False)

  if Nmax - Nmin < 0.001:
    scaley = 1.e6
    uny = TeX_mum
  #endif

  nminmax('n10','z','',0)
  scalez = 1.0e3
  unz = "[mm]"

  if Nmax - Nmin < 0.001:
    scalez = 1.e6
    unz = TeX_mum
  #endif

  if scalez < scaley:
    scaley = scalez
    uni = unz
  else:
    scalez = scaley
    uni = uny
  #endif

  ktit = Ktitles
  kled = Klegend.get()
  opttitles(0)
  optlegend(1)
  nz(xmin,xmax,plopt,uni)
  setlinecolor('b')
  ny(xmin,xmax,plopt+'same',uni)
  setlinecolor()
  opttitles(ktit)
  txyz('Hori. and vert. projection of trajectory','long. coord. [m]','y and z ' + uni + '')
  optlegend(kled)

  LastPlot = ['nyz',xmin,xmax,plopt]
  optstat(kstat)

#def nyz(xmin=1., xmax=-1., plopt='line')

def nbtab(fbtab="wave_wbtab.dat"):

  if not os.path.exists(fbtab):
    print("*** Error in nbtab: File",fbtab,"not found ***")
    return None
  #endif

  nbtab = ncread("nbtab","x:by:y:z:byi:byii:dbydzi:d2bydz2i:d2bzdz2i:d2bydy2i:"+
 "d2bzdy2i:d2bydz2ii:d2bzdz2ii:d2bydy2ii:d2bzdy2ii:ayi:azi",fbtab,skiphead=3)
  ninfo(nbtab)

  return nbtab

#enddef nbtab(fbtab="wave_wbtab.dat")

def nby(xmin=1., xmax=-1., plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nby, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nby',xmin,xmax,plopt]
  #reakpoint()
  if getecho(): s = "nby(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n10','x:by',select=sel,plopt=plopt,legend='By')
  Lastwin = window_get_title()

  txyz('vert. mag. field along trajectory','long. coord. x[m]','vert. field By[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nby(xmin=1., xmax=-1.,scalex=1., scaleby=1.):

def nbys(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nbys, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nby(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nbys',xmin,xmax,plopt]
  if getecho(): s = "nbys(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:by',select=sel,plopt=plopt,legend='By')
  Lastwin = window_get_title()

  txyz('vert. mag. field of sources','long. coord. x[m]','vert. field By[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nbys(xmin=1., xmax=-1....):

def nbz(xmin=1., xmax=-1., plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nbz, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nbz',xmin,xmax,plopt]
  if getecho(): s = "nbz(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n10','x:bz',select=sel,plopt=plopt,legend='Bz')
  Lastwin = window_get_title()

  txyz('hori. mag. field along trajectory','long. coord. x[m]','hori. field Bz[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nbz(xmin=1., xmax=-1.,scalex=1., scaleby=1.):

def nbzs(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nbzs, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nbz(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nbzs',xmin,xmax,plopt]
  if getecho(): s = "nbzs(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:bz',select=sel,plopt=plopt,legend='Bz')
  Lastwin = window_get_title()

  txyz('hori. mag. field of sources','long. coord. x[m]','vert. field Bz[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nbzs(xmin=1., xmax=-1....):

def nbxs(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nbxs, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nbx(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nbxs',xmin,xmax,plopt]
  if getecho(): s = "nbxs(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:bx',select=sel,plopt=plopt,legend='Bx')
  Lastwin = window_get_title()

  txyz('long. mag. field of sources','long. coord. x[m]','vert. field Bx[T]')

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nbzs(xmin=1., xmax=-1....):

def nz(xmin=1., xmax=-1., plopt='line',unitz='auto'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nz, there is no N-tuple n10!")
    return
  #endif

  #reakpoint()
  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nz',xmin,xmax,plopt]
  if getecho(): s = "nz(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  if unitz == 'mm':
    scalez = 1.0e3
    unz = "[mm]"
  elif unitz == 'mum':
    scalez = 1.0e6
    unz = TeX_mum
  else:
    nminmax('n10','z',sel,0)
    scalez = 1.0e3
    unz = "[mm]"
    if Nmax - Nmin < 0.001:
      scalez = 1.e6
      unz = TeX_mum
  #endif scalez == auto.

  nplot('n10','x:z',select=sel,plopt=plopt,legend='z',scaley=scalez)
  Lastwin = window_get_title()

  txyz('Trajectory','long. coord. x[m]','hori. displacement z ' + unz)

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nz(xmin=1., xmax=-1.,plopt)

def nzs(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nzs, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nz(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nzs',xmin,xmax,plopt]
  if getecho(): s = "nzs(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nminmax('n10','y','',0)
  scaley = 1.0e3
  uny = "[mm]"
  if Nmax - Nmin < 0.001:
    scaley = 1.e6
    uny = TeX_mum
  #endif

  nminmax('n10','z','',0)
  scalez = 1.0e3
  unz = "[mm]"
  if Nmax - Nmin < 0.001:
    scalez = 1.e6
    unz = TeX_mum
  #endif

  if scalez < scaley:
    scaley = scalez
    uni = unz
  else:
    scalez = scaley
    uni = uny
  #endif

  nplot('n11','x:z',select=sel,plopt=plopt,legend='z',scaley=scalez)
  Lastwin = window_get_title()

  txyz('Sources','long. coord. x[m]','hori. displacement z' + uni)

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nzs(xmin=1., xmax=-1.,plopt)

def nzp(xmin=1., xmax=-1., plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nzp, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nzp',xmin,xmax,plopt]
  if getecho(): s = "nzp(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n10','x:vz/vx',select=sel,plopt=plopt,legend="z'",scaley=1.e3)
  Lastwin = window_get_title()

  txyz("Trajectory","long. coord. x [m]","hori. slope z' [mrad]")

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nzp(xmin=1., xmax=-1.,scalex=1., scaleby=1.):

def nzps(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nzps, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nzp(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nzps',xmin,xmax,plopt]
  if getecho(): s = "nzps(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:vz/vx',select=sel,plopt=plopt,legend="z'",scaley=1.e3)
  Lastwin = window_get_title()

  txyz("Sources","long. coord. x [m]","hori. slope z' [mrad]")

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nzps(xmin=1., xmax=-1.,plopt='line'):

def nyp(xmin=1., xmax=-1., plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in nyp, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nyp',xmin,xmax,plopt]
  if getecho(): s = "nyp(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n10','x:vy/vx',select=sel,plopt=plopt,legend="y'",scaley=1.e3)
  Lastwin = window_get_title()

  txyz("Trajectory","long. coord. x [m]","vert. slope y' [mrad]")

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nyp(xmin=1., xmax=-1., plopt='line')

def nyps(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nyps, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    nyp(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nyps',xmin,xmax,plopt]
  if getecho(): s = "nyps(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:vy/vx',select=sel,plopt=plopt,legend="y'",scaley=1.e3)
  Lastwin = window_get_title()

  txyz("Sources","long. coord. x [m]","vert. slope y' [mrad]")

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef nyps(xmin=1., xmax=-1., plopt='line')

def ntrack(xmin=1., xmax=-1., plopt='line'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in ntrack, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['ntrack',xmin,xmax,plopt]
  if getecho(): s = "ntrack(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nminmax('n10','y',sel,0)
  scaley = 1.0e3
  uny = "[mm]"

  if Nmax - Nmin < 0.001:
    scaley = 1.e6
    uny = TeX_mum
  #endif Nmax - Nmin < 0.001

  nminmax('n10','z',sel,0)
  scalez = 1.0e3
  unz = "[mm]"

  if Nmax - Nmin < 0.001:
    scalez = 1.e6
    unz = TeX_mum
  #endif Nmax - Nmin < 0.001

  nplot('n10','x:z:y',select=sel,plopt=plopt,scaley=scalez,scalez=scaley)
  Lastwin = window_get_title()

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

  txyz("Trajectory", "long. coord. x [m]", "hori. coord. z " + unz, "vert. coord. y " + uny)

#enddef ntrack(xmin=1., xmax=-1., plopt='line')

def ntracks(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in ntracks, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    if nexist('n10'):
      ntrack(xmin,xmax,'line')
      plopt = 'markersame'
    #endif
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['ntracks',xmin,xmax,plopt]
  if getecho(): s = "ntracks(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:z:y',select=sel,plopt=plopt,scaley=1.e6,scalez=1.e6)
  Lastwin = window_get_title()

  txyz("Sources","long. coord. x [m]","hori. coord. z " + TeX_mum,"vert. coord. y " + TeX_mum)

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef ntracks(xmin=1., xmax=-1., plopt='line')

def ny(xmin=1., xmax=-1., plopt='line', unity='auto'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n10'):
    print("Nothing to plot in ny, there is no N-tuple n10!")
    return
  #endif

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['ny',xmin,xmax,plopt]
  if getecho(): s = "ny(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  if unity == 'mm':
    scaley = 1.0e3
    uny = "[mm]"
  elif unity == 'mum':
    scaley = 1.0e6
    uny = TeX_mum
  else:
    nminmax('n10','y',sel,0)
    scaley = 1.0e3
    uny = "[mm]"
    if Nmax - Nmin < 0.001:
      scaley = 1.e6
      uny = TeX_mum
  #endif scaley == auto.

  nplot('n10','x:y',select=sel,plopt=plopt,legend='y',scaley=scaley)
  Lastwin = window_get_title()

  txyz('Trajectory','long. coord. x[m]','vert. displacement y ' + uny)

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef ny(xmin=1., xmax=-1.,plopt='line')

def nys(xmin=1., xmax=-1., plopt='default'):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not nexist('n11'):
    print("Nothing to plot in nys, there is no N-tuple n11!")
    return
  #endif

  if plopt == 'default':
    ny(xmin,xmax,'line')
    plopt = 'markersame'
  #endif plopt == 'default'

  if xmin < xmax:
    sel = 'x >= ' + str(xmin) + 'and x <= ' + str(xmax)
  else:
    sel = ''
  #endif xmin < xmax

  LastPlot = ['nys',xmin,xmax,plopt]
  if getecho(): s = "nys(" + str(xmin) +"," + str(xmax) + ",'" + plopt + "')"; print(s)

  nplot('n11','x:y',select=sel,plopt=plopt,legend='y',scaley=1.e6)
  Lastwin = window_get_title()

  txyz('Sources','long. coord. x[m]','vert. displacement y ' + TeX_mum)

  kcurr = Kcurr; Kcurr = 0
  wave_title('default')
  Kcurr = kcurr

#enddef ny(xmin=1., xmax=-1.,plopt='line')

def wave_title(gtit='Run_and_Code', fontsize=-9):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz

#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  Fig = plt.gcf()

  if gtit == 'default':

    gtit = ''

    if Kcode: gtit = Wcode
    if Kebeam: gtit += ", "+ "{:.4g}".format(Webea) + "GeV"
    if Kcurr: gtit += ", "+ str(Wcurr*1000.) + "mA"

  else:
    if gtit == 'Run_and_Code' or gtit=='!':
      gtit = 'Run ' + str(Wrun) + ': ' + Wcode
    elif gtit == 'Code':
      gtit = Wcode
      #endif gtit == 'Run_and_Code':

      if Kebeam:
        gtit += ", "+ "{:.4g}".format(Webea) + "GeV"
      #endif

      if Kcurr:
        gtit += ", "+ str(Wcurr*1000.) + "mA"
      #endif
  #endif gtit == 'default'

  if fontsize == -9: fontsize = GtitFontSize

  if gtit != '':
    Fig.suptitle(gtit, fontsize=fontsize)
    showplot()

  Gtit = gtit
  GtitFontSize = fontsize

  date_on_figure()
  #run_on_figure()

#def wave_title(gtit='Run_and_Code', fontsize=16)

def list_wave_input_parameters():
  ninfo('n222')

wvars = list_wave_input_parameters

def wave_input_parameters():

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz



  #reakpoint()

  if nexist('n222'):

    idn = GetIndexN('n222')
    nt = Ntup[idn]

    Webea =  nt.ebea[0]
    Wcurr =  nt.curr[0]
    Wipin = nt.ipin[0]
    Wcir = nt.icir[0]
    Wpiny = nt.piny[0]
    Wpinx = nt.pinx[0]
    Wpinz = nt.pinz[0]
    Wpinw = nt.pinw[0]
    Wpinh = nt.pinh[0]
    Wpinr = nt.pinr[0]
    Wmpiz = nt.mpiz[0]
    Wmpiy = nt.mpiy[0]
    Wmpir = nt.mpir[0]
    Wmpip = nt.mpip[0]
    Wicbr = nt.icbr[0]
    Wselx = nt.selx[0]
    Wsely = nt.sely[0]
    Wselz = nt.selz[0]
    Wphax = nt.phax[0]
    Wsigz = nt.sigz[0]
    Wsigy = nt.sigy[0]
    Wsgzp = nt.sgzp[0]
    Wsgyp = nt.sgyp[0]
    Wespr = nt.espr[0]
    Wif2p = nt.if2p[0]
    Wnfrq = nt.nfrq[0]
    Wflow = nt.flow[0]
    Wfhig = nt.fhig[0]
    Wispe = nt.ispe[0]
    Wispm = nt.ispm[0]
    Widip = nt.idip[0]
    Wnlpo = nt.nlpo[0]
    Wbw = nt.bw[0]
    Wibun = nt.ibun[0]
    Wnbun = nt.nbun[0]
    Wneib = nt.neib[0]
    Wiamp = nt.iamp[0]
    Wielo = nt.ielo[0]
    Wifol = nt.ifol[0]
    Wiefo = nt.iefo[0]
    Wirun = nt.irun[0]
    Widat = nt.idat[0]
    Witim = nt.itim[0]
    Wvers = nt.vers[0]
    Wisto = nt.isto[0]
    Wnoby = nt.noby[0]
    Wnobz = nt.nobz[0]
    Wwal1 = nt.wal1[0]
    Wwal2 = nt.wal2[0]
    Wxabs = nt.xabs[0]
    Wzab1 = nt.zab1[0]
    Wzab2 = nt.zab2[0]
    Wibri = nt.ibri[0]
    Wbeta = nt.ibet[0]
    Wigph = nt.igph[0]
    Wkamp = nt.kamp[0]

  #endif nexist('n222')

  if Wispe:
    IyCut = int(np.mod(Wicbr,Wnoby))
    IzCut = int(np.mod(Wicbr,Wnobz))
  #endif


#enddef wave_input_parameters()

def hcfluxden(key='fd', plopt='!', Tit='!', xTit='!', yTit='!', clipe='!'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not Wispe:
    print("*** Error in hcfluxden(...): No spectral data, check ISPEC in wave.in ***")
    return
  #endif

  if getecho():
    if type(clipe) == str:
      s = "hcfluxden(key='" + key + "', plopt='" + plopt \
      + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit + ", clipe='" + clipe + "')"
    else:
      s = "hcfluxden(key='" + key + "', plopt='" + plopt \
      + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit + ", clipe=" + str(clipe) + ")"
    #endif
    print(s)
  #endif getecho()

  if clipe == '!' and Wiefo >0:
    clipe = 'yes'
  else:
    clipe = 'no'

  plotopt(plopt)

  if plopt == '!' or plopt == 'same' or plopt == 'S':
    if Wipin == 3.0:
      if Isame: plopt = 'sameprof'
      else: plopt = 'prof'
    else:
      plopt='2d'
    #endif
  #endif

  pinx = Wpinx
  piny = Wpiny * 1000.
  pinz = Wpinz * 1000.
  pinw = Wpinw * 1000.
  pinh = Wpinh * 1000.
  pinr = Wpinr * 1000.

  if Isame == 0:

    WclipE = 'no'

    if type(clipe) == str and clipe.lower() == 'yes' \
    or type(clipe) == int and clipe \
    or type(clipe) == bool and clipe : WclipE = 'yes'

    if WclipE == 'yes':
      dE = (Wfhig - Wflow) /max(1.,Wnfrq-1)
      ZoomXmin = max(ZoomXmin,Wflow+dE/2.)
      ZoomXmax = min(ZoomXmax,Wfhig-dE/2.)
    else:
      dE = (WfhigExp - WflowExp) /max(1.,WnfrqExp-1)
      ZoomXmin = max(ZoomXmin,WflowExp-dE/2.)
      ZoomXmax = min(ZoomXmax,WfhigExp+dE/2.)
    #endif

  #endif !Isame

  if getwin() != 'Eph Select': LastPlot = ['hcfluxden',plopt,Tit,xTit,yTit]

  if not key: key = 'fd'

  if key.lower() in ['spec','fd','f']: key = 'flux'
  elif key.lower() in ['specf','fdf','f']: key = 'fluxf'

  if (key == "fde" or key == "fdef" or
      key == "s0e" or key == "s1e" or key == "s2e" or key == "s3e" or key == "s23e" or
      key == "p0e" or key == "p1e" or key == "p2e" or key == "spe" or
      key == "m23e" or key == "m3e" or key == "p23e" or key == "p3e" or
      key == "m0e" or key == "m1e" or key == "m2e" or key == "sme" or
      key == "b0e" or key == "b1e" or key == "b2e" or key == "sbe" or
      key == "s0ef" or key == "s1ef" or key == "s2ef" or key == "s3ef" or
      key == "p0ef" or key == "p1ef" or key == "p2ef" or key == "spef" or
      key == "m23ef" or key == "m3ef" or key == "p23ef" or key == "p3ef" or
      key == "m0ef" or key == "m1ef" or key == "m2ef" or key == "smef" or
      key == "b0ef" or key == "b1ef" or key == "b2ef" or key == "sbef"
     ) and Wiefo == 0:
    print("*** Nothing to plot, since IEFOLD was zero for this WAVE run!");
    return
  #endif (key == "fde" or key == "fdef" or

  if ( key == "fluxf" or
      key == "s0f" or key == "s1f" or key == "s2f" or key == "s3f" or key == "s23f" or
      key == "p0f" or key == "p1f" or key == "p2f" or key == "spf" or
      key == "m23f" or key == "m3f" or key == "p23f" or key == "p3f" or
      key == "m0f" or key == "m1f" or key == "m2f" or key == "smf" or
      key == "b0f" or key == "b1f" or key == "b2f" or key == "sbf" or
      key == "fdef" or
      key == "s0ef" or key == "s1ef" or key == "s2ef" or key == "s3ef" or key == "s23ef" or
      key == "p0ef" or key == "p1ef" or key == "p2ef" or key == "spef" or
      key == "m23ef" or key == "m3ef" or key == "p23ef" or key == "p3ef" or
      key == "m0ef" or key == "m1ef" or key == "m2ef" or key == "smef" or
      key == "b0ef" or key == "b1ef" or key == "b2ef" or key == "sbef"
     ) and Wifol == 0:
    print("*** Nothing to plot, since IFOLD was zero for this WAVE run!")
    return
  #endif ( key == "fluxf"

  #/////////////////////////////////////////////////////
  imeri=-1
  if key=="m0": imeri=0
  elif key=="m1":imeri=1
  elif key=="m2":imeri=2
  elif key=="m3":imeri=3
  elif key=="m23": imeri=23

  kpola=0
  if key=="p0": kpola=154000
  elif key=="p1": kpola=154500
  elif key=="p2": kpola=155000
  elif key=="p3": kpola=156000
  elif key=="p23": kpola=157000

  ipola=-1
  if key=="p0": ipola=0
  elif key=="p1": ipola=1
  elif key=="p2": ipola=2
  elif key=="p3": ipola=3
  elif key=="p23": ipola=23

  ibril=-1
  if key=="b0": ibril=0
  elif key=="b1": ibril=1
  elif key=="b2": ibril=2
  elif key=="b3": ibril=3

  istok=-1
  if key=="s0": istok=0
  elif key=="s1": istok=1
  elif key=="s2": istok=2
  elif key=="s3": istok=3
  elif key=="s23": istok=23

  #/////////////////////////////////////////////////////
  imerie=-1
  if key=="m0e": imerie=0
  elif key=="m1e": imerie=1
  elif key=="m2e": imerie=2
  elif key=="m3e": imerie=3
  elif key=="m23e": imerie=23

  kpolae=0
  if key=="p0e": kpolae=174000
  elif key=="p1e": kpolae=174500
  elif key=="p2e": kpolae=175000
  elif key=="p3e": kpolae=176000
  elif key=="p23e": kpolae=177000

  ipolae=-1
  if key=="p0e": ipolae=0
  elif key=="p1e": ipolae=1
  elif key=="p2e": ipolae=2
  elif key=="p3e": ipolae=3
  elif key=="p23e": ipolae=23

  ibrile=-1
  if key=="b0e": ibrile=0
  elif key=="b1e": ibrile=1
  elif key=="b2e": ibrile=2
  elif key=="b3e": ibrile=3

  istoke=-2
  if key=="s0e": istoke=0
  elif key=="fde": istoke=-1
  elif key=="s1e": istoke=1
  elif key=="s2e": istoke=2
  elif key=="s3e": istoke=3
  elif key=="s23e": istoke=23

  #/////////////////////////////////////////////////////
  imerief=-1
  if key=="m0ef": imerief=0
  elif key=="m1ef": imerief=1
  elif key=="m2ef": imerief=2
  elif key=="m3ef": imerief=3
  elif key=="m23ef": imerief=23

  kpolaef=0
  if key=="p0ef": kpolaef=184000
  elif key=="p1ef": kpolaef=184500
  elif key=="p2ef": kpolaef=185000
  elif key=="p3ef": kpolaef=186000
  elif key=="p23ef": kpolaef=187000

  ipolaef=-1
  if key=="p0ef": ipolaef=0
  elif key=="p1ef": ipolaef=1
  elif key=="p2ef": ipolaef=2
  elif key=="p3ef": ipolaef=3
  elif key=="p23ef": ipolaef=23

  ibrilef=-1
  if key=="b0ef": ibrilef=0
  elif key=="b1ef": ibrilef=1
  elif key=="b2ef": ibrilef=2
  elif key=="b3ef": ibrilef=3

  istokef=-2
  if key=="s0ef": istokef=0
  elif key=="fdef": istokef=-1
  elif key=="s1ef": istokef=1
  elif key=="s2ef": istokef=2
  elif key=="s23ef": istokef=23

  #/////////////////////////////////////////////////////
  imerif=-1
  if key=="m0f": imerif=0
  elif key=="m1f": imerif=1
  elif key=="m2f": imerif=2
  elif key=="m3f": imerif=3
  elif key=="m23f": imerif=23

  kpolaf=0
  if key=="p0f": kpolaf=164000
  elif key=="p1f": kpolaf=164500
  elif key=="p2f": kpolaf=165000
  elif key=="p3f": kpolaf=166000
  elif key=="p23f": kpolaf=167000

  ipolaf=-1
  if key=="p0f": ipolaf=0
  elif key=="p1f": ipolaf=1
  elif key=="p2f": ipolaf=2
  elif key=="p3f": ipolaf=3
  elif key=="p23f": ipolaf=23

  ibrilf=-1
  if key=="b0f": ibrilf=0
  elif key=="b1f": ibrilf=1
  elif key=="b2f": ibrilf=2
  elif key=="b3f": ibrilf=3

  istokf=-1
  if key=="s0f": istokf=0
  elif key=="s1f": istokf=1
  elif key=="s2f": istokf=2
  elif key=="s3f": istokf=3
  elif key=="s23f": istokf=23

  if Wispe == 0:
    print("\n*** No spectral data available for this run, (ISPEC=0)")
    return
  #endif

  bw = Wbw * 100.
  icbrill = int(Wicbr)

  if yTit == "!":
    if Kcurr == 0:
      yTitBrill = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/mrad$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      yTitBrill = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/mrad$^{2}$'
    #endif
  #endif

  if xTit == '!': xTit="photon energy [eV]"

  if ipola==-1 and ibril==-1 and yTit=="!":
    tit = 'Flux-density distribution'
    if Kcurr == 0:
      yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif
  #endif ipola==-1 and ibril==-1 and yTit=="!"

  x = Wselx; y = Wsely*1000.; z = Wselz*1000.

  if key == "flux":

    if Tit== "!":
      Tit = "Flux-density\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun:
        if Wcir:
          Tit = "Incoh. mean flux-density through pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
        else:
          Tit = "Incoh. mean flux-density through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
        #endif
      #endif
      #Tit += " (multi-particle beam)"
    #endif

    h='h148000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif key == "fluxf":
    if Tit== "!":
      Tit = "Flux-density with emit\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
    #endif
    h='h149000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istok == 23:
    if Tit== "!":
      Tit = "Density of Sqrt(S2**2+S3**2)\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      #if Wibun: Tit += " (multi-particle beam)"
      if Wibun:
        if Wcir:
          Tit = "Incoh. mean density of Sqrt(S2**2+S3**2) through pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
        else:
          Tit = "Incoh. mean flux-density of Sqrt(S2**2+S3**2) through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
        #endif
      #endif
    idx23 = hmul('h157000','h150000','hs23den')
    h = 'hs23den'
    hplot1d(idx23,plopt,Tit,xTit,yTit)

  elif istok >= 0:
    if Tit== "!":
      Tit = "Density of S{:,d}\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(istok,x,y,z)
      #if Wibun: Tit += " (multi-particle beam)"
      if Wibun:
        if Wcir:
          Tit = "Incoh. mean density of S{:,d} through pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(istok,pinr,pinx,piny,pinz)
        else:
          Tit = "Incoh. mean flux-density of S{:,d} through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(istok,pinw,pinh,pinx,piny,pinz)
        #endif
      #endif
    h = 'h15{:,d}000'.format(istok)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokf == 23:
    if Tit== "!":
      Tit = "Density of Sqrt(S2**2+S3**2) with emit.\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    idx23 = hmul('h167000','h160000','hs23denf')
    h = 'hs23denf'
    hplot1d(idx23,plopt,Tit,xTit,yTit)

  elif istokf >= 0:
    if Tit== "!":
      Tit = "Density of S{:,d} with emit.\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(istokf,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h16{:,d}000'.format(istokf)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istoke == -1:
    if Tit== "!":
      Tit = "Flux-density with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h170000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istoke == 23:
    if Tit== "!":
      Tit = "Density of Sqrt(S2**2+S3**2) with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    idx23 = hmul('h177000','h170000','hs23dene')
    h = 'hs23dene'
    hplot1d(idx23,plopt,Tit,xTit,yTit)

  elif istoke >= 0:
    if Tit== "!":
      Tit = "Density of S{:,d} with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(istoke,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h17{:,d}000'.format(istoke)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokef == 23:
    if Tit== "!":
      Tit = "Density of Sqrt(S2**2+S3**2) with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    idx23 = hmul('h187000','h180000','hs23denef')
    h = 'hs23denef'
    hplot1d(idx23,plopt,Tit,xTit,yTit)

  elif istokef >= 0:
    if Tit== "!":
      Tit = "Density of S{:,d} with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(istokef,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h18{:,d}000'.format(istokef)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokef == -1:
    if Tit== "!":
      Tit = "Flux-density with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h='h180000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ibril >= 0:
    if Tit== "!":
      Tit = "Brilliance of S{:,d}\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ibril,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h19{:,d}000'.format(ibril)
    hplot1d(h,plopt,Tit,xTit,yTitBrill)

  elif ibrile >= 0:
    if Tit== "!":
      Tit = "Brilliance of S{:,d} with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ibrile,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h19{:,d}000'.format(ibrile+4)
    hplot1d(h,plopt,Tit,xTit,yTitBrill)

  elif ibrilf >= 0:
    if Tit== "!":
      Tit = "Brilliance of S{:,d} with emit.\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ibrilf,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h19{:,d}500'.format(ibrilf)
    hplot1d(h,plopt,Tit,xTit,yTitBrill)

  elif ibrilef >= 0:
    if Tit== "!":
      Tit = "Brilliance of S{:,d} with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ibrilef,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    h = 'h19{:,d}500'.format(ibrilef+4)
    hplot1d(h,plopt,Tit,xTit,yTitBrill)

  elif ipolae >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ipolae,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolae)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipolaef >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ipolaef,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolaef)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipolaf >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with emit.\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ipolaf,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolaf)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipola >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d}\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(ipola,x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpola)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif imeri >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imeri,imeri) + "\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"

    if imeri == 0:
      idxm = hmul("h154000","h154000","hp02")
      idxm =hmul("hp02","h150000",'hmeri0')
      h = 'hmeri0'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 1:
      idxm = hmul("h154500","h154500","hp12")
      idxm =hmul("hp12","h150000",'hmeri12')
      h = 'hmeri1'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 2:
      idxm = hmul("h155000","h155000","hp22")
      idxm =hmul("hp22","h150000",'hmeri2')
      h = 'hmeri2'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 3:
      idxm = hmul("h156000","h156000","hp23")
      idxm =hmul("hp23","h150000",'hmeri3')
      h = 'hmeri3'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 23:
      idxm = hmul("h157000","h157000","hp223")
      idxm =hmul("hp223","h150000",'hmeri23')
      h = 'hmeri23'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerif >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerif,imerif) + " with emit.\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"

    if imerif == 0:
      idxm = hmul("h164000","h164000","hp02f")
      idxm =hmul("hp02f","h160000",'hmeri0f')
      h = 'hmeri0f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 1:
      idxm = hmul("h164500","h164500","hp12f")
      idxm =hmul("hp12f","h160000",'hmeri1f')
      h = 'hmeri1f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 2:
      idxm = hmul("h165000","h165000","hp22f")
      idxm =hmul("hp22f","h160000",'hmeri2f')
      h = 'hmeri2f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 3:
      h = 'h168000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 23:
      h = 'h169000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerief >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerief,imerief) + " with emit. and e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"

    if imerief == 0:
      idxm = hmul("h184000","h184000","hp02ef")
      idxm =hmul("hp02ef","h180000",'hmeri0ef')
      h = 'hmeri0ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 1:
      idxm = hmul("h184500","h184500","hp12ef")
      idxm =hmul("hp12ef","h180000",'hmeri1ef')
      h = 'hmeri1ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 2:
      idxm = hmul("h185000","h185000","hp22ef")
      idxm =hmul("hp22ef","h180000",'hmeri2ef')
      h = 'hmeri2ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 3:
      h = 'h188000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 23:
      h = 'h189000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerie >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerie,imerie) + " with e-spread\nat x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"

    if imerie == 0:
      idxm = hmul("h174000","h174000","hp02f")
      idxm =hmul("hp02f","h170000",'hmeri0f')
      h = 'hmeri0f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 1:
      idxm = hmul("h174500","h174500","hp12f")
      idxm =hmul("hp12f","h170000",'hmeri1f')
      h = 'hmeri1f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 2:
      idxm = hmul("h175000","h175000","hp22f")
      idxm =hmul("hp22f","h170000",'hmeri2f')
      h = 'hmeri2f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 3:
      h = 'h178000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 23:
      h = 'h179000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  else:
    return

  #endif ipola==-1 and ibril==-1 and yTit=="!"

  if getecho(): print("Histogram:",h)
  wave_title('default')

  if WclipE == 'yes':
    dE = (Wfhig - Wflow) /max(1.,Wnfrq-1)
    ymin, ymax = Ax.get_ylim()
    if not LogY:
      if ymin > 0.:
        ymin = 0.
        ymax = ymax * 1.05
      elif ymax < 0.:
        ymax = 0.
        ymin = ymin * 1.05
      #endif not LogY
      zoom(max(ZoomXmin,Wflow-dE/2.),min(ZoomXmax,Wfhig+dE/2.),ymin,ymax)
  #endif

  showplot()

  lw = window_get_title()
  if lw != 'Eph Select': Lastwin = lw

  #TitFontSize = titfontsize

#enddef hcfluxden()

def esel(sel=-1.):

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  #reakpoint()
  if Wispe == 0: return

  if GetIndexH1('h148000') == -1:
    if sel > 0:
      try: Wiesel = n3700.query("iene=="+str(sel+1)).max()
      except: Wiesel = n3700.iene.max()/2+1
      if Wiesel > n3700.iene.max(): Wiesel = 1
    else: Wiesel = 1
    return
  #endif

  Vfd = h1copv('h148000','e:fd')
  #nwener =  nget('n3601')
  #Wener = list(nwener.ener)
  Wener = list(Vfd.e)
  Wfd = list(Vfd.fd)

  if sel > 0.:
    dmin = 1.e30
    for i in range(len(Wener)):
      d = abs(Wener[i]-sel)
      if d < dmin:
        Wiesel = i + 1
        Wesel = Wener[i]
        dmin = d
      #endif fd[i] > smax:
  else:
    smax = 0.0
    for i in range(len(Wener)):
      if Wfd[i] > smax:
        Wiesel = i + 1
        Wesel = Wener[i]
        smax = Wfd[i]
      #endif fd[i] > smax:
  #endfor i in range(len(fd)):

  if smax ==  0.0:
    Wiesel = 1
    Wesel = Wener[0]
  #endif

#enddef esel():

def nspec(key='f', select='', plopt='surf', idh='Hspec'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


#enddef nspec(key='f', select='', plopt='surf', idh='Hspec')

def settextin(t=''):  TextIn.set(t)
def gettextin():  return TextIn.get()

def previousphotonenergy():

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  if Wiesel <= 1:
    Wiesel = len(Wener)
  else:
    Wiesel -= 1
  #endif
  Wesel = Wener[Wiesel-1]
#enddef

def nextphotonenergy():

  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  if Wiesel < len(Wener):
    Wiesel += 1
  else:
    Wiesel = 1
  #endif
  Wesel = Wener[Wiesel-1]
#enddef
#---------------------------------------------------------------

def hflux(key='f', plopt='2d', Tit='!', xTit='!', yTit='!', clipe='!'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  #titfontsize = TitFontSize
  #TitFontSize = 10

  if plopt == '2d': plopt = Mode2d
  if plopt == '!': plopt = 'h'

  if getecho():
    if type(clipe) == str:
      s = "hflux(key='" + key + "', plopt='" + plopt \
      + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit + ", clipe='" +  clipe + "')"
    else:
      s = "hflux(key='" + key + "', plopt='" + plopt \
      + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit + ", clipe=" +  str(clipe) + ")"
    #endif
    print(s)
  #endif getecho()

  if clipe == '!' and Wiefo >0:
    clipe = 'yes'
  else:
    clipe = 'no'

  plotopt(plopt)

  if Isame == 0:

    WclipE = 'no'

    if type(clipe) == str and clipe.lower() == 'yes' \
    or type(clipe) == int and clipe \
    or type(clipe) == bool and clipe : WclipE = 'yes'

    if WclipE == 'yes':
      dE = (Wfhig - Wflow) /max(1.,Wnfrq-1)
      ZoomXmin = max(ZoomXmin,Wflow+dE/2.)
      ZoomXmax = min(ZoomXmax,Wfhig-dE/2.)
    else:
      dE = (WfhigExp - WflowExp) /max(1.,WnfrqExp-1)
      ZoomXmin = max(ZoomXmin,WflowExp-dE/2.)
      ZoomXmax = min(ZoomXmax,WfhigExp+dE/2.)
    #endif

  #endif !Isame

  if getwin() != 'Eph Select': LastPlot = ['hflux',plopt,Tit,xTit,yTit]

  if not key: key = 'f'
  key = key.lower()

  if key in ['spec','fd','f']: key = 'flux'
  elif key in ['specf','fdf','ff']: key = 'fluxf'
  elif key in ['spece','fde','fe']: key = 'fluxe'
  elif key in ['specef','fdef','fef']: key = 'fluxef'

  if (key == "fluxe" or key == "fluxef" or key == "s23e" or
      key == "s0e" or key == "s1e" or key == "s2e" or key == "s3e" or
      key == "p0e" or key == "p1e" or key == "p2e" or key == "spe" or
      key == "m23e" or key == "m3e" or key == "p23e" or key == "p3e" or
      key == "m0e" or key == "m1e" or key == "m2e" or key == "sme" or
      key == "s0ef" or key == "s1ef" or key == "s2ef" or key == "s3ef" or
      key == "p0ef" or key == "p1ef" or key == "p2ef" or key == "spef" or
      key == "m23ef" or key == "m3ef" or key == "p23ef" or key == "p3ef" or
      key == "m0ef" or key == "m1ef" or key == "m2ef" or key == "smef"
     ) and Wiefo == 0:
    print("*** Nothing to plot, since IEFOLD was zero for this WAVE run!");
    return
  #endif (key == "fe" or key == "fef" or

  if ( key == "fluxf" or key == "s23f" or
      key == "s0f" or key == "s1f" or key == "s2f" or key == "s3f" or
      key == "p0f" or key == "p1f" or key == "p2f" or key == "spf" or
      key == "m23f" or key == "m3f" or key == "p23f" or key == "p3f" or
      key == "m0f" or key == "m1f" or key == "m2f" or key == "smf" or
      key == "fdef" or
      key == "s0ef" or key == "s1ef" or key == "s2ef" or key == "s3ef" or
      key == "p0ef" or key == "p1ef" or key == "p2ef" or key == "spef" or
      key == "m23ef" or key == "m3ef" or key == "p23ef" or key == "p3ef" or
      key == "m0ef" or key == "m1ef" or key == "m2ef" or key == "smef"
     ) and Wifol == 0:
    print("*** Nothing to plot, since IFOLD was zero for this WAVE run!")
    return
  #endif ( key == "fluxf"

  #/////////////////////////////////////////////////////
  imeri=-1
  if key=="m0": imeri=0
  elif key=="m1":imeri=1
  elif key=="m2":imeri=2
  elif key=="m3":imeri=3
  elif key=="m23": imeri=23

  kpola=0
  if key=="p0": kpola=54000
  elif key=="p1": kpola=54500
  elif key=="p2": kpola=55000
  elif key=="p3": kpola=56000
  elif key=="p23": kpola=57000

  ipola=-1
  if key=="p0": ipola=0
  elif key=="p1": ipola=1
  elif key=="p2": ipola=2
  elif key=="p3": ipola=3
  elif key=="p23": ipola=23

  istok=-1
  if key=="s0": istok=0
  elif key=="s1": istok=1
  elif key=="s2": istok=2
  elif key=="s3": istok=3
  elif key=="s23": istok = 23

  #/////////////////////////////////////////////////////
  imerie=-1
  if key=="m0e": imerie=0
  elif key=="m1e": imerie=1
  elif key=="m2e": imerie=2
  elif key=="m3e": imerie=3
  elif key=="m23e": imerie=23

  kpolae=0
  if key=="p0e": kpolae=74000
  elif key=="p1e": kpolae=74500
  elif key=="p2e": kpolae=75000
  elif key=="p3e": kpolae=76000
  elif key=="p23e": kpolae=77000

  ipolae=-1
  if key=="p0e": ipolae=0
  elif key=="p1e": ipolae=1
  elif key=="p2e": ipolae=2
  elif key=="p3e": ipolae=3
  elif key=="p23e": ipolae=23

  istoke=-2
  if key=="s0e": istoke=0
  elif key=="fluxe": istoke=-1
  elif key=="s1e": istoke=1
  elif key=="s2e": istoke=2
  elif key=="s3e": istoke=3
  elif key=="s23e": istoke = 23

  #/////////////////////////////////////////////////////
  imerief=-1
  if key=="m0ef": imerief=0
  elif key=="m1ef": imerief=1
  elif key=="m2ef": imerief=2
  elif key=="m3ef": imerief=3
  elif key=="m23ef": imerief=23

  kpolaef=0
  if key=="p0ef": kpolaef=84000
  elif key=="p1ef": kpolaef=84500
  elif key=="p2ef": kpolaef=85000
  elif key=="p3ef": kpolaef=86000
  elif key=="p23ef": kpolaef=87000

  ipolaef=-1
  if key=="p0ef": ipolaef=0
  elif key=="p1ef": ipolaef=1
  elif key=="p2ef": ipolaef=2
  elif key=="p3ef": ipolaef=3
  elif key=="p23ef": ipolaef=23

  istokef=-2
  if key=="s0ef": istokef=0
  elif key=="fluxef": istokef=-1
  elif key=="s1ef": istokef=1
  elif key=="s2ef": istokef=2
  elif key=="s3ef": istokef=3
  elif key=="s23ef": istokef = 23

  #/////////////////////////////////////////////////////
  imerif=-1
  if key=="m0f": imerif=0
  elif key=="m1f": imerif=1
  elif key=="m2f": imerif=2
  elif key=="m3f": imerif=3
  elif key=="m23f": imerif=23

  kpolaf=0
  if key=="p0f": kpolaf=64000
  elif key=="p1f": kpolaf=64500
  elif key=="p2f": kpolaf=65000
  elif key=="p3f": kpolaf=66000
  elif key=="p23f": kpolaf=67000

  ipolaf=-1
  if key=="p0f": ipolaf=0
  elif key=="p1f": ipolaf=1
  elif key=="p2f": ipolaf=2
  elif key=="p3f": ipolaf=3
  elif key=="p23f": ipolaf=23

  istokf=-1
  if key=="s0f": istokf=0
  elif key=="s1f": istokf=1
  elif key=="s2f": istokf=2
  elif key=="s3f": istokf=3
  elif key=="s23f": istokf = 23

  if Wispe == 0:
    print("\n*** No spectral data available for this run, (ISPEC=0)")
    return

  ipin = Wipin
  pinx = Wpinx
  piny = Wpiny * 1000.
  pinz = Wpinz * 1000.
  pinw = Wpinw * 1000.
  pinh = Wpinh * 1000.
  pinr = Wpinr * 1000.

  if Wpinr: pina = 3.141592653590 * Wpinr**2
  else: pina = Wpinw * Wpinh

  x = Wselx; y = Wsely*1000.; z = Wselz*1000.
  bw = Wbw * 100.
  ipin = Wipin

  bw = Wbw * 100.
  icbrill = int(Wicbr)

  if xTit == '!': xTit="photon energy [eV]"

  if ipola==-1 and yTit=="!":
    tit = '\nFlux'
    if Kcurr == 0:
      yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW'
  #endif ipola==-1 and and yTit=="!"

  x = Wselx; y = Wsely*1000.; z=Wselz*1000.

  if Tit == '!':
    if Wcir:
      Titp = "\nR={:.3g}mm), x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
    else:
      Titp = "\nW={:.3g}mm, H={:.3g}mm, x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
  #endif Tit == '!'

  if key == "flux":

    if Tit== "!":
      Tit = "Flux"
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    #endif

    h='h48000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif key == "fluxf":
    if Tit== "!":
      Tit = "Flux with emit."
      Tit += Titp
    h='h49000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istok == 23:
    if Tit== "!":
      Tit = "Flux of Sqrt(S2**2+S3**2)"
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    idx23 = hmul('h57000','h50000','hs23')
    h = 'hs23'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istok >= 0:
    if Tit== "!":
      Tit = "Flux of S{:,d}".format(istok)
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    h = 'h5{:,d}000'.format(istok)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokf == 23:
    if Tit== "!":
      Tit = "Flux of Sqrt(S2**2+S3**2) with emit."
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    idx23 = hmul('h67000','h60000','hs23f')
    h = 'hs23f'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokf >= 0:
    if Tit== "!":
      Tit = "Flux of S{:,d} with emit.".format(istokf)
      if Wibun: Tit += " (multi-particle beam)"
      Tit += Titp
    h = 'h6{:,d}000'.format(istokf)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istoke == -1:
    if Tit== "!":
      Tit = "Flux with e-spread"
      if Wibun: Tit += " (multi-particle beam)"
      Tit += Titp
    h = 'h70000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istoke == 23:
    if Tit== "!":
      Tit = "Flux of Sqrt(S2**2+S3**2) with e-spread"
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    idx23 = hmul('h77000','h70000','hs23e')
    h = 'hs23e'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istoke >= 0:
    if Tit== "!":
      Tit = "Flux of S{:,d} with e-spread".format(istoke)
      if Wibun: Tit += " (multi-particle beam)"
      Tit += Titp
    h = 'h7{:,d}000'.format(istoke)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokef == 23:
    if Tit== "!":
      Tit = "Flux of Sqrt(S2**2+S3**2) with emit. and e-spread"
      if Wibun: Tit += " (multi-particle beam) "
      Tit += Titp
    idx23 = hmul('h87000','h80000','hs23ef')
    h = 'hs23ef'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokef >= 0:
    if Tit== "!":
      Tit = "Flux of S{:,d} with emit. and e-spread".format(istokef)
      if Wibun: Tit += " (multi-particle beam)"
      Tit += Titp
    h = 'h8{:,d}000'.format(istokef)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif istokef == -1:
    if Tit== "!":
      Tit = "Flux with emit. and e-spread"
      Tit += Titp
      if Wibun: Tit += " (multi-particle beam)"
    h='h80000'
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipolae >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with e-spread".format(ipolae)
      Tit += Titp
      if Wibun: Tit += " (multi-particle beam)"
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolae)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipolaef >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with emit. and e-spread".format(ipolaef)
      if Wibun: Tit += "\n(multi-particle beam)"
      Tit += Titp
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolaef)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipolaf >= 0:
    if Tit== "!":
      Tit = "Polarization P{:,d} with emit.\n".format(ipolaf)
      if Wibun: Tit += "(multi-particle beam)"
      Tit += Titp
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpolaf)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif ipola >= 0:
    if Tit== "!":
      Tit = "Pola. P{:,d}".format(ipola)
      if Wcir:
        Titp = "for pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
      else:
        Titp = "for pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
      if Wibun: print("*** This plot is not available for bunch mode of WAVE ***"); return
      Tit += Titp
    if yTit== "!": yTit = 'Degree of polarization'
    h = 'h' + str(kpola)
    hplot1d(h,plopt,Tit,xTit,yTit)

  elif imeri >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d}".format(imeri,imeri)
      if Wibun: print("*** This plot is not available for bunch mode of WAVE ***"); return
      Tit += Titp

    if imeri == 0:
      idxm = hmul("h54000","h54000","hp02")
      idxm =hmul("hp02","h50000",'hmeri0')
      h = 'hmeri0'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 1:
      idxm = hmul("h54500","h54500","hp12")
      idxm =hmul("hp12","h50000",'hmeri1')
      h = 'hmeri1'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 2:
      idxm = hmul("h55000","h55000","hp22")
      idxm =hmul("hp22","h50000",'hmeri2')
      h = 'hmeri2'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 3:
      h = 'h58000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imeri == 23:
      h = 'h59000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerif >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerif,imerif) + " with emit.\n"
      if Wibun: Tit += "(multi-particle beam)"
      Tit += Titp

    if imerif == 0:
      idxm = hmul("h64000","h64000","hp02f")
      idxm =hmul("hp02f","h60000",'hmeri0f')
      h = 'hmeri0f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 1:
      idxm = hmul("h64500","h64500","hp12f")
      idxm =hmul("hp12f","h60000",'hmeri1f')
      h = 'hmeri1f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 2:
      idxm = hmul("h65000","h65000","hp22f")
      idxm =hmul("hp22f","h60000",'hmeri2f')
      h = 'hmeri2f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 3:
      h = 'h68000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerif == 23:
      h = 'h69000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerief >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerief,imerief) + " with emit. and e-spread\n"
      if Wibun: Tit += "(multi-particle beam)"
      Tit += Titp

    if imerief == 0:
      idxm = hmul("h84000","h84000","hp02ef")
      idxm =hmul("hp02ef","h80000",'hmeri0ef')
      h = 'hmeri0ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 1:
      idxm = hmul("h84500","h84500","hp12ef")
      idxm =hmul("hp12ef","h80000",'hmeri1ef')
      h = 'hmeri1ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 2:
      idxm = hmul("h85000","h85000","hp22ef")
      idxm =hmul("hp22ef","h80000",'hmeri2ef')
      h = 'hmeri2ef'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 3:
      h = 'h88000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerief == 23:
      h = 'h89000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  elif imerie >= 0:

    tit = Tit

    if Tit== "!":
      Tit = "Fig. of merit S0*P{:,d}*P{:,d} ".format(imerie,imerie) + " with e-spread x={:,.2f}m, y={:,.1f}mm, z={:,.1f}mm".format(x,y,z)
      if Wibun: Tit += " (multi-particle beam)"
      Tit += Titp

    if imerie == 0:
      idxm = hmul("h74000","h74000","hp02f")
      idxm =hmul("hp02f","h70000",'hmeri0f')
      h = 'hmeri0f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 1:
      idxm = hmul("h74500","h74500","hp12f")
      idxm =hmul("hp12f","h70000",'hmeri1f')
      h = 'hmeri1f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 2:
      idxm = hmul("h75000","h75000","hp22f")
      idxm =hmul("hp22f","h70000",'hmeri2f')
      h = 'hmeri2f'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 3:
      h = 'h78000'
      hplot1d(h,plopt,Tit,xTit,yTit)

    elif imerie == 23:
      h = 'h79000'
      hplot1d(h,plopt,Tit,xTit,yTit)

  else:
    print("*** Error in hflux: key '",key,"' not defined")
    return

  #endif ipola==-1 and and yTit=="!"

  if getecho(): print("Histogram:",h)
  wave_title('default')

  ymin, ymax = Ax.get_ylim()

  if ymin > 0.:
    ymin = 0.
    ymax = ymax * 1.05
  elif ymax < 0.:
    ymax = 0.
    ymin = ymin * 1.05
  #endif

  WclipE = clipe

  if clipe != 'default':
    if type(clipe) == str and clipe.lower() == 'yes' \
    or type(clipe) == int and clipe \
    or type(clipe) == bool and clipe :
      dE = (Wfhig - Wflow) /max(1.,Wnfrq-1)
      zoom(max(ZoomXmin,Wflow+dE/2.),min(ZoomXmax,Wfhig-dE/2.),ymin,ymax)
  elif WclipE:
      dE = (Wfhig - Wflow) /max(1.,Wnfrq-1)
      zoom(max(ZoomXmin,Wflow+dE/2.),min(ZoomXmax,Wfhig-dE/2.),ymin,ymax)
  else:
    showplot()
  #endif clipe != 'default'

  lw = window_get_title()
  if lw != 'Eph Select': Lastwin = lw

  #TitFontSize = titfontsize
#enddef hflux()

def create_hpin(overwrite=True):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  pinx = Wpinx
  piny = Wpiny * 1000.0
  pinz = Wpinz * 1000.0
  pinw = Wpinw * 1000.0
  pinh = Wpinh * 1000.0

  mpinz = int(Wmpiz)
  mpiny = int(Wmpiy)

  ipin = int(Wipin)

  if ipin == 0:
    zmin = 0.
  #endif ipin == 0:

  id1100 = GetIndexH2('h11000')
  dz = H2hh[5] * 1000.
  dy = H2hh[9] * 1000.
  nz = int(pinw/dz+0.5) + 1
  zmin = pinz - pinw/2. - dz/2.
  zmax = pinz + pinw/2. + dz/2.
  ny = int(pinh/dy+0.5) + 1
  ymin = piny - pinh/2. - dy/2.
  ymax = piny + pinh/2. + dy/2.
  hret = hbook2('Hpin', 'distribution in pinhole',
         nz,zmin,zmax,ny,ymin,ymax,overwrite)
  idh = GetIndexH2('Hpin')

#def create_hpin(overwrite=True):

def create_hspec(overwrite=True):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  hcopy1d('h148000','Hspec','spectrum',reset=1,overwrite=1)

#def create_hspec(overwrite=True):

def ndistpinh(key='f', select='', plopt='2d', idh='HpinH'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  #reakpoint()
  if getecho():
    s = "ndistpinh(key='" + key + "', select='" + str(select) + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)
  #endif

  if type(key) == int:
    print("*** Integer key is not allowed:\n Use previousphotonenergy(), nextphotonenergy(), or set w.Wiesel!")
    return
  #endif

  plotopt(plopt)

  if getwin() == 'Eph Select': setwin(m.Lastwin)

  ispow = 0

  pinx = Wpinx
  piny = Wpiny * 1000.0
  pinz = Wpinz * 1000.0
  pinw = Wpinw * 1000.0
  pinh = Wpinh * 1000.0

  bw = Wbw * 100.

  mpinz = int(Wmpiz)
  mpiny = int(Wmpiy)
  icbrill = int(Wicbr)

  ipin = int(Wipin)

  if ipin == 0:
    ymin = 0.
  #endif ipin == 0:

  if type (idh) == int:
    his = H1[idh]
  elif type(idh) == Tdf:
    his = idh
  else:
    if type (idh) == str:
      idh = GetIndexH1(idh)
    #endif type (idh) == str:
    if idh == -1:
      id999 = GetIndexH1('h10999')
      dz = H1hh[5] * 1000.
      nz = int(pinw/dz+0.5) + 1
      zmin = pinz - pinw/2. - dz/2.
      zmax = pinz + pinw/2. + dz/2.
      hret = hbook1('HpinH', 'hori. cut of dist. in pinh.', nz,zmin,zmax)
      idh = GetIndexH1('HpinH')
    #endif idh == -1
    his = H1[idh]
  #endif

  key = key.upper()
  ztit=''

  idx37 = GetIndexN('n3700')
  n37 = Ntup[idx37]
  ymin = n37.y.min()
  ymax = n37.y.max()
  phtot = ymax - ymin
  ny = int(n37.iy.max())
  nz = int(n37.iz.max())

  selold = select

  if ny > 1:
    dy = phtot / (ny-1)
    iycut = np.mod(icbrill,ny)
    ycut = ymin + dy*(iycut-1)
    selcut = 'abs(y - ' + str(ycut) + ")"' < ' + str(dy/2.) + " and "
  else:
    dy = 0.0
    ycut = ymin
    selcut = ''
  #endif

  if key == 'F' or key == 'FD':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    #n37=n37.query(select)
    select = selcut + select
    istat = nproj1(idx37,'z','spec',select,1000.,1.e-6,0,'HpinH')
    tit = 'Hori. cut of flux-dens. dist.'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif
  elif key == 'FF' or key == 'FDF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n37=n37.query(selcut + select)
    select = selcut + select
    istat = nproj1(n37,'z','spec','',1000.,1.e-6,0,'HpinH')
    tit = 'Hori. cut of flux-dens. dist.\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif

  elif key == 'AYRF' or key == 'EYRF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','re_y',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Ay_Real with emit..'
    ztit = 'Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iene == ' + str(select)
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','im_y',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Ay_Imag with emit.'
    ztit = 'Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','re_z',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Az_Real with emit.'
    ztit = 'Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','im_z',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Az_Imag with emit.'
    ztit = 'Vs/m'

  elif key == 'AYR' or key == 'EYR':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','re_y',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Ay_Real'
    ztit = 'Vs/m'

  elif key == 'AYI' or key == 'EYI':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iene == ' + str(select)
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','im_y',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Ay_Imag'
    ztit = 'Vs/m'

  elif key == 'AZR' or key == 'EZR':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','re_z',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Az_Real'
    ztit = 'Vs/m'

  elif key == 'AZI' or key == 'EZI':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','im_z',select,1000.,1.,0,'HpinH')
    tit = 'Hori. cut of Az_Imag'
    ztit = 'Vs/m'

  elif key == 'APH':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = ' iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    select = selcut + select
    istat = nproj1(idx37,'z','phi0',select,1000.,1.,0,'HpinH')
    tit = 'Phase Advance'

#{Polarization
  elif key == 'P0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinH')
    tit = 'Polarization\nwith emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s1/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P1 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s2/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P2 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s3/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P3 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinH')
    tit = 'Polarization with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s1/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P1 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s2/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P2 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s3/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P3 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinH')
    tit = 'Polarization with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s1/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P1 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s2/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P2 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s3/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P3 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinH')
    tit = 'Polarization'
    ztit = 'Degree of polarizaton'

  elif key == 'P1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s1/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P1'
    ztit = 'Degree of polarizaton'

  elif key == 'P2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s2/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P2'
    ztit = 'Degree of polarizaton'

  elif key == 'P3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s3/s0','',1000.,1.,0,'HpinH')
    tit = 'Polarization P3'
    ztit = 'Degree of polarizaton'

#}Polarization

#{Stokes
  elif key == 'S0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    #reakpoint()
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s0','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S0'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s1','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S1'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s2','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s3','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S3'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s0','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S0\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s1','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S1\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s2','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s3','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S3\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s0','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S0 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s1','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S1 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s2','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s3','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S3 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s0','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S0\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s1','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S1\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s2','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s3','',1000.,1.e-6,0,'HpinH')
    tit = 'Density distribution of S3\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Stokes

#{Merit
  elif key == 'M0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P1**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P2**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'z','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P3**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P1**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P2**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'z','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P3**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P1**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P2**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'z','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P3**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P1**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit S0*P2**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'z','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinH')
    tit = 'Figure of merit of S0*P3**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Merit
#{Power
  elif key == 'POW':
    #reakpoint()
    idx2000 = GetIndexN('n2000')
    n2000 = Ntup[idx2000]

    #reakpoint()
    selcut = 'abs(y - ' + str(ycut) + ")"' < ' + str(dy/2.)

    if len(select):
      n2000=n2000.query(selcut + " and " + select)
    elif selcut:
      n2000=n2000.query(selcut)
    #endif

    istat = nproj1(n2000,'z','power','',1000.,1.e-6,0,'HpinH')

    tit = 'Total power density'
    ztit = 'power density [Watt/mm$^{2}$]'

    ispow = 1

  elif key == 'POWF':

    idx2000 = GetIndexN('n2000')
    n2000 = Ntup[idx2000]

    selcut = 'abs(y - ' + str(ycut) + ")"' < ' + str(dy/2.)

    if len(select):
      n2000=n2000.query(selcut + " and " + select)
    elif selcut:
      n2000=n2000.query(selcut)
    #endif

    istat = nproj1(n2000,'z','powf','',1000.,1.e-6,0,'HpinH')
    tit = 'Total power density with emittance'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1

  elif key == 'SPECPOW':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    #endif
    idx1999 = GetIndexN('n1999')
    if idx1999 < 0:
      print("\nNothing to plot (ISPECINT=0 in wave.in) ")
      return
    #endif
    n1999 = Ntup[idx1999]

    selcut = 'abs(y - ' + str(ycut) + ")"' < ' + str(dy/2.)

    if len(select):
      n1999=n1999.query(selcut + " and " + select)
    elif selcut:
      n1999=n1999.query(selcut)
    #endif

    istat = nproj1(n1999,'z','power','',1000.,1.e-6,0,'HpinH')
    tit = 'Power density within spec. range'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1
  elif key == 'SPECPOWF':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    #endif
    idx1990 = GetIndexN('n1990')
    if idx1990 < 0:
      print("\nNothing to plot (ISPECINT=0 in wave.in) ")
      return
    #endif
    n1990 = Ntup[idx1990]

    selcut = 'abs(y - ' + str(ycut) + ")"' < ' + str(dy/2.)

    if len(select):
      n1990=n1990.query(selcut + " and " + select)
    elif selcut:
      n1990=n1990.query(selcut)
    #endif

    istat = nproj1(n1990,'z','powf','',1000.,1.e-6,0,'HpinH')
    tit = 'Power density within spec. range, with emit.'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1
#}Power

  else:

    print('*** Error in ndistpinh: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  xtit = 'z [mm]'
  ytit = 'y [mm]'

  if selold == '':
    ypos = '\ny =' + '{:.3g}'.format(ycut) + 'mm'
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos + ypos
  else:
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos
    if type(selold) == str:
      tit = tit +"\n" + selold
    #endif
  #endif

  if not ispow: ephxpos += epho

  hplot1d('HpinH',plopt,tit,xtit,ztit)

  wave_title('default')

  ax = plt.gca()

  #props = dict(boxstyle='round', facecolor='white', alpha=1.)
  props = dict(facecolor='white', alpha=0.9)

  ax.text(0.75,0.95,ephxpos,transform=ax.transAxes,
          verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  LastPlot = ['ndistpinh',key,select,plopt,idh]

  showplot()

  Lastwin = window_get_title()

#enddef ndistpinh()
def ndistpinv(key='f', select='', plopt='2d', idh='HpinV'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  #reakpoint()
  if getecho():
    s = "ndistpinv(key='" + key + "', select='" + str(select) + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)

  ispow = 0
  plotopt(plopt)

  if getwin() == 'Eph Select': setwin(m.Lastwin)

  pinx = Wpinx
  piny = Wpiny * 1000.0
  pinz = Wpinz * 1000.0
  pinw = Wpinw * 1000.0
  pinh = Wpinh * 1000.0

  bw = Wbw * 100.

  mpinz = int(Wmpiz)
  mpiny = int(Wmpiy)
  icbrill = int(Wicbr)

  ipin = int(Wipin)

  if ipin == 0:
    return
  #endif ipin == 0:

  if type (idh) == int:
    his = H1[idh]
  elif type(idh) == Tdf:
    his = idh
  else:
    if type (idh) == str:
      idh = GetIndexH1(idh)
    #endif type (idh) == str:
    if idh == -1:
      id998 = GetIndexH1('h10998')
      dy = H1hh[5] * 1000.
      ny = int(pinh/dy+0.5) + 1
      ymin = piny - pinh/2. - dy/2.
      ymax = piny + pinh/2. + dy/2.
      hret = hbook1('HpinV', 'vert. cut of dist. in pinh.', ny,ymin,ymax)
      idh = GetIndexH1('HpinV')
    #endif idh == -1
    his = H1[idh]
  #endif

  key = key.upper()
  ztit=''
  selold = select

  idx37 = GetIndexN('n3700')
  n37 = Ntup[idx37]
  zmin = n37.z.min()
  zmax = n37.z.max()
  pwtot = zmax - zmin
  ny = int(n37.iy.max())
  nz = int(n37.iz.max())

  if nz > 1:
    dz = pwtot / (nz-1)
    izcut = np.mod(icbrill,nz)
    zcut = zmin + dz*(izcut-1)
    selcut = 'abs(z - ' + str(zcut) + ")"' < ' + str(dz/2.) + ' and '
  else:
    zcut = zmin
    dz = 1.e-10
    selcut = ''
  #endif

  #selcut = 'abs(z*1000. - ' + str(pinz) + ")"' < 1.e-10'

  if key == 'F' or key == 'FD':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    #n37=n37.query(select)
    select = selcut + select
    istat = nproj1(idx37,'y','spec',select,1000.,1.e-6,0,'HpinV')
    tit = 'Vert. cut of flux-dens. dist.'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'AYRF' or key == 'EYRF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','re_y',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Ay_Real'
    ztit='Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','re_z',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Az_Real'
    ztit='Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','im_y',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Ay_Imag'
    ztit='Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','im_z',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Az_Imag'
    ztit='Vs/m'

  elif key == 'AYR' or key == 'EYR':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','re_y',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Ay_Real'
    ztit='Vs/m'

  elif key == 'AZR' or key == 'EZR':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','re_z',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Az_Real'
    ztit='Vs/m'

  elif key == 'AYI' or key == 'EYI':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','im_y',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Ay_Imag'
    ztit='Vs/m'

  elif key == 'AZI' or key == 'EZI':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','im_z',select,1000.,1.0,0,'HpinV')
    tit = 'Vert. cut of Az_Imag'
    ztit='Vs/m'

  elif key == 'APH':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    select = selcut + select
    istat = nproj1(idx37,'y','phi0',select,1000.,1.0,0,'HpinV')
    tit = 'Phase Advance'

  elif key == 'FF' or key == 'FDF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n37=n37.query(selcut + select)
    istat = nproj1(n37,'y','spec','',1000.,1.e-6,0,'HpinV')
    tit = 'Vert. cut of flux-dens. dist.\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

#{Polarization
  elif key == 'P0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinV')
    tit = 'Polarization\nwith emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s1/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P1 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s2/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P2 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s3/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P3 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinV')
    tit = 'Polarization with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s1/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P1 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s2/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P2 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s3/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P3 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinV')
    tit = 'Polarization with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s1/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P1 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s2/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P2 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s3/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P3 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1.,0,'HpinV')
    tit = 'Polarization'
    ztit = 'Degree of polarizaton'

  elif key == 'P1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s1/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P1'
    ztit = 'Degree of polarizaton'

  elif key == 'P2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s2/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P2'
    ztit = 'Degree of polarizaton'

  elif key == 'P3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s3/s0','',1000.,1.,0,'HpinV')
    tit = 'Polarization P3'
    ztit = 'Degree of polarizaton'

#}Polarization

#{Stokes
  elif key == 'S0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s0','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S0'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s1','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S1'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s2','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s3','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S3'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s0','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S0\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s1','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S1\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s2','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s3','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S3\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s0','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S0 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s1','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S1 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s2','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s3','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S3 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s0','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S0\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s1','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S1\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s2','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s3','',1000.,1.e-6,0,'HpinV')
    tit = 'Density distribution of S3\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Stokes

#{Merit
  elif key == 'M0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P1**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P2**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(selcut + select)
    istat = nproj1(n4700,'y','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P3**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P1**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P2**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(selcut + select)
    istat = nproj1(n4701,'y','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P3**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P1**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P2**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(selcut + select)
    istat = nproj1(n4702,'y','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P3**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s0*(s1/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P1**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s0*(s2/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit S0*P2**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(selcut + select)
    istat = nproj1(n4703,'y','s0*(s3/s0)**2','',1000.,1.e-6,0,'HpinV')
    tit = 'Figure of merit of S0*P3**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Merit

#{Power
  elif key == 'POW':
    #reakpoint()
    idx2000 = GetIndexN('n2000')
    n2000 = Ntup[idx2000]

    selcut = 'abs(z - ' + str(zcut) + ")"' < ' + str(dz/2.)

    if select: n2000=n2000.query(selcut + " and " +select)
    elif selcut: n2000=n2000.query(selcut)

    istat = nproj1(n2000,'y','power','',1000.,1.e-6,0,'HpinV')
    tit = 'Total power density'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1

  elif key == 'POWF':
    idx2000 = GetIndexN('n2000')
    selcut = 'abs(z - ' + str(zcut) + ")"' < ' + str(dz/2.)
    n2000 = Ntup[idx2000]
    if select: n2000=n2000.query(selcut + " and " +select)
    elif selcut: n2000=n2000.query(selcut)
    istat = nproj1(n2000,'y','powf','',1000.,1.e-6,0,'HpinV')
    tit = 'Total power density with emittance'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1
  elif key == 'SPECPOW':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    idx1999 = GetIndexN('n1999')
    if idx1999 < 0:
      print("\nNothing to plot (ISPECINT=0 in wave.in) ")
      return
    #endif
    n1999 = Ntup[idx1999]
    selcut = 'abs(z - ' + str(zcut) + ")"' < ' + str(dz/2.)
    if select: n1999=n1999.query(selcut + " and " +select)
    elif selcut: n1999=n1999.query(selcut)
    istat = nproj1(n1999,'y','power','',1000.,1.e-6,0,'HpinV')
    tit = 'Power density within spec. range'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1
  elif key == 'SPECPOWF':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    #endif
    idx1990 = GetIndexN('n1990')
    if idx1990 < 0:
      print("\nNothing to plot (ISPECINT=0 or IFOLD=0 in wave.in) ")
      return
    #endif
    n1990 = Ntup[idx1990]
    selcut = 'abs(z - ' + str(zcut) + ")"' < ' + str(dz/2.)
    if select: n1990=n1990.query(selcut + " and " +select)
    elif selcut: n1990=n1990.query(selcut)
    istat = nproj1(n1990,'y','powf','',1000.,1.e-6,0,'HpinV')
    tit = 'Power density within spec. range, with emit.'
    ztit = 'power density [Watt/mm$^{2}$]'
    ispow = 1
#}Power

  else:

    print('*** Error in ndistpinv: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  xtit = 'z [mm]'
  ytit = 'y [mm]'

  if selold == '':
    zpos = '\nz =' + '{:.3g}'.format(zcut) + 'mm'
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos + zpos
  else:
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos
    if type(selold) == str:
      tit = tit +"\n" + selold
    #endif

  if not ispow: ephxpos += epho

  hplot1d('HpinV',plopt,tit,ytit,ztit)

  wave_title('default')

  ax = plt.gca()

  #props = dict(boxstyle='round', facecolor='white', alpha=1.)
  props = dict(facecolor='white', alpha=0.9)

  ax.text(0.75,0.95,ephxpos,transform=ax.transAxes,
          verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  LastPlot = ['ndistpinv',key,select,plopt]

  showplot()

  Lastwin = window_get_title()

#enddef ndistpinv()
def ndistphaseh(key='f', select='', plopt='2d', idh='HpinPhH'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if getecho():
    s = "ndistphaseh(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)
  #endif

  if not nexist("n6000"):
    print("*** Non-existing Ntuple n6000 ***")
    return
  #endif

  n6000 = nget("n6000")

  #reakpoint()

  pinx = n6000.x.mean()
  piny = n6000.y.mean()
  pinz = n6000.z.mean()

  if abs(pinz) < 1.0e-10: pinz=0.0
  if abs(piny) < 1.0e-10: piny=0.0

  plotopt(plopt)

  if getwin() == 'Eph Select': setwin(m.Lastwin)

  bw = Wbw * 100.
  ipin = int(Wipin)

  key = key.upper()

  if type (idh) == int:
    his = H1[idh]
  elif type(idh) == Tdf:
    his = idh
  else:

    if type (idh) == str:
      idh = GetIndexH1(idh)
    #endif type (idh) == str:

    if idh == -1:
      nz = int(n6000.iz.max()+0.5)
      zmin = n6000.z.min()*1000.
      zmax = n6000.z.max()*1000.
      if nz > 1: dz = (zmax-zmin)/(nz-1)
      else: dz = (zmax-zmin)
      hret = hbook1('HpinPhH', 'hozi. cut in plane', nz,zmin-dz/2.,zmax+dz/2.)
      idh = GetIndexH1('HpinPhH')
    #endif idh == -1

    his = H1[idh]
  #endif

  ztit=''
  selold = select
  selcut = 'abs(y*1000. - ' + str(piny) + ")"' < 1.e-10 and '

  if key == 'F' or key == 'FD':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    print(select)
    istat = nproj1(n6000,'z','spec',selcut + select,1000.,1.e-6,0,'HpinPhH')
    tit = 'Hori. cut of flux-dens. dist.'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif

  elif key == 'APH':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','phi0',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Phase Advance'
    ztit=''

  elif key == 'AYR' or key == 'EYR':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','re_y',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Ay_Real'
    ztit='Vs/m'

  elif key == 'AZR' or key == 'EZR':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','re_z',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Az_Real'
    ztit='Vs/m'

  elif key == 'AYI' or key == 'EYI':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','im_y',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Ay_Imag'
    ztit='Vs/m'

  elif key == 'AZI' or key == 'EZI':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','im_z',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Az_Imag'
    ztit='Vs/m'

  elif key == 'AYRF' or key == 'EYRF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','ref_y',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Ay_Real with emit.'
    ztit='Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','ref_z',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Az_Real with emit.'
    ztit='Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','imf_y',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Ay_Imag with emit.'
    ztit='Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'z','imf_z',selcut + select,1000.,1.0,0,'HpinPhH')
    tit = 'Hori. cut of Az_Imag with emit.'
    ztit='Vs/m'

  elif key == 'FF' or key == 'FDF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1("n6000",'z','specf',selcut + select,1000.,1.e-6,0,'HpinPhH')
    tit = 'Hori. cut of flux-dens. dist.\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif

  else:

    print('*** Error in ndistphaseh: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  ytit = 'z [mm]'

  if selold == '':
    ypos = '\ny =' + '{:.3g}'.format(piny) + 'mm'
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos + ypos
  else:
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos
    tit = tit +"\n" + select
  #endif

  ephxpos += epho

  hplot1d('HpinPhH',plopt,tit,ytit,ztit)

  wave_title('default')

  ax = plt.gca()

  #props = dict(boxstyle='round', facecolor='white', alpha=1.)
  props = dict(facecolor='white', alpha=0.9)

  ax.text(0.75,0.95,ephxpos,transform=ax.transAxes,
          verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  LastPlot = ['ndistphaseh',key,selcut + select,plopt]

  showplot()

  Lastwin = window_get_title()

#enddef ndistphaseh()
def ndistphasev(key='f', select='', plopt='2d', idh='HpinPhV'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if getecho():
    s = "ndistphasev(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)
  #endif

  if not nexist("n6000"):
    print("*** Non-existing Ntuple n6000 ***")
    return
  #endif

  n6000 = nget("n6000")

  pinx = n6000.x.mean()
  piny = n6000.y.mean()
  pinz = n6000.z.mean()

  if abs(pinz) < 1.0e-10: pinz=0.0
  if abs(piny) < 1.0e-10: piny=0.0

  plotopt(plopt)

  if getwin() == 'Eph Select': setwin(m.Lastwin)

  bw = Wbw * 100.
  ipin = int(Wipin)

  key = key.upper()

  if type (idh) == int:
    his = H1[idh]
  elif type(idh) == Tdf:
    his = idh
  else:

    if type (idh) == str:
      idh = GetIndexH1(idh)
    #endif type (idh) == str:

    if idh == -1:
      ny = int(n6000.iy.max()+0.5)
      ymin = n6000.y.min()*1000.
      ymax = n6000.y.max()*1000.
      if ny > 1: dy = (ymax-ymin)/(ny-1)
      else: dy = (ymax-ymin)
      hret = hbook1('HpinPhV', 'vert. cut in plane', ny,ymin-dy/2.,ymax+dy/2.)
      idh = GetIndexH1('HpinPhV')
    #endif idh == -1

    his = H1[idh]
  #endif

  ztit=''
  selold = select
  selcut = 'abs(z*1000. - ' + str(pinz) + ")"' < 1.e-10 and '

  if key == 'F' or key == 'FD':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','spec',selcut + select,1000.,1.e-6,0,'HpinPhV')
    tit = 'Vert. cut of flux-dens. dist.'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif

  elif key == 'APH':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','phi0',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Phase Advance'
    ztit=''

  elif key == 'AYR' or key == 'EYR':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','re_y',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Ay_Real'
    ztit='Vs/m'

  elif key == 'AZR' or key == 'EZR':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','re_z',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Az_Real'
    ztit='Vs/m'

  elif key == 'AYI' or key == 'EYI':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','im_y',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Ay_Imag'
    ztit='Vs/m'

  elif key == 'AZI' or key == 'EZI':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','im_z',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Az_Imag'
    ztit='Vs/m'

  elif key == 'AYRF' or key == 'EYRF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','ref_y',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Ay_Real with emit.'
    ztit='Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','ref_z',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Az_Real with emit.'
    ztit='Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','imf_y',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Ay_Imag with emit.'
    ztit='Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1(n6000,'y','imf_z',selcut + select,1000.,1.0,0,'HpinPhV')
    tit = 'Vert. cut of Az_Imag with emit.'
    ztit='Vs/m'

  elif key == 'FF' or key == 'FDF':
    if select == '':
      if Wesel <= 0: esel()
      select = ' ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj1("n6000",'y','specf',selcut + select,1000.,1.e-6,0,'HpinPhV')
    tit = 'Vert. cut of flux-dens. dist.\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif

  else:

    print('*** Error in ndistphasev: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  ytit = 'z [mm]'

  if selold == '':
    zpos = '\nz =' + '{:.3g}'.format(pinz) + 'mm'
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos + zpos
  else:
    xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
    epho = '\nE =' + '{:.5g}'.format(Wesel) + str("eV")
    ephxpos = xpos
    tit = tit +"\n" + select
  #endif

  ephxpos += epho

  hplot1d('HpinPhV',plopt,tit,ytit,ztit)

  wave_title('default')

  ax = plt.gca()

  #props = dict(boxstyle='round', facecolor='white', alpha=1.)
  props = dict(facecolor='white', alpha=0.9)

  ax.text(0.75,0.95,ephxpos,transform=ax.transAxes,
          verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  LastPlot = ['ndistphasev',key,selcut + select,plopt]

  showplot()

  Lastwin = window_get_title()

#enddef ndistphasev()

def ndistpin(key='f', select='', plopt='!', idh='Hpin',tbox=''):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  #rint("Breakpoint in ndistpin")
  #reakpoint()

  if getecho():
    s = "ndistpin(key='" + key + "', select='" + str(select) + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)

  if not Wipin:
    print("\nNothing to plot, no pinhole defined for this WAVE run \n")
    return
  #endif

  if type(key) == int:
    print("*** Integer key is not allowed:\n Use previousphotonenergy(), nextphotonenergy(), or set w.Wiesel!")
    return
  #endif

  plotopt(plopt)
  if getwin() == 'Eph Select': setwin(Lastwin)

  pinx = Wpinx
  piny = Wpiny * 1000.0
  pinz = Wpinz * 1000.0
  pinw = Wpinw * 1000.0
  pinh = Wpinh * 1000.0

  bw = Wbw * 100.

  mpinz = int(Wmpiz)
  mpiny = int(Wmpiy)
  icbrill = int(Wicbr)

  ipin = int(Wipin)

  if ipin == 0:
    zmin = 0.
  #endif ipin == 0:

  #reakpoint()
  if type (idh) == int:
    his = H2[idh]
  elif type(idh) == Tdf:
    his = idh
  else:
    if type (idh) == str:
      idh = GetIndexH2(idh)
    #endif type (idh) == str:
    if idh == -1:
      id1100 = GetIndexH2('h11000')
      dz = H2hh[5] * 1000.
      nz = int(pinw/dz+0.5) + 1
      zmin = pinz - pinw/2. - dz/2.
      zmax = pinz + pinw/2. + dz/2.
      if mpiny > 1:
          dy = H2hh[9] * 1000.
          ny = int(pinh/dy+0.5) + 1
          ymin = piny - pinh/2. - dy/2.
          ymax = piny + pinh/2. + dy/2.
      else:
          ny = 1
          ymin = piny - pinh/2.
          ymax = piny + pinh/2.
      #endif
      hret = hbook2('Hpin', 'distribution in pinhole',
             nz,zmin,zmax,ny,ymin,ymax)
      idh = GetIndexH2('Hpin')
    #endif idh == -1
    his = H2[idh]
  #endif

  key = key.upper()

  if key == 'F' or key == 'FD':
    idx37 = GetIndexN('n3700')
    n37 = Ntup[idx37]
    #print("Type select:",type(select),select)
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 1
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif
    #else:
    #  select = 'iene == 1'
    #endif select != ''
    #n37=n37.query(select)

    istat = nproj2(idx37,'z:y','spec',select,1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Flux-density distribution'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
  elif key == 'FF' or key == 'FDF':
    idx37 = GetIndexN('n3701')
    n37 = Ntup[idx37]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n37=n37.query(select)
    istat = nproj2(n37,'z:y','spec','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Flux-density distribution\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'AZR' or key == 'EZR':
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    istat = nproj2("n3700",'z:y','re_z',select,1000.,1000.,1.0,0,0,'Hpin')
    tit = 'Field ampl. Az_Real'
    ztit='Vs/m'

  elif key == 'AZI' or key == 'EZI':
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    istat = nproj2("n3700",'z:y','im_z',select,1000.,1000.,1.0,0,0,'Hpin')
    tit = 'Field ampl. Az_Imag'
    ztit='Vs/m'

  elif key == 'AYR' or key == 'EYR':
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    istat = nproj2("n3700",'z:y','re_y',select,1000.,1000.,1.0,0,0,'Hpin')
    tit = 'Field ampl. Ay_Real'
    ztit='Vs/m'

  elif key == 'AYI' or key == 'EYI':
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    istat = nproj2("n3700",'z:y','im_y',select,1000.,1000.,1.0,0,0,'Hpin')
    tit = 'Field ampl. Ay_Imag'
    ztit='Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    if Wifol:
      if select == '':
        if Wesel <= 0: esel()
        select = 'iene == ' + str(Wiesel)
      elif type(select) == int:
        if select < 0: select = 0
        elif select > len(Wener): select = len(Wener)
        Wesel = Wener[select-1]
        Wiesel = select
        select = 'iene == ' + str(select)
      #endif select != ''
      istat = nproj2("n3701",'z:y','re_z',select,1000.,1000.,1.0,0,0,'Hpin')
      tit = 'Field ampl. Az_Real with emit.'
      ztit='Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    if Wifol:
      if select == '':
        if Wesel <= 0: esel()
        select = 'iene == ' + str(Wiesel)
      elif type(select) == int:
        if select < 0: select = 0
        elif select > len(Wener): select = len(Wener)
        Wesel = Wener[select-1]
        Wiesel = select
        select = 'iene == ' + str(select)
      #endif select != ''
      istat = nproj2("n3701",'z:y','im_z',select,1000.,1000.,1.0,0,0,'Hpin')
      tit = 'Field ampl. Az_Imag with emit.'
      ztit='Vs/m'

  elif key == 'AYRF' or key == 'EYRF':
    if Wifol:
      if select == '':
        if Wesel <= 0: esel()
        select = 'iene == ' + str(Wiesel)
      elif type(select) == int:
        if select < 0: select = 0
        elif select > len(Wener): select = len(Wener)
        Wesel = Wener[select-1]
        Wiesel = select
        select = 'iene == ' + str(select)
      #endif select != ''
      istat = nproj2("n3701",'z:y','re_y',select,1000.,1000.,1.0,0,0,'Hpin')
      tit = 'Field ampl. Ay_Real with emit.'
      ztit='Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    if Wifol:
      if select == '':
        if Wesel <= 0: esel()
        select = 'iene == ' + str(Wiesel)
      elif type(select) == int:
        if select < 0: select = 0
        elif select > len(Wener): select = len(Wener)
        Wesel = Wener[select-1]
        Wiesel = select
        select = 'iene == ' + str(select)
      #endif select != ''
      istat = nproj2("n3701",'z:y','im_y',select,1000.,1000.,1.0,0,0,'Hpin')
      tit = 'Field ampl. Ay_Imag with emit.'
      ztit='Vs/m'

  elif key == 'APH':
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    istat = nproj2("n3700",'z:y','phi0',select,1000.,1000.,1.0,0,0,'Hpin')
    tit = 'Phase Advance'
    ztit=''

#{Polarization
  elif key == 'P0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization\nwith emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s1/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P1 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s2/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P2 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s3/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P3 with emittance and e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s1/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P1 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s2/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P2 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s3/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P3 with e-spread'
    ztit = 'Degree of polarizaton'

  elif key == 'P0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s1/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P1 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s2/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P2 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s3/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P3 with emittance'
    ztit = 'Degree of polarizaton'

  elif key == 'P0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)**0.5','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization'
    ztit = 'Degree of polarizaton'

  elif key == 'P1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s1/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P1'
    ztit = 'Degree of polarizaton'

  elif key == 'P2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s2/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P2'
    ztit = 'Degree of polarizaton'

  elif key == 'P3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s3/s0','',1000.,1000.,1.,0,0,'Hpin')
    tit = 'Polarization P3'
    ztit = 'Degree of polarizaton'

#}Polarization

#{Stokes
  elif key == 'S0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s0','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S0'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s1','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S1'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s3','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S3'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s0','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S0\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s1','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S1\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s3','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S3\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s0','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S0 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif Kcurr == 0

  elif key == 'S1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s1','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S1 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif
  elif key == 'S2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s3','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S3 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]

    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''

    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s0','',1000.,1000.,1.e-6,0,0,'Hpin')

    tit = 'Density distribution of S0\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s1','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S1\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'S3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s3','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density distribution of S3\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Stokes

#{Merit
  elif key == 'M0':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s0*(s1/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P1**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s0*(s2/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P2**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3':
    idx4700 = GetIndexN('n4700')
    n4700 = Ntup[idx4700]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4700=n4700.query(select)
    istat = nproj2(n4700,'z:y','s0*(s3/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P3**2'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s0*(s1/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P1**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s0*(s2/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P2**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3F':
    idx4701 = GetIndexN('n4701')
    n4701 = Ntup[idx4701]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4701=n4701.query(select)
    istat = nproj2(n4701,'z:y','s0*(s3/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P3**2\nwith emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s0*(s1/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P1**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s0*(s2/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P2**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3E':
    idx4702 = GetIndexN('n4702')
    n4702 = Ntup[idx4702]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4702=n4702.query(select)
    istat = nproj2(n4702,'z:y','s0*(s3/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P3**2 with e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M0EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s0*((s1/s0)**2+(s2/s0)**2+(s3/s0)**2)','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M1EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s0*(s1/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P1**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M2EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s0*(s2/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit S0*P2**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'

  elif key == 'M3EF':
    idx4703 = GetIndexN('n4703')
    n4703 = Ntup[idx4703]
    if select == '':
      if Wesel <= 0: esel()
      select = 'iene == ' + str(Wiesel)
    elif type(select) == int:
      if select < 0: select = 0
      elif select > len(Wener): select = len(Wener)
      Wesel = Wener[select-1]
      Wiesel = select
      select = 'iene == ' + str(select)
    #endif select != ''
    n4703=n4703.query(select)
    istat = nproj2(n4703,'z:y','s0*(s3/s0)**2','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Figure of merit of S0*P3**2\nwith emittance and e-spread'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
#}Merit

  else:

    print('*** Error in ndistpin: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  xtit = 'z [mm]'
  ytit = 'y [mm]'

  hplot2d('Hpin',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)

  wave_title('default')

  xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
  epho = 'E =' + '{:.5g}'.format(Wesel) + str("eV")
  ephxpos = xpos + "\n" + epho

  if Itrisurf != 1 and Isurf != 1 and Ihist != 1 and Icont3d != 1:

    #txyz(tit,xtit,ytit)

    ax = plt.gca()

    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white', alpha=0.9)

    ax.text(0.05,0.95,ephxpos,transform=ax.transAxes,
            verticalalignment='top', bbox=props, fontsize=Axislabelsize)

#    xztit = 1. + Colorbarpad / 3.
#    ax.text(xztit,0.6,ztit,transform=ax.transAxes,rotation='vertical',
#            fontsize=Axislabelsize)

  else:

    #az = plt.gca().zaxis.get_offset_text()
    #txyz(tit,xtit,ytit,ztit)

    ax = Ax
    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white')
    ax.text2D(0.1,0.85,ephxpos,transform=ax.transAxes, bbox=props,
              fontsize=Axislabelsize)

  #endif Isurf != 1 and Ihist != 1:

  LastPlot = ['ndistpin',key,select,plopt]

  #az = ax.zaxis.get_offset_text()
  showplot()

  Lastwin = window_get_title()

#enddef ndistpin()

def ndistphase(key='f', select='', plopt='3d', idh='HpinPh'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  #reakpoint()

  if getecho():
    s = "ndistphase(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)

  if not nexist("n6000"):
    print("*** Non-existing Ntuple n6000 ***")
    return
  #endif

  n6000 = nget("n6000")

  pinx = n6000.x.mean()
  piny = n6000.y.mean()
  pinz = n6000.z.mean()

  if abs(pinz) < 1.0e-10: pinz=0.0
  if abs(piny) < 1.0e-10: piny=0.0

  plotopt(plopt)
  if getwin() == 'Eph Select': setwin(Lastwin)

  bw = Wbw * 100.

  ipin = int(Wipin)

  if ipin == 0:
    zmin = 0.
  #endif ipin == 0:

  if type (idh) == int:
    his = H2[idh]
  elif type(idh) == Tdf:
    his = idh
  else:
    if type (idh) == str:
      idh = GetIndexH2(idh)
    #endif type (idh) == str:
    if idh == -1:
      ny = int(n6000.iy.max()+0.5)
      ymin = n6000.y.min()*1000.
      ymax = n6000.y.max()*1000.
      nz = int(n6000.iz.max()+0.5)
      zmin = n6000.z.min()*1000.
      zmax = n6000.z.max()*1000.
      if ny > 1: dy = (ymax-ymin)/(ny-1)
      else: dy = (ymax-ymin)
      if nz > 1: dz = (zmax-zmin)/(nz-1)
      else: dz = (zmax-zmin)
      hret = hbook2('HpinPh', 'distribution in pinhole',
                    nz,zmin-dz/2.,zmax+dz/2.,ny,ymin-dy/2.,ymax+dy/2.)
      idh = GetIndexH2('HpinPh')
    #endif idh == -1
    his = H2[idh]
  #endif

  key = key.upper()
  ztit=''

  if key == 'AYR' or key == 'EYR':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','re_y',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field amplitude Ay_Real'
    ztit = 'Vs/m'

  elif key == 'AZR' or key == 'EZR':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','re_z',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field amplitude Az_Real'
    ztit = 'Vs/m'

  elif key == 'AYI' or key == 'EYI':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','im_y',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field amplitude Ay_Imag'
    ztit = 'Vs/m'

  elif key == 'AZI' or key == 'EZI':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','im_z',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field amplitude Az_Imag'
    ztit = 'Vs/m'

  elif key == 'AYRF' or key == 'EYRF':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','ref_y',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field ampl. Ay_Real with. emit.'
    ztit = 'Vs/m'

  elif key == 'AZRF' or key == 'EZRF':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','ref_z',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field ampl. Az_Real with. emit.'
    ztit = 'Vs/m'

  elif key == 'AYIF' or key == 'EYIF':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','imf_y',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field ampl. Ay_Imag with. emit.'
    ztit = 'Vs/m'

  elif key == 'AZIF' or key == 'EZIF':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','imf_z',select,1000.,1000.,1.0,0,0,'HpinPh')
    tit = 'Field ampl. Az_Imag with. emit.'
    ztit = 'Vs/m'

  elif key == 'F':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','spec',select,1000.,1000.,1.0e-6,0,0,'HpinPh')
    tit = 'Flux-density'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif
    #ztit = 'a.u.'

  elif key == 'FF':
    if select == '':
      if Wesel <= 0: esel()
      select = 'ie == ' + str(Wiesel)
    elif type(select) == int:
      select = 'ie == ' + str(select)
    #endif select != ''
    istat = nproj2(n6000,'z:y','specf',select,1000.,1000.,1.0e-6,0,0,'HpinPh')
    tit = 'Flux-density with emittance'
    if Kcurr == 0:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    #endif
#    ztit = 'a.u.'

  else:

    print('*** Error in ndistphase: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  xtit = 'z [mm]'
  ytit = 'y [mm]'

  hplot2d('HpinPh',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)

  wave_title('default')

  xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
  epho = 'E =' + '{:.5g}'.format(Wesel) + str("eV")
  ephxpos = xpos + "\n" + epho

  if Itrisurf != 1 and Isurf != 1 and Ihist != 1 and Icont3d != 1:

    #txyz(tit,xtit,ytit)

    ax = plt.gca()

    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white', alpha=0.9)

    ax.text(0.05,0.95,ephxpos,transform=ax.transAxes,
            verticalalignment='top', bbox=props, fontsize=Axislabelsize)

#    xztit = 1. + Colorbarpad / 3.
#    ax.text(xztit,0.6,ztit,transform=ax.transAxes,rotation='vertical',
#            fontsize=Axislabelsize)

  else:

    #az = plt.gca().zaxis.get_offset_text()
    #txyz(tit,xtit,ytit,ztit)

    ax = Ax
    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white')
    ax.text2D(0.1,0.85,ephxpos,transform=ax.transAxes, bbox=props,
              fontsize=Axislabelsize)

  #endif Isurf != 1 and Ihist != 1:

  LastPlot = ['ndistphase',key,select,plopt]

  #az = ax.zaxis.get_offset_text()
  showplot()

  Lastwin = window_get_title()

#enddef ndistphase()
def ndistwigner(key='WzzZ', select='', plopt='boxes',wfile='wigner.wav'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if nexist("n222"):
    n222 = nget("n222")
    iwigner = int(n222.iwig.max())
    iwignefold = int(n222.iwig.max())
  else:
    iwigner = 0
    iwignefold = 0
  #endif

  if getecho():
    s = "ndistwigner(key='" + key + "', select='" + select + "', plopt='" + plopt +  "')"
    print(s)
  #endif

  if iwigner == 0:
    print('*** No Wigner data ***')
    return
  #endif

  if not nexist("nwig"):
    if not fexist(wfile):
      print("*** Data file " + wfile +" not found ***")
      return
    else:
      nwig = ncread("nwig","kpol:iz:iy:itz:ity:iegam:egam:z:y:tz:ty:ezr:ezi:eyr:eyi:wig:fdzy:fdtzty",wfile)
    #endif
  #endif

  if nexist("nwig"):
    nwig = nget("nwig")
    pinx = Wphax
    piny = nwig.y.mean()
    pinz = nwig.z.mean()
    ny = int(nwig.iy.max()+0.5)
    ymin = nwig.y.min()*1000.
    ymax = nwig.y.max()*1000.
    nz = int(nwig.iz.max()+0.5)
    zmin = nwig.z.min()*1000.
    zmax = nwig.z.max()*1000.
    if ny > 1: dy = (ymax-ymin)/(ny-1)
    else: dy = (ymax-ymin)
    if nz > 1: dz = (zmax-zmin)/(nz-1)
    else: dz = (zmax-zmin)
    nty = int(nwig.ity.max()+0.5)
    tymin = nwig.ty.min()*1000.
    tymax = nwig.ty.max()*1000.
    ntz = int(nwig.itz.max()+0.5)
    tzmin = nwig.tz.min()*1000.
    tzmax = nwig.tz.max()*1000.
    if nty > 1: dty = (tymax-tymin)/(nty-1)
    else: dty = (tymax-tymin)
    if ntz > 1: dtz = (tzmax-tzmin)/(ntz-1)
    else: dtz = (tzmax-tzmin)
  #endif

  if dty == 0.0: dty = 1.0
  if dtz == 0.0: dtz = 1.0

  if getwin() == 'Eph Select': setwin(Lastwin)

  bw = Wbw * 100.

  key = key.upper()
  ztit=''

  a = ' and '
  sizcut = "iz==" + str(int(nz/2)+1)
  siycut = "iy==" + str(int(ny/2)+1)
  sitzcut = "itz==" + str(int(ntz/2)+1)
  sitycut = "ity==" + str(int(nty/2)+1)

  plotopt(plopt)

  #reakpoint()
  zzz = 0
  zzy = 0
  yzy = 0
  yzz = 0
  zyy = 0
  zyz = 0
  yyy = 0
  yyz = 0
  zzy = 0
  lz=0
  ly=0

  if key == 'WHHZ' or key == 'WZZZ':
    zzz = 1
    lz=1

    his = hbook2('HWIGzzZ', 'Wzz in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGzzZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==1"

    istat = nproj2(nwig,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGzzZ')

    tit = 'Wzz in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_z [mrad]'

  elif key == 'WHHY' or key == 'WZZY':

    zzy = 1
    ly=1

    his = hbook2('HWIGzzY', 'Wzz in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGzzY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==1"

    istat = nproj2(nwig,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGzzY')

    tit = 'Wzz in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WVVH' or key == 'WYYZ':

    yyz = 1
    lz=1

    his = hbook2('HWIGyyZ', 'Wyy in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGyyZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==2"

    istat = nproj2(nwig,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGyyZ')

    tit = 'Wyy in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WVVV' or key == 'WYYY':

    yyy = 1
    ztz = 0
    ly=1

    his = hbook2('HWIGyyY', 'Wzy in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGyyY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==2"

    istat = nproj2(nwig,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGyyY')

    tit = 'Wyy in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WHVH' or key == 'WZYZ':

    zyz = 1
    lz=1
    his = hbook2('HWIGzyZ', 'Wzy in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGzyZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==3"

    istat = nproj2(nwig,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGzyZ')

    tit = 'Wzy in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WHVV' or key == 'WZYY':

    ly=1
    zyy = 1

    his = hbook2('HWIGzyY', 'Wzy in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGzyY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==3"

    istat = nproj2(nwig,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGzyY')

    tit = 'Wzy in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WVHH' or key == 'WYZZ':

    lz=1
    yzz = 1
    his = hbook2('HWIGyzZ', 'Wyz in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGyzZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==4"

    istat = nproj2(nwig,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGyzZ')

    tit = 'Wyz in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WVHV' or key == 'WYZY':

    yzy = 1
    ly=1
    ztz = 0

    his = hbook2('HWIGyzY', 'Wyz in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGyzY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==4"

    istat = nproj2(nwig,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGyzY')

    tit = 'Wyz in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  else:

    print('*** Error in ndistwigner: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  if key == 'WHHH' or key == 'WZZZ':
    zone(2,1)
    h = hget('HWIGzzZ')
    iztz = 1
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGzzZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
    #endif
  elif key == 'WHHV' or key == 'WZZY':
    zone(2,1)
    h = hget('HWIGzzY')
    iyty = 1
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGzzY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
    #endif
  elif key == 'WVVH' or key == 'WYYZ':
    zone(2,1)
    h = hget('HWIGyyZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGyyZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVVV' or key == 'WYYY':
    zone(2,1)
    h = hget('HWIGyyY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGyyY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WHVH' or key == 'WZYZ':
    zone(2,1)
    h = hget('HWIGzyZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGzyZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WHVV' or key == 'WZYY':
    zone(2,1)
    h = hget('HWIGzyY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGzyY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVHH' or key == 'WYZZ':
    zone(2,1)
    h = hget('HWIGyzZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGyzZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVHV' or key == 'WYZY':
    zone(2,1)
    h = hget('HWIGyzY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGyzY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  #endif key

  wave_title('default')

  xpos = 'x =' + '{:.5g}'.format(pinx) + ' m'
  epho = 'E =' + '{:.5g}'.format(Wesel) + str(" eV")
  ephxpos = xpos + "\n" + epho

  if Itrisurf != 1 and Isurf != 1 and Ihist != 1 and Icont3d != 1:

    #txyz(tit,xtit,ytit)

    ax = plt.gca()

    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white', alpha=0.9)

    ax.text(0.05,0.95,ephxpos,transform=ax.transAxes,
            verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  else:

    ax = Ax
    props = dict(facecolor='white')
    ax.text2D(0.1,0.85,ephxpos,transform=ax.transAxes, bbox=props,
              fontsize=Axislabelsize)

  #endif Isurf != 1 and Ihist != 1:

  wtit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/mrad$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

  #reakpoint()
  if lz == 1:
    zone(2,2,2,'same')
    npll(nwig,"z*1000.:wig*1.0e-12",sitzcut + a + sel)
    txyz('Theta_Z = 0','z [mm]', wtit)
    zone(2,2,4,'same')
    if iztz:
      npll(nwig,"tz*1000.:wig*1.0e-12",sizcut + a + sel)
    else: null()
    txyz('Z = 0','Theta_Z [mrad]', wtit)
  elif ly == 1:
    zone(2,2,2,'same')
    npll(nwig,"y*1000.:wig*1.0e-12",sitycut + a + sel)
    txyz('Theta_Y = 0','y [mm]', wtit)
    zone(2,2,4,'same')
    if iyty:
      npll(nwig,"ty*1000.:wig*1.0e-12",siycut + a + sel)
    else: null()
    txyz('Y = 0','Theta_Y [mrad]', wtit)
#  else:
#    zone(2,2,2,'same')
#    npll(nwig,"y*1000.:wig*1.0e-12",sitzcut + a + sel)
#    txyz('Theta_Y = 0','y [mm]', wtit)
#    zone(2,2,4,'same')
#    if iyty:
#      npll(nwig,"ty*1000.:wig*1.0e-12",sizcut + a + sel)
#    else: null()
#    txyz('Y = 0','Theta_Z [mrad]', wtit)
  #endif

  LastPlot = ['ndistwigner',key,select,plopt]

  showplot()

  Lastwin = window_get_title()

  global ClearCanvas
  ClearCanvas = 1

#enddef ndistwigner()
def ndistwignere(key='WzzZ', select='', plopt='boxes',wfile='wigner.wef'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  #reakpoint()

  if nexist("n222"):
    n222 = nget("n222")
    iwigner = int(n222.iwig.max())
    iwignefold = int(n222.iwig.max())
  else:
    iwigner = 0
    iwignefold = 0
  #endif

  if getecho():
    s = "ndistwignere(key='" + key + "', select='" + select + "', plopt='" + plopt +  "')"
    print(s)
  #endif

  if iwignefold == 0:
    print('*** No beam energy folded Wigner data ***')
    return
  #endif

  if not nexist("nwef"):
    if not fexist(wfile):
      print("*** Data file " + wfile + " not found ***")
      return
    else:
      nwef = ncread("nwef","kpol:iz:iy:itz:ity:iegam:egam:z:y:tz:ty:ezr:ezi:eyr:eyi:wig:fdzy:fdtzty",wfile)
    #endif
  #endif

  if nexist("nwef"):
    nwef = nget("nwef")
    pinx = Wphax
    piny = nwef.y.mean()
    pinz = nwef.z.mean()
    ny = int(nwef.iy.max()+0.5)
    ymin = nwef.y.min()*1000.
    ymax = nwef.y.max()*1000.
    nz = int(nwef.iz.max()+0.5)
    zmin = nwef.z.min()*1000.
    zmax = nwef.z.max()*1000.
    if ny > 1: dy = (ymax-ymin)/(ny-1)
    else: dy = (ymax-ymin)
    if nz > 1: dz = (zmax-zmin)/(nz-1)
    else: dz = (zmax-zmin)
    nty = int(nwef.ity.max()+0.5)
    tymin = nwef.ty.min()*1000.
    tymax = nwef.ty.max()*1000.
    ntz = int(nwef.itz.max()+0.5)
    tzmin = nwef.tz.min()*1000.
    tzmax = nwef.tz.max()*1000.
    if nty > 1: dty = (tymax-tymin)/(nty-1)
    else: dty = (tymax-tymin)
    if ntz > 1: dtz = (tzmax-tzmin)/(ntz-1)
    else: dtz = (tzmax-tzmin)
  #endif

  if dty == 0.0: dty = 1.0
  if dtz == 0.0: dtz = 1.0

  if getwin() == 'Eph Select': setwin(Lastwin)

  bw = Wbw * 100.

  key = key.upper()
  ztit=''

  a = ' and '
  sizcut = "iz==" + str(int(nz/2)+1)
  siycut = "iy==" + str(int(ny/2)+1)
  sitzcut = "itz==" + str(int(ntz/2)+1)
  sitycut = "ity==" + str(int(nty/2)+1)

  plotopt(plopt)

  ztz = 1
  lz=0
  ly=0

  if key == 'WHHZ' or key == 'WZZZ':

    lz=1

    his = hbook2('HWIGEzzZ', 'E-folded Wzz in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEzzZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==1"

    istat = nproj2(nwef,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEzzZ')

    tit = 'E-folded Wzz in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_z [mrad]'

  elif key == 'WHHY' or key == 'WZZY':

    ly=1

    ztz = 0
    his = hbook2('HWIGEzzY', 'E-folded Wzz in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEzzY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==1"

    istat = nproj2(nwef,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEzzY')

    tit = 'E-folded Wzz in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WVVH' or key == 'WYYZ':

    lz=1

    his = hbook2('HWIGEyyZ', 'E-folded Wyy in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEyyZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==2"

    istat = nproj2(nwef,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEyyZ')

    tit = 'E-folded Wyy in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WVVV' or key == 'WYYY':

    ly=1

    ztz = 0
    his = hbook2('HWIGEyyY', 'E-folded Wzy in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEyyY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==2"

    istat = nproj2(nwef,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEyyY')

    tit = 'E-folded Wyy in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WHVH' or key == 'WZYZ':

    lz=1

    his = hbook2('HWIGEzyZ', 'E-folded Wzy in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEzyZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==3"

    istat = nproj2(nwef,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEzyZ')

    tit = 'E-folded Wzy in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WHVV' or key == 'WZYY':

    ly=1

    ztz = 0
    his = hbook2('HWIGEzyY', 'E-folded Wzy in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEzyY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==3"

    istat = nproj2(nwef,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEzyY')

    tit = 'E-folded Wzy in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  elif key == 'WVHH' or key == 'WYZZ':

    lz=1

    his = hbook2('HWIGEyzZ', 'E-folded Wyz in Z-Theta_Z Plane',
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ntz,tzmin-dtz/2.,tzmax+dtz/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEyzZ')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = siycut + a + sitycut
    else: sel = select + a +siycut + a + sitycut

    sel = sel + a + "kpol==4"

    istat = nproj2(nwef,'z:tz','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEyzZ')

    tit = 'E-folded Wyz in Z-Theta_Z Plane'
    xtit = 'z [mm]'
    ytit = 'Theta_Z [mrad]'

  elif key == 'WVHV' or key == 'WYZY':

    ly=1

    ztz = 0
    his = hbook2('HWIGEyzY', 'E-folded Wyz in Y-Theta_Y Plane',
                 ny,ymin-dy/2.,ymax+dy/2.,
                 nty,tymin-dty/2.,tymax+dty/2.,
                 overwrite=True)
    idh = GetIndexH2('HWIGEyzY')

    if select.strip() == '':
      if Wesel <= 0: esel()
      select = 'iegam == ' + str(Wiesel)
    elif type(select) == int:
      select = 'iegam == ' + str(select)
    #endif select != ''

    if select.strip() == '': sel = sizcut + a + sitzcut
    else: sel = select + a +sizcut + a + sitzcut

    sel = sel + a + "kpol==4"

    istat = nproj2(nwef,'y:ty','wig*1.0e-12',sel,1000.,1000.,1.0,0,0,'HWIGEyzY')

    tit = 'E-folded Wyz in Y-Theta_Y Plane'
    xtit = 'y [mm]'
    ytit = 'Theta_y [mrad]'

  else:

    print('*** Error in ndistwignere: Keyword ',key, ' is unknown ***')
    return -2

  #endif key == 'F' or key = 'FD'

  if istat: return

  plotopt(plopt)

  if key == 'WHHH' or key == 'WZZZ':
    zone(2,1)
    h = hget('HWIGEzzZ')
    iztz = 1
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGEzzZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
    #endif
  elif key == 'WHHV' or key == 'WZZY':
    zone(2,1)
    h = hget('HWIGEzzY')
    iyty = 1
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGEzzY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
    #endif
  elif key == 'WVVH' or key == 'WYYZ':
    zone(2,1)
    h = hget('HWIGEyyZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGEyyZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVVV' or key == 'WYYY':
    zone(2,1)
    h = hget('HWIGEyyY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGEyyY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WHVH' or key == 'WZYZ':
    zone(2,1)
    h = hget('HWIGEzyZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGEzyZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WHVV' or key == 'WZYY':
    zone(2,1)
    h = hget('HWIGEzyY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGEzyY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVHH' or key == 'WYZZ':
    zone(2,1)
    h = hget('HWIGEyzZ')
    if h.y.min() < h.y.max():
      iztz = 1
      hplot2d('HWIGEyzZ',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iztz = 0
      null()
      txyz(tit,xtit,ytit)
  elif key == 'WVHV' or key == 'WYZY':
    zone(2,1)
    h = hget('HWIGEyzY')
    if h.y.min() < h.y.max():
      iyty = 1
      hplot2d('HWIGEyzY',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)
    else:
      iyty = 0
      null()
      txyz(tit,xtit,ytit)
  #endif key

  wave_title('default')

  xpos = 'x =' + '{:.5g}'.format(pinx) + ' m'
  epho = 'E =' + '{:.5g}'.format(Wesel) + str(" eV")
  ephxpos = xpos + "\n" + epho

  if Itrisurf != 1 and Isurf != 1 and Ihist != 1 and Icont3d != 1:

    #txyz(tit,xtit,ytit)

    ax = plt.gca()

    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white', alpha=0.9)

    ax.text(0.05,0.95,ephxpos,transform=ax.transAxes,
            verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  else:

    ax = Ax
    props = dict(facecolor='white')
    ax.text2D(0.1,0.85,ephxpos,transform=ax.transAxes, bbox=props,
              fontsize=Axislabelsize)

  #endif Isurf != 1 and Ihist != 1:

  wtit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/mrad$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

  #reakpoint()
  if lz == 1:
    zone(2,2,2,'same')
    npll(nwef,"z*1000.:wig*1.0e-12",sitzcut + a + sel)
    txyz('Theta_Z = 0','z [mm]', wtit)
    zone(2,2,4,'same')
    if iztz:
      npll(nwef,"tz*1000.:wig*1.0e-12",sizcut + a + sel)
    else: null()
    txyz('Z = 0','Theta_Z [mrad]', wtit)
  elif ly == 1:
    zone(2,2,2,'same')
    npll(nwef,"y*1000.:wig*1.0e-12",sitycut + a + sel)
    txyz('Theta_Y = 0','y [mm]', wtit)
    zone(2,2,4,'same')
    if iyty:
      npll(nwef,"ty*1000.:wig*1.0e-12",siycut + a + sel)
    else: null()
    txyz('Y = 0','Theta_Y [mrad]', wtit)
  #endif

  LastPlot = ['ndistwignere',key,select,plopt]

  showplot()

  Lastwin = window_get_title()

  global ClearCanvas
  ClearCanvas = 1

#  print('\nHint: Use "Options/Clear Canvas" to reset zones \n')
#enddef ndistwignere()

def ndistelec(key='ZY', select=''):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if nexist("n222"):
    n222 = nget("n222")
    nelecgenpho = int(n222.neph.max())
#    modran = int(n222.igmo.max())
  else:
    nelecgenpho = 0
  #endif

  if getecho():
    s = "ndistelec(key=" + str(key) + ", select=" + str(select) + ")"
    print(s)
  #endif

  if nelecgenpho == 0:
    print('*** No electrons of photon generation for this run ***')
    return
  #endif

  if not nexist("nampele"):
    fil = "ampgenpho.elc"
    if fexist(fil):
      famppho = open(fil,'r')
      chead = famppho.readline()
      famppho.close()
      words = chead.split()
      icode = int(words[1])
      if icode != int(Wrun):
        print('\n*** Warning: File ampgenpho.elc not from current run of WAVE ***\n')
      nampele = ncread("nampele","i:e:y:z:yp:zp",fil)
    else:
    #  print("*** Data file ampgenpho.elc not found ***")
      return
    #endif
  else:
    nampele = nget("nampele")
  #endif

  keyu = key.upper()
  keyl = key.lower()

  #reakpoint()

  spinx = "Distribution at x = 0"

  if keyl == 'eel':
    #ptstat(kstat)
    htit = 'Energy Distribution'
    npl(nampele,"e*g")
    txyz(htit,"E[GeV]")
  elif keyl == 'z':
    #ptstat(kstat)
    htit = 'Hori. Beam Profile at x = 0'
    npl(nampele,"z*g")
    txyz(htit,"z[mm]")
  elif keyl == 'zp':
    #ptstat(kstat)
    htit = 'Hori. Beam Slope Profile at x = 0'
    npl(nampele,"zp*g")
    txyz(htit,"z'[mrad]")
  elif keyl == 'y':
    #ptstat(kstat)
    htit = 'Vert. Beam Profile at x = 0'
    npl(nampele,"y*g")
    txyz(htit,"y[mm]")
  elif keyl == 'yp':
    #ptstat(kstat)
    htit = 'Vert. Beam Slope Profile at x = 0'
    npl(nampele,"yp*g")
    txyz(htit,"y'[mrad]")
  elif keyl == 'zzp':
    nplot(nampele,"z:zp")
    txyz(spinx,"z[mm]","z'[mrad]")
  elif keyl == 'zpyp':
    nplot(nampele,"zp:yp")
    txyz(spinx,"z'[mrad]","y'[mrad]")
  elif keyl == 'yyp':
    nplot(nampele,"y:yp")
    txyz(spinx,"y[mm]","y'[mrad]")
  elif keyl == 'zy':
    nplot(nampele,"z:y")
    txyz('',"z[mm]","y[mm]")
  #endif

  showplot()
#endif

def ndistphotons(key='zys0', select=''):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if nexist("n222"):
    n222 = nget("n222")
    nelecgenpho = int(n222.neph.max())
#    modran = int(n222.igmo.max())
  else:
    nelecgenpho = 0
  #endif

  if getecho():
    s = "ndistphotons(key=" + str(key) + ", select=" + str(select) + ")"
    print(s)
  #endif

#  if nelecgenpho == 0:
#    print('*** No photon data for this run ***')
#    return
#  #endif

  if not nexist("namppho"):
    fil = "ampgenpho.pho"
    if fexist(fil):
      famppho = open(fil,'r')
      chead = famppho.readline()
      famppho.close()
      words = chead.split()
      icode = int(words[1])
      if icode != int(Wrun):
        print('\n*** Warning: File ampgenpho.pho not from current run of WAVE ***\n')
      namppho = ncread("namppho","igam:iele:iegam:iebeam:ebeam:g:egam:x:y:z:ty:tz:s0:s1:s2:s3:s4",fil)
    else:
      #print("*** Data file ampgenpho.pho not found ***")
      return
    #endif
  else:
    namppho = nget("namppho")
  #endif

  keyu = key.upper()
  keyl = key.lower()

  egam = Wener[Wiesel-1]
  segam = str(egam)
  selgam = "abs(egam-" + segam + ")<1.e-10"

  nz = int(Wmpiz)
  ny = int(Wmpiy)
  pinx = Wpinx*1000.
  pinw = Wpinw*1000.
  pinh = Wpinh*1000.

  ymin = -pinh/2.0
  ymax =  pinh/2.0
  zmin = -pinw/2.0
  zmax =  pinw/2.0

  tzmn = namppho.tz.min()
  tymn = namppho.ty.min()
  tzmx = namppho.tz.max()
  tymx = namppho.ty.max()

  if ny > 1:
    dy = pinh/(ny-1)
    dty = (tymx-tymn)/(ny-1)
  else:
    dy = pinh / 2.
    dty = tymx / 2.
  if nz > 1:
    dz = pinw/(nz-1)
    dtz = (tzmx-tzmn)/(nz-1)
  else:
    dz = pinw / 2.
    dtz = tzmx / 2.
  #endif

  a = ' and '
  sizcut = "iz==" + str(int(nz/2)+1)
  siycut = "iy==" + str(int(ny/2)+1)

  plopt = Mode3d

  colorbarpad = getcolorbarpad()

  kplane = 0

  if keyu == 'ZYS0' or keyu == 'ZYS1' or keyu == 'ZYS2' or keyu == 'ZYS3':
    kplane = 1
  elif keyu == 'TZTYS0' or keyu == 'TZTYS1' or keyu == 'TZTYS2' or keyu == 'TZTYS3':
    kplane = 2
  elif keyu == 'ZTZS0' or keyu == 'ZTZS1' or keyu == 'ZTZS2' or keyu == 'ZTZS3':
    kplane = 3
  elif keyu == 'YTYS0' or keyu == 'YTYS1' or keyu == 'YTYS2' or keyu == 'YTYS3':
    kplane = 4
  elif keyu == 'ZS0' or keyu == 'ZS1' or keyu == 'ZS2' or keyu == 'ZS3':
    kplane = 5
  elif keyu == 'YS0' or keyu == 'YS1' or keyu == 'YS2' or keyu == 'YS3':
    kplane = 6
  elif keyu == 'Z0S0' or keyu == 'Z0S1' or keyu == 'Z0S2' or keyu == 'Z0S3':
    kplane = 7
  elif keyu == 'Y0S0' or keyu == 'Y0S1' or keyu == 'Y0S2' or keyu == 'Y0S3':
    kplane = 8
  else:
    print('\n*** Unknown key:',key)
    return
  #endif

  if len(select):
    sel = select + a + selgam
  else:
    sel = selgam
  #endif

  #reakpoint()

  nstok = keyu[-1]
  sn = str(nstok)

  if kplane == 5:
      nprof(namppho,"z*1000.:s0/1.e6*g")
      gtit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(egam) + ' eV)'
      ytit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      txyz(gtit,"z [mm]",ytit)
  elif kplane == 6:
      nprof(namppho,"y*1000.:s0/1.e6*g")
      gtit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(egam) + ' eV)'
      ytit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      txyz(gtit,"y [mm]",ytit)
  elif kplane == 7:
      nprof(namppho,"(z-x*tz)*1000.:s0/1.e6*g")
      gtit = 'S' + sn + ' ( x = 0' + ' m, ' + '{:.5g}'.format(egam) + ' eV)'
      ytit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      txyz(gtit,"z [mm]",ytit)
  elif kplane == 8:
      nprof(namppho,"(y-x*ty)*1000.:s0/1.e6*g")
      gtit = 'S' + sn + ' ( x = 0' + ' m, ' + '{:.5g}'.format(egam) + ' eV)'
      ytit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      txyz(gtit,"y [mm]",ytit)
  #endif

  if plopt != 'scatter':

    if kplane == 1:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhzyS' + sn
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

      #htit += htit + '  (' + str(Wesel) + ' eV, ' + str(EbeamList[IEbeam-1]) + ' GeV)'
      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      h = hbook2(hnam,htit,
                 nz,zmin-dz/2.,zmax+dz/2.,
                 ny,ymin-dy/2.,ymax+dy/2.,
                 overwrite=True)

      istat = nproj2(namppho,'z:y',stok,sel,1.0,1.0,1.0,nz,ny,hnam)

      xtit = 'z [mm]'
      ytit = 'y [mm]'

      if h.y.min() < h.y.max():
        hplot2d(hnam,plopt,tit=htit,xtit=xtit,ytit=ytit,ztit=wtit)
      else:
        npl(namppho,'z:y',sel,stok)
        txyz(htit,xtit,ytit,' ')
      #endif

    elif kplane == 2:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhtztyS' + sn
      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mrad$^{2}$/' + str(int(Curr*1000.+0.5)) + "mA"

      #htit += htit + '  (' + str(Wesel) + ' eV, ' + str(EbeamList[IEbeam-1]) + ' GeV)'

      h = hbook2(hnam,htit,
                 nz,tzmn-dtz/2.,tzmx+dtz/2.,
                 ny,tymn-dty/2.,tymx+dty/2.,
                 overwrite=True)

      istat = nproj2(namppho,'tz:ty',stok,sel,1.0,1.0,1.0,nz,ny,hnam)

      xtit = 'Theta_z [mrad]'
      ytit = 'Theta_y [mrad]'

      if h.y.min() < h.y.max():
        hplot2d(hnam,plopt,tit=htit,xtit=xtit,ytit=ytit,ztit=wtit)
      else:
        npl(namppho,'tz:ty',sel,stok)
        txyz(htit,xtit,ytit,' ')
      #endif

    elif kplane == 3:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPztzS' + sn
      htit = 'S' + sn + ' x = ' + str(pinx)
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Curr*1000.+0.5)) + "mA"

      #htit += htit + '  (' + str(Wesel) + ' eV, ' + str(EbeamList[IEbeam-1]) + ' GeV)'
      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      h = hbook2(hnam,htit,
                 nz,zmin-dz/2.,zmax+dz/2.,
                 nz,tzmn-dtz/2.,tzmx+dtz/2.,
                 overwrite=True)

      istat = nproj2(namppho,'z:tz',stok,sel,1.0,1.0,1.0,nz,nz,hnam)

      xtit = 'z [mm]'
      ytit = 'Theta_z [mrad]'

      if h.y.min() < h.y.max():
        hplot2d(hnam,plopt,tit=htit,xtit=xtit,ytit=ytit,ztit=wtit)
      else:
        npl(namppho,'z:tz',sel,stok)
        txyz(htit,xtit,ytit,' ')
      #endif

    elif kplane == 4:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPytyS' + sn
      htit = 'S' + sn + ' x = ' + str(pinx)
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Curr*1000.+0.5)) + "mA"

      #htit += htit + '  (' + str(Wesel) + ' eV, ' + str(EbeamList[IEbeam-1]) + ' GeV)'
      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      h = hbook2(hnam,htit,
                 ny,ymin-dy/2.,ymax+dy/2.,
                 ny,tymn-dty/2.,tymx+dty/2.,
                 overwrite=True)

      istat = nproj2(namppho,'y:ty',stok,sel,1.0,1.0,1.0,ny,ny,hnam)

      xtit = 'y [mm]'
      ytit = 'Theta_y [mrad]'

      if h.y.min() < h.y.max():
        hplot2d(hnam,plopt,tit=htit,xtit=xtit,ytit=ytit,ztit=wtit)
      else:
        npl(namppho,'y:ty',sel,stok)
        txyz(htit,xtit,ytit,' ')
      #endif

    #endif kplane

  else: #scatter

    if kplane == 1:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhzyS' + sn
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      xtit = 'z [mm]'
      ytit = 'y [mm]'

      nscat(namppho,'z:y',sel,stok)

      txyz(htit,xtit,ytit,wtit)


    elif kplane == 2:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhtztyS' + sn
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      xtit = 'Theta_z [mrad]'
      ytit = 'Theta_y [mrad]'

      nscat(namppho,'tz:ty',sel,stok)

      txyz(htit,xtit,ytit,wtit)

    elif kplane == 3:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhtztyS' + sn
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      xtit = 'z [mm]'
      ytit = 'Theta_z [mrad]'

      nscat(namppho,'z:tz',sel,stok)

      txyz(htit,xtit,ytit,wtit)

    elif kplane == 4:

      nstok = keyu[-1]
      sn = str(nstok)

      hnam = 'HPhtztyS' + sn
      stok = 's' + sn +'*g'

      set_plot_params_3d()

      wtit = 'N' + TeX_gamma + '/s/0.1' + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"

      htit = 'S' + sn + ' ( x = ' + str(pinx/1000) + ' m, ' + '{:.5g}'.format(Wesel) + ' eV)'

      xtit = 'y [mm]'
      ytit = 'Theta_y [mrad]'

      nscat(namppho,'y:ty',sel,stok)

      txyz(htit,xtit,ytit,wtit)

    #endif plane

  #endif scatter

  showplot()

#enddef ndistphotons

def hbeampow(key='WALL1'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if not hexist("h40001"):
    print('*** No data found. Rerun WAVE with IPOWER=1 ***')
    return
  #endif

  key = key.upper()

  n222=nget("n222")
  z1=n222.wal1.max()
  z2=n222.wal2.max()
  x=n222.xabs.max()

  if key == 'WALL1':
    idx = hindex1("h40001")
    idh41 = hcopy1d("h40001","h41",tit='',scalex=1.,scaley=1.0e-6, reset=0, overwrite=True)
    h41 = hget("h41")
    hplot(h41,Tit=H1head[idx][1] + "z = " + str(z1) + " [m]",xTit="x [m]",yTit="Power density [W/mm$^2$]")
  elif key == 'WALL2':
    idx = hindex1("h40002")
    idh42 = hcopy1d("h40002","h42",tit='',scalex=1.,scaley=1.0e-6, reset=0, overwrite=True)
    h42 = hget("h42")
    hplot(h42,Tit=H1head[idx][1] + "z = " + str(z2) + " [m]",xTit="x [m]",yTit="Power density [W/mm$^2$]")
  elif key == 'WALL1N':
    idx = hindex1("h41001")
    idh41n = hcopy1d("h41001","h41n",tit='',scalex=1.,scaley=1.0e-3, reset=0, overwrite=True)
    h41n = hget("h41n")
    hplot(h41n,Tit=H1head[idx][1] + "z = " + str(z1) + " [m]",xTit="x [m]",yTit="Power density [W/mm$]")
  elif key == 'WALL2N':
    idx = hindex1("h41002")
    idh42n = hcopy1d("h41002","h42n",tit='',scalex=1.,scaley=1.0e-3, reset=0, overwrite=True)
    h42n = hget("h42n")
    hplot(h42n,Tit=H1head[idx][1] + "z = " + str(z2) + " [m]",xTit="x [m]",yTit="Power density [W/mm$^2$]")
  elif key == 'ABSORB':
    idx = hindex1("h45001")
    idh451 = hcopy1d("h45001","h451",tit='',scalex=1000.,scaley=1.0e-6, reset=0, overwrite=True)
    h451 = hget("h451")
    hplot(h451,Tit=H1head[idx][1] + "x = " + str(x) + " [m]",xTit="z [mm]",yTit="Power density [W/mm$^2$]")
  elif key == 'ABSORBVI':
    idx = hindex1("h45003")
    idh453 = hcopy1d("h45003","h453",tit='',scalex=1000.,scaley=1.0e-3, reset=0, overwrite=True)
    h453 = hget("h453")
    hplot(h453,Tit=H1head[idx][1] + "x = " + str(x) + " [m]",xTit="z [mm]",yTit="Power density [W/mm]")
  else:
    print("\n*** Error in hbeampow: Unknown key " + key)
  #endif
#enddef hbeampow(key='wall1')

def ndistpowh(key='pow', select='', plopt='2d', idh='HpinH'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if getecho():
    s = "ndistpowh(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)
  #endif

  if type(key) == int:
    print("*** Integer key is not allowed:\n Use previousphotonenergy(), nextphotonenergy(), or set w.Wiesel!")
    return
  #endif

  ndistpinh(key,select,plopt,idh)
  LastPlot = ['ndistpowh',key,select,plopt,idh]

  return

#enddef ndistpowh()

def ndistpowvint(key='power', select='', plopt='2d', idh='HpinH'):
#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  pinx = Wpinx
  piny = Wpiny * 1000.
  pinz = Wpinz * 1000.
  pinw = Wpinw * 1000.
  pinh = Wpinh * 1000.

  if type (idh) == str:
    idh = GetIndexH1(idh)
  #endif type (idh) == str:

  if idh == -1:
    id999 = GetIndexH1('h10999')
    dz = H1hh[5] * 1000.
    nz = int(pinw/dz+0.5) + 1
    zmin = pinz - pinw/2. - dz/2.
    zmax = pinz + pinw/2. + dz/2.
    hbook1('HpinH', 'hori. cut of dist. in pinh.', nz,zmin,zmax)
    idh = GetIndexH1('HpinH')
  #endif idh == -1

  if key == 'power':
    idx2001 = GetIndexN('n2001')
    n2001 = Ntup[idx2001]
    if select: n2001=n2001.query(select)
    istat = nproj1(n2001,'z',key,'',1000.,1.e-3,0,'HpinH')
    tit = 'Total power density vert. integrated'
  elif key == 'specpow':
    idx1998 = GetIndexN('n1998',1)
    if idx1998 < 0:
      print('*** Error in ndistpowvint: Power within spectral range not calculated')
      print('*** due to ISPECINT=0 in wave.in')
      return
    #endif
    n1998 = Ntup[idx1998]
    if select: n1998=n1998.query(select)
    istat = nproj1(n1998,'z',key,'',1000.,1.e-3,0,'HpinH')
    tit = 'Power density within spectal range, vert. integrated'
  #endif

  ztit = 'power density [Watt/mm$]'
  ytit = 'z [mm]'

  ispow = 1

  plotopt(plopt)

  xtit = 'z [mm]'

  xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
  tit = tit +"\n" + select

  hplot1d('HpinH',plopt,tit,ytit,ztit)

  wave_title('default')

  ax = plt.gca()

  #props = dict(boxstyle='round', facecolor='white', alpha=1.)
  props = dict(facecolor='white', alpha=0.9)

  ax.text(0.75,0.95,xpos,transform=ax.transAxes,
          verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  LastPlot = ['ndistpowvint',key,select,plopt,idh]

  showplot()

  Lastwin = window_get_title()

  return

#enddef ndistpowvint()

def ndistpowv(key='pow', select='', plopt='2d', idh='HpinV'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if getecho():
    s = "ndistpowv(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)

  ndistpinv(key,select,plopt,idh)
  LastPlot = ['ndistpowv',key,select,plopt,idh]

  return

#enddef ndistpowv()

def ndistpow(key='pow', select='', plopt='3d', idh='Hpin'):

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut


  if getecho():
    s = "ndistpow(key='" + key + "', select='" + select + "', plopt='" + plopt +  "', idh='" + idh + "')"
    print(s)
  #endif

  if not Wipin:
    print("\nNothing to plot, no pinhole defined for this WAVE run \n")
    return
  #endif

  if plopt.lower() == '3d': plopt = Mode3d

  if getwin() == 'Eph Select': setwin(Lastwin)

  pinx = Wpinx
  piny = Wpiny * 1000.0
  pinz = Wpinz * 1000.0
  pinw = Wpinw * 1000.0
  pinh = Wpinh * 1000.0

  bw = Wbw * 100.

  mpinz = int(Wmpiz)
  mpiny = int(Wmpiy)
  icbrill = int(Wicbr)

  ipin = int(Wipin)

  if ipin == 0:
    zmin = 0.
  #endif ipin == 0:

  if type (idh) == int:
    his = H2[idh]
  elif type(idh) == Tdf:
    his = idh
  else:
    if type (idh) == str:
      idh = GetIndexH2(idh)
    #endif type (idh) == str:
    if idh == -1:
      id1100 = GetIndexH2('h11000')
      dz = H2hh[5] * 1000.
      dy = H2hh[9] * 1000.
      nz = int(pinw/dz+0.5) + 1
      zmin = pinz - pinw/2. - dz/2.
      zmax = pinz + pinw/2. + dz/2.
      ny = int(pinh/dy+0.5) + 1
      ymin = piny - pinh/2. - dy/2.
      ymax = piny + pinh/2. + dy/2.
      hret = hbook2('Hpin', 'distribution in pinhole',
             nz,zmin,zmax,ny,ymin,ymax)
      idh = GetIndexH2('h11000')
    #endif idh == -1
    his = H2[idh]
  #endif

  key = key.upper()

  if key == 'POW':

    idx2000 = GetIndexN('n2000')
    n2000 = Ntup[idx2000]

    if select: n2000=n2000.query(select)

    nproj2(n2000,'z:y','power','',1000.,1000.,1.e-6,0,0,'Hpin')

    tit = 'Density of total power'
    if Kcurr == 0:
      ztit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = 'W/mm$^{2}$'
    #endif

  elif key == 'POWF':
    idx2000 = GetIndexN('n2000')
    n2000 = Ntup[idx2000]
    if select: n2000=n2000.query(select)
    nproj2(n2000,'z:y','powf','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Density of total power\nwith emittance'
    if Kcurr == 0:
      ztit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = 'W/mm$^{2}$'

  elif key == 'SPECPOW':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    #endif
    idx1999 = GetIndexN('n1999')
    if idx1999 < 0:
      print("\nNothing to plot (ISPECINT=0 in wave.in) ")
      return
    #endif
    n1999 = Ntup[idx1999]
    if select: n1999=n1999.query(select)
    nproj2(n1999,'z:y','power','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Dist. of power in spec. range'
    #tit = 'Density distribution of power within spec. range\nwith emittance'
    if Kcurr == 0:
      ztit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = 'W/mm$^{2}$'

  elif key == 'SPECPOWF':
    if Wnfrq < 2:
      print("\nNothing to plot (only one photon energy) ")
      return
    #endif
    idx1990 = GetIndexN('n1990')
    if idx1990 < 0:
      print("\nNothing to plot (ISPECINT=0 or IFOLD=0 in wave.in) ")
      return
    #endif
    n1990 = Ntup[idx1990]
    if select: n1990=n1990.query(select)
    nproj2(n1990,'z:y','power','',1000.,1000.,1.e-6,0,0,'Hpin')
    tit = 'Dens. dist. of power\n within spec. range with emit.'
    if Kcurr == 0:
      ztit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
    else:
      ztit = 'W/mm$^{2}$'

  else:

    print('\n*** Error in ndistpow: Keyword ',key, ' is unknown ***\n')
    return -2

  #endif key == 'F' or key = 'FD'

  plotopt(plopt)

  xtit = 'z [mm]'
  ytit = 'y [mm]'

  hplot2d('Hpin',plopt,tit=tit,xtit=xtit,ytit=ytit,ztit=ztit)

  wave_title('default')

  xpos = 'x =' + '{:.5g}'.format(pinx) + 'm'
#  epho = 'E =' + '{:.5g}'.format(Wesel) + str("eV")
#  ephxpos = xpos + "\n" + epho

  if Itrisurf != 1 and Isurf != 1 and Ihist != 1 and Icont3d != 1:

    #txyz(tit,xtit,ytit)

    ax = plt.gca()
    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white', alpha=0.9)

    ax.text(0.05,0.95,xpos,transform=ax.transAxes,
            verticalalignment='top', bbox=props, fontsize=Axislabelsize)

  else:

    #txyz(tit,xtit,ytit,ztit)
    ax = Ax

    #props = dict(boxstyle='round', facecolor='white', alpha=1.)
    props = dict(facecolor='white')
    ax.text2D(0.1,0.85,xpos,transform=ax.transAxes, bbox=props, fontsize=Axislabelsize)

  #endif Isurf != 1 and Ihist != 1:

  LastPlot = ['ndistpow',key,select,plopt]
  showplot()
  Lastwin = window_get_title()

#enddef ndistpow()

def nbeam(key="fdfdf", select="!", plopt="!", Tit="!", xTit="!", yTit="!", zTit="!"):

  global LastPlot, Wibun,Wnbun,Wneib

  if not nexist("n30"):
    print("*** Error in nbeam(...): Nothing to plot ***")
    return
  else:
    n30 = nget("n30")
    if len(n30) == 0:
      print("*** Error in nbeam(...): Nothing to plot ***")
      return
    #endif
  #endif

  try:
    if select == 'wplmenu':
      if Wibun < 0 and Wnbun*Wneib > 1: select = 'nel>1'
    #endif
  except: pass

  key = key.lower()

  if Kecho:
    print("nbeam(key='" + key + "', select='" + select + "', plopt='" \
    + plopt + "', Tit='" + Tit + "', xTit='" + xTit + "', yTit='" + yTit\
    + "', zTit='" + zTit + "')")
  #endif

  weights=''; legend=''
  n30 = getn('n30')
  xi = n30.xi.min()
  xe = n30.xe.min()
  eini = n30.ei.mean()
  egmax = n30.ener.max()

  ipin = Wipin
  pinx = Wpinx
  piny = Wpiny * 1000.
  pinz = Wpinz * 1000.
  pinw = Wpinw * 1000.
  pinh = Wpinh * 1000.
  pinr = Wpinr * 1000.

  if Wcir: pina = 3.141592653590 * Wpinr**2
  else: pina = Wpinw * Wpinh

  x = Wselx; y = Wsely*1000.; z = Wselz*1000.
  bw = Wbw * 100.
  ipin = Wipin

  idiststo = -1
  if key == "s0dist" or key == "dists0": idiststo = 0
  elif key == "s1dist" or key == "dists1": idiststo = 1
  elif key == "s2dist" or key == "dists2": idiststo = 2
  elif key == "s3dist" or key == "dists3": idiststo = 3
  elif key == "fdist" or key == "distf": idiststo = 4
  elif key == "s0scat" or key == "scats0": idiststo = 5
  elif key == "s1scat" or key == "scats1": idiststo = 6
  elif key == "s2scat" or key == "scats2": idiststo = 7
  elif key == "s3scat" or key == "scats3": idiststo = 8
  elif key == "fscat" or key == "scatf": idiststo = 9
  elif key == "pdist" or key == "distp": idiststo = 10
  elif key == "pscat" or key == "scatp": idiststo = 11

  istokef = -1
  if key == "s0f" or key == "fs0" or key == "s0": istokef = 0
  elif key == "s1f" or key == "fs1" or key == "s1": istokef = 1
  elif key == "s2f" or key == "fs2" or key == "s2": istokef = 2
  elif key == "s3f" or key == "fs3" or key == "s3": istokef = 3

  if not ipin and (key == "f" or istokef >= 0 or idiststo >= 0):
    print("*** Error in nbeam(...), Option IPIN has been zero for this WAVE run ***")
    return
  #endif

  istokefdf = -1
  if key == "s0fdf" or key == "fdfs0": istokefdf = 0
  elif key == "s1fdf" or key == "fdfs1": istokefdf = 1
  elif key == "s2fdf" or key == "fdfs2": istokefdf = 2
  elif key == "s3fdf" or key == "fdfs3": istokefdf = 3

  istokefd = -1
  if key == "s0fd" or key == "fds0": istokefd = 0
  elif key == "s1fd" or key == "fds1": istokefd = 1
  elif key == "s2fd" or key == "fds2": istokefd = 2
  elif key == "s3fd" or key == "fds3": istokefd = 3

  if (istokefd >0 or istokefdf > 0 or istokef or idiststo != -1) and Wisto == 0:
    print("*** Error in nbeam: Stokes parameters are not available for this WAVE run, since ISTOKES has not been set ***")
    return

  if ipin == 0 and (istokef > 0 or idiststo > 0 or key == 'f'):
    print("*** Error in nbeam: Flux spectra not available for this WAVE run, since IPIN has not been set ***")
    return

  plotoptions(plopt)
  if Isame: isame = 1
  else: isame = 0

  if key == "s0fdfdf":
    kstat = getstat()
    optstat(0)
    nbeam("s0fd",plopt='hist')
    nbeam("s0fdf",plopt='sameprof')
    if getlegend:
      plt.legend(['first e- beam'])
    optstat(kstat)
  elif key == "s1fdfdf":
    kstat = getstat()
    optstat(0)
    nbeam("s1fd",plopt='hist')
    nbeam("s1fdf",plopt='sameprof')
    if getlegend:
      plt.legend(['first e- beam'])
    optstat(kstat)
  elif key == "s2fdfdf":
    kstat = getstat()
    optstat(0)
    nbeam("s2fd",'','hist')
    nbeam("s2fdf",'','sameprof')
    if getlegend:
      plt.legend(['first e- beam'])
    optstat(kstat)
  elif key == "s3fdfdf":
    kstat = getstat()
    optstat(0)
    nbeam("s3fd",plopt='hist')
    nbeam("s3fdf",plopt='sameprof')
    if getlegend:
      plt.legend(['first e- beam'])
    optstat(kstat)

  elif key == "fdfdf":
    kstat = getstat()
    optstat(0)
    nbeam("fd",select,plopt='hist')
    nbeam("fdf",select,plopt='sameprof')
    if getlegend:
      plt.legend(['first e- beam'])
    optstat(kstat)

  elif key == "fdf":

    kstat = getstat()
    #optstat(0)
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if select == '!':
      select = "abs(" + str(x) + "-xobs)<1.e-9"
    if plopt == '!': plopt = plopt='prof'

    hcopy1d('h148000','HbunFd',scalex=scalee,reset=1)
    nproj1('n30','ener','spec',select,scalee,1.e-6,idh='HbunFd')

    if Tit == '!':
      if Wcir:
        Tit = "Incoh. mean flux-density through pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
      else:
        Tit = "Incoh. mean flux-density through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
      #endif
    #endif

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
      #endif
    #endif

    hplot1d('HbunFd',plopt,Tit,xTit,yTit)
    #optstat(kstat)

  elif istokefdf >= 0:
    kstat = getstat()
    #optstat(0)
    sstok = str(istokefdf)
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if select == '!':
      select = "abs(" + str(x) + "-xobs)<1.e-9 and abs(" +\
      str(y) + "-yobs)<1.e-6 and abs(" + str(z) +"-zobs)<1.e-6"
      select = "nel == 1"
    if plopt == '!': plopt = plopt='prof'
    hist = "HbunS" + sstok + "Fd"
    hcopy1d('h148000',hist,scalex=scalee,reset=1)
    nproj1('n30','ener','spec',select,scalee,1.e-6,idh=hist)
    if Tit == '!': Tit = "Incoh. mean flux-density of S" + sstok +"\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(x,y,z)
    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    hplot1d(hist,plopt,Tit,xTit,yTit)
    #optstat(kstat)

  elif istokefd >= 0:
    sstok = str(istokefd)
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if select == '!':
      select = "ne==1 and abs(" + str(x) + "-xobs)<1.e-9 and abs(" +\
      str(y) + "-yobs)<1.e-6 and abs(" + str(z) +"-zobs)<1.e-6"
      select = "nel == 1"
    if plopt == '!': plopt = plopt='hist'
    hist = "HbunS" + sstok + "Fd1"
    hcopy1d('h148000',hist,scalex=scalee,reset=1)
    nproj1('n30','ener','spec',select,scalee,1.e-6,idh=hist)
    if Tit == '!': Tit = "Single electron flux-density of S" + sstok +"\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(x,y,z)
    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    hplot1d(hist,plopt,Tit,xTit,yTit)

  elif key == "fd":
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if select == '!':
      select = "ne==1 and abs(" + str(x) + "-xobs)<1.e-9 and abs(" +\
      str(y) + "-yobs)<1.e-6 and abs(" + str(z) +"-zobs)<1.e-6"
      select = "nel == 1"
    if plopt == '!': plopt = plopt='hist'
    hcopy1d('h148000','HbunFd1',scalex=scalee,reset=1)
    nproj1('n30','ener','spec',select,scalee,1.e-6,idh='HbunFd1')
    if Tit == '!': Tit = "Single electron flux-density\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(x,y,z)
    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    hplot1d('HbunFd1',plopt,Tit,xTit,yTit)

  elif key == "zizpi":

    nplot('n30',"zi:zpi",select,weights,plopt,legend,1.e3,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xi)
    if xTit == '!': xTit = "z [mm]"
    if yTit == '!': yTit = "z' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "ei":

    if plopt == '!': plopt = 'hist'
    if select == '!': select = 'iene == 1 and isou == 1'

    #sei = "ei-" + str(eini)
    sei = "ei-" + str(Webea)
    nproj1('n30',sei,1.,select,1000.,1.,100,'Heibun')

    if Tit == '!': Tit = "E-spread of {:.3f} GeV beam at x={:.3g}m".format(eini,xi)
    if xTit == '!': xTit = "E [keV]"
    if yTit == '!': yTit = "$N_{e}$"

    hplot1d('Heibun',plopt,Tit,xTit,yTit)

  elif key == "ee":

    if plopt == '!': plopt = 'hist'
    if select == '!': select = 'iene == 1 and isou == 1'

    sei = "ee-" + str(eini)
    nproj1('n30',sei,1.,select,1000.,1.,100,'Heebun')

    if Tit == '!': Tit = "E-spread of {:.3f} GeV beam at x={:.3g}m".format(eini,xe)
    if xTit == '!': xTit = "E [keV]"
    if yTit == '!': yTit = "$N_{e}$"

    hplot1d('Heebun',plopt,Tit,xTit,yTit)

  elif key == "xbun":

    if plopt == '!': plopt = 'hist'
    if select == '!': select = 'iene == 1 and isou == 1'

    xmn =  n30.xbun.min()
    xmx =  n30.xbun.max()

    if xmx - xmn < 0.001:
      scalex = 1.e6
      if xTit == '!': xTit = "x " + TeX_mum
    elif xmx - xmn < 1.:
      scalex = 1.e3
      if xTit == '!': xTit = "x [mm]"
    else:
      scalex = 1.
      if xTit == '!': xTit = "x [m]"
    #endif xmx - xmn

    istat = nproj1('n30',"xbun",1.,select,scalex,1.,100,'Hxbun')

    if Tit == '!': Tit = "Long. distribution of electrons"
    if yTit == '!': yTit = "$N_{e}$"

    hplot1d('Hxbun',plopt,Tit,xTit,yTit)

  elif key == "yiypi":

    nplot('n30',"yi:ypi",select,weights,plopt,legend,1.e3,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xi)
    if xTit == '!': xTit = "y [mm]"
    if yTit == '!': yTit = "y' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "zpiypi":

    nplot('n30',"zpi:ypi",select,weights,plopt,legend,1.e6,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xi)
    if xTit == '!': xTit = "z' [" + TeX_murad + "]"
    if yTit == '!': yTit = "y' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "ziyi":

    nplot('n30',"zi:yi",select,weights,plopt,legend,1.e3,1.e3)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xi)
    if xTit == '!': xTit = "z [mm]"
    if yTit == '!': yTit = "y [mm]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "zezpe":

    nplot('n30',"ze:zpe",select,weights,plopt,legend,1.e3,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xe)
    if xTit == '!': xTit = "z [mm]"
    if yTit == '!': yTit = "z' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "yeype":

    nplot('n30',"ye:ype",select,weights,plopt,legend,1.e3,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xe)
    if xTit == '!': xTit = "y [mm]"
    if yTit == '!': yTit = "y' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "zpeype":

    nplot('n30',"zpe:ype",select,weights,plopt,legend,1.e6,1.e6)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xe)
    if xTit == '!': xTit = "z' [" + TeX_murad + "]"
    if yTit == '!': yTit = "y' [" + TeX_murad + "]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "zeye":

    nplot('n30',"ze:ye",select,weights,plopt,legend,1.e3,1.e3)
    if Tit == '!': Tit = "Phasespace at x={:.3g}m".format(xe)
    if xTit == '!': xTit = "z [mm]"
    if yTit == '!': yTit = "y [mm]"
    if not isame: txyz(Tit,xTit,yTit)

  elif key == "?":

    print("\n\nPredefined keywords:\n")

    print("ziyi\n\
    zpiypi\n\
    zizpi\n\
    yiypi\n\
    zeye\n\
    zpeype\n\
    zezpe\n\
    yeype\n\
    xbun (position in bunch according to phase)\n\
    distf (distribution of flux-density)\n\
    dists0 (distribution of S0)\n\
    dists1 (distribution of S1)\n\
    dists2 (distribution of S2)\n\
    dists3 (distribution of S3)\n\
    distp (distribution of power-density)\n\
    scatf (scatter plot of flux-density)\n\
    scats0 (scatter plot of S0)\n\
    scats1 (scatter plot of S1)\n\
    scats2 (scatter plot of S2)\n\
    scats3 (scatter plot of S3)\n\
    scatp (scatter plot of power-density)\n\
    pvint (vertically integrated  power-density)\n\
    ei (initial beam energy)\n\
    ee (final beam energy)\n\
    fd (flux-density spectrum of single beam electron for zobs =  wselz*1000.  mm and yobs =  wsely*1000  mm)\n\
    fdf (flux-density spectrum of multi-particle beam for zobs =  wselz*1000.  mm and yobs =  wsely*1000  mm)\n\
    fdfdf (flux-density spectra fd and fdf for zobs =  wselz*1000.  mm and yobs =  wsely*1000  mm)\n\
    s0d, s1d, s2d, s3d, s0df, s1df, s2df, and s3df (dito for Stokes vectors)\n\
    f (flux through pinhole)\n\
    s0 (dito for Stokes vector S0)\n\
    s1 (dito for Stokes vector S1)\n\
    s2 (dito for Stokes vector S2)\n\
    s3 (dito for Stokes vector S3)\n"\
    )

  elif key == "f":
    kstat = getstat()
    #optstat(0)
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if plopt == '!': plopt = plopt='prof'
    hist = 'HbunF'
    hcopy1d('h48000',hist,scalex=scalee,reset=1)
    if select == '!': select = ''
    nproj1('n30','ener','spec',select,scalee,pina,idh=hist)

    if Tit == '!':
      if Wcir:
        Tit = "Incoh. flux through pinhole (R={:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
      else:
        Tit = "Incoh. flux through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
      #endif
    #endif

    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW'
      #endif
    #endif

    hplot1d(hist,plopt,Tit,xTit,yTit)
    #optstat(kstat)

  elif istokef >= 0:
    kstat = getstat()
    #optstat(0)
    sstok = str(istokef)
    scalee=1.
    if xTit == '!': xTit = TeX_egammaev
    if select == '!': select = ""
    if plopt == '!': plopt = plopt='prof'
    hist = "HbunS" + sstok + "F"
    hcopy1d('h48000',hist,scalex=scalee,reset=1)
    nproj1('n30','ener','spec',select,scalee,pina,idh=hist)
    if Tit == '!':
      if Wcir:
        Tit = "Incoh. flux of S" + sstok + " through pinhole (R={:.3f}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
      else:
        Tit = "Incoh. flux of S" + sstok + " through pinhole ({:.3g}mm x {:.3g}mm)\nat x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
    if yTit == "!":
      if Kcurr == 0:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        yTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW'
    hplot1d(hist,plopt,Tit,xTit,yTit)
    #optstat(kstat)

  elif idiststo == 4:
    scalex=1000.; scaley=1000.
    if select == '!':
      #select = "iene == " + str(Wiesel)
      select = "ener == " + str(Wesel)
      sun = "eV"; eg = Wesel
      if Tit == '!': Tit = "Incoh. mean flux-density\nat x={:.3g}m ".format(x) + TeXforegammaeq + str(eg) + sun
    else:
      if Tit == '!': Tit = "Incoh. mean flux-density\nat x={:.3g}m".format(x) + " for " + select
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    hcopy2d('h11000','HDist',Tit,scalex,scaley,reset=1,overwrite=True)
    nproj2('n30','zobs:yobs','spec',select,scalex,scaley,1.e-6,idh='HDist')
    hplot2d('HDist',tit=Tit,xtit=xTit,ytit=yTit,ztit=zTit)

  elif idiststo == 10:
    scalex=1000.; scaley=1000.
    if select == '!':
      select = ''
      if Tit == '!': Tit = "Power-density\nat x={:.3g}m ".format(x)
    else:
      if Tit == '!': Tit = "Power-density\nat x={:.3g}m".format(x) + " for " + select
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = 'W/mm$^{2}$'
    hcopy2d('h11000','HDist',Tit,scalex,scaley,reset=1,overwrite=True)
    nproj2('n30','zobs:yobs','power',select,scalex,scaley,1.e-6,idh='HDist')
    hplot2d('HDist',tit=Tit,xtit=xTit,ytit=yTit,ztit=zTit)

  elif idiststo == 9:
    if select == '!':
      #select = "iene == " + str(Wiesel)
      select = "ener == " + str(Wesel)
      sun = "eV"; eg = Wesel
      if Tit == '!': Tit = "Incoh. mean flux-density\nat x={:.3g}m ".format(x) + TeXforegammaeq + str(eg) + sun
    else:
      if Tit == '!': Tit = "Incoh. mean flux-density\nat x={:.3g}m".format(x) + " for " + select
    scalex=1000.; scaley=1000.
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    nplot('n30','zobs:yobs',select,'spec',select,
          scalex=scalex,scaley=scaley,scalez=1.e-6)
    if not isame: txyz(Tit,xTit,yTit,zTit)
  #endif key

  elif idiststo < 4:
    scalex=1000.; scaley=1000.
    if select == '!':
      #select = "iene == " + str(Wiesel)
      select = "ener == " + str(Wesel)
      sun = "eV"; eg = Wesel
      if Tit == '!': Tit = "Incoh. S" + str(idiststo) + "\nat x={:.3g}m ".format(x) + TeXforegammaeq + str(eg) + sun
    else:
      if Tit == '!': Tit = "Incoh. S" + str(idiststo) + "\nat x={:.3g}m".format(x) + " for " + select
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
    hcopy2d('h11000','HDist',Tit,scalex,scaley,reset=1,overwrite=True)
    stok = "s" + str(idiststo)
    nproj2('n30','zobs:yobs',stok,select,scalex,scaley,1.e-6,idh='HDist')
    hplot2d('HDist',tit=Tit,xtit=xTit,ytit=yTit,ztit=zTit)

  elif idiststo in [5,6,7,8]:
    scalex=1000.; scaley=1000.
    if select == '!':
      #select = "iene == " + str(Wiesel)
      select = "ener == " + str(Wesel)
      sun = "eV"; eg = Wesel
      if Tit == '!': Tit = "Incoh. S" + str(idiststo-5) + "\nat x={:.3g}m ".format(x) + TeXforegammaeq + str(eg) + sun
    else:
      if Tit == '!': Tit = "Incoh. S" + str(idiststo-5) + "\nat x={:.3g}m".format(x) + " for " + select
    #endif
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = TeX_Ngamma + '/s/' + str(bw) + ' %BW/mm$^{2}$'
      #endif
    stok = "s" + str(idiststo-5)
    nplot('n30','zobs:yobs',select,stok,select,
          scalex=scalex,scaley=scaley,scalez=1.e-6)
    if not isame: txyz(Tit,xTit,yTit,zTit)

  elif idiststo == 11:
    scalex=1000.; scaley=1000.
    if select == '!':
      select = ''
      if Tit == '!': Tit = "Total power-density\nat x={:.3g}m ".format(x)
    else:
      if Tit == '!': Tit = "Total power-density\nat x={:.3g}m".format(x) + " for " + select
    xTit = "z [mm]"
    yTit = "y [mm]"
    if zTit == "!":
      if Kcurr == 0:
        zTit = 'W/mm$^{2}$/' + str(int(Wcurr*1000.+0.5)) + "mA"
      else:
        zTit = 'W/mm$^{2}$'
    nplot('n30','zobs:yobs',select,'power',select,
          scalex=scalex,scaley=scaley,scalez=1.e-6)
    if not isame: txyz(Tit,xTit,yTit,zTit)
  #endif key

  wave_title('default')

  LastPlot = ['nbeam',key,select,plopt]
#enddef nbeam()

def tobs1():


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  x = Wselx; y = Wsely*1000.; z = Wselz*1000.
  Tit = "\nx={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(x,y,z)

  return Tit

#enddef printpinhole():
def tpinhole():


  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

#+seq,mshimportsind.
# +PATCH,//WAVES/PYTHON
# +KEEP,statusglobind,T=PYTHON.
  global Istatus, WarningText, ErrorText, Gdebug

  # Histograms and Ntuples
  global H1h, H1hh, H2h, H2hh, H1, H2, H1head, H2head, H1HLast, Nhead, Ntup, \
  Nctup, Nh1, Nh2, Nntup, Nnctup, Hdir, Ndir, Kdir, Cdir, Fdir, \
  H1Last, H2Last, NLast, H1h, H2h, N, Nct, Ind, IndLast, \
  Nmin, Nmax, Nmean, Nrms, Nxopt, Nyopt, Nlook, Nsum, \
  TpdS, Tdf, Tfig, Tax, Tax3d, Tax2d , H1ind, H2ind, Ncind, \
  H1ILast, NiLast, NWeightLast,NSelectLast, NVarlisLast, H1I, H2I, H2ILast, Ni, NctI, Nind, Nsel, Nlines, Ncolon, \
  FitPar, FitFit, FitSig, FitChi2ndf, FitNdf, FitChi2Prob,Figman,TnpFloat64,Tnpcmpl128, \
  NxHbook2,NyHbook2
#+KEEP,plotglobind,T=PYTHON.
#*CMZ :          28/09/2019  14.39.13  by  Michael Scheer
  global MPLmain, MPLmaster, Nfigs,Figgeom, Figgeom2, FiggeomR, FiggeomL, XtermGeo, Figs,Fig,Ax,\
  Fig1,Ax1,Fig6,Ax6,Fig2,Ax2,Fig7,Ax7,Fig3,Ax3,Fig8,Ax8, Figgeoms, \
  Fig4,Ax4,Fig9,Ax9,Fig5,Ax5,Fig10,Ax10,\
  Screewidth, Screenheight, ScaleSizeX, ScaleSizeY, \
  FirstConsole, Console, Igetconsole,Klegend, Fwidth, Fheight, Fxoff, Fyoff, \
  Kfig, Kax, Ihist,Iprof, Imarker, Ierr,Inoerr, Isurf, Iinter, Isame, Itight, IsameGlobal, Iline, CMap, Cmap, Tcmap, Surfcolor, Cmaps, \
  Iplotopt, Ispline, Kecho, Kdump,Kpdf, Ndump,Npdf, Legend, \
  Kplots,Nwins, Zones, Kzone, Nxzone, Nyzone, Zone, Axes, Icmap, \
  Mode3d,Mode3D, Mode2d,Mode2D, CanButId, CanButIds, \
  MarkerSize, MarkerType, MarkerColor, \
  Markersize, Markertype, Markercolor, \
  Fillstyle, FillStyle, \
  Textcolor, WaveFilePrefix,WaveDump, \
  LineStyle, LineWidth, LineColor, \
  Linestyle, Linewidth, Linecolor, \
  Author, \
  Tightpad, Xtightpad,Ytightpad, ColorbarPad,\
  LeftMargin,RightMargin,TopMargin,BottomMargin, Xspace, Yspace, \
  Histcolor, Histedgecolor, Histbarwidth, Kdate, Kfit, Kstat, YTitle, YGTitle,x_of_xlab,y_of_xlab,x_of_ylab,y_of_ylab, Ygtitle, \
  Icont3d, Iboxes, Inoempty, Iclosed,Itrisurf, Iscatter, Iscat3d, Iscat2d, \
  Ifill1d, TitPad, Xtitle, Ytitle, \
  Gtit,Xtit,Ytit,Ztit,Ttit,Ptit,Colors, Surfcolors,Linestyles, Markertypes, \
  LexpX,LexpY,LexpRot,LexpPow,\
  GtitFontSize,Titfontsize,Atitfontsize,Axislabelsize,Textfontsize,Datefontsize,\
  Statfontsize, Axislabeldist, Axislabeldist3d, Axisdist, Axisdist3d, \
  XFit, YFit, Xfit, Yfit,Ystat, YStat, \
  GtitFontSize,TitFontSize,AtitFontSize,AxisLabelSize,TextFontSize,DateFontSize,\
  StatFontSize, AxisLabelDist, AxisLabelDist3d, AxisTitleDist, AxisTitleDist3d, \
  AtitFontSize3d, Atitfontsize3d, NXtick,NXtick3d, Nxtick,Nxtick3d, Ktitles,  Dummy,\
  ZoomXmin,ZoomXmax, ZoomYmin, ZoomYmax,ZoomZmin,ZoomZmax,\
  Tdate, TdateOv, Trun, TrunOv, Icallfromoverview,\
  LogX,LogY, LogZ, NxBinMax, Khdeleted, Waveplot, \
  Mrun, Mcomment, Mdate, ROFx, Rofy, Hull2D,Hull3DList,THull3D,Hull3D, Kgrid, KxAxis,KyAxis,KzAxis,Kbox, \
  FillColor,WisLinux,Ishow,Sepp,Backslash,Kcolorbar,kcolorbar
#+PATCH,//WAVES/PYTHON
#+KEEP,vecglobind,T=PYTHON.

  global VsortX, VsortY, VoptX, VoptY, VsplX, VsplY, Vspl1, Vspl2, VsplI, \
  VsplCoef, Nspline,Ninter, Nfitxy, Nfitint, Vxint, Vyint, SplineMode, \
  VxyzX,VxyzY,VxyzZ,Tnpa,Tnone,VxyzE

#+KEEP,nxyzglobind,T=PYTHON.
#*CMZ :          29/09/2019  11.11.01  by  Michael Scheer
  global N1, N2, N3, N4, N5, N6, N7,N8,N9,Nv, Nx, Nxy, Nxyz


  ipin = Wipin
  pinx = Wpinx
  piny = Wpiny * 1000.
  pinz = Wpinz * 1000.
  pinw = Wpinw * 1000.
  pinh = Wpinh * 1000.
  pinr = Wpinr * 1000.

  if Wpinr: pina = 3.141592653590 * Wpinr**2
  else: pina = Wpinw * Wpinh

  x = Wselx; y = Wsely*1000.; z = Wselz*1000.
  bw = Wbw * 100.
  ipin = Wipin

  bw = Wbw * 100.
  icbrill = int(Wicbr)

  x = Wselx; y = Wsely*1000.; z=Wselz*1000.

  if Wcir:
    Tit = "\nR={:.3g}mm), x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinr,pinx,piny,pinz)
  else:
    Tit = "\nW={:.3g}mm, H={:.3g}mm, x={:.3g}m, y={:.3g}mm, z={:.3g}mm".format(pinw,pinh,pinx,piny,pinz)
  #endif Tit == '!'

  return Tit

#enddef printpinhole():

def get_wave_code():
  global Wcode
  return Wcode
#enddef get_wave_code()

def readnamppho(fil='ampgenpho.pho'):
#  namppho = ncread("namppho","igam:iele:iegam:iebeam:ebeam:g:egam:x:y:z:ty:tz:s0:s1:s2:s3:s4",fil)
  namppho = ncread("namppho","egam:x:y:z:ty:tz:s0:s1:s2:s3:g",fil)

def readnampele(fil='ampgenpho.elc'):
  nampele = ncread("nampele","i:e:y:z:yp:zp",fil)

#---------------------------------------------------------
nzy = nyz
nbzby = nbybz
nzpyp = nypzp
wavetitle = wave_title
owf = mhb_to_pylist
wcode = get_wave_code
# end of mhb_to_pylist in waveplot

def startgui(): print("Suggestion: Preceed to pmenu()")
def start(): print("Suggestion: Preceed to startgui()")
Debug = 0
Gdebug = 0

#begin of waves

global WAVEPATH, WAVESPATH,Sepp

pwd = os.getcwd()

global WisLinux

if System.upper() == 'LINUX' or System.upper() == 'MINGW':
  WisLinux = 1
  Sepp = '/'
else:
  Sepp = '\\'
#endif

try:
  WAVEPATH = os.environ['WAVE']
except:
  wtest = os.path.split(pwd)
  WAVEPATH = wtest[0]
  #print("\n*** Warning in waves.py: Environment variable WAVE is not defined ***")
  #print("*** Assuming ",WAVEPATH)
#endtry

if not os.path.isdir(WAVEPATH):
  print("*** Error in waves.py: Environment variable WAVE is not pointing to a directory ***")
  print("*** This variable denotes the directory, where WAVE is installed ***")
  quit()
#endif not os.path.isdir(WAVEPATH)

if os.path.isdir(WAVEPATH + "/waves"):
  WAVESPATH = WAVEPATH + "/waves"
  sys.path.append(WAVESPATH + "/python")
  WisLinux = 1
elif os.path.isdir(WAVEPATH + Sepp + "waves"):
  WAVESPATH = WAVEPATH + Sepp + "waves"
  sys.path.append(WAVESPATH + Sepp + 'python')
elif os.path.isdir(WAVEPATH + "/python"):
  sys.path.append(WAVEPATH + "/python")
  WisLinux = 1
elif os.path.isdir(WAVEPATH + Sepp + 'python'):
  sys.path.append(WAVEPATH + Sepp + 'python')
#endif os.path.isdir(WAVEPATH + "/waves")


def Getline(Fwvs):
  global Debug

  line = getline(Fwvs)

  if Debug > 0: print(line)

  line = line.upper()

  return line #-----------------------------------------------------

def getline(Fwin):
  global Debug

  ivalid = 0
  while ivalid == 0:
    line = Fwin.readline()
    if Debug > 0: print(line)
    line = line.strip()
    if len(line) > 0:
      c = list(line)
      if c[0] != 'EOF':
        ivalid = -1
      elif c[0] != '*':
        ivalid = 1
    #endif len(line) > 0

  return line #----------------------------------------------------------

def getlineI(Fwin):
  global Debug

  sl = getline(Fwin)
  iint = int(sl)

  if Debug > 0:
    print(sl)

  return iint #----------------------------------------------------

def getlineR(Fwin):
  global Debug

  sl = getline(Fwin)
  rint = float(sl)

  if Debug > 0:
    print(sl)

  return rint #-------------------------------------------------

def _check_wave_in(caller='unknown'):

  scom = WAVEPATH + Sepp + 'bin' + Sepp + 'wave_check_wave_in.exe'
  istat = os.system(scom)

  if istat:
    istat = -9
  else:
    ft = open('wave_in.tst','r')
    istat = int(ft.readline().strip())
    ft.close()
  #endif

  return istat

def readwavein():

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  DictVars = {}

  istat = _check_wave_in(caller='readwavein')

  if istat == -9:
    sysprint("*** Error in readwavein: Failed to run wave_check_wave_in.exe")
  elif istat == -1:
    Wexit("*** Error in readwavein: Bad file wave.in, check namelist $WAVES or copy older input file (e.g. wave.in.bck) to wave.in ***")
  #endif

  fo = open('wave.in.bck','w')
  Fwin = open(FWAVEIN,'r')

  #Start
  Nwavein = 0
  Wavein = []
  WaveinO = []

  Debug = 0

  iiwaves = 0
  iewaves = 0

  #reakpoint()
  #Debug = 1
  for line in Fwin:

    if Debug > 0:
      print(Nwavein,":",line)

    fo.write(line)
    WaveinO.append(line)

    #            0         1       2     3      4         5     6  7     8
    hline = ['blanks','varnam','varval','','linetype','vartype',0,'','varvalo']

    pure = line.strip()
    lline = line.rstrip()
    lenblank = len(lline) - len(pure)

    i=0
    hline[0]=''
    while i < lenblank:
      hline[0] = hline[0] + ' '
      i+= 1

    if len(pure) == 0:
      hline[0] = line
      hline[4] = 'b'
    elif pure[0] == '!' or pure[0] == '*':
      hline[0] = line
      hline[4] = 'c'
    else:

      words = line.split()

      hline[6] = Nwavein

      if pure[0] == '$':

        #namelist line

        if words[0].lower() == '$waves': iiwaves = 1

        hline[0] = line
        hline[4] = 'n'

        if words[0].lower() == '$end':
          hline[4] = 'e'
          if iiwaves == 1: iewaves = 1
          else: iiwaves = 0
        #endif

      else:

        varlin = pure.split('!')

        if len(varlin) > 1: hline[7] = varlin[1]

        words = varlin[0].split('=',1)
        varnam = words[0].strip()
        varnam = varnam.upper()

        hline[1] = varnam

        if Debug > 1:
          print(varnam)

        try:
          varval = words[1].strip()
        except:
          print("*** Break in readwavein ***")
          breakpoint()
        #endtry

        if varval[0] == "'" or varval[0] == '"':
          hline[4] = 'v'
          hline[5] = 'C' #character string
          varval = varval[1:-1]
        else:
          varval = varval.lower()
          hline[4] = 'v'
          hline[5] = 'I'
          if re.search('\\' + '(',varval):
            hline[5] = 'CMPLX'
            if re.search('D',varval):
              hline[5] = 'DCMPLX'
              hline[5] = re.sub('d','e',hline[4])
          elif re.search('\\' + '.',varval):
            hline[5] = 'R'
            if re.search('D',varval):
              hline[5] = 'D'
              hline[5] = re.sub('d','e',hline[5])
            #endif
          #endif
        #endif

        hline[2] = varval
        hline[8] = varval

        DictVars[varnam] = Nwavein

    #endif len(pure) == 0

    Wavein.append(hline)
    Nwavein = Nwavein+1
  # endfor

  fo.close()
  Fwin.close()

  if iewaves != 1:
    Wexit("*** Error in readwavein: Bad file wave.in, check namelist $WAVES or copy older input file (e.g. wave.in.bck) to wave.in ***")

  for i in range(Nwavein):
    if Wavein[i][1] == 'IPIN':
      if int(Wavein[i][2]) == 0:
        for j in range(i,Nwavein):
          if Wavein[j][1] == 'IPINHV' or \
          Wavein[j][1] == 'IPINWV' or \
          Wavein[j][1] == 'IPINRV':
            Wavein[j][2] = '1'
          #endif Wavein[j][1] == 'IPINHV'
        #endfor j in range(i,Nwavein)
      elif int(Wavein[i][2]) == 3:
        for j in range(i,Nwavein):
          if Wavein[j][1] == 'IPINCIRC':
            if int(Wavein[j][2]) != 0 :
              Wavein[j][2] = 0
              for k in range(j,Nwavein):
                if Wavein[k][1] == 'IPINHV': Wavein[k][2] = 1
                if Wavein[k][1] == 'IPINWV': Wavein[k][2] = 1
                if Wavein[k][1] == 'IPINRV': Wavein[k][2] = 0
              #endfor k in range(j,Nwavein)
            else:
              for k in range(j,Nwavein):
                if Wavein[k][1] == 'IPINHV': Wavein[k][2] = 0
                if Wavein[k][1] == 'IPINWV': Wavein[k][2] = 0
                if Wavein[k][1] == 'IPINRV': Wavein[k][2] = 1
              #for k in range(j,Nwavein)
          #endif Wavein[j][1] == 'IPINHV'
        #endfor j in range(i,Nwavein)
      #endif int(Wavein[i][2]) == 0
    #endif Wavein[i][1] == 'IPIN'
  #endfor i in range(Nwavein)

  sysprint(" ")
  sysprint("--- wave.in read ---")
  sysprint(" ")

#---------------------------------------- end readwavein

def debug(kmenu=None,kitem=None):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  pass
#  print("\n\n debug::kmenu,kitem",kmenu,kitem,SMitem[kmenu])
#  print("\n\n debug::kmenu,kitem",kmenu,kitem)
#enddef debug(kmenu,kitem)

global ReliefBd
ReliefBd=2
global ReliefButBd
ReliefButBd=5

def get_menu_depth(kmenu):
  global Wmenu
  depth = 0
  while kmenu > 0:
    #print(Wmenu[kmenu])
    kmenu = Wmenu[kmenu][2][1]
    depth += 1
  #endwhile
  return depth
#enddef get_menu_depth(kmenu)

def pmenu_update(kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  Imenu = kmenu
  if kmenu == -1:
    pass
  else:
    # The stupidest way to refresh the menu
    try:
      PMenuGeo[Imenu] = Pmenu[Imenu].geometry()
      Pmenu[Imenu].destroy()
    except: pass
    pmenu(Imenu)
    #endtry
  #endif kmenu == -1
  pass
#def pmenu_update(kmenu)

def MenuKeyPress(event,kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  print("*** MenuKeyPress:",event,kmenu)

def SelectButton(kselect,kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps


  #print("SelectButton: ",kselect," ",kmenu)

  i = 0
  iselect = -1

  menu = Wmenu[kmenu]

  i = 5
  while i < menu[0]:

    if menu[i] == 'MAPPING' \
    or menu[i] == 'TOGGLE' \
    or menu[i] == 'BONDING' :

      iselect += 1

      if iselect == kselect:

        #reakpoint()
        jitemv = i - 1

        if menu[i] == 'TOGGLE':

          ivar = menu[i+2]
          ivet = Variables[ivar][5]
          iselect = ivar

          if ivet: continue

          Variables[ivar][3] = Variables[ivar][1]

          if Variables[ivar][1] == '1': Variables[ivar][1] = '0'
          else: Variables[ivar][1] = '1'

        else:

          imap = menu[i+1]
          ivet = MappingVeto[imap]
          jitemv = i - 1

          if ivet: continue

          Mapping[imap][4] = Mapping[imap][2]

          if Mapping[imap][2]:
            Mapping[imap][2] = 0
          else:
            Mapping[imap][2] = 1
          #endif Mapping[imap][2]

        #endif menu[i] == 'VARIABLE' or menu[i] == 'TOGGLE'
        break
      #endif iselect == kselect
    #endif VARIBLE...BONDING
    i += 1
  #end while i < Wmenu[kmenu][0]

  CheckAll(kmenu,jitemv,iselect)
def MenuEnter(ev,kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  if kmenu < 0: return

  Nsitem = -1
  if kmenu >= 0 and kmenu < len(SMitem):
    Imenu = kmenu
    Nsitem = SMitem[Imenu][0]
  #endif kmenu >= 0 and kmenu < len(SMitem)

def ToggleVar(kmenu,kitem,kvar):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps


  Debug = 0

  typ = Wmenu[kmenu][kitem+1]

  if typ == 'BONDING':

    mapp = Mapping[kvar]
    istat = Mapping[kvar][2]

    if istat == 1:
      i=0
      while i < mapp[5]:
        ivar = Mapping[kvar][7+i*3]
        var = Variables[ivar]
        Variables[ivar][3] = Variables[ivar][1]
        if Debug > 1: print(i," ",ivar," ",var)
        if var[2] == 'C': Variables[ivar][1] = ''
        else: Variables[ivar][1] = '0'
        i+=1
      #endwhile i <= Mapping[kvar][5]
      Mapping[kvar][4] = Mapping[kvar][2]
      Mapping[kvar][2] = 0
    else:
      i=0
      while i < Mapping[kvar][5]:
        ivar = Mapping[kvar][7+i*3]
        var = Variables[ivar]
        Variables[ivar][3] = Variables[ivar][1]
        val = Mapping[kvar][8+i*3]
        if Debug > 1: print(i," ",ivar," ",var," ",val)
        Variables[ivar][1] = val
        i+=1
      #endwhile i <= Mapping[kvar][5]:
      Mapping[kvar][4] = Mapping[kvar][2]
      Mapping[kvar][2] = 1
    #endif istat == 1:

  elif typ == 'MAPPING':

    istat = Mapping[kvar][2]

    if istat == 1:
      i=0
      Mapping[kvar][4] = Mapping[kvar][2]
      Mapping[kvar][2] = 0
    else:
      i=0
      while i < Mapping[kvar][5]:
        ivar = Mapping[kvar][7+i*3]
        var = Variables[ivar]
        Variables[ivar][3] = Variables[ivar][1]
        val = Mapping[kvar][8+i*3]
        if Debug > 1: print(i," ",ivar," ",var," ",val)
        Variables[ivar][1] = val
        i+=1
      #endwhile i <= Mapping[kvar][5]:
      Mapping[kvar][4] = Mapping[kvar][2]
      Mapping[kvar][2] = 1

    #endif istat == 1:

  elif typ == 'TOGGLE':

    Variables[kvar][1] = str(Variables[kvar][1])
    Variables[kvar][3] = Variables[kvar][1]

    if Variables[kvar][1] == '0':
      Variables[kvar][1] = '1'
    else:
      Variables[kvar][1] = '0'
    #endif Variables[kvar][1] == '0':

  else: print("*** Error in ToggleVar: Unknown keyword: ",typ)
  #endif typ == 'TOGGLE':

  if typ == 'MAPPING' or typ == 'BONDING':
    ivar = abs(Mapping[kvar][1][1])
    var = Variables[ivar]
    var[3] = var[1]
    var[1] =  str(Mapping[kvar][2])
  #endif typ == 'MAPPING' or typ == 'BONDING'

  CheckAll(kmenu,kitem,kvar)

  Debug = 0

  if 1: # Fake intendations
    Lmitem = 1
#    print("Kmitem",Kmitem," ",SMitem[kmenu][Kmitem])
#focuskvar2{
    Debug = 0


    if Lmitem == 1:
        ew = 0
    #endif Lmitem == 1:

    if Debug > 1:
      print("\n focuskvar2: \n kmenu, kvar, FIOitem: ",kmenu," ",kvar," ",FIOitem)
      print("Wmenu[kmenu]: \n",Wmenu[kmenu])
      print("ew: ",ew,"\n")
    #endif Debug > 1:

    if Lmitem == 0: CheckButtons()

#    typ = SMitem[kmenu][kitem]
#    if type(typ) == list and typ[1] == 'MENU':
#      typ[0].configure(fg='yellow')

    i = 1
    while i < len(SMitem[kmenu]):

      widg = SMitem[kmenu][i][0]
      #if widg == 0: break

      if widg.winfo_exists() == 0:
        i+= 1
        continue
      #endif widg.winfo_exists() == 0

      typ = SMitem[kmenu][i][1]

      if Debug > 0: print("FocusIn2: i, widg, typ: ",i," ",widg," ",typ)

      if typ == 'OkButton' \
      or typ == 'VARIABLE' \
      or typ == 'MENU' \
      or typ == 'HelpButton':
        i+= 1
        continue
      #endif typ == 'OkButton'

      if widg == ew:
        Kmitem = i
      #endif widg == ew:

      if typ == 'MAPPING' or typ == 'BONDING':

        imap = SMitem[kmenu][i][2]
        mapp = Mapping[imap]
        istat = mapp[2]
        iveto = MappingVeto[imap]
        fgcol = F_color
        reli = RAISED

        if iveto:
          bgcol = Deselect_color
          fgcol = Vfgcol
        else:
          if istat:
#            fgcol = Hlcol
            bgcol = Select_color
            reli = SUNKEN
          else:
            bgcol = Deselect_color
          #endif istat:
        #endif iveto:

        widg.configure(fg=fgcol,bg=bgcol,relief=reli)
      elif typ == 'TOGGLE':

        ivar = SMitem[kmenu][i][2]
        if Debug > 1: print("ivar: ",ivar)
        var = Variables[ivar]

        if Debug > 1: print(Variables[ivar])

        iveto = var[5]
        fgcol = F_color

        bgcol = Deselect_color
        reli = RAISED
        if var[1] == '1':
          bgcol = Select_color
          reli = SUNKEN
        #endif var[1] == '1':

        if iveto:
          fgcol = Vfgcol
        #endif iveto:

        if Debug > 1:
          print(kmenu," ",ivar," ",Variables[ivar])
          print(fgcol," ",bgcol," ",reli)
        #endif Debug > 1:

        widg.configure(relief=reli, \
        bg = bgcol, \
        activebackground = bgcol,\
        highlightbackground = bgcol \
        )

      else:
        print("*** Error in FocusIn/Out: Unknown typ: ",typ)
      #endif typ == 'MAPPING' or typ == 'BONDING':

      i+= 1
    #endwhile i <= Nmitem:
    Debug = 0
#}focuskvar2
    Lmitem = 0
  #endif 1:

  pmenu(kmenu) # to refresh menu by brute force

#endif ToggleVar(kmenu,kitem,kvar):

def DestroyMenu():
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  Pmenu[Imenu].destroy()
  SMitem[Imenu] = []
  SMexist[Imenu] = 0
  Pmenu[Imenu] = None
  Imenu = Wmenu[Imenu][2][1]

  if Imenu == -1 or Pmenu[Imenu] != None:
    pmenu_update(Imenu)

  pass
#enddef DestroyMenu()

def pmenu(kmenu):
  # Sets up the menu kmenu. The colors for all widgets are preset here,
  # however, they are overwritten in FocusIn(...), which is triggered for each
  # widget at the end of pmenu(kmenu)

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  global \
  T_color,Eb_color,F_color,Veto_color,Passiv_color,Bg_color,B_color,\
  Select_color,Select_color,Select_color,Deselect_color, \
  Fgcol,Bgcol,Afgcol,Abgcol,Hlcol,Hlbcol,Vfgcol,Vbgcol



  Imenu = kmenu

  #print(MenuVeto[45])
  Calculate()
  #print(MenuVeto[45])
  CheckVetos()
  #Quit(MenuVeto[45])

  #reakpoint()

  #if Imenu == 39: Debug=2
  if Debug > 0:
    print("Imenu: ",Imenu)
    print("Menu and veto: ",Wmenu[kmenu][1]," ",MenuVeto[kmenu][2])
    print(Wmenu[Imenu][0]," ",Wmenu[Imenu][1]," ",Wmenu[Imenu][2]," ",Wmenu[Imenu][3])
  #endif Debug > 0:

  if re.search('CONTINUATION',Wmenu[Imenu][3]):
    Mtit = Wmenu[Imenu][3] + '(continued)'
  else:
    Mtit = Wmenu[Imenu][3]
  #endif re.search('CONTINUATION',Wmenu[Imenu][3])

  iexist = 0

  if Pmenu[Imenu] != None:

    if Pmenu[Imenu].winfo_exists():
      iexist = 1
    #endif Pmenu[Imenu].winfo_exists()

  #endif Pmenu[Imenu] != None

  if iexist == 0:

    #reakpoint()
    Pmenu[Imenu] = Toplevel()
    Pmenu[Imenu].attributes('-topmost', 1)

    depth = get_menu_depth(Imenu)

    if not PMenuGeo[Imenu]:
      if WavesMode == 'WPLOT' or WavesMode == 'WSHOP':
        print('************ holla')
        geodum = get_geo_all()
        dw = CanW / 10 * (depth - 1)
        wp = '+' + str(int(WinX+CanW/5+dw)) + '+' + str(WinY)
      else:
        wp = WinPos
      #endif
    else:
      if WavesMode == 'WPLOT' or WavesMode == 'WSHOP':
        geodum = get_geo_all()
        dw = CanW / 10 * (depth - 1)
        wp = '+' + str(int(WinX+CanW/5+dw)) + '+' + str(WinY)
      else:
        wp = PMenuGeo[Imenu]
      #endif
    #endif not PMenuGeo[Imenu]:

    Pmenu[Imenu].geometry(wp)

    Pmenu[Imenu].configure(bg = Bg_color)
    Pmenu[Imenu].title(Mtit)
  else:
    if Ifocus == -1: Pmenu[Imenu].focus_set()
    return
  #endif iexist == 0

  item = 5
  iselect = -1
  Nsitem = -1
  SFrame = []

  if Debug > 1: print("\n SMexist: \n",SMexist,"\n")

  if SMexist[Imenu] == 0:
    SMitem[Imenu].append(Nsitem)
    SComment[Imenu].append(Nsitem)
  else:
    SMitem[Imenu][0] = -1
    SComment[Imenu][0] = -1
  #endif SMexist[Imenu] == 0

  nitem = Wmenu[Imenu][0]

  while item <= Wmenu[Imenu][0]:

    if Debug > 1:
      print(item," ",Wmenu[Imenu][item])

    if Wmenu[Imenu][item] == 'TEXT':


      item += 1
      itemt = item + 1
      itemv = item + 2
      itemn = item + 3

      if SMexist[Imenu] == 0:
        SMitem[Imenu].append([0,'',-1,0])
        SComment[Imenu].append(0)
      #endif SMexist[Imenu] == 0

      Nsitem+= 1
      SMitem[Imenu][0]+= 1

      if Wmenu[Imenu][4] == 'MENU':

        Iarr = -1

        if Wmenu[Imenu][itemt] == 'ARRAY':

          Iarr = Wmenu[Imenu][itemv]

          kstatarr = Check_Array(Iarr)
          if kstatarr: print(Warnings)

          arr = Arrays[Iarr]

          arrnam = arr[0]
          arrtit = arr[1]
          ivar = arr[2]
          nvars = arr[3]
          ndim = arr[4]
          varis = arr[5]

          actrl = Variables[ivar]

          veto = actrl[5]
          if veto != 0:
            vcolor = Veto_color
            vstate = 'disable'
          else:
            vcolor = T_color
            vstate = 'normal'
          #endif Variables[ivar][5] != 0

          SFrame.append(None)
          SFrame[Nsitem] = Frame(Pmenu[Imenu], relief=RIDGE, bd=ReliefBd,
                                 bg = B_color)
          slab=StringVar()
          slab.set(Wmenu[Imenu][item])

          if item < nitem - 3:
            if Wmenu[Imenu][item+3] == 'COMMENT':
              slab.set(Wmenu[Imenu][item] + '\n' + Wmenu[Imenu][item+4])
          #endif item < nitem - 3
          slabel = Label(SFrame[Nsitem],text=slab.get(),
                         fg=vcolor, bg=Eb_color,
                         font = MyWavesFont)
          SComment[Imenu][Nsitem]=slabel

          SMitem[Imenu][Nsitem+1][1] = 'VARIABLE'
          SMitem[Imenu][Nsitem+1][2] = ivar

          stext=StringVar()
          stext.set(actrl[1])

          lens = max(10,len(stext.get()))
          SMitem[Imenu][Nsitem+1][0] = \
          Entry(SFrame[Nsitem],bd=ReliefBd,justify=CENTER, \
          font = MyWavesFont, \
          text=stext,width=lens)

          slabel.pack(side=LEFT)
          SMitem[Imenu][Nsitem+1][0].pack(side=RIGHT)

          SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

          ivarray = int(arr[-1])
          varray = Variables[ivarray]
          idx = int(varray[1])

          if SMexist[Imenu] == 0:
            SMitem[Imenu].append([0,'',-1,0])
            SComment[Imenu].append(0)
          #endif SMexist[Imenu] == 0

          Nsitem+= 1
          SMitem[Imenu][0]+= 1

          veto = varray[5]

          if veto != 0:
            vcolor = Veto_color
            vstate = 'disable'
          else:
            vcolor = T_color
            vstate = 'normal'
          #endif Variables[ivar][5] != 0

          SFrame.append(None)
          SFrame[Nsitem] = Frame(Pmenu[Imenu], relief=RIDGE, bd=ReliefBd,
                                 bg = B_color)
          slab=StringVar()
          slab.set("Index of current item")

          slabel = Label(SFrame[Nsitem],text=slab.get(),
                         fg=vcolor, bg=Eb_color,
                         font = MyWavesFont)
          SComment[Imenu][Nsitem]=slabel

          SMitem[Imenu][Nsitem+1][1] = 'VARIABLE'
          SMitem[Imenu][Nsitem+1][2] = ivarray

          stext=StringVar()
          stext.set(varray[1])

          lens = max(10,len(stext.get()))
          SMitem[Imenu][Nsitem+1][0] = \
          Entry(SFrame[Nsitem],bd=ReliefBd,justify=CENTER, \
          font = MyWavesFont, \
          text=stext,width=lens)

          slabel.pack(side=LEFT)
          SMitem[Imenu][Nsitem+1][0].pack(side=RIGHT)

          SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

          # Field for current item

          ifound = nvars

          for i in range(nvars):

            v = arr[5][i]
            vartit = v[0]
            varnambase = v[1]
            varnam = varnambase + '(' + str(idx) + ')'

            if idx >  len(v[2]):
              ivar = -1
            else:
              ivar = v[2][idx-1][6]
            #endif idx >  len(v[2])

            if ivar <0:
              Quit("PMENU: Variable nicht gefunden; dürfte nicht passieren!")
              ivar = GetVarNum(varnam)
              if ivar < 0:
                ivar = create_variable(varnam,'R')
                vv = Variables[ivar]
                v[2].append([idx,vv[1],vv[2],vv[3],vv[4],vv[5],ivar])
              #endif ivar < 0:
            #endif ivar <0

            var = Variables[ivar]
            vara = v[2]
            kdx = vara[idx-1][0]

            if idx != kdx: continue

            if SMexist[Imenu] == 0:
              SMitem[Imenu].append([0,'',-1,0])
              SComment[Imenu].append(0)
            #endif SMexist[Imenu] == 0
            Nsitem+= 1
            SMitem[Imenu][0]+= 1

            veto = var[5]
            if veto != 0:
              vcolor = Veto_color
              vstate = 'disable'
            else:
              vcolor = T_color
              vstate = 'normal'
            #endif Variables[ivar][5] != 0

            SFrame.append(None)
            SFrame[Nsitem] = Frame(Pmenu[Imenu],relief=RIDGE,bd=ReliefBd,bg=B_color)
            slab=StringVar()
            #slab.set(Wmenu[Imenu][item])
            slab.set(varnam)

            slabel = Label(SFrame[Nsitem],text=slab.get(),
                           fg=vcolor, bg=Eb_color,
                           font = MyWavesFont)
            SComment[Imenu][Nsitem]=slabel

            SMitem[Imenu][Nsitem+1][1] = 'VARIABLE'
            SMitem[Imenu][Nsitem+1][2] = ivar

            stext=StringVar()
            sval = var[1]
            stext.set(sval)

            lens = max(10,len(stext.get()))
            SMitem[Imenu][Nsitem+1][0] = \
            Entry(SFrame[Nsitem],bd=ReliefBd,justify=CENTER, \
            font = MyWavesFont, \
            text=stext,width=lens)

            slabel.pack(side=LEFT)
            SMitem[Imenu][Nsitem+1][0].pack(side=RIGHT)

            SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

          #endfor i in range(nvars)

          pass

        elif Wmenu[Imenu][itemt] == 'VARIABLE':

          ivar = Wmenu[Imenu][itemn]

          if Variables[ivar][5] != 0:
            vcolor = Veto_color
            vstate = 'disable'
          else:
            vcolor = T_color
            vstate = 'normal'
          #endif Variables[ivar][5] != 0

          SFrame.append(None)
          SFrame[Nsitem] = Frame(Pmenu[Imenu], relief=RIDGE, bd=ReliefBd,
                                 bg = B_color)
          slab=StringVar()
          slab.set(Wmenu[Imenu][item])

          if item < nitem - 4:
            if Wmenu[Imenu][item+4] == 'COMMENT':
              slab.set(Wmenu[Imenu][item] + '\n' + Wmenu[Imenu][item+5])
          #endif item < nitem - 4

          slabel = Label(SFrame[Nsitem],text=slab.get(),
                         fg=vcolor, bg=Eb_color,
                         font = MyWavesFont)
          SComment[Imenu][Nsitem]=slabel

          SMitem[Imenu][Nsitem+1][1] = 'VARIABLE'
          SMitem[Imenu][Nsitem+1][2] = ivar

          stext=StringVar()
          Wmenu[Imenu][itemv] = Variables[ivar][1]
          stext.set(Wmenu[Imenu][itemv])

          if Variables[ivar][2] == 'C':
            lens = max(15,len(stext.get()))
            SMitem[Imenu][Nsitem+1][0] = \
            Entry(SFrame[Nsitem],bd=ReliefBd,justify=CENTER, \
            font = MyWavesFont, \
            text=stext,width=lens)
          else:
            lens = max(10,len(stext.get()))
            SMitem[Imenu][Nsitem+1][0] = \
            Entry(SFrame[Nsitem],bd=ReliefBd,justify=CENTER, \
            font = MyWavesFont, \
            text=stext,width=lens)
          #endif Variables[ivar][2] == 'C'

          SMitem[Imenu][Nsitem+1][0].bind("<KeyPress>", \
          lambda event, kmenu=Imenu, kitem=itemv, kvar=ivar: \
          FocusIn(event,kmenu,kitem,kvar))

          slabel.pack(side=LEFT)
          SMitem[Imenu][Nsitem+1][0].pack(side=RIGHT)

          SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

        elif Wmenu[Imenu][itemt] == 'TOGGLE' or \
        Wmenu[Imenu][itemt] == 'MAPPING' or Wmenu[Imenu][itemt] == 'BONDING':

          SMitem[Imenu][Nsitem+1][1] = Wmenu[Imenu][itemt]

          vcolor = T_color
          vstate = 'normal'

          if Wmenu[Imenu][itemt] == 'TOGGLE':

            ivar = Wmenu[Imenu][itemn]

            SMitem[Imenu][Nsitem+1][2] = ivar

            sbut = StringVar()
            sbut.set(Wmenu[Imenu][item])

            if item < nitem - 4:
              if Wmenu[Imenu][item+4] == 'COMMENT':
                sbut.set(Wmenu[Imenu][item] + '\n' + Wmenu[Imenu][item+5])
            #endif item < nitem - 4:

            SMitem[Imenu][Nsitem+1][0] = Button(Pmenu[Imenu],text=sbut.get(),\
            fg=F_color, \
            activeforeground = Bg_color, \
            highlightcolor = Bg_color, \
            font = MyWavesFont, \
            command=\
            lambda kmenu=Imenu,kitem=item,kvar=ivar: ToggleVar(kmenu,kitem,kvar))
            if str(Variables[ivar][1]) == '0':
              SMitem[Imenu][Nsitem+1][0].config(relief=RAISED, bg=B_color,\
              bd=ReliefBd)
            else:
              SMitem[Imenu][Nsitem+1][0].config(relief=SUNKEN, bg='red',\
              bd=ReliefBd)
            #endif Variables[ivar][1] == '0':

            SFrame.append(SMitem[Imenu][Nsitem+1][0])
            SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

            SMitem[Imenu][Nsitem+1][0].bind("<Return>", \
            lambda event, kmenu=Imenu,kitem=item,kvar=ivar: ToggleVar(kmenu,kitem,kvar))

          elif Wmenu[Imenu][itemt] == 'MAPPING' or Wmenu[Imenu][itemt] == 'BONDING':

            imap = Wmenu[Imenu][itemv]

            fgcol = Fgcol
            bgcol = Select_color
            afgcol = Afgcol
            abgcol = Abgcol
            hlcol = Hlcol
            hlbcol = Hlbcol
            vfgcol = Vfgcol
            vbgcol = Deselect_color
            reli = RAISED

            if int(MappingVeto[imap]) != 0: #veto
              fgcol = vfgcol
              bgcol = vbgcol
              afgcol = vfgcol
              abgcol = vbgcol
              vstate = 'disable'
            elif int(Mapping[imap][2]) != 0: # Mapping/Bonding status is active
              bgcol = Select_color
              vstate = 'normal'
              reli = SUNKEN
            else:
              bgcol = Deselect_color
              vstate = 'normal'
            #if MappingVeto[imap] != 0:

            SMitem[Imenu][Nsitem+1][2] = imap

            ivar = imap

            sbut = StringVar()
            sbut.set(Wmenu[Imenu][item])

            if item < nitem - 4:
              if Wmenu[Imenu][item+4] == 'COMMENT':
                sbut.set(Wmenu[Imenu][item] + '\n' + Wmenu[Imenu][item+5])
            #endif item < nitem - 4:

            SMitem[Imenu][Nsitem+1][0] = Button(Pmenu[Imenu],text=sbut.get(),\
            bg=bgcol,fg=fgcol, \
            activeforeground = hlcol, activebackground = bgcol,\
            highlightcolor = hlcol, highlightbackground = bgcol,\
            font = MyWavesFont, \
            relief=reli,\
            command=\
            lambda kmenu=Imenu,kitem=item,kvar=ivar: ToggleVar(kmenu,kitem,kvar))
            SMitem[Imenu][Nsitem+1][0].bind("<Return>", \
            lambda event, kmenu=Imenu,kitem=item,kvar=ivar: ToggleVar(kmenu,kitem,kvar))

            SFrame.append(SMitem[Imenu][Nsitem+1][0])
            SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

          #endif Wmenu[Imenu][itemt] == 'TOGGLE':

        #endif Wmenu[Imenu][itemt] == 'VARIABLE' etc.:

      #endif Wmenu[Imenu][4] == 'MENU'

#error      elif Wmenu[Imenu][itemt] == 'SELECT':
      elif Wmenu[Imenu][4] == 'SELECT':


        iselect+= 1

        SMitem[Imenu][Nsitem+1][1] = Wmenu[Imenu][itemt]

        if Wmenu[Imenu][itemt] == 'VARIABLE':

          ivar = Wmenu[Imenu][itemn]

          if int(Variables[ivar][5]) != 0:
            vcolor = Veto_color
            vstate = 'disable'
          else:
            vcolor = T_color
            vstate = 'normal'

          SMitem[Imenu][Nsitem+1][2] = ivar

        elif Wmenu[Imenu][itemt] == 'TOGGLE':

          ivar = Wmenu[Imenu][itemn]

          if int(Variables[ivar][5]) != 0:
            vcolor = Veto_color
            vstate = 'disable'
          else:
            vcolor = T_color
            vstate = 'normal'
          #endif

          SMitem[Imenu][Nsitem+1][2] = ivar

        elif Wmenu[Imenu][itemt] == 'MAPPING' or Wmenu[Imenu][itemt] == 'BONDING':

          imap = Wmenu[Imenu][itemv]
          #print(Wmenu[Imenu])
          #print("Veto:",MappingVeto[imap])
          #print("Act:",Mapping[imap][2])

          #print("fg",F_color,Veto_color,Passiv_color)
          vcolor = F_color

          if int(MappingVeto[imap]) != 0:
            vcolor = Veto_color
            vstate = 'disable'
            reli = FLAT
          elif int(Mapping[imap][2]) != 0:
            reli = SUNKEN
            vcolor = F_color
            vstate = 'normal'
          else:
            reli = RAISED
            vcolor = F_color
            vstate = 'normal'
          #endif

          SMitem[Imenu][Nsitem+1][2] = imap

        #endif Wmenu[Imenu][itemt] == 'TOGGLE':

        sbut = StringVar()
        sbut.set(Wmenu[Imenu][item])

        if item < nitem - 4:
          if Wmenu[Imenu][item+4] == 'COMMENT':
            sbut.set(Wmenu[Imenu][item] + '\n' + Wmenu[Imenu][item+5])
        #endif item < nitem - 4

        SMitem[Imenu][Nsitem+1][0] = Button(Pmenu[Imenu],text=sbut.get(),\
        bg=B_color,fg=F_color, \
        activeforeground = Bg_color, activebackground = B_color,\
        highlightcolor = Bg_color, highlightbackground = B_color, \
        bd=ReliefButBd, \
        font = MyWavesFont, \
        command=\
        lambda kselect=iselect, kmenu = Imenu: SelectButton(kselect,kmenu))
        SMitem[Imenu][Nsitem+1][0].bind("<Return>", \
        lambda event, kselect=iselect, kmenu = Imenu: SelectButton(kselect,kmenu))

#        if Wmenu[Imenu][itemv]  != 0:
#          color = Select_color
#          relief = 'SUNKEN'
#        else:
#          color = Deselect_color
#          relief = 'RAISED'
#        #endif
#+self,if=oldcolors.
#        if Wmenu[Imenu][itemv]  != '0':
#          SMitem[Imenu][Nsitem+1][0].config(relief=SUNKEN, bg=Select_color)
#        else:
#          SMitem[Imenu][Nsitem+1][0].config(relief=RAISED, bg=Deselect_color)
#        #endif Wmenu[Imenu][itemv]  != 0:
#+self,if=-oldcolors.
#        if Wmenu[Imenu][itemv]  != '0':
#          SMitem[Imenu][Nsitem+1][0].config(relief=SUNKEN)
#        else:
#          SMitem[Imenu][Nsitem+1][0].config(relief=RAISED)
#        #endif Wmenu[Imenu][itemv]  != 0:
#+self.

        SFrame.append(SMitem[Imenu][Nsitem+1][0])
        SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

      # endelif Wmenu[Imenu][4] == 'SELECT':

    #endif Wmenu[Imenu][item] == 'TEXT':

    elif Wmenu[Imenu][item] == 'COMMENT':

      pass # already done
    #endif Wmenu[Imenu][item] == 'COMMENT':

    elif Wmenu[Imenu][item] == 'MENU' or Wmenu[Imenu][item] == 'SELECT':


      #print(Imenu,item)
      #print(Wmenu[Imenu])

      if item == 24: pass #reakpoint()

      if SMexist[Imenu] == 0:
        SMitem[Imenu].append([0,'',-1,0])
        SComment[Imenu].append(0)
      #endif

      SMitem[Imenu][0]+= 1
      Nsitem+= 1

      item+= 1

      idaughter = Wmenu[Imenu][item]

      fgcol = Fgcol
      bgcol = Bgcol
      afgcol = Afgcol
      abgcol = Abgcol
      hlcol = Hlcol
      hlbcol = Hlbcol
      vfgcol = Vfgcol
      vbgcol = Deselect_color

      for ia in range(Nmenuactive):
        mena = MenuActive[ia]
        if mena[0] == Wmenu[idaughter][1]:
          SMitem[Imenu][Nsitem][3] = 0
          for k in range(len(mena[1])):
            var = mena[1][k].strip()
            var = Variables[GetVarNum(var)]
            if var[1]:
              SMitem[Imenu][Nsitem][3] = 1
              break
            #endif var[1]
            break
        #endif mena[0] == Wmenu[idaughter][1]:
      #endfor ia in len(Nmenuactive)

      if int(MenuVeto[idaughter][2]) != 0:
        afgcol = vfgcol
        abgcol = vbgcol
        fgcol = vfgcol
        bgcol = vbgcol
        hlcol = vfgcol
        hlbcol = vbgcol
      #endif MenuVeto[idaughter][2] != 0:

      SMitem[Imenu][Nsitem+1][1] = 'MENU'
      SMitem[Imenu][Nsitem+1][2] = MenuVeto[idaughter][2]

      #if idaughter == 4: print("pmenu:",Imenu,Nsitem, MenuVeto[idaughter][2])
      SMitem[Imenu][Nsitem+1][0] = \
      Button(Pmenu[Imenu],text=Wmenu[idaughter][3], \
      bg=bgcol, fg=fgcol, \
      activeforeground = afgcol, activebackground = abgcol,\
      highlightcolor = hlcol, highlightbackground = hlbcol,\
      font = MyWavesFont, \
      command=\
      lambda kmenu=idaughter: pmenu(kmenu))
      SMitem[Imenu][Nsitem+1][0].bind("<Return>", \
      lambda event, kmenu=idaughter: pmenu(kmenu))

      SFrame.append(SMitem[Imenu][Nsitem+1][0])
      SFrame[Nsitem].pack(fill='x', padx=PadX, pady=PadY)

    #endif Wmenu[Imenu][item] == 'MENU/SELECT':

    item+= 1

  #endwhile item

  #reakpoint()

  nsframe = Nsitem

  BottomFrame = Frame(Pmenu[Imenu], bd=ReliefBd, bg=Bg_color)
  SFrame.append([BottomFrame,'BottomFrame',-1])

  ihbutton = None
  if Help[Imenu][0] > 0:

    HButton = Button(BottomFrame,text='HELP', name='bHelpButton',command=\
    lambda kmenu=Imenu: HelpText(kmenu), bg=B_color,fg=F_color,\
      activeforeground = Bg_color, activebackground = B_color,\
      font = MyWavesFont, \
      highlightcolor = Bg_color, highlightbackground = B_color)
    HButton.bind("<Return>", lambda event, kmenu=Imenu: HelpText(kmenu))
    HButton.pack(side=LEFT,fill='x', padx=PadX, pady=PadY)
    SMitem[Imenu][0]+= 1
    Nsitem+= 1
    ihbutton = Nsitem

    if SMexist[Imenu] == 0:
      SMitem[Imenu].append([HButton,'HelpButton',-1])
      SComment[Imenu].append('Help')
    else:
      SMitem[Imenu][Nsitem+1][0]=HButton
    #endif SMexist[Imenu] == 0

  #endif Help[Imenu)[0] > 0:
  OKButton = Button(BottomFrame,text='OK', name='bOkButton',bg='green',fg=F_color,\
  activeforeground = Bg_color, activebackground = 'red',\
  highlightcolor = Bg_color, highlightbackground = 'green',\
  font = MyWavesFont, \
  command=DestroyMenu)

  OKButton.bind("<Return>", lambda event: DestroyMenu())
  OKButton.pack(fill='x', padx=PadX, pady=PadY)

  SMitem[Imenu][0]+= 1
  Nsitem+= 1
  iokbutton = Nsitem

  if SMexist[Imenu] == 0:
    SMitem[Imenu].append([OKButton,'OkButton',-1])
    SComment[Imenu].append('OK')
  else:
    SMitem[Imenu][Nsitem+1][0]=OKButton
  #endif SMexist[Imenu] == 0

  nsframe+= 1
  SFrame[nsframe][0].pack(fill='x', padx=PadX, pady=PadY)

  item=0

  while item <= Nsitem :

    lvar = -2

    if item == ihbutton:
      lvar = -11
    elif item == iokbutton:
      lvar = -12
    #endif item == ihbutton

    butt = SMitem[Imenu][item+1][0]
    words = str(butt).split('!')

    SMitem[Imenu][item+1][0].bind('<Up>',lambda event,
                                  kmenu=Imenu, kitem=item,:
                                  Up(event,kmenu,kitem))
    SMitem[Imenu][item+1][0].bind('<Down>',lambda event,
                                  kmenu=Imenu, kitem=item,:
                                  Down(event,kmenu,kitem))
    SMitem[Imenu][item+1][0].bind('<KeyPress>',lambda event,
                                  kmenu=Imenu, kitem=item, kvar=lvar:
                                  FocusIn(event,kmenu,kitem,kvar))
    SMitem[Imenu][item+1][0].bind('<FocusIn>',lambda event,
                                  kmenu=Imenu, kitem=item, kvar=lvar:
                                  FocusIn(event,kmenu,kitem,kvar))
    SMitem[Imenu][item+1][0].bind('<FocusOut>',lambda event,
                                  kmenu=Imenu, kitem=item, kvar=lvar:
                                  FocusOut(event,kmenu,kitem,kvar))
    SMitem[Imenu][item+1][0].bind('<Enter>',lambda event,
                                  kmenu=Imenu, kitem=item, kvar=lvar:
                                  FocusIn(event,kmenu,kitem,kvar))
    SMitem[Imenu][item+1][0].bind('<Leave>',lambda event,
                                  kmenu=Imenu, kitem=item, kvar=lvar:
                                  FocusOut(event,kmenu,kitem,kvar))

    # to trigger FocusIn in order to setup colors
    if Ifocus == -1: SMitem[Imenu][item+1][0].focus_set()

    item = item + 1

  #end while item <= Nmitem :

  if SMexist[Imenu] == 0:
    SMexist[Imenu] = 1
  #endif SMexist[Imenu] == 0

  #CheckButtons()
  #reakpoint()

#---------------------------------------- end pmenu

def setup_input(event):

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  Debug = 0

  if kWaveinRead == 0:
    readwavein()
    readwvs()
    Ipmenu = 0
    Imenu = 0
    kWaveinRead = 1
  #endif

  pmenu(0)

#---------------------------------------- end setup_wavein()
#enddef setup_input(event)
#!/usr/bin/env python

# +PATCH,//WAVES/PYTHON
# +KEEP,readwvs,T=PYTHON.

def Print_Array(iarr):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  arr = Arrays[iarr]

  nactrl = arr[2]
  vctrl = Variables[nactrl]

  aname = arr[0]
  atit = arr[1]
  nvars = arr[3]
  nmax = arr[4] # array size
  varis = arr[5]

  #print("Name:",arr[0])
  #print("Title:",arr[1])
  #print("Nvars:",arr[3])
  #print("NvarsMax:",arr[4])

  if len(varis) != nvars:
    sysprint("*** Error in Print_Array: Incorrect number of variables for array " + arr)
  #endif len(varis) != nvars

  ivarray = arr[-1]
  varray = Variables[ivarray]

  #print("vctrl:",vctrl)
  #print("varray:",varray)

#enddef Print_Array(iarr)

def Check_Array(iarr):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  kstat = 0

  arr = Arrays[iarr]
  arro = deepcopy(arr)

  nactrl = arr[2]
  vctrl = Variables[nactrl]

  aname = arr[0]
  atit = arr[1]
  nvars = arr[3]
  nmax = arr[4] # array size
  varis = arr[5]

  if len(varis) != nvars:
    sysprint("\n *** Error in Check_Array: Incorrect number of variables for array",NL,arr)
    #Warning.append("*** Error in Check_Array: Incorrect number of variables for array " + arr)
    kstat += 1
    #uit("*** waves.py aborted in Check_Array ***\n")
  #endif len(varis) != nvars

  ivarray = arr[-1]
  varray = Variables[ivarray]

  if vctrl[1] != vctrl[3]:
    varray[3] = varray[1]
    varray[1] = vctrl[1]
  #endif vctrl[1] != vctrl[3]:

  idx = int(varray[1])

  if idx < 0:

    if int(vctrl[1]) > 1:

      # Delete item

      idx = -idx

      for ivar in range(nvars):

        var = arr[5][ivar]
        varitems = var[2]
        nitems = len(varitems)

        if idx > nitems: break

        waritems = []

        for i in range(nitems):
          vitem = varitems[i]
          kdx = vitem[0]
          if idx != kdx:
            if kdx > idx: vitem[0] = kdx - 1
            waritems.append(vitem)
          #endif
        #endfor i in range(nitems)

        arr[5][ivar][2] = waritems

      #endfor ivar in range(nvars)

      varray[1] = str(nitems - 1)

      vctrl[3] = vctrl[1]
      vctrl[1] = varray[1]

    else:

      varray[1] = varray[3]
      return

    #endif int(vctrl[1]) > 1

  #endif idx < 0

  # order items

  for ivar in range(nvars):

    var = arr[5][ivar]
    #print("\n",ivar,"\n",var)
    varitems = var[2]
    nitems = len(varitems)

    waritems = []

    for k in range(nitems):
      ifound = -1
      for i in range(nitems):
        vitem = varitems[i]
        if i == k:
          ifound = i
          uitem = arr[5][ivar][2][k]
          waritems.append(uitem)
          break
        #endif idx == i + 1:
      #endfor i in range(nitems)

      if ifound == -1:
        #print("\n*** Error in Check_Arrays: Could not sort indices for array\n\n",aname)
        sysprint("Error in Check_Arrays: Could not sort indices for array " +  aname)
        kstat += 1
        #Quit("*** Aborting waves.py ***")
        #sleep(3)
      #endif ifound > -1

    #endfor k in range(nitems)

    arr[5][ivar][2] = waritems

#    print("Alt:",arro[5][ivar])
#    print("Neu:",arr[5][ivar])
  #endfor ivar in range(nvars)

  #reindex

#  for ivar in range(nvars):
#    var = arr[5][ivar]
#    print("\n",ivar,"\n",var)
#    varitems = var[2]
#    nitems = len(varitems)
#    for i in range(nitems):
#      varitems[i][0] = i + 1
#    #endfor i in range(nitems)
#  #endfor ivar in range(nvars)

  # create missing

  #reakpoint()

  for ivar in range(nvars):

    var = arr[5][ivar]
    vartit = var[0]
    varbasename = var[1]
    varitems = var[2]
    nitems = len(varitems)

    vtype = None
    for i in range(nitems):
      vitem = varitems[i]
      if vtype == None and vitem[2] != None:
        vtype = vitem[2]
      #endif vtype == None and vitem[2] != None
    #endfor i in range(nitems)

    for i in range(nitems):

      k = i + 1
      vitem = varitems[i]
      idx = vitem[0]
      varname = varbasename + '(' + str(k) + ')'

      kvar = GetVarNum(varname)
      if kvar < 0:
        kvar = create_variable(varname,vtype)
        Variables[kvar][3] = Variables[kvar][1]
      #endif kvar < 0

      var = Variables[kvar]

      vitem[1] = var[1]
      vitem[2] = var[2]
      vitem[3] = var[3]
      vitem[4] = var[4]
      vitem[5] = var[5]
      vitem[6] = kvar

    #endfor i in range(nitems)

  #endfor ivar in range(nvars)

  return kstat

#enddef Check_Array(iarr)

def test():
  print("Test() called")
#enddef test()

def AddMenu(nam,moth,tit,items):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  menu = []

  name = nam
  title = tit
  nitem = len(items)
  key = 'MENU'

  mother = [moth,-1]

  menu.append(nitem)
  menu.append(name)
  menu.append(mother)
  menu.append(title)
  menu.append(key)

  iknown = -1
  i = 0
  while i<=Nmenu:
    if name == Wmenu[i][1]:
      iknown = 1
      break
    i+= 1
  #endwhile i<=Nmenu

  if name == mother[0]:
    isame = 1
  else:
    isame = 0
  #endif name == mother[0]

  if not isame and iknown == -1:

    menu[1] = name
    menu[4] = key

    #print(menu)
    Wmenu.append(menu)
    MenuVeto.append([-1,0,0,0,'class'])
    MenuAllVeto.append([0])

    Nmenu = NmenuOld
    Nmenu+= 1
    NmenuOld = Nmenu

    MenuMother = mother

    if Nmenu > 0: getmother(iknown,isame)

    menu[2][1] = IMother

    Help.append([])
    Help[Nmenu].append(0)

    pmenu = None
    Pmenu.append(pmenu)
    PMenuGeo.append(WinPos)
    SMitem.append([])
    SComment.append([])
    SMexist.append(0)

  #if not isame and iknown == -1

  if isame:
    Nmenuold = Nmenu
    Nmenu = IMother
  #endif isame

  if title == '$TITLE':
    title = getline(Fwvs)
    c = list(title)
    Wmenu[Nmenu][3] = title
  else:
    print('*** Menu title missing of Menu: ',name)
    Wexit('')
  #endif title == '$TITLE'

  for it in items:
    Wmenu[Nmenu].append(it)
    Wmenu[Nmenu][0]+= 1
  #endfor it in Items

#enddef AddMenu()

def setspecvar():
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  for m in range(Nmap+1):
    M = Mapping[m]
    ivar = abs(M[1][1])
    var = Variables[ivar]
    Specvar[ivar][0] = m
    Specvar[ivar][1] = M[3]
    Specvar[ivar][2] = M[2]
  #endfor m in range(Nmap+1)
#enddef setspecvar()

def create_variable(varnam,vartype):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  ivar = -1

  i=0
  while i < Nvar:
    if varnam == Variables[i][0]:
      return i
    i+= 1
  #endwhile i < Nvar:

# concept of variables: [
# 0:'name', 1:value, 2:'type', 3:previous value,4: initial value, 5:veto,
# 6: array to control, 7: line number, i.e. index in Wavein])

  specvar = [-1,'oper',-1,'class']

  Variables.append(['name',-1,'type', -1,-1,0, -1,-1])
  Nvar += 1
  if varnam == 'NSTEPMX': Quit("Bau NSTEPMX")

  Variables[Nvar][0]=varnam

  if vartype == 'R':
    Variables[Nvar][1]=0.0
  elif vartype == 'I':
    Variables[Nvar][1]=0
  else:
    Variables[Nvar][1]=''
  #endif vartype == 'R'

  Variables[Nvar][2]=vartype
  Variables[Nvar][3]=Variables[Nvar][1]
  Variables[Nvar][4]=None
  Variables[Nvar][5]=0 # Veto
  Variables[Nvar][6]=-1 # Array
  Variables[Nvar][7]=-1

  Specvar.append(specvar)

  return Nvar

#enddef create_variable(varnam,vartype)

def GetVarNum(var):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  ivar = -1

  i=0
  while i < Nvar:
    if var == Variables[i][0]:
      return i
    i+= 1
  #endwhile i < Nvar:

  i=0
  specvar = [-1,'oper',-1,'class']
  while i < Nwavein:
    if Wavein[i][1] == var and Wavein[i][4] == 'v':
      Variables.append(['name',-1,'type', -1,-1,0, -1,-1])
      Nvar += 1
      Variables[Nvar][0]=var
      Variables[Nvar][1]=Wavein[i][2] # value
      Variables[Nvar][2]=Wavein[i][5]
      Variables[Nvar][3]=Wavein[i][2] # previous value
      Variables[Nvar][4]=Wavein[i][2]
      Variables[Nvar][5]=0 # Veto
      Variables[Nvar][6]=-1 # Array
      Variables[Nvar][7]=i # line number
      Specvar.append(specvar)
      return Nvar
    i+= 1
  #endwhile i < Nwavein:

  return ivar

def getmother(iknown,isame):

  global Menu, Nmenu, MenuMother, IMother, Debug

  mother = MenuMother

  if iknown == -1: mmenu = Nmenu
  else: mmenu = iknown

  IMother = -1
  ifound = 0
  i = 0
  while i<=Nmenu and ifound == 0:
    daughter = Wmenu[i][1]
    if daughter == mother[0]:
      ifound = 1
      IMother = i
    i+= 1

  if ifound == 0:
    print('\n *** Error in getmother(): Bad mother menu')
    print('\n Menu: ',Wmenu[mmenu][1],'\n')
    Wexit('')

  if not isame:

    Wmenu[IMother][0]+= 1

    if Wmenu[IMother][4] == 'MENU':
      Wmenu[IMother].append('MENU')
    elif Wmenu[IMother][4] == 'SELECT':
      Wmenu[IMother].append('SELECT')

    Wmenu[IMother].append(mmenu)
    Wmenu[IMother][0]+= 1

#end of getmother --------------------------------------------------

def readwvs():

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps


  Debug = 0
  Arrays = []
  DictMaps = {}

  try:
    Fwvs = open(FWVS,'r')
  except:
    Quit("\n\n*** Error: Configuration file",FWVS,"not found  ***")
  #endtry

  nline = 0
  for line in Fwvs:

    if line == '$EOF': break

    nline += 1
#    debug(nline,line)

    line = line.strip()
    c = list(line)

    if Debug>0: print(nline,":",line)

    if len(line) > 0 and c[0] != '*':

      if nline == 1:
        WAVECom = line
        if WavesMode == 'WSHOP':
          print("\n\n--- Command to run WAVE read from '",FWVS,"' is '",WAVECom,"'")
          print("\nIn case of trouble check command, it must not contain commands\nto start GUIs like waveplot.py!\n\n")
          sleep(3)
      #endif
      elif nline == 2: ROOTCom = line
      elif nline == 3: EWOUTCom = line
      elif nline == 4: EDICom = line
      elif nline == 5: WinDef = line

      specvar = [-1,'oper',-1,'class']
      variable = ['name',-1,'type', -1,-1,0 ,-1,-1]

      words = line.split()

      if words[0].upper() == '$VETO': #BreakVeto

        Nveto+= 1
        Veto.append([-1,'name',1,'type',1])

        name = Getline(Fwvs)
        val = getlineI(Fwvs)
        Veto[Nveto][1] = val
        goal = Getline(Fwvs) # veto object

        ifound = -1

        i = 0
        while i <= Nmap and ifound == -1:

          if Debug > 1: print(i," ",Mapping[i][1])

          if name == Mapping[i][1]:
            ifound = i
            Veto[Nveto][0] = ifound
            if Mapping[i][3] == 'MAPPING': Veto[Nveto][3] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Veto[Nveto][3] = 'BONDING'
          #endif name == Mapping[i][1]

          i+= 1
        #endwhile i <= Nmap and ifound == -1

        i = 0

        while i <= Nvar and ifound == -1:

          if Debug > 1: print(i," ",Variables[i][0])

          if name == Variables[i][0]:
            ifound = i
            Veto[Nveto][0] = ifound
            Veto[Nveto][3] = 'VARIABLE'
          #endif name == Variables[i][0]

          i+= 1

        #endwhile i <= Nvar and ifound == -1

        i = 0
        while i < Nwavein and ifound == -1:

          if Wavein[i][1] == name and Wavein[i][4] == 'v':

            ifound = 1
            ii = 0
            iifound = -1

            while ii<=Nvar and iifound == -1:

              if name == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Veto[Nveto][0] = ifound
                Veto[Nveto][3] = 'VARIABLE'
              #endif name == Variables[ii][0]
              ii+= 1
            #endwhile ii<=Nvar and iifound == -1

            if iifound == -1:

              Nvar += 1

              Specvar.append(specvar)
              Specvar[Nvar][0] = -1

              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=name
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Veto[Nveto][0] = ifound
              Veto[Nveto][3] = 'VARIABLE'
            #endif iifound == -1

          #if Wavein[i][1] == name and Wavein[i][4] == 'v'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad veto variable for ',name,' ***')
          Wexit('')
        #endif ifound == -1

        ifound = -1

        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if goal == Mapping[i][1]:
            ifound = i
            Veto[Nveto][2] = ifound
            if Mapping[i][3] == 'MAPPING': Veto[Nveto][4] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Veto[Nveto][4] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if goal == Variables[i][0]:
            ifound = i
            Veto[Nveto][2] = ifound
            Veto[Nveto][4] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == goal and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if goal == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Veto[Nveto][2] = ifound
                Veto[Nveto][4] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])
              Specvar.append(specvar)

              Variables[Nvar][0]=goal
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Veto[Nveto][2] = ifound
              Veto[Nveto][4] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad vetoed variable ',name,' ***')
          Wexit('')

      # endif VETO

      elif words[0].upper() == '$INVERSVETO':

        invveto = [-1,'name',1,'type',1] #BreakInversVeto

        Ninvveto+= 1
        InvVeto.append(invveto)

        name = Getline(Fwvs)
        val = getlineI(Fwvs)
        InvVeto[Ninvveto][1] = val
        goal = Getline(Fwvs) # veto object

        ifound = -1

        i = 0
        while i <= Nmap and ifound == -1:

          if Debug > 1: print(i," ",Mapping[i][1])

          if name == Mapping[i][1]:
            ifound = i
            InvVeto[Ninvveto][0] = ifound
            if Mapping[i][3] == 'MAPPING': InvVeto[Nveto][3] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': InvVeto[Nveto][3] = 'BONDING'

          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if name == Variables[i][0]:
            ifound = i
            InvVeto[Ninvveto][0] = ifound
            InvVeto[Ninvveto][3] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:

          if Wavein[i][1] == name and Wavein[i][4] == 'v':

            ifound = 1
            iifound = -1

            ii = 0
            while ii<=Nvar and iifound == -1:
              if name == Variables[ii][0]:
                ifound = ii
                iifound = ii
                InvVeto[Ninvveto][0] = ifound
                InvVeto[Ninvveto][3] = 'VARIABLE'

              ii+= 1

              if iifound == -1:

                Nvar += 1
                Specvar.append(specvar)
                Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

                Variables[Nvar][0]=name
                Variables[Nvar][1]=Wavein[i][2]
                Variables[Nvar][2]=Wavein[i][5]
                Variables[Nvar][3]=Wavein[i][2]
                Variables[Nvar][4]=Wavein[i][2]
                Variables[Nvar][7]=i # line number

                iifound = Nvar
                ifound = Nvar

                InvVeto[Ninvveto][0] = ifound
                InvVeto[Ninvveto][3] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad inverse veto variable for ',goal,' ***')
          Wexit('')
        #endif ifound == -1

        ifound = -1

        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if goal == Mapping[i][1]:
            ifound = i
            InvVeto[Ninvveto][2] = ifound
            if Mapping[i][3] == 'MAPPING': InvVeto[Nveto][4] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': InvVeto[Nveto][4] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if goal == Variables[i][0]:
            ifound = i
            InvVeto[Ninvveto][2] = ifound
            InvVeto[Ninvveto][4] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:

          if Wavein[i][1] == goal and Wavein[i][4] == 'v':

            ifound = 1
            iifound = -1

            ii = 0
            while ii<=Nvar and iifound == -1:
              if goal == Variables[ii][0]:
                ifound = ii
                iifound = ii
                InvVeto[Ninvveto][2] = ifound
                InvVeto[Ninvveto][4] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1

              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=goal
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              InvVeto[Ninvveto][2] = ifound
              InvVeto[Ninvveto][4] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad inverse vetoed variable ',goal,' ***')
          Wexit('')
        #endif ifound == -1

        InvVeto.append(invveto)

      # endif INVERSEVETO

      elif words[0].upper() == '$MENU' or words[0].upper() == '$SELECT':

        #reakpoint()

#        if Nmenu == 0 or Nmenu == 36: debug(Nmenu,Nmenu)
        menu = [] #BreakSelect

        nitem = 4
        key = 'MENU'

        if words[0].upper() == '$SELECT': key = 'SELECT'

        name = ''
        mother = ['',-1]
        title = ''

        menu.append(nitem)
        menu.append(name)
        menu.append(mother)
        menu.append(title)
        menu.append(key)

        name = Getline(Fwvs)
        mother[0] = Getline(Fwvs)

        iknown = -1
        i = 0
        while i<=Nmenu:
          if name == Wmenu[i][1]:
            iknown = 1
            break
          i+= 1
        #endwhile i<=Nmenu

        if name == mother[0]:
          isame = 1
        else:
          isame = 0
        #endif name == mother[0]

        if not isame and iknown == -1:

          menu[1] = name
          menu[4] = key
          Wmenu.append(menu)
          MenuVeto.append([-1,0,0,0,'class'])

          #if Nmenu >= 44: B reakpoint()

          MenuAllVeto.append([0])

          Nmenu = NmenuOld
          Nmenu+= 1
          NmenuOld = Nmenu

          MenuMother = mother
          if Nmenu > 0: getmother(iknown,isame)

          menu[2][1] = IMother

          Help.append([])
          Help[Nmenu].append(0)

          pmenu = None
          Pmenu.append(pmenu)
          PMenuGeo.append(WinPos)
          SMitem.append([])
          SComment.append([])
          SMexist.append(0)

        #endif not isame and iknown == -1

        if isame:
          Nmenuold = Nmenu
          Nmenu = IMother
        #endif isame

        title = Getline(Fwvs)

        if title == '$TITLE':
          title = getline(Fwvs)
          c = list(title)
          Wmenu[Nmenu][3] = title
        else:
          print('*** Menu title missing of Menu: ',name)
          Wexit('')
        #endif title == '$TITLE'

      #endif MENU

      elif words[0].upper() == '$MENUACTIVE':

        Nmenuactive += 1
        act = Getline(Fwvs)
        trig = Getline(Fwvs).split(',')
        MenuActive.append([act,trig])

      elif words[0].upper() == '$MENUVETO' or words[0].upper() == '$INVERSEMENUVETO':

        Nmenuveto+= 1 #BreakMenuVeto

        if words[0].upper() == '$INVERSEMENUVETO':
          MenuVeto[Nveto][Nmenu][3] = 1

        name = Getline(Fwvs)

        vetoval = Getline(Fwvs)
        goal = Getline(Fwvs)
        if Debug > 0: print(Nmenuveto,vetoval,goal)
        #Break MENUVETO

        #if name == 'ISPEC': B reakpoint("readwvs")

        ifound = -1
        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1:
            print(i," ",Mapping[i][1])
          if name == Mapping[i][1]:
            ifound = i
            vetovar = ifound
            if Mapping[i][3] == 'MAPPING': vetoclass = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': vetoclass = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if Debug > 1: print(i," ",Variables[i][0])
          if name == Variables[i][0]:
            ifound = i
            vetovar = ifound
            vetoclass = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == name and Wavein[i][4] == 'v':

            ifound = 1
            iifound = -1

            ii = 0
            while ii<=Nvar and iifound == -1:
              if name == Variables[ii][0]:
                ifound = ii
                iifound = ii
                vetovar = ifound
                vetoclass = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1

              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=name
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar
              vetovar = ifound
              vetoclass = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad ',words[0], 'variable ',name,' ***')
          Wexit('')

        ifound = -1
        i = 0
        while i <= Nmenu and ifound == -1:
          if goal == Wmenu[i][1]:

            MenuVeto[i][0] = vetovar
            MenuVeto[i][1] = vetoval
            MenuVeto[i][2] = 0
            MenuVeto[i][3] = 0
            MenuVeto[i][4] = vetoclass

            ifound = i
#            print(Wmenu[i])
#            print(Variables[vetovar])
#            print(MenuVeto[i])
#            Wexit('')

          i+= 1

        if ifound == -1:
          print('*** Bad vetoed menu ',name,' ***')
          Wexit('')

      # endif MENUVETO

      elif words[0].upper() == '$MENUALLVETO':

        name = Getline(Fwvs) #BreakMenuAllVeto
        vetoval = Getline(Fwvs)
        goal = Getline(Fwvs)

        inverse = 0
        # TO CONFUSING... if words[0].upper() == '$INVERSEMENUALLVETO': inverse = 1

        ifound = -1
        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if name == Mapping[i][1]:
            ifound = i
            vetovar = ifound
            if Mapping[i][3] == 'MAPPING': vetoclass = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': vetoclass = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if name == Variables[i][0]:
            ifound = i
            vetovar = ifound
            vetoclass = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == name and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if name == Variables[ii][0]:
                ifound = ii
                iifound = ii
                vetovar = ifound
                vetoclass = 'VARIABLE'
              ii+= 1

            if iifound == -1:
              Nvar += 1

              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=name
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar
              vetovar = ifound
              vetoclass = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad ',words[0],' for ',name,' ***')
          Wexit('')

        ifound = -1
        i = 0
        while i <= Nmenu and ifound == -1:
          if goal == Wmenu[i][1]:
            MenuAllVeto[i][0] += 1
            MenuAllVeto[i].append([vetovar,vetoval,0,inverse,vetoclass])
            ifound = i
          i+= 1

        if ifound == -1:
          print('*** Bad ',words[0],' for ',name,' ***')
          Wexit('')

      # endif MENUALLVETO

      elif words[0].upper() == '$VARIABLE' or words[0].upper() == '$ARRAY':

        #debug(nline,0)

        if words[0].upper() == '$ARRAY':
          Quit("ARRAY 2 !!")
        #endif words[0].upper() == '$ARRAY'

        Wmenu[Nmenu].append('TEXT') #BreakVariable
        Wmenu[Nmenu][0]+= 1

        Wmenu[Nmenu].append(text)
        Wmenu[Nmenu][0]+= 1

        if key == '$VARIABLE':
          Wmenu[Nmenu].append('VARIABLE')
        elif key == '$ARRAY':
          Wmenu[Nmenu].append('ARRAY')
        else:
          print("*** Bad key", key, " for $TEXT ",text," ***")
          Wexit('')
        #endif key == '$VARIABLE'

        if key == '$ARRAY':
          Quit("ARRAY 1 !!")
        #endif words[0].upper() == '$ARRAY'

        Wmenu[Nmenu][0]+= 1

        vname = Getline(Fwvs)
        ifound = 0
        iifound = 0

        i = 0
        while i < Nwavein and ifound == 0:

          if Wavein[i][1] == vname and Wavein[i][4] == 'v':

            Wmenu[Nmenu].append(Wavein[i][2])
            Wmenu[Nmenu][0]+= 1
            ifound = 1

            ii = 0
            iifound = 0
            while ii <= Nvar and iifound == 0:
              if vname == Variables[ii][0]:
                iifound = 1
                Wmenu[Nmenu].append(ii)
                Wmenu[Nmenu][0]+= 1
                Lastvar = ii
              #endif vname == Variables[ii][0]:

              ii+= 1
            #endwhile ii <= Nvar and iifound == 0:

            if iifound == 0:

              Nvar += 1

              Specvar.append(specvar)
# concept of variables: [
# 0:'name', 1:value, 2:'type', 3:previous value,4: initial value, 5:veto,
# 6: array to control, 7: line number, i.e. index in Wavein])
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=vname
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              Wmenu[Nmenu].append(Nvar)
              Wmenu[Nmenu][0]+= 1
              Lastvar = Nvar

              iifound = Nvar
            #endif iifound == 0:
          #endif Wavein[i][1] == vname and Wavein[i][4] == 'v':

          i+= 1
        #end while i < Nwavein and ifound == 0:

        if words[0].upper() == '$ARRAY':
          Quit("ARRAY!!")
        #endif words[0].upper() == '$ARRAY'

      elif words[0].upper() == '$TEXT':

        Wmenu[Nmenu].append('TEXT') #BreakText
        Wmenu[Nmenu][0]+= 1

        text = getline(Fwvs)
        Wmenu[Nmenu].append(text)
        Wmenu[Nmenu][0]+= 1

        key = Getline(Fwvs)

        if key == '$VARIABLE':
          Wmenu[Nmenu].append('VARIABLE')
        elif key == '$ARRAY':
          Wmenu[Nmenu].append('ARRAY')
        elif key == '$TOGGLE':
          Wmenu[Nmenu].append('TOGGLE')
        elif key == '$MAPPING':
          Wmenu[Nmenu].append('MAPPING')
        elif key == '$BONDING':
          Wmenu[Nmenu].append('BONDING')
        else:
          print("*** Bad key", key, " for $TEXT ",text," ***")
          Wexit('')
        #endif key == '$VARIABLE'

        Wmenu[Nmenu][0]+= 1

        if key == '$ARRAY':
#          debug(key,1)
#          Ical += 1

          arr = []
          arrnam = getline(Fwvs).upper()

          arrtit = getline(Fwvs)
          actrl = getline(Fwvs).upper()
          nactrl = GetVarNum(actrl)
          vctrl = Variables[nactrl]

          chdims = getline(Fwvs)
          narrvars = int(chdims.split()[0])
          narrdim = int(chdims.split()[1])

          arr.append(arrnam) #0
          arr.append(arrtit) #1
          arr.append(nactrl) #2
          arr.append(narrvars) #3
          arr.append(narrdim) #4
          arr.append('list') #5

          arrvars = []
          for i in range(narrvars):
            atit = getline(Fwvs)
            avar = getline(Fwvs).upper()
            arrvars.append([atit,avar]) # 5
          #endfor i in range(narrvars)

          arr[5] = arrvars

          # Is the array already known?{

          ifound = -1

          if Narr > -1:
            for i in range(Narr+1):
              if arrnam == Arrays[i][0]:
                ifound = i
                break
              #endif arrnam == Arrays[i][0]
            #endfor i in range(Narr+1)
          #endif Narr > -1

          # }Is the array already known?

          if ifound > -1:

            arr = Arrays[Narr]

          else:

            for ivar in range(narrvars):

              arrvar = arr[5][ivar]
              vnamebase = arrvar[1]

              i = 0
              ifound = 0
              afound = []

              while i < Nwavein:

                win = Wavein[i]
                win1 = win[1].split('(')

                if win1[0] == vnamebase and win[4] == 'v':

                  i1 = win[1].find('(') + 1
                  i2 = win[1].find(')')
                  ind = int(win[1][i1:i2])

                  ifound += 1

                  if ifound == 1: ind1 = ind

                  #print(ivar,i,ind)

                  # Wavein[i][2]) # value
                  # Wavein[i][5]) # type
                  # Wavein[i][2]) # prev. value
                  # Wavein[i][2]) # initial value
                  # veto flag

                  iveto = 0
                  kvar = -1

                  aval = [ind,win[2],win[5],win[2],win[2],iveto,kvar]
                  if len(afound) > narrdim:
                    print("\n*** Error in readwvs(): Dimension of array",arrnam," exceeded***")
                    Quit("*** wave.py aborted \n")
                  #endif len(afound) > narrdim
                  afound.append(aval)

                #endif Wavein[i][1] == vname and Wavein[i][4] == 'v'

                i+=1

              #endwhile i < Nwavein and ifound == 0

              nvar = int(vctrl[1])
              ifound = 0
              for idx in range(1,nvar+1):
                vname = vnamebase + '(' + str(idx) + ')'
                kvar = GetVarNum(vname)
                if kvar < 0:
                  #print("*** Error in readwvs: Variable", vname, " not found in wave.in ***")
                  aval = [idx,None,None,None,None,None,kvar]
                  afound.append(aval)
                  if len(afound) > narrdim:
                    print("\n*** Error in readwvs(): Dimension of array",arrnam," exceeded***")
                    Quit("*** wave.py aborted \n")
                  #endif len(afound) > narrdim
                else:
                  ifound = 1
                  afound[idx-1][6] = kvar
                #endif kvar < 0
              #endfor idx in range(1:nvar+1)

              if ifound == 0:
                print("*** Error in readwvs: Array variable", vnamebase, " not found in wave.in ***")
              #endif ifound == 0

              arrvar.append(afound)

            #endfor ivar in range(narrvars)

            Narr+= 1
            Nvar += 1

# concept of variables: [
# 0:'name', 1:value, 2:'type', 3:previous value,4: initial value, 5:veto,
# 6: array to control, 7: line number, i.e. index in Wavein])

            Variables.append(['name',-1,'type',  -1,0,0,   Narr,-1])

            Variables[Nvar][0]="Varray"+str(Narr)
            Variables[Nvar][1]=str(ind1)
            Variables[Nvar][2]='I'
            Variables[Nvar][3]=str(ind1)
            Variables[Nvar][4]=str(ind1)

            specvar = [-1,'oper',-1,'class']
            Specvar.append(specvar)
            Specvar[Nvar][0] = -1

            arr.append(Nvar)

            # Check ordering of indices


            Arrays.append(arr)

          #endif ifound > -1

          Wmenu[Nmenu].append(Narr)
          Wmenu[Nmenu][0]+= 1

#          print(Narr)
#          print(Arrays)
#          Quit("Baustelle")

        elif key != '$MAPPING' and key != '$BONDING':

          vname = Getline(Fwvs)

          ifound = 0
          iifound = 0

          i = 0
          while i < Nwavein and ifound == 0:

            if Wavein[i][1] == vname and Wavein[i][4] == 'v':

              #debug("VAR",1)
              Wmenu[Nmenu].append(Wavein[i][2])
              Wmenu[Nmenu][0]+= 1

              ifound = 1
              ii = 0
              iifound = 0

              while ii <= Nvar and iifound == 0:

                if vname == Variables[ii][0]:
                  iifound = 1
                  Wmenu[Nmenu].append(ii)
                  Wmenu[Nmenu][0]+= 1
                  Lastvar = ii
                #endif vname == Variables[ii][0]
                ii+= 1

              #endwhile ii <= Nvar and iifound == 0

              if iifound == 0:

                Nvar += 1

                Specvar.append(specvar)
                Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

                Variables[Nvar][0]=vname
                Variables[Nvar][1]=Wavein[i][2]
                Variables[Nvar][2]=Wavein[i][5]
                Variables[Nvar][3]=Wavein[i][2]
                Variables[Nvar][4]=Wavein[i][2]
                Variables[Nvar][7]=i # line number

                Wmenu[Nmenu].append(Nvar)
                Wmenu[Nmenu][0]+= 1
                Lastvar = Nvar

                iifound = Nvar

              #endif iifound == 0

            i+= 1
          #end while i < Nwavein and ifound == 0:

          if ifound == 0:
            print("*** Error in readwvs(): Variable",vname," not found in wave.in ***")
            Quit("*** waves.py aborted ***")
          #endif ifound == 0

        elif key == '$MAPPING' or key == '$BONDING':

          #reakpoint()
          Nmap+= 1

          Mapping.append([6,['name',-1],1,'type',1,-1])
          MappingVeto.append(0)

          if key == '$MAPPING':
            Mapping[Nmap][3]='MAPPING'
          else:
            Mapping[Nmap][3]='BONDING'
          #endif

          name = Getline(Fwvs) # mapping name

          #Check, if Mapping is also a normal variable{
          isvar = GetVarNum(name)
          #}Check, if Mapping is also a normal variable

          if isvar < 0:

            #if name == 'UNDUFM': #reakpoint()

            Nvar += 1 # Mapping is also a variable
            ivar = -Nvar
            Variables.append(['name',-1,'type', -1,-1,0, -1,-1])
            Specvar.append(specvar)

            smap2 = str(Mapping[Nmap][2])
            Variables[Nvar][0] = name
            Variables[Nvar][1] = smap2
            Variables[Nvar][2] = 'I'
            Variables[Nvar][3] = smap2
            Variables[Nvar][4] = smap2

          #endif isvar < 0:

          #rint(name,Nmap,isvar)
          DictMaps[name] = [Nmap,ivar]

          Mapping[Nmap][1]=[name,ivar]
          ment = getlineI(Fwvs)

          ient = 1
          Mapping[Nmap][5] = ment

          iset = 1

          while ient <= ment:

            var = Getline(Fwvs)

            Mapping[Nmap][0]+= 3

            ivar = GetVarNum(var)

            #print(nline,var,ivar)
            #for ip in range(10):
            #  print(ip,Variables[ip])
            #quit()

            # Brute force correction, since menu structure has changed in 2020
            if ivar == -1:
              if var != 'KBRECM':
                print("*** Error in readwvs: Variable ", var, " not found for mapping ",name)
                Wexit('')
              else:
                var = Variables[Nvar-1]
                var = ['KBRECM','0','I',  '0','0',0, 0,-1]
                Variables.append(var)
                Nvar += 1
                ivar = Nvar - 1
                var = 'KBRECM'
                specvar = [-1,'oper',-1,'class']
                Specvar.append(specvar)
            #endif ivar == -1

            Mapping[Nmap].append(var)
            Mapping[Nmap].append(ivar)
            val = Getline(Fwvs)
            Mapping[Nmap].append(val)

            if iset == 1:

              cval = val
              cvar = Variables[ivar][1]

              if Variables[ivar][2] == 'C':
                cval = complex(val)
                cvar = complex(Variables[ivar][1])
              #endif Variables[ivar][3] != 'C':

              if cvar != cval:
                iset = 0
                Mapping[Nmap][2] = 0
                Mapping[Nmap][4] = 0 #previous value
                kvar = Mapping[Nmap][1][1]
                if kvar > 0:
                  Variables[kvar][1] = '0'
                else:
                  Variables[-kvar][1] = '0'
                #endif kvar > 0:
              #endif cvar != cval:
            #endif iset == 1:

            ient+= 1
          # endwhile ient <= ment:

          Wmenu[Nmenu].append(Nmap)
          Wmenu[Nmenu][0]+= 1

      #endif TEXT

      elif words[0].upper() == '$COMMENT':

        Wmenu[Nmenu].append('COMMENT')
        Wmenu[Nmenu][0]+= 1
        comment = getline(Fwvs)

        Wmenu[Nmenu].append(comment)
        Wmenu[Nmenu][0]+= 1

      elif words[0].upper() == '$CALC':

        Ncalc += 1 #BreakCalc
        Calc.append([-1,'CONST','oper',-1,'CONST',0,'CONST'])

        op1 = Getline(Fwvs)
        op1.strip()
        oper = Getline(Fwvs)
        oper.strip()
        op2 = Getline(Fwvs)
        op2.strip()
        res = Getline(Fwvs)
        res.strip()

        ifound = -1
        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if op1 == Mapping[i][1]:
            ifound = i
            Calc[Ncalc][0] = ifound
            if Mapping[i][3] == 'MAPPING': Calc[Ncalc][1] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Calc[Ncalc][1] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if Debug > 1: print(i," ",Variables[i][0])
          if op1 == Variables[i][0]:
            ifound = i
            Calc[Ncalc][0] = ifound
            Calc[Ncalc][1] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == op1 and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if op1 == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Calc[Ncalc][0] = ifound
                Calc[Ncalc][1] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1
              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=op1
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Calc[Ncalc][0] = ifound
              Calc[Ncalc][1] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad first operand ',op1,' for CALC ***')
          Wexit('')

        Calc[Ncalc][2] = oper

        ifound = -1

        if op2 == '1':
          Calc[Ncalc][3] = 1
          ifound = -2

        if op2 == '-1':
          Calc[Ncalc][3] = -1
          ifound = -2

        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if op2 == Mapping[i][1]:
            ifound = i
            Calc[Ncalc][3] = ifound
            if Mapping[i][3] == 'MAPPING': Calc[Ncalc][4] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Calc[Ncalc][4] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if Debug > 1: print(i," ",Variables[i][0])
          if op2 == Variables[i][0]:
            ifound = i
            Calc[Ncalc][3] = ifound
            Calc[Ncalc][4] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == op2 and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if op2 == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Calc[Ncalc][3] = ifound
                Calc[Ncalc][4] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1
              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=op2
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Calc[Ncalc][3] = ifound
              Calc[Ncalc][4] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad second operand ',op2,' for CALC ***')
          Wexit('')

        ifound = -1
        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1])
          if res == Mapping[i][1]:
            ifound = i
            Calc[Ncalc][5] = ifound
            if Mapping[i][3] == 'MAPPING': Calc[Ncalc][6] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Calc[Ncalc][6] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if Debug > 1: print(i," ",Variables[i][0])
          if res == Variables[i][0]:
            ifound = i
            Calc[Ncalc][5] = ifound
            Calc[Ncalc][6] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == res and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if res == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Calc[Ncalc][5] = ifound
                Calc[Ncalc][6] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1
              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=res
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Calc[Ncalc][5] = ifound
              Calc[Ncalc][6] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad second operand ',res,' for CALC ***')
          Wexit('')

      #endif CALC

      elif words[0].upper() == '$TRIGGER':

        #test()
        Ntrigger+= 1 #BreakTrigger
        trigger = ['trig','class','goal']
        Trigger.append(trigger)

        trig = Getline(Fwvs)
        trig.upper()

        goal = Getline(Fwvs)
        goal.upper()

        #Break TRIGGER

        ifound = -1
        i = 0
        while i <= Nmap and ifound == -1:
          if Debug > 1: print(i," ",Mapping[i][1][0])
          if trig == Mapping[i][1][0]:
            ifound = i
            Trigger[Ntrigger][0] = ifound
            if Mapping[i][3] == 'MAPPING': Trigger[Ntrigger][1] = 'MAPPING'
            elif Mapping[i][3] == 'BONDING': Trigger[Ntrigger][1] = 'BONDING'
          i+= 1

        i = 0
        while i <= Nvar and ifound == -1:
          if Debug > 1: print(i," ",Variables[i][0])
          if trig == Variables[i][0]:
            ifound = i
            Trigger[Ntrigger][0] = ifound
            Trigger[Ntrigger][1] = 'VARIABLE'
          i+= 1

        i = 0
        while i < Nwavein and ifound == -1:
          if Wavein[i][1] == trig and Wavein[i][4] == 'v':
            ifound = 1
            ii = 0
            iifound = -1
            while ii<=Nvar and iifound == -1:
              if trig == Variables[ii][0]:
                ifound = ii
                iifound = ii
                Trigger[Ntrigger][0] = ifound
                Trigger[Ntrigger][1] = 'VARIABLE'
              ii+= 1

            if iifound == -1:

              Nvar += 1
              Specvar.append(specvar)
              Variables.append(['name',-1,'type', -1,-1,0, -1,-1])

              Variables[Nvar][0]=trig
              Variables[Nvar][1]=Wavein[i][2]
              Variables[Nvar][2]=Wavein[i][5]
              Variables[Nvar][3]=Wavein[i][2]
              Variables[Nvar][4]=Wavein[i][2]
              Variables[Nvar][7]=i # line number

              iifound = Nvar
              ifound = Nvar

              Trigger[Ntrigger][0] = ifound
              Trigger[Ntrigger][1] = 'VARIABLE'

          i+= 1
        #end while i < Nwavein and ifound == -1:

        if ifound == -1:
          print('*** Bad trigger variable for ',trig,' ***')
          Wexit('')

        ifound = -1
        i = 0
        while i <= Nmenu and ifound == -1:
          if goal == Wmenu[i][1]:
            ifound = i
            Trigger[Ntrigger][2] = ifound
          i+= 1

        if ifound == -1:
          print('*** Bad target ',goal,' of trigger ',trig,' ***')
          Wexit('')

      # endif TRIGGER

      elif words[0].upper() == '$HELP':

        key = '' #BreakHelp

        while key!='$ENDHELP':

          line = Fwvs.readline()

          if len(line) > 1:
            words = line.split()
            key = words[0].upper()

          Help[Nmenu][0]+= 1
          Help[Nmenu].append(None)

          Help[Nmenu][Help[Nmenu][0]] = line

        #endwhile key!='$ENDHELP':


      # endif HELP

  Fwvs.close()

  Fwvs = open('waves_variables.lis','w')

  for iv in range(len(Variables)):
    var = Variables[iv]
    svar = str(iv) + ": "
    for i in range(len(var)-1):
      svar += str(var[i]) + ", "
    #endfor
    svar += str(var[i+1])
    Fwvs.write(svar + "\n")
  #endfor

  Fwvs.close()

  Calculate()

  Fwvs = open('waves_calculations.lis','w')

  for iv in range(len(Calc)):

    var = Calc[iv]
    svar = str(iv) + ": "

    for i in range(len(var)-1):
      svar += str(var[i]) + ", "
    #endfor

    svar += str(var[i+1])

    Fwvs.write(svar + "\n")

  Fwvs.close()

  Fwvs = open('waves_menus.lis','w')

  for i in range(Nmenu):
    Fwvs.write(str(i) + "\n")
    Fwvs.write(str(Wmenu[i]) + "\n")
  #endfor i in range(len(Nmenu))

  Fwvs.close()

  setspecvar()
  CheckMapping()

  Fmap = open("waves_mappings.lis","w")
  i = 0
  for m in Mapping:
    Fmap.write(str(i) + ": " + str(m) + "\n")
    i += 1
  #endfor
  Fmap.close()

  sysprint("--- waves.wvs read ---")
  #exit("waves.wvs gelesen!")


#enddef readwvs()
def checkskip():
  global Wavein

  print('*** checkskip ***')
  i = 0
  for w in Wavein:
    try:
      s = w[0].split()[0]
      if s[:4] == 'SKIP':
        print(i,Wavein[i])
    except: pass
    i += 1
  #endfor

def wiwrite(fo,s):

  global iemptyline

  try:
    if iemptyline == 1 and s.strip() == '':
      return
    #endif
  except:
    pass
  #endtry

  fo.write(s)

  if s.strip() == '':
    iemptyline = 1
  else:
    iemptyline = 0
  #endif

#enddef

def Icheck_Array_Var(ivar):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  karr = -1
  for iarr in range(len(Arrays)):
    arr = Arrays[iarr]
    if arr[2] == ivar:
      karr = iarr
      break
  #endfor in range(len(Arrays))
  return karr
#enddef Icheck_Array_Var(ivar)

def debug(kmenu=None,kitem=None):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  pass
#  print("\n\n debug::kmenu,kitem",kmenu,kitem,SMitem[kmenu])
#  print("\n\n debug::kmenu,kitem",kmenu,kitem)
#enddef debug(kmenu,kitem)

def writewavein(caller='default'):

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  NL = "\n"
  Debug = 0
  #reakpoint()


  ArrVars = {}

  if kWaveinRead != 0:

    shutil.copyfile("wave.in","wave.in.sav")

    #reakpoint()
    warrbuff = []

    for arr in Arrays:

      #print(arr)

      wbuff = []
      nvars = arr[3]

      lenarr = int(Variables[arr[2]][1])

      for ivar in range(nvars):

        a5 = arr[5][ivar]

        #print("a5:",a5)
        vcom = a5[0]
        varbasename = a5[1]
        varitems = a5[2]
        #print(vcom)
        #print(varbasename)
        #print(varitems)

        for var in varitems:

          idx = var[0]

          if idx > lenarr:
            #reakpoint()
            iv = DictVars[varbasename + "(" + str(idx) + ")"]
            Wavein[iv][0] = 'SKIP'
            continue
          #endif

          val = var[1]
          typ = var[2]
          ivar = var[6]
          vnam = varbasename + "(" + str(idx) + ")"
          iwin = DictVars[vnam]
          #print(vnam,Wavein[iwin])
          win = Wavein[iwin]
          #print(WaveinO[iwin])

          cwin = '\n'
          if len(win[7]) > 0: cwin = '!' + win[7] + '\n'

          if typ == 'C':
            sout = str(win[0]) + str(win[1]) + "='" + str(win[2]) + "' " + str(win[3]) + '\n'
          elif typ == 'I':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif typ == 'R':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif typ == 'D':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif typ == 'CMPLX':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif typ == 'DCMPLX':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          #endif typ == 'C'

          ifound = -1

          for iw in range(len(wbuff)):
            war = wbuff[iw].split('=')[0].strip()
            if war == win[1]:
              wbuff[iw] = sout
              Wavein[iwin][0] = 'SKIP'
              ifound = iw
              break
            #endif
          #endfor

          if ifound == -1:
            #print(sout)
            #            Wavein[iwin][0] = 'SKIP'
            wbuff.append(sout)
            if not win[1] in ArrVars: ArrVars[win[1]] = iwin
          #endif

        #endfor

      #endfor

      warrbuff.append(wbuff)

    #endfor

    fo = open('wave.in','w')

#{update variables in Wavein
    ivar=0
    #print("writewavein",Nvar)
    while ivar <= Nvar:
      #print("ivar:",ivar)
      var = Variables[ivar][0]
      ifound = -1
      i = 0
      while i < Nwavein:
        if Wavein[i][1] == var and Wavein[i][4] == 'v':
          ifound = i
          Wavein[i][2] = Variables[ivar][1]
#+self,if=trace.
          if Debug != 0 and ivar >= 240 and ivar <= 250:
            print("---------- ivar, var, line: ", ivar, " ", var,Variables[ivar][7])
          #endif()
#+self.
          break
        #endif
        i += 1
      #endwhile i
      ivar+= 1
    #endwhile ivar <= Nvar
#}update variables in Wavein

    #Debug = 0

    #reakpoint()
    iline = 0
    karr = -1
    karro = -1
    isend = 0

    while iline < Nwavein:

      #if iline >= 3088: #reakpoint()

      win = Wavein[iline]
#      if iline > 3130:
#        print("hallo")
#        #reakpoint()
#        Quit()
#+self,if=trace.
      if Debug != 0 and iline >= 2963:
        print("\n")
        #debug(iline,win)
        print("\n")
      #endif
#+self.

      if win[0] == 'SKIP' or win[1] in ArrVars:
        if Debug > 0: print(NL,iline,":",NL,win,NL)
        iline += 1
        continue
      #endif win[0] == 'SKIP'

      if karr > -1:
        if win[0].strip().upper() == '$END':
          isend = 1
      #endif karr > -1

      if isend:

        #reakpoint()

        if isend == 2:
          arr = Arrays[karro]
        else:
          arr = Arrays[karr]
        #endif isend == 2

        nactrl = arr[2]
        vctrl = Variables[nactrl]
        nout = int(vctrl[1])
        nvars = arr[3]
        varis = arr[5]

        #reakpoint()
        wbuff = []

        for iv in range(nvars):

          #debug(iv)

          var = varis[iv]
          varbasename = var[1]
          varitems = var[2]

          k = -1

          for varitem in varitems:

            k += 1

            varname = varbasename + '(' + str(varitem[0]) + ')'
            ivar = varitem[-1]

            if Debug > 0:
              print("k,varitem,ivar,nout:",k,varitem,ivar,nout)

            if ivar >= 0 and varitem[0] <= nout:

              iwin = Variables[ivar][-1]
              if Debug > 0:
                print("iwin:",iwin)

              if iwin < 0:

                cline = chblanks + varname + '=' + str(Variables[ivar][1]) + '\n'
                print([k,cline])
                wbuff.append([k,cline])

              else:

                win = Wavein[iwin]
                if Debug > 0:
                  print("iwin,win:",iwin,win)
                cwin = '\n'

                if len(win[7]) > 0: cwin = '!' + win[7] + '\n'

                if win[5] == 'C':
                  sout = str(win[0]) + str(win[1]) + "='" + str(win[2]) + "' " + str(win[3]) + '\n'
                elif win[5] == 'I':
                  sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
                elif win[5] == 'R':
                  sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
                elif win[5] == 'D':
                  sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
                elif win[5] == 'CMPLX':
                  sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
                elif win[5] == 'DCMPLX':
                  sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
                #endif win[5] == 'C'

                #print([k,sout])
                wbuff.append([k,sout])

                Wavein[iwin][0] = 'SKIP'
                #print("ivar,Variables[ivar]:",ivar,Variables[ivar])
                #print("k,iwin,Wavein[iwin]:",k,iwin,Wavein[iwin])
                #Quit("Ende in writewavein")

            #endif ivar >= 0
          #endfor varitem in varitems
        #endfor iv in range(nvars)

        #reakpoint()

        wbuff = warrbuff[iarr]
        #print(wbuff)
        for i in range(nout):
          wiwrite(fo,' \n')
          for k in range(len(wbuff)):
#            if wbuff[k][0] == i: wiwrite(fo,wbuff[k][1])
            #print(wbuff[k])
            #wiwrite(fo,wbuff[k][1])
            wiwrite(fo,wbuff[k])
          #endfor k in range(len(wbuff))
        #endfor i in range(nout)

        isend = 0
        karr = -1
        continue

      #iendf isend

      ivar = -1

      #print("\n\niline,win[4]:",iline,win[4],"\n\n")

      if win[4] == 'v':

        ivar = GetVarNum(win[1])
        if ivar < 0: Quit("Negative index for variable  found!!")
        var = Variables[ivar]

        iarr = Icheck_Array_Var(ivar)

        if iarr > -1:
          #print("ivar,var:",ivar,var)
          #reakpoint()
          chblanks = win[0]
          kstatarr = Check_Array(iarr)
          if kstatarr: print(Warnings)
          karro = karr
          karr = iarr
          isend=2
        #endif is_actrl > -1

      #endif win[4] == 'v'

      if win[2] == win[8] or win[8] == 'varvalo':

        # Line is emtpy, comment, namelist, or unchanged variable

        if ivar > -1 and var[-1] > -1 or ivar == -1:

          wiwrite(fo,WaveinO[iline])

          kline = iline + 1
          winc = win

          # treat the lines following the current one, until variable line,
          #namelist line is found
          # flag written line to skip
          while kline < Nwavein:
            wc0 = winc[0].strip()
            if winc[0] == '\n' or len(wc0) > 0 and wc0[0] == '!':
              if Wavein[kline][0] != 'SKIP': break #happens after array
              #if Wavein[kline][0] != 'SKIP': wiwrite(fo,WaveinO[kline])
              Wavein[kline][0] = 'SKIP'
              kline += 1
              winc = Wavein[kline]
              if winc[4] == 'v': break
            else:
              break
            #endif
          #endwhile
        #endif

      else:

        sout = win[0]

        if win[4] == 'v':

          cwin = '\n'
          if len(win[7]) > 0: cwin = '!' + win[7] + '\n'

#          if win[5] == 'C':
#            sout = win[0] + win[1] + "='" + win[2] + "' " + win[3] + '\n'
#          elif win[5] == 'I':
#            sout = win[0] + win[1] + "=" + win[2] + " " + win[3] + cwin
#          elif win[5] == 'R':
#            sout = win[0] + win[1] + "=" + win[2] + " " + win[3] + cwin
#          elif win[5] == 'D':
#            sout = win[0] + win[1] + "=" + win[2] + " " + win[3] + cwin
#          elif win[5] == 'CMPLX':
#            sout = win[0] + win[1] + "=" + win[2] + " " + win[3] + cwin
#          elif win[5] == 'DCMPLX':
#            sout = win[0] + win[1] + "=" + win[2] + " " + win[3] + cwin
#          #endif win[5] == 'C'


          if win[5] == 'C':
            sout = str(win[0]) + str(win[1]) + "='" + str(win[2]) + "' " + str(win[3]) + '\n'
          elif win[5] == 'I':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif win[5] == 'R':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif win[5] == 'D':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif win[5] == 'CMPLX':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          elif win[5] == 'DCMPLX':
            sout = str(win[0]) + str(win[1]) + "=" + str(win[2]) + " " + str(win[3]) + cwin
          #endif win[5] == 'C'

          if var[-1] > -1:
            wiwrite(fo,sout)
            kline = iline + 1
            winc = win
            while kline < Nwavein:
              win0 = winc[0].strip()
              if (len(win0) == 0 or win0[0] == '!') and winc[2] == winc[8]:
                wiwrite(fo,WaveinO[kline])
                Wavein[kline][0] = 'SKIP'
                kline += 1
                winc = Wavein[kline]
              else:
                break
              #endif
            #endwhile
          #endif

        #endif win[4] == 'v'

      #endif win[2] == win[8]

      iline+= 1

    #end while iline < Nwavein

    fo.close()

    sysprint(" ")
    sysprint("--- wave.in written ---")
    sysprint(" ")

    #reakpoint()

#    checkskip()
    readwavein() # work around for problems with ,,SKIP'' key-word
#    checkskip()

  #endif kWaveinRead != 0:

#enddef writewavein():
def _kill_wave(ipid):

  try:
    if platform.system() == 'Windows':
      stat = os.system("taskkill /F /PID " + str(ipid))
    else:
      stat = os.system("kill " + str(ipid))
    #endif
  except:
    print("*** Error in _kill_wave: Failed to kill job ***")
  #endtry

def _closerunwave():
  global WinRun, WinProc, WaveStop

  WaveStop = 1

  fw = open("wave.pid","r")
  ipid = int(fw.readline().strip())
  fw.close()

  if ipid != -1: _kill_wave(ipid)

  WinProc.terminate()
  WinRun.destroy()

def runwave(ev=''):



  global Wdirs, Wfiles, Wfile, Wcode, Wrun \
  ,Webea ,Wcurr ,Wipin ,Wcir ,Wpiny ,Wpinx ,Wpinz ,Wpinw ,Wpinh ,Wpinr \
  ,Wmpiz ,Wmpiy ,Wmpir ,Wmpip ,Wicbr ,Wselx ,Wsely ,Wselz ,Wphax \
  ,Wsigz ,Wsigy ,Wsgzp ,Wsgyp ,Wespr ,Wif2p ,Wnfrq ,Wflow ,Wfhig \
  ,WflowExp, WfhigExp, WnfrqExp, Wkamp \
  ,Wispe ,Wispm ,Widip ,Wnlpo ,Wbw ,Wibun ,Wnbun ,Wneib ,Wiamp \
  ,Wielo ,Wifol ,Wiefo ,Wirun ,Widat ,Witim ,Wvers ,Wisto, Wbeta, Wibri, Wigph, Koverview \
  ,Wnoby ,Wnobz ,Wwal1 ,Wwal2 ,Wxabs ,Wzab1 ,Wzab2, KCode, Kebeam, Kcurr \
  ,Wesel,Wener,Wfd,Wiesel, Vfd, IsameCanvas, TextIn, LastPlot,Lastwin \
  ,FiggeoEph, Ioverview,WclipE, Icallfromoverview,Kpreload
  global IzCut,IyCut

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
#+seq,waveplotinc.

  #global Myfont, Wmaster
  #reakpoint()

  Wnfrq = 0
  Wispe = 0
  Wibun = 0
  Wisto = 0
  Wbeta = 0
  Wibri = 0
  Wifol = 0
  Wiefo = 0
  Wipin = 0

  if ev != 'RECOVER' and kWaveinRead !=0:
    writewavein('runwave')

  WAVECom=''

  if not WAVECom:

    Fwvs = open(FWVS,'r')

    nline = 0
    for line in Fwvs:

      if line == '$EOF': break

      nline += 1

      line = line.strip()
      c = list(line)

      if len(line) > 0 and c[0] != '*':
        if nline == 1: WAVECom = line
        elif nline == 2: ROOTCom = line
        elif nline == 3: EWOUTCom = line
        elif nline == 4: EDICom = line
        elif nline == 5:
          WinDef = line
          break
      #endif len(line) > 0 and c[0] != '*'

    #endfor line in Fwvs

    Fwvs.close()
  #endif not WAVECom

  #reakpoint()

  try:

    cwd = os.getcwd()
    whichwave = shutil.which(WAVECom)

    words = whichwave.split(Sepp)[:-1]
    wpath = ''
    for iw in range(len(words)):
      w = words[iw]
      if w == '': continue
      #print(iw,w)
      wpath += Sepp + w
    #endfor

    if cwd != wpath:
      wc = cwd + Sepp + WAVECom
      whichwave = shutil.which(wc)
      if whichwave == wc:
        WAVECom = wc
      #endif
    #endif

  except: pass

  sysprint(" ")
  sysprint("Starting WAVE, i.e. executing:")
  sysprint(WAVECom)
  sysprint(" ")

  istat = os.system(WAVECom)

  if istat:
    print("*** Could not run WAVE, please check command\n",WAVECom,"\nand waves.wvs\n***")
  elif WavesMode != 'WAVES':
    try: Mmenu_gray('black')
    except: pass
    mhb_to_pylist()
    try: Mmenu_gray()
    except: pass
  #endif

#enddef runwave(ev)

def stopwave():

  try:

    fpid = open('wave.pid')
    pid = fpid.readline().strip()

    if platform.system() == 'Windows':
      os.system("taskkill /F /PID " + pid + " &")
    else:
      os.system("kill " + pid + " &")
    #endif platform.system() == 'Windows'

  except:

    print("*** stopwave() failed ***")

  #endtry

#enddef
def waveplot(ev):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  if not WAVECom:

    Fwvs = open(FWVS,'r')

    nline = 0
    for line in Fwvs:

      if line == '$EOF': break

      nline += 1

      line = line.strip()
      c = list(line)

      if len(line) > 0 and c[0] != '*':
        if nline == 1: WAVECom = line
        elif nline == 2: ROOTCom = line
        elif nline == 3: EWOUTCom = line
        elif nline == 4: EDICom = line
        elif nline == 5:
          WinDef = line
          break
      #endif len(line) > 0 and c[0] != '*'

    #endfor line in Fwvs

    Fwvs.close()
  #endif not WAVECom

  print("\n",ROOTCom,"\n")
  os.system(ROOTCom)
def HelpText(kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  MSG = Toplevel()

  help = Help[kmenu]
  n = help[0]

  i=1
  htext = ''
  wid = 0
  while i < n:
    ht = help[i]
    if len(ht)*10 > wid: wid = len(ht)*10
    htext+= ht + '\n'
    i+= 1

  msg = Message(MSG,bg=Bg_color, font=('arial,18'), width=wid,text = htext)
  msg.pack( )

#enddef HelpText(kmenu):

global MyWavesFont
MyWavesFont = ('arial',11)

fwvs = open("waves.wvs","r")
line = fwvs.readline()
line = fwvs.readline()
line = fwvs.readline()
line = fwvs.readline()
line = fwvs.readline()
words = line.split()
fwvs.close()

if len(words) > 4: font = words[4]
else: font = MyWavesFont[0]
if len(words) > 5: size = words[5]
else: size = MyWavesFont[1]

MyWavesFont = [font,size]

Debug = 0

FWAVEIN = 'wave.in'
FWVS = 'waves.wvs'

WAVECom = ''
ROOTCom = ''
EDICom = ''
EWOUTCom = ''
WinDef = ''

Wavein = []
WaveinO = []

Wmenu = []
Mapping = []
MenuVeto = []
MenuActive = []
Nmenuactive = 0
MenuAllVeto = []
NMenuAllVeto = []
MappingVeto = []
Veto = []
InvVeto = []
Variables = []
Arrays = []
VarToWaveIn = []
Specvar = []
Trigger = []
Calc = []
MMitem = []
Iback = []

SFrame = []
SComment = []
SMitem = []
SMexist = []

Help = []

NHelp = 0
Nmenu = -1
Nmenuveto = -1
NmenuOld = -1

Mother = 0
MenuMother = ['',-1]
MenuOld = 0
Daughter = 0
IMother = -1
Istack = -1

Nveto = -1
Ninvveto = -1
Nmap = -1
Nvar = -1
Narr = -1
Ntrigger = -1
Ncalc = -1
Nwavein = -1
Nmitem = -1
Kmitem = -1
Lmitem = 0
FIOitem = -1
Kmitemold = -1
Nsitem = -1

NULL = 0
ONE = 1
MONE = -1
SNULL = '0'
SONE = '1'
SMONE = '-1'
I = 0+1j
ZONE = 1+0j

Ical=0
Ifocus = -1

kWaveinRead = 0

Lastvar = 0

Tcolor='white'
Vetocolor='black'

Fwvs = open(FWVS,'r')

Wave = Fwvs.readline()
Root = Fwvs.readline()
WaveOut = Fwvs.readline()
Editor = Fwvs.readline()
WinGeo = Fwvs.readline()

if os.path.exists('waves_geo_and_font.cnf'):
  Fgeo = open('waves_geo_and_font.cnf','r')
  WinGeo = Fgeo.readline()
  Fgeo.close()
#endif os.path.exists('.waves_geo_and_font.cnf')

Wave = Wave.strip()
Root = Root.strip()
WaveOut = WaveOut.strip()
Editor = Editor.strip()

Fwvs.close()

###########################################################

WGmain = 0


# +PATCH,//WAVES/PYTHON
# +KEEP,wgui,T=PYTHON.

def Breakpoint(caller=''):
  print("Breakpoint:",caller)
#  breakpoint()
#enddef

def debugcalc():
  print("\n*** ISPEC: ",Variables[119])
  print("\n*** ISTOKES: ",Variables[582])
  print("\n*** IBRILL: ",Variables[583])
#enddef

def GetMapNum(var):

  try: imap = DictMaps[var]
  except: imap = [-1,-1]

  return imap

#enddef GetMapNum(var)

def Calculate():
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps


  #debugcalc()
  i = 0
  #reakpoint()
  while i <= Ncalc:

    calc = Calc[i]

    if Calc[i][1] == 'VARIABLE':
      op1 = Variables[Calc[i][0]][1]
      typ1 = Variables[Calc[i][0]][2]
    elif Calc[i][1] == 'MAPPING' or Calc[i][1] == 'BONDING':
      op1 = Mapping[Calc[i][0]][2]
      typ1 = 'I'
    else:
      print("*** Error in Calculate(), invalid first operand in $CALC item ",i)
      Wexit('')
    #endif Calc[i][1] == 'VARIABLE'

    if Calc[i][4] == 'VARIABLE':
      op2 = Variables[Calc[i][3]][1]
      typ2 = Variables[Calc[i][3]][2]
    elif Calc[i][4] == 'MAPPING' or Calc[i][4] == 'BONDING':
      op2 = Mapping[Calc[i][3]][2]
      typ2 = 'I'
    elif Calc[i][4] == 'CONST':
      op2 = Calc[i][3]
      typ2 = 'I'
    else:
      print("*** Error in Calculate(), invalid second operand in $CALC item ",i)
      Wexit('')
    #endif Calc[i][4] == 'VARIABLE'

    if Calc[i][6] == 'VARIABLE':
      typr = Variables[Calc[i][5]][2]
    elif Calc[i][6] == 'MAPPING' or Calc[i][6] == 'BONDING':
      typr = 'I'
    else:
      print("*** Error in Calculate(), invalid type of result in $CALC item ",i)
      Wexit('')
    #endif Calc[i][6] == 'VARIABLE'

      # Convert all numbers to complex

    try:
      if typ1 == 'I' or typ1 == 'R' or typ1 == 'D':
        z1 = complex(op1)
      else:
        z1 = op1
      #endif
    except:
      print("*** Error in Calculate() while trying to convert",Variables[Calc[i][0]][0],"= ",op1, "***")
    #endtry

    try:
      if typ2 == 'I' or typ2 == 'R' or typ2 == 'D':
        z2 = complex(op2)
      else:
        z2 = op2
      #endif
    except:
      print("*** Error in Calculate() while trying to convert",op2, "***")
      for iv in range(Nvar+1):
        v = Variables[iv]
        if str(v[2][1]) == str(op2) or  str(v[2][3]) == str(op2) or  str(v[2][4]) == str(op2) :
           print("Check:",v[0])
           break
        #endif
      #endfor
    #endtry

    op = Calc[i][2]

    if op == '*' or op == '/' or op == '+' or op == '-':
      cline = str(z1) + op + str(z2)
      if Debug > 1:
        print("----- Calc ---")
        print("\n***** ",cline,"\n")
      #endif
      res = eval(cline)

    elif op == '.AND.' or op == '.NAND.' or op == '.OR.' or op == '.NOR.':

      z1r = z1.real
      z2r = z2.real

      if z1.real != 0: z1r = 1
      else: z1r = 0
      if z2.real != 0: z2r = 1
      else: z2r = 0

      if op == '.AND.':
        res = z1r * z2r
      elif op == '.NAND.':
        res = z1r * z2r
        if res: res = 0
        else: res = 1
      elif op == '.OR.':
        res = z1r + z2r
      elif op == '.NOR.':
        res = z1r + z2r
        if res: res = 0
        else: res = 1
      #endif

      res = res + 0j

    else:

      print("*** Error in calc: Operation ",op," is undefined. ***")
      Wexit('')

    #endif

    #reakpoint()

    if Calc[i][6] == 'VARIABLE':

      if typr == 'I':
        if res.real >= 0: res = np.floor(res.real)
        else: res = np.ceil(res.real)
        res = str(int(res))
      elif typr == 'CMPLX' or typr == 'DCMPLX':
        res = "(" + str(res.real) + "," + str(res.imag)
      else:
        res = str(res.real)
      #endif typr == 'I'

      ivar = Calc[i][5]
      var = Variables[ivar]
      var[3] = var[1]
      var[1] = res

      mbmap, mvar = GetMapNum(var[0])

      if mbmap >=0 and ivar == -mvar:
        MB = Mapping[mbmap]
        if MB[3] == 'MAPPING':
          iset = int(MB[2])
          if res != 0 and iset == 0:
            Variables[ivar][2] = 1
            MB[4] = 1
            MB[2] = 1
            nvar = MB[5]
            lvar = 5
            for i in range(nvar):
              lvar += 1
              vn = MB[lvar]
              lvar += 1
              iv = MB[lvar]
              lvar += 1
              va = MB[lvar]
              Variables[iv][1] = va
            #endfor
          #endif
        #endif

      #endif ismap[0] >= 0


#    elif Calc[i][6] == 'MAPPING':
#
#        Quit("Holla Mapping")

    else:
      print("\n*** Error in Calculate(...): Target is ",Calc[i][6])
      print("*** THIS IS NOT YET IMPLEMENTED")
      print("Check calcution",i," for variables:")
      print(Variables[calc[0]])
      print(Variables[calc[3]])
      print(Variables[calc[5]],"\n")
      return
    #endif Calc[i][6] == 'VARIABLE'

    i+= 1
  #endwhile i <= Ncalc
def CheckVetos():
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  i=0

  #print("Check 1:",MenuVeto[45])

  while i<=Nveto:

    veto = Veto[i][0]
    val = Veto[i][1]
    goal = Veto[i][2]

    if Veto[i][3] == 'VARIABLE':

      if Veto[i][4] == 'VARIABLE':

        if Variables[veto][2] != 'C':
          cval = complex(val)
          cvet = complex(Variables[veto][1])
        else:
          cval = val
          cvet = Variables[veto][1]
        #endif

        if cvet == cval:
          Variables[goal][5] = 1
        else:
          Variables[goal][5] = 0
        #endif

        if Specvar[goal][0] >= 0:
          MappingVeto[Specvar[goal][0]] = Variables[goal][5]

      elif Veto[i][4] == 'MAPPING' or Veto[i][4] == 'BONDING':

        if Variables[veto][1] == val:
          MappingVeto[goal] = 1
        else:
          MappingVeto[goal] = 0

    elif Veto[i][3] == 'MAPPING' or Veto[i][3] == 'BONDING':

      val = Mapping[i][2]

      if Veto[i][4] == 'VARIABLE':
        if Mapping[veto][2] == val:
          Variables[goal][5] = 1
        else:
          Variables[goal][5] = 0

      elif Veto[i][4] == 'MAPPING' or Veto[i][4] == 'BONDING':

        if Mapping[veto][2] == val:
          MappingVeto[goal] = 1
        else:
          MappingVeto[goal] = 0

    #enif Veto[i][3] == 'VARIABLE':

    i+= 1
  #endwhile i<Nveto:

  #print("Check 2:",MenuVeto[45])
  i=0
  while i<=Ninvveto:

    veto = InvVeto[i][0]
    val = InvVeto[i][1]
    goal = InvVeto[i][2]

    if InvVeto[i][3] == 'VARIABLE':

      if InvVeto[i][4] == 'VARIABLE':
        if Variables[veto][2] != 'C':
          cval = complex(val)
          cvet = complex(Variables[veto][1])
        else:
          cval = val
          cvet = Variables[veto][1]

        if cvet == cval:
          Variables[goal][5] = 0
        else:
          Variables[goal][5] = 1

      elif InvVeto[i][4] == 'MAPPING' or InvVeto[i][4] == 'BONDING':

        if Variables[veto][1] == val:
          MappingVeto[goal] = 0
        else:
          MappingVeto[goal] = 1

    elif InvVeto[i][3] == 'MAPPING' or InvVeto[i][3] == 'BONDING':

      val = Mapping[i][2]

      if InvVeto[i][4] == 'VARIABLE':

        if Mapping[veto][2] == val:
          Variables[goal][5] = 0
        else:
          Variables[goal][5] = 1

      elif InvVeto[i][4] == 'MAPPING' or InvVeto[i][4] == 'BONDING':

        if Mapping[veto][2] == val:
          MappingVeto[goal] = 0
        else:
          MappingVeto[goal] = 1

    #enif InvVeto[i][3] == 'VARIABLE':

    i+= 1
  #endwhile i<Ninvveto:
  #print("Check 3:",MenuVeto[45])

  i=0
  while i <= Nmenu: #MenuVeto

    menu = Wmenu[i]
    menuv = MenuVeto[i]

    #if menuv[0] == 120: #reakpoint()

    MenuVeto[i][2] = 0
    k = menuv[0]

    if k >= 0:

      val = menuv[1]
      l = menuv[2]

      if menuv[4] == 'VARIABLE':

        if Variables[k][2] != 'C':
          val = complex(val)
          vval = complex(Variables[k][1])
        else:
          val = val
          vval = Variables[k][1]

      elif menuv[4] == 'MAPPING' or  menuv[4] == 'BONDING':
        mapp = Mapping[k]
        vval = mapp[2]
      #endif menuv[4] == 'VARIABLE'

      if menuv[3] != 0:
        if vval != val:
          menuv[2] = 1
      else :
        if vval == val:
          menuv[2] = 1
      #endif menuv[3] != 0:

    #endif k >= 0:

    i += 1

  #endwhile i <= Nmenu:
  #print("Check 4:",MenuVeto[45])
  #pass #reakpoint()

  i=0
  while i <= Nmenu: #MenuAllVeto

    if i == 45: pass #reakpoint()

    menuv = MenuAllVeto[i]

    if menuv[0] <= 0:
      i += 1
      continue

    menu = Wmenu[i]

    iset = 1
    ia = 1
    while ia <= menuv[0]:

      menuvia = menuv[ia]

      k = menuvia[0]
      val = menuvia[1]
      l = menuvia[2]
      typ = menuvia[4]

      if typ == 'VARIABLE':
        if Variables[k][2] != 'C':
          val = complex(val)
          vval = complex(Variables[k][1])
        else:
          val = val
          vval = Variables[k][1]
      elif typ == 'MAPPING' or typ == 'BONDING':
        val = complex(val)
        vval = complex(Mapping[k][2])
      else:
        print("*** Error in CheckVetos::MenuAllVeto: Wrong type: ",typ)
        Wexit('')
      #endif typ == 'VARIABLE':

      if i == 45:
        pass
        #print("Check 4a:",ia,vval,val)

      if vval != val:
        iset = 0
        pass #reakpoint()
        break
      #endif vval != val:

      ia+= 1
    #endwhile ia <= menuv[0]:

    if i == 45:
      #print("Check 4b:",MenuVeto[45])
      pass #reakpoint()

    if int(MenuVeto[i][2]) != 0 or iset == 1:
      MenuVeto[i][2] = 1
      if int(MenuVeto[i][0]) == -1:
        MenuVeto[i][0] = -2
    #endif MenuVeto[i]eto[i][2] != 0 or iset == 1:

    if i == 45:
      pass
      #print("Check 4c:",MenuVeto[45])
    i += 1
  #endwhile i <= Nmenu:
  #print("Check 5:",MenuVeto[45])

def debugmapping():
  global Variables
  print("\nCheckMapping:")
  print(Variables[284])
  print(Variables[116])

def CheckMapping(kmap=-1):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

  for mm in range(Nmap+1):

    #reakpoint()

    if kmap == -1: m = mm
    else: m = kmap

    M = Mapping[m]
    nvar = M[5]
    iset = 1

    for i in range(nvar):
      idx = 5 + i*3
      vnam = M[idx+1]
      ivar = M[idx+2]
      var = Variables[ivar]
      soll = str(M[idx+3])
      #print("CheckMapping:",i,vnam,ivar,soll,var)
      if soll != var[1]:
        iset = 0
        #reakpoint()
        break
    #for i in range(nvar+1)

    if not iset:

      typ = M[3]

      if typ == 'BONDING':

        M[4] = M[2]
        M[2] = 0

        i=0
        while i < M[5]:
          ivar = M[7+i*3]
          var = Variables[ivar]
          Variables[ivar][3] = Variables[ivar][1]
          if Debug > 1: print("CheckMapping:",i," ",ivar," ",var)
          if var[2] == 'C': Variables[ivar][1] = ''
          else: Variables[ivar][1] = '0'
          i+=1
        #endwhile i <= M[5]

      elif typ == 'MAPPING':

        M[4] = M[2]
        M[2] = 0

      #endif typ == 'MAPPING'

    #if not iset

    if kmap != -1: break

  #for mm in range(Nmap+1)
  #debugmapping()

#def CheckMapping()

def CheckAll(kmenu,kitem,kvar):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps

# Checks triggers, i.e. itrig set, and sets variables of mappings/bondings.
# Then Calculate(), CheckVetos(), CheckButtons() are called.
# If itrig is set, corresponding menu is triggered.


  #reakpoint()
  itemt = kitem + 1
  if kitem+2 >= len(Wmenu[kmenu]): return

  typ = Wmenu[kmenu][kitem+1]

  if typ == 'MAPPING' or typ == 'BONDING':
    kmap = Wmenu[kmenu][kitem + 2]
    mp = Mapping[kmap]
    ivar = abs(mp[1][1])
    #print(Variables[ivar])
    Variables[ivar][3] = Variables[ivar][1]
    Variables[ivar][1] = mp[2]
    #print(Variables[ivar])

  itrig = -1
  Iback = -11
  i=0

  while i <= Ntrigger and itrig == -1:

    if Wmenu[kmenu][itemt] == 'MAPPING' and \
    str( Mapping[kmap][2]) == '1' and \
    Trigger[i][1] == 'MAPPING' and \
    Trigger[i][0] == kmap \
    or \
    Wmenu[kmenu][itemt] == 'BONDING' and \
    str(Mapping[kmap][2]) == '1' and \
    Trigger[i][1] == 'BONDING' and \
    Trigger[i][0] == kmap \
    or \
    Wmenu[kmenu][itemt] == 'VARIABLE' and \
    Variables[kvar][1] == '1' and \
    Trigger[i][1] == 'VARIABLE' and Trigger[i][0] == kvar \
    or \
    Wmenu[kmenu][itemt] == 'TOGGLE' and \
    Variables[kvar][1] == '1' and \
    Trigger[i][1] == 'VARIABLE' and Trigger[i][0] == kvar:

      itrig = i
      break

    i+= 1
  #endwhile i <= Ntrigger and itrig == -1:

  # { check bondings, i.e. depending variables are reset, if bonding is not set
  #   *** Attention: no recursion, i.e. sequentially check in loop

#+self,if=catrace.
#  print()
#+self.

  if Wmenu[kmenu][itemt] == 'MAPPING' or Wmenu[kmenu][itemt] == 'BONDING':
    if Mapping[kmap][2]:
      m = 0
      while m < Mapping[kmap][5]:
        # attention: all variables are set, even if single veto occurs,
        # i.e. mapping will be reset.
        isvar = Mapping[kmap][7+3*m]
        if Variables[isvar][5] == 0: # i.e. no veto
          Variables[isvar][3] = Variables[isvar][1]
          Variables[isvar][1] = Mapping[kmap][8+3*m]
          #Mapping[kmap][6+3*m] = Mapping[kmap][8+3*m]
        #endif Variables[kvar][5] == 0
        m+= 1
      #endwhile m < Mapping[kvar][5]:
    elif Mapping[kmap][2] == 0 and Mapping[kmap][3] == 'BONDING':
      m = 0
      while m < Mapping[kmap][5]:
        isvar = Mapping[kmap][7+3*m]
        if Variables[isvar][5] == 0: # i.e. no veto
          itype = Variables[isvar][2]
          if itype == 'C':
            #Mapping[kmap][6+3*m] = ' '
            Variables[isvar][3] = Variables[isvar][1]
            Variables[isvar][1] = ''
          else:
            Variables[isvar][3] = Variables[isvar][1]
            Variables[isvar][1] = '0'
            #Mapping[kmap][6+3*m] = '0'
          #endif itype == 'C':
        #endif Variables[kvar][5] == 0
        m+= 1
      #endwhile m < Mapping[kvar][5]:

    #endif Mapping[kvar][2]:

  #endif Wmenu[kmenu][itemt] == 'MAPPING' or Wmenu[kmenu][itemt] == 'BONDING':

  #Map_to_Var()

  Calculate()
  CheckMapping()
  CheckVetos()
  CheckButtons()

  if itrig != -1:
    if \
    (Trigger[itrig][1] == 'MAPPING'\
    and Mapping[Trigger[itrig][0]][2] != 0) \
    or \
    (Trigger[itrig][1] == 'MAPPING' and \
    Mapping[Trigger[itrig][0]][2] != 0) \
    or \
    (Trigger[itrig][1] == 'TOGGLE' and \
    Variables[Trigger[itrig][0]][1] != 0) \
    or \
    (Trigger[itrig][1] == 'VARIABLE' and \
    Variables[Trigger[itrig][0]][1] != 0) :
      #Istack+=1
      #$iback[$istack] = $ismenu
      #$posx = $Wmenu[$ipmenu]->x()
      #$posy = $Wmenu[$ipmenu]->y()
      #Wmenu[Ipmenu].destroy()
      Iback = Imenu
      Imenu = Trigger[itrig][2]
      pmenu(Imenu)
    #endif
  #endif itrig != -1

def GetFocusWidget(kmenu):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  widget = None
  if kmenu >= 0 and kmenu < len(Pmenu):
    widget = Pmenu[kmenu].focus_get()
  return widget

def CheckButtons():
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  global \
  T_color,Eb_color,F_color,Veto_color,Passiv_color,Bg_color,B_color,\
  Select_color,Select_color,Select_color,Deselect_color, \
  Fgcol,Bgcol,Afgcol,Abgcol,Hlcol,Hlbcol,Vfgcol,Vbgcol


  M = Imenu
  i = 1

  #if M == 57: #reakpoint()

  if len(SMitem[M]) == 0: return

  Nsitem = SMitem[M][0]

  if Nsitem != SMitem[M][0]:
    exit("*** CheckButtons: Nsitem != SMitem[Imenu][0]")

  while i <= Nsitem :

    if SMitem[M][i][1] == 'MENU' or SMitem[M][i][1] == 'SELECT':

      if SMitem[M][i][3]:
        SMitem[M][i][0].configure(fg= Fgcol, bg=Select_color)
      elif SMitem[M][i][2]:
        SMitem[M][i][0].configure(fg= Vfgcol, bg=Vbgcol)
      else:
#        print("CheckButton: ",i," ",SMitem[M][i])
        SMitem[M][i][0].configure(fg= Fgcol, bg=B_color)
      #endif SMitem[M][i][3]

    elif SMitem[M][i][1] == 'VARIABLE':

      ivar = SMitem[M][i][2]

      if Variables[ivar][5]:
        vcolor = Vfgcol
        vstate = DISABLED
        selcol = 'gray'
      else:
        vcolor = 'black'
        vstate = NORMAL
        selcol = 'white'
      #endif Variables[ivar][5]

      if Variables[ivar][1]:
        SMitem[M][i][0].configure(fg=vcolor,state=vstate,bg=selcol)
      else:
        SMitem[M][i][0].configure(fg=vcolor,state=vstate,bg=selcol)
      #endif Variables[ivar][1]
    elif SMitem[M][i][1] == 'TOGGLE':

      ivar = SMitem[M][i][2]

      if Variables[ivar][5]:
        vcolor = Vfgcol
        vstate = DISABLED
        selcol = Deselect_color
      else:
        vcolor = Fgcol
        vstate = NORMAL
        selcol = Select_color

      if Variables[ivar][1]:
        SMitem[M][i][0].configure(fg=vcolor,state=vstate,bg=selcol,relief=SUNKEN)
      else:
        SMitem[M][i][0].configure(fg=vcolor,state=vstate,bg=selcol,relief=RAISED)
      #endif
    elif SMitem[M][i][1] == 'MAPPING' or SMitem[M][i][1] == 'BONDING':

      imap = SMitem[M][i][2]

      fgcol = Fgcol
      bgcol = Select_color
      afgcol = Afgcol
      abgcol = Abgcol
      hlcol = Hlcol
      hlbcol = Hlbcol
      vfgcol = Vfgcol
      vbgcol = Deselect_color
      reli = RAISED

      if MappingVeto[imap] != 0: #veto
        fgcol = vfgcol
        bgcol = vbgcol
        abgcol = vbgcol
        vstate = 'disable'
      elif Mapping[imap][2] != 0: # Mapping/Bonding status is active
        bgcol = Select_color
        vstate = 'normal'
        reli = SUNKEN
      else:
        bgcol = Deselect_color
        vstate = 'normal'
      #if MappingVeto[imap] != 0:

      SMitem[M][i][0].configure(bg=bgcol,fg=fgcol, relief=reli)
    #endif SMitem[M][i][1] == 'MENU':

    i+= 1
  #endwhile i <= Nsitem:


def Up(event,kmenu,kitem):

  if kmenu == -1:
    if kitem == 2:
      WGmain.WaveIn.focus()
    elif kitem == 3:
      WGmain.WaveRun.focus()
    elif kitem == 4:
      WGmain.WavePlot.focus()
    elif kitem == 1:
      WGmain.Exit.focus()
  #endif kmenu == -1

  if kmenu >= 0:
    ki = kitem
    l = len(SMitem[kmenu])
    if ki == 0: ki = l - 1
    #print("kitem,len,ki",kitem,l,ki,"\n",SMitem[kmenu][ki][0])
    SMitem[kmenu][ki][0].focus()
    return
  #endif kmenu >= 0

#def Up(event,kmenu,kitem)

def Down(event,kmenu,kitem):

  if kmenu == -1:
    if kitem == 1:
      WGmain.WaveRun.focus()
    elif kitem == 2:
      WGmain.WavePlot.focus()
    elif kitem == 3:
      WGmain.Exit.focus()
    elif kitem == 4:
      WGmain.WaveIn.focus()
    return
  #endif kmenu == -1

  if kmenu >= 0:
    ki = kitem + 2
    l = len(SMitem[kmenu])
    if ki == l: ki = 1
    #print("kitem,len,ki",kitem,l,ki,"\n",SMitem[kmenu][ki][0])
    SMitem[kmenu][ki][0].focus()
    return
  #endif kmenu >= 0

#def Down(event,kmenu,kitem)

def MouseIn(event):
  event.widget.focus()
#enddef MouseIn(event)

def FocusIn(event,kmenu,kitem,kvar):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  global \
  T_color,Eb_color,F_color,Veto_color,Passiv_color,Bg_color,B_color,\
  Select_color,Select_color,Select_color,Deselect_color, \
  Fgcol,Bgcol,Afgcol,Abgcol,Hlcol,Hlbcol,Vfgcol,Vbgcol


  if kvar >= 0: quit("focusin: kvar>=0")

  Imenu = kmenu
  ew = event.widget
  key=event.keysym


  if kmenu == -1:
    if kitem == 0:
      WGmain.WaveIn.focus()
    elif kitem == 1:
      WGmain.WaveRun.focus()
    elif kitem == 2:
      WGmain.WavePlot.focus()
    elif kitem == 3:
      WGmain.Exit.focus()
  #endif kmenu == -1

  #if Ical == 17:  quit("Ende in FocusIn")

  ivar = 0
  if kmenu >= 0:
    l = len(SMitem[kmenu])
    if kitem + 1 <= l:
      if SMitem[kmenu][kitem+1][1] == 'VARIABLE':
        ivar = 1
    #endif kitem + 1 <= l
  #endif kmenu >= 0

  if ivar == 0: ew.configure(fg=Afgcol)
  if kvar == -11:
    ew.configure(fg=Afgcol)
    event.widget.focus()
    return
  elif kvar == -12:
    ew.configure(fg=Afgcol,bg=Hlbcol)
    event.widget.focus()
    return
  #endif kvar == -12

  if kmenu < 0:
    return
  #endif kmenu < 0


  if Debug > 0:
    print("\n\n FocusIn: event, key, kmenu, kitem, kvar:")
    print(event," ",key," ",kmenu," ",kitem," ",kvar)
    print("ew :",ew)
    print("Kmitem, :",Kmitem)

    if Debug > 1:
      if kmenu >= 0:
        print("SMitem[kmenu]: \n",SMitem[kmenu])
        print("len(SMitem[kmenu]): ",len(SMitem[kmenu]))
      #endif kmenu >= 0
    #endif Debug > 1

  #endif Debug > 0

  if (kmenu >=0 and key == 'Return'):
#  if (kmenu >=0 and (key == 'Return' or key == 'Tab')):

    styp = SMitem[kmenu][kitem+1][1]
    if styp == "VARIABLE":
      ivar = SMitem[kmenu][kitem+1][2]
      var = Variables[ivar]
      val = ew.get()
      if var[1] != val:
        var[3] = var[1]
        var[1] = val
        Ifocus = kitem
        pmenu_update(kmenu)
        Ifocus = -1
        return
      #endif var[1] != var[3]
    #endif styp == "VARIABLE"

    menu = Wmenu[kmenu]
    #print("\n\nFocusIn:",menu)

    if styp == 'TOGGLE':
      jvar = SMitem[kmenu][kitem+1][2]
      for i in range(len(menu)):
        item = menu[i]
        if type(item) == str and item == styp and menu[i+2] == jvar:
          break
        #endif type(item) == str and item == styp and menu[i+2] == jvar
      #endfor i in range(len(menu)):
    elif styp == 'MAPPING':
      jvar = SMitem[kmenu][kitem+1][2]
      for i in range(len(menu)):
        item = menu[i]
        if type(item) == str and item == styp and menu[i+1] == jvar:
          break
        #endif type(item) == str and item == styp and menu[i+2] == jvar
      #endfor i in range(len(menu)):
      ToggleVar(kmenu,i-1,jvar)
    elif styp == 'BONDING':
      jvar = SMitem[kmenu][kitem+1][2]
      for i in range(len(menu)):
        item = menu[i]
        if type(item) == str and item == styp and menu[i+1] == jvar:
          #print("FocusIn: BONDING found")
          break
        #endif type(item) == str and item == styp and menu[i+2] == jvar
      #endfor i in range(len(menu)):
      ToggleVar(kmenu,i-1,jvar)
    #endif key == 'Return' and (styp == 'TOGGLE' or styp = 'MAPPING' or styp == 'BONDING'):

  # endif key == 'Return' or 'Tab':

  Kmitem=-1

  FIOitem = 0

  #end if kvar == -1:

  event.widget.focus()

  Debug=0


# enddef FocusIn(event,kmenu,kitem,kvar):

def noFocusInArray(event,kmenu,kitem,kvar):
  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  global \
  T_color,Eb_color,F_color,Veto_color,Passiv_color,Bg_color,B_color,\
  Select_color,Select_color,Select_color,Deselect_color, \
  Fgcol,Bgcol,Afgcol,Abgcol,Hlcol,Hlbcol,Vfgcol,Vbgcol

  FocusIn(event,kmenu,kitem,kvar)
#enddef FocusInArray(event,kmenu,kitem,kvar)

def FocusOut(event,kmenu,kitem,kvar):

# This function updates Variables[...]

  global \
  Wave, Root, WaveOut, Editor, WinGeo, \
  Debug,FWAVEIN,FWVS,Wavein,WaveinO,Wmenu,Mapping,MenuVeto,MenuAllVeto,NMenuAllVeto,\
  WAVECom, ROOTCom, EWOUTCom, EDICom, MenuActive, Nmenuactive, \
  MappingVeto,Veto,InvVeto,Variables,Arrays,Specvar,Trigger,Calc,Help,NHelp,Nmenu,\
  Nmenuveto,NmenuOld,Mother,MenuMother,MenuOld,Daughter,IMother,Nveto,\
  Ninvveto,Nmap,Nvar,Iarr,Narr,Ntrigger,Ncalc,NULL,ONE,MONE,SNULL,SONE,SMONE,Lastvar,\
  Nwavein,kWaveinRead, KWAVES,MMitem,Nmitem,Kmitem,Imenu,Ipmenu,\
  Kmitemold, Iback, Istak, Tcolor, Vetocolor, SFrame, SComment, SMitem, \
  VarToWaveIn, PosX, PosY, WinPos, Nsitem,Pmenu,PadX,PadY,SMexist, \
  I,ZONE,ZNULL,Ical,Lmitem,FIOitem,PMenuGeo, Nfocus, MyWavesFont,Ifocus, \
  ScreenW,ScreeH,WinX,WinY,CanW,CanH,ClearCanvas,DictVars,Warnings,DictMaps
  global \
  T_color,Eb_color,F_color,Veto_color,Passiv_color,Bg_color,B_color,\
  Select_color,Select_color,Select_color,Deselect_color, \
  Fgcol,Bgcol,Afgcol,Abgcol,Hlcol,Hlbcol,Vfgcol,Vbgcol


  ew = event.widget
  key=event.keysym

  Nfocus = 0


  if kvar == -12:
    ew.configure(fg=Fgcol,bg='green')
    return
  elif kvar == -11:
    ew.configure(fg=F_color)
    return
  #endif kvar == -12

  ivar = 0
  if kmenu >= 0:

    menu = Wmenu[kmenu]

    l = len(SMitem[kmenu])

    if kitem + 1 <= l:

      if SMitem[kmenu][kitem+1][1] == 'VARIABLE':

        ivar = 1

        jvar = SMitem[kmenu][kitem+1][2]
        for i in range(len(menu)):
          item = menu[i]
          if type(item) == str and item == 'VARIABLE' and menu[i+2] == jvar:
            break
          #endif type(item) == str and item == styp and menu[i+2] == jvar
        #endfor i in range(len(menu)):

        #print("focusout:: jvar, Variables[jvar]",jvar,Variables[jvar])
        val = str(ew.get())
        prev = Variables[jvar][1]
        Variables[jvar][3] = Variables[jvar][1]
        Variables[jvar][1] = val
        is_arr_ctrl = Variables[jvar][6]
        if is_arr_ctrl > -1 and val != prev:
          pmenu_update(kmenu)
        #endif is_arr_ctrl > -1
      elif SMitem[kmenu][kitem+1][1] == 'ARRAY':
        Quit("Array in FocusOut")
      #endif SMitem[kmenu][kitem+1][1] == 'VARIABLE'
    #endif kitem + 1 <= l:

  #endif kmenu >= 0

  Debug = 0

  if Debug > 0:

    print("\n\n event, key, kmenu, kitem, kvar:")
    print(event," ",key," ",kmenu," ",kitem," ",kvar)
    print("ew :",ew)

    if Debug > 1:
      if kmenu >= 0:
        print("SMitem[kmenu]: \n",SMitem[kmenu])
        print("len(SMitem[kmenu]): ",len(SMitem[kmenu]))
      #endif kmenu >= 0
    #endif Debug > 1

  #endif Debug > 0

  if key != '??' and kmenu >= 0:

    if key == 'Return' or key == 'Tab':

      val = ew.get()
      print("FocusOut, key, val:",key,val)
      Wmenu[kmenu][kitem] = val

      Variables[kvar][3] = Variables[kvar][1]
      Variables[kvar][1] = Wmenu[kmenu][kitem]

      CheckAll(kmenu,kitem,kvar)

    # endif key == 'Return':

  #endif key != '??':

#  Kmitem=-1

  if kvar == -1:

    # Widgets of main menu {

    i = 0
    while i <= Nmitem:
      widg = MMitem[i][0]
#      if widg == ew:
#        Kmitem = i
#        widg.configure(fg = Bg_color)
#      else:
      widg.configure(fg = F_color)
      i = i + 1
    #endwhile i <= Nmitem:

    # }Widgets of main menu
  elif kvar == -2:

#focuskvar2{
    Debug = 0


    if Lmitem == 1:
        ew = 0
    #endif Lmitem == 1:

    if Debug > 1:
      print("\n focuskvar2: \n kmenu, kvar, FIOitem: ",kmenu," ",kvar," ",FIOitem)
      print("Wmenu[kmenu]: \n",Wmenu[kmenu])
      print("ew: ",ew,"\n")
    #endif Debug > 1:

    if Lmitem == 0: CheckButtons()

#    typ = SMitem[kmenu][kitem]
#    if type(typ) == list and typ[1] == 'MENU':
#      typ[0].configure(fg='yellow')

    i = 1
    while i < len(SMitem[kmenu]):

      widg = SMitem[kmenu][i][0]
      #if widg == 0: break

      if widg.winfo_exists() == 0:
        i+= 1
        continue
      #endif widg.winfo_exists() == 0

      typ = SMitem[kmenu][i][1]

      if Debug > 0: print("FocusIn2: i, widg, typ: ",i," ",widg," ",typ)

      if typ == 'OkButton' \
      or typ == 'VARIABLE' \
      or typ == 'MENU' \
      or typ == 'HelpButton':
        i+= 1
        continue
      #endif typ == 'OkButton'

      if widg == ew:
        Kmitem = i
      #endif widg == ew:

      if typ == 'MAPPING' or typ == 'BONDING':

        imap = SMitem[kmenu][i][2]
        mapp = Mapping[imap]
        istat = mapp[2]
        iveto = MappingVeto[imap]
        fgcol = F_color
        reli = RAISED

        if iveto:
          bgcol = Deselect_color
          fgcol = Vfgcol
        else:
          if istat:
#            fgcol = Hlcol
            bgcol = Select_color
            reli = SUNKEN
          else:
            bgcol = Deselect_color
          #endif istat:
        #endif iveto:

        widg.configure(fg=fgcol,bg=bgcol,relief=reli)
      elif typ == 'TOGGLE':

        ivar = SMitem[kmenu][i][2]
        if Debug > 1: print("ivar: ",ivar)
        var = Variables[ivar]

        if Debug > 1: print(Variables[ivar])

        iveto = var[5]
        fgcol = F_color

        bgcol = Deselect_color
        reli = RAISED
        if var[1] == '1':
          bgcol = Select_color
          reli = SUNKEN
        #endif var[1] == '1':

        if iveto:
          fgcol = Vfgcol
        #endif iveto:

        if Debug > 1:
          print(kmenu," ",ivar," ",Variables[ivar])
          print(fgcol," ",bgcol," ",reli)
        #endif Debug > 1:

        widg.configure(relief=reli, \
        bg = bgcol, \
        activebackground = bgcol,\
        highlightbackground = bgcol \
        )

      else:
        print("*** Error in FocusIn/Out: Unknown typ: ",typ)
      #endif typ == 'MAPPING' or typ == 'BONDING':

      i+= 1
    #endwhile i <= Nmitem:
    Debug = 0
#}focuskvar2

  FIOitem = 1

  #end if kvar == -1:

  Debug = 0

# enddef FocusOut(event,kmenu,kitem,kvar):

#################################################################

#begin of wgui

def WAVESexit(ev):
  sys.exit()
#enddef


Pmenu = []
PMenuGeo = []

WGmain = Tk()
WGmain.bind("<Enter>",lambda event, kmenu=-1 : MenuEnter(event,kmenu))
WGmain.bind("<FocusIn>",lambda event, kmenu=-1 : MenuEnter(event,kmenu))

T_color = 'white'
Eb_color = 'blue'
F_color = 'black'
Veto_color = 'gray'
Passiv_color = 'gray'
Bg_color = 'yellow'
B_color = 'blue'
Select_color = 'magenta'
Select_color = 'cyan'

Select_color = 'red'
Deselect_color = 'blue'

Fgcol = 'black'
Bgcol = 'blue'
Afgcol = 'yellow'
Abgcol = 'blue'
Hlcol = 'yellow'
Hlbcol = 'red'
Vfgcol = 'gray'
Vbgcol = 'blue'

T_color = 'white'
Eb_color = 'blue'
F_color = 'white'
Veto_color = 'black'
Passiv_color = 'gray'
Bg_color = 'yellow'
B_color = 'blue'
Select_color = 'magenta'
Select_color = 'cyan'

Select_color = 'red'
Deselect_color = 'blue'

Fgcol = 'white'
Bgcol = 'blue'
Afgcol = 'yellow'
Abgcol = 'blue'
Hlcol = 'yellow'
Hlbcol = 'red'
Vfgcol = 'cyan'
Vbgcol = 'blue'

Nsitem = -1
Nfocus = 0

screen_width = WGmain.winfo_screenwidth()
screen_height = WGmain.winfo_screenheight()

wingeo = WinGeo.split()

wid = int(float(wingeo[0])*screen_width)
hei = int(float(wingeo[1])*screen_width)
posx = int(float(wingeo[2])*screen_width)
posy = int(float(wingeo[3])*screen_height)

WinPos = '+' + str(int(posx-0.2*screen_width)) + '+' + str(int(posy-0.5*screen_height))
#wgeo = str(wid) + 'x' + str(hei) + '+' + str(posx) + '+' + str(posy)
wgeo = '+' + str(posx) + '+' + str(posy)

readwavein()
readwvs()

#reakpoint()

kWaveinRead += 1

PadX = 5
PadY = 3

Istack = 0

Iback.append(Istack)

WGmain.configure(background = Bg_color)
WGmain.title('WAVES')
WGmain.geometry(wgeo)

F_color = 'white'

WGmain.WaveIn = Button(WGmain,
                       name = 'bWaveIn',
                       text = 'Setup input',
                       fg = F_color, bg = B_color,
                       activeforeground = Bg_color, activebackground = B_color,
                       highlightcolor = Bg_color, highlightbackground = B_color,
                       font = MyWavesFont)

WGmain.WaveIn.bind('<Return>',lambda event: setup_input(event))
WGmain.WaveIn.bind('<Button-1>',lambda event: setup_input(event))
WGmain.WaveIn.bind('<Up>',lambda event, kmenu=-1, kitem=1: Up(event,kmenu,kitem))
WGmain.WaveIn.bind('<Down>',lambda event, kmenu=-1, kitem=1: Down(event,kmenu,kitem))

WGmain.WaveIn.focus()

WGmain.WaveRun = Button(WGmain,
                        name = 'bWaveRun',
                        text = 'Run WAVE',
                        fg = F_color, bg = B_color,
                        activeforeground = Bg_color, activebackground = 'blue',
                        highlightcolor = Bg_color, highlightbackground = 'blue',
                        font = MyWavesFont)
                        #font = ('arial', 16, 'bold'))

WGmain.WaveRun.bind('<Return>',lambda event: runwave(event))
WGmain.WaveRun.bind('<Button-1>',lambda event: runwave(event))
WGmain.WaveRun.bind('<Up>',lambda event, kmenu=-1, kitem=2: Up(event,kmenu,kitem))
WGmain.WaveRun.bind('<Down>',lambda event, kmenu=-1, kitem=2: Down(event,kmenu,kitem))


WGmain.WavePlot = Button(WGmain,
                         name = 'bWavePlot',
                         text = 'Plot results',
                         fg = F_color, bg = B_color,
                         activeforeground = Bg_color, activebackground = 'blue',
                         highlightcolor = Bg_color, highlightbackground = 'blue',
                         font = MyWavesFont)
                        #font = ('arial', 16, 'bold'))

WGmain.WavePlot.bind('<Return>',lambda event: waveplot(event))
WGmain.WavePlot.bind('<Button-1>',lambda event: waveplot(event))
WGmain.WavePlot.bind('<Up>',lambda event, kmenu=-1, kitem=3: Up(event,kmenu,kitem))
WGmain.WavePlot.bind('<Down>',lambda event, kmenu=-1, kitem=3: Down(event,kmenu,kitem))

WGmain.Exit = Button(WGmain,
                     name = 'bWaveExit',
                     text = 'Exit', fg = F_color, bg = 'red',
                     activeforeground = Bg_color, activebackground = 'red',
                     highlightcolor = Bg_color, highlightbackground = 'red',
                     font = MyWavesFont)
                    #font = ('arial', 16, 'bold'))

WGmain.Exit.bind('<Button-1>',lambda event: Wexit(event))
WGmain.Exit.bind('<Return>',lambda event: Wexit(event))
WGmain.Exit.bind('<Up>',lambda event, kmenu=-1, kitem=4: Up(event,kmenu,kitem))
WGmain.Exit.bind('<Down>',lambda event, kmenu=-1, kitem=4: Down(event,kmenu,kitem))

WGmain.WaveIn.pack(fill = 'x', pady = PadY, padx = PadX)
WGmain.WaveRun.pack(fill = 'x', pady = PadY, padx = PadX)
WGmain.WavePlot.pack(fill = 'x', pady = PadY, padx = PadX)
WGmain.Exit.pack(fill = 'x', pady = PadY, padx = PadX)

mmitem=[WGmain.WaveIn,'bWaveIn']
Nmitem = Nmitem + 1
MMitem.append(mmitem)

mmitem=[WGmain.WaveRun,'bWaveRun']
Nmitem = Nmitem + 1
MMitem.append(mmitem)


mmitem=[WGmain.WavePlot,'bWavePlot']
Nmitem = Nmitem + 1
MMitem.append(mmitem)

mmitem=[WGmain.Exit,'bExit']
Nmitem = Nmitem + 1
MMitem.append(mmitem)

kmitem=0
while kmitem <= Nmitem :
    MMitem[kmitem][0].bind('<FocusIn>',lambda event, kmenu=-1, kitem=kmitem, kvar=-1: FocusIn(event,kmenu,kitem,kvar))
    MMitem[kmitem][0].bind('<FocusOut>',lambda event, kmenu=-1, kitem=kmitem, kvar=-1: FocusOut(event,kmenu,kitem,kvar))
    MMitem[kmitem][0].bind('<Enter>',lambda event, kmenu=-1, kitem=kmitem, kvar=-1: FocusIn(event,kmenu,kitem,kvar))
    MMitem[kmitem][0].bind('<Leave>',lambda event, kmenu=-1, kitem=kmitem, kvar=-1: FocusOut(event,kmenu,kitem,kvar))
    kmitem = kmitem + 1

WGmain.attributes('-topmost', 1)
WGmain.mainloop()
