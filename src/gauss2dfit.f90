!------------------------------------------------------------------------------
! Version 23-July-1998                                       File: gauss2dfit.f
!------------------------------------------------------------------------------
! Copyright N. Cardiel & J. Gorgas, Departamento de Astrofisica
! Universidad Complutense de Madrid, 28040-Madrid, Spain
! E-mail: ncl@astrax.fis.ucm.es or fjg@astrax.fis.ucm.es
!------------------------------------------------------------------------------
! This routine is free software; you can redistribute it and/or modify it
! under the terms of the GNU General Public License as published by the Free
! Software Foundation; either version 2 of the License, or (at your option) any
! later version. See the file gnu-public-license.txt for details.
!------------------------------------------------------------------------------
!omment
!
! SUBROUTINE GAUSS2DFIT(NBUFF,IX1,IX2,IY1,IY2,LGUESS,
!                       X0,Y0,SIGMAX,SIGMAY,BETA,AMP,CTE,
!                       EX0,EY0,ESIGMAX,ESIGMAY,EBETA,EAMP,ECTE,
!                       EEX0,EEY0,EESIGMAX,EESIGMAY,EEBETA,EEAMP,EECTE,
!                       X0_,Y0_,SIGMAX_,SIGMAY_,AMPX_,AMPY_,CTEX_,CTEY_,
!                       AREA1,AREA2,AREA3,EAREA1,EAREA2,EAREA3,
!                       YRMSTOL,NSIMUL,IMODE,LSHOW)
!
! Input: NBUFF,IX1,IX2,IY1,IY2,YRMSTOL,NSIMUL,IMODE,LGUESS,LSHOW
! Input (COMMON): IMAGEN()
! Input/Output: X0,Y0,SIGMAX,SIGMAY,AMP,CTE,
! Output: EX0,EY0,ESIGMAX,ESIGMAY,EAMP,ECTE
! Output: EEX0,EEY0,EESIGMAX,EESIGMAY,EEAMP,EECTE
! Output: X0_,Y0_,SIGMAX_,SIGMAY_,AMPX_,AMPY_,CTEX_,CTEY_
! Output: AREA1,AREA2,AREA3,EAREA1,EAREA2,EAREA3
!
! Numerical fit of a 2D elliptical gaussian (using DOWNHILL):
! Z(X,Y)=CTE+AMP*
!  EXP[
!       -(X-X0)^2/(2*SIGMAX^2)
!       -(Y-Y0)^2/(2*SIGMAY^2)
!       -BETA*(X-X0)*(Y-Y0)/(SIGMAX*SIGMAY)
!     ]
!
! INTEGER NBUFF -> buffer to be fitted
! INTEGER IX1,IX2,IY1,IY2 -> limits of the box to be fitted (pixels)
! LOGICAL LGUESS -> if .TRUE., X0, Y0, SIGMAX, SIGMAY, BETA, AMP and CTE are
!                   an initial guess of the final fit
! REAL X0,Y0 -> center of the fitted gaussian
! REAL SIGMAX,SIGMAY -> rms lengths of the major and minor axes
! REAL BETA -> measure of the position-angle difference between the principal
!              axes of the ellipse and the coordinate axes (x,y)
! REAL AMP -> peak amplitude
! REAL CTE -> additive constant
! REAL EX0,EY0,ESIGMAX,ESIGMAY,EBETA,EAMP,ECTE -> errors due to the propagation
!                                                 of pixel errors (simulations)
! REAL EEX0,EEY0,EESIGMAX,EESIGMAY,EEBETA,EEAMP,EECTE -> errors due to the use
!                                     of a numerical method (rms from DOWNHILL)
! REAL YRMSTOL -> stopping criterion for DOWNHILL
! INTEGER NSIMUL -> number of simulations to compute errors
! INTEGER IMODE -> IMODE=0 minimize distance; IMODE=1 minimize area
! REAL X0_,Y0_,SIGMAX_,SIGMAY_,AMPX_,AMPY_,CTEX_,CTEY_ -> parameters of 1D fits
! AREA1,EAREA1 -> integrated signal in the data (& error through simulations)
!                 (note that the cte factor is subtracted)
! AREA2,EAREA2 -> integrated signal in the fit (& error through simulations)
!                 (note that the cte factor is subtracted)
! AREA3,EAREA3 -> integrated signal in the fit (& error through simulations)
!                 (numerical integration)
! LOGICAL LSHOW -> if .TRUE. show intermediate results
!
! The data in the box (and the simulated data) are divided by the maximum
! absolute value in the box (FSCALE; 1 if it is zero or not finite) before
! the fits, so that the result does not depend on the units of the image:
! the stopping criterion of DOWNHILL is an absolute tolerance on the sum of
! squared residuals, and is therefore relative to the square of that peak
! value. Since the normalised data have a peak of 1, the tolerance used is
! MIN(YRMSTOL,YRMSTOLMAX), with YRMSTOLMAX=1E-9 (the default YRMSTOL of
! the main program, 1E-5, gives a precision of only ~1E-3 pixels in the
! center and ~1E-3 in the relative sigmas of noise-free profiles, and
! 1E-9 ~1E-5). X0, Y0, SIGMAX, SIGMAY and BETA are not affected by this
! scaling; AMP, CTE, AMPX_, AMPY_, CTEX_, CTEY_, the areas and their errors
! are returned in the units of the image (also the initial guess of AMP
! and CTE is given in those units). On return, IMAGEN_ contains the data
! (or the last simulated data) in the units of the image.
!
!omment
!------------------------------------------------------------------------------
        SUBROUTINE GAUSS2DFIT(NBUFF,IX1,IX2,IY1,IY2,LGUESS, &
         X0,Y0,SIGMAX,SIGMAY,BETA,AMP,CTE, &
         EX0,EY0,ESIGMAX,ESIGMAY,EBETA,EAMP,ECTE, &
         EEX0,EEY0,EESIGMAX,EESIGMAY,EEBETA,EEAMP,EECTE, &
         X0_,Y0_,SIGMAX_,SIGMAY_,AMPX_,AMPY_,CTEX_,CTEY_, &
         AREA1,AREA2,AREA3,EAREA1,EAREA2,EAREA3, &
         YRMSTOL,NSIMUL,IMODE,LSHOW) 
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_IMAGEN_
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_imagen_.inc'
!
        INTEGER NBUFF
        INTEGER IX1,IX2,IY1,IY2
        LOGICAL LGUESS
        REAL X0,Y0,SIGMAX,SIGMAY,BETA,AMP,CTE
        REAL EX0,EY0,ESIGMAX,ESIGMAY,EBETA,EAMP,ECTE
        REAL EEX0,EEY0,EESIGMAX,EESIGMAY,EEBETA,EEAMP,EECTE
        REAL X0_,Y0_,SIGMAX_,SIGMAY_,AMPX_,AMPY_,CTEX_,CTEY_
        REAL AREA1,AREA2,AREA3,EAREA1,EAREA2,EAREA3
        REAL YRMSTOL
        INTEGER NSIMUL
        INTEGER IMODE
        LOGICAL LSHOW
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
!
        REAL FMEAN0
!
        INTEGER NSIMULMAX
        PARAMETER(NSIMULMAX=1000)                !numero maximo de simulaciones
        REAL PI2
        PARAMETER(PI2=6.283185307)               !2 x pi
        REAL SQRT2PI
        PARAMETER(SQRT2PI=2.506628275)           !sqrt(2 x pi)
!
        INTEGER IX1_,IX2_,IY1_,IY2_
        INTEGER I,J,ISIMUL
        INTEGER NP
        INTEGER NSEED
        INTEGER NPFITX,NPFITY
        INTEGER NEXTINFO
!delete REAL IMAGEN(NXMAX,NYMAX,NMAXBUFF)
!delete REAL IMAGEN_(NXMAX,NYMAX)
        REAL EEX0_,EEY0_
        REAL EESIGMAX_,EESIGMAY_
        REAL EEAMPX_,EEAMPY_
        REAL EECTEX_,EECTEY_
        REAL, SAVE :: XF(NXYMAX),YF(NXYMAX)
        REAL X0_SIMUL(NSIMULMAX),Y0_SIMUL(NSIMULMAX)
        REAL SIGMAX_SIMUL(NSIMULMAX),SIGMAY_SIMUL(NSIMULMAX)
        REAL AMP_SIMUL(NSIMULMAX),CTE_SIMUL(NSIMULMAX)
        REAL BETA_SIMUL(NSIMULMAX)
        REAL AREA1_SIMUL(NSIMULMAX)
        REAL AREA2_SIMUL(NSIMULMAX)
! esta linea esta comentada porque en las simulaciones hay problemas al
! calcular la integral numericamente
!!!        REAL AREA3_SIMUL(NSIMULMAX)
        REAL RANDOMNUMBER,R1,R2,ERRYF
        REAL FMEAN
        REAL FSCALE                  !normalisation factor (peak of |data|)
        REAL YRMSTOLMAX
        PARAMETER(YRMSTOLMAX=1.E-9)  !largest tolerance for normalised data
        REAL YRMSTOLN                       !tolerance used with DOWNHILL
        REAL CC(7)                 !parametros de la gaussiana para integral 2D
        LOGICAL LSIMUL
!
        INTEGER NDIM,NEVAL
        REAL XX0(7),DXX0(7)      !valores iniciales y desplazamientos de prueba
        REAL XX(7),DXX(7)
        EXTERNAL FUNKGSS2D
        REAL FUNKGSS2D
        EXTERNAL FUNKGSS2DA
        REAL FUNKGSS2DA
!
!delete COMMON/BLKIMAGEN1/IMAGEN
!delete COMMON/BLKIMAGEN1_/IMAGEN_
        COMMON/BLKFIT2DG1/IX1_,IX2_,IY1_,IY2_
        COMMON/BLKFUNK2DY/CC
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
        IF(.NOT.LGUESS)THEN
          CTE=0.
          AMP=0.
          X0=0.
          Y0=0.
          SIGMAX=0.
          SIGMAY=0.
          BETA=0.
        END IF
        CTEX_=0.
        CTEY_=0.
        AMPX_=0.
        AMPY_=0.
        X0_=0.
        Y0_=0.
        SIGMAX_=0.
        SIGMAY_=0.
        ECTE=0.
        EECTE=0.
        EAMP=0.
        EEAMP=0.
        EX0=0.
        EEX0=0.
        EY0=0.
        EEY0=0.
        ESIGMAX=0.
        EESIGMAX=0.
        ESIGMAY=0.
        EESIGMAY=0.
        EBETA=0.
        EEBETA=0.
        AREA1=0.
        EAREA1=0.
        AREA2=0.
        EAREA2=0.
        AREA3=0.
        EAREA3=0.
!
        NPFITX=IX2-IX1+1
        NPFITY=IY2-IY1+1
        NP=NPFITX*NPFITY
        IF(NP.LT.8)THEN
          WRITE(*,100) 'NP:'
          WRITE(*,*) NP
          WRITE(*,101) 'ERROR: in subroutine GAUSS2DFIT:'
          WRITE(*,101) ' No. of points for fit < 8'
          WRITE(*,100) 'Press <CR> to continue...'
          READ(*,*)
          RETURN
        END IF
!
        IF(NSIMUL.GT.NSIMULMAX)THEN
          WRITE(*,100) 'NSIMULMAX:'
          WRITE(*,*) NSIMUL
          WRITE(*,101) 'ERROR: in subroutine GAUSS2DFIT:'
          WRITE(*,101) ' No. of simulations > NSIMULMAX'
          WRITE(*,100) 'Press <CR> to continue...'
          READ(*,*)
          RETURN
        END IF
!
        IX1_=IX1
        IX2_=IX2
        IY1_=IY1
        IY2_=IY2
        IF(NBUFF.LT.0)THEN
          INCLUDE 'deallocate_arrays.inc'
          STOP 'FATAL ERROR: NBUFF.LT.0!'
        END IF
!------------------------------------------------------------------------------
! Normalisation: the data to be fitted are stored in IMAGEN_ divided by the
! maximum absolute value in the box (if NBUFF=0, the data are already in
! IMAGEN_ and are scaled in place); the values in the units of the image
! are recovered at the end (label 900)
        FSCALE=0.
        DO I=IY1,IY2
          DO J=IX1,IX2
            IF(NBUFF.EQ.0)THEN
              FSCALE=MAX(FSCALE,ABS(IMAGEN_(J,I)))
            ELSE
              FSCALE=MAX(FSCALE,ABS(IMAGEN(J,I,NBUFF)))
            END IF
          END DO
        END DO
        IF((FSCALE.LE.0.0).OR.(FSCALE.GT.HUGE(FSCALE)).OR. &
         (FSCALE.NE.FSCALE)) FSCALE=1.0
        DO I=IY1,IY2
          DO J=IX1,IX2
            IF(NBUFF.EQ.0)THEN
              IMAGEN_(J,I)=IMAGEN_(J,I)/FSCALE
            ELSE
              IMAGEN_(J,I)=IMAGEN(J,I,NBUFF)/FSCALE
            END IF
          END DO
        END DO
        YRMSTOLN=MIN(YRMSTOL,YRMSTOLMAX)
        IF(LSHOW)THEN
          WRITE(*,100) 'Normalisation factor (peak of |data|): '
          WRITE(*,*) FSCALE
          WRITE(*,100) 'YRMSTOL for DOWNHILL (normalised data).: '
          WRITE(*,*) YRMSTOLN
        END IF
        IF(LGUESS)THEN
          CTE=CTE/FSCALE
          AMP=AMP/FSCALE
        END IF
!------------------------------------------------------------------------------
! Valores de partida
        IF(LGUESS)THEN
          XX0(1)=CTE
          XX0(2)=AMP
          XX0(3)=X0
          XX0(4)=Y0
          XX0(5)=SIGMAX
          XX0(6)=SIGMAY
          XX0(7)=BETA
        ELSE
! si no tenemos una buena estimacion, obtenemos una haciendo ajustes a los 
! cortes promedio de la imagen
! 1) corte en X
          DO J=IX1,IX2
            XF(J-IX1+1)=REAL(J-IX1+1)
            YF(J-IX1+1)=0.
            DO I=IY1,IY2
              YF(J-IX1+1)=YF(J-IX1+1)+IMAGEN_(J,I)
            END DO
            YF(J-IX1+1)=YF(J-IX1+1)/REAL(NPFITY)      !mean of NPFITY rows
          END DO
          CALL GAUSCFIT(NPFITX,XF,YF,X0_,SIGMAX_,AMPX_,CTEX_,EEX0_,EESIGMAX_,EEAMPX_,EECTEX_,YRMSTOLN)
          X0_=X0_+REAL(IX1-1)
! 2) corte en Y
          DO I=IY1,IY2
            XF(I-IY1+1)=REAL(I-IY1+1)
            YF(I-IY1+1)=0.
            DO J=IX1,IX2
              YF(I-IY1+1)=YF(I-IY1+1)+IMAGEN_(J,I)
            END DO
            YF(I-IY1+1)=YF(I-IY1+1)/REAL(NPFITX)   !mean of NPFITX columns
          END DO
          CALL GAUSCFIT(NPFITY,XF,YF,Y0_,SIGMAY_,AMPY_,CTEY_,EEY0_,EESIGMAY_,EEAMPY_,EECTEY_,YRMSTOLN)
          Y0_=Y0_+REAL(IY1-1)
! Initial values for DOWNHILL from the 1D fits. The 1D fits correspond to
! the mean profiles along X and Y, not to the profiles through the center:
! for a 2D gaussian of amplitude AMP, the mean of NPFITY rows has an
! amplitude AMPX_ ~ AMP*SQRT(2*PI)*SIGMAY/NPFITY (if the box contains the
! wings of the gaussian), so AMP ~ AMPX_*NPFITY/(SQRT(2*PI)*SIGMAY_), and
! similarly from AMPY_. (Multiplying instead of dividing by SQRT(2*PI)*SIGMA,
! as done previously, overestimated AMP by a factor (2.5*SIGMA)**2/NPFIT,
! which made DOWNHILL converge to a spurious narrow solution for wide
! profiles.) If a 1D fit fails (SIGMA<=0), the peak of the box above the
! background is used instead.
          XX0(1)=(CTEX_+CTEY_)/2.
          IF((SIGMAX_.GT.0.0).AND.(SIGMAY_.GT.0.0))THEN
            XX0(2)=(AMPX_*REAL(NPFITY)/(SQRT2PI*SIGMAY_)+ &
                    AMPY_*REAL(NPFITX)/(SQRT2PI*SIGMAX_))/2.
          ELSE
            XX0(2)=-1.E30
            DO I=IY1,IY2
              DO J=IX1,IX2
                XX0(2)=MAX(XX0(2),IMAGEN_(J,I))
              END DO
            END DO
            XX0(2)=XX0(2)-XX0(1)
          END IF
          XX0(3)=X0_
          XX0(4)=Y0_
          XX0(5)=SIGMAX_
          XX0(6)=SIGMAY_
          XX0(7)=0.0
        END IF
!------------------------------------------------------------------------------
        NDIM=7
        DXX0(1)=XX0(1)/100.
        IF(DXX0(1).EQ.0.0) DXX0(1)=0.1
        DXX0(2)=XX0(2)/100.
        IF(DXX0(2).EQ.0.0) DXX0(2)=0.1
        DXX0(3)=0.1
        DXX0(4)=0.1
        DXX0(5)=0.1
        DXX0(6)=0.1
        DXX0(7)=0.01
!
        IF(LSHOW)THEN
          print*,'>Before downhill (normalised data):'
          do i=1,7
            print*,i,xx0(i),dxx0(i)
          end do
        END IF
        CALL DOWNHILL(NDIM,XX0,DXX0,FUNKGSS2D,1.0,0.5,2.0,YRMSTOLN,XX,DXX,NEVAL,500)
! restart DOWNHILL once from the solution, with a new simplex of the
! initial size, to avoid a premature convergence of the simplex
        DO I=1,NDIM
          XX0(I)=XX(I)
        END DO
        DXX0(1)=XX0(1)/100.
        IF(DXX0(1).EQ.0.0) DXX0(1)=0.1
        DXX0(2)=XX0(2)/100.
        IF(DXX0(2).EQ.0.0) DXX0(2)=0.1
        CALL DOWNHILL(NDIM,XX0,DXX0,FUNKGSS2D,1.0,0.5,2.0,YRMSTOLN,XX,DXX,NEVAL,500)
        IF(LSHOW)THEN
          print*,'>After downhill:'
          do i=1,7
            print*,i,xx(i),dxx(i)
          end do
        END IF
        IF(IMODE.EQ.1)THEN !como valores iniciales tomo el ajuste anterior
          DO I=1,7
            XX0(I)=XX(I)
            DXX0(I)=DXX(I)
          END DO
          CALL DOWNHILL(NDIM,XX0,DXX0,FUNKGSS2DA,1.0,0.5,2.0,YRMSTOLN,XX,DXX,NEVAL,500)
          IF(LSHOW)THEN
            do i=1,7
              print*,i,xx(i),dxx(i)
            end do
          END IF
        END IF
!
        CTE=XX(1)
        AMP=XX(2)
        X0=XX(3)
        Y0=XX(4)
        SIGMAX=XX(5)
        SIGMAY=XX(6)
        BETA=XX(7)
!
        EECTE=DXX(1)
        EEAMP=DXX(2)
        EEX0=DXX(3)
        EEY0=DXX(4)
        EESIGMAX=DXX(5)
        EESIGMAY=DXX(6)
        EEBETA=DXX(7)
!
        AREA1=0.
        DO I=IY1,IY2
          DO J=IX1,IX2
            AREA1=AREA1+IMAGEN_(J,I)-CTE
          END DO
        END DO
        AREA2=PI2*SIGMAX*SIGMAY*AMP
        DO I=1,7
          CC(I)=XX(I)
        END DO
!!!        CALL QSIMP2D(REAL(IX1)-0.5,REAL(IX2)+0.5,
!!!     +               REAL(IY1)-0.5,REAL(IY2)+0.5,AREA3)
!!!        AREA3=AREA3-XX(1)*REAL(IX2-IX1+1)*REAL(IY2-IY1+1)
!------------------------------------------------------------------------------
        IF(NSIMUL.LT.2) GOTO 900    !si no hay que calcular errores, regresamos
        IF(NBUFF.GT.NMAXBUFF/2) GOTO 900      !idem si no hay imagen de errores
        IF(NBUFF.EQ.0) GOTO 900 !idem si estamos con IMAGEN_()
        LSIMUL=.FALSE.
        DO I=IY1,IY2
          DO J=IX1,IX2
            IF(IMAGEN(J,I,NBUFF+NMAXBUFF/2).GT.0.) LSIMUL=.TRUE.
          END DO
        END DO
        IF(.NOT.LSIMUL) GOTO 900     !si todos los errores son cero, regresamos
!------------------------------------------------------------------------------
! guardamos los valores finales como valores de prueba para el calculo de
! errores
        DO J=1,7
          XX0(J)=XX(J)
          IF(DXX(J).GT.0.0)DXX0(J)=DXX(J) !de lo contrario usa el valor inicial
        END DO
!------------------------------------------------------------------------------
        NSEED=-1
        NEXTINFO=0
        DO ISIMUL=1,NSIMUL
          DO I=IY1,IY2
            DO J=IX1,IX2
              R1=RANDOMNUMBER(NSEED)
              R2=RANDOMNUMBER(NSEED)
              ERRYF=1.41421356*IMAGEN(J,I,NBUFF+NMAXBUFF/2)*SQRT(-1.*LOG(1.-R1))*COS(PI2*R2)
              IMAGEN_(J,I)=(IMAGEN(J,I,NBUFF)+ERRYF)/FSCALE
            END DO
          END DO
          IF(IMODE.EQ.0)THEN
            CALL DOWNHILL(NDIM,XX0,DXX0,FUNKGSS2D,1.0,0.5,2.0,YRMSTOLN,XX,DXX,NEVAL,500)
          ELSE
            CALL DOWNHILL(NDIM,XX0,DXX0,FUNKGSS2DA,1.0,0.5,2.0,YRMSTOLN,XX,DXX,NEVAL,500)
          END IF
          CTE_SIMUL(ISIMUL)=XX(1)
          AMP_SIMUL(ISIMUL)=XX(2)
          X0_SIMUL(ISIMUL)=XX(3)
          Y0_SIMUL(ISIMUL)=XX(4)
          SIGMAX_SIMUL(ISIMUL)=XX(5)
          SIGMAY_SIMUL(ISIMUL)=XX(6)
          BETA_SIMUL(ISIMUL)=XX(7)
          CALL SHOWPERC(1,NSIMUL,1,ISIMUL,NEXTINFO)
          AREA1_SIMUL(ISIMUL)=0.
          DO I=IY1,IY2
            DO J=IX1,IX2
              AREA1_SIMUL(ISIMUL)=AREA1_SIMUL(ISIMUL)+IMAGEN_(J,I)-XX(1)
            END DO
          END DO
          AREA2_SIMUL(ISIMUL)=PI2*XX(5)*XX(6)*XX(2)
          DO I=1,7
            CC(I)=XX(I)
          END DO
! las siguientes lineas estan comentadas porque en las simulaciones la integral
! numerica puede introducirse en un bucle cuasi infinito
!!!        print*,'entrando en QSIMP2D...'
!!!          CALL QSIMP2D(REAL(IX1)-0.5,REAL(IX2)+0.5,
!!!     +                 REAL(IY1)-0.5,REAL(IY2)+0.5,AREA3_SIMUL(ISIMUL))
!!!        print*,'...saliendo de QSIMP2D'
!!!          AREA3_SIMUL(ISIMUL)=AREA3_SIMUL(ISIMUL)-
!!!     +     XX(1)*REAL(IX2-IX1+1)*REAL(IY2-IY1+1)
        END DO
! calculamos rms
        FMEAN=FMEAN0(NSIMUL,CTE_SIMUL,ECTE)
        FMEAN=FMEAN0(NSIMUL,AMP_SIMUL,EAMP)
        FMEAN=FMEAN0(NSIMUL,X0_SIMUL,EX0)
        FMEAN=FMEAN0(NSIMUL,Y0_SIMUL,EY0)
        FMEAN=FMEAN0(NSIMUL,SIGMAX_SIMUL,ESIGMAX)
        FMEAN=FMEAN0(NSIMUL,SIGMAY_SIMUL,ESIGMAY)
        FMEAN=FMEAN0(NSIMUL,BETA_SIMUL,EBETA)
        FMEAN=FMEAN0(NSIMUL,AREA1_SIMUL,EAREA1)
        FMEAN=FMEAN0(NSIMUL,AREA2_SIMUL,EAREA2)
! la siguiente linea tambien esta comentada por lo mismo de antes
!!!        FMEAN=FMEAN0(NSIMUL,AREA3_SIMUL,EAREA3)
        EAREA3=0.
!------------------------------------------------------------------------------
! back to the units of the image
900     CTE=CTE*FSCALE
        AMP=AMP*FSCALE
        ECTE=ECTE*FSCALE
        EAMP=EAMP*FSCALE
        EECTE=EECTE*FSCALE
        EEAMP=EEAMP*FSCALE
        CTEX_=CTEX_*FSCALE
        CTEY_=CTEY_*FSCALE
        AMPX_=AMPX_*FSCALE
        AMPY_=AMPY_*FSCALE
        AREA1=AREA1*FSCALE
        AREA2=AREA2*FSCALE
        AREA3=AREA3*FSCALE
        EAREA1=EAREA1*FSCALE
        EAREA2=EAREA2*FSCALE
        EAREA3=EAREA3*FSCALE
        DO I=IY1,IY2
          DO J=IX1,IX2
            IMAGEN_(J,I)=IMAGEN_(J,I)*FSCALE
          END DO
        END DO
!------------------------------------------------------------------------------
100     FORMAT(A,$)
101     FORMAT(A)
        END
!
!******************************************************************************
! CTE=XX(1) AMP=XX(2) X0=XX(3) Y0=XX(4) SIGMAX=XX(5) SIGMAY=XX(6) BETA=XX(7)
        REAL FUNCTION FUNKGSS2D(XX)
        USE Dynamic_Array_IMAGEN_
        IMPLICIT NONE
        INCLUDE 'interface_imagen_.inc'
! function argument
        REAL XX(7)
!
        INTEGER IX1,IX2,IY1,IY2
        INTEGER I,J
!delete REAL IMAGEN_(NXMAX,NYMAX)
        REAL FACTOR,FACTOR1,FACTOR2,FACTOR3
        REAL FF
!
!delete COMMON/BLKIMAGEN1_/IMAGEN_
        COMMON/BLKFIT2DG1/IX1,IX2,IY1,IY2
!------------------------------------------------------------------------------
        FUNKGSS2D=0.
        DO I=IY1,IY2
          DO J=IX1,IX2
            FACTOR1=(REAL(J)-XX(3))*(REAL(J)-XX(3))/(2.*XX(5)*XX(5))
            FACTOR2=(REAL(I)-XX(4))*(REAL(I)-XX(4))/(2.*XX(6)*XX(6))
            FACTOR3=XX(7)*(REAL(J)-XX(3))*(REAL(I)-XX(4))/(XX(5)*XX(6))
            FACTOR=FACTOR1+FACTOR2+FACTOR3
            IF(FACTOR.GT.60.)THEN
              FF=XX(1)
            ELSE
              FF=XX(1)+XX(2)*EXP(-FACTOR)
            END IF
            IF(ABS(IMAGEN_(J,I)-FF).LT.1.E-15)THEN
            ELSE
              FUNKGSS2D=FUNKGSS2D+(IMAGEN_(J,I)-FF)*(IMAGEN_(J,I)-FF)
            END IF
          END DO
        END DO
        END
!
!******************************************************************************
! CTE=XX(1) AMP=XX(2) X0=XX(3) Y0=XX(4) SIGMAX=XX(5) SIGMAY=XX(6) BETA=XX(7)
        REAL FUNCTION FUNKGSS2DA(XX)
        USE Dynamic_Array_IMAGEN_
        IMPLICIT NONE
        INCLUDE 'interface_imagen_.inc'
        REAL XX(7)
!
        INTEGER IX1,IX2,IY1,IY2
        INTEGER I,J
!delete REAL IMAGEN_(NXMAX,NYMAX)
        REAL CC(7)
        REAL FF
!
!delete COMMON/BLKIMAGEN1_/IMAGEN_
        COMMON/BLKFIT2DG1/IX1,IX2,IY1,IY2
        COMMON/BLKFUNK2DY/CC
!------------------------------------------------------------------------------
        DO I=1,7
          CC(I)=XX(I)
        END DO
        FUNKGSS2DA=0.
        DO I=IY1,IY2
          DO J=IX1,IX2
            CALL QSIMP2D(REAL(J)-0.5,REAL(J)+0.5,REAL(I)-0.5,REAL(I)+0.5,FF)
            IF(ABS(IMAGEN_(J,I)-FF).LT.1.E-15)THEN
            ELSE
              FUNKGSS2DA=FUNKGSS2DA+(IMAGEN_(J,I)-FF)*(IMAGEN_(J,I)-FF)
            END IF
          END DO
        END DO
        END
!
!******************************************************************************
!******************************************************************************
! Subrutina del Numerical Recipes modificada para hacer integrales en 2D
      SUBROUTINE QSIMP2D(X1,X2,Y1,Y2,S)
      IMPLICIT NONE
      REAL X1,X2,Y1,Y2,S
!
      INTEGER J,JMAX
      REAL EPS
      REAL OST,OS
      REAL ST
!------------------------------------------------------------------------------
      PARAMETER (EPS=1.E-6, JMAX=20)
      OST=-1.E30
      OS= -1.E30
      DO 11 J=1,JMAX
        CALL TRAPZD2DX(X1,X2,Y1,Y2,ST,J)
        S=(4.*ST-OST)/3.
        IF (ABS(S-OS).LT.EPS*ABS(OS)) RETURN
        OS=S
        OST=ST
11    CONTINUE
!!!      PAUSE 'Too many steps.'
      END
!******************************************************************************
! Subrutina del Numerical Recipes modificada para hacer integrales en 2D
      SUBROUTINE TRAPZD2DX(X1,X2,Y1,Y2,S,N)
      IMPLICIT NONE
      REAL X1,X2,Y1,Y2,S
      INTEGER N
!
      REAL FUNK2DX
      EXTERNAL FUNK2DX
!
      INTEGER J,IT
      REAL DEL,TNM,X,SUM
!------------------------------------------------------------------------------
      IT=1 !evita un WARNING de compilacion
      IF (N.EQ.1) THEN
        S=0.5*(X2-X1)*(FUNK2DX(X1,Y1,Y2)+FUNK2DX(X2,Y1,Y2))
        IT=1
      ELSE
        TNM=IT
        DEL=(X2-X1)/TNM
        X=X1+0.5*DEL
        SUM=0.
        DO 11 J=1,IT
          SUM=SUM+FUNK2DX(X,Y1,Y2)
          X=X+DEL
11      CONTINUE
        S=0.5*(S+(X2-X1)*SUM/TNM)
        IT=2*IT
      ENDIF
      RETURN
      END
!
!******************************************************************************
! integral entre Y1 y Y2 de f(x,y)dy
      REAL FUNCTION FUNK2DX(X,Y1,Y2)
      IMPLICIT NONE
      REAL X,Y1,Y2
!
      REAL S
!------------------------------------------------------------------------------
      CALL QSIMP2DY(X,Y1,Y2,S)
      FUNK2DX=S
      END
!
!******************************************************************************
! Subrutina del Numerical Recipes modificada para hacer integrales en 2D
      SUBROUTINE QSIMP2DY(X,Y1,Y2,S)
      IMPLICIT NONE
      REAL X,Y1,Y2,S
!
      INTEGER J,JMAX
      REAL EPS
      REAL OST,OS
      REAL ST
!------------------------------------------------------------------------------
      PARAMETER (EPS=1.E-6, JMAX=20)
      OST=-1.E30
      OS= -1.E30
      DO 11 J=1,JMAX
        CALL TRAPZD2DY(X,Y1,Y2,ST,J)
        S=(4.*ST-OST)/3.
        IF (ABS(S-OS).LT.EPS*ABS(OS)) RETURN
        OS=S
        OST=ST
11    CONTINUE
!!!      PAUSE 'Too many steps.'
      END
!******************************************************************************
! Subrutina del Numerical Recipes modificada para hacer integrales en 2D
      SUBROUTINE TRAPZD2DY(X,Y1,Y2,S,N)
      IMPLICIT NONE
      REAL X,Y1,Y2,S
      INTEGER N
!
      REAL FUNK2DY
      EXTERNAL FUNK2DY
!
      INTEGER J,IT
      REAL DEL,TNM,Y,SUM
!------------------------------------------------------------------------------
      IT=1 !evita WARNING de compilacion
      IF (N.EQ.1) THEN
        S=0.5*(Y2-Y1)*(FUNK2DY(X,Y1)+FUNK2DY(X,Y2))
        IT=1
      ELSE
        TNM=IT
        DEL=(Y2-Y1)/TNM
        Y=Y1+0.5*DEL
        SUM=0.
        DO 11 J=1,IT
          SUM=SUM+FUNK2DY(X,Y)
          Y=Y+DEL
11      CONTINUE
        S=0.5*(S+(Y2-Y1)*SUM/TNM)
        IT=2*IT
      ENDIF
      RETURN
      END
!
!******************************************************************************
! f(x,y) 
      REAL FUNCTION FUNK2DY(X,Y)
      IMPLICIT NONE
      REAL X,Y
!
      REAL FACTOR,FACTOR1,FACTOR2,FACTOR3
      REAL CC(7)
      COMMON/BLKFUNK2DY/CC
!------------------------------------------------------------------------------
      FACTOR1=(X-CC(3))*(X-CC(3))/(2.*CC(5)*CC(5))
      FACTOR2=(Y-CC(4))*(Y-CC(4))/(2.*CC(6)*CC(6))
      FACTOR3=CC(7)*(X-CC(3))*(Y-CC(4))/(CC(5)*CC(6))
      FACTOR=FACTOR1+FACTOR2+FACTOR3
      IF(FACTOR.GT.60.)THEN
        FUNK2DY=CC(1)
      ELSE
        FUNK2DY=CC(1)+CC(2)*EXP(-FACTOR)
      END IF
!
      END
