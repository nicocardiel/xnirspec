!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_RASTER(NBUFF,SY,S,LFLUX,LQUAD,NX,NY,X0,Y0,F)
!
! Resample one value per fibre of the MEGARA LCB RSS image in buffer NBUFF
! (e.g. the [y] cut profile computed by YCUT, or its error computed by
! YCUTERR) onto a grid of square pixels, using the exact overlap between
! each pixel and the hexagon of each fibre (HEXOVERLAP).
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with a MEGARA LCB RSS image (LMEGARA(NBUFF) in the COMMON
!     block BLKMEGARA, see MEGARA_FIBERS).
! SY : REAL array (NYMAX)
!     Value of each row (fibre) of the buffer (1-based).
! S : REAL
!     Pixel size, in the units of the fibre positions (CFIBUNIT(NBUFF)).
! LFLUX : LOGICAL
!     .TRUE.: the weights are divided by the area of the hexagons, so that
!     the sum of all the pixels is the sum of the fibre values (flux
!     conservation). .FALSE.: they are divided by the pixel area S**2
!     (surface brightness: a pixel fully inside a hexagon gets the value of
!     the fibre).
! LQUAD : LOGICAL
!     .TRUE. for errors of independent fibres: the contributions are added
!     in quadrature.
! NX, NY : INTEGER
!     Dimensions of the grid (see MEGARA_GRID).
! X0, Y0 : REAL
!     Centre of the pixel (1,1) (see MEGARA_GRID).
!
! Returns
! -------
! F : REAL array (NX,NY)
!     F(J,I) = SUM_k w_k SY(k) (or SQRT(SUM_k (w_k SY(k))**2) with LQUAD),
!     for the displayed fibres k (IFIBFLAG.NE.0, i.e. no sky fibres,
!     inactive or invalid fibres included), with w_k the area of the
!     intersection between the pixel (J,I) and the hexagon of fibre k
!     divided by the normalisation described in LFLUX.
!
! Notes
! -----
! This is the method nn (hex-spline of order 1) of convert_rss_cube
! (megaradrp), with the overlaps computed exactly instead of with a
! tabulated kernel. Pixels that do not overlap any hexagon are 0. A NaN
! fibre value makes NaN every pixel that overlaps its hexagon.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_RASTER(NBUFF,SY,S,LFLUX,LQUAD,NX,NY,X0,Y0,F)
        IMPLICIT NONE
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NBUFF,NX,NY
        REAL SY(NYMAX)
        REAL S,X0,Y0
        LOGICAL LFLUX,LQUAD
        REAL F(NX,NY)
!
        REAL HEXOVERLAP
!
        REAL SQRT3
        PARAMETER (SQRT3=1.7320508)
!
        INTEGER K,I,J,J1,J2,I1,I2
        REAL R,H,D,XK,YK,XC,YC,A,ANORM,W
!------------------------------------------------------------------------------
        D=HEXSIZE(NBUFF)
        R=D/SQRT3
        H=0.5*D
        IF(LFLUX)THEN
          ANORM=0.5*SQRT3*D*D                          !area of the hexagons
        ELSE
          ANORM=S*S                                    !area of the pixels
        END IF
        F=0.0
        DO K=1,NFIBMEGARA
          IF(IFIBFLAG(K,NBUFF).NE.0)THEN
            XK=XFIB(K,NBUFF)
            YK=YFIB(K,NBUFF)
! pixels whose centres are closer than S/2+R (X) and S/2+H (Y) to the
! centre of the hexagon (pixel J has its centre at X0+(J-1)*S)
            J1=MAX(1,FLOOR((XK-R-0.5*S-X0)/S)+1)
            J2=MIN(NX,CEILING((XK+R+0.5*S-X0)/S)+1)
            I1=MAX(1,FLOOR((YK-H-0.5*S-Y0)/S)+1)
            I2=MIN(NY,CEILING((YK+H+0.5*S-Y0)/S)+1)
            DO I=I1,I2
              YC=Y0+REAL(I-1)*S
              DO J=J1,J2
                XC=X0+REAL(J-1)*S
                A=HEXOVERLAP(XC,YC,S,XK,YK,D)
                IF(A.GT.0.0)THEN
                  W=A/ANORM
                  IF(LQUAD)THEN
                    F(J,I)=F(J,I)+(W*SY(K))*(W*SY(K))
                  ELSE
                    F(J,I)=F(J,I)+W*SY(K)
                  END IF
                END IF
              END DO
            END DO
          END IF
        END DO
        IF(LQUAD) F=SQRT(F)
        END
