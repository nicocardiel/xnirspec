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
! tabulated kernel. The weights are computed by MEGARA_WEIGHTS. Pixels
! that do not overlap any hexagon are 0. A NaN fibre value makes NaN every
! pixel that overlaps its hexagon.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_RASTER(NBUFF,SY,S,LFLUX,LQUAD,NX,NY,X0,Y0,F)
        IMPLICIT NONE
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NBUFF,NX,NY
        REAL SY(NYMAX)
        REAL S,X0,Y0
        LOGICAL LFLUX,LQUAD
        REAL F(NX,NY)
!
        INTEGER L,NW,NWMAX
        INTEGER KDUM(1),JDUM(1),IDUM(1)
        REAL WDUM(1)
        INTEGER, ALLOCATABLE :: KW(:),JW(:),IW(:)
        REAL, ALLOCATABLE :: W(:)
!------------------------------------------------------------------------------
! weights (first call: upper limit of the number of entries)
        CALL MEGARA_WEIGHTS(NBUFF,S,LFLUX,NX,NY,X0,Y0,0,NWMAX, &
         KDUM,JDUM,IDUM,WDUM)
        NWMAX=MAX(1,NWMAX)
        ALLOCATE(KW(NWMAX),JW(NWMAX),IW(NWMAX),W(NWMAX))
        CALL MEGARA_WEIGHTS(NBUFF,S,LFLUX,NX,NY,X0,Y0,NWMAX,NW,KW,JW,IW,W)
        F=0.0
        DO L=1,NW
          IF(LQUAD)THEN
            F(JW(L),IW(L))=F(JW(L),IW(L))+(W(L)*SY(KW(L)))*(W(L)*SY(KW(L)))
          ELSE
            F(JW(L),IW(L))=F(JW(L),IW(L))+W(L)*SY(KW(L))
          END IF
        END DO
        IF(LQUAD) F=SQRT(F)
        DEALLOCATE(KW,JW,IW,W)
        END
