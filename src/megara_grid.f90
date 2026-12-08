!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_GRID(NBUFF,S,NX,NY,X0,Y0)
!
! Rectangular grid of square pixels that covers the hexagons of the
! displayed fibres of the MEGARA LCB RSS image in buffer NBUFF, as
! hexgrid_extremes in megaradrp (convert_rss_cube).
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with a MEGARA LCB RSS image (LMEGARA(NBUFF) in the COMMON
!     block BLKMEGARA, see MEGARA_FIBERS).
! S : REAL
!     Pixel size, in the units of the fibre positions (CFIBUNIT(NBUFF)).
!
! Returns
! -------
! NX, NY : INTEGER
!     Number of pixels along X and Y (0 if there are no displayed fibres).
! X0, Y0 : REAL
!     Position (units CFIBUNIT) of the centre of the pixel (1,1); the
!     centre of the pixel (J,I) is (X0+(J-1)*S, Y0+(I-1)*S).
!
! Notes
! -----
! Only the displayed fibres (IFIBFLAG.NE.0, i.e. no sky fibres) are
! considered. The pixel centres are at multiples of S from the centre of
! the reference fibre 614 (the central fibre of the LCB, as in megaradrp),
! or of the first displayed fibre if fibre 614 is not displayed. With R
! (centre to the corners) and H (centre to the flat sides) the size of the
! hexagons (see MEGARA_PLOT), and positions relative to the reference
! fibre, the first and last pixel indices along X are
! JMIN=FLOOR((XMIN-R)/S+0.5) and JMAX=CEILING((XMAX+R)/S-0.5), where XMIN
! and XMAX are the extreme fibre centres, and similarly along Y with H.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_GRID(NBUFF,S,NX,NY,X0,Y0)
        IMPLICIT NONE
        INTEGER NBUFF,NX,NY
        REAL S,X0,Y0
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER KREFDEF
        PARAMETER (KREFDEF=614)
        REAL SQRT3
        PARAMETER (SQRT3=1.7320508)
!
        INTEGER K,KREF,JMIN,JMAX,IMIN,IMAX
        REAL R,H,XREF,YREF,XMIN,XMAX,YMIN,YMAX
!------------------------------------------------------------------------------
        NX=0
        NY=0
        X0=0.0
        Y0=0.0
! reference fibre
        KREF=0
        IF(IFIBFLAG(KREFDEF,NBUFF).NE.0)THEN
          KREF=KREFDEF
        ELSE
          DO K=1,NFIBMEGARA
            IF(IFIBFLAG(K,NBUFF).NE.0)THEN
              KREF=K
              EXIT
            END IF
          END DO
        END IF
        IF(KREF.EQ.0) RETURN
        XREF=XFIB(KREF,NBUFF)
        YREF=YFIB(KREF,NBUFF)
! extreme fibre centres, relative to the reference fibre
        XMIN=0.0
        XMAX=0.0
        YMIN=0.0
        YMAX=0.0
        DO K=1,NFIBMEGARA
          IF(IFIBFLAG(K,NBUFF).NE.0)THEN
            XMIN=MIN(XMIN,XFIB(K,NBUFF)-XREF)
            XMAX=MAX(XMAX,XFIB(K,NBUFF)-XREF)
            YMIN=MIN(YMIN,YFIB(K,NBUFF)-YREF)
            YMAX=MAX(YMAX,YFIB(K,NBUFF)-YREF)
          END IF
        END DO
        R=HEXSIZE(NBUFF)/SQRT3
        H=0.5*HEXSIZE(NBUFF)
        JMIN=FLOOR((XMIN-R)/S+0.5)
        JMAX=CEILING((XMAX+R)/S-0.5)
        IMIN=FLOOR((YMIN-H)/S+0.5)
        IMAX=CEILING((YMAX+H)/S-0.5)
        NX=JMAX-JMIN+1
        NY=IMAX-IMIN+1
        X0=XREF+REAL(JMIN)*S
        Y0=YREF+REAL(IMIN)*S
        END
