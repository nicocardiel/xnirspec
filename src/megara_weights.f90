!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_WEIGHTS(NBUFF,S,LFLUX,NX,NY,X0,Y0,NWMAX,NW,KW,JW,IW,W)
!
! Weights of the resampling of the hexagons of the displayed fibres of the
! MEGARA LCB RSS image in buffer NBUFF onto a grid of square pixels (see
! MEGARA_GRID): one entry for each pair (fibre, pixel) that overlap.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with a MEGARA LCB RSS image (LMEGARA(NBUFF) in the COMMON
!     block BLKMEGARA, see MEGARA_FIBERS).
! S : REAL
!     Pixel size, in the units of the fibre positions (CFIBUNIT(NBUFF)).
! LFLUX : LOGICAL
!     .TRUE.: overlap areas divided by the area of the hexagons (flux
!     conservation); .FALSE.: divided by the pixel area S**2 (surface
!     brightness).
! NX, NY : INTEGER
!     Dimensions of the grid (see MEGARA_GRID).
! X0, Y0 : REAL
!     Centre of the pixel (1,1) (see MEGARA_GRID).
! NWMAX : INTEGER
!     Size of the arrays KW, JW, IW and W. With NWMAX=0 nothing is
!     computed and NW returns an upper limit of the number of entries, to
!     allocate the arrays before calling the routine again.
!
! Returns
! -------
! NW : INTEGER
!     Number of entries (or its upper limit when NWMAX=0).
! KW, JW, IW : INTEGER arrays (NWMAX)
!     Fibre (row of the RSS image) and pixel (column JW, row IW of the
!     grid) of each entry.
! W : REAL array (NWMAX)
!     Weight: area of the intersection between the pixel and the hexagon
!     of the fibre (HEXOVERLAP) divided by the normalisation described in
!     LFLUX. Only entries with a positive overlap are stored.
!
! Notes
! -----
! Only the displayed fibres (IFIBFLAG.NE.0, i.e. no sky fibres; inactive
! or invalid fibres included) are used, in increasing order, and for each
! fibre the pixels whose centres are closer than S/2+R (X) and S/2+H (Y)
! to its centre (R and H as in MEGARA_PLOT), row by row. The upper limit
! returned with NWMAX=0 is the number of those pixels. If NWMAX is
! smaller than the number of entries, NW is set to -1 (error).
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_WEIGHTS(NBUFF,S,LFLUX,NX,NY,X0,Y0,NWMAX,NW, &
         KW,JW,IW,W)
        IMPLICIT NONE
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NBUFF,NX,NY,NWMAX,NW
        REAL S,X0,Y0
        LOGICAL LFLUX
        INTEGER KW(*),JW(*),IW(*)
        REAL W(*)
!
        REAL HEXOVERLAP
!
        REAL SQRT3
        PARAMETER (SQRT3=1.7320508)
!
        INTEGER K,I,J,J1,J2,I1,I2
        REAL R,H,D,XK,YK,XC,YC,A,ANORM
!------------------------------------------------------------------------------
        D=HEXSIZE(NBUFF)
        R=D/SQRT3
        H=0.5*D
        IF(LFLUX)THEN
          ANORM=0.5*SQRT3*D*D                          !area of the hexagons
        ELSE
          ANORM=S*S                                    !area of the pixels
        END IF
        NW=0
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
            IF(NWMAX.EQ.0)THEN
              NW=NW+MAX(0,J2-J1+1)*MAX(0,I2-I1+1)
            ELSE
              DO I=I1,I2
                YC=Y0+REAL(I-1)*S
                DO J=J1,J2
                  XC=X0+REAL(J-1)*S
                  A=HEXOVERLAP(XC,YC,S,XK,YK,D)
                  IF(A.GT.0.0)THEN
                    IF(NW.GE.NWMAX)THEN
                      NW=-1
                      RETURN
                    END IF
                    NW=NW+1
                    KW(NW)=K
                    JW(NW)=J
                    IW(NW)=I
                    W(NW)=A/ANORM
                  END IF
                END DO
              END DO
            END IF
          END IF
        END DO
        END
