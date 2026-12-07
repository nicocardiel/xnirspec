!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_PLOT(NBUFF,J1,J2)
!
! Draw, in the current viewport, the IFU reconstruction of the MEGARA LCB
! RSS image in buffer NBUFF for the columns (wavelengths) J1 to J2, as
! megaradrp.visualization does: each fibre is a hexagon centred at its
! position in the focal plane, filled with the mean of the columns J1 to
! J2 of its row, with the cuts BG and FG of the main image (COMMON block
! BLKBGFG) and the current colour table.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with a MEGARA LCB RSS image (LMEGARA(NBUFF) in the COMMON
!     block BLKMEGARA, see MEGARA_FIBERS; NAXIS2=NFIBMEGARA).
! J1, J2 : INTEGER
!     First and last columns of the buffer (1-based; any order).
!
! Notes
! -----
! The window (X to the right and Y upwards, in the units of the fibre
! positions, CFIBUNIT in the COMMON block BLKMEGARAU, usually arcsec)
! contains all the displayed hexagons, with a margin of half a hexagon.
! The scale is the same along both axes in device pixels, so that the
! hexagons are not deformed: the current viewport is reduced along one
! axis and centred, as PGWNAD does, but using the size of the viewport in
! device coordinates (PGQVP(3,...)) instead of the physical resolution of
! the device (pixels per inch, which PGWNAD uses and which can differ
! along X and Y on the X11 screen).
! The hexagons have their flat sides at the top and bottom, as in
! megaradrp: height HEXSIZE(NBUFF) and width 2*HEXSIZE/sqrt(3). Sky fibres
! (IFIBFLAG=0) are not drawn. The filled hexagons are drawn first, then
! their borders with a grey line (colour index ICIBORDER, defined in
! RPGBEGIN), and finally inactive or invalid fibres (IFIBFLAG=2), and
! fibres with a NaN value, as outlines in colour 1, so that they are not
! hidden. The colour index of each fibre
! is computed as PGIMAG does (linear transfer function, values clipped to
! the cuts) with A1=FG and A2=BG, as in SUBLOOK and PLOTIFU. The colour
! index and the fill-area style are restored on exit.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_PLOT(NBUFF,J1,J2)
        IMPLICIT NONE
        INTEGER NBUFF,J1,J2
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        REAL SQRT3
        PARAMETER (SQRT3=1.7320508)
        INTEGER ICIBORDER            !grey (0.5,0.5,0.5), defined in RPGBEGIN
        PARAMETER (ICIBORDER=12)
!
        INTEGER K,IPASS,IV,MININD,MAXIND,OLDFS,OLDCI
        REAL SY(NYMAX)
        REAL HX(6),HY(6),XH(6),YH(6)
        REAL R,H,V,AV,A1,A2
        REAL XMIN,XMAX,YMIN,YMAX
        LOGICAL LFIRST,LOUTLINE
        REAL XV1,XV2,YV1,YV2,XD1,XD2,YD1,YD2
        REAL SCX,SCY,S,WX,WY
        REAL BG,FG
        COMMON/BLKBGFG/BG,FG
!------------------------------------------------------------------------------
! mean of the columns J1 to J2 for each row (fibre) of the buffer
        CALL YCUT(NBUFF,J1,J2,SY)
! vertices of a hexagon relative to its centre: H is the distance from the
! centre to the flat sides (top and bottom) and R to the corners (left and
! right)
        H=0.5*HEXSIZE(NBUFF)
        R=HEXSIZE(NBUFF)/SQRT3
        HX=(/-0.5*R,0.5*R,R,0.5*R,-0.5*R,-R/)
        HY=(/H,H,0.0,-H,-H,0.0/)
! window containing all the displayed hexagons
        LFIRST=.TRUE.
        XMIN=0.0
        XMAX=0.0
        YMIN=0.0
        YMAX=0.0
        DO K=1,NFIBMEGARA
          IF(IFIBFLAG(K,NBUFF).NE.0)THEN
            IF(LFIRST)THEN
              XMIN=XFIB(K,NBUFF)
              XMAX=XMIN
              YMIN=YFIB(K,NBUFF)
              YMAX=YMIN
              LFIRST=.FALSE.
            ELSE
              XMIN=MIN(XMIN,XFIB(K,NBUFF))
              XMAX=MAX(XMAX,XFIB(K,NBUFF))
              YMIN=MIN(YMIN,YFIB(K,NBUFF))
              YMAX=MAX(YMAX,YFIB(K,NBUFF))
            END IF
          END IF
        END DO
        XMIN=XMIN-R-H
        XMAX=XMAX+R+H
        YMIN=YMIN-2.0*H
        YMAX=YMAX+2.0*H
! same number of device pixels per unit along X and Y
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQVP(3,XD1,XD2,YD1,YD2)
        SCX=ABS(XD2-XD1)/(XMAX-XMIN)
        SCY=ABS(YD2-YD1)/(YMAX-YMIN)
        S=MIN(SCX,SCY)
        IF(S.GT.0.0)THEN
          WX=(XV2-XV1)*S/SCX
          WY=(YV2-YV1)*S/SCY
          CALL PGSVP(0.5*(XV1+XV2-WX),0.5*(XV1+XV2+WX), &
           0.5*(YV1+YV2-WY),0.5*(YV1+YV2+WY))
        END IF
        CALL PGSWIN(XMIN,XMAX,YMIN,YMAX)
!------------------------------------------------------------------------------
        CALL PGQCIR(MININD,MAXIND)
        CALL PGQFS(OLDFS)
        CALL PGQCI(OLDCI)
        A1=FG
        A2=BG
! first pass: filled hexagons; second pass: their grey borders; third
! pass: outlines (colour 1) of inactive or invalid fibres and NaN values
        DO IPASS=1,3
          IF(IPASS.EQ.1)THEN
            CALL PGSFS(1)
          ELSEIF(IPASS.EQ.2)THEN
            CALL PGSFS(2)
            CALL PGSCI(ICIBORDER)
          ELSE
            CALL PGSFS(2)
            CALL PGSCI(1)
          END IF
          DO K=1,NFIBMEGARA
            IF(IFIBFLAG(K,NBUFF).NE.0)THEN
              V=SY(K)
              LOUTLINE=((IFIBFLAG(K,NBUFF).EQ.2).OR.(V.NE.V))
              IF(LOUTLINE.EQV.(IPASS.EQ.3))THEN
                XH=XFIB(K,NBUFF)+HX
                YH=YFIB(K,NBUFF)+HY
                IF(IPASS.EQ.1)THEN
! as in PGPLOT (GRIMG2, linear mode)
                  IF(A2.GT.A1)THEN
                    AV=MIN(A2,MAX(A1,V))
                  ELSE
                    AV=MIN(A1,MAX(A2,V))
                  END IF
                  IF(A2.NE.A1)THEN
                    IV=NINT((REAL(MININD)*(A2-AV)+REAL(MAXIND)*(AV-A1))/ &
                     (A2-A1))
                  ELSE
                    IV=MININD
                  END IF
                  CALL PGSCI(IV)
                END IF
                CALL PGPOLY(6,XH,YH)
              END IF
            END IF
          END DO
        END DO
        CALL PGSFS(OLDFS)
        CALL PGSCI(OLDCI)
        END
