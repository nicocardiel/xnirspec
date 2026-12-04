!------------------------------------------------------------------------------
! SUBROUTINE PLOTSLICES(NBUFF)
!
! Draw thin dashed lines at the boundaries between the slices of the image
! in buffer NBUFF, when it is a 2D RSS image obtained from a 3D cube (slice
! information in the COMMON block BLKSLICES, see SLICES_COPY). Nothing is
! done if the buffer has no slices.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer (1 to NMAXBUFF) whose image has just been drawn (SUBLOOK).
!
! Notes
! -----
! The lines are drawn in world coordinates (pixel I spans I-0.5 to I+0.5)
! across the displayed region (NX1,NX2,NY1,NY2 in BLKXYLIMPLOT), with colour
! index 1 (white on the screen, black in the PostScript hardcopies with
! reversed colours), dashed line style and the thinnest line width. Only
! the boundaries strictly inside the image are drawn, and PGPLOT clips the
! lines to the viewport. Line style, width and colour are restored on exit.
!------------------------------------------------------------------------------
        SUBROUTINE PLOTSLICES(NBUFF)
        IMPLICIT NONE
        INTEGER NBUFF
!
        INCLUDE 'dimensions.inc'
!
        INTEGER K,K1,K2,NAX
        INTEGER OLD_LS,OLD_LW,OLD_CI
        REAL C,CMIN,CMAX
        INTEGER NX1,NX2,NY1,NY2
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
!------------------------------------------------------------------------------
        IF(NSLICEPIX(NBUFF).LE.0) RETURN
! boundaries C=SLICE0+K*NSLICEPIX with 0.5 < C < NAXIS+0.5 along the slice
! axis, restricted to the displayed region
        NAX=NAXIS(ISLICEAXIS(NBUFF),NBUFF)
        IF(ISLICEAXIS(NBUFF).EQ.1)THEN
          CMIN=MAX(0.5,REAL(NX1)-0.5)
          CMAX=MIN(REAL(NAX)+0.5,REAL(NX2)+0.5)
        ELSE
          CMIN=MAX(0.5,REAL(NY1)-0.5)
          CMAX=MIN(REAL(NAX)+0.5,REAL(NY2)+0.5)
        END IF
        K1=FLOOR((CMIN-SLICE0(NBUFF))/REAL(NSLICEPIX(NBUFF)))
        K2=CEILING((CMAX-SLICE0(NBUFF))/REAL(NSLICEPIX(NBUFF)))
!
        CALL PGBBUF
        CALL PGQLS(OLD_LS)
        CALL PGQLW(OLD_LW)
        CALL PGQCI(OLD_CI)
        CALL PGSLS(2)                                                  !dashed
        CALL PGSLW(1)
        CALL PGSCI(1)
        DO K=K1,K2
          C=SLICE0(NBUFF)+REAL(K*NSLICEPIX(NBUFF))
          IF((C.GT.0.5).AND.(C.LT.REAL(NAX)+0.5).AND. &
           (C.GE.CMIN).AND.(C.LE.CMAX))THEN
            IF(ISLICEAXIS(NBUFF).EQ.1)THEN
              CALL PGMOVE(C,REAL(NY1)-0.5)
              CALL PGDRAW(C,REAL(NY2)+0.5)
            ELSE
              CALL PGMOVE(REAL(NX1)-0.5,C)
              CALL PGDRAW(REAL(NX2)+0.5,C)
            END IF
          END IF
        END DO
        CALL PGSLS(OLD_LS)
        CALL PGSLW(OLD_LW)
        CALL PGSCI(OLD_CI)
        CALL PGEBUF
        END
