!------------------------------------------------------------------------------
! Driver for test_pcut.sh: runs PCUT (buttons 16 and 17 of the main
! program) in the modes that do not use the cursor: 'all' (MODECUT=3) and
! 'manual' (MODECUT=4), in which the first and last rows (cut along X) or
! columns (cut along Y) are read from stdin (READILIM). PGPLOT is opened
! with the /NULL device.
!
! Image (buffer #1): 20 x 10 pixels (NAXIS1 x NAXIS2), pixel (J,I) =
! 100*I + J, so that the cut along X (mean of the rows IY1 to IY2) is
! 50*(IY1+IY2) + J and the cut along Y (mean of the columns IX1 to IX2) is
! 100*I + (IX1+IX2)/2. Displayed region: X=5,...,15, Y=3,...,8.
!
! Test cases (first command-line argument) and expected range:
!   x_all      : MODECUT=3, cut along X, nothing read: rows 3 to 8
!   x_default  : MODECUT=4, two empty answers: rows 3 to 8 (displayed
!                region)
!   x_set      : MODECUT=4, rows 1 to 2 (outside the displayed region)
!   x_retry    : MODECUT=4, first row 0 and 11 (rejected), then 6; last
!                row 5 (rejected, smaller than the first one), then the
!                default (8): rows 6 to 8
!   x_lastdef  : MODECUT=4, first row 9, last row by default (9, the
!                first row, since it is above the displayed region)
!   y_all      : MODECUT=3, cut along Y: columns 5 to 15
!   y_default  : MODECUT=4, two empty answers: columns 5 to 15
!   y_set      : MODECUT=4, columns 18 to 20
!   y_retry    : MODECUT=4, first column 21 and 'abc' (rejected), then 3;
!                last column 2 (rejected), then 3: column 3
!------------------------------------------------------------------------------
        PROGRAM PCUT_DRIVER
        USE TEST_UTILS
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_xypb.inc'
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
!
        INTEGER NC1,NC2
        PARAMETER (NC1=20,NC2=10)
!
        INTEGER I,J,ID,PGOPEN
        INTEGER MODECUT,K1,K2,K1EXP,K2EXP
        CHARACTER*1 CAXIS
        CHARACTER*20 CCASE
        REAL, DIMENSION(:), ALLOCATABLE :: XP,YP
        LOGICAL LOK
! global variables (COMMONs) shared with PCUT, PCUTPLOT and READILIM
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCBUFF
        INTEGER NX1,NX2,NY1,NY2
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        LOGICAL LOVERCUTS
        LOGICAL LMANLIM
        INTEGER IMANAXIS
        REAL XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        LOGICAL LECHO
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKLOVERCUTS/LOVERCUTS
        COMMON/BLKMANLIM/LMANLIM,IMANAXIS,XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        COMMON/BLKLECHO/LECHO
!------------------------------------------------------------------------------
        CALL GET_COMMAND_ARGUMENT(1,CCASE)
        WRITE(*,'(A)') 'Test case: '//TRIM(CCASE)
        LECHO=.FALSE.
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Arrays_XYPB
        ALLOCATE(XP(NXYMAX*NOVERSAMPMAX),YP(NXYMAX*NOVERSAMPMAX))
        NAXIS=0
        NAXIS(1,1)=NC1
        NAXIS(2,1)=NC2
        DO I=1,NC2
          DO J=1,NC1
            IMAGEN(J,I,1)=100.0*REAL(I)+REAL(J)
          END DO
        END DO
        NCBUFF=1
        NX1=5
        NX2=15
        NY1=3
        NY2=8
        LIFU=.FALSE.
        LIFUSHOWN=.FALSE.
        LOVERCUTS=.FALSE.
        LMANLIM=.FALSE.
        ID=PGOPEN('/NULL')
        IF(ID.LE.0)THEN
          WRITE(*,'(A)') 'FAIL: PGOPEN(''/NULL'')'
          ERROR STOP 1
        END IF
        CALL PGSVP(0.1,0.9,0.1,0.9)
        CALL PGSWIN(0.5,REAL(NC1)+0.5,0.5,REAL(NC2)+0.5)
!
        MODECUT=4
        SELECT CASE(TRIM(CCASE))
        CASE('x_all')
          MODECUT=3
          CAXIS='X'
          K1EXP=3
          K2EXP=8
        CASE('x_default')
          CAXIS='X'
          K1EXP=3
          K2EXP=8
        CASE('x_set')
          CAXIS='X'
          K1EXP=1
          K2EXP=2
        CASE('x_retry')
          CAXIS='X'
          K1EXP=6
          K2EXP=8
        CASE('x_lastdef')
          CAXIS='X'
          K1EXP=9
          K2EXP=9
        CASE('y_all')
          MODECUT=3
          CAXIS='Y'
          K1EXP=5
          K2EXP=15
        CASE('y_default')
          CAXIS='Y'
          K1EXP=5
          K2EXP=15
        CASE('y_set')
          CAXIS='Y'
          K1EXP=18
          K2EXP=20
        CASE('y_retry')
          CAXIS='Y'
          K1EXP=3
          K2EXP=3
        CASE DEFAULT
          WRITE(*,'(A)') 'FAIL: unknown test case '//TRIM(CCASE)
          ERROR STOP 1
        END SELECT
!
        CALL PCUT(CAXIS,MODECUT,K1,K2,XP,YP)
        CALL CHECK_INT('K1',K1,K1EXP)
        CALL CHECK_INT('K2',K2,K2EXP)
        LOK=.TRUE.
        IF(CAXIS.EQ.'X')THEN
          DO J=1,NC1
            IF(ABS(YP(J)-(50.0*REAL(K1EXP+K2EXP)+REAL(J))).GT. &
             1.E-4*ABS(YP(J))) LOK=.FALSE.
          END DO
        ELSE
          DO I=1,NC2
            IF(ABS(YP(I)-(100.0*REAL(I)+0.5*REAL(K1EXP+K2EXP))).GT. &
             1.E-4*ABS(YP(I))) LOK=.FALSE.
          END DO
        END IF
        CALL CHECK_TRUE('cut values',LOK)
!
        CALL PGCLOS
        DEALLOCATE(XP,YP)
        CALL Deallocate_Arrays_XYPB
        CALL Deallocate_Array_IMAGEN
        CALL TEST_SUMMARY()
        END PROGRAM PCUT_DRIVER
