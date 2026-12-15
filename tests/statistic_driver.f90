!------------------------------------------------------------------------------
! Driver for test_statistic.sh: calls STATISTIC (with LSHOW=.TRUE., so that
! the positions of the minimum and maximum are printed) on several boxes of
! small test images. Before each call it prints "CASE:<name>", and after it
! "RESULT:<name>:" followed by FMEAN, FMIN and FMAX (COMMON BLKESTADISTICA)
! with a fixed format. "DONE" is printed at the end.
!
! Test images (200x100 pixels, X = column, Y = row, 1-based), with zero
! errors in the matching error buffers:
! - buffer 1: X+1000*Y (minimum of any box at its first pixel, i.e. its
!   lower-left corner)
! - buffer 2: -(X+1000*Y) (maximum of any box at its first pixel)
! - buffer 3: -1 except pixel (51,21), equal to 7.5
!------------------------------------------------------------------------------
        PROGRAM STATISTIC_DRIVER
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_IMAGEN_
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_imagen_.inc'
        INCLUDE 'dimensions.inc'
!
        INTEGER NX,NY
        PARAMETER (NX=200,NY=100)
        INTEGER I,J
        REAL FMEAN,FSIGMA,FMEDIAN,FMIN,FMAX
        REAL BG,FG
        LOGICAL LECHO
        COMMON/BLKESTADISTICA/FMEAN,FSIGMA,FMEDIAN,FMIN,FMAX
        COMMON/BLKBGFG/BG,FG
        COMMON/BLKLECHO/LECHO
!------------------------------------------------------------------------------
        LECHO=.FALSE.
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Array_IMAGEN_
        DO I=1,NY
          DO J=1,NX
            IMAGEN(J,I,1)=REAL(J+1000*I)
            IMAGEN(J,I,2)=-REAL(J+1000*I)
            IMAGEN(J,I,3)=-1.0
            IMAGEN(J,I,1+NMAXBUFF/2)=0.0
            IMAGEN(J,I,2+NMAXBUFF/2)=0.0
            IMAGEN(J,I,3+NMAXBUFF/2)=0.0
          END DO
        END DO
        IMAGEN(51,21,3)=7.5
        BG=0.0
        FG=0.0
! minimum at the first pixel of the box
        WRITE(*,'(A)') 'CASE:min_first'
        CALL STATISTIC(1,50,60,20,30,.TRUE.,.TRUE.,.TRUE.,0.0,.FALSE.)
        CALL SHOWRESULT('min_first')
! maximum at the first pixel of the box
        WRITE(*,'(A)') 'CASE:max_first'
        CALL STATISTIC(2,50,60,20,30,.TRUE.,.TRUE.,.TRUE.,0.0,.FALSE.)
        CALL SHOWRESULT('max_first')
! 3x3 box (9 pixels < 20): quantiles of the smallest boxes
        WRITE(*,'(A)') 'CASE:small_box'
        CALL STATISTIC(1,50,52,20,22,.TRUE.,.TRUE.,.TRUE.,0.0,.FALSE.)
        CALL SHOWRESULT('small_box')
! a single pixel left by the mask, not at the first pixel of the box
        WRITE(*,'(A)') 'CASE:mask_single'
        CALL STATISTIC(3,50,52,20,22,.TRUE.,.TRUE.,.TRUE.,-1.0,.TRUE.)
        CALL SHOWRESULT('mask_single')
! a single pixel within BG-FG, not at the first pixel of the box
        WRITE(*,'(A)') 'CASE:bgfg_single'
        BG=21050.5
        FG=21051.5
        CALL STATISTIC(1,50,52,20,22,.TRUE.,.TRUE.,.FALSE.,0.0,.FALSE.)
        CALL SHOWRESULT('bgfg_single')
!
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Array_IMAGEN_
        WRITE(*,'(A)') 'DONE'
        END PROGRAM STATISTIC_DRIVER
!------------------------------------------------------------------------------
! Print "RESULT:<name>:" followed by FMEAN, FMIN and FMAX.
!------------------------------------------------------------------------------
        SUBROUTINE SHOWRESULT(CNAME)
        IMPLICIT NONE
        CHARACTER*(*) CNAME
        REAL FMEAN,FSIGMA,FMEDIAN,FMIN,FMAX
        COMMON/BLKESTADISTICA/FMEAN,FSIGMA,FMEDIAN,FMIN,FMAX
        WRITE(*,'(A,3F13.4)') 'RESULT:'//CNAME//':',FMEAN,FMIN,FMAX
        END
