!------------------------------------------------------------------------------
! SUBROUTINE YCUTERR(NBUFF,IX1,IX2,SY)
!
! Error of the [y] cut profile computed by YCUT, from the error image in
! buffer NBUFF: for each row I, the error of the mean of the columns IX1
! to IX2 (independent errors E), SY(I) = SQRT(SUM E(J,I)**2) / N, with N
! the number of columns.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with the error image (1 to NMAXBUFF).
! IX1, IX2 : INTEGER
!     First and last columns (1-based; any order).
!
! Returns
! -------
! SY : REAL array (NYMAX)
!     SY(I) for the rows I=1,...,NAXIS2 of the buffer.
!------------------------------------------------------------------------------
        SUBROUTINE YCUTERR(NBUFF,IX1,IX2,SY)
        USE Dynamic_Array_IMAGEN
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
!
        INCLUDE 'dimensions.inc'
!
        INTEGER NBUFF,IX1,IX2
        REAL SY(NYMAX)
!
        INTEGER I,J,J1,J2
        INTEGER NAXIS(2,NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
!------------------------------------------------------------------------------
        J1=MIN(IX1,IX2)
        J2=MAX(IX1,IX2)
        DO I=1,NAXIS(2,NBUFF)
          SY(I)=0.0
          DO J=J1,J2
            SY(I)=SY(I)+IMAGEN(J,I,NBUFF)*IMAGEN(J,I,NBUFF)
          END DO
          SY(I)=SQRT(SY(I))/REAL(J2-J1+1)
        END DO
        END
