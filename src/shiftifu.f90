!------------------------------------------------------------------------------
! SUBROUTINE SHIFTIFU(IDIR,NAX,J1,J2)
!
! Shift a range of pixels J1 to J2 by its own width, towards lower or
! higher pixel numbers, without leaving the image (buttons 57 and 58 of
! the main program): the columns used for the IFU image (PLOTIFU), or the
! rows (cut along X) or columns (cut along Y) of the 1D cut displayed by
! PCUTPLOT.
!
! Parameters
! ----------
! IDIR : INTEGER
!     Direction: -1 (decreasing pixel numbers) or +1 (increasing).
! NAX : INTEGER
!     Number of pixels of the image along that axis.
! J1, J2 : INTEGER
!     Input: first and last pixel of the range (1-based, any order).
!     Output: shifted range, with J1 <= J2.
!
! Notes
! -----
! With W = |J2-J1|+1 pixels (one pixel for a single-row or single-column
! cut), the range is shifted by W pixels. If the shifted range would go
! past the edge of the image, it is shifted only as far as the edge,
! keeping its width (e.g. pixels 3-6 shifted to lower numbers become 1-4);
! a range that already touches that edge does not change.
!------------------------------------------------------------------------------
        SUBROUTINE SHIFTIFU(IDIR,NAX,J1,J2)
        IMPLICIT NONE
        INTEGER IDIR,NAX,J1,J2
!
        INTEGER JA,JB,W
!------------------------------------------------------------------------------
        JA=MIN(J1,J2)
        JB=MAX(J1,J2)
        W=JB-JA+1
        IF(IDIR.LT.0)THEN
          JA=MAX(1,JA-W)
          JB=JA+W-1
        ELSE
          JB=MIN(NAX,JB+W)
          JA=JB-W+1
        END IF
        J1=JA
        J2=JB
        END
