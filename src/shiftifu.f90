!------------------------------------------------------------------------------
! SUBROUTINE SHIFTIFU(IDIR,NAX,J1,J2)
!
! Shift the range of columns J1 to J2 used for the IFU image (see PLOTIFU)
! by its own width, to the left or to the right, without leaving the
! image (buttons 57 and 58 of the main program).
!
! Parameters
! ----------
! IDIR : INTEGER
!     Direction: -1 (left, decreasing column numbers) or +1 (right).
! NAX : INTEGER
!     Number of columns of the image (NAXIS1).
! J1, J2 : INTEGER
!     Input: first and last column of the range (1-based, any order).
!     Output: shifted range, with J1 <= J2.
!
! Notes
! -----
! With W = |J2-J1|+1 columns (one column for a single-column cut), the
! range is shifted by W columns. If the shifted range would go past the
! edge of the image, it is shifted only as far as the edge, keeping its
! width (e.g. columns 3-6 shifted to the left become 1-4); a range that
! already touches that edge does not change.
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
