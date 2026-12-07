!------------------------------------------------------------------------------
! LOGICAL FUNCTION CUT_CANSHIFT(IDIR)
!
! Tell whether the 1D cut displayed in the upper-left plot area (PCUTPLOT)
! can be shifted (buttons 57 and 58 of the main program, see SHIFTIFU):
! the averaged rows of a cut along X move down (IDIR=-1) or up (IDIR=+1),
! and the averaged columns of a cut along Y move to the left (IDIR=-1) or
! to the right (IDIR=+1).
!
! Parameters
! ----------
! IDIR : INTEGER
!     Direction: -1 or +1.
!
! Returns
! -------
! CUT_CANSHIFT : LOGICAL
!     .TRUE. if a cut is displayed (LCUTSHOWN in the COMMON block BLKCUT),
!     computed from the current buffer (ICUTBUFF=NCBUFF), its range of rows
!     (ICUTAXIS=1) or columns (ICUTAXIS=2) ICUT1 to ICUT2 does not cover
!     the whole image along that axis, and it does not touch the edge of
!     the image in the direction IDIR.
!------------------------------------------------------------------------------
        LOGICAL FUNCTION CUT_CANSHIFT(IDIR)
        IMPLICIT NONE
        INTEGER IDIR
!
        INCLUDE 'dimensions.inc'
!
        INTEGER JA,JB,NAX
        INTEGER NCBUFF
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
!------------------------------------------------------------------------------
        CUT_CANSHIFT=.FALSE.
        IF(.NOT.LCUTSHOWN) RETURN
        IF(ICUTBUFF.NE.NCBUFF) RETURN
        IF((ICUTBUFF.LT.1).OR.(ICUTBUFF.GT.NMAXBUFF)) RETURN
! a cut along X averages rows (axis 2), a cut along Y averages columns
        IF(ICUTAXIS.EQ.1)THEN
          NAX=NAXIS(2,ICUTBUFF)
        ELSE
          NAX=NAXIS(1,ICUTBUFF)
        END IF
        JA=MIN(ICUT1,ICUT2)
        JB=MAX(ICUT1,ICUT2)
! whole image (average of all the rows or columns): nothing to shift
        IF((JA.LE.1).AND.(JB.GE.NAX)) RETURN
        IF(IDIR.LT.0)THEN
          CUT_CANSHIFT=(JA.GT.1)
        ELSE
          CUT_CANSHIFT=(JB.LT.NAX)
        END IF
        END
