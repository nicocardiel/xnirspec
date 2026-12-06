!------------------------------------------------------------------------------
! LOGICAL FUNCTION IFU_CANSHIFT(IDIR)
!
! Tell whether the range of columns of the displayed IFU image can be
! shifted to the left or to the right (buttons 57 and 58, see SHIFTIFU).
!
! Parameters
! ----------
! IDIR : INTEGER
!     Direction: -1 (left) or +1 (right).
!
! Returns
! -------
! IFU_CANSHIFT : LOGICAL
!     .TRUE. if an IFU image is displayed (LIFUSHOWN in the COMMON block
!     BLKIFU), computed from the current buffer (IFUBUFF=NCBUFF), whose IFU
!     reconstruction is still available (IFU_AVAILABLE), the range of
!     columns IFUJ1 to IFUJ2 does not cover the whole image, and it does
!     not touch the edge of the image in the direction IDIR (first column
!     greater than 1 for IDIR=-1, last column smaller than NAXIS1 for
!     IDIR=+1).
!------------------------------------------------------------------------------
        LOGICAL FUNCTION IFU_CANSHIFT(IDIR)
        IMPLICIT NONE
        INTEGER IDIR
!
        INCLUDE 'dimensions.inc'
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER JA,JB,NAX
        INTEGER NCBUFF
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
!------------------------------------------------------------------------------
        IFU_CANSHIFT=.FALSE.
        IF(.NOT.LIFUSHOWN) RETURN
        IF(IFUBUFF.NE.NCBUFF) RETURN
        IF(.NOT.IFU_AVAILABLE(IFUBUFF)) RETURN
        NAX=NAXIS(1,IFUBUFF)
        JA=MIN(IFUJ1,IFUJ2)
        JB=MAX(IFUJ1,IFUJ2)
! whole image (average of all the columns): nothing to shift
        IF((JA.LE.1).AND.(JB.GE.NAX)) RETURN
        IF(IDIR.LT.0)THEN
          IFU_CANSHIFT=(JA.GT.1)
        ELSE
          IFU_CANSHIFT=(JB.LT.NAX)
        END IF
        END
