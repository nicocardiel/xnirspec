!------------------------------------------------------------------------------
! SUBROUTINE REPLOTIFU
!
! Redraw the IFU image displayed in the upper-left plot area (PLOTIFU), for
! instance after changing the cuts BG and FG of the current image. Nothing
! is done if no IFU image is displayed (LIFUSHOWN in the COMMON block
! BLKIFU), if it was computed from a buffer different from the current one
! (NCBUFF), or if the IFU reconstruction is no longer available for that
! buffer (IFU_AVAILABLE).
!------------------------------------------------------------------------------
        SUBROUTINE REPLOTIFU
        IMPLICIT NONE
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER NCBUFF
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
!------------------------------------------------------------------------------
        IF(.NOT.LIFUSHOWN) RETURN
        IF(IFUBUFF.NE.NCBUFF) RETURN
        IF(.NOT.IFU_AVAILABLE(IFUBUFF)) RETURN
        CALL PLOTIFU(IFUBUFF,IFUJ1,IFUJ2)
        END
