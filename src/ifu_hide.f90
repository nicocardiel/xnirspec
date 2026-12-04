!------------------------------------------------------------------------------
! SUBROUTINE IFU_HIDE
!
! Record that the IFU image (PLOTIFU) is no longer displayed in the
! upper-left plot area (LIFUSHOWN=.FALSE. in the COMMON block BLKIFU). To
! be called by the routines that draw something else in that area, so that
! REPLOTIFU does not redraw the IFU image over it and the buttons of the 1D
! cuts are enabled again (OVERBUTTON).
!------------------------------------------------------------------------------
        SUBROUTINE IFU_HIDE
        IMPLICIT NONE
!
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
!------------------------------------------------------------------------------
        LIFUSHOWN=.FALSE.
        END
