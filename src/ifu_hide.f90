!------------------------------------------------------------------------------
! SUBROUTINE IFU_HIDE
!
! Record that the IFU image (PLOTIFU) is no longer displayed in the
! upper-left plot area (LIFUSHOWN=.FALSE. in the COMMON block BLKIFU), and
! neither is a 1D cut of PCUT (LCUTSHOWN=.FALSE. in the COMMON block
! BLKCUT, see PCUTPLOT). To be called by the routines that draw something
! else in that area (e.g. SUBPLOT), so that REPLOTIFU does not redraw the
! IFU image over it, the buttons of the 1D cuts are enabled again and the
! arrow buttons 57 and 58 are disabled (OVERBUTTON).
!------------------------------------------------------------------------------
        SUBROUTINE IFU_HIDE
        IMPLICIT NONE
!
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
!------------------------------------------------------------------------------
        LIFUSHOWN=.FALSE.
        LCUTSHOWN=.FALSE.
        END
