!
!******************************************************************************
! SUBROUTINE PLOTVERSION
!
! Write the label "xnirspec v<version>" in the lower-right corner of the
! graphics window, below the plot region of the 2D image.
!
! Notes
! -----
! The label is written in normalized device coordinates (NDC), with its
! baseline at Y=YLABEL and right-justified at X=XLABEL, with character
! height CHLABEL. One character height unit is at most 1/40 of the view
! surface height, i.e. 0.025 in NDC along Y. The plot region of the image
! starts at Y=0.05 (BUTTSPR in the main program), and the numeric labels of
! the X axis, written by PGBOX with character height CHAXES=0.8 (SUBLOOK)
! 1.2 character heights below the axis, have their baseline at
! Y >= 0.05-1.2*0.8*0.025 = 0.026, whereas the top of the label is at
! Y <= YLABEL+CHLABEL*0.025 = 0.02325: the label does not overlap with these
! numbers, whatever the size and position of the image. The label is kept
! a few pixels away from the 3D border of the panel (DRAWPANELS).
!
! The viewport, window, character height and colour index are restored on
! exit, so that the routine can be called at any moment. The label is
! erased by SUBLOOK when a new image is displayed, and SUBLOOK calls this
! routine again.
!------------------------------------------------------------------------------
        SUBROUTINE PLOTVERSION
        IMPLICIT NONE
        INCLUDE 'version.inc'
!
        REAL XLABEL,YLABEL,CHLABEL
        PARAMETER (XLABEL=0.99,YLABEL=0.007,CHLABEL=0.65)
!
        INTEGER OLD_CI
        REAL OLD_CH
        REAL XV1,XV2,YV1,YV2
        REAL XW1,XW2,YW1,YW2
!------------------------------------------------------------------------------
        CALL PGBBUF
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        CALL PGQCH(OLD_CH)
        CALL PGQCI(OLD_CI)
!
        CALL PGSVP(0.0,1.0,0.0,1.0)
        CALL PGSWIN(0.0,1.0,0.0,1.0)
        CALL PGSCH(CHLABEL)
        CALL PGSCI(15)                                            !light grey
        CALL PGPTXT(XLABEL,YLABEL,0.0,1.0,'xnirspec v'//VERSION)
!
        CALL PGSCI(OLD_CI)
        CALL PGSCH(OLD_CH)
        CALL PGSVP(XV1,XV2,YV1,YV2)
        CALL PGSWIN(XW1,XW2,YW1,YW2)
        CALL PGEBUF
        END
