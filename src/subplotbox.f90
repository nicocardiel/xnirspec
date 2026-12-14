!------------------------------------------------------------------------------
! SUBROUTINE SUBPLOTBOX(CX,CY,CG)
!
! Draw the box, the axis labels and the title of the plot of the upper-left
! plot area (SUBPLOT, and HPLOT when it is redrawn with new limits), in the
! current viewport and window.
!
! Parameters
! ----------
! CX, CY : CHARACTER*(*)
!     Labels of the X and Y axes.
! CG : CHARACTER*(*)
!     Title of the plot (e.g. the rows of a cut, '[100,110]').
!
! Notes
! -----
! If the plot has a wavelength scale (LPWVSHOWN in the COMMON block
! BLKPWVSHOWN, see pwvscale.inc), the top axis is the wavelength scale
! (WVSCALEBOX, with the calibration CRPIXPWV, CRVALPWV, CDELTPWV; the X
! axis of the plot must be in pixels), and the title, which would overlap
! its labels, is written inside the box (upper-left corner, as the title of
! a wavelength calibrated image in SUBLOOK). Otherwise the title is centred
! above the box.
!------------------------------------------------------------------------------
        SUBROUTINE SUBPLOTBOX(CX,CY,CG)
        IMPLICIT NONE
        CHARACTER*(*) CX,CY,CG
!
        INCLUDE 'pwvscale.inc'
!------------------------------------------------------------------------------
        IF(LPWVSHOWN)THEN
          CALL PGBOX('BTSN',0.0,0,'BCTSN',0.0,0)
          CALL WVSCALEBOX(CRPIXPWV,CRVALPWV,CDELTPWV)
          CALL PGLABEL(CX,CY,' ')
          CALL PGMTXT('T',-1.5,0.02,0.0,CG)
        ELSE
          CALL PGBOX('BCTSN',0.0,0,'BCTSN',0.0,0)
          CALL PGLABEL(CX,CY,' ')
          CALL PGMTXT('T',1.0,0.5,0.5,CG)
        END IF
        END
