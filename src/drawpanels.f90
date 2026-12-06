!------------------------------------------------------------------------------
! SUBROUTINE DRAWPANELS
!
! Draw the sunken 3D border of the three figure panels below the rows of
! buttons 1 to 60: 1D cuts or IFU image (upper left), histogram (lower
! left, including the row of buttons 171-174) and main image (right).
!
! Notes
! -----
! Panels in normalized device coordinates (NDC): upper left X 0-0.40,
! Y YLEFTSPLIT-YBUTTBAR; lower left X 0-0.40, Y 0-YLEFTSPLIT; right
! X 0.40-1, Y 0-YBUTTBAR. Each edge is drawn as two adjacent 1-pixel lines inside
! the panel (the pixel size in NDC is obtained from PGQVSZ), with the
! greys defined by RPGBEGOK for the buttons and suited to the black
! background: dark (14, 0.3) and medium (12, 0.5) on the top and left
! edges, light (13, 0.7) and medium-light (15, 0.6) on the bottom and right
! edges (outer and inner line, respectively), so that each panel looks
! recessed and adjacent panels are separated by a groove. YBUTTBAR is
! defined in plotregion.inc.
!
! The erasures of the panels (e.g. SUBLOOK, SUBPLOT, HISTOGRAM) also
! erase their borders, so this routine is called at each iteration of the
! main loop, before waiting for the next button. The viewport, window,
! colour index and line width are restored on exit.
!------------------------------------------------------------------------------
        SUBROUTINE DRAWPANELS
        IMPLICIT NONE
        INCLUDE 'plotregion.inc'                   !YBUTTBAR
!
        INTEGER NPANEL
        PARAMETER (NPANEL=3)
!
        INTEGER K,OLD_CI,OLD_LW
        REAL PX1(NPANEL),PX2(NPANEL),PY1(NPANEL),PY2(NPANEL)
        REAL XV1,XV2,YV1,YV2,XW1,XW2,YW1,YW2
        REAL XS1,XS2,YS1,YS2,DX,DY
!
        DATA PX1/0.00,0.00,0.40/
        DATA PX2/0.40,0.40,1.00/
        DATA PY1/YLEFTSPLIT,0.00,0.00/
        DATA PY2/YBUTTBAR,YLEFTSPLIT,YBUTTBAR/
!------------------------------------------------------------------------------
        CALL PGBBUF
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        CALL PGQCI(OLD_CI)
        CALL PGQLW(OLD_LW)
! size of one device pixel in NDC (devices without pixels: a small value)
        CALL PGQVSZ(3,XS1,XS2,YS1,YS2)
        IF((XS2-XS1).GT.1.0)THEN
          DX=1.0/(XS2-XS1)
        ELSE
          DX=0.001
        END IF
        IF((YS2-YS1).GT.1.0)THEN
          DY=1.0/(YS2-YS1)
        ELSE
          DY=0.001
        END IF
        CALL PGSVP(0.0,1.0,0.0,1.0)
        CALL PGSWIN(0.0,1.0,0.0,1.0)
        CALL PGSLW(1)
        DO K=1,NPANEL
! outer lines (centred on the first pixel inside the panel)
          CALL BEVEL(PX1(K)+0.5*DX,PX2(K)-0.5*DX,PY1(K)+0.5*DY, &
           PY2(K)-0.5*DY,14,13)
! inner lines (second pixel)
          CALL BEVEL(PX1(K)+1.5*DX,PX2(K)-1.5*DX,PY1(K)+1.5*DY, &
           PY2(K)-1.5*DY,12,15)
        END DO
        CALL PGSCI(OLD_CI)
        CALL PGSLW(OLD_LW)
        CALL PGSVP(XV1,XV2,YV1,YV2)
        CALL PGSWIN(XW1,XW2,YW1,YW2)
        CALL PGEBUF
!
        CONTAINS
!------------------------------------------------------------------------------
! SUBROUTINE BEVEL(X1,X2,Y1,Y2,ICTL,ICBR)
!
! Draw the rectangle X1-X2, Y1-Y2 (NDC) with colour index ICTL on the top
! and left edges and ICBR on the bottom and right edges.
!------------------------------------------------------------------------------
        SUBROUTINE BEVEL(X1,X2,Y1,Y2,ICTL,ICBR)
        REAL X1,X2,Y1,Y2
        INTEGER ICTL,ICBR
!
        CALL PGSCI(ICTL)
        CALL PGMOVE(X1,Y1)
        CALL PGDRAW(X1,Y2)
        CALL PGDRAW(X2,Y2)
        CALL PGSCI(ICBR)
        CALL PGDRAW(X2,Y1)
        CALL PGDRAW(X1,Y1)
        END SUBROUTINE BEVEL
        END
