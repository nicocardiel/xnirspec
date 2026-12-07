!------------------------------------------------------------------------------
! SUBROUTINE RPGWNAD(X1,X2,Y1,Y2)
!
! Set the window to X1-X2, Y1-Y2 with the same scale along X and Y in
! device pixels, reducing the current viewport along one axis and centring
! it, as PGWNAD does.
!
! Parameters
! ----------
! X1, X2, Y1, Y2 : REAL
!     World coordinates of the window (X1 different from X2, Y1 different
!     from Y2).
!
! Notes
! -----
! PGWNAD equalizes the physical scales (inches), using the resolution of
! the device along X and Y (pixels per inch), which on the X11 screen is
! obtained from the X server and can differ along the two axes, so that
! square pixels or regular hexagons may appear deformed. Here the size of
! the viewport in device coordinates (PGQVP(3,...)) is used instead, which
! gives the same number of device pixels per unit along X and Y on any
! device with square pixels. If the viewport has no size in device
! coordinates, only the window is set.
!------------------------------------------------------------------------------
        SUBROUTINE RPGWNAD(X1,X2,Y1,Y2)
        IMPLICIT NONE
        REAL X1,X2,Y1,Y2
!
        REAL XV1,XV2,YV1,YV2         !viewport (NDC)
        REAL XD1,XD2,YD1,YD2         !viewport (device coordinates)
        REAL SCX,SCY,S,WX,WY
!------------------------------------------------------------------------------
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQVP(3,XD1,XD2,YD1,YD2)
! device pixels per unit along X and Y
        SCX=ABS(XD2-XD1)/ABS(X2-X1)
        SCY=ABS(YD2-YD1)/ABS(Y2-Y1)
        S=MIN(SCX,SCY)
        IF(S.GT.0.0)THEN
          WX=(XV2-XV1)*S/SCX
          WY=(YV2-YV1)*S/SCY
          CALL PGSVP(0.5*(XV1+XV2-WX),0.5*(XV1+XV2+WX), &
           0.5*(YV1+YV2-WY),0.5*(YV1+YV2+WY))
        END IF
        CALL PGSWIN(X1,X2,Y1,Y2)
        END
