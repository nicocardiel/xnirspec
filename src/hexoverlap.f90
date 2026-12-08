!------------------------------------------------------------------------------
! REAL FUNCTION HEXOVERLAP(XC,YC,S,XH,YH,D)
!
! Exact area of the intersection between a square pixel and a regular
! hexagon with its flat sides at the top and bottom (as the fibres of the
! MEGARA LCB drawn by MEGARA_PLOT).
!
! Parameters
! ----------
! XC, YC : REAL
!     Centre of the square, whose sides are parallel to the axes.
! S : REAL
!     Side of the square.
! XH, YH : REAL
!     Centre of the hexagon.
! D : REAL
!     Distance between the flat sides (top and bottom) of the hexagon; its
!     corners are at a distance D/SQRT(3) from the centre, along X and at
!     +-60 degrees.
!
! Returns
! -------
! HEXOVERLAP : REAL
!     Area of the intersection (0 if they do not overlap), in the units of
!     the coordinates squared.
!
! Notes
! -----
! The hexagon (6 vertices) is clipped successively by the 4 half-planes
! that define the square (Sutherland-Hodgman algorithm; the result is a
! convex polygon with at most 10 vertices), and the area of the clipped
! polygon is computed with the shoelace formula. The computation is done
! in double precision, relative to the centre of the square.
!------------------------------------------------------------------------------
        REAL FUNCTION HEXOVERLAP(XC,YC,S,XH,YH,D)
        IMPLICIT NONE
        REAL XC,YC,S,XH,YH,D
!
        INTEGER NVMAX
        PARAMETER (NVMAX=12)
!
        INTEGER K,NV,NW,IEDGE,K2
        DOUBLE PRECISION R,H,HS,A
        DOUBLE PRECISION PX(NVMAX),PY(NVMAX),QX(NVMAX),QY(NVMAX)
        DOUBLE PRECISION X1,Y1,X2,Y2,D1,D2,T
!------------------------------------------------------------------------------
        HEXOVERLAP=0.0
        R=DBLE(D)/SQRT(3.0D0)                     !centre to the corners
        H=0.5D0*DBLE(D)                           !centre to the flat sides
        HS=0.5D0*DBLE(S)                          !half side of the square
! bounding boxes that do not overlap
        IF(ABS(DBLE(XH)-DBLE(XC)).GE.HS+R) RETURN
        IF(ABS(DBLE(YH)-DBLE(YC)).GE.HS+H) RETURN
! vertices of the hexagon (counterclockwise), relative to the centre of
! the square
        PX(1)=DBLE(XH)-DBLE(XC)+R
        PY(1)=DBLE(YH)-DBLE(YC)
        PX(2)=DBLE(XH)-DBLE(XC)+0.5D0*R
        PY(2)=DBLE(YH)-DBLE(YC)+H
        PX(3)=DBLE(XH)-DBLE(XC)-0.5D0*R
        PY(3)=PY(2)
        PX(4)=DBLE(XH)-DBLE(XC)-R
        PY(4)=PY(1)
        PX(5)=PX(3)
        PY(5)=DBLE(YH)-DBLE(YC)-H
        PX(6)=PX(2)
        PY(6)=PY(5)
        NV=6
! clipping by the half-planes x <= HS, -x <= HS, y <= HS and -y <= HS
        DO IEDGE=1,4
          NW=0
          DO K=1,NV
            K2=MOD(K,NV)+1
            X1=PX(K)
            Y1=PY(K)
            X2=PX(K2)
            Y2=PY(K2)
! signed distances to the line (inside when <= 0)
            D1=EDGEDIST(IEDGE,X1,Y1)
            D2=EDGEDIST(IEDGE,X2,Y2)
            IF(D1.LE.0.0D0)THEN
              NW=NW+1
              QX(NW)=X1
              QY(NW)=Y1
            END IF
! the side crosses the line: add the intersection
            IF(((D1.LT.0.0D0).AND.(D2.GT.0.0D0)).OR. &
             ((D1.GT.0.0D0).AND.(D2.LT.0.0D0)))THEN
              T=D1/(D1-D2)
              NW=NW+1
              QX(NW)=X1+T*(X2-X1)
              QY(NW)=Y1+T*(Y2-Y1)
            END IF
          END DO
          NV=NW
          IF(NV.LT.3) RETURN
          DO K=1,NV
            PX(K)=QX(K)
            PY(K)=QY(K)
          END DO
        END DO
! area of the clipped polygon (shoelace formula)
        A=0.0D0
        DO K=1,NV
          K2=MOD(K,NV)+1
          A=A+PX(K)*PY(K2)-PX(K2)*PY(K)
        END DO
        HEXOVERLAP=REAL(0.5D0*ABS(A))
!
        CONTAINS
!------------------------------------------------------------------------------
! signed distance of (X,Y) to the edge IEDGE of the square (x=HS, x=-HS,
! y=HS, y=-HS), positive outside the square
!------------------------------------------------------------------------------
        DOUBLE PRECISION FUNCTION EDGEDIST(IEDGE_,X,Y)
        INTEGER IEDGE_
        DOUBLE PRECISION X,Y
!
        IF(IEDGE_.EQ.1)THEN
          EDGEDIST=X-HS
        ELSEIF(IEDGE_.EQ.2)THEN
          EDGEDIST=-X-HS
        ELSEIF(IEDGE_.EQ.3)THEN
          EDGEDIST=Y-HS
        ELSE
          EDGEDIST=-Y-HS
        END IF
        END FUNCTION EDGEDIST
!
        END
