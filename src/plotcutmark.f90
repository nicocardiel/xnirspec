!------------------------------------------------------------------------------
! SUBROUTINE PLOTCUTMARK
!
! Mark on the displayed image of the current buffer (NCBUFF) the rows or
! columns used for the content of the upper-left plot area, after they
! have been shifted with the arrow buttons 57 and 58 of the main program:
! two lines (colour 5) along the edges of the range, at J1-0.5 and
! J2+0.5. The columns of the IFU image (LIFUSHOWN, IFUJ1 to IFUJ2 of
! buffer IFUBUFF; COMMON block BLKIFU, see PLOTIFU) and the columns of a
! cut along Y are marked with vertical lines, and the rows of a cut along
! X with horizontal lines (LCUTSHOWN, ICUTAXIS, ICUT1 to ICUT2 of buffer
! ICUTBUFF; COMMON block BLKCUT, see PCUTPLOT).
!
! Notes
! -----
! Nothing is drawn unless the marker is enabled (LCUTMARK in the COMMON
! block BLKCUTMARK, set by the main program when buttons 57 or 58 are
! used, and cleared when a new range is selected with the cursor or a new
! image is read), the range belongs to the current buffer, and its edges
! lie within the displayed region (NX1:NX2, NY1:NY2). LCUTMARKDRAWN (same
! COMMON block) is set to .TRUE. when at least one line has been drawn,
! and to .FALSE. otherwise. Since a line cannot be erased, the routine
! must be called right after the image has been drawn (SUBLOOK does it),
! or when no marker is displayed on it (LCUTMARKDRAWN=.FALSE.); to move a
! displayed marker the image has to be redrawn. The current viewport and
! window must be those of the image. The lines are kept one device pixel
! inside the area of the image (NX1-0.5 to NX2+0.5, NY1-0.5 to NY2+0.5),
! since the narrow band between the image and the frame is not covered
! when the image is redrawn.
!------------------------------------------------------------------------------
        SUBROUTINE PLOTCUTMARK
        IMPLICIT NONE
!
        INTEGER JA,JB
        INTEGER OLDCI,OLDLS
        INTEGER NCBUFF
        INTEGER NX1,NX2,NY1,NY2
        REAL XL(2),YL(2)
        REAL EDGE(2)
        REAL XA,XB,YA,YB                 !area of the image (world coordinates)
        REAL DX,DY            !size of a device pixel (world coordinates)
        REAL XV1,XV2,YV1,YV2,XW1,XW2,YW1,YW2
        LOGICAL LVERT
        INTEGER K
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        LOGICAL LCUTMARK,LCUTMARKDRAWN
!
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        COMMON/BLKCUTMARK/LCUTMARK,LCUTMARKDRAWN
!------------------------------------------------------------------------------
        LCUTMARKDRAWN=.FALSE.
        IF(.NOT.LCUTMARK) RETURN
! range and orientation of the lines (LVERT: vertical lines at columns)
        IF(LIFUSHOWN.AND.(IFUBUFF.EQ.NCBUFF))THEN
          JA=MIN(IFUJ1,IFUJ2)
          JB=MAX(IFUJ1,IFUJ2)
          LVERT=.TRUE.
        ELSEIF(LCUTSHOWN.AND.(ICUTBUFF.EQ.NCBUFF))THEN
          JA=MIN(ICUT1,ICUT2)
          JB=MAX(ICUT1,ICUT2)
          LVERT=(ICUTAXIS.NE.1)            !a cut along X averages rows
        ELSE
          RETURN
        END IF
! pixel J covers J-0.5 to J+0.5
        EDGE(1)=REAL(JA)-0.5
        EDGE(2)=REAL(JB)+0.5
! area of the image, reduced by one device pixel on each side
        CALL PGQVP(3,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        DX=0.0
        DY=0.0
        IF(XV2.GT.XV1) DX=ABS(XW2-XW1)/(XV2-XV1)
        IF(YV2.GT.YV1) DY=ABS(YW2-YW1)/(YV2-YV1)
        XA=REAL(NX1)-0.5+DX
        XB=REAL(NX2)+0.5-DX
        YA=REAL(NY1)-0.5+DY
        YB=REAL(NY2)+0.5-DY
!------------------------------------------------------------------------------
        CALL PGQCI(OLDCI)
        CALL PGQLS(OLDLS)
        CALL PGSCI(5)
        CALL PGSLS(1)
        DO K=1,2
          IF(LVERT)THEN
            IF((EDGE(K).GE.REAL(NX1)-0.5).AND.(EDGE(K).LE.REAL(NX2)+0.5))THEN
              XL(1)=MIN(MAX(EDGE(K),XA),XB)
              XL(2)=XL(1)
              YL(1)=YA
              YL(2)=YB
              CALL PGLINE(2,XL,YL)
              LCUTMARKDRAWN=.TRUE.
            END IF
          ELSE
            IF((EDGE(K).GE.REAL(NY1)-0.5).AND.(EDGE(K).LE.REAL(NY2)+0.5))THEN
              XL(1)=XA
              XL(2)=XB
              YL(1)=MIN(MAX(EDGE(K),YA),YB)
              YL(2)=YL(1)
              CALL PGLINE(2,XL,YL)
              LCUTMARKDRAWN=.TRUE.
            END IF
          END IF
        END DO
        CALL PGSLS(OLDLS)
        CALL PGSCI(OLDCI)
        END
