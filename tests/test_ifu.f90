!------------------------------------------------------------------------------
! Unit tests for the IFU reconstruction of RSS images: IFU_AVAILABLE,
! IFUIMAGE, PLOTIFU (with the PGPLOT /NULL device), IFU_HIDE (through
! SUBPLOT), the shift of the columns of the IFU image (SHIFTIFU and
! IFU_CANSHIFT, buttons 57 and 58), the conversion of a cursor
! position into IFU coordinates (IFUCURSOR), and the 1D cuts drawn by
! PCUTPLOT, whose range can also be shifted (CUT_CANSHIFT), and the
! marker of the shifted range on the main image (PLOTCUTMARK), and the
! manual limits of the cuts (button 44, COMMON BLKMANLIM) in PCUTPLOT.
!
! Test cube: CUBE(J,I,K) = 100*I + J + 1000*K, with NC1 x NC2 x NC3 =
! 4 x 3 x 5. RSS images are built in the buffers as SLEEFITS does:
!   #1: option -2, N=1, IROTATE=0: RSS(K,(J-1)*NC2+I) = CUBE(J,I,K)
!   #2: option -3, N=2, cube 4 x 2 x 5 (first two rows of CUBE), a single
!       slice: RSS(K,J) = CUBE(J,1,K) + CUBE(J,2,K)
!   #3: #1 with IROTATE=180 (both axes reversed)
!   #4: #1 with IROTATE=90 (IFU not available)
!   #5: no RSS image
! The IFU image for the columns K1 to K2 is the mean over K of the RSS
! values of the corresponding row.
!------------------------------------------------------------------------------
        PROGRAM TEST_IFU
        USE TEST_UTILS
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_xypb.inc'
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
!
        INTEGER NC1,NC2,NC3
        PARAMETER (NC1=4,NC2=3,NC3=5)
        INTEGER NYRSS
        PARAMETER (NYRSS=NC1*NC2)
!
        LOGICAL IFU_AVAILABLE,IFU_CANSHIFT
        INTEGER JA,JB
        LOGICAL LIN
        REAL XIFU,YIFU,SIGIFU,XN,YN,XCUR,YCUR
        REAL XVIFU1,XVIFU2,YVIFU1,YVIFU2
        COMMON/BLKIFUVP/XVIFU1,XVIFU2,YVIFU1,YVIFU2
        LOGICAL CUT_CANSHIFT
        REAL, ALLOCATABLE :: XPC(:),YPC(:)
        INTEGER NX1,NX2,NY1,NY2
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        COMMON/BLKXYLIMPLOT/NX1,NX2,NY1,NY2
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTMARK,LCUTMARKDRAWN
        COMMON/BLKCUTMARK/LCUTMARK,LCUTMARKDRAWN
        LOGICAL LMANLIM
        INTEGER IMANAXIS
        REAL XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        COMMON/BLKMANLIM/LMANLIM,IMANAXIS,XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        REAL XMIN,XMAX,YMIN,YMAX
        COMMON/BLKPLIMITS/XMIN,XMAX,YMIN,YMAX
        INTEGER NLAST,N1LAST,N2LAST
        COMMON/BLKPNLAST/NLAST,N1LAST,N2LAST
        INTEGER ICI,ILS
        INTEGER PGOPEN
!
        INTEGER I,J,K,ID
        REAL CUBE(NC1,NC2,NC3)
        REAL FIFU(NC1,NC2),FEXP(NC1,NC2)
        REAL FIFU2(NC1,2),FEXP2(NC1,2)
        REAL XP(NC3),YP(NC3),EP(NC3)
! global variables (COMMONs)
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCBUFF
        REAL BG,FG
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKBGFG/BG,FG
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
!------------------------------------------------------------------------------
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Arrays_XYPB
        ALLOCATE(XPC(NXYMAX*NOVERSAMPMAX),YPC(NXYMAX*NOVERSAMPMAX))
        LCUTSHOWN=.FALSE.
        NAXIS=0
        CALL SLICES_CLEAR(0)
        LIFU=.FALSE.
        LIFUSHOWN=.FALSE.
        DO K=1,NC3
          DO I=1,NC2
            DO J=1,NC1
              CUBE(J,I,K)=100.0*REAL(I)+REAL(J)+1000.0*REAL(K)
            END DO
          END DO
        END DO
! #1: option -2, N=1
        DO K=1,NC3
          DO I=1,NC2
            DO J=1,NC1
              IMAGEN(K,(J-1)*NC2+I,1)=CUBE(J,I,K)
            END DO
          END DO
        END DO
        CALL SET_RSS(1,NC3,NYRSS,NC2,(/NC1,NC2,NC3/),1,-2,0)
! #2: option -3, N=2, cube made of the first two rows of CUBE
        DO K=1,NC3
          DO J=1,NC1
            IMAGEN(K,J,2)=CUBE(J,1,K)+CUBE(J,2,K)
          END DO
        END DO
        CALL SET_RSS(2,NC3,NC1,NC1,(/NC1,2,NC3/),2,-3,0)
! #3: #1 rotated by 180 degrees
        DO I=1,NYRSS
          DO K=1,NC3
            IMAGEN(K,I,3)=IMAGEN(NC3-K+1,NYRSS-I+1,1)
          END DO
        END DO
        CALL SET_RSS(3,NC3,NYRSS,NC2,(/NC1,NC2,NC3/),1,-2,180)
! #4: #1 rotated by 90 degrees (the dimensions are swapped)
        CALL SET_RSS(4,NYRSS,NC3,NC2,(/NC1,NC2,NC3/),1,-2,90)
        ISLICEAXIS(4)=1
! #5: image without slices
        NAXIS(:,5)=(/NC3,NYRSS/)
!------------------------------------------------------------------------------
        CALL CHECK_TRUE('IFU_AVAILABLE #1 (option -2)',IFU_AVAILABLE(1))
        CALL CHECK_TRUE('IFU_AVAILABLE #2 (option -3)',IFU_AVAILABLE(2))
        CALL CHECK_TRUE('IFU_AVAILABLE #3 (IROTATE=180)',IFU_AVAILABLE(3))
        CALL CHECK_TRUE('IFU_AVAILABLE #4 (IROTATE=90): no', &
         .NOT.IFU_AVAILABLE(4))
        CALL CHECK_TRUE('IFU_AVAILABLE #5 (no RSS): no',.NOT.IFU_AVAILABLE(5))
        CALL CHECK_TRUE('IFU_AVAILABLE buffer 0: no',.NOT.IFU_AVAILABLE(0))
! the cube cannot be rebuilt (e.g. shifted image): not available
        NCUBE(:,6)=0
        NSLICEPIX(6)=NC2
        NAXIS(:,6)=(/NC3,NYRSS/)
        CALL CHECK_TRUE('IFU_AVAILABLE (cube not rebuildable): no', &
         .NOT.IFU_AVAILABLE(6))
!------------------------------------------------------------------------------
! #1, columns 2 to 4: mean of CUBE over K=2,3,4
        CALL IFUIMAGE(1,2,4,NC1,NC2,FIFU)
        DO I=1,NC2
          DO J=1,NC1
            FEXP(J,I)=SUM(CUBE(J,I,2:4))/3.0
          END DO
        END DO
        CALL CHECK_TRUE('IFUIMAGE option -2, columns 2-4', &
         ALL(ABS(FIFU-FEXP).LE.1.E-4))
! columns given in reverse order, single column
        CALL IFUIMAGE(1,4,2,NC1,NC2,FIFU)
        CALL CHECK_TRUE('IFUIMAGE option -2, columns 4-2', &
         ALL(ABS(FIFU-FEXP).LE.1.E-4))
        CALL IFUIMAGE(1,5,5,NC1,NC2,FIFU)
        CALL CHECK_TRUE('IFUIMAGE option -2, column 5', &
         ALL(FIFU.EQ.CUBE(:,:,5)))
! #2: both rows of each column J get the mean of the RSS value (not
! divided by N=2)
        CALL IFUIMAGE(2,1,NC3,NC1,2,FIFU2)
        DO J=1,NC1
          FEXP2(J,:)=SUM(CUBE(J,1,:)+CUBE(J,2,:))/REAL(NC3)
        END DO
        CALL CHECK_TRUE('IFUIMAGE option -3, oversampling 2', &
         ALL(ABS(FIFU2-FEXP2).LE.1.E-4))
! #3: columns 4 and 5 of the rotated image are K=2 and K=1
        CALL IFUIMAGE(3,4,5,NC1,NC2,FIFU)
        DO I=1,NC2
          DO J=1,NC1
            FEXP(J,I)=SUM(CUBE(J,I,1:2))/2.0
          END DO
        END DO
        CALL CHECK_TRUE('IFUIMAGE IROTATE=180, columns 4-5', &
         ALL(ABS(FIFU-FEXP).LE.1.E-4))
!------------------------------------------------------------------------------
! SHIFTIFU: shift by the width of the range, stopping at the edges of an
! image with 10 columns
        JA=5
        JB=5
        CALL SHIFTIFU(1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU single column, right',(JA.EQ.6).AND.(JB.EQ.6))
        CALL SHIFTIFU(-1,10,JA,JB)
        CALL SHIFTIFU(-1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU single column, left',(JA.EQ.4).AND.(JB.EQ.4))
        JA=3
        JB=6
        CALL SHIFTIFU(1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU 4 columns, right',(JA.EQ.7).AND.(JB.EQ.10))
        JA=3
        JB=6
        CALL SHIFTIFU(-1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU 4 columns, left (stops at the edge)', &
         (JA.EQ.1).AND.(JB.EQ.4))
        CALL SHIFTIFU(-1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU at the left edge: unchanged', &
         (JA.EQ.1).AND.(JB.EQ.4))
        JA=8
        JB=5
        CALL SHIFTIFU(1,10,JA,JB)
        CALL CHECK_TRUE('SHIFTIFU reversed range, right (stops at the edge)', &
         (JA.EQ.7).AND.(JB.EQ.10))
! IFU_CANSHIFT for buffer #1 (5 columns)
        NCBUFF=1
        IFUBUFF=1
        LIFUSHOWN=.FALSE.
        IFUJ1=2
        IFUJ2=3
        CALL CHECK_TRUE('IFU_CANSHIFT: no IFU image displayed', &
         (.NOT.IFU_CANSHIFT(-1)).AND.(.NOT.IFU_CANSHIFT(1)))
        LIFUSHOWN=.TRUE.
        CALL CHECK_TRUE('IFU_CANSHIFT: columns 2-3, both directions', &
         IFU_CANSHIFT(-1).AND.IFU_CANSHIFT(1))
        IFUJ1=1
        IFUJ2=2
        CALL CHECK_TRUE('IFU_CANSHIFT: columns 1-2, only right', &
         (.NOT.IFU_CANSHIFT(-1)).AND.IFU_CANSHIFT(1))
        IFUJ1=5
        IFUJ2=4
        CALL CHECK_TRUE('IFU_CANSHIFT: columns 4-5, only left', &
         IFU_CANSHIFT(-1).AND.(.NOT.IFU_CANSHIFT(1)))
        IFUJ1=1
        IFUJ2=NC3
        CALL CHECK_TRUE('IFU_CANSHIFT: whole image, none', &
         (.NOT.IFU_CANSHIFT(-1)).AND.(.NOT.IFU_CANSHIFT(1)))
        IFUJ1=2
        IFUJ2=3
        NCBUFF=2
        CALL CHECK_TRUE('IFU_CANSHIFT: IFU image of another buffer, none', &
         (.NOT.IFU_CANSHIFT(-1)).AND.(.NOT.IFU_CANSHIFT(1)))
        LIFUSHOWN=.FALSE.
!------------------------------------------------------------------------------
! PLOTIFU and IFU_HIDE (through SUBPLOT) without graphic display
        ID=PGOPEN('/NULL')
        CALL CHECK_TRUE('PGOPEN /NULL',ID.GT.0)
        BG=1000.0
        FG=6000.0
        CALL PLOTIFU(1,2,4)
        CALL CHECK_TRUE('PLOTIFU: LIFUSHOWN',LIFUSHOWN)
        CALL CHECK_INT('PLOTIFU: IFUBUFF',IFUBUFF,1)
        CALL CHECK_INT('PLOTIFU: IFUJ1',IFUJ1,2)
        CALL CHECK_INT('PLOTIFU: IFUJ2',IFUJ2,4)
! IFUCURSOR: the current viewport and window are those of a main image
! (5 x 12 pixels on the right of the window); the cursor is placed at the
! centre of the IFU pixel (2,3), whose NDC position is computed from the
! viewport stored by PLOTIFU, and converted into world coordinates
        CALL PGSVP(0.44,0.965,0.05,0.707)
        CALL PGSWIN(0.5,5.5,0.5,12.5)
        XN=XVIFU1+(2.0-0.5)/REAL(NC1)*(XVIFU2-XVIFU1)
        YN=YVIFU1+(3.0-0.5)/REAL(NC2)*(YVIFU2-YVIFU1)
        XCUR=0.5+(XN-0.44)/(0.965-0.44)*5.0
        YCUR=0.5+(YN-0.05)/(0.707-0.05)*12.0
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU)
        CALL CHECK_TRUE('IFUCURSOR: on the IFU image',LIN)
        CALL CHECK_REAL('IFUCURSOR: X',XIFU,2.0,0.0,1.E-3)
        CALL CHECK_REAL('IFUCURSOR: Y',YIFU,3.0,0.0,1.E-3)
        CALL CHECK_REAL('IFUCURSOR: signal (mean of columns 2-4)',SIGIFU, &
         SUM(CUBE(2,3,2:4))/3.0,1.E-6,0.0)
! a click on the main image (centre of its viewport) is not on the IFU
        CALL IFUCURSOR(3.0,6.5,LIN,XIFU,YIFU,SIGIFU)
        CALL CHECK_TRUE('IFUCURSOR: on the main image, not on the IFU', &
         .NOT.LIN)
! no IFU image displayed
        LIFUSHOWN=.FALSE.
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU)
        CALL CHECK_TRUE('IFUCURSOR: no IFU image displayed',.NOT.LIN)
        LIFUSHOWN=.TRUE.
! REPLOTIFU redraws the same IFU image (the stored values do not change)
        NCBUFF=1
        CALL REPLOTIFU
        CALL CHECK_TRUE('REPLOTIFU: LIFUSHOWN',LIFUSHOWN)
        CALL CHECK_INT('REPLOTIFU: IFUJ1',IFUJ1,2)
! a 1D plot replaces the IFU image
        DO K=1,NC3
          XP(K)=REAL(K)
          YP(K)=REAL(K)**2
        END DO
        EP=0.0
        CALL SUBPLOT(NC3,1,NC3,XP,YP,EP,EP,.TRUE.,.TRUE.,.FALSE.,.FALSE., &
         'x','y','test',1,201,1.0)
        CALL CHECK_TRUE('SUBPLOT: IFU image no longer displayed', &
         .NOT.LIFUSHOWN)
!------------------------------------------------------------------------------
! PCUTPLOT: cut along X of buffer #1 (5 x 12 pixels), mean of rows 4 to 6
        NCBUFF=1
        NX1=1
        NX2=NC3
        NY1=1
        NY2=NYRSS
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT X: cut displayed',LCUTSHOWN)
        CALL CHECK_INT('PCUTPLOT X: axis',ICUTAXIS,1)
        CALL CHECK_INT('PCUTPLOT X: buffer',ICUTBUFF,1)
        CALL CHECK_TRUE('PCUTPLOT X: rows 4-6',(ICUT1.EQ.4).AND.(ICUT2.EQ.6))
        CALL CHECK_TRUE('PCUTPLOT X: values (mean of rows 4-6)', &
         ALL(ABS(YPC(1:NC3)-SUM(IMAGEN(1:NC3,4:6,1),DIM=2)/3.0).LE. &
         1.E-6*ABS(YPC(1:NC3))))
        CALL CHECK_TRUE('CUT_CANSHIFT X rows 4-6: down and up', &
         CUT_CANSHIFT(-1).AND.CUT_CANSHIFT(1))
        ICUT1=1
        ICUT2=3
        CALL CHECK_TRUE('CUT_CANSHIFT X rows 1-3: only up', &
         (.NOT.CUT_CANSHIFT(-1)).AND.CUT_CANSHIFT(1))
        NCBUFF=2
        CALL CHECK_TRUE('CUT_CANSHIFT: cut of another buffer, none', &
         (.NOT.CUT_CANSHIFT(-1)).AND.(.NOT.CUT_CANSHIFT(1)))
        NCBUFF=1
! cut along Y: last column, and all the columns
        CALL PCUTPLOT('Y',NC3,NC3,XPC,YPC)
        CALL CHECK_INT('PCUTPLOT Y: axis',ICUTAXIS,2)
        CALL CHECK_TRUE('PCUTPLOT Y: values (column 5)', &
         ALL(YPC(1:NYRSS).EQ.IMAGEN(NC3,1:NYRSS,1)))
        CALL CHECK_TRUE('CUT_CANSHIFT Y column 5: only left', &
         CUT_CANSHIFT(-1).AND.(.NOT.CUT_CANSHIFT(1)))
        CALL PCUTPLOT('Y',1,NC3,XPC,YPC)
        CALL CHECK_TRUE('CUT_CANSHIFT Y all the columns: none', &
         (.NOT.CUT_CANSHIFT(-1)).AND.(.NOT.CUT_CANSHIFT(1)))
! the IFU image and any other plot replace the cut
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL PLOTIFU(1,2,4)
        CALL CHECK_TRUE('PLOTIFU: cut no longer displayed',.NOT.LCUTSHOWN)
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL SUBPLOT(NC3,1,NC3,XP,YP,EP,EP,.TRUE.,.TRUE.,.FALSE.,.FALSE., &
         'x','y','test',1,201,1.0)
        CALL CHECK_TRUE('SUBPLOT: cut no longer displayed',.NOT.LCUTSHOWN)
        CALL CHECK_TRUE('CUT_CANSHIFT: no cut displayed, none', &
         (.NOT.CUT_CANSHIFT(-1)).AND.(.NOT.CUT_CANSHIFT(1)))
!------------------------------------------------------------------------------
! PLOTCUTMARK: lines at the edges of the range (J1-0.5, J2+0.5), drawn
! only when enabled, for the current buffer and within the displayed
! region; LCUTMARKDRAWN tells whether a line has been drawn
        CALL PGSVP(0.44,0.965,0.05,0.707)
        CALL PGSWIN(0.5,5.5,0.5,12.5)
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL PGSCI(1)
        CALL PGSLS(2)
        LCUTMARK=.FALSE.
        LCUTMARKDRAWN=.TRUE.
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: not enabled, not drawn', &
         .NOT.LCUTMARKDRAWN)
        LCUTMARK=.TRUE.
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: X cut rows 4-6, drawn',LCUTMARKDRAWN)
        CALL PGQCI(ICI)
        CALL PGQLS(ILS)
        CALL CHECK_TRUE('PLOTCUTMARK: colour and line style restored', &
         (ICI.EQ.1).AND.(ILS.EQ.2))
        NCBUFF=2
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: cut of another buffer, not drawn', &
         .NOT.LCUTMARKDRAWN)
        NCBUFF=1
! rows 4-6 (edges 3.5 and 6.5) outside the displayed rows 8-12
        NY1=8
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: rows 4-6 outside rows 8-12', &
         .NOT.LCUTMARKDRAWN)
! the upper edge (6.5) is the lower edge of the displayed rows 7-12
        NY1=7
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: rows 4-6, edge of rows 7-12', &
         LCUTMARKDRAWN)
        NY1=1
! columns of a cut along Y (edges 1.5 and 3.5) and displayed column 5
        CALL PCUTPLOT('Y',2,3,XPC,YPC)
        NX1=5
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: Y cut columns 2-3 outside column 5', &
         .NOT.LCUTMARKDRAWN)
        NX1=1
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: Y cut columns 2-3, drawn', &
         LCUTMARKDRAWN)
! columns 2-4 of the IFU image (upper edge 4.5) and displayed column 5
        CALL PLOTIFU(1,2,4)
        NX1=5
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: IFU columns 2-4, edge of column 5', &
         LCUTMARKDRAWN)
        NX1=1
        NCBUFF=2
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: IFU image of another buffer', &
         .NOT.LCUTMARKDRAWN)
        NCBUFF=1
! nothing displayed in the upper-left plot area
        CALL SUBPLOT(NC3,1,NC3,XP,YP,EP,EP,.TRUE.,.TRUE.,.FALSE.,.FALSE., &
         'x','y','test',1,201,1.0)
        CALL PLOTCUTMARK
        CALL CHECK_TRUE('PLOTCUTMARK: no cut nor IFU image displayed', &
         .NOT.LCUTMARKDRAWN)
!------------------------------------------------------------------------------
! PCUTPLOT with manual limits (button 44): cut along X of buffer #1 with
! the displayed region limited to columns 2-4
        LMANLIM=.FALSE.
        NX1=2
        NX2=4
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT auto: X limits around columns 2-4', &
         (XMIN.GT.1.5).AND.(XMAX.LT.4.5))
        CALL CHECK_TRUE('PCUTPLOT auto: drawn columns 2-4', &
         (N1LAST.EQ.2).AND.(N2LAST.EQ.4))
        LMANLIM=.TRUE.
        IMANAXIS=1
        XMINMAN=-3.0
        XMAXMAN=20.0
        YMINMAN=-100.0
        YMAXMAN=9000.0
        CALL PCUTPLOT('X',7,7,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT manual X: limits kept', &
         (XMIN.EQ.-3.0).AND.(XMAX.EQ.20.0).AND.(YMIN.EQ.-100.0).AND. &
         (YMAX.EQ.9000.0))
        CALL CHECK_TRUE('PCUTPLOT manual X: whole cut drawn', &
         (N1LAST.EQ.1).AND.(N2LAST.EQ.NC3))
        CALL CHECK_TRUE('PCUTPLOT manual X: still manual',LMANLIM)
! a cut along the other axis switches the manual limits off
        CALL PCUTPLOT('Y',2,2,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT Y after manual X: automatic', &
         .NOT.LMANLIM)
        CALL CHECK_TRUE('PCUTPLOT Y after manual X: automatic limits', &
         (XMIN.GT.0.0).AND.(XMAX.LT.13.0).AND.(YMAX.LT.9000.0))
        NX1=1
        NX2=NC3
        CALL PGCLOS
!
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Arrays_XYPB
        DEALLOCATE(XPC,YPC)
        CALL TEST_SUMMARY()
!
        CONTAINS
!------------------------------------------------------------------------------
! SUBROUTINE SET_RSS(NB,NX,NY,NPIX,NC,NOVER,IOPT,IROT)
!
! Set the dimensions (NX x NY), the slice information (NPIX pixels per
! slice along Y, boundary at 0.5) and the geometry of the original cube
! (NC, NOVER, IOPT, IROT) of buffer NB.
!------------------------------------------------------------------------------
        SUBROUTINE SET_RSS(NB,NX,NY,NPIX,NC,NOVER,IOPT,IROT)
        INTEGER NB,NX,NY,NPIX,NC(3),NOVER,IOPT,IROT
!
        NAXIS(1,NB)=NX
        NAXIS(2,NB)=NY
        NSLICEPIX(NB)=NPIX
        ISLICEAXIS(NB)=2
        SLICE0(NB)=0.5
        NCUBE(:,NB)=NC
        NOVERCUBE(NB)=NOVER
        IOPTCUBE(NB)=IOPT
        IROTCUBE(NB)=IROT
        END SUBROUTINE SET_RSS
        END PROGRAM TEST_IFU
