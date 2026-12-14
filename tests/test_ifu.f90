!------------------------------------------------------------------------------
! Unit tests for the IFU reconstruction of RSS images: IFU_AVAILABLE,
! IFUIMAGE (also for RSS images with slice IDs, COMMON BLKSLCID, and
! RSS_SLICE), the storage of the displayed IFU image in a buffer
! (IFU_TOBUFF, with the errors computed by YCUTERR; for MEGARA, with the
! hexagons resampled onto square pixels by MEGARA_GRID, MEGARA_RASTER and
! HEXOVERLAP), PLOTIFU (with the PGPLOT /NULL device), IFU_HIDE (through
! SUBPLOT), the shift of the columns of the IFU image (SHIFTIFU and
! IFU_CANSHIFT, buttons 57 and 58), the conversion of a cursor
! position into IFU coordinates (IFUCURSOR), and the 1D cuts drawn by
! PCUTPLOT, whose range can also be shifted (CUT_CANSHIFT), and the
! marker of the shifted range on the main image (PLOTCUTMARK), and the
! manual limits of the cuts (button 44, COMMON BLKMANLIM) in PCUTPLOT,
! and the IFU reconstruction of MEGARA LCB RSS images (COMMON BLKMEGARA:
! IFU_AVAILABLE, propagation by SLICES_COPY/CLEAR/SHIFT/FLIP, PLOTIFU with
! MEGARA_PLOT, IFUCURSOR), and the update of the IFU image or 1D cut
! after a change of buffer (CUT_NEWBUFF), and the wavelength scale of the
! cuts along X of wavelength calibrated buffers (pwvscale.inc, SUBPLOT),
! and the truncation on the left of the title of the image (TRUNCLEFT_PG).
!
! Test cube: CUBE(J,I,K) = 100*I + J + 1000*K, with NC1 x NC2 x NC3 =
! 4 x 3 x 5. RSS images are built in the buffers as SLEEFITS does:
!   #1: option -2, N=1, IROTATE=0: RSS(K,(J-1)*NC2+I) = CUBE(J,I,K)
!   #2: option -3, N=2, cube 4 x 2 x 5 (first two rows of CUBE), a single
!       slice: RSS(K,J) = CUBE(J,1,K) + CUBE(J,2,K)
!   #3: #1 with IROTATE=180 (both axes reversed)
!   #4: #1 with IROTATE=90 (IFU not available)
!   #5: no RSS image
!   #12: as #1, with the slices stacked in the order of their slice IDs
!       (FRIDA RSS image read as a 2D image): RSS slice NN holds the IFU
!       slice IDS12(NN), RSS(K,(NN-1)*NC2+I) = CUBE(IDS12(NN),I,K)
!   #6: MEGARA LCB RSS image, NC3 x 623, value 10*K + I (column K, row or
!       fibre I); fibres on a hexagonal grid (MEGARA_POS, distance 1
!       between adjacent fibres), sky fibres 610-616 placed on fibre 620,
!       fibre 600 invalid
! The IFU image for the columns K1 to K2 is the mean over K of the RSS
! values of the corresponding row.
!------------------------------------------------------------------------------
        PROGRAM TEST_IFU
        USE TEST_UTILS
        USE Dynamic_Array_IMAGEN
        USE Dynamic_Array_LNULL
        USE Dynamic_Arrays_XYPB
        IMPLICIT NONE
        INCLUDE 'interface_imagen.inc'
        INCLUDE 'interface_lnull.inc'
        INCLUDE 'interface_xypb.inc'
        INCLUDE 'dimensions.inc'
        INCLUDE 'largest.inc'
        INCLUDE 'megara.inc'
        INCLUDE 'frida.inc'
        INCLUDE 'pwvscale.inc'
!
        INTEGER NC1,NC2,NC3
        PARAMETER (NC1=4,NC2=3,NC3=5)
        INTEGER NYRSS
        PARAMETER (NYRSS=NC1*NC2)
!
        LOGICAL IFU_AVAILABLE,IFU_CANSHIFT
        INTEGER RSS_SLICE
        INTEGER IDS12(NC1)
        LOGICAL LOKBUF
        REAL SYE(NYMAX)
        REAL HEXOVERLAP
        INTEGER NXG,NYG,JP,IP,NOK
        REAL X0G,Y0G,PIXS,AHEX,SUMA
        REAL SYM(NYMAX)
        REAL, ALLOCATABLE :: FMEG(:,:),FMEGE(:,:)
        CHARACTER*255 INFILE(NMAXBUFF)
        INTEGER NFRAMES(NMAXBUFF)
        COMMON/BLKINFILE/INFILE
        COMMON/BLKNFRAMES/NFRAMES
        DATA IDS12/3,1,4,2/
        INTEGER JA,JB
        LOGICAL LIN,LDONE
        REAL XIFU,YIFU,SIGIFU,XN,YN,XCUR,YCUR
        REAL XVIFU1,XVIFU2,YVIFU1,YVIFU2
        COMMON/BLKIFUVP/XVIFU1,XVIFU2,YVIFU1,YVIFU2
        REAL XWIFU1,XWIFU2,YWIFU1,YWIFU2
        COMMON/BLKIFUWIN/XWIFU1,XWIFU2,YWIFU1,YWIFU2
        INTEGER IFIB
        REAL XF,YF,RHEX
        REAL XD1,XD2,YD1,YD2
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
        REAL CRPIX1(NMAXBUFF),CRVAL1(NMAXBUFF),CDELT1(NMAXBUFF)
        LOGICAL LWAVECAL(NMAXBUFF)
        CHARACTER*255 CLONG
        CHARACTER*258 CTR
        INTEGER LTR,LLONG
        REAL XLTR,YLTR
        COMMON/BLKWAVECAL1/CRPIX1,CRVAL1,CDELT1
        COMMON/BLKWAVECAL2/LWAVECAL
!------------------------------------------------------------------------------
        CALL Initialize_Dynamic_Array_IMAGEN
        CALL Initialize_Dynamic_Array_LNULL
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
! #12: RSS image with slice IDs (the other IDs are not used by the image)
        DO K=1,NC3
          DO I=1,NC2
            DO J=1,NC1
              IMAGEN(K,(J-1)*NC2+I,12)=CUBE(IDS12(J),I,K)
            END DO
          END DO
        END DO
        CALL SET_RSS(12,NC3,NYRSS,NC2,(/NC1,NC2,NC3/),1,-2,0)
        LSLCID(12)=.TRUE.
        DO K=1,NSLCIDFRIDA
          ISLCID(K,12)=K
        END DO
        ISLCID(1:NC1,12)=IDS12
        CALL CHECK_INT('RSS_SLICE #12: IFU slice 1',RSS_SLICE(12,1),2)
        CALL CHECK_INT('RSS_SLICE #12: IFU slice 3',RSS_SLICE(12,3),1)
        CALL CHECK_INT('RSS_SLICE #1: no slice IDs',RSS_SLICE(1,3),3)
        CALL CHECK_TRUE('IFU_AVAILABLE #12 (slice IDs)',IFU_AVAILABLE(12))
! the IFU image is in IFU order, as for #1
        CALL IFUIMAGE(12,2,4,NC1,NC2,FIFU)
        DO I=1,NC2
          DO J=1,NC1
            FEXP(J,I)=SUM(CUBE(J,I,2:4))/3.0
          END DO
        END DO
        CALL CHECK_TRUE('IFUIMAGE with slice IDs, columns 2-4', &
         ALL(ABS(FIFU-FEXP).LE.1.E-4))
! propagation of the slice IDs
        CALL SLICES_COPY(12,7)
        CALL CHECK_TRUE('slice IDs: SLICES_COPY',LSLCID(7).AND. &
         ALL(ISLCID(:,7).EQ.ISLCID(:,12)))
        CALL SLICES_CLEAR(7)
        CALL CHECK_TRUE('slice IDs: SLICES_CLEAR',.NOT.LSLCID(7))
        CALL CHECK_TRUE('slice IDs: buffer #12 unchanged',LSLCID(12))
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
        CALL CHECK_TRUE('PLOTIFU: window of the IFU image', &
         (XWIFU1.EQ.0.5).AND.(XWIFU2.EQ.REAL(NC1)+0.5).AND. &
         (YWIFU1.EQ.0.5).AND.(YWIFU2.EQ.REAL(NC2)+0.5))
        CALL PGQVSZ(3,XD1,XD2,YD1,YD2)
        CALL CHECK_REAL('PLOTIFU: same pixels per unit in X and Y', &
         (XVIFU2-XVIFU1)*(XD2-XD1)/(XWIFU2-XWIFU1), &
         (YVIFU2-YVIFU1)*(YD2-YD1)/(YWIFU2-YWIFU1),1.E-4,0.0)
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
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('IFUCURSOR: on the IFU image',LIN)
        CALL CHECK_REAL('IFUCURSOR: X',XIFU,2.0,0.0,1.E-3)
        CALL CHECK_REAL('IFUCURSOR: Y',YIFU,3.0,0.0,1.E-3)
        CALL CHECK_REAL('IFUCURSOR: signal (mean of columns 2-4)',SIGIFU, &
         SUM(CUBE(2,3,2:4))/3.0,1.E-6,0.0)
        CALL CHECK_INT('IFUCURSOR: no fibre for a cube',IFIB,0)
! a click on the main image (centre of its viewport) is not on the IFU
        CALL IFUCURSOR(3.0,6.5,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('IFUCURSOR: on the main image, not on the IFU', &
         .NOT.LIN)
! no IFU image displayed
        LIFUSHOWN=.FALSE.
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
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
! wavelength scale of the cuts (pwvscale.inc): only for cuts along X of a
! wavelength calibrated buffer, with its calibration; the request is
! cleared by SUBPLOT, and any other plot has no scale
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT X, no calibration: no wavelength scale', &
         .NOT.LPWVSHOWN)
        LWAVECAL(1)=.TRUE.
        CRPIX1(1)=2.0
        CRVAL1(1)=6000.0
        CDELT1(1)=0.5
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT X, calibrated: wavelength scale',LPWVSHOWN)
        CALL CHECK_TRUE('PCUTPLOT X, calibrated: calibration stored', &
         (CRPIXPWV.EQ.2.0).AND.(CRVALPWV.EQ.6000.0).AND.(CDELTPWV.EQ.0.5))
        CALL CHECK_TRUE('PCUTPLOT X: request cleared',.NOT.LPWVREQ)
        CALL PCUTPLOT('Y',1,NC3,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT Y, calibrated: no wavelength scale', &
         .NOT.LPWVSHOWN)
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL SUBPLOT(NC3,1,NC3,XP,YP,EP,EP,.TRUE.,.TRUE.,.FALSE.,.FALSE., &
         'x','y','test',1,201,1.0)
        CALL CHECK_TRUE('SUBPLOT without request: no wavelength scale', &
         .NOT.LPWVSHOWN)
        CDELT1(1)=0.0
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        CALL CHECK_TRUE('PCUTPLOT X, CDELT1=0: no wavelength scale', &
         .NOT.LPWVSHOWN)
        LWAVECAL(1)=.FALSE.
        CRPIX1(1)=0.0
        CRVAL1(1)=0.0
! TRUNCLEFT_PG: a text that does not fit in a fraction of the width of the
! viewport keeps its end, preceded by '...', and is as long as possible
        CALL PGSVP(0.44,0.965,0.05,0.707)
        CALL PGSCH(0.8)
        CALL TRUNCLEFT_PG('short.fits',0.96,CTR,LTR)
        CALL CHECK_STR('TRUNCLEFT_PG: short text unchanged',CTR(1:LTR), &
         'short.fits')
        CALL TRUNCLEFT_PG(' ',0.96,CTR,LTR)
        CALL CHECK_INT('TRUNCLEFT_PG: empty text',LTR,0)
        CLONG='/a/very/long/path/with/many/directories/that/does/not/'// &
         'fit/in/the/width/of/the/image/at/all/reduced_rss_object.fits'
        LLONG=LEN_TRIM(CLONG)
        CALL PGLEN(5,CLONG(1:LLONG),XLTR,YLTR)
        CALL CHECK_TRUE('TRUNCLEFT_PG: long text wider than the limit', &
         XLTR.GT.0.5)
        CALL TRUNCLEFT_PG(CLONG,0.5,CTR,LTR)
        CALL CHECK_STR('TRUNCLEFT_PG: truncated text starts with ...', &
         CTR(1:3),'...')
        CALL CHECK_STR('TRUNCLEFT_PG: end of the text kept', &
         CTR(4:LTR),CLONG(LLONG-LTR+4:LLONG))
        CALL PGLEN(5,CTR(1:LTR),XLTR,YLTR)
        CALL CHECK_TRUE('TRUNCLEFT_PG: truncated text fits',XLTR.LE.0.5)
        CALL PGLEN(5,'...'//CLONG(LLONG-LTR+3:LLONG),XLTR,YLTR)
        CALL CHECK_TRUE('TRUNCLEFT_PG: one more character does not fit', &
         XLTR.GT.0.5)
        CALL TRUNCLEFT_PG(CLONG,1.E-4,CTR,LTR)
        CALL CHECK_STR('TRUNCLEFT_PG: nothing fits, only ...',CTR(1:LTR), &
         '...')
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
!------------------------------------------------------------------------------
! MEGARA LCB RSS image in buffer #6
        NAXIS(:,6)=(/NC3,NFIBMEGARA/)
        DO I=1,NFIBMEGARA
          DO K=1,NC3
            IMAGEN(K,I,6)=10.0*REAL(K)+REAL(I)
          END DO
          CALL MEGARA_POS(I,XFIB(I,6),YFIB(I,6))
          IFIBFLAG(I,6)=1
        END DO
        IFIBFLAG(610:616,6)=0
        IFIBFLAG(600,6)=2
        HEXSIZE(6)=1.0
        CFIBUNIT(6)='arcsec'
        CALL CHECK_TRUE('MEGARA: IFU not available before LMEGARA', &
         .NOT.IFU_AVAILABLE(6))
        LMEGARA(6)=.TRUE.
        CALL CHECK_TRUE('MEGARA: IFU_AVAILABLE',IFU_AVAILABLE(6))
        NAXIS(2,6)=NFIBMEGARA-1
        CALL CHECK_TRUE('MEGARA: not available with 622 rows', &
         .NOT.IFU_AVAILABLE(6))
        NAXIS(2,6)=NFIBMEGARA
! propagation of the fibre information to buffer #7
        CALL SLICES_COPY(6,7)
        CALL CHECK_TRUE('MEGARA: SLICES_COPY',LMEGARA(7).AND. &
         (HEXSIZE(7).EQ.1.0).AND.ALL(XFIB(:,7).EQ.XFIB(:,6)).AND. &
         (CFIBUNIT(7).EQ.'arcsec').AND. &
         ALL(IFIBFLAG(:,7).EQ.IFIBFLAG(:,6)))
        CALL SLICES_SHIFT(7,2.0,0.0)
        CALL CHECK_TRUE('MEGARA: kept after a shift along X',LMEGARA(7))
        CALL SLICES_SHIFT(7,0.0,1.0)
        CALL CHECK_TRUE('MEGARA: removed by a shift along Y', &
         .NOT.LMEGARA(7))
        CALL SLICES_COPY(6,7)
        CALL SLICES_FLIP(7,1,1,NC3)
        CALL CHECK_TRUE('MEGARA: kept after a flip along X',LMEGARA(7))
        CALL SLICES_FLIP(7,2,1,NFIBMEGARA)
        CALL CHECK_TRUE('MEGARA: removed by a flip along Y', &
         .NOT.LMEGARA(7))
        CALL SLICES_COPY(6,7)
        CALL SLICES_CLEAR(7)
        CALL CHECK_TRUE('MEGARA: removed by SLICES_CLEAR',.NOT.LMEGARA(7))
        CALL CHECK_TRUE('MEGARA: buffer #6 unchanged',LMEGARA(6))
! PLOTIFU: hexagons; the window contains the displayed fibres (sky fibres
! excluded) plus half a hexagon
        CALL PLOTIFU(6,2,4)
        CALL CHECK_TRUE('MEGARA PLOTIFU: LIFUSHOWN',LIFUSHOWN)
        CALL CHECK_INT('MEGARA PLOTIFU: IFUBUFF',IFUBUFF,6)
        RHEX=1.0/SQRT(3.0)
        CALL CHECK_REAL('MEGARA PLOTIFU: window X1',XWIFU1, &
         -RHEX-0.5,1.E-5,1.E-5)
        CALL CHECK_REAL('MEGARA PLOTIFU: window X2',XWIFU2, &
         MAXVAL(XFIB(:,6),MASK=(IFIBFLAG(:,6).NE.0))+RHEX+0.5,1.E-5,1.E-5)
        CALL CHECK_REAL('MEGARA PLOTIFU: window Y1',YWIFU1,-1.0,1.E-5,1.E-5)
        CALL CHECK_REAL('MEGARA PLOTIFU: window Y2',YWIFU2, &
         MAXVAL(YFIB(:,6),MASK=(IFIBFLAG(:,6).NE.0))+1.0,1.E-5,1.E-5)
! same scale in device pixels along X and Y (viewport stored in BLKIFUVP,
! converted into device coordinates with the size of the view surface)
        CALL PGQVSZ(3,XD1,XD2,YD1,YD2)
        CALL CHECK_REAL('MEGARA PLOTIFU: same pixels per unit in X and Y', &
         (XVIFU2-XVIFU1)*(XD2-XD1)/(XWIFU2-XWIFU1), &
         (YVIFU2-YVIFU1)*(YD2-YD1)/(YWIFU2-YWIFU1),1.E-4,0.0)
! IFUCURSOR (main image viewport and window as above)
        CALL PGSVP(0.44,0.965,0.05,0.707)
        CALL PGSWIN(0.5,5.5,0.5,12.5)
        CALL MEGARA_POS(45,XF,YF)
        CALL IFU2CUR(XF,YF,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: on fibre 45',LIN.AND.(IFIB.EQ.45))
        CALL CHECK_REAL('MEGARA IFUCURSOR: X',XIFU,XF,1.E-4,1.E-4)
        CALL CHECK_REAL('MEGARA IFUCURSOR: Y',YIFU,YF,1.E-4,1.E-4)
        CALL CHECK_REAL('MEGARA IFUCURSOR: signal (mean of columns 2-4)', &
         SIGIFU,30.0+45.0,1.E-6,0.0)
! near the right corner of fibre 45, still inside its hexagon
        CALL IFU2CUR(XF+0.9*RHEX,YF,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: near the corner of fibre 45', &
         LIN.AND.(IFIB.EQ.45))
! beyond the upper-right side of fibre 45: fibre 65 (next column, odd)
        CALL IFU2CUR(XF+0.45,YF+0.4,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: neighbour fibre 65', &
         LIN.AND.(IFIB.EQ.65))
! invalid fibre (drawn as an outline) and sky fibres (not drawn)
        CALL MEGARA_POS(600,XF,YF)
        CALL IFU2CUR(XF,YF,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: invalid fibre 600', &
         LIN.AND.(IFIB.EQ.600))
        CALL MEGARA_POS(620,XF,YF)
        CALL IFU2CUR(XF,YF,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: fibre 620, not the sky fibres', &
         LIN.AND.(IFIB.EQ.620))
! margin of the window, outside all the hexagons
        CALL IFU2CUR(XWIFU1+0.05,YWIFU1+0.05,XCUR,YCUR)
        CALL IFUCURSOR(XCUR,YCUR,LIN,XIFU,YIFU,SIGIFU,IFIB)
        CALL CHECK_TRUE('MEGARA IFUCURSOR: outside the hexagons',.NOT.LIN)
! shift of the columns (buttons 57 and 58)
        NCBUFF=6
        CALL CHECK_TRUE('MEGARA IFU_CANSHIFT: left and right', &
         IFU_CANSHIFT(-1).AND.IFU_CANSHIFT(1))
!------------------------------------------------------------------------------
! CUT_NEWBUFF: buffers with the properties of #1 (#8: twice its values),
! an RSS image of the same size read with IROTATE=180 (#9), an image of
! the same size without RSS information (#10: #1 plus 0.5), and a copy of
! the MEGARA buffer #6 (#11: plus 1)
        IMAGEN(1:NC3,1:NYRSS,8)=2.0*IMAGEN(1:NC3,1:NYRSS,1)
        CALL SET_RSS(8,NC3,NYRSS,NC2,(/NC1,NC2,NC3/),1,-2,0)
        CALL SET_RSS(9,NC3,NYRSS,NC2,(/NC1,NC2,NC3/),1,-2,180)
        IMAGEN(1:NC3,1:NYRSS,10)=IMAGEN(1:NC3,1:NYRSS,1)+0.5
        CALL SLICES_CLEAR(10)
        NAXIS(:,10)=(/NC3,NYRSS/)
        IMAGEN(1:NC3,1:NFIBMEGARA,11)=IMAGEN(1:NC3,1:NFIBMEGARA,6)+1.0
        NAXIS(:,11)=NAXIS(:,6)
        CALL SLICES_COPY(6,11)
! main image viewport and window, as for IFUCURSOR
        CALL PGSVP(0.44,0.965,0.05,0.707)
        CALL PGSWIN(0.5,5.5,0.5,12.5)
        NX1=1
        NX2=NC3
        NY1=1
        NY2=NYRSS
        LCUTMARK=.FALSE.
! IFU image of #1, columns 2-4
        CALL PLOTIFU(1,2,4)
        NCBUFF=8
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: same properties, redrawn',LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: new buffer, same columns', &
         LIFUSHOWN.AND.(IFUBUFF.EQ.8).AND.(IFUJ1.EQ.2).AND.(IFUJ2.EQ.4))
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: already the current buffer', &
         .NOT.LDONE)
        NCBUFF=9
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: other IROTATE, not redrawn', &
         (.NOT.LDONE).AND.(IFUBUFF.EQ.8))
        NCBUFF=10
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: no RSS, not redrawn', &
         (.NOT.LDONE).AND.(IFUBUFF.EQ.8))
        NCBUFF=6
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF IFU: other size, not redrawn', &
         (.NOT.LDONE).AND.(IFUBUFF.EQ.8))
! IFU image of the MEGARA buffer #6, then #11 (with the range marked)
        CALL PLOTIFU(6,2,4)
        NCBUFF=11
        LCUTMARK=.TRUE.
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF MEGARA: redrawn for #11', &
         LDONE.AND.(IFUBUFF.EQ.11).AND.(IFUJ1.EQ.2).AND.(IFUJ2.EQ.4))
        NCBUFF=8
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF MEGARA: not for a cube RSS', &
         (.NOT.LDONE).AND.(IFUBUFF.EQ.11))
! 1D cut along X of #1 (rows 4-6), then #10 (same size, no RSS needed),
! with the range marked
        NCBUFF=1
        CALL PCUTPLOT('X',4,6,XPC,YPC)
        NCBUFF=10
        LCUTMARK=.TRUE.
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF cut: redrawn for #10',LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF cut: same axis and rows', &
         LCUTSHOWN.AND.(ICUTBUFF.EQ.10).AND.(ICUTAXIS.EQ.1).AND. &
         (ICUT1.EQ.4).AND.(ICUT2.EQ.6))
        CALL CHECK_TRUE('CUT_NEWBUFF cut: values of #10', &
         ALL(ABS(YPB(1:NC3,10)-(SUM(IMAGEN(1:NC3,4:6,1),DIM=2)/3.0+0.5)) &
         .LE.1.E-6*ABS(YPB(1:NC3,10))))
        CALL CHECK_TRUE('CUT_NEWBUFF cut: range marked on the new image', &
         LCUTMARKDRAWN)
        NCBUFF=6
        CALL CUT_NEWBUFF(LDONE)
        CALL CHECK_TRUE('CUT_NEWBUFF cut: other size, not redrawn', &
         (.NOT.LDONE).AND.(ICUTBUFF.EQ.10))
        LCUTMARK=.FALSE.
        LIFUSHOWN=.FALSE.
        LCUTSHOWN=.FALSE.
        NX1=1
        NX2=NC3
!------------------------------------------------------------------------------
! YCUTERR: error of the mean of the columns 1 to 3 of buffer #7 with
! E(J,I)=J: SQRT(1+4+9)/3 in every row
        NAXIS(:,7)=(/NC3,NYRSS/)
        DO I=1,NYRSS
          DO K=1,NC3
            IMAGEN(K,I,7)=REAL(K)
          END DO
        END DO
        CALL YCUTERR(7,3,1,SYE)
        CALL CHECK_TRUE('YCUTERR columns 3-1', &
         ALL(ABS(SYE(1:NYRSS)-SQRT(14.0)/3.0).LE.1.E-6))
!------------------------------------------------------------------------------
! IFU_TOBUFF: IFU image of #1 (columns 2 to 4), whose error buffer err #1
! (#7) has constant errors 2: stored in #5, errors 2*SQRT(3)/3 in err #5
        IMAGEN(1:NC3,1:NYRSS,7)=2.0
        LIFUSHOWN=.TRUE.
        IFUBUFF=1
        IFUJ1=4
        IFUJ2=2
        INFILE(1)='cube.fits'
        NAXIS(:,5)=(/NC3,NYRSS/)
        NSLICEPIX(5)=NC2
        NFRAMES(5)=9
        CALL IFU_TOBUFF(5,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF #1 -> #5: done',LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF: dimensions of the cube', &
         (NAXIS(1,5).EQ.NC1).AND.(NAXIS(2,5).EQ.NC2))
        DO I=1,NC2
          DO J=1,NC1
            FEXP(J,I)=SUM(CUBE(J,I,2:4))/3.0
          END DO
        END DO
        CALL CHECK_TRUE('IFU_TOBUFF: values', &
         ALL(ABS(IMAGEN(1:NC1,1:NC2,5)-FEXP).LE.1.E-4))
        CALL CHECK_TRUE('IFU_TOBUFF: no null pixels', &
         .NOT.ANY(LNULL(1:NC1,1:NC2,5)))
        CALL CHECK_INT('IFU_TOBUFF: no slices',NSLICEPIX(5),0)
        CALL CHECK_INT('IFU_TOBUFF: single frame',NFRAMES(5),1)
        CALL CHECK_STR('IFU_TOBUFF: file name',INFILE(5), &
         'IFU X=[2,4] of #1: cube.fits')
        CALL CHECK_TRUE('IFU_TOBUFF: error buffer dimensions', &
         (NAXIS(1,11).EQ.NC1).AND.(NAXIS(2,11).EQ.NC2))
        CALL CHECK_TRUE('IFU_TOBUFF: errors of the mean', &
         ALL(ABS(IMAGEN(1:NC1,1:NC2,11)-2.0*SQRT(3.0)/3.0).LE.1.E-6))
        CALL CHECK_STR('IFU_TOBUFF: error file name',INFILE(11), &
         'IFU X=[2,4] of #1: cube.fits (errors)')
        CALL CHECK_TRUE('IFU_TOBUFF: source buffer unchanged', &
         (NAXIS(1,1).EQ.NC3).AND.IFU_AVAILABLE(1))
! without errors of the source buffer: err #5 undefined
        NAXIS(:,7)=0
        CALL IFU_TOBUFF(5,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF without errors: done',LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF without errors: err #5 undefined', &
         (NAXIS(1,11).EQ.0).AND.(NAXIS(2,11).EQ.0))
        CALL CHECK_STR('IFU_TOBUFF without errors: err #5 name', &
         INFILE(11),'[undefined]')
! from #12 (slices ordered by their slice IDs): image in IFU order
        IFUBUFF=12
        CALL IFU_TOBUFF(4,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF #12 (slice IDs) -> #4: done',LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF #12: values in IFU order', &
         ALL(ABS(IMAGEN(1:NC1,1:NC2,4)-FEXP).LE.1.E-4))
        CALL CHECK_TRUE('IFU_TOBUFF #12: no slice IDs in #4', &
         .NOT.LSLCID(4))
! not done: no IFU image displayed, invalid buffer
        IFUBUFF=1
        LIFUSHOWN=.FALSE.
        CALL IFU_TOBUFF(4,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF without IFU image: not done', &
         .NOT.LOKBUF)
        LIFUSHOWN=.TRUE.
        CALL IFU_TOBUFF(NMAXBUFF/2+1,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF to an error buffer: not done', &
         .NOT.LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF not done: #4 unchanged', &
         ALL(ABS(IMAGEN(1:NC1,1:NC2,4)-FEXP).LE.1.E-4))
! the source buffer itself: computed before being overwritten
        CALL IFU_TOBUFF(1,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF #1 -> #1: done',LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF #1 -> #1: values', &
         ALL(ABS(IMAGEN(1:NC1,1:NC2,1)-FEXP).LE.1.E-4).AND. &
         (NAXIS(1,1).EQ.NC1).AND.(NAXIS(2,1).EQ.NC2))
        CALL CHECK_TRUE('IFU_TOBUFF #1 -> #1: no IFU available', &
         .NOT.IFU_AVAILABLE(1))
        LIFUSHOWN=.FALSE.
!------------------------------------------------------------------------------
! HEXOVERLAP: hexagon with D=1 (flat-to-flat), area SQRT(3)/2
        AHEX=0.5*SQRT(3.0)
! square of side 1 centred on the hexagon: 1 minus 4 corner regions,
! 4*INT_{y0}^{1/2} (y/SQRT(3)+0.5-1/SQRT(3)) dy, y0=(1/SQRT(3)-0.5)*SQRT(3)
        CALL CHECK_REAL('HEXOVERLAP: centred square of side D', &
         HEXOVERLAP(0.3,-0.2,1.0,0.3,-0.2,1.0),0.8452995,1.E-5,1.E-6)
        CALL CHECK_REAL('HEXOVERLAP: square inside the hexagon', &
         HEXOVERLAP(0.1,0.05,0.2,0.0,0.0,1.0),0.04,1.E-5,1.E-7)
        CALL CHECK_REAL('HEXOVERLAP: hexagon inside the square', &
         HEXOVERLAP(0.0,0.0,10.0,1.0,-2.0,1.0),AHEX,1.E-5,1.E-7)
        CALL CHECK_REAL('HEXOVERLAP: disjoint', &
         HEXOVERLAP(0.0,0.0,1.0,1.1,0.0,1.0),0.0,0.0,0.0)
        CALL CHECK_REAL('HEXOVERLAP: square beyond the corner', &
         HEXOVERLAP(1.0,0.75,0.5,0.0,0.0,1.0),0.0,0.0,0.0)
! the square [0,1] x [0,1] contains the upper-right quarter of the
! hexagon centred at (0,0)
        CALL CHECK_REAL('HEXOVERLAP: quarter of the hexagon', &
         HEXOVERLAP(0.5,0.5,1.0,0.0,0.0,1.0),0.25*AHEX,1.E-5,1.E-7)
! partition: the overlaps with the pixels of a grid covering the
! hexagon add up to its area
        SUMA=0.0
        DO I=-5,5
          DO J=-5,5
            SUMA=SUMA+HEXOVERLAP(0.25*REAL(J),0.25*REAL(I),0.25, &
             0.13,0.07,1.0)
          END DO
        END DO
        CALL CHECK_REAL('HEXOVERLAP: partition',SUMA,AHEX,1.E-5,1.E-7)
!------------------------------------------------------------------------------
! MEGARA_GRID and MEGARA_RASTER for the MEGARA buffer #6 (columns 2 to
! 4: SY(I)=30+I); fibre 614 is a sky fibre, so the reference fibre is
! fibre 1, at (0,0)
        DO I=1,NFIBMEGARA
          DO K=1,NC3
            IMAGEN(K,I,6)=REAL(10*K+I)
          END DO
        END DO
        CALL CHECK_TRUE('MEGARA_GRID: buffer #6 is MEGARA',LMEGARA(6).AND. &
         (IFIBFLAG(614,6).EQ.0).AND.(IFIBFLAG(1,6).EQ.1))
        CALL YCUT(6,2,4,SYM)
        PIXS=0.3
        CALL MEGARA_GRID(6,PIXS,NXG,NYG,X0G,Y0G)
! FLOOR((XMIN-R)/S+0.5) and CEILING((XMAX+R)/S-0.5), with XMIN=0,
! XMAX=31*SQRT(3)/2 (column 31: fibres 621-623), YMIN=0 and YMAX=19.5
        CALL CHECK_INT('MEGARA_GRID: NX',NXG, &
         CEILING((31.0*0.5*SQRT(3.0)+1.0/SQRT(3.0))/PIXS-0.5)- &
         FLOOR(-1.0/SQRT(3.0)/PIXS+0.5)+1)
        CALL CHECK_INT('MEGARA_GRID: NY',NYG, &
         CEILING((19.5+0.5)/PIXS-0.5)-FLOOR(-0.5/PIXS+0.5)+1)
        CALL CHECK_REAL('MEGARA_GRID: X0',X0G,-0.6,1.E-5,1.E-6)
        CALL CHECK_REAL('MEGARA_GRID: Y0',Y0G,-0.6,1.E-5,1.E-6)
        CALL CHECK_TRUE('MEGARA_GRID: all the hexagons covered', &
         (X0G-0.5*PIXS.LE.-1.0/SQRT(3.0)).AND.(Y0G-0.5*PIXS.LE.-0.5).AND. &
         (X0G+(REAL(NXG)-0.5)*PIXS.GE.31.0*0.5*SQRT(3.0)+1.0/SQRT(3.0)).AND. &
         (Y0G+(REAL(NYG)-0.5)*PIXS.GE.20.0))
        ALLOCATE(FMEG(NXG,NYG),FMEGE(NXG,NYG))
! surface brightness: the pixel that contains the centre of a fibre lies
! inside its hexagon and gets its value (invalid fibre 600 included)
        CALL MEGARA_RASTER(6,SYM,PIXS,.FALSE.,.FALSE.,NXG,NYG,X0G,Y0G,FMEG)
        NOK=0
        DO K=1,NFIBMEGARA
          IF(IFIBFLAG(K,6).NE.0)THEN
            JP=NINT((XFIB(K,6)-X0G)/PIXS)+1
            IP=NINT((YFIB(K,6)-Y0G)/PIXS)+1
            IF(ABS(FMEG(JP,IP)-SYM(K)).LE.1.E-4*SYM(K)) NOK=NOK+1
          END IF
        END DO
        CALL CHECK_INT('MEGARA_RASTER surface brightness: fibre values', &
         NOK,COUNT(IFIBFLAG(:,6).NE.0))
        CALL CHECK_REAL('MEGARA_RASTER: pixel outside the hexagons', &
         FMEG(1,1),0.0,0.0,0.0)
! flux: the sum of the pixels is the sum of the fibre values
        CALL MEGARA_RASTER(6,SYM,PIXS,.TRUE.,.FALSE.,NXG,NYG,X0G,Y0G,FMEG)
        CALL CHECK_REAL('MEGARA_RASTER flux: total',SUM(FMEG), &
         SUM(SYM(1:NFIBMEGARA),MASK=(IFIBFLAG(:,6).NE.0)),1.E-5,0.0)
        JP=NINT((XFIB(45,6)-X0G)/PIXS)+1
        IP=NINT((YFIB(45,6)-Y0G)/PIXS)+1
        CALL CHECK_REAL('MEGARA_RASTER flux: pixel inside fibre 45', &
         FMEG(JP,IP),SYM(45)*PIXS*PIXS/AHEX,1.E-5,0.0)
! errors added in quadrature: a pixel inside a single hexagon gets the
! error of the fibre (surface brightness)
        SYE=1.0
        CALL MEGARA_RASTER(6,SYE,PIXS,.FALSE.,.TRUE.,NXG,NYG,X0G,Y0G,FMEGE)
        CALL CHECK_REAL('MEGARA_RASTER errors: pixel inside fibre 45', &
         FMEGE(JP,IP),1.0,1.E-5,0.0)
! a pixel centred on the upper flat side of a hexagon: half inside
        CALL CHECK_REAL('HEXOVERLAP: pixel on a flat side', &
         HEXOVERLAP(XFIB(45,6),YFIB(45,6)+0.5,0.2,XFIB(45,6),YFIB(45,6), &
         1.0),0.02,1.E-5,1.E-7)
! a NaN fibre value makes NaN the pixels that overlap its hexagon
        SYM(45)=0.0
        SYM(45)=SYM(45)/SYM(45)
        CALL MEGARA_RASTER(6,SYM,PIXS,.TRUE.,.FALSE.,NXG,NYG,X0G,Y0G,FMEG)
        CALL CHECK_TRUE('MEGARA_RASTER: NaN fibre', &
         (FMEG(JP,IP).NE.FMEG(JP,IP)).AND.(FMEG(1,1).EQ.0.0))
        DEALLOCATE(FMEG,FMEGE)
!------------------------------------------------------------------------------
! IFU_TOBUFF from the MEGARA buffer #6 (columns 2 to 4), with errors 1 in
! err #6 (#12), stored in #4
        LIFUSHOWN=.TRUE.
        IFUBUFF=6
        IFUJ1=2
        IFUJ2=4
        INFILE(6)='megara.fits'
        NAXIS(:,12)=(/NC3,NFIBMEGARA/)
        IMAGEN(1:NC3,1:NFIBMEGARA,12)=1.0
        CALL YCUT(6,2,4,SYM)
        CALL IFU_TOBUFF(4,0.3,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA -> #4: done',LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA: dimensions', &
         (NAXIS(1,4).EQ.NXG).AND.(NAXIS(2,4).EQ.NYG))
        CALL CHECK_REAL('IFU_TOBUFF MEGARA: total flux', &
         SUM(IMAGEN(1:NXG,1:NYG,4)), &
         SUM(SYM(1:NFIBMEGARA),MASK=(IFIBFLAG(:,6).NE.0)),1.E-5,0.0)
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA: not MEGARA any more', &
         .NOT.LMEGARA(4))
        CALL CHECK_STR('IFU_TOBUFF MEGARA: file name',INFILE(4), &
         'IFU X=[2,4] of #6 (0.3 arcsec/pixel, flux): megara.fits')
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA: error buffer dimensions', &
         (NAXIS(1,10).EQ.NXG).AND.(NAXIS(2,10).EQ.NYG))
        CALL CHECK_REAL('IFU_TOBUFF MEGARA: error inside fibre 45', &
         IMAGEN(JP,IP,10),PIXS*PIXS/AHEX/SQRT(3.0),1.E-5,0.0)
        CALL CHECK_STR('IFU_TOBUFF MEGARA: error file name',INFILE(10), &
         'IFU X=[2,4] of #6 (0.3 arcsec/pixel, flux): megara.fits (errors)')
        CALL IFU_TOBUFF(4,0.25,.FALSE.,LOKBUF)
        CALL CHECK_STR('IFU_TOBUFF MEGARA: file name (surface brightness)', &
         INFILE(4),'IFU X=[2,4] of #6 (0.25 arcsec/pixel, '// &
         'surface brightness): megara.fits')
! not done: pixel size not positive, or image too large
        NAXIS(:,4)=(/7,8/)
        CALL IFU_TOBUFF(4,0.0,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA: pixel size 0 not done', &
         .NOT.LOKBUF)
        CALL IFU_TOBUFF(4,1.E-4,.TRUE.,LOKBUF)
        CALL CHECK_TRUE('IFU_TOBUFF MEGARA: image too large not done', &
         (.NOT.LOKBUF).AND.(NAXIS(1,4).EQ.7).AND.(NAXIS(2,4).EQ.8))
        LIFUSHOWN=.FALSE.
!------------------------------------------------------------------------------
        CALL PGCLOS
!
        CALL Deallocate_Array_IMAGEN
        CALL Deallocate_Array_LNULL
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
!------------------------------------------------------------------------------
! SUBROUTINE MEGARA_POS(K,X,Y)
!
! Position of fibre K of buffer #6: hexagonal grid of columns of 20
! fibres, at distance 1 between adjacent fibres (odd columns shifted by
! 1/2 along Y); the sky fibres 610 to 616 are placed on fibre 620.
!------------------------------------------------------------------------------
        SUBROUTINE MEGARA_POS(K,X,Y)
        INTEGER, INTENT(IN) :: K
        REAL, INTENT(OUT) :: X,Y
!
        INTEGER KK,ICOL,IROW
!
        KK=K
        IF((K.GE.610).AND.(K.LE.616)) KK=620
        ICOL=(KK-1)/20
        IROW=MOD(KK-1,20)
        X=REAL(ICOL)*SQRT(3.0)/2.0
        Y=REAL(IROW)+0.5*REAL(MOD(ICOL,2))
        END SUBROUTINE MEGARA_POS
!------------------------------------------------------------------------------
! SUBROUTINE IFU2CUR(XW,YW,XC,YC)
!
! Convert the world coordinates (XW,YW) of the IFU image (viewport and
! window stored by PLOTIFU in BLKIFUVP and BLKIFUWIN) into the world
! coordinates (XC,YC) of the main image (viewport 0.44-0.965 x 0.05-0.707,
! window 0.5-5.5 x 0.5-12.5), as given by the cursor.
!------------------------------------------------------------------------------
        SUBROUTINE IFU2CUR(XW,YW,XC,YC)
        REAL, INTENT(IN) :: XW,YW
        REAL, INTENT(OUT) :: XC,YC
!
        REAL XNN,YNN
!
        XNN=XVIFU1+(XW-XWIFU1)/(XWIFU2-XWIFU1)*(XVIFU2-XVIFU1)
        YNN=YVIFU1+(YW-YWIFU1)/(YWIFU2-YWIFU1)*(YVIFU2-YVIFU1)
        XC=0.5+(XNN-0.44)/(0.965-0.44)*5.0
        YC=0.5+(YNN-0.05)/(0.707-0.05)*12.0
        END SUBROUTINE IFU2CUR
        END PROGRAM TEST_IFU
