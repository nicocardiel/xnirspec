!------------------------------------------------------------------------------
! SUBROUTINE PLOTIFU(NBUFF,J1,J2)
!
! Display, in the upper-left plot area (the one used for the 1D cuts, see
! SUBPLOT), the IFU reconstruction of the RSS image in buffer NBUFF for the
! columns (wavelengths) J1 to J2 (IFUIMAGE), with the cuts BG and FG of the
! main image (COMMON block BLKBGFG) and the current colour palette.
!
! Parameters
! ----------
! NBUFF : INTEGER
!     Buffer with an RSS image (IFU_AVAILABLE(NBUFF) must be .TRUE.).
! J1, J2 : INTEGER
!     First and last columns of the buffer (1-based; any order).
!
! Notes
! -----
! The image has the NAXIS1 x NAXIS2 dimensions of the original cube, with
! square pixels (same scale along X and Y in device pixels, RPGWNAD), and
! pixel (J,I) is drawn centred at the world
! coordinates (J,I). A vertical colour bar (a ramp of NRAMP values from BG
! to FG drawn with PGIMAG, i.e. with the same cuts and colour table) is
! drawn on its right, with horizontal numeric labels; the viewport leaves
! room for it within the erased area (X <= 0.40 in NDC), whose right edge
! must not be exceeded since the Y-axis labels of the main image are next
! to it. The
! buffer and the columns are stored in the COMMON block BLKIFU (IFUBUFF,
! IFUJ1, IFUJ2), with LIFUSHOWN=.TRUE., so that the image can be redrawn
! with new cuts (REPLOTIFU). The viewport actually used by the image (after
! RPGWNAD) is stored in the COMMON block BLKIFUVP (XVIFU1, XVIFU2, YVIFU1,
! YVIFU2, in NDC), together with its window (COMMON block BLKIFUWIN:
! XWIFU1, XWIFU2, YWIFU1, YWIFU2), so that a click on it can be converted
! into IFU coordinates (IFUCURSOR). The viewport, window,
! character height and colour index are restored on exit.
!
! For a MEGARA LCB RSS image (LMEGARA in the COMMON block BLKMEGARA, see
! MEGARA_FIBERS), the image is replaced by one hexagon per fibre at its
! position in the focal plane (MEGARA_PLOT, which sets the window); the
! rest (axes, title, colour bar, COMMON blocks) is the same, except that
! the major ticks of both axes are set explicitly (interval DTICK, the
! smallest round number larger than 0.35 times the largest side of the
! window, e.g. 5 arcsec for the LCB: labels -5, 0 and 5), and the units of
! the fibre positions (CFIBUNIT in the COMMON block BLKMEGARAU, usually
! arcsec) are written on both axes, with character height CHUNITS, in
! the line of the numeric labels (same displacement as in PGBOX), centred
! between the major tick nearest to the centre of the window and the next
! one (between 0 and 5 for the LCB): vertically on the Y axis and
! horizontally on the X axis.
!
! The numeric labels of the colour bar are drawn with character height
! CHBAR, smaller than that of the axes of the image (0.8).
!
! The title gives the columns and the buffer of the RSS image, e.g.
! 'IFU X=[2009,2019] of #1' ('of err #N' for an error buffer), with the
! buffer written in colour index NBUFF (the colour of its 1D cut).
!------------------------------------------------------------------------------
        SUBROUTINE PLOTIFU(NBUFF,J1,J2)
        IMPLICIT NONE
        INCLUDE 'plotregion.inc'                   !YTOPPLOT
        INTEGER NBUFF,J1,J2
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
! NDC limits of the IFU image viewport: on the left there are only the
! numeric labels of the Y axis (no axis titles)
        REAL XV1IFU,XV2IFU
        PARAMETER (XV1IFU=0.05,XV2IFU=0.31)
! the bottom of the viewport is lower than that of the 1D cuts (YBOTUPPLOT),
! using the space down to the border of the panel (YLEFTSPLIT): below the
! image there are only the numeric labels of the X axis (1.2 character
! heights of 0.8, i.e. 0.024 in NDC), plus a small margin
        REAL YV1IFU
        PARAMETER (YV1IFU=YLEFTSPLIT+0.035)
! character height of the units on the axes of a MEGARA image, and of the
! numeric labels of the colour bar
        REAL CHUNITS,CHBAR
        PARAMETER (CHUNITS=0.7,CHBAR=0.65)
        REAL XGAPBAR,XWIDBAR   !gap and width (NDC) of the colour bar
        PARAMETER (XGAPBAR=0.008,XWIDBAR=0.015)
        INTEGER NRAMP                   !number of levels in the colour bar
        PARAMETER (NRAMP=256)
!
        INTEGER K,L,NC1,NC2,OLD_CI
        INTEGER NSUBTICK
        REAL DTICK,XT,YT
        REAL PGRND
        REAL TR(6),TRBAR(6)
        REAL RAMP(1,NRAMP)
        REAL XI1,XI2,YI1,YI2
        REAL XV1,XV2,YV1,YV2
        REAL XW1,XW2,YW1,YW2
        REAL OLD_CH
        REAL, ALLOCATABLE :: FIFU(:,:)
        CHARACTER*50 GLABEL
        CHARACTER*10 GBUFF
        INTEGER LB
        REAL XLTIT,YLTIT,XTIT1
! global variables (COMMONs)
        REAL BG,FG
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKBGFG/BG,FG
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        REAL XVIFU1,XVIFU2,YVIFU1,YVIFU2
        COMMON/BLKIFUVP/XVIFU1,XVIFU2,YVIFU1,YVIFU2
        REAL XWIFU1,XWIFU2,YWIFU1,YWIFU2
        COMMON/BLKIFUWIN/XWIFU1,XWIFU2,YWIFU1,YWIFU2
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
!------------------------------------------------------------------------------
        IF(.NOT.LMEGARA(NBUFF))THEN
          NC1=NCUBE(1,NBUFF)
          NC2=NCUBE(2,NBUFF)
          ALLOCATE(FIFU(NC1,NC2))
          CALL IFUIMAGE(NBUFF,J1,J2,NC1,NC2,FIFU)
        END IF
! pixel (J,I) centred at world coordinates (J,I)
        TR(1)=0.
        TR(2)=1.
        TR(3)=0.
        TR(4)=0.
        TR(5)=0.
        TR(6)=1.
!
        CALL PGBBUF
        CALL PGQVP(0,XV1,XV2,YV1,YV2)
        CALL PGQWIN(XW1,XW2,YW1,YW2)
        CALL PGQCH(OLD_CH)
        CALL PGQCI(OLD_CI)
! same area as the 1D cuts (SUBPLOT)
        CALL RPGERASW(0.00,0.40,YLEFTSPLIT,0.76,0)
        CALL PGSCH(0.8)
        CALL PGSVP(XV1IFU,XV2IFU,YV1IFU,YTOPPLOT)
        IF(LMEGARA(NBUFF))THEN
          CALL MEGARA_PLOT(NBUFF,J1,J2)      !hexagons (it calls RPGWNAD)
        ELSE
          CALL RPGWNAD(0.5,REAL(NC1)+0.5,0.5,REAL(NC2)+0.5)
          CALL PGIMAG(FIFU,NC1,NC2,1,NC1,1,NC2,FG,BG,TR)  !as in SUBLOOK
        END IF
        CALL PGQVP(0,XVIFU1,XVIFU2,YVIFU1,YVIFU2)  !viewport of the IFU image
        CALL PGQWIN(XWIFU1,XWIFU2,YWIFU1,YWIFU2)      !and its window
        CALL PGSCI(1)
! Y labels perpendicular to the axis ('V'), so that they do not overlap
! when the image is short (cubes much wider than tall)
        IF(LMEGARA(NBUFF))THEN
          DTICK=PGRND(0.35*MAX(ABS(XWIFU2-XWIFU1),ABS(YWIFU2-YWIFU1)), &
           NSUBTICK)
          CALL PGBOX('BCTSN',DTICK,NSUBTICK,'BCTSNV',DTICK,NSUBTICK)
! units between two major ticks, in the line of the numeric labels: PGBOX
! writes them at 1.2 (X axis) and 0.7 (Y axis, 'V') character heights of
! 0.8 from the edge of the viewport
          XT=DTICK*(REAL(NINT(0.5*(XWIFU1+XWIFU2)/DTICK))+0.5)
          YT=DTICK*(REAL(NINT(0.5*(YWIFU1+YWIFU2)/DTICK))+0.5)
          CALL PGSCH(CHUNITS)
          CALL PGMTXT('B',1.2*0.8/CHUNITS,(XT-XWIFU1)/(XWIFU2-XWIFU1), &
           0.5,TRIM(CFIBUNIT(NBUFF)))
          CALL PGMTXT('L',0.7*0.8/CHUNITS,(YT-YWIFU1)/(YWIFU2-YWIFU1), &
           0.5,TRIM(CFIBUNIT(NBUFF)))
          CALL PGSCH(0.8)
        ELSE
          CALL PGBOX('BCTSN',0.0,0,'BCTSNV',0.0,0)
        END IF
! title: columns and buffer of the RSS image (as in the label of the
! image stored by IFU_TOBUFF), centred; the buffer (GBUFF) is written in
! colour index NBUFF, as its 1D cut (PCUTPLOT) and its legend in SUBPLOT.
! Lengths in fractions of the viewport width (PGLEN units 5, as the
! position in PGMTXT): the whole title spans [XTIT1,XTIT1+XLTIT], with the
! columns left-justified at XTIT1 and the buffer right-justified at its
! end (no need to measure the blank between them)
        WRITE(GLABEL,'(A,I0,A,I0,A)') 'IFU X=[',MIN(J1,J2),',', &
         MAX(J1,J2),'] of'
        IF(NBUFF.LE.NMAXBUFF/2)THEN
          WRITE(GBUFF,'(A,I0)') '#',NBUFF
        ELSE
          WRITE(GBUFF,'(A,I0)') 'err #',NBUFF-NMAXBUFF/2
        END IF
        L=LEN_TRIM(GLABEL)
        LB=LEN_TRIM(GBUFF)
        CALL PGLEN(5,GLABEL(1:L)//' '//GBUFF(1:LB),XLTIT,YLTIT)
        XTIT1=0.5-0.5*XLTIT
        CALL PGMTXT('T',1.0,XTIT1,0.0,GLABEL(1:L))
        CALL PGSCI(NBUFF)
        CALL PGMTXT('T',1.0,XTIT1+XLTIT,1.0,GBUFF(1:LB))
        CALL PGSCI(1)
! colour bar next to the right edge of the image (actual viewport after
! RPGWNAD): RAMP(1,K) goes from BG (K=1) to FG (K=NRAMP), and TRBAR maps the
! cell (1,K) to X in [0,1] and Y centred at RAMP(1,K), so that the Y axis
! of the bar is in data units (BG and FG differ, see the cuts buttons)
        CALL PGQVP(0,XI1,XI2,YI1,YI2)
        CALL PGSVP(XI2+XGAPBAR,XI2+XGAPBAR+XWIDBAR,YI1,YI2)
        DO K=1,NRAMP
          RAMP(1,K)=BG+(FG-BG)*REAL(K-1)/REAL(NRAMP-1)
        END DO
        TRBAR(1)=-0.5
        TRBAR(2)=1.0
        TRBAR(3)=0.0
        TRBAR(6)=(FG-BG)/REAL(NRAMP-1)
        TRBAR(4)=BG-TRBAR(6)
        TRBAR(5)=0.0
        CALL PGSWIN(0.0,1.0,BG-0.5*TRBAR(6),FG+0.5*TRBAR(6))
        CALL PGIMAG(RAMP,1,NRAMP,1,1,1,NRAMP,FG,BG,TRBAR) !as for the image
        CALL PGSCH(CHBAR)
        CALL PGBOX('BC',0.0,0,'BCMSTV',0.0,0)
! restore the previous settings
        CALL PGSCI(OLD_CI)
        CALL PGSCH(OLD_CH)
        CALL PGSVP(XV1,XV2,YV1,YV2)
        CALL PGSWIN(XW1,XW2,YW1,YW2)
        CALL PGEBUF
        IF(ALLOCATED(FIFU)) DEALLOCATE(FIFU)
!
        LIFUSHOWN=.TRUE.
        LCUTSHOWN=.FALSE.                  !the IFU image replaces the 1D cut
        IFUBUFF=NBUFF
        IFUJ1=J1
        IFUJ2=J2
        END
