!------------------------------------------------------------------------------
! Unit tests for OVERBUTTON: button 51 (overplot of cuts) must be active
! (EXIST_BUTT(51)=.TRUE.) only when more than one data buffer (#1 to
! #NMAXBUFF/2) is defined; button 53 (gaussian fit to the displayed cut)
! and button 54 (save the displayed cut) only when at least one data
! buffer is defined and LOVERCUTS is .FALSE.; button 52 (IFU
! reconstruction) only when the current buffer contains an RSS image for
! which IFU_AVAILABLE is .TRUE.; buttons 41-44 (limits of the 1D cuts) when
! at least one buffer is defined. While the IFU image is displayed
! (LIFUSHOWN), buttons 41-44, 51, 53 and 54 are disabled, and button 3
! (store the IFU image in a buffer) is active, except for MEGARA images.
! Buttons are used in text mode without plotting them, so no graphic device
! is needed.
!------------------------------------------------------------------------------
        PROGRAM TEST_OVERBUTTON
        USE TEST_UTILS
        IMPLICIT NONE
        INCLUDE 'dimensions.inc'
        INCLUDE 'button.inc'
        INCLUDE 'megara.inc'
!
        INTEGER NCOLOR4
        PARAMETER (NCOLOR4=-5-1)                     !as in xnirspec.f90
! global variables (COMMONs) shared with OVERBUTTON
        INTEGER NAXIS(2,NMAXBUFF)
        LOGICAL LOVERCUTS
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKLOVERCUTS/LOVERCUTS
        INTEGER NCBUFF
        INTEGER NSLICEPIX(NMAXBUFF),ISLICEAXIS(NMAXBUFF)
        REAL SLICE0(NMAXBUFF)
        INTEGER NCUBE(3,NMAXBUFF),NOVERCUBE(NMAXBUFF)
        INTEGER IOPTCUBE(NMAXBUFF),IROTCUBE(NMAXBUFF)
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        LOGICAL LIFU,LIFUSHOWN
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKSLICES/NSLICEPIX,ISLICEAXIS,SLICE0
        COMMON/BLKRSSCUBE/NCUBE,NOVERCUBE,IOPTCUBE,IROTCUBE
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LMANLIM
        INTEGER IMANAXIS
        REAL XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        COMMON/BLKMANLIM/LMANLIM,IMANAXIS,XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        INTEGER K
!------------------------------------------------------------------------------
        MODOTEXT_BUTT=.TRUE.
        MODOTEXT_PLOTBUTT=.FALSE.
        EXIST_BUTT=.FALSE.
        CALL BUTTSXB(10)
        CALL BUTTSYB(25)
        LOVERCUTS=.FALSE.
        NAXIS=0
        NCBUFF=1
        CALL SLICES_CLEAR(0)
        LIFU=.FALSE.
        LIFUSHOWN=.FALSE.
        LCUTSHOWN=.FALSE.
        LMANLIM=.FALSE.
! no buffer: disabled (the first call always draws the button)
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('no buffer defined: disabled',.NOT.EXIST_BUTT(51))
        CALL CHECK_TRUE('no buffer defined: 53 disabled',.NOT.EXIST_BUTT(53))
        CALL CHECK_TRUE('no buffer defined: 54 disabled',.NOT.EXIST_BUTT(54))
        CALL CHECK_TRUE('no buffer defined: 52 disabled',.NOT.EXIST_BUTT(52))
        CALL CHECK_TRUE('no buffer defined: 41 disabled',.NOT.EXIST_BUTT(41))
        CALL CHECK_TRUE('no IFU image: 3 disabled',.NOT.EXIST_BUTT(3))
! one buffer: disabled
        NAXIS(:,1)=(/5,4/)
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('one buffer defined: disabled',.NOT.EXIST_BUTT(51))
        CALL CHECK_TRUE('one buffer defined: 53 active',EXIST_BUTT(53))
        CALL CHECK_TRUE('one buffer defined: 54 active',EXIST_BUTT(54))
! two buffers: active (redrawn because the state changed)
        NAXIS(:,3)=(/7,2/)
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('two buffers defined: active',EXIST_BUTT(51))
! no change and LFORCE=.FALSE.: the button is not redrawn
        EXIST_BUTT(51)=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('no change: not redrawn',.NOT.EXIST_BUTT(51))
! LFORCE=.TRUE.: always redrawn
        CALL OVERBUTTON(.TRUE.,NCOLOR4)
        CALL CHECK_TRUE('LFORCE: redrawn (active)',EXIST_BUTT(51))
! toggling LOVERCUTS with two buffers: still active
        LOVERCUTS=.TRUE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('LOVERCUTS toggled: active',EXIST_BUTT(51))
        CALL CHECK_TRUE('LOVERCUTS=.TRUE.: 53 disabled',.NOT.EXIST_BUTT(53))
        CALL CHECK_TRUE('LOVERCUTS=.TRUE.: 54 disabled',.NOT.EXIST_BUTT(54))
! error buffers do not count: data buffer #1 and error buffer #3
        NAXIS(:,3)=0
        NAXIS(:,3+NMAXBUFF/2)=(/7,2/)
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('error buffers not counted: disabled', &
         .NOT.EXIST_BUTT(51))
! back to LOVERCUTS=.FALSE. with one data buffer: 53 active again
        LOVERCUTS=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('LOVERCUTS=.FALSE.: 53 active',EXIST_BUTT(53))
        CALL CHECK_TRUE('LOVERCUTS=.FALSE.: 54 active',EXIST_BUTT(54))
        CALL CHECK_TRUE('one buffer, not RSS: 52 disabled',.NOT.EXIST_BUTT(52))
        DO K=41,44
          CALL CHECK_TRUE('one buffer: 41-44 active',EXIST_BUTT(K))
        END DO
! current buffer #1 with an RSS image (5 x 4, cube 2 x 2 x 5): 52 active
        NAXIS(:,1)=(/5,4/)
        NAXIS(:,2)=(/5,4/)
        NSLICEPIX(1)=2
        NCUBE(:,1)=(/2,2,5/)
        NOVERCUBE(1)=1
        IOPTCUBE(1)=-2
        IROTCUBE(1)=0
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('RSS buffer: 52 active',EXIST_BUTT(52))
! toggling LIFU: redrawn, still active
        LIFU=.TRUE.
        EXIST_BUTT(52)=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('LIFU toggled: 52 redrawn (active)',EXIST_BUTT(52))
! IFU image displayed: buttons of the 1D cuts disabled
        LIFUSHOWN=.TRUE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('IFU displayed: 51 disabled',.NOT.EXIST_BUTT(51))
        CALL CHECK_TRUE('IFU displayed: 53 disabled',.NOT.EXIST_BUTT(53))
        CALL CHECK_TRUE('IFU displayed: 54 disabled',.NOT.EXIST_BUTT(54))
        DO K=41,44
          CALL CHECK_TRUE('IFU displayed: 41-44 disabled', &
           .NOT.EXIST_BUTT(K))
        END DO
        CALL CHECK_TRUE('IFU displayed: 52 active',EXIST_BUTT(52))
! arrows 57 and 58: IFU image of buffer #1 (5 columns) from columns 3 to 3
        IFUBUFF=1
        IFUJ1=3
        IFUJ2=3
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('IFU column 3: 57 active',EXIST_BUTT(57))
        CALL CHECK_TRUE('IFU column 3: 58 active',EXIST_BUTT(58))
        CALL CHECK_TRUE('IFU displayed: 3 active',EXIST_BUTT(3))
! IFU image of a MEGARA image (hexagons): 3 disabled
        LMEGARA(1)=.TRUE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('MEGARA IFU displayed: 3 disabled', &
         .NOT.EXIST_BUTT(3))
        LMEGARA(1)=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('IFU displayed again: 3 active',EXIST_BUTT(3))
        IFUJ1=1
        IFUJ2=1
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('IFU column 1: 57 disabled',.NOT.EXIST_BUTT(57))
        CALL CHECK_TRUE('IFU column 1: 58 active',EXIST_BUTT(58))
        IFUJ2=5
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('IFU whole image: 57 disabled',.NOT.EXIST_BUTT(57))
        CALL CHECK_TRUE('IFU whole image: 58 disabled',.NOT.EXIST_BUTT(58))
        IFUJ1=3
        IFUJ2=3
! 1D cut displayed again: enabled again
        LIFUSHOWN=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('1D cut again: 51 active',EXIST_BUTT(51))
        CALL CHECK_TRUE('1D cut again: 57 disabled',.NOT.EXIST_BUTT(57))
        CALL CHECK_TRUE('1D cut again: 58 disabled',.NOT.EXIST_BUTT(58))
        CALL CHECK_TRUE('1D cut again: 3 disabled',.NOT.EXIST_BUTT(3))
! 1D cut of buffer #1 (5 x 4 pixels) recorded by PCUTPLOT: cut along X of
! row 2 (both arrows), of row 4 (only 57, down), cut along Y of all the
! columns (none)
        LCUTSHOWN=.TRUE.
        ICUTAXIS=1
        ICUTBUFF=1
        ICUT1=2
        ICUT2=2
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('X cut of row 2: 57 active',EXIST_BUTT(57))
        CALL CHECK_TRUE('X cut of row 2: 58 active',EXIST_BUTT(58))
        ICUT1=4
        ICUT2=4
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('X cut of row 4: 57 active',EXIST_BUTT(57))
        CALL CHECK_TRUE('X cut of row 4: 58 disabled',.NOT.EXIST_BUTT(58))
        ICUTAXIS=2
        ICUT1=1
        ICUT2=5
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('Y cut of all columns: 57 disabled', &
         .NOT.EXIST_BUTT(57))
        CALL CHECK_TRUE('Y cut of all columns: 58 disabled', &
         .NOT.EXIST_BUTT(58))
        LCUTSHOWN=.FALSE.
        CALL CHECK_TRUE('1D cut again: 53 active',EXIST_BUTT(53))
        DO K=41,44
          CALL CHECK_TRUE('1D cut again: 41-44 active',EXIST_BUTT(K))
        END DO
! manual limits of the 1D cuts (button 44 pressed): a change of LMANLIM
! redraws the buttons (EXIST_BUTT(44) is cleared to detect it)
        EXIST_BUTT(44)=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('no change: 44 not redrawn',.NOT.EXIST_BUTT(44))
        LMANLIM=.TRUE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('manual limits: 44 redrawn, active',EXIST_BUTT(44))
        LIFUSHOWN=.TRUE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('manual limits, IFU displayed: 44 disabled', &
         .NOT.EXIST_BUTT(44))
        LIFUSHOWN=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        EXIST_BUTT(44)=.FALSE.
        LMANLIM=.FALSE.
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('automatic limits again: 44 redrawn, active', &
         EXIST_BUTT(44))
! current buffer #2 (not RSS): 52 disabled
        NCBUFF=2
        CALL OVERBUTTON(.FALSE.,NCOLOR4)
        CALL CHECK_TRUE('current buffer not RSS: 52 disabled', &
         .NOT.EXIST_BUTT(52))
!
        CALL TEST_SUMMARY()
        END PROGRAM TEST_OVERBUTTON
