!------------------------------------------------------------------------------
! SUBROUTINE OVERBUTTON(LFORCE,NCOLOR)
!
! Draw the buttons that depend on the cuts displayed in the upper-left plot:
!
! - Button 51 ("over=TRUE"/"over=FALSE") toggles the overplotting of the
!   cuts of other buffers (LOVERCUTS). It is always visible, but it is only
!   active when more than one data buffer (#1 to #NMAXBUFF/2) has been
!   defined (NAXIS1 and NAXIS2 different from zero), since otherwise there
!   is nothing to overplot.
! - Button 53 ("gauss fit") fits a gaussian to the displayed 1-D profile
!   (PCUTGAUSS). It is always visible, but it is only active when at least
!   one data buffer has been defined and LOVERCUTS is .FALSE. (i.e. a single
!   profile is displayed).
! - Button 54 ("save cut") saves the displayed 1-D profile in a FITS file
!   (PSAVECUT). It is active under the same conditions as button 53.
!
! - Button 52 ("IFU=TRUE"/"IFU=FALSE") toggles the display of the IFU
!   reconstruction instead of the [y] cut (LIFU in the COMMON block BLKIFU,
!   see PCUT and PLOTIFU). It is always visible, but it is only active when
!   the IFU reconstruction is available for the current buffer
!   (IFU_AVAILABLE(NCBUFF)).
! - Button 3 ("IFU -> buff") stores the displayed IFU image in a buffer
!   (IFU_TOBUFF). It is always visible, but it is only active while the
!   IFU image is displayed (LIFUSHOWN), except for MEGARA LCB RSS images
!   (LMEGARA in the COMMON block BLKMEGARA), whose hexagons have no pixel
!   grid.
! - Buttons 57 and 58 shift by its own width (SHIFTIFU) the range of
!   columns of the displayed IFU image, or the range of rows (cut along X)
!   or columns (cut along Y) of the displayed 1D cut. They are only active
!   when that shift is possible (IFU_CANSHIFT, CUT_CANSHIFT): the IFU image
!   or the cut of the current buffer is displayed, its range is not the
!   whole image, and it does not touch the edge of the image in that
!   direction. Their texts are the keyboard accelerators [-] and [+] (see
!   CLINBUT in the main program) followed by an arrow: down and up
!   (Hershey symbols 2264 and 2262) for a cut along X, left and right
!   (2263 and 2261) otherwise.
! - Buttons 41 to 44 ("zoom", "whole", "min,max", "auto lim."), which
!   change the limits of the 1D cuts (HPLOT), are active when at least one
!   data buffer has been defined (as set by ACTIVEBUT). Button 44 is shown
!   pressed, with the text "manual lim.", while manual limits are in use
!   for the 1D cuts (LMANLIM in the COMMON block BLKMANLIM, see PCUTPLOT).
!
! While the IFU image is displayed in the upper-left plot (LIFUSHOWN in
! BLKIFU), buttons 41 to 44, 51, 53 and 54 are disabled, since there is no
! 1D cut to act on. Disabled buttons are shown with gray text.
!
! Parameters
! ----------
! LFORCE : LOGICAL
!     If .TRUE., the buttons are always drawn. If .FALSE., they are only
!     drawn when their state (active/disabled or the values of LOVERCUTS,
!     LIFU and LMANLIM) has changed since the previous call, or in the
!     first call.
! NCOLOR : INTEGER
!     Mode passed to BUTTON for the text of the active buttons (e.g.
!     NCOLOR4 in the main program).
!------------------------------------------------------------------------------
        SUBROUTINE OVERBUTTON(LFORCE,NCOLOR)
        IMPLICIT NONE
        LOGICAL LFORCE
        INTEGER NCOLOR
!
        INCLUDE 'dimensions.inc'
        INCLUDE 'megara.inc'
!
        LOGICAL IFU_AVAILABLE,IFU_CANSHIFT,CUT_CANSHIFT
!
        INTEGER I,NLOADED
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCBUFF
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        CHARACTER*10 CLABEL
        CHARACTER*11 CLIMITS(41:44)
        LOGICAL LACTIVE,LFITACTIVE,LIFUACTIVE,LLIMACTIVE
        LOGICAL LTOBUFFACTIVE
        LOGICAL LLEFTACTIVE,LRIGHTACTIVE,LVERTICAL
        CHARACTER*12 CARROW57,CARROW58
        INTEGER ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        LOGICAL LCUTSHOWN
        LOGICAL LMANLIM
        INTEGER IMANAXIS
        REAL XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
        LOGICAL LOVERCUTS
        LOGICAL LIFU,LIFUSHOWN
        LOGICAL, SAVE :: LFIRST=.TRUE.
        LOGICAL, SAVE :: LACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LFITACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LOVERCUTS_OLD=.FALSE.
        LOGICAL, SAVE :: LIFUACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LLIMACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LIFU_OLD=.FALSE.
        LOGICAL, SAVE :: LLEFTACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LRIGHTACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LVERTICAL_OLD=.FALSE.
        LOGICAL, SAVE :: LMANLIM_OLD=.FALSE.
        LOGICAL, SAVE :: LTOBUFFACTIVE_OLD=.FALSE.
!
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKLOVERCUTS/LOVERCUTS
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
        COMMON/BLKCUT/LCUTSHOWN,ICUTAXIS,ICUTBUFF,ICUT1,ICUT2
        COMMON/BLKMANLIM/LMANLIM,IMANAXIS,XMINMAN,XMAXMAN,YMINMAN,YMAXMAN
!
        DATA CLIMITS/'zoom','whole','min,max','auto lim.'/
!------------------------------------------------------------------------------
! number of defined data buffers (same criterion as in SUBIMATH)
        NLOADED=0
        DO I=1,NMAXBUFF/2
          IF((NAXIS(1,I).NE.0).AND.(NAXIS(2,I).NE.0)) NLOADED=NLOADED+1
        END DO
        LACTIVE=((NLOADED.GT.1).AND.(.NOT.LIFUSHOWN))
        LFITACTIVE=((NLOADED.GE.1).AND.(.NOT.LOVERCUTS).AND. &
         (.NOT.LIFUSHOWN))
        LLIMACTIVE=((NLOADED.GE.1).AND.(.NOT.LIFUSHOWN))
        LIFUACTIVE=IFU_AVAILABLE(NCBUFF)
        LTOBUFFACTIVE=LIFUSHOWN
        IF(LTOBUFFACTIVE)THEN
          IF((IFUBUFF.GE.1).AND.(IFUBUFF.LE.NMAXBUFF))THEN
            LTOBUFFACTIVE=(.NOT.LMEGARA(IFUBUFF))
          ELSE
            LTOBUFFACTIVE=.FALSE.
          END IF
        END IF
        LLEFTACTIVE=(IFU_CANSHIFT(-1).OR.CUT_CANSHIFT(-1))
        LRIGHTACTIVE=(IFU_CANSHIFT(1).OR.CUT_CANSHIFT(1))
! down/up arrows while a cut along X is displayed
        LVERTICAL=(LCUTSHOWN.AND.(ICUTAXIS.EQ.1).AND.(.NOT.LIFUSHOWN))
!
        IF(LFORCE.OR.LFIRST.OR.(LACTIVE.NEQV.LACTIVE_OLD).OR. &
         (LFITACTIVE.NEQV.LFITACTIVE_OLD).OR. &
         (LOVERCUTS.NEQV.LOVERCUTS_OLD).OR. &
         (LIFUACTIVE.NEQV.LIFUACTIVE_OLD).OR. &
         (LLIMACTIVE.NEQV.LLIMACTIVE_OLD).OR. &
         (LIFU.NEQV.LIFU_OLD).OR. &
         (LLEFTACTIVE.NEQV.LLEFTACTIVE_OLD).OR. &
         (LRIGHTACTIVE.NEQV.LRIGHTACTIVE_OLD).OR. &
         (LVERTICAL.NEQV.LVERTICAL_OLD).OR. &
         (LMANLIM.NEQV.LMANLIM_OLD).OR. &
         (LTOBUFFACTIVE.NEQV.LTOBUFFACTIVE_OLD))THEN
! button 51: overplot of cuts
          IF(LOVERCUTS)THEN
            CLABEL='over=TRUE'
          ELSE
            CLABEL='over=FALSE'
          END IF
          CALL BUTTON(51,TRIM(CLABEL),0)
          IF(LACTIVE)THEN
            CALL BUTTON(51,TRIM(CLABEL),NCOLOR)
          ELSE
            CALL BUTTON(51,TRIM(CLABEL),3)                 !disabled button
          END IF
! button 53: gaussian fit to the displayed profile
          CALL BUTTON(53,'gauss fit',0)
          IF(LFITACTIVE)THEN
            CALL BUTTON(53,'gauss fit',NCOLOR)
          ELSE
            CALL BUTTON(53,'gauss fit',3)                  !disabled button
          END IF
! button 54: save the displayed profile in a FITS file
          CALL BUTTON(54,'save cut',0)
          IF(LFITACTIVE)THEN
            CALL BUTTON(54,'save cut',NCOLOR)
          ELSE
            CALL BUTTON(54,'save cut',3)                   !disabled button
          END IF
! button 52: IFU reconstruction instead of the [y] cut
          IF(LIFU)THEN
            CLABEL='IFU=TRUE'
          ELSE
            CLABEL='IFU=FALSE'
          END IF
          CALL BUTTON(52,TRIM(CLABEL),0)
          IF(LIFUACTIVE)THEN
            CALL BUTTON(52,TRIM(CLABEL),NCOLOR)
          ELSE
            CALL BUTTON(52,TRIM(CLABEL),3)                 !disabled button
          END IF
! button 3: store the displayed IFU image in a buffer
          CALL BUTTON(3,'IFU -> buff',0)
          IF(LTOBUFFACTIVE)THEN
            CALL BUTTON(3,'IFU -> buff',NCOLOR)
          ELSE
            CALL BUTTON(3,'IFU -> buff',3)                 !disabled button
          END IF
! buttons 57 and 58: shift the IFU image or the 1D cut (arrows)
          IF(LVERTICAL)THEN
            CARROW57='[-] \(2264)'
            CARROW58='[+] \(2262)'
          ELSE
            CARROW57='[-] \(2263)'
            CARROW58='[+] \(2261)'
          END IF
          CALL BUTTON(57,TRIM(CARROW57),0)
          IF(LLEFTACTIVE)THEN
            CALL BUTTON(57,TRIM(CARROW57),NCOLOR)
          ELSE
            CALL BUTTON(57,TRIM(CARROW57),3)               !disabled button
          END IF
          CALL BUTTON(58,TRIM(CARROW58),0)
          IF(LRIGHTACTIVE)THEN
            CALL BUTTON(58,TRIM(CARROW58),NCOLOR)
          ELSE
            CALL BUTTON(58,TRIM(CARROW58),3)               !disabled button
          END IF
! buttons 41 to 44: limits of the 1D cuts (button 44 pressed while manual
! limits are in use)
          IF(LMANLIM)THEN
            CLIMITS(44)='manual lim.'
          ELSE
            CLIMITS(44)='auto lim.'
          END IF
          DO I=41,44
            IF((I.EQ.44).AND.LMANLIM)THEN
              CALL BUTTON(I,TRIM(CLIMITS(I)),5)
            ELSE
              CALL BUTTON(I,TRIM(CLIMITS(I)),0)
            END IF
            IF(LLIMACTIVE)THEN
              CALL BUTTON(I,TRIM(CLIMITS(I)),NCOLOR)
            ELSE
              CALL BUTTON(I,TRIM(CLIMITS(I)),3)            !disabled button
            END IF
          END DO
          LFIRST=.FALSE.
          LACTIVE_OLD=LACTIVE
          LFITACTIVE_OLD=LFITACTIVE
          LOVERCUTS_OLD=LOVERCUTS
          LIFUACTIVE_OLD=LIFUACTIVE
          LLIMACTIVE_OLD=LLIMACTIVE
          LIFU_OLD=LIFU
          LLEFTACTIVE_OLD=LLEFTACTIVE
          LRIGHTACTIVE_OLD=LRIGHTACTIVE
          LVERTICAL_OLD=LVERTICAL
          LMANLIM_OLD=LMANLIM
          LTOBUFFACTIVE_OLD=LTOBUFFACTIVE
        END IF
        END
