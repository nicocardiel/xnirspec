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
! - Buttons 41 to 44 ("zoom", "whole", "min,max", "manual lim."), which
!   change the limits of the 1D cuts (HPLOT), are active when at least one
!   data buffer has been defined (as set by ACTIVEBUT).
!
! While the IFU image is displayed in the upper-left plot (LIFUSHOWN in
! BLKIFU), buttons 41 to 44, 51, 53 and 54 are disabled, since there is no
! 1D cut to act on. Disabled buttons are shown with gray text.
!
! Parameters
! ----------
! LFORCE : LOGICAL
!     If .TRUE., the buttons are always drawn. If .FALSE., they are only
!     drawn when their state (active/disabled or the values of LOVERCUTS
!     and LIFU) has changed since the previous call, or in the first call.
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
!
        LOGICAL IFU_AVAILABLE
!
        INTEGER I,NLOADED
        INTEGER NAXIS(2,NMAXBUFF)
        INTEGER NCBUFF
        INTEGER IFUBUFF,IFUJ1,IFUJ2
        CHARACTER*10 CLABEL
        CHARACTER*11 CLIMITS(41:44)
        LOGICAL LACTIVE,LFITACTIVE,LIFUACTIVE,LLIMACTIVE
        LOGICAL LOVERCUTS
        LOGICAL LIFU,LIFUSHOWN
        LOGICAL, SAVE :: LFIRST=.TRUE.
        LOGICAL, SAVE :: LACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LFITACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LOVERCUTS_OLD=.FALSE.
        LOGICAL, SAVE :: LIFUACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LLIMACTIVE_OLD=.FALSE.
        LOGICAL, SAVE :: LIFU_OLD=.FALSE.
!
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKLOVERCUTS/LOVERCUTS
        COMMON/BLKIMAGEN2/NCBUFF
        COMMON/BLKIFU/LIFU,LIFUSHOWN,IFUBUFF,IFUJ1,IFUJ2
!
        DATA CLIMITS/'zoom','whole','min,max','manual lim.'/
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
!
        IF(LFORCE.OR.LFIRST.OR.(LACTIVE.NEQV.LACTIVE_OLD).OR. &
         (LFITACTIVE.NEQV.LFITACTIVE_OLD).OR. &
         (LOVERCUTS.NEQV.LOVERCUTS_OLD).OR. &
         (LIFUACTIVE.NEQV.LIFUACTIVE_OLD).OR. &
         (LLIMACTIVE.NEQV.LLIMACTIVE_OLD).OR. &
         (LIFU.NEQV.LIFU_OLD))THEN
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
! buttons 41 to 44: limits of the 1D cuts
          DO I=41,44
            CALL BUTTON(I,TRIM(CLIMITS(I)),0)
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
        END IF
        END
