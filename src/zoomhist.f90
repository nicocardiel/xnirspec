!------------------------------------------------------------------------------
! SUBROUTINE ZOOMHIST(COPER,NX1,NX2,NY1,NY2,NAXIS1,NAXIS2,LOK)
!
! History of the limits of the region of the image displayed in the main
! plot, used by button 6 ([u]nzoom) to go back to the previous zoom.
!
! The limits displayed before each [z]oom and [w]hole are stored ('push'),
! and [u]nzoom recovers the last ones stored ('pop'). The history belongs
! to images of given dimensions (NAXIS1 x NAXIS2, those of the image when
! the first limits were stored): it is kept when the displayed buffer
! changes to another one with the same dimensions, and emptied when the
! displayed image has different dimensions ('check', called at each
! iteration of the main loop, and also 'push' and 'pop').
!
! Button 6 ([u]nzoom) is shown disabled while the history is empty. It is
! drawn in the first call and in each 'pop' (the button has been pressed),
! and otherwise only when its state (active/disabled) changes.
!
! Parameters
! ----------
! COPER : CHARACTER*(*)
!     Operation:
!     'push'  store NX1,NX2,NY1,NY2 (input) for an image NAXIS1 x NAXIS2.
!             When the history is full (NZOOMMAX entries), the oldest
!             limits are discarded.
!     'pop'   return in NX1,NX2,NY1,NY2 (output) the last limits stored,
!             which are removed from the history. If the history is empty,
!             NX1,NX2,NY1,NY2 are not modified and LOK is .FALSE.
!     'check' empty the history if it belongs to images with dimensions
!             other than NAXIS1 x NAXIS2. NX1,NX2,NY1,NY2 are not used.
! NX1, NX2, NY1, NY2 : INTEGER
!     First and last column (X, NAXIS1) and row (Y, NAXIS2) of the
!     displayed region (1-based pixel indices).
! NAXIS1, NAXIS2 : INTEGER
!     Dimensions of the displayed image.
! LOK : LOGICAL
!     Output: .TRUE. if the operation could be done ('pop' with an empty
!     history returns .FALSE.).
!------------------------------------------------------------------------------
        SUBROUTINE ZOOMHIST(COPER,NX1,NX2,NY1,NY2,NAXIS1,NAXIS2,LOK)
        IMPLICIT NONE
        CHARACTER*(*) COPER
        INTEGER NX1,NX2,NY1,NY2
        INTEGER NAXIS1,NAXIS2
        LOGICAL LOK
!
        INTEGER NZOOMMAX
        PARAMETER (NZOOMMAX=100)               !maximum number of entries
        INTEGER NCOLOR2
        PARAMETER (NCOLOR2=-2-1)               !as in the main program
!
        INTEGER K
! stored limits: LIMITS(1:4,K) = NX1,NX2,NY1,NY2 of entry K (K=NHIST is the
! last one stored); NAXIS1H x NAXIS2H are the dimensions of the image they
! belong to
        INTEGER, SAVE :: LIMITS(4,NZOOMMAX)
        INTEGER, SAVE :: NHIST=0
        INTEGER, SAVE :: NAXIS1H=0,NAXIS2H=0
        LOGICAL, SAVE :: LFIRST=.TRUE.
        LOGICAL, SAVE :: LACTIVE_LAST=.FALSE.
!------------------------------------------------------------------------------
        LOK=.TRUE.
! a history of images with other dimensions is not valid
        IF((NAXIS1.NE.NAXIS1H).OR.(NAXIS2.NE.NAXIS2H))THEN
          NHIST=0
          NAXIS1H=NAXIS1
          NAXIS2H=NAXIS2
        END IF
!
        IF(COPER.EQ.'push')THEN
          IF(NHIST.EQ.NZOOMMAX)THEN
! discard the oldest entry
            DO K=1,NZOOMMAX-1
              LIMITS(:,K)=LIMITS(:,K+1)
            END DO
            NHIST=NZOOMMAX-1
          END IF
          NHIST=NHIST+1
          LIMITS(1,NHIST)=NX1
          LIMITS(2,NHIST)=NX2
          LIMITS(3,NHIST)=NY1
          LIMITS(4,NHIST)=NY2
        ELSEIF(COPER.EQ.'pop')THEN
          IF(NHIST.EQ.0)THEN
            LOK=.FALSE.
          ELSE
            NX1=LIMITS(1,NHIST)
            NX2=LIMITS(2,NHIST)
            NY1=LIMITS(3,NHIST)
            NY2=LIMITS(4,NHIST)
            NHIST=NHIST-1
          END IF
        ELSEIF(COPER.EQ.'check')THEN
          !nothing else to do: the dimensions have been checked above
        ELSE
          WRITE(*,101) 'COPER='//COPER
          STOP 'FATAL ERROR: invalid COPER in ZOOMHIST'
        END IF
!
! button 6: active only when the history is not empty
        IF(LFIRST.OR.(COPER.EQ.'pop').OR. &
         ((NHIST.GT.0).NEQV.LACTIVE_LAST))THEN
          LACTIVE_LAST=(NHIST.GT.0)
          CALL BUTTON(6,'[u]nzoom',0)
          IF(LACTIVE_LAST)THEN
            CALL BUTTON(6,'[u]nzoom',NCOLOR2)
          ELSE
            CALL BUTTON(6,'[u]nzoom',3)                    !disabled button
          END IF
          LFIRST=.FALSE.
        END IF
!
101     FORMAT(A)
        END
