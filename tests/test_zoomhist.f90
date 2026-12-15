!------------------------------------------------------------------------------
! Unit tests for ZOOMHIST (history of the displayed limits used by button
! 6, [u]nzoom): last-in first-out order, 'pop' with an empty history,
! emptying of the history when the image dimensions change ('check',
! 'push' and 'pop'), discarding of the oldest entry when the history is
! full (100 entries), and state of button 6 (EXIST_BUTT(6), active only
! when the history is not empty). Buttons are used in text mode without
! plotting them, so no graphic device is needed.
!------------------------------------------------------------------------------
        PROGRAM TEST_ZOOMHIST
        USE TEST_UTILS
        IMPLICIT NONE
        INCLUDE 'button.inc'
!
        INTEGER NZOOMMAX
        PARAMETER (NZOOMMAX=100)                     !as in ZOOMHIST
        INTEGER K
        INTEGER NX1,NX2,NY1,NY2
        LOGICAL LOK
        CHARACTER*40 CNAME
!------------------------------------------------------------------------------
        MODOTEXT_BUTT=.TRUE.
        MODOTEXT_PLOTBUTT=.FALSE.
        EXIST_BUTT=.FALSE.
        CALL BUTTSXB(10)
        CALL BUTTSYB(25)
! no image yet: empty history, button drawn disabled in the first call
        CALL ZOOMHIST('check',NX1,NX2,NY1,NY2,0,0,LOK)
        CALL CHECK_TRUE('first call: button disabled',.NOT.EXIST_BUTT(6))
! two zooms in a 200x100 image: last-in first-out
        CALL ZOOMHIST('push',1,200,1,100,200,100,LOK)
        CALL CHECK_TRUE('push: LOK',LOK)
        CALL CHECK_TRUE('push: button active',EXIST_BUTT(6))
        CALL ZOOMHIST('push',10,60,20,50,200,100,LOK)
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,200,100,LOK)
        CALL CHECK_TRUE('pop 1: LOK',LOK)
        CALL CHECK_INT('pop 1: NX1',NX1,10)
        CALL CHECK_INT('pop 1: NX2',NX2,60)
        CALL CHECK_INT('pop 1: NY1',NY1,20)
        CALL CHECK_INT('pop 1: NY2',NY2,50)
        CALL CHECK_TRUE('pop 1: button still active',EXIST_BUTT(6))
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,200,100,LOK)
        CALL CHECK_TRUE('pop 2: LOK',LOK)
        CALL CHECK_INT('pop 2: NX1',NX1,1)
        CALL CHECK_INT('pop 2: NX2',NX2,200)
        CALL CHECK_INT('pop 2: NY1',NY1,1)
        CALL CHECK_INT('pop 2: NY2',NY2,100)
        CALL CHECK_TRUE('pop 2: button disabled',.NOT.EXIST_BUTT(6))
! empty history: limits not modified
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,200,100,LOK)
        CALL CHECK_TRUE('empty pop: not LOK',.NOT.LOK)
        CALL CHECK_INT('empty pop: NX1 unchanged',NX1,1)
        CALL CHECK_INT('empty pop: NY2 unchanged',NY2,100)
        CALL CHECK_TRUE('empty pop: button disabled',.NOT.EXIST_BUTT(6))
! same dimensions (another buffer of the same size): history kept
        CALL ZOOMHIST('push',5,15,6,16,200,100,LOK)
        CALL ZOOMHIST('check',NX1,NX2,NY1,NY2,200,100,LOK)
        CALL CHECK_TRUE('check same dims: button active',EXIST_BUTT(6))
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,200,100,LOK)
        CALL CHECK_TRUE('check same dims: pop LOK',LOK)
        CALL CHECK_INT('check same dims: NX1',NX1,5)
        CALL CHECK_INT('check same dims: NY2',NY2,16)
! other dimensions: history emptied by 'check'
        CALL ZOOMHIST('push',5,15,6,16,200,100,LOK)
        CALL ZOOMHIST('check',NX1,NX2,NY1,NY2,100,200,LOK)
        CALL CHECK_TRUE('check other dims: button disabled',.NOT.EXIST_BUTT(6))
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,100,200,LOK)
        CALL CHECK_TRUE('check other dims: pop not LOK',.NOT.LOK)
! other dimensions: history emptied by 'push'
        CALL ZOOMHIST('push',1,100,1,200,100,200,LOK)
        CALL ZOOMHIST('push',2,30,3,40,50,50,LOK)
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,50,50,LOK)
        CALL CHECK_TRUE('push other dims: pop LOK',LOK)
        CALL CHECK_INT('push other dims: NX2',NX2,30)
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,50,50,LOK)
        CALL CHECK_TRUE('push other dims: old entry removed',.NOT.LOK)
! other dimensions: history emptied by 'pop'
        CALL ZOOMHIST('push',2,30,3,40,50,50,LOK)
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,60,50,LOK)
        CALL CHECK_TRUE('pop other dims: not LOK',.NOT.LOK)
        CALL CHECK_TRUE('pop other dims: button disabled',.NOT.EXIST_BUTT(6))
! full history: the oldest entry is discarded
        DO K=1,NZOOMMAX+1
          CALL ZOOMHIST('push',K,K+10,K+1,K+20,500,500,LOK)
        END DO
        DO K=NZOOMMAX+1,2,-1
          CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,500,500,LOK)
          WRITE(CNAME,'(A,I3)') 'full history: entry ',K
          CALL CHECK_TRUE(TRIM(CNAME)//' LOK',LOK)
          CALL CHECK_INT(TRIM(CNAME)//' NX1',NX1,K)
          CALL CHECK_INT(TRIM(CNAME)//' NY2',NY2,K+20)
        END DO
        CALL ZOOMHIST('pop',NX1,NX2,NY1,NY2,500,500,LOK)
        CALL CHECK_TRUE('full history: oldest entry discarded',.NOT.LOK)
!
        CALL TEST_SUMMARY()
        END
