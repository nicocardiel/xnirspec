!------------------------------------------------------------------------------
! SUBROUTINE TRUNCLEFT_PG(CIN,WMAX,COUT,LOUT)
!
! Fit a text into a given width of the current PGPLOT viewport, removing
! characters from its beginning if necessary, so that its end (e.g. the
! name of a file at the end of a long path) is kept. A truncated text
! starts with '...'.
!
! Parameters
! ----------
! CIN : CHARACTER*(*)
!     Text (trailing blanks are ignored).
! WMAX : REAL
!     Maximum width, as a fraction of the width of the current viewport
!     (PGLEN units 5, as the positions along the edges in PGMTXT), with the
!     current character height.
!
! Returns
! -------
! COUT : CHARACTER*(*)
!     CIN if it fits (or is empty), or '...' followed by the longest final
!     part of CIN that fits ('...' alone if not even one character fits).
!     Its length must be at least that of the trimmed CIN.
! LOUT : INTEGER
!     Number of characters of COUT to be written (COUT(1:LOUT)).
!------------------------------------------------------------------------------
        SUBROUTINE TRUNCLEFT_PG(CIN,WMAX,COUT,LOUT)
        IMPLICIT NONE
        CHARACTER*(*) CIN
        REAL WMAX
        CHARACTER*(*) COUT
        INTEGER LOUT
!
        INTEGER L,K
        REAL XL,YL
!------------------------------------------------------------------------------
        L=LEN_TRIM(CIN)
        COUT=CIN
        LOUT=L
        IF(L.EQ.0) RETURN
        CALL PGLEN(5,CIN(1:L),XL,YL)
        IF(XL.LE.WMAX) RETURN
! the final part CIN(K:L) is shortened until '...'//CIN(K:L) fits
        DO K=2,L
          CALL PGLEN(5,'...'//CIN(K:L),XL,YL)
          IF(XL.LE.WMAX)THEN
            COUT='...'//CIN(K:L)
            LOUT=L-K+4
            RETURN
          END IF
        END DO
        COUT='...'
        LOUT=3
        END
