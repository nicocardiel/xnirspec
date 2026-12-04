!
!******************************************************************************
! SUBROUTINE SPLITFITSEXT(FITSFILE,BASENAME,EXTSPEC,LEXT)
!
! Split a file name of the form "file.fits[EXT]" into the file name and the
! extension specification between brackets (an extension name or number,
! interpreted by the caller).
!
! Parameters
! ----------
! FITSFILE : CHARACTER*(*)
!     Input file name, optionally followed by "[EXT]".
! BASENAME : CHARACTER*(*)
!     Output file name without the bracket suffix (FITSFILE when there is no
!     such suffix).
! EXTSPEC : CHARACTER*(*)
!     Output text between the brackets, without leading and trailing blanks
!     (blank when there is no suffix or the brackets are empty).
! LEXT : LOGICAL
!     Output, .TRUE. if FITSFILE ends with a bracket suffix.
!
! Notes
! -----
! The suffix is detected when the name (ignoring trailing blanks) ends with
! "]" and the last "[" appears after the last "/", so that brackets in a
! directory name are not taken as an extension specification.
!------------------------------------------------------------------------------
        SUBROUTINE SPLITFITSEXT(FITSFILE,BASENAME,EXTSPEC,LEXT)
        IMPLICIT NONE
! subroutine arguments
        CHARACTER*(*) FITSFILE
        CHARACTER*(*) BASENAME
        CHARACTER*(*) EXTSPEC
        LOGICAL LEXT
! local variables
        INTEGER L,LOPEN,LSLASH
!------------------------------------------------------------------------------
        LEXT=.FALSE.
        BASENAME=FITSFILE
        EXTSPEC=' '
        L=LEN_TRIM(FITSFILE)
        IF(L.LT.2) RETURN
        IF(FITSFILE(L:L).NE.']') RETURN
        LOPEN=INDEX(FITSFILE(1:L),'[',BACK=.TRUE.)
        LSLASH=INDEX(FITSFILE(1:L),'/',BACK=.TRUE.)
! LOPEN > 1: a file name is required before the bracket
        IF((LOPEN.LE.1).OR.(LOPEN.LT.LSLASH)) RETURN
        LEXT=.TRUE.
        BASENAME=FITSFILE(1:LOPEN-1)
        IF(LOPEN+1.LE.L-1)THEN
          EXTSPEC=ADJUSTL(FITSFILE(LOPEN+1:L-1))
        END IF
        END
