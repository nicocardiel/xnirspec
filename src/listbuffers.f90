!------------------------------------------------------------------------------
! SUBROUTINE LISTBUFFERS
!
! Print the state of all the buffers (data buffers #1 to #NMAXBUFF/2 and
! error buffers err #1 to err #NMAXBUFF/2): for each defined buffer
! (NAXIS1 and NAXIS2 different from zero), its file name (INFILE in the
! COMMON block BLKINFILE) and dimensions.
!------------------------------------------------------------------------------
        SUBROUTINE LISTBUFFERS
        IMPLICIT NONE
!
        INCLUDE 'dimensions.inc'
!
        INTEGER TRUELEN
!
        INTEGER K,L
        CHARACTER*80 CDUMMY
        INTEGER NAXIS(2,NMAXBUFF)
        CHARACTER*255 INFILE(NMAXBUFF)
        COMMON/BLKNAXIS/NAXIS
        COMMON/BLKINFILE/INFILE
!------------------------------------------------------------------------------
        DO K=1,NMAXBUFF
          IF((NAXIS(1,K).NE.0).AND.(NAXIS(2,K).NE.0))THEN
            IF(K.LE.NMAXBUFF/2)THEN
              WRITE(*,'(A4,I1,A13,$)') '  #[',K,'] <DEFINED>: '
            ELSE
              WRITE(*,'(A5,I1,A12,$)') 'err #',K-NMAXBUFF/2,' <DEFINED>: '
            END IF
            L=TRUELEN(INFILE(K))
            WRITE(*,100) INFILE(K)(1:L)
            WRITE(CDUMMY,'(A1,I6,A1,I6,A1)') '[',NAXIS(1,K),',',NAXIS(2,K),']'
            CALL RMBLANK(CDUMMY,CDUMMY,L)
            WRITE(*,101) ' --> '//CDUMMY(1:L)
          ELSE
            IF(K.LE.NMAXBUFF/2)THEN
              WRITE(*,'(A4,I1,A13)') '  #[',K,'] <UNDEFINED>'
            ELSE
              WRITE(*,'(A5,I1,A12)') 'err #',K-NMAXBUFF/2,' <UNDEFINED>'
            END IF
          END IF
        END DO
!------------------------------------------------------------------------------
100     FORMAT(A,$)
101     FORMAT(A)
        END
