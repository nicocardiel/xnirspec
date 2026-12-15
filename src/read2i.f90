!------------------------------------------------------------------------------
! SUBROUTINE READ2I(CQUESTION,CDEF,N1,N2)
!
! Ask a question on the terminal and read exactly two integer numbers.
!
! The answer must contain exactly two integers (optional sign followed by
! digits), separated by blanks and/or a single comma, e.g. "5,7", "5 7" or
! " -5 , +7 ". Any other answer is rejected and the question is asked
! again: a single number, more than two numbers, empty values (",5", "5,",
! "5,,7"), repeat counts ("2*7"), letters, '.' or '/'. After more than 10
! rejected answers the program stops.
!
! Parameters
! ----------
! CQUESTION : CHARACTER*(*)
!     Question written on the terminal.
! CDEF : CHARACTER*(*)
!     Default answer, used when the answer is empty (it must follow the
!     same format, e.g. "1,200"); '@' means that there is no default value
!     (an empty answer is not accepted).
! N1, N2 : INTEGER
!     Output: the two numbers read. They are only modified when a valid
!     answer is read.
!
! Notes
! -----
! The answer is not read with a list-directed READ of N1,N2, since that
! accepts empty values (leaving the variable unchanged), ignores extra
! values, interprets "r*c" as a repeat count, and ends the program with a
! runtime error when there is only one number.
!------------------------------------------------------------------------------
        SUBROUTINE READ2I(CQUESTION,CDEF,N1,N2)
        IMPLICIT NONE
        CHARACTER*(*) CQUESTION
        INTEGER N1,N2
        CHARACTER*(*) CDEF
!
        INTEGER I,J,K,L,L1,L2
        INTEGER TRUEBEG,TRUELEN
        INTEGER NERR
        INTEGER NTOK                       !number of integers found so far
        INTEGER NVAL(2)                    !integers found
        LOGICAL LCOMMA        !a comma has been found after the last integer
        CHARACTER*1 C
        CHARACTER*255 CADENA
        LOGICAL LECHO
        COMMON/BLKLECHO/LECHO
!------------------------------------------------------------------------------
        NERR=0
10      L2=TRUELEN(CQUESTION)
        IF(L2.NE.0) WRITE(*,100) CQUESTION(1:L2)
        IF(CDEF.NE.'@')THEN
          L1=TRUEBEG(CDEF)
          IF(L1.NE.0)THEN
            L2=TRUELEN(CDEF)
            WRITE(*,100) ' ['
            WRITE(*,100) CDEF(L1:L2)
            WRITE(*,100) '] ? '
          END IF
        ELSE
          WRITE(*,100) '? '
        END IF
        READ(*,'(A)',ERR=20) CADENA
        IF(TRUELEN(CADENA).EQ.0)THEN
          IF(CDEF.EQ.'@')THEN
            GOTO 10
          END IF
          CADENA=CDEF
        END IF
        DO I=1,TRUELEN(CADENA)
          C=CADENA(I:I)
          IF((INDEX('abcdefghijklmnopqrstuvwxyz',C).NE.0).OR. &
             (INDEX('ABCDEFGHIJKLMNOPQRSTUVWXYZ./',C).NE.0))THEN
            GOTO 20
          END IF
        END DO
! split the answer into integers, separated by blanks (or tabs) and at most
! one comma
        L=TRUELEN(CADENA)
        NTOK=0
        LCOMMA=.FALSE.
        I=1
        DO WHILE(I.LE.L)
          C=CADENA(I:I)
          IF((C.EQ.' ').OR.(C.EQ.CHAR(9)))THEN
            I=I+1
          ELSEIF(C.EQ.',')THEN
! comma before the first integer or two commas between integers
            IF((NTOK.EQ.0).OR.LCOMMA) GOTO 30
            LCOMMA=.TRUE.
            I=I+1
          ELSE
            NTOK=NTOK+1
            IF(NTOK.GT.2) GOTO 30
! the integer goes from I to J (last character before a separator)
            J=I
            DO WHILE(J.LT.L)
              C=CADENA(J+1:J+1)
              IF((C.EQ.' ').OR.(C.EQ.CHAR(9)).OR.(C.EQ.',')) EXIT
              J=J+1
            END DO
! optional sign followed by at least one digit
            K=I
            IF((CADENA(I:I).EQ.'+').OR.(CADENA(I:I).EQ.'-')) K=I+1
            IF(K.GT.J) GOTO 30
            IF(VERIFY(CADENA(K:J),'0123456789').NE.0) GOTO 30
! (ERR=: e.g. number too large for an INTEGER)
            READ(CADENA(I:J),*,ERR=30) NVAL(NTOK)
            LCOMMA=.FALSE.
            I=J+1
          END IF
        END DO
! fewer than two integers, or a comma after the last one
        IF((NTOK.NE.2).OR.LCOMMA) GOTO 30
        N1=NVAL(1)
        N2=NVAL(2)
        IF(LECHO) WRITE(*,*) N1, N2
        RETURN
20      WRITE(*,101) 'ERROR: invalid character(s) found in numbers. Try again.'
        GOTO 40
30      WRITE(*,101) 'ERROR: exactly two integer numbers are required. Try again.'
40      NERR=NERR+1
        IF(NERR.GT.10)THEN
          INCLUDE 'deallocate_arrays.inc'
          STOP 'FATAL ERROR: too many errors in READ2I.'
        END IF
        GOTO 10
100     FORMAT(A,$)
101     FORMAT(A)
        END
