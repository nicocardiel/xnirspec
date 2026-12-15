!------------------------------------------------------------------------------
! Driver for test_read2i.sh: calls READ2I four times and prints each pair
! of returned values as "RESULT:<N1>,<N2>|". The script feeds the answers
! through stdin.
!------------------------------------------------------------------------------
        PROGRAM READ2I_DRIVER
        IMPLICIT NONE
!
        INTEGER N1,N2
        CHARACTER*40 C
        LOGICAL LECHO
        COMMON/BLKLECHO/LECHO
!------------------------------------------------------------------------------
        LECHO=.FALSE.
! default value (empty answer)
        CALL READ2I('First region','1,200',N1,N2)
        WRITE(C,'(I0,A1,I0)') N1,',',N2
        WRITE(*,'(A)') 'RESULT:'//TRIM(C)//'|'
! invalid answers (a single number, empty values, more than two numbers, a
! repeat count; all rejected) followed by two numbers
        CALL READ2I('Second region','1,200',N1,N2)
        WRITE(C,'(I0,A1,I0)') N1,',',N2
        WRITE(*,'(A)') 'RESULT:'//TRIM(C)//'|'
! invalid characters (rejected) followed by two numbers separated by blanks
        CALL READ2I('Third region','@',N1,N2)
        WRITE(C,'(I0,A1,I0)') N1,',',N2
        WRITE(*,'(A)') 'RESULT:'//TRIM(C)//'|'
! signs, and blanks around the comma
        CALL READ2I('Fourth region','@',N1,N2)
        WRITE(C,'(I0,A1,I0)') N1,',',N2
        WRITE(*,'(A)') 'RESULT:'//TRIM(C)//'|'
        END PROGRAM READ2I_DRIVER
