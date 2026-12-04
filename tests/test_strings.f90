!------------------------------------------------------------------------------
! Unit tests for TRUELEN, TRUEBEG, RMBLANK, CHUPPER and SPLITFITSEXT.
!------------------------------------------------------------------------------
        PROGRAM TEST_STRINGS
        USE TEST_UTILS
        IMPLICIT NONE
!
        INTEGER TRUELEN,TRUEBEG
        INTEGER L
        CHARACTER*20 C20
        CHARACTER*9 C9
        CHARACTER*40 CBASE,CEXT
        LOGICAL LEXT
!------------------------------------------------------------------------------
        CALL CHECK_INT('TRUELEN leading/trailing blanks',TRUELEN('  abc  '),5)
        CALL CHECK_INT('TRUELEN blank string',TRUELEN('   '),0)
        CALL CHECK_INT('TRUELEN zero-length string',TRUELEN(''),0)
        CALL CHECK_INT('TRUELEN no blanks',TRUELEN('abc'),3)
!
        CALL CHECK_INT('TRUEBEG leading/trailing blanks',TRUEBEG('  abc  '),3)
        CALL CHECK_INT('TRUEBEG blank string',TRUEBEG('   '),0)
        CALL CHECK_INT('TRUEBEG zero-length string',TRUEBEG(''),0)
        CALL CHECK_INT('TRUEBEG no blanks',TRUEBEG('abc'),1)
!------------------------------------------------------------------------------
        C20='xxxxxxxxxxxxxxxxxxxx'
        CALL RMBLANK(' a b  c ',C20,L)
        CALL CHECK_STR('RMBLANK string',C20,'abc')
        CALL CHECK_INT('RMBLANK length',L,3)
        CALL RMBLANK('    ',C20,L)
        CALL CHECK_INT('RMBLANK blank string length',L,0)
!------------------------------------------------------------------------------
        C9='abc-Xyz 1'
        CALL CHUPPER(C9)
        CALL CHECK_STR('CHUPPER',C9,'ABC-XYZ 1')
!------------------------------------------------------------------------------
        CALL SPLITFITSEXT('a.fits[SCI]',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT name: LEXT',LEXT)
        CALL CHECK_STR('SPLITFITSEXT name: base',CBASE,'a.fits')
        CALL CHECK_STR('SPLITFITSEXT name: ext',CEXT,'SCI')
        CALL SPLITFITSEXT('dir/a.fits[3]  ',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT number: LEXT',LEXT)
        CALL CHECK_STR('SPLITFITSEXT number: base',CBASE,'dir/a.fits')
        CALL CHECK_STR('SPLITFITSEXT number: ext',CEXT,'3')
        CALL SPLITFITSEXT('a.fits[ sci ]',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT blanks: LEXT',LEXT)
        CALL CHECK_STR('SPLITFITSEXT blanks: ext',CEXT,'sci')
        CALL SPLITFITSEXT('a.fits[]',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT empty: LEXT',LEXT)
        CALL CHECK_STR('SPLITFITSEXT empty: base',CBASE,'a.fits')
        CALL CHECK_STR('SPLITFITSEXT empty: ext',CEXT,' ')
        CALL SPLITFITSEXT('a.fits',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT no suffix: LEXT',.NOT.LEXT)
        CALL CHECK_STR('SPLITFITSEXT no suffix: base',CBASE,'a.fits')
        CALL SPLITFITSEXT('dir[1]/a.fits',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT bracket in dir: LEXT',.NOT.LEXT)
        CALL CHECK_STR('SPLITFITSEXT bracket in dir: base',CBASE, &
         'dir[1]/a.fits')
        CALL SPLITFITSEXT('[1]',CBASE,CEXT,LEXT)
        CALL CHECK_TRUE('SPLITFITSEXT no file name: LEXT',.NOT.LEXT)
!
        CALL TEST_SUMMARY()
        END PROGRAM TEST_STRINGS
