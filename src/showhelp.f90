!
!******************************************************************************
! SUBROUTINE SHOWHELP
!
! Print the command-line help of xnirspec (option -h or --help): how to
! start the program reading FITS images, including the selection of the
! extension of a file with several HDUs (file.fits[EXT]).
!
! Notes
! -----
! The maximum number of files in the command line (NMAXBUFF/2, the number
! of image buffers) and the version are taken from the configure-generated
! files dimensions.inc and version.inc.
!------------------------------------------------------------------------------
        SUBROUTINE SHOWHELP
        IMPLICIT NONE
        INCLUDE 'dimensions.inc'
        INCLUDE 'version.inc'
!
        CHARACTER*12 CNUM
!------------------------------------------------------------------------------
        WRITE(CNUM,'(I12)') NMAXBUFF/2
        WRITE(*,101) 'xnirspec version '//VERSION
        WRITE(*,101) 'Interactive display and manipulation of FITS images.'
        WRITE(*,*)
        WRITE(*,101) 'Usage: xnirspec [-h | --help] [-v | --version]'
        WRITE(*,101) '       xnirspec [file1 [file2 ...]]'
        WRITE(*,*)
        WRITE(*,101) 'Options:'
        WRITE(*,101) '  -h, --help     show this help and exit'
        WRITE(*,101) '  -v, --version  show the program version and exit'
        WRITE(*,*)
        WRITE(*,101) 'Files given in the command line (at most '// &
         TRIM(ADJUSTL(CNUM))//') are read into the'
        WRITE(*,101) 'image buffers #1, #2, ... in the same order, and the '// &
         'last one is displayed.'
        WRITE(*,101) 'Without files, the program starts with empty buffers '// &
         '(images can be read'
        WRITE(*,101) 'later with the [l]oad button).'
        WRITE(*,*)
        WRITE(*,101) 'FITS files with several HDUs (extensions):'
        WRITE(*,101) '  file.fits         the extension to be read is '// &
         'asked interactively'
        WRITE(*,101) '  file.fits[N]      read extension number N, '// &
         'counted from 0 (primary HDU)'
        WRITE(*,101) '  file.fits[NAME]   read the extension with '// &
         'EXTNAME=NAME (case is ignored;'
        WRITE(*,101) '                    PRIMARY is the primary HDU)'
        WRITE(*,101) 'The program stops with an error if the extension '// &
         'does not exist or is not'
        WRITE(*,101) 'an image with 1 <= NAXIS <= 3. Quote the name to '// &
         'prevent the shell from'
        WRITE(*,101) 'expanding the brackets (required in zsh), e.g.:'
        WRITE(*,101) "  xnirspec 'image.fits[MEDIAN]' 'image.fits[0]'"
        WRITE(*,*)
        WRITE(*,101) 'For 3D data cubes, the program asks whether to '// &
         'collapse the cube, read a'
        WRITE(*,101) 'single slice or convert it into a 2D RSS image.'
!------------------------------------------------------------------------------
101     FORMAT(A)
        END
