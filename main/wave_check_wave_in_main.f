*CMZ :          14/12/2026  13.47.59  by  Michael Scheer
*-- Author :    Michael Scheer   14/12/2026
      program wave_check_wave_in_main

      implicit none

      character(2048) :: chfile="wave.in"

      integer nargs

      chfile="wave.out"

      nargs=command_argument_count()

      if (nargs.gt.0) then
        call get_command_argument(1,chfile)
      endif

      call wave_check_wave_in(chfile)

      end
