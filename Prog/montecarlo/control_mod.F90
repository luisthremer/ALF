!  Copyright (C) 2016 - 2022 The ALF project
!
!  This file is part of the ALF project.
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF. If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> This module handles the  calculation of the acceptance ratio.
!> It also monitors the precision of the code, as well as the timing.
!
!--------------------------------------------------------------------


module Control
    Use walker_report_mod, only: walker_report_t, control_stats_t

    Use program_variant_mod, only: tempering_enabled, parallel_params_enabled, Tempering_folder

    use files_mod, only: str_to_upper
    Use MyMats, only: Compare
    Use comm_mod, only: comm_rank, comm_size, comm_world_rank, mpi_enabled
    use iso_fortran_env, only: output_unit, error_unit
    Implicit none

    ! Rank clock, immutable accuracy settings and MPI identity. Run statistics belong to walkers.
    Integer (Kind=Kind(0.d0)), private, save :: count_CPU_start,count_CPU_end,count_rate,count_max
    Integer (Kind=Kind(0.d0)), private, save :: count_startup = -1   ! < 0: Control_startup was not called
    real    (Kind=Kind(0.d0)), private, save :: G_thresh = 10.d0
    real    (Kind=Kind(0.d0)), private, parameter :: G_warn = 1.d-3
    Integer                  ,  private, save :: Irank_g, igroup

    Contains

    !> num/den, or 0 if den <= 0 (no accepted move on this rank: avoids 0/0 = NaN in the info file).
    Pure Function Control_mean_per_move(num, den) result(res)
      Implicit none
      Real    (Kind=Kind(0.d0)), intent(in) :: num
      Integer (Kind=Kind(0.d0)), intent(in) :: den
      Real    (Kind=Kind(0.d0)) :: res
      res = 0.d0
      if (den > 0) res = num / dble(den)
    end Function Control_mean_per_move

!--------------------------------------------------------------------
!> @brief
!> Sets the abort threshold of Control_PrecisionG (Unstable_threshold of &VAR_QMC; default 10).
!> @details
!> A value that is not positive (or NaN) ends the program with exit status 2.
!--------------------------------------------------------------------
      subroutine Control_set_threshold(x)
        use runtime_error_mod, only: alf_exit
        Implicit none
        Real (Kind=Kind(0.d0)), intent(in) :: x
        if (x > 0.d0) then
          G_thresh = x
        else
          write(error_unit,*) 'Unstable_threshold not a positive number: ', x
          call alf_exit(2)
        endif
      end subroutine Control_set_threshold

      !> @brief The program starts now: the info file reports the time from here to the last Control_init, i.e. to the first sweep.
      subroutine Control_startup()
        Implicit none
        call system_clock(count_startup)
      end subroutine Control_startup

      !> @brief Start the rank clock and optionally reset the current measurement interval.
      subroutine control_init(Group_Comm, reports)
        Implicit none
        Integer, intent(in) :: Group_Comm
        Type(walker_report_t), optional, intent(inout) :: reports(:)
        Integer :: id

        If (present(reports)) then
           Do id=1,size(reports)
              reports(id)%stats = control_stats_t()
           Enddo
        Endif
        irank_g = comm_rank(Group_Comm)
        igroup  = comm_world_rank()/comm_size(Group_Comm)
        
        call system_clock(count_CPU_start,count_rate,count_max)
      end subroutine control_init


!-------------------------------------------------------------

      Subroutine Control_Langevin(stat, Forces, Group_Comm)


        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Forces(:,:)
        Integer, Intent(IN) :: Group_Comm
        
        Integer :: n1,n2, n, nt 
        Real (Kind = Kind(0.d0) ) :: X

        ! Test for not a  number
        n1 =  size(Forces,1)
        n2 =  size(Forces,2)
        stat%Force_count =  stat%Force_count  + 1

        X = 0.d0
        do  n = 1,n1
           do nt =1,n2
              If ( abs( Real(Forces(n,nt),kind(0.d0))) >=  stat%Force_max  ) &
                   &  stat%Force_max = abs( Real(Forces(n,nt),kind(0.d0)))
              X  = X + abs( Real(Forces(n,nt),kind(0.d0)) )
           enddo
        enddo
        stat%Force_mean = stat%Force_mean  +  X/Real(n1*n2,Kind(0.d0))
        
      end Subroutine Control_Langevin

!-------------------------------------------------------------

      Subroutine Control_MALA_sequential(stat, Force, force_0)

        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Force
        Real (Kind=Kind(0.d0)), Intent(In)     :: Force_0
        
        stat%Force_Count_MALA_seq = stat%Force_Count_MALA_seq + 1

        If ( abs( Real(Force,kind(0.d0))) >=  stat%Force_max_MALA_seq  ) &
           &  stat%Force_max_MALA_seq = abs( Real(Force,kind(0.d0)))
        If ( abs( Force_0) >=  stat%Force_0_max_MALA_seq  ) &
           &  stat%Force_0_max_MALA_seq = abs( Force_0)
        stat%Force_mean_MALA_seq   = stat%Force_mean_MALA_seq   + abs( Real(Force,kind(0.d0)))
        stat%Force_0_mean_MALA_seq = stat%Force_0_mean_MALA_seq + abs( Force_0)
        
      end Subroutine Control_MALA_sequential

!-------------------------------------------------------------

      Subroutine Control_MALA_Global(stat, Forces, forces_0, flip_list)


        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Forces(:,:)
        Real (Kind=Kind(0.d0)), Intent(In)     :: Forces_0(:,:)
        integer, intent(in) :: flip_list(:,:)
        
        Integer :: n1,n2, n, nt
        Real (Kind = Kind(0.d0) ) :: X, Y

        n1 =  size(Forces,1)
        n2 =  size(Forces,2)

        X  = 0.d0
        Y  = 0.d0
        do  n = 1,n1
           do nt =1,n2
              if (flip_list(n,nt) == 1) then
                 stat%Force_Count_MALA_global = stat%Force_Count_MALA_global + 1
                 If ( abs( Real(Forces(n,nt),kind(0.d0))) >=  stat%Force_max_MALA_global  ) &
                   &  stat%Force_max_MALA_global = abs( Real(Forces(n,nt),kind(0.d0)))
                 X  = X + abs( Real(Forces(n,nt),kind(0.d0)) )
                 If ( abs( Real(Forces_0(n,nt),kind(0.d0))) >=  stat%Force_0_max_MALA_global  ) &
                   &  stat%Force_0_max_MALA_global = abs( Real(Forces_0(n,nt),kind(0.d0)))
                 Y  = Y + abs( Real(Forces_0(n,nt),kind(0.d0)) )
              endif
           enddo
        enddo
        stat%Force_mean_MALA_global   = stat%Force_mean_MALA_global    +  X
        stat%Force_0_mean_MALA_global = stat%Force_0_mean_MALA_global  +  Y
        
      end Subroutine Control_MALA_Global

!-------------------------------------------------------------

      Subroutine Control_MALA_Global_tau(stat, Forces, forces_0, flip_length)


        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Forces(:)
        Real (Kind=Kind(0.d0)), Intent(In)     :: Forces_0(:)
        integer, intent(in) :: flip_length
        
        Integer :: n
        Real (Kind = Kind(0.d0) ) :: X, Y

        X  = 0.d0
        Y  = 0.d0
        do  n = 1,flip_length
           stat%Force_Count_MALA_gtau = stat%Force_Count_MALA_gtau + 1
           If ( abs( Real(Forces(n),kind(0.d0))) >=  stat%Force_max_MALA_gtau  ) &
             &  stat%Force_max_MALA_gtau = abs( Real(Forces(n),kind(0.d0)))
           X  = X + abs( Real(Forces(n),kind(0.d0)) )
           If ( abs( Real(Forces_0(n),kind(0.d0))) >=  stat%Force_0_max_MALA_gtau  ) &
             &  stat%Force_0_max_MALA_gtau = abs( Real(Forces_0(n),kind(0.d0)))
           Y  = Y + abs( Real(Forces_0(n),kind(0.d0)) )
        enddo
        stat%Force_mean_MALA_gtau   = stat%Force_mean_MALA_gtau    +  X
        stat%Force_0_mean_MALA_gtau = stat%Force_0_mean_MALA_gtau  +  Y
        
      end Subroutine Control_MALA_Global_tau

!-------------------------------------------------------------
      
      Subroutine Control_upgrade(stat, toggle)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        stat%NC_up = stat%NC_up + 1
        if (toggle) stat%ACC_up = stat%ACC_up + 1
      end Subroutine Control_upgrade

      Subroutine Control_upgrade_eff(stat, toggle)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        stat%NC_eff_up = stat%NC_eff_up + 1
        if (toggle) stat%ACC_eff_up = stat%ACC_eff_up + 1
      end Subroutine Control_upgrade_eff

      Subroutine Control_upgrade_Temp(stat, toggle)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        stat%NC_Temp_up  =  stat%NC_Temp_up    +  1
        if (toggle)  stat%ACC_Temp_up  = stat%ACC_Temp_up + 1
      end Subroutine Control_upgrade_Temp

      Subroutine Control_upgrade_Glob(stat, toggle,size_clust)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        Real (Kind=Kind(0.d0)), intent(in) :: size_clust
        stat%NC_Glob_up = stat%NC_Glob_up + 1
        stat%size_clust_Glob_up = stat%size_clust_Glob_up + size_clust
        if (toggle) then
          stat%ACC_Glob_up = stat%ACC_Glob_up + 1
          stat%size_clust_Glob_ACC_up = stat%size_clust_Glob_ACC_up + size_clust
        endif
      end Subroutine Control_upgrade_Glob

      Subroutine Control_upgrade_HMC(stat, toggle)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        stat%NC_HMC_up = stat%NC_HMC_up + 1
        if (toggle) then
           stat%ACC_HMC_up = stat%ACC_HMC_up + 1
        endif
      end Subroutine Control_upgrade_HMC

      Subroutine Control_upgrade_MALA(stat, toggle)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Logical :: toggle
        stat%NC_MALA_up = stat%NC_MALA_up + 1
        if (toggle) then
           stat%ACC_MALA_up = stat%ACC_MALA_up + 1
        endif
      end Subroutine Control_upgrade_MALA


      Subroutine Control_PrecisionG(stat, A,B,Ndim)
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_UNSTABLE_MATRIX
        Implicit none
        Type(control_stats_t), intent(inout) :: stat

        Integer :: Ndim
        Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim), B(Ndim,Ndim)
        Real    (Kind=Kind(0.d0)) :: XMAX, XMEAN
        Character (len=64) :: file1 

        ! bit-pattern test: any(A /= A) is folded to .false. under -ffast-math (KNOWN_ISSUES.md, H1)
        if (.not. Control_All_Finite_Mat(A, Ndim)) then
          File1 = Tempering_folder(igroup)//"info"
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
          if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(50,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(error_unit,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        if (.not. Control_All_Finite_Mat(B, Ndim)) then
          File1 = Tempering_folder(igroup)//"info"
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
          if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(50,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(error_unit,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        stat%NCG = stat%NCG + 1
        CALL COMPARE(A, B, XMAX, XMEAN)
        IF (XMAX  >  G_thresh) then
          File1 = Tempering_folder(igroup)//"info"
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
          if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(50,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(50,*) (stat%XmeanG+Xmean)/stat%ncg, " is the average deviation!"
          write(50,*) "This calculation is unstable and therefore aborted!!!"
          write(50,*)
          close(50)
          write(error_unit,*)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(error_unit,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(error_unit,*) (stat%XmeanG+Xmean)/stat%ncg, " is the average deviation!"
          write(error_unit,*) "This calculation is unstable and therefore aborted!!!"
          write(error_unit,*) 'Try with smaller Nwrap or dtau.'
          write(error_unit,*)
          
          CALL Terminate_on_error(ERROR_UNSTABLE_MATRIX,__FILE__,__LINE__)
          
        endif
        IF (XMAX  >  stat%XMAXG) stat%XMAXG = XMAX
        stat%XMEANG = stat%XMEANG + XMEAN
      End Subroutine Control_PrecisionG

!--------------------------------------------------------------------
!> @brief
!> First half of Control_PrecisionG on the host: the numbers that Control_PrecisionG_vals judges.
!> @details
!> NNanA / NNanB = 1 if A (new G) / B (wrapped G) has a NaN or Inf entry, else 0; then XMAX and XSUM are 0. Otherwise
!> XMAX = max |A-B| and XSUM = sum |A-B|, summed in the order of COMPARE, so that Control_PrecisionG_vals gives the
!> bits of Control_PrecisionG. The host variant of a stabilisation scheme calls it (stabilisation_mod).
!--------------------------------------------------------------------
      Subroutine Control_G_deviation(A, B, Ndim, XMAX, XSUM, NNanA, NNanB)
        Implicit none
        Integer, intent(in) :: Ndim
        Complex (Kind=Kind(0.d0)), intent(in) :: A(Ndim,Ndim), B(Ndim,Ndim)
        Real    (Kind=Kind(0.d0)), intent(out) :: XMAX, XSUM
        Integer, intent(out) :: NNanA, NNanB
        Real    (Kind=Kind(0.d0)) :: DIFF
        Integer :: I, J

        NNanA = merge(0, 1, Control_All_Finite_Mat(A, Ndim))
        NNanB = merge(0, 1, Control_All_Finite_Mat(B, Ndim))
        XMAX = 0.D0
        XSUM = 0.D0
        if (NNanA > 0 .or. NNanB > 0) return
        DO I = 1,Ndim
           DO J = 1,Ndim
              DIFF = ABS(A(I,J) - B(I,J))
              IF (DIFF.GT.XMAX) XMAX = DIFF
              XSUM = XSUM + DIFF
           ENDDO
        ENDDO
      End Subroutine Control_G_deviation

!--------------------------------------------------------------------
!> @brief
!> Second half of Control_PrecisionG, the precision guard of every stabilisation scheme: judges values reduced by the
!> scheme's variant (Control_G_deviation on the host, a device reduction in dev_stack_mod).
!> @details
!> XMAX = max |A-B| and XSUM = sum |A-B| over the Ndim x Ndim entries (entries that are NaN or Inf in A or B
!> excluded), NNanA / NNanB = number of entries of A (new G) / B (wrapped G) that are NaN or Inf. Same messages,
!> threshold (G_thresh: 10 or Unstable_threshold) and NCG / XMAXG / XMEANG bookkeeping as Control_PrecisionG, so the Precision Green lines of the
!> info file agree between the host and the device path.
!--------------------------------------------------------------------
      Subroutine Control_PrecisionG_vals(stat, XMAX, XSUM, NNanA, NNanB, Ndim)
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_UNSTABLE_MATRIX
        Implicit none
        Type(control_stats_t), intent(inout) :: stat

        Real    (Kind=Kind(0.d0)), intent(in) :: XMAX, XSUM
        Integer, intent(in) :: NNanA, NNanB, Ndim
        Real    (Kind=Kind(0.d0)) :: XMEAN
        Character (len=64) :: file1

        File1 = Tempering_folder(igroup)//"info"
        if (NNanA > 0 .or. NNanB > 0) then
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
          if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
          if (NNanA > 0) write(50,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          if (NNanA == 0) write(50,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          if (NNanA > 0) write(error_unit,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          if (NNanA == 0) write(error_unit,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        stat%NCG = stat%NCG + 1
        XMEAN = XSUM/(DBLE(Ndim)*DBLE(Ndim))   ! as COMPARE: Ndim*Ndim overflows a default integer for Ndim > 46340
        IF (XMAX  >  G_thresh) then
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
          if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(50,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(50,*) (stat%XmeanG+Xmean)/stat%ncg, " is the average deviation!"
          write(50,*) "This calculation is unstable and therefore aborted!!!"
          write(50,*)
          close(50)
          write(error_unit,*)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(error_unit,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(error_unit,*) (stat%XmeanG+Xmean)/stat%ncg, " is the average deviation!"
          write(error_unit,*) "This calculation is unstable and therefore aborted!!!"
          write(error_unit,*) 'Try with smaller Nwrap or dtau.'
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_UNSTABLE_MATRIX,__FILE__,__LINE__)
        endif
        IF (XMAX  >  stat%XMAXG) stat%XMAXG = XMAX
        stat%XMEANG = stat%XMEANG + XMEAN
      End Subroutine Control_PrecisionG_vals

      Subroutine Control_Precision_tau(stat, A,B,Ndim)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat

        Integer :: Ndim
        Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim), B(Ndim,Ndim)
        Real    (Kind=Kind(0.d0)) :: XMAX, XMEAN

        CALL COMPARE(A, B, XMAX, XMEAN)
        CALL Control_Precision_tau_vals(stat,XMAX, XMEAN)
      End Subroutine Control_Precision_tau

!--------------------------------------------------------------------
!> @brief
!> Books one comparison of the time-displaced pass: XMAX = max |A-B|, XMEAN = mean |A-B| over the entries, as COMPARE
!> returns them. A NaN or Inf in a time-displaced Green function makes the mean NaN or Inf: the run stops, as for the
!> equal-time one (CX9). Called by Control_Precision_tau and by TAU_M with the numbers
!> of the slot time_displaced (host: COMPARE, device: a device reduction).
!--------------------------------------------------------------------
      Subroutine Control_Precision_tau_vals(stat, XMAX, XMEAN)
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Implicit none
        Type(control_stats_t), intent(inout) :: stat

        Real    (Kind=Kind(0.d0)), intent(in) :: XMAX, XMEAN
        Integer :: unit_info

        if (.not. Control_Is_Finite(XMEAN)) then
          Open (newunit=unit_info, file=Tempering_folder(igroup)//"info", status="unknown", position="append")
          if (mpi_enabled) write(unit_info,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(unit_info,*) "Time-displaced Green function contains NaN or Inf, calculation is being aborted!"
          close(unit_info)
          if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
          write(error_unit,*) "Time-displaced Green function contains NaN or Inf, calculation is being aborted!"
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        stat%NCG_tau = stat%NCG_tau + 1
        IF (XMAX  >  stat%XMAX_tau) stat%XMAX_tau = XMAX
        stat%XMEAN_tau = stat%XMEAN_tau + XMEAN
      End Subroutine Control_Precision_tau_vals


!--------------------------------------------------------------------
!> @brief
!> True if the double precision number x is neither NaN nor Inf.
!> @details
!> The test reads the bit pattern: comparisons such as x /= x, x > y or ieee_is_nan(x) can be
!> folded to constants under -ffast-math / -ffinite-math-only, which silently disables a guard
!> written with them. Same routine as on the GPU line (fix/det-phase-underflow, 00ef78dd).
!--------------------------------------------------------------------
      Logical Function Control_Is_Finite(x)
        use iso_fortran_env, only: int64
        Implicit none
        Real (Kind=Kind(0.D0)), INTENT(IN) :: x
        Integer (Kind=int64), parameter :: expmask = int(z'7FF0000000000000', int64)
        Integer (Kind=int64) :: b
        b = transfer(x, b)
        Control_Is_Finite = ( iand(b, expmask) /= expmask )
      End Function Control_Is_Finite

!> True if no element of the complex matrix A(1:Ndim,1:Ndim) is NaN or Inf (bit-pattern test, see Control_Is_Finite),
!> checked column by column: Ndim*Ndim would overflow a default integer
!> for Ndim >= 46341 (KNOWN_ISSUES Z9), where the guard passed silently.
      Logical Function Control_All_Finite_Mat(A, Ndim)
        Implicit none
        Integer, INTENT(IN) :: Ndim
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: A(Ndim,Ndim)
        Integer :: j
        Control_All_Finite_Mat = .true.
        do j = 1, Ndim
           if ( .not. Control_All_Finite(A(1,j), Ndim) ) then
              Control_All_Finite_Mat = .false.
              return
           endif
        enddo
      End Function Control_All_Finite_Mat

!> True if no element of the complex array A(1:n) is NaN or Inf (bit-pattern test, see Control_Is_Finite)
      Logical Function Control_All_Finite(A, n)
        Implicit none
        Integer, INTENT(IN) :: n
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: A(n)
        Integer :: i
        Control_All_Finite = .true.
        do i = 1, n
           if ( .not. Control_Is_Finite(dble(A(i))) .or. .not. Control_Is_Finite(aimag(A(i))) ) then
              Control_All_Finite = .false.
              return
           endif
        enddo
      End Function Control_All_Finite

!--------------------------------------------------------------------
!> @brief
!> Aborts because the determinant phase is not a finite number of unit modulus.
!> @details
!> A NaN phase makes every Metropolis weight W = S0 T0 |Re(Phase R)/Re(Phase)| NaN: every
!> proposal is rejected, the Green function stays finite and the run ends with return code 0
!> (KNOWN_ISSUES.md, "Determinant phase underflow").
!--------------------------------------------------------------------
      Subroutine Control_Fail_Phase(Z, cause)
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z
        Character (len=*), INTENT(IN), optional :: cause   ! one more line, if the caller knows the reason
        Character (len=64) :: File1
        File1 = Tempering_folder(igroup)//"info"
        Open (Unit=50,file=file1, status="unknown", position="append")
        write(50,*)
        if (mpi_enabled) write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
        write(50,*) "Determinant phase is NaN or has |phase| /= 1: ", Z
        if (present(cause)) write(50,'(1X,A)') cause
        write(50,*) "Every Metropolis proposal would be rejected; calculation is being aborted!"
        write(50,*)
        close(50)
        write(error_unit,*)
        if (mpi_enabled) write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
        write(error_unit,*) "Determinant phase is NaN or has |phase| /= 1: ", Z
        if (present(cause)) write(error_unit,'(1X,A)') cause
        write(error_unit,*) "Every Metropolis proposal would be rejected; calculation is being aborted!"
        write(error_unit,*)
        CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      End Subroutine Control_Fail_Phase

!> Phase returned by a CGR: finite and of unit modulus
      Subroutine Control_Check_Phase(Z)
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z
        Real    (Kind=Kind(0.D0)) :: X
        if ( .not. Control_Is_Finite(dble(Z)) .or. .not. Control_Is_Finite(aimag(Z)) ) call Control_Fail_Phase(Z)
        X = ABS(Z)
        if ( X <= 0.5d0 .or. X >= 2.d0 ) call Control_Fail_Phase(Z)
      End Subroutine Control_Check_Phase

      Subroutine Control_PrecisionP(stat, Z,Z1)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        ! NaN guard on the bit pattern (comparisons with NaN are false and can be folded away under -ffast-math)
        if ( .not. Control_Is_Finite(dble(Z))  .or. .not. Control_Is_Finite(aimag(Z))  ) call Control_Fail_Phase(Z)
        if ( .not. Control_Is_Finite(dble(Z1)) .or. .not. Control_Is_Finite(aimag(Z1)) ) call Control_Fail_Phase(Z1)
        X = ABS(Z-Z1)
        if ( X > stat%XMAXP ) stat%XMAXP = X
      End Subroutine Control_PrecisionP


      Subroutine Control_PrecisionP_Glob(stat, Z,Z1)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > stat%XMAXP_Glob ) stat%XMAXP_Glob = X
        stat%XMEANP_Glob = stat%XMEANP_Glob + X
        stat%NC_Phase_GLob = stat%NC_Phase_GLob + 1
      End Subroutine Control_PrecisionP_Glob

      Subroutine Control_PrecisionP_HMC(stat, Z,Z1)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > stat%XMAXP_HMC ) stat%XMAXP_HMC = X
        stat%XMEANP_HMC = stat%XMEANP_HMC + X
        stat%NC_Phase_HMC = stat%NC_Phase_HMC + 1
      End Subroutine Control_PrecisionP_HMC

      Subroutine Control_PrecisionP_MALA(stat, Z,Z1)
        Implicit none
        Type(control_stats_t), intent(inout) :: stat
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > stat%XMAXP_MALA ) stat%XMAXP_MALA = X
        stat%XMEANP_MALA = stat%XMEANP_MALA + X
        stat%NC_Phase_MALA = stat%NC_Phase_MALA + 1
      End Subroutine Control_PrecisionP_MALA


      !> @brief Pool raw diagnostics in logical ID order before the existing rank reductions.
      !> @details Maxima take the largest value. Counts, sums and group calls are additive.
      Subroutine Control_summary(reports, totals)
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Implicit none
        Type(walker_report_t), intent(in) :: reports(:)
        Type(control_stats_t), intent(out) :: totals
        Integer :: i, first, slot, order(size(reports))

        If (size(reports)==0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        first = minval(reports%logical_id)
        order = 0
        Do i=1,size(reports)
           If (reports(i)%parameter_group/=reports(1)%parameter_group) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           slot = reports(i)%logical_id-first+1
           If (slot<1 .or. slot>size(order)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           If (order(slot)/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           order(slot) = i
        Enddo
        totals = reports(order(1))%stats
        Do i=2,size(reports)
           Associate (item => reports(order(i))%stats)
              totals%XMEANG = totals%XMEANG + item%XMEANG
              totals%XMAXG = max(totals%XMAXG,item%XMAXG)
              totals%XMAXP = max(totals%XMAXP,item%XMAXP)
              totals%Xmean_tau = totals%Xmean_tau + item%Xmean_tau
              totals%Xmax_tau = max(totals%Xmax_tau,item%Xmax_tau)
              totals%NCG = totals%NCG + item%NCG
              totals%NCG_tau = totals%NCG_tau + item%NCG_tau
              totals%NC_up = totals%NC_up + item%NC_up
              totals%ACC_up = totals%ACC_up + item%ACC_up
              totals%NC_eff_up = totals%NC_eff_up + item%NC_eff_up
              totals%ACC_eff_up = totals%ACC_eff_up + item%ACC_eff_up
              totals%NC_Glob_up = totals%NC_Glob_up + item%NC_Glob_up
              totals%ACC_Glob_up = totals%ACC_Glob_up + item%ACC_Glob_up
              totals%NC_HMC_up = totals%NC_HMC_up + item%NC_HMC_up
              totals%ACC_HMC_up = totals%ACC_HMC_up + item%ACC_HMC_up
              totals%NC_Temp_up = totals%NC_Temp_up + item%NC_Temp_up
              totals%ACC_Temp_up = totals%ACC_Temp_up + item%ACC_Temp_up
              totals%NC_MALA_up = totals%NC_MALA_up + item%NC_MALA_up
              totals%ACC_MALA_up = totals%ACC_MALA_up + item%ACC_MALA_up
              totals%XMAXP_Glob = max(totals%XMAXP_Glob,item%XMAXP_Glob)
              totals%XMEANP_Glob = totals%XMEANP_Glob + item%XMEANP_Glob
              totals%NC_Phase_GLob = totals%NC_Phase_GLob + item%NC_Phase_GLob
              totals%XMAXP_HMC = max(totals%XMAXP_HMC,item%XMAXP_HMC)
              totals%XMEANP_HMC = totals%XMEANP_HMC + item%XMEANP_HMC
              totals%NC_Phase_HMC = totals%NC_Phase_HMC + item%NC_Phase_HMC
              totals%XMAXP_MALA = max(totals%XMAXP_MALA,item%XMAXP_MALA)
              totals%XMEANP_MALA = totals%XMEANP_MALA + item%XMEANP_MALA
              totals%NC_Phase_MALA = totals%NC_Phase_MALA + item%NC_Phase_MALA
              totals%size_clust_Glob_up = totals%size_clust_Glob_up + item%size_clust_Glob_up
              totals%size_clust_Glob_ACC_up = totals%size_clust_Glob_ACC_up + item%size_clust_Glob_ACC_up
              totals%Force_max = max(totals%Force_max,item%Force_max)
              totals%Force_mean = totals%Force_mean + item%Force_mean
              totals%Force_Count = totals%Force_Count + item%Force_Count
              totals%Force_max_MALA_seq = max(totals%Force_max_MALA_seq,item%Force_max_MALA_seq)
              totals%Force_mean_MALA_seq = totals%Force_mean_MALA_seq + item%Force_mean_MALA_seq
              totals%Force_0_max_MALA_seq = max(totals%Force_0_max_MALA_seq,item%Force_0_max_MALA_seq)
              totals%Force_0_mean_MALA_seq = totals%Force_0_mean_MALA_seq + item%Force_0_mean_MALA_seq
              totals%Force_Count_MALA_seq = totals%Force_Count_MALA_seq + item%Force_Count_MALA_seq
              totals%Force_max_MALA_gtau = max(totals%Force_max_MALA_gtau,item%Force_max_MALA_gtau)
              totals%Force_mean_MALA_gtau = totals%Force_mean_MALA_gtau + item%Force_mean_MALA_gtau
              totals%Force_0_max_MALA_gtau = max(totals%Force_0_max_MALA_gtau,item%Force_0_max_MALA_gtau)
              totals%Force_0_mean_MALA_gtau = totals%Force_0_mean_MALA_gtau + item%Force_0_mean_MALA_gtau
              totals%Force_Count_MALA_gtau = totals%Force_Count_MALA_gtau + item%Force_Count_MALA_gtau
              totals%Force_max_MALA_global = max(totals%Force_max_MALA_global,item%Force_max_MALA_global)
              totals%Force_mean_MALA_global = totals%Force_mean_MALA_global + item%Force_mean_MALA_global
              totals%Force_0_max_MALA_global = max(totals%Force_0_max_MALA_global,item%Force_0_max_MALA_global)
              totals%Force_0_mean_MALA_global = totals%Force_0_mean_MALA_global + item%Force_0_mean_MALA_global
              totals%Force_Count_MALA_global = totals%Force_Count_MALA_global + item%Force_Count_MALA_global
              totals%group_slices = totals%group_slices + item%group_slices
              totals%group_measurements = totals%group_measurements + item%group_measurements
           End Associate
        Enddo
      End Subroutine Control_summary

      Subroutine Control_Print(totals, Group_Comm, Global_update_scheme, MALA, MALA_seq, MALA_gtau)
        Use comm_mod, only: comm_reduce_mean, comm_reduce_max, comm_reduce_sum, is_root, comm_world_rank, comm_size
        Implicit none
        Type(control_stats_t), intent(in) :: totals
        Type(control_stats_t) :: stat

        Integer, Intent(IN) :: Group_Comm
        Character (Len = 64), Intent(IN) :: Global_update_scheme
        Logical, intent(in) :: MALA, MALA_seq, MALA_gtau
                

        Character (len=64) :: file1
        Real (Kind=Kind(0.d0)) :: time_init
        Real (Kind=Kind(0.d0)) :: Time, Acc, Acc_eff, Acc_Glob, Acc_Temp, size_clust_Glob, size_clust_Glob_ACC, Acc_HMC
        Real (Kind=Kind(0.d0)) :: Acc_MALA
        Integer        :: igroup

        stat = totals
        igroup           = comm_world_rank()/comm_size(Group_Comm)

        ACC = 0.d0
        IF (stat%NC_up > 0 )  ACC = dble(stat%ACC_up)/dble(stat%NC_up)
        ACC_eff = 0.d0
        IF (stat%NC_eff_up > 0 )  ACC_eff = dble(stat%ACC_eff_up)/dble(stat%NC_eff_up)
        ACC_Glob = 0.d0
        size_clust_Glob = 0.d0
        size_clust_Glob_ACC = 0.d0
        IF (stat%NC_Glob_up    > 0 )  then
          ACC_Glob    = dble(stat%ACC_Glob_up)/dble(stat%NC_Glob_up)
          size_clust_Glob     = stat%size_clust_Glob_up     / dble( stat%NC_Glob_up)
          size_clust_Glob_ACC = Control_mean_per_move(stat%size_clust_Glob_ACC_up, stat%ACC_Glob_up)
        endif
        ACC_HMC = 0.d0
        IF (stat%NC_HMC_up    > 0 )  then
           ACC_HMC    = dble(stat%ACC_HMC_up)/dble(stat%NC_HMC_up)
        endif
        ACC_MALA = 0.d0
        IF (stat%NC_MALA_up    > 0 )  then
           ACC_MALA    = dble(stat%ACC_MALA_up)/dble(stat%NC_MALA_up)
        endif

        
        ACC_TEMP = 0.d0
        IF (stat%NC_Temp_up    > 0 )  ACC_Temp    = dble(stat%ACC_Temp_up)/dble(stat%NC_Temp_up)
        IF (stat%NC_Phase_GLob > 0 ) stat%XMEANP_Glob  = stat%XMEANP_Glob/dble(stat%NC_Phase_GLob)

        call system_clock(count_CPU_end)
        time = (count_CPU_end-count_CPU_start)/dble(count_rate)
        if (count_CPU_end .lt. count_CPU_start) time = (count_max+count_CPU_end-count_CPU_start)/dble(count_rate)
        time_init = (count_CPU_start-count_startup)/dble(count_rate)
        if (count_CPU_start .lt. count_startup) time_init = (count_max+count_CPU_start-count_startup)/dble(count_rate)
        If (str_to_upper(Global_update_scheme) == "LANGEVIN") stat%Force_mean =  stat%Force_mean/real(stat%Force_count,kind(0.d0))
        If (stat%Force_Count_MALA_seq > 0) then
           stat%Force_mean_MALA_seq   = stat%Force_mean_MALA_seq/real(stat%Force_Count_MALA_seq,kind(0.d0))
           stat%Force_0_mean_MALA_seq = stat%Force_0_mean_MALA_seq/real(stat%Force_Count_MALA_seq,kind(0.d0))
        endif
        If (stat%Force_Count_MALA_gtau > 0) then
           stat%Force_mean_MALA_gtau   = stat%Force_mean_MALA_gtau/real(stat%Force_Count_MALA_gtau,kind(0.d0))
           stat%Force_0_mean_MALA_gtau = stat%Force_0_mean_MALA_gtau/real(stat%Force_Count_MALA_gtau,kind(0.d0))
        endif
        If (stat%Force_Count_MALA_global > 0) then
           stat%Force_mean_MALA_global   = stat%Force_mean_MALA_global/real(stat%Force_Count_MALA_global,kind(0.d0))
           stat%Force_0_mean_MALA_global = stat%Force_0_mean_MALA_global/real(stat%Force_Count_MALA_global,kind(0.d0))
        endif
        
        ! Average/maximum over the ranks of the group (no-ops without MPI)
        If (str_to_upper(Global_update_scheme) == "LANGEVIN")  then
           Call comm_reduce_mean(stat%Force_mean, Group_Comm)
           Call comm_reduce_max(stat%Force_max, Group_Comm)
        endif
        ! Collectives are guarded by parameters, which are identical on all ranks.
        If (MALA_seq)  then
           Call comm_reduce_mean(stat%Force_mean_MALA_seq, Group_Comm)
           Call comm_reduce_max(stat%Force_max_MALA_seq, Group_Comm)
           Call comm_reduce_mean(stat%Force_0_mean_MALA_seq, Group_Comm)
           Call comm_reduce_max(stat%Force_0_max_MALA_seq, Group_Comm)
        endif
        If (MALA_gtau)  then
           Call comm_reduce_mean(stat%Force_mean_MALA_gtau, Group_Comm)
           Call comm_reduce_max(stat%Force_max_MALA_gtau, Group_Comm)
           Call comm_reduce_mean(stat%Force_0_mean_MALA_gtau, Group_Comm)
           Call comm_reduce_max(stat%Force_0_max_MALA_gtau, Group_Comm)
        endif
        If (MALA)  then
           Call comm_reduce_mean(stat%Force_mean_MALA_global, Group_Comm)
           Call comm_reduce_max(stat%Force_max_MALA_global, Group_Comm)
           Call comm_reduce_mean(stat%Force_0_mean_MALA_global, Group_Comm)
           Call comm_reduce_max(stat%Force_0_max_MALA_global, Group_Comm)
           Call comm_reduce_sum(stat%XMEANP_MALA, Group_Comm)
           Call comm_reduce_max(stat%XMAXP_MALA, Group_Comm)
           Call comm_reduce_sum(stat%NC_Phase_MALA, Group_Comm)
        endif
        If (str_to_upper(Global_update_scheme) == "HMC")  then
           Call comm_reduce_sum(stat%XMEANP_HMC, Group_Comm)
           Call comm_reduce_max(stat%XMAXP_HMC, Group_Comm)
           Call comm_reduce_sum(stat%NC_Phase_HMC, Group_Comm)
        endif
        Call comm_reduce_mean(ACC, Group_Comm)
        Call comm_reduce_mean(ACC_eff, Group_Comm)
        Call comm_reduce_mean(ACC_Glob, Group_Comm)
        Call comm_reduce_mean(ACC_HMC, Group_Comm)
        Call comm_reduce_mean(ACC_Temp, Group_Comm)
        Call comm_reduce_mean(ACC_MALA, Group_Comm)

        Call comm_reduce_mean(size_clust_Glob, Group_Comm)
        Call comm_reduce_mean(size_clust_Glob_ACC, Group_Comm)

        Call comm_reduce_mean(stat%XMEANG, Group_Comm)
        Call comm_reduce_mean(stat%XMEAN_tau, Group_Comm)

        Call comm_reduce_mean(stat%XMEANP_Glob, Group_Comm)

        Call comm_reduce_mean(Time, Group_Comm)
        Call comm_reduce_mean(time_init, Group_Comm)


        Call comm_reduce_max(stat%XMAXG, Group_Comm)
        Call comm_reduce_max(stat%XMAX_tau, Group_Comm)

        Call comm_reduce_max(stat%XMAXP, Group_Comm)

        Call comm_reduce_max(stat%XMAXP_GLOB, Group_Comm)

        Call comm_reduce_max(stat%XMAXP_HMC, Group_Comm)

        Call comm_reduce_max(stat%XMAXP_MALA, Group_Comm)


        File1 = Tempering_folder(igroup)//"info"

        If (is_root(Group_Comm)) then


           Open (Unit=50,file=file1, status="unknown", position="append")
           Write(50,*) '-------  Acceptance precision and timing  -------'
           If (stat%NCG > 0 ) then
              stat%XMEANG = stat%XMEANG/dble(stat%NCG)
              Write(50,*) ' Precision Green  Mean, Max : ', stat%XMEANG, stat%XMAXG
              Write(50,*) ' Precision Phase, Max       : ', stat%XMAXP
              If (stat%XMAXG > G_warn) then
                 Write(50,*) ' Warning: Precision Green Max above ', G_warn, &
                      &      ': the results may be unreliable. Try a smaller Nwrap or Dtau.'
                 Write(error_unit,*) 'Warning: Precision Green Max ', stat%XMAXG, ' above ', G_warn, &
                      &      ': the results may be unreliable. Try a smaller Nwrap or Dtau.'
              endif
           endif
           If ( stat%NCG_tau > 0 ) then
              stat%XMEAN_tau = stat%XMEAN_tau/dble(stat%NCG_tau)
              Write(50,*) ' Precision tau    Mean, Max : ', stat%XMEAN_tau, stat%XMAX_tau
           endif
           If ( stat%NC_up > 0 ) then
              Write(50,*) ' Acceptance                 : ', ACC
           Endif
           If ( stat%NC_eff_up > 0 ) then
              Write(50,*) ' Effective Acceptance       : ', ACC_eff
           Endif
           If (tempering_enabled) Write(50,*) ' Acceptance Tempering       : ', ACC_Temp
           If (ACC_Glob > 1.D-200 ) then
              Write(50,*) ' Glob Acceptance              : ', ACC_Glob
              Write(50,*) ' Glob Mean Phase diff         : ', stat%XMEANP_Glob
              Write(50,*) ' Glob Max  Phase diff         : ', stat%XMAXP_Glob
              Write(50,*) ' Glob Average cluster size         : ', size_clust_Glob
              Write(50,*) ' Glob Average accepted cluster size: ', size_clust_Glob_ACC
           endif
           if (str_to_upper(Global_update_scheme) == "LANGEVIN") &
                &  Write(50,*) ' Langevin         Mean, Max : ', stat%Force_mean,  stat%Force_max
           
           if ( stat%NC_Phase_HMC  > 0) Then
              Write(50,*) ' HMC Acceptance              : ', ACC_HMC
              Write(50,*) ' HMC Mean Phase diff          : ', stat%XMEANP_HMC/Real(stat%NC_Phase_HMC,kind=Kind(0.d0))
              Write(50,*) ' HMC Max  Phase diff          : ', stat%XMAXP_HMC
           Endif

           if (stat%Force_Count_MALA_seq > 0)   Then
              Write(50,*) ' Sequential MALA Force    Mean, Max : ', stat%Force_mean_MALA_seq,   stat%Force_max_MALA_seq
              Write(50,*) ' Sequential MALA Force_0  Mean, Max : ', stat%Force_0_mean_MALA_seq, stat%Force_0_max_MALA_seq
           Endif

           if (stat%Force_Count_MALA_gtau > 0)   Then
              Write(50,*) ' Global tau MALA Force   Mean, Max : ', stat%Force_mean_MALA_gtau,   stat%Force_max_MALA_gtau
              Write(50,*) ' Global tau MALA Force_0 Mean, Max : ', stat%Force_0_mean_MALA_gtau, stat%Force_0_max_MALA_gtau
           Endif

           if (stat%Force_Count_MALA_global > 0)   Then
              Write(50,*) ' Global MALA Force        Mean, Max : ', stat%Force_mean_MALA_global,    stat%Force_max_MALA_global
              Write(50,*) ' Global MALA Force_0      Mean, Max : ', stat%Force_0_mean_MALA_global,  stat%Force_0_max_MALA_global
              Write(50,*) ' Global Acceptance_MALA             : ', ACC_MALA
              Write(50,*) ' Global Mean Phase diff MALA        : ', stat%XMEANP_MALA/Real(stat%NC_Phase_MALA,kind=Kind(0.d0))
              Write(50,*) ' Global Max  Phase diff MALA        : ', stat%XMAXP_MALA
           Endif
           
           ! Both are elapsed (wall) seconds; the label of the second is kept for the scripts that read it
           If (count_startup >= 0) Write(50,*) ' Initialisation Time        : ', time_init
           Write(50,*) ' CPU Time                   : ', Time
           Close(50)
        endif

      end Subroutine Control_Print


      subroutine make_truncation(prog_truncation,cpu_max,count_bin_start,count_bin_end, group_comm, world)
      !!!!!!! Written by M. Bercx, edited by J. Schwab
      ! This subroutine checks if the conditions for a controlled termination of the program are met.
      ! The subroutine contains a hard-coded threshold (in unit of bins):
      ! if time_remain/time_bin_duration < threshold the program terminates.

      Use comm_mod, only: comm_reduce_mean, comm_bcast, comm_world

      logical, intent(out)                 :: prog_truncation
      real(kind=kind(0.d0)), intent(in)    :: cpu_max
      integer(kind=kind(0.d0)), intent(in) :: count_bin_start, count_bin_end
      integer, intent(in)                  :: group_comm
      logical, intent(in)                  :: world  !< decide over all ranks, also with PARALLEL_PARAMS
      real(kind=kind(0.d0))                :: count_alloc_end
      real(kind=kind(0.d0))                :: time_bin_duration,time_remain,bins_remain,threshold
      integer                              :: comm
      threshold = 1.5d0
      prog_truncation = .false.

      count_alloc_end   = count_CPU_start + cpu_max*3600*count_rate
      time_bin_duration = (count_bin_end-count_bin_start)/dble(count_rate)
      time_remain       = (count_alloc_end - count_bin_end)/dble(count_rate)
      if (count_bin_end .lt. count_bin_start) then ! the counter has wrapped around
         time_bin_duration = (count_max+count_bin_end-count_bin_start)/dble(count_rate)
         time_remain       = (count_alloc_end - count_bin_end-count_max)/dble(count_rate)
      endif
      bins_remain       = time_remain/time_bin_duration

      ! Average over the ranks (the group with PARALLEL_PARAMS, all ranks otherwise),
      ! so that all ranks take the same decision. No-op without MPI.
      if (parallel_params_enabled .and. .not.world) then
         comm = group_comm
      else
         comm = comm_world()
      endif
      call comm_reduce_mean(bins_remain, comm)
      call comm_bcast(bins_remain, comm)
      if (bins_remain .lt. threshold) prog_truncation = .true.
      end subroutine make_truncation

    end module control
