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

    use files_mod, only: str_to_upper
    Use MyMats, only: Compare
    use iso_fortran_env, only: output_unit, error_unit
    Implicit none

    real    (Kind=Kind(0.d0)), private, save :: XMEANG, XMAXG, XMAXP,  Xmean_tau, Xmax_tau
    !> Largest G deviation since the last Control_PrecisionG_window(reset=.true.): the feedback of the adaptive Nwrap
    !> (nwrap_adapt_mod). Read only by that module; no effect on the run otherwise.
    real    (Kind=Kind(0.d0)), private, save :: XMAXG_win = 0.d0
    Integer (Kind=Kind(0.d0)), private, save :: count_CPU_start,count_CPU_end,count_rate,count_max
    Integer          , private, save :: NCG, NCG_tau
    !> Abort threshold of the G precision check (max |G_wrapped - G_new|). Default 10 (upstream).
    !> The environment variable ALF_UNSTABLE_THRESHOLD (read in control_init) can lower it, so that a
    !> corrupted G (e.g. faulty hardware) stops the run at once instead of entering the data.
    real    (Kind=Kind(0.d0)), private, save :: G_thresh = 10.d0
    !> Control_Print warns (info file and stderr) when the largest G deviation of the run is above this value
    !> (KNOWN_ISSUES.md, M6); the run itself is not changed.
    real    (Kind=Kind(0.d0)), private, parameter :: G_warn = 1.d-3
    Integer (Kind=Kind(0.d0)) , private, save :: NC_up, ACC_up
    Integer (Kind=Kind(0.d0)) , private, save :: NC_eff_up, ACC_eff_up
    Integer (Kind=kind(0.d0)),  private, save :: NC_Glob_up, ACC_Glob_up
    Integer (Kind=kind(0.d0)),  private, save :: NC_HMC_up, ACC_HMC_up
    Integer (Kind=kind(0.d0)),  private, save :: NC_Temp_up, ACC_Temp_up
    Integer (Kind=kind(0.d0)),  private, save :: NC_MALA_up, ACC_MALA_up
    real    (Kind=Kind(0.d0)),  private, save :: XMAXP_Glob, XMEANP_Glob
    Integer (Kind=Kind(0.d0)),  private, save :: NC_Phase_GLob

    real    (Kind=Kind(0.d0)),  private, save :: XMAXP_HMC, XMEANP_HMC
    Integer (Kind=Kind(0.d0)),  private, save :: NC_Phase_HMC
    real    (Kind=Kind(0.d0)),  private, save :: XMAXP_MALA, XMEANP_MALA
    Integer (Kind=Kind(0.d0)),  private, save :: NC_Phase_MALA

    
    real    (Kind=Kind(0.d0)),  private, save :: size_clust_Glob_up, size_clust_Glob_ACC_up

    real    (Kind=Kind(0.d0)),  private, save :: Force_max, Force_mean
    Integer, private, save  :: Force_Count
    real    (Kind=Kind(0.d0)),  private, save :: Force_max_MALA_seq , Force_mean_MALA_seq
    real    (Kind=Kind(0.d0)),  private, save :: Force_0_max_MALA_seq, Force_0_mean_MALA_seq
    Integer, private, save  :: Force_Count_MALA_seq
    real    (Kind=Kind(0.d0)),  private, save :: Force_max_MALA_gtau, Force_mean_MALA_gtau
    real    (Kind=Kind(0.d0)),  private, save :: Force_0_max_MALA_gtau, Force_0_mean_MALA_gtau
    Integer, private, save  :: Force_Count_MALA_gtau
    real    (Kind=Kind(0.d0)),  private, save :: Force_max_MALA_global, Force_mean_MALA_global
    real    (Kind=Kind(0.d0)),  private, save :: Force_0_max_MALA_global, Force_0_mean_MALA_global
    Integer, private, save  :: Force_Count_MALA_global
#ifdef MPI
    Integer                  ,  private, save :: Ierr, Isize, Irank, irank_g, isize_g, igroup
#endif

    
    Contains

!--------------------------------------------------------------------
!> @brief
!> Reads ALF_UNSTABLE_THRESHOLD (optional, > 0) into the abort threshold of Control_PrecisionG.
!> @details
!> Unset or empty: the threshold stays 10. A non-positive or unparsable value ends the program with exit status 2.
!--------------------------------------------------------------------
      subroutine control_read_threshold()
        use runtime_error_mod, only: alf_exit
        Implicit none
        Character (len=64) :: v
        Integer :: l, st
        Real (Kind=Kind(0.d0)) :: x
        call get_environment_variable('ALF_UNSTABLE_THRESHOLD', v, l, st)
        if (st == 0 .and. l > 0) then
          read(v, *, iostat=st) x
          if (st == 0 .and. x > 0.d0) then
            G_thresh = x
          else
            write(error_unit,*) 'ALF_UNSTABLE_THRESHOLD not a positive number: ', trim(v)
            call alf_exit(2)
          endif
        endif
      end subroutine control_read_threshold

!--------------------------------------------------------------------
!> @brief
!> Largest Precision Green (max |G_wrapped - G_new|) since the last call with reset = .true.
!> @details Feedback of the adaptive Nwrap (nwrap_adapt_mod); host and device precision checks both enter it.
!> @param[in] reset start a new window after reading
!--------------------------------------------------------------------
      real (Kind=Kind(0.d0)) function Control_PrecisionG_window(reset) result(x)
        Implicit none
        Logical, intent(in) :: reset
        x = XMAXG_win
        if (reset) XMAXG_win = 0.d0
      end function Control_PrecisionG_window

      subroutine control_init(Group_Comm)
#ifdef MPI
        Use mpi
#endif
        Implicit none
        Integer       , INTENT(IN)               :: Group_Comm

        call control_read_threshold()
        XMEANG     = 0.d0
        XMEAN_tau  = 0.d0
        XMAXG      = 0.d0
        XMAX_tau   = 0.d0
        XMAXP      = 0.d0
        XMEANP_Glob= 0.d0
        XMAXP_Glob = 0.d0
        XMEANP_HMC = 0.d0
        XMAXP_HMC  = 0.d0
        XMEANP_MALA= 0.d0
        XMAXP_MALA = 0.d0

        
        NCG          = 0
        NCG_tau      = 0
        NC_up        = 0
        ACC_up       = 0
        NC_eff_up    = 0
        ACC_eff_up   = 0
        NC_Glob_up   = 0
        ACC_Glob_up  = 0
        NC_Phase_GLob= 0

        NC_Phase_HMC = 0
        NC_HMC_up    = 0
        ACC_HMC_up   = 0

        NC_Phase_MALA= 0
        NC_MALA_up   = 0
        ACC_MALA_up  = 0
        
        NC_Temp_up   = 0
        ACC_Temp_up  = 0

        size_clust_Glob_up    = 0.d0
        size_clust_Glob_ACC_up= 0.d0

        Force_max  = 0.d0
        Force_mean = 0.d0
        Force_count = 0

        Force_max_MALA_seq    = 0.d0
        Force_mean_MALA_seq   = 0.d0
        Force_0_max_MALA_seq  = 0.d0
        Force_0_mean_MALA_seq = 0.d0
        Force_Count_MALA_seq  = 0

        Force_max_MALA_gtau    = 0.d0
        Force_mean_MALA_gtau   = 0.d0
        Force_0_max_MALA_gtau  = 0.d0
        Force_0_mean_MALA_gtau = 0.d0
        Force_Count_MALA_gtau  = 0

        Force_max_MALA_global    = 0.d0
        Force_mean_MALA_global   = 0.d0
        Force_0_max_MALA_global  = 0.d0
        Force_0_mean_MALA_global = 0.d0
        Force_Count_MALA_global  = 0
        
#ifdef MPI
        CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
        CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
        call MPI_Comm_rank(Group_Comm, irank_g, ierr)
        call MPI_Comm_size(Group_Comm, isize_g, ierr)
        igroup           = irank/isize_g
#endif
        
        call system_clock(count_CPU_start,count_rate,count_max)
      end subroutine control_init


!-------------------------------------------------------------

      Subroutine Control_Langevin(Forces, Group_Comm)


        Implicit none
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Forces(:,:)
        Integer, Intent(IN) :: Group_Comm
        
        Integer :: n1,n2, n, nt 
        Real (Kind = Kind(0.d0) ) :: X

        ! Test for not a  number
        n1 =  size(Forces,1)
        n2 =  size(Forces,2)
        Force_count =  Force_count  + 1

        X = 0.d0
        do  n = 1,n1
           do nt =1,n2
              If ( abs( Real(Forces(n,nt),kind(0.d0))) >=  Force_max  ) &
                   &  Force_max = abs( Real(Forces(n,nt),kind(0.d0)))
              X  = X + abs( Real(Forces(n,nt),kind(0.d0)) )
           enddo
        enddo
        Force_mean = Force_mean  +  X/Real(n1*n2,Kind(0.d0)) 
        
      end Subroutine Control_Langevin

!-------------------------------------------------------------

      Subroutine Control_MALA_sequential(Force, force_0)

        Implicit none
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Force
        Real (Kind=Kind(0.d0)), Intent(In)     :: Force_0
        
        Force_Count_MALA_seq = Force_Count_MALA_seq + 1

        If ( abs( Real(Force,kind(0.d0))) >=  Force_max_MALA_seq  ) &
           &  Force_max_MALA_seq = abs( Real(Force,kind(0.d0)))
        If ( abs( Force_0) >=  Force_0_max_MALA_seq  ) &
           &  Force_0_max_MALA_seq = abs( Force_0)
        Force_mean_MALA_seq   = Force_mean_MALA_seq   + abs( Real(Force,kind(0.d0)))
        Force_0_mean_MALA_seq = Force_0_mean_MALA_seq + abs( Force_0)
        
      end Subroutine Control_MALA_sequential

!-------------------------------------------------------------

      Subroutine Control_MALA_Global(Forces, forces_0, flip_list)


        Implicit none
        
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
                 Force_Count_MALA_global = Force_Count_MALA_global + 1
                 If ( abs( Real(Forces(n,nt),kind(0.d0))) >=  Force_max_MALA_global  ) &
                   &  Force_max_MALA_global = abs( Real(Forces(n,nt),kind(0.d0)))
                 X  = X + abs( Real(Forces(n,nt),kind(0.d0)) )
                 If ( abs( Real(Forces_0(n,nt),kind(0.d0))) >=  Force_0_max_MALA_global  ) &
                   &  Force_0_max_MALA_global = abs( Real(Forces_0(n,nt),kind(0.d0)))
                 Y  = Y + abs( Real(Forces_0(n,nt),kind(0.d0)) )
              endif
           enddo
        enddo
        Force_mean_MALA_global   = Force_mean_MALA_global    +  X
        Force_0_mean_MALA_global = Force_0_mean_MALA_global  +  Y
        
      end Subroutine Control_MALA_Global

!-------------------------------------------------------------

      Subroutine Control_MALA_Global_tau(Forces, forces_0, flip_length)


        Implicit none
        
        Complex (Kind=Kind(0.d0)), Intent(In)  :: Forces(:)
        Real (Kind=Kind(0.d0)), Intent(In)     :: Forces_0(:)
        integer, intent(in) :: flip_length
        
        Integer :: n
        Real (Kind = Kind(0.d0) ) :: X, Y

        X  = 0.d0
        Y  = 0.d0
        do  n = 1,flip_length
           Force_Count_MALA_gtau = Force_Count_MALA_gtau + 1
           If ( abs( Real(Forces(n),kind(0.d0))) >=  Force_max_MALA_gtau  ) &
             &  Force_max_MALA_gtau = abs( Real(Forces(n),kind(0.d0)))
           X  = X + abs( Real(Forces(n),kind(0.d0)) )
           If ( abs( Real(Forces_0(n),kind(0.d0))) >=  Force_0_max_MALA_gtau  ) &
             &  Force_0_max_MALA_gtau = abs( Real(Forces_0(n),kind(0.d0)))
           Y  = Y + abs( Real(Forces_0(n),kind(0.d0)) )
        enddo
        Force_mean_MALA_gtau   = Force_mean_MALA_gtau    +  X
        Force_0_mean_MALA_gtau = Force_0_mean_MALA_gtau  +  Y
        
      end Subroutine Control_MALA_Global_tau

!-------------------------------------------------------------
      
      Subroutine Control_upgrade(toggle)
        Implicit none
        Logical :: toggle
        NC_up = NC_up + 1
        if (toggle) ACC_up = ACC_up + 1
      end Subroutine Control_upgrade

      Subroutine Control_upgrade_eff(toggle)
        Implicit none
        Logical :: toggle
        NC_eff_up = NC_eff_up + 1
        if (toggle) ACC_eff_up = ACC_eff_up + 1
      end Subroutine Control_upgrade_eff

      Subroutine Control_upgrade_Temp(toggle)
        Implicit none
        Logical :: toggle
        NC_Temp_up  =  NC_Temp_up    +  1
        if (toggle)  ACC_Temp_up  = ACC_Temp_up + 1
      end Subroutine Control_upgrade_Temp

      Subroutine Control_upgrade_Glob(toggle,size_clust)
        Implicit none
        Logical :: toggle
        Real (Kind=Kind(0.d0)), intent(in) :: size_clust
        NC_Glob_up = NC_Glob_up + 1
        size_clust_Glob_up = size_clust_Glob_up + size_clust
        if (toggle) then
          ACC_Glob_up = ACC_Glob_up + 1
          size_clust_Glob_ACC_up = size_clust_Glob_ACC_up + size_clust
        endif
      end Subroutine Control_upgrade_Glob

      Subroutine Control_upgrade_HMC(toggle)
        Implicit none
        Logical :: toggle
        NC_HMC_up = NC_HMC_up + 1
        if (toggle) then
           ACC_HMC_up = ACC_HMC_up + 1
        endif
      end Subroutine Control_upgrade_HMC

      Subroutine Control_upgrade_MALA(toggle)
        Implicit none
        Logical :: toggle
        NC_MALA_up = NC_MALA_up + 1
        if (toggle) then
           ACC_MALA_up = ACC_MALA_up + 1
        endif
      end Subroutine Control_upgrade_MALA


      Subroutine Control_PrecisionG(A,B,Ndim)
#ifdef MPI
        Use mpi
#endif
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_UNSTABLE_MATRIX
        Implicit none

        Integer :: Ndim
        Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim), B(Ndim,Ndim)
        Real    (Kind=Kind(0.d0)) :: XMAX, XMEAN
        Character (len=64) :: file1 

        ! bit-pattern test: any(A /= A) is folded to .false. under -ffast-math (KNOWN_ISSUES.md, H1)
        if (.not. Control_All_Finite_Mat(A, Ndim)) then
#if defined(TEMPERING) 
          write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
          File1 = "info"
#endif
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
#ifdef MPI
          write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(50,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
#ifdef MPI
          write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(error_unit,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        if (.not. Control_All_Finite_Mat(B, Ndim)) then
#if defined(TEMPERING) 
          write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
          File1 = "info"
#endif
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
#ifdef MPI
          write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(50,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
#ifdef MPI
          write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(error_unit,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        NCG = NCG + 1
        CALL COMPARE(A, B, XMAX, XMEAN)
        IF (XMAX  >  G_thresh) then
#if defined(TEMPERING) 
          write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
          File1 = "info"
#endif
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
#ifdef MPI
          write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(50,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(50,*) (XmeanG+Xmean)/ncg, " is the average deviation!"
          write(50,*) "This calculation is unstable and therefore aborted!!!"
          write(50,*)
          close(50)
          write(error_unit,*)
#ifdef MPI
          write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(error_unit,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(error_unit,*) (XmeanG+Xmean)/ncg, " is the average deviation!"
          write(error_unit,*) "This calculation is unstable and therefore aborted!!!"
          write(error_unit,*) 'Try with smaller Nwrap or dtau.'
          write(error_unit,*)
          
          CALL Terminate_on_error(ERROR_UNSTABLE_MATRIX,__FILE__,__LINE__)
          
        endif
        IF (XMAX  >  XMAXG) XMAXG = XMAX
        IF (XMAX  >  XMAXG_win) XMAXG_win = XMAX
        XMEANG = XMEANG + XMEAN
      End Subroutine Control_PrecisionG

#ifdef ALF_GPU
!--------------------------------------------------------------------
!> @brief
!> Second half of Control_PrecisionG for values already reduced on the device (gpu_stab_mod).
!> @details
!> XMAX = max |A-B| and XSUM = sum |A-B| over the Ndim x Ndim entries (entries that are NaN or Inf in A or B
!> excluded), NNanA / NNanB = number of entries of A (new G) / B (wrapped G) that are NaN or Inf. Same messages,
!> threshold (G_thresh: 10 or ALF_UNSTABLE_THRESHOLD) and NCG / XMAXG / XMEANG bookkeeping as Control_PrecisionG, so the Precision Green lines of the
!> info file agree between the host and the device path.
!--------------------------------------------------------------------
      Subroutine Control_PrecisionG_vals(XMAX, XSUM, NNanA, NNanB, Ndim)
#ifdef MPI
        Use mpi
#endif
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_UNSTABLE_MATRIX
        Implicit none

        Real    (Kind=Kind(0.d0)), intent(in) :: XMAX, XSUM
        Integer, intent(in) :: NNanA, NNanB, Ndim
        Real    (Kind=Kind(0.d0)) :: XMEAN
        Character (len=64) :: file1

#if defined(TEMPERING)
        write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
        File1 = "info"
#endif
        if (NNanA > 0 .or. NNanB > 0) then
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
#ifdef MPI
          write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          if (NNanA > 0) write(50,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          if (NNanA == 0) write(50,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(50,*)
          close(50)
          write(error_unit,*)
#ifdef MPI
          write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          if (NNanA > 0) write(error_unit,*) "Green function A contains NaN or Inf, calculation is being aborted!"
          if (NNanA == 0) write(error_unit,*) "Green function B contains NaN or Inf, calculation is being aborted!"
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        NCG = NCG + 1
        XMEAN = XSUM/DBLE(Ndim*Ndim)
        IF (XMAX  >  G_thresh) then
          Open (Unit=50,file=file1, status="unknown", position="append")
          write(50,*)
#ifdef MPI
          write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(50,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(50,*) (XmeanG+Xmean)/ncg, " is the average deviation!"
          write(50,*) "This calculation is unstable and therefore aborted!!!"
          write(50,*)
          close(50)
          write(error_unit,*)
#ifdef MPI
          write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
          write(error_unit,*) XMAX, " is exceeding the threshold of ", G_thresh, " for G difference!"
          write(error_unit,*) (XmeanG+Xmean)/ncg, " is the average deviation!"
          write(error_unit,*) "This calculation is unstable and therefore aborted!!!"
          write(error_unit,*) 'Try with smaller Nwrap or dtau.'
          write(error_unit,*)
          CALL Terminate_on_error(ERROR_UNSTABLE_MATRIX,__FILE__,__LINE__)
        endif
        IF (XMAX  >  XMAXG) XMAXG = XMAX
        IF (XMAX  >  XMAXG_win) XMAXG_win = XMAX
        XMEANG = XMEANG + XMEAN
      End Subroutine Control_PrecisionG_vals
#endif

      Subroutine Control_Precision_tau(A,B,Ndim)
        Implicit none

        Integer :: Ndim
        Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim), B(Ndim,Ndim)
        Real    (Kind=Kind(0.d0)) :: XMAX, XMEAN

        NCG_tau = NCG_tau + 1
        CALL COMPARE(A, B, XMAX, XMEAN)
        IF (XMAX  >  XMAX_tau) XMAX_tau = XMAX
        XMEAN_tau = XMEAN_tau + XMEAN
      End Subroutine Control_Precision_tau


#ifdef ALF_GPU
!--------------------------------------------------------------------
!> @brief
!> Control_Precision_tau for values already reduced on the device (gpu_tau_mod).
!> @details
!> XMAX = max |A-B|,
!> XSUM = sum |A-B| over the Ndim x Ndim entries (entries that are NaN in A or B are excluded from both), NNanA, NNanB = number
!> of NaN entries of A and B.  Same bookkeeping as Control_Precision_tau; as COMPARE, a NaN entry makes the mean NaN
!> (Control_Precision_tau does not abort on NaN either).
!--------------------------------------------------------------------
      Subroutine Control_Precision_tau_vals(XMAX, XSUM, NNanA, NNanB, Ndim)
        Use iso_fortran_env, only: int64
        Implicit none

        Real    (Kind=Kind(0.d0)), intent(in) :: XMAX, XSUM
        Integer, intent(in) :: NNanA, NNanB, Ndim
        Real    (Kind=Kind(0.d0)) :: XMEAN

        NCG_tau = NCG_tau + 1
        XMEAN = XSUM/DBLE(Ndim*Ndim)
        if (NNanA > 0 .or. NNanB > 0) XMEAN = transfer(9221120237041090560_int64, 0.d0)
        IF (XMAX  >  XMAX_tau) XMAX_tau = XMAX
        XMEAN_tau = XMEAN_tau + XMEAN
      End Subroutine Control_Precision_tau_vals
#endif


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
      Subroutine Control_Fail_Phase(Z)
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z
        Character (len=64) :: File1
#if defined(TEMPERING)
        write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
        File1 = "info"
#endif
        Open (Unit=50,file=file1, status="unknown", position="append")
        write(50,*)
#ifdef MPI
        write(50,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
        write(50,*) "Determinant phase is NaN or has |phase| /= 1: ", Z
        write(50,*) "Every Metropolis proposal would be rejected; calculation is being aborted!"
        write(50,*)
        close(50)
        write(error_unit,*)
#ifdef MPI
        write(error_unit,*) "Task", Irank_g, "of group", igroup, "reports:"
#endif
        write(error_unit,*) "Determinant phase is NaN or has |phase| /= 1: ", Z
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

      Subroutine Control_PrecisionP(Z,Z1)
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        ! NaN guard on the bit pattern (comparisons with NaN are false and can be folded away under -ffast-math)
        if ( .not. Control_Is_Finite(dble(Z))  .or. .not. Control_Is_Finite(aimag(Z))  ) call Control_Fail_Phase(Z)
        if ( .not. Control_Is_Finite(dble(Z1)) .or. .not. Control_Is_Finite(aimag(Z1)) ) call Control_Fail_Phase(Z1)
        X = ABS(Z-Z1)
        if ( X > XMAXP ) XMAXP = X
      End Subroutine Control_PrecisionP


      Subroutine Control_PrecisionP_Glob(Z,Z1)
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > XMAXP_Glob ) XMAXP_Glob = X
        XMEANP_Glob = XMEANP_Glob + X
        NC_Phase_GLob = NC_Phase_GLob + 1
      End Subroutine Control_PrecisionP_Glob

      Subroutine Control_PrecisionP_HMC(Z,Z1)
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > XMAXP_HMC ) XMAXP_HMC = X
        XMEANP_HMC = XMEANP_HMC + X
        NC_Phase_HMC = NC_Phase_HMC + 1
      End Subroutine Control_PrecisionP_HMC

      Subroutine Control_PrecisionP_MALA(Z,Z1)
        Implicit none
        Complex (Kind=Kind(0.D0)), INTENT(IN) :: Z,Z1
        Real    (Kind=Kind(0.D0)) :: X
        X = ABS(Z-Z1)
        if ( X > XMAXP_MALA ) XMAXP_MALA = X
        XMEANP_MALA = XMEANP_MALA + X
        NC_Phase_MALA = NC_Phase_MALA + 1
      End Subroutine Control_PrecisionP_MALA


      Subroutine Control_Print(Group_Comm, Global_update_scheme, MALA, MALA_seq, MALA_gtau)
        Use comm_mod, only: comm_reduce_mean, comm_reduce_max, comm_reduce_sum, is_root, comm_world_rank, comm_size
        Implicit none

        Integer, Intent(IN) :: Group_Comm
        Character (Len = 64), Intent(IN) :: Global_update_scheme
        Logical, intent(in) :: MALA, MALA_seq, MALA_gtau
                

        Character (len=64) :: file1
        Real (Kind=Kind(0.d0)) :: Time, Acc, Acc_eff, Acc_Glob, Acc_Temp, size_clust_Glob, size_clust_Glob_ACC, Acc_HMC
        Real (Kind=Kind(0.d0)) :: Acc_MALA
#if defined(TEMPERING)
        Integer        :: igroup

        igroup           = comm_world_rank()/comm_size(Group_Comm)
#endif

        ACC = 0.d0
        IF (NC_up > 0 )  ACC = dble(ACC_up)/dble(NC_up)
        ACC_eff = 0.d0
        IF (NC_eff_up > 0 )  ACC_eff = dble(ACC_eff_up)/dble(NC_eff_up)
        ACC_Glob = 0.d0
        size_clust_Glob = 0.d0
        size_clust_Glob_ACC = 0.d0
        IF (NC_Glob_up    > 0 )  then
          ACC_Glob    = dble(ACC_Glob_up)/dble(NC_Glob_up)
          size_clust_Glob     = size_clust_Glob_up     / dble( NC_Glob_up)
          size_clust_Glob_ACC = size_clust_Glob_ACC_up / dble(ACC_Glob_up)
        endif
        ACC_HMC = 0.d0
        IF (NC_HMC_up    > 0 )  then
           ACC_HMC    = dble(ACC_HMC_up)/dble(NC_HMC_up)
        endif
        ACC_MALA = 0.d0
        IF (NC_MALA_up    > 0 )  then
           ACC_MALA    = dble(ACC_MALA_up)/dble(NC_MALA_up)
        endif

        
        ACC_TEMP = 0.d0
        IF (NC_Temp_up    > 0 )  ACC_Temp    = dble(ACC_Temp_up)/dble(NC_Temp_up)
        IF (NC_Phase_GLob > 0 ) XMEANP_Glob  = XMEANP_Glob/dble(NC_Phase_GLob)

        call system_clock(count_CPU_end)
        time = (count_CPU_end-count_CPU_start)/dble(count_rate)
        if (count_CPU_end .lt. count_CPU_start) time = (count_max+count_CPU_end-count_CPU_start)/dble(count_rate)
        If (str_to_upper(Global_update_scheme) == "LANGEVIN") Force_mean =  Force_mean/real(Force_count,kind(0.d0))
        If (Force_Count_MALA_seq > 0) then
           Force_mean_MALA_seq   = Force_mean_MALA_seq/real(Force_Count_MALA_seq,kind(0.d0))
           Force_0_mean_MALA_seq = Force_0_mean_MALA_seq/real(Force_Count_MALA_seq,kind(0.d0))
        endif
        If (Force_Count_MALA_gtau > 0) then
           Force_mean_MALA_gtau   = Force_mean_MALA_gtau/real(Force_Count_MALA_gtau,kind(0.d0))
           Force_0_mean_MALA_gtau = Force_0_mean_MALA_gtau/real(Force_Count_MALA_gtau,kind(0.d0))
        endif
        If (Force_Count_MALA_global > 0) then
           Force_mean_MALA_global   = Force_mean_MALA_global/real(Force_Count_MALA_global,kind(0.d0))
           Force_0_mean_MALA_global = Force_0_mean_MALA_global/real(Force_Count_MALA_global,kind(0.d0))
        endif
        
        ! Average/maximum over the ranks of the group (no-ops without MPI)
        If (str_to_upper(Global_update_scheme) == "LANGEVIN")  then
           Call comm_reduce_mean(Force_mean, Group_Comm)
           Call comm_reduce_max(Force_max, Group_Comm)
        endif
        ! Collectives are guarded by parameters, which are identical on all ranks.
        If (MALA_seq)  then
           Call comm_reduce_mean(Force_mean_MALA_seq, Group_Comm)
           Call comm_reduce_max(Force_max_MALA_seq, Group_Comm)
           Call comm_reduce_mean(Force_0_mean_MALA_seq, Group_Comm)
           Call comm_reduce_max(Force_0_max_MALA_seq, Group_Comm)
        endif
        If (MALA_gtau)  then
           Call comm_reduce_mean(Force_mean_MALA_gtau, Group_Comm)
           Call comm_reduce_max(Force_max_MALA_gtau, Group_Comm)
           Call comm_reduce_mean(Force_0_mean_MALA_gtau, Group_Comm)
           Call comm_reduce_max(Force_0_max_MALA_gtau, Group_Comm)
        endif
        If (MALA)  then
           Call comm_reduce_mean(Force_mean_MALA_global, Group_Comm)
           Call comm_reduce_max(Force_max_MALA_global, Group_Comm)
           Call comm_reduce_mean(Force_0_mean_MALA_global, Group_Comm)
           Call comm_reduce_max(Force_0_max_MALA_global, Group_Comm)
           Call comm_reduce_sum(XMEANP_MALA, Group_Comm)
           Call comm_reduce_max(XMAXP_MALA, Group_Comm)
           Call comm_reduce_sum(NC_Phase_MALA, Group_Comm)
        endif
        If (str_to_upper(Global_update_scheme) == "HMC")  then
           Call comm_reduce_sum(XMEANP_HMC, Group_Comm)
           Call comm_reduce_max(XMAXP_HMC, Group_Comm)
           Call comm_reduce_sum(NC_Phase_HMC, Group_Comm)
        endif
        Call comm_reduce_mean(ACC, Group_Comm)
        Call comm_reduce_mean(ACC_eff, Group_Comm)
        Call comm_reduce_mean(ACC_Glob, Group_Comm)
        Call comm_reduce_mean(ACC_HMC, Group_Comm)
        Call comm_reduce_mean(ACC_Temp, Group_Comm)
        Call comm_reduce_mean(ACC_MALA, Group_Comm)

        Call comm_reduce_mean(size_clust_Glob, Group_Comm)
        Call comm_reduce_mean(size_clust_Glob_ACC, Group_Comm)

        Call comm_reduce_mean(XMEANG, Group_Comm)
        Call comm_reduce_mean(XMEAN_tau, Group_Comm)

        Call comm_reduce_mean(XMEANP_Glob, Group_Comm)

        Call comm_reduce_mean(Time, Group_Comm)


        Call comm_reduce_max(XMAXG, Group_Comm)
        Call comm_reduce_max(XMAX_tau, Group_Comm)

        Call comm_reduce_max(XMAXP, Group_Comm)

        Call comm_reduce_max(XMAXP_GLOB, Group_Comm)

        Call comm_reduce_max(XMAXP_HMC, Group_Comm)

        Call comm_reduce_max(XMAXP_MALA, Group_Comm)


#if defined(TEMPERING)
        write(File1,'(A,I0,A)') "Temp_",igroup,"/info"
#else
        File1 = "info"
#endif

        If (is_root(Group_Comm)) then


           Open (Unit=50,file=file1, status="unknown", position="append")
           Write(50,*) '-------  Acceptance precision and timing  -------'
           If (NCG > 0 ) then
              XMEANG = XMEANG/dble(NCG)
              Write(50,*) ' Precision Green  Mean, Max : ', XMEANG, XMAXG
              Write(50,*) ' Precision Phase, Max       : ', XMAXP
              If (XMAXG > G_warn) then
                 Write(50,*) ' Warning: Precision Green Max above ', G_warn, &
                      &      ': the results may be unreliable. Try a smaller Nwrap or Dtau.'
                 Write(error_unit,*) 'Warning: Precision Green Max ', XMAXG, ' above ', G_warn, &
                      &      ': the results may be unreliable. Try a smaller Nwrap or Dtau.'
              endif
           endif
           If ( NCG_tau > 0 ) then
              XMEAN_tau = XMEAN_tau/dble(NCG_tau)
              Write(50,*) ' Precision tau    Mean, Max : ', XMEAN_tau, XMAX_tau
           endif
           If ( NC_up > 0 ) then
              Write(50,*) ' Acceptance                 : ', ACC
           Endif
           If ( NC_eff_up > 0 ) then
              Write(50,*) ' Effective Acceptance       : ', ACC_eff
           Endif
#if defined(TEMPERING)
           Write(50,*) ' Acceptance Tempering       : ', ACC_Temp
#endif
           If (ACC_Glob > 1.D-200 ) then
              Write(50,*) ' Glob Acceptance              : ', ACC_Glob
              Write(50,*) ' Glob Mean Phase diff         : ', XMEANP_Glob
              Write(50,*) ' Glob Max  Phase diff         : ', XMAXP_Glob
              Write(50,*) ' Glob Average cluster size         : ', size_clust_Glob
              Write(50,*) ' Glob Average accepted cluster size: ', size_clust_Glob_ACC
           endif
           if (str_to_upper(Global_update_scheme) == "LANGEVIN") &
                &  Write(50,*) ' Langevin         Mean, Max : ', Force_mean,  Force_max
           
           if ( NC_Phase_HMC  > 0) Then
              Write(50,*) ' HMC Acceptance              : ', ACC_HMC
              Write(50,*) ' HMC Mean Phase diff          : ', XMEANP_HMC/Real(NC_Phase_HMC,kind=Kind(0.d0))
              Write(50,*) ' HMC Max  Phase diff          : ', XMAXP_HMC
           Endif

           if (Force_Count_MALA_seq > 0)   Then
              Write(50,*) ' Sequential MALA Force    Mean, Max : ', Force_mean_MALA_seq,   Force_max_MALA_seq
              Write(50,*) ' Sequential MALA Force_0  Mean, Max : ', Force_0_mean_MALA_seq, Force_0_max_MALA_seq
           Endif

           if (Force_Count_MALA_gtau > 0)   Then
              Write(50,*) ' Global tau MALA Force   Mean, Max : ', Force_mean_MALA_gtau,   Force_max_MALA_gtau
              Write(50,*) ' Global tau MALA Force_0 Mean, Max : ', Force_0_mean_MALA_gtau, Force_0_max_MALA_gtau
           Endif

           if (Force_Count_MALA_global > 0)   Then
              Write(50,*) ' Global MALA Force        Mean, Max : ', Force_mean_MALA_global,    Force_max_MALA_global
              Write(50,*) ' Global MALA Force_0      Mean, Max : ', Force_0_mean_MALA_global,  Force_0_max_MALA_global
              Write(50,*) ' Global Acceptance_MALA             : ', ACC_MALA
              Write(50,*) ' Global Mean Phase diff MALA        : ', XMEANP_MALA/Real(NC_Phase_MALA,kind=Kind(0.d0))
              Write(50,*) ' Global Max  Phase diff MALA        : ', XMAXP_MALA
           Endif
           
           Write(50,*) ' CPU Time                   : ', Time
           Close(50)
        endif

      end Subroutine Control_Print


      subroutine make_truncation(prog_truncation,cpu_max,count_bin_start,count_bin_end, group_comm)
      !!!!!!! Written by M. Bercx, edited by J. Schwab
      ! This subroutine checks if the conditions for a controlled termination of the program are met.
      ! The subroutine contains a hard-coded threshold (in unit of bins):
      ! if time_remain/time_bin_duration < threshold the program terminates.

      Use comm_mod, only: comm_reduce_mean, comm_bcast, comm_world

      logical, intent(out)                 :: prog_truncation
      real(kind=kind(0.d0)), intent(in)    :: cpu_max
      integer(kind=kind(0.d0)), intent(in) :: count_bin_start, count_bin_end
      integer, intent(in)                  :: group_comm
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
#ifdef PARALLEL_PARAMS
      comm = group_comm
#else
      comm = comm_world()
#endif
      call comm_reduce_mean(bins_remain, comm)
      call comm_bcast(bins_remain, comm)
      if (bins_remain .lt. threshold) prog_truncation = .true.
      end subroutine make_truncation

    end module control
