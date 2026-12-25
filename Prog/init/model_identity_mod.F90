!  Copyright (C) 2026 The ALF project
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
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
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

!> @brief Model identity of a run (#373): the inputs that decide whether another run may continue its checkpoint.
!> @details The text holds the dimensions, every parameter of the Hamiltonian, the run-time settings that enter
!> the updates, the tempering schedule and a digest of the operators. NOTES of #373 list what is left out.
Module model_identity_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use identity_text_mod, only: Identity_add
  Use fs_mod, only: Digest_start, Digest_add
  Use flavour_symmetry_mod, only: Flavour_is_derived
  Use Hamiltonian_main, only: ham, Op_V, Op_T, WF_L, WF_R, Calc_Fl, Ndim, N_FL, N_SUN, Ltrot, Thtrot, Projector, Symm
  Use program_variant_mod, only: tempering_enabled, parallel_params_enabled
  Use QMC_runtime_var, only: get_Nwrap, get_Ltau, get_sequential, get_Propose_S0, get_Global_moves, get_N_Global, &
       & get_Global_tau_moves, get_N_Global_tau, get_Nt_sequential_start, get_Nt_sequential_end, get_Langevin, &
       & get_HMC, get_Leapfrog_steps, get_N_HMC_sweeps, get_Delta_t_Langevin_HMC, get_Max_Force, get_Amplitude, &
       & get_Global_MALA_moves, get_Sequential_MALA, get_N_Global_MALA_sweeps, get_N_Global_tau_MALA, &
       & get_Global_tau_MALA_moves, get_MAX_Force_MALA_global, get_Max_Force_MALA_global_tau, &
       & get_Max_Force_MALA_sequential, get_Delta_t_MALA_sequential, get_Delta_t_MALA_global_tau, &
       & get_Delta_t_MALA_global, get_mpi_per_parameter_set
  Use tempering_mod, only: get_N_exchange_steps, get_N_Tempering_frequency, get_Tempering_calc_det
  Implicit none
  Private
  Public :: Build_model_id

Contains

  !> @brief Call after Setup_model. ok is false if the Hamiltonian does not describe itself.
  Subroutine Build_model_id(text,ok)
    Character(:), allocatable, intent(out) :: text
    Logical, intent(out) :: ok
    Character(:), allocatable :: parameters
    Character(16) :: hex
    Integer :: i

    Call ham%model_identity(parameters,ok)
    If (.not.ok) then
       text = ''
       return
    Endif
    text = 'ALF-model/1'//new_line('a')//parameters
    Call Identity_add(text,'dims',[Ndim, N_SUN, N_FL, Ltrot, size(Op_V,1), size(Op_T,1), Thtrot])
    Call Identity_add(text,'projector',Projector)
    Call Identity_add(text,'symm',Symm)
    Do i = 1, size(Calc_Fl)
       Call Identity_add(text,'calc_fl',Calc_Fl(i) .or. Flavour_is_derived(i))   ! what the model asked for: a run may change between CPU and GPU
    Enddo

    Call Add_update_settings(text)
    If (tempering_enabled) then
       ! A PARALLEL_PARAMS build has the same settings but never exchanges configurations.
       Call Identity_add(text,'t:parallel_params',parallel_params_enabled)
       Call Identity_add(text,'t:n_exchange_steps',get_N_exchange_steps())
       Call Identity_add(text,'t:n_tempering_frequency',get_N_Tempering_frequency())
       Call Identity_add(text,'t:tempering_calc_det',get_Tempering_calc_det())
       Call Identity_add(text,'t:mpi_per_parameter_set',get_mpi_per_parameter_set())
    Endif
    Write(hex,'(z16.16)') Operator_digest()
    text = text//'ops='//hex//new_line('a')
  End Subroutine Build_model_id

  !> @brief &VAR_QMC: the switches, and the settings of the update schemes they turn on. Settings of an
  !> inactive scheme do not move the chain and stay out.
  Subroutine Add_update_settings(text)
    Character(:), allocatable, intent(inout) :: text
    Logical :: continuous_force

    Call Identity_add(text,'q:nwrap',get_Nwrap())
    Call Identity_add(text,'q:sequential',get_sequential())
    Call Identity_add(text,'q:global_moves',get_Global_moves())
    Call Identity_add(text,'q:langevin',get_Langevin())
    Call Identity_add(text,'q:hmc',get_HMC())
    Call Identity_add(text,'q:global_mala_moves',get_Global_MALA_moves())
    If (get_Global_moves()) Call Identity_add(text,'q:n_global',get_N_Global())
    ! The sweep and everything inside it
    If (get_sequential()) then
       Call Identity_add(text,'q:propose_s0',get_Propose_S0())
       Call Identity_add(text,'q:nt_sequential',[get_Nt_sequential_start(), get_Nt_sequential_end()])
       Call Identity_add(text,'q:global_tau_moves',get_Global_tau_moves())
       If (get_Global_tau_moves()) Call Identity_add(text,'q:n_global_tau',get_N_Global_tau())
       Call Identity_add(text,'q:sequential_mala',get_Sequential_MALA())
       If (get_Sequential_MALA()) then
          Call Identity_add(text,'q:max_force_mala_sequential',get_Max_Force_MALA_sequential())
          Call Identity_add(text,'q:delta_t_mala_sequential',get_Delta_t_MALA_sequential())
       Endif
       Call Identity_add(text,'q:global_tau_mala_moves',get_Global_tau_MALA_moves())
       If (get_Global_tau_MALA_moves()) then
          Call Identity_add(text,'q:n_global_tau_mala',get_N_Global_tau_MALA())
          Call Identity_add(text,'q:max_force_mala_global_tau',get_Max_Force_MALA_global_tau())
          Call Identity_add(text,'q:delta_t_mala_global_tau',get_Delta_t_MALA_global_tau())
       Endif
    Endif
    ! Amplitude is the proposal width of the field types 3 and 4
    If ((get_sequential() .or. get_Global_moves()) .and. Has_real_fields()) &
         & Call Identity_add(text,'q:amplitude',get_Amplitude())
    If (get_Langevin() .or. get_HMC()) Call Identity_add(text,'q:delta_t_langevin_hmc',get_Delta_t_Langevin_HMC())
    If (get_Langevin()) Call Identity_add(text,'q:max_force',get_Max_Force())
    If (get_HMC()) Call Identity_add(text,'q:n_hmc_sweeps',get_N_HMC_sweeps())
    If (get_HMC() .or. get_Global_MALA_moves()) Call Identity_add(text,'q:leapfrog_steps',get_Leapfrog_steps())
    If (get_Global_MALA_moves()) then
       Call Identity_add(text,'q:n_global_mala_sweeps',get_N_Global_MALA_sweeps())
       Call Identity_add(text,'q:max_force_mala_global',get_MAX_Force_MALA_global())
       Call Identity_add(text,'q:delta_t_mala_global',get_Delta_t_MALA_global())
    Endif
    ! Continuous-field updates take their forces from the time-displaced pass if Ltau = 1.
    continuous_force = get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves() .or. get_Sequential_MALA() &
         & .or. get_Global_tau_MALA_moves()
    If (continuous_force) Call Identity_add(text,'q:ltau',get_Ltau())
  End Subroutine Add_update_settings

  Logical Function Has_real_fields()
    Has_real_fields = any(Op_V%type==3 .or. Op_V%type==4)
  End Function Has_real_fields

  ! What the model setup made of the parameters: operators and trial wave functions.
  Integer(int64) Function Operator_digest() result(digest)
    Integer :: n, nf, i, j

    digest = Digest_start()
    Do nf = 1, size(Op_T,2)
       Do n = 1, size(Op_T,1)
          Call add_int(digest,Op_T(n,nf)%N)
          Do j = 1, Op_T(n,nf)%N
             Call add_int(digest,Op_T(n,nf)%P(j))
             Do i = 1, Op_T(n,nf)%N
                Call add_complex(digest,Op_T(n,nf)%O(i,j))
             Enddo
          Enddo
          Call add_complex(digest,Op_T(n,nf)%g)
          Call add_complex(digest,Op_T(n,nf)%alpha)
       Enddo
    Enddo
    Do nf = 1, size(Op_V,2)
       Do n = 1, size(Op_V,1)
          Call add_int(digest,Op_V(n,nf)%N)
          Call add_int(digest,Op_V(n,nf)%type)
          Call add_int(digest,Op_V(n,nf)%Flip_protocol)
          Do j = 1, Op_V(n,nf)%N
             Call add_int(digest,Op_V(n,nf)%P(j))
             Do i = 1, Op_V(n,nf)%N
                Call add_complex(digest,Op_V(n,nf)%O(i,j))
             Enddo
          Enddo
          Call add_complex(digest,Op_V(n,nf)%g)
          Call add_complex(digest,Op_V(n,nf)%alpha)
          If (allocated(Op_V(n,nf)%g_t)) then
             Do i = 1, size(Op_V(n,nf)%g_t)
                Call add_complex(digest,Op_V(n,nf)%g_t(i))
             Enddo
          Endif
       Enddo
    Enddo
    If (.not.Projector) return
    Do nf = 1, size(WF_L)
       Do j = 1, size(WF_L(nf)%P,2)
          Do i = 1, size(WF_L(nf)%P,1)
             Call add_complex(digest,WF_L(nf)%P(i,j))
             Call add_complex(digest,WF_R(nf)%P(i,j))
          Enddo
       Enddo
    Enddo
  End Function Operator_digest

  Subroutine add_int(digest,value)
    Integer(int64), intent(inout) :: digest
    Integer, intent(in) :: value
    Character(8) :: bytes
    bytes = transfer(int(value,int64),bytes)
    digest = Digest_add(digest,bytes)
  End Subroutine add_int

  Subroutine add_complex(digest,value)
    Integer(int64), intent(inout) :: digest
    Complex(Kind=Kind(0.d0)), intent(in) :: value
    Character(16) :: bytes
    bytes = transfer(value,bytes)
    digest = Digest_add(digest,bytes)
  End Subroutine add_complex

End Module model_identity_mod
