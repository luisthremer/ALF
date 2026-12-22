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

!> @brief Model identity of a run (#373): the inputs compared on continuation.
!> @details The text holds the dimensions, every parameter of the Hamiltonian, the run-time settings that enter
!> the updates, the tempering schedule and a digest of the operators. See DESIGN.md for the format.
Module model_identity_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use identity_text_mod, only: Identity_add, Identity_value
  Use restart_fields_mod, only: Saved_fields_match
  Use Langevin_HMC_mod, only: Langevin_cache_layout
  Use fs_mod, only: Digest_start, Digest_add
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
  Public :: Build_model_id, Source_layout, Write_model_changes, Parameter_id, Only_nwrap_changed
  Character(*), parameter :: lf = new_line('a'), header = 'ALF-model/1'//lf
  Character(*), parameter :: hex_digits = '0123456789ABCDEF'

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
    text = header//parameters
    Call Identity_add(text,'dims',[Ndim, N_SUN, N_FL, Ltrot, size(Op_V,1), size(Op_T,1), Thtrot])
    Call Identity_add(text,'projector',Projector)
    Call Identity_add(text,'symm',Symm)
    Do i = 1, size(Calc_Fl)
       Call Identity_add(text,'calc_fl',Calc_Fl(i))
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

  !> @brief Key the HDF5 parameter groups by just the Hamiltonian and its namelists.
  !> @details Attribute comparisons in the selected group still check the actual values.
  Function Parameter_id(text) result(label)
    Character(*), intent(in) :: text
    Character(16) :: label
    Integer :: last

    last = index(text,lf//'dims(1)=')
    Write(label,'(z16.16)') Digest_add(Digest_start(),text(:last))
  End Function Parameter_id

  !> @brief Does the identity agree apart from the stabilisation interval?
  !> @details The last Langevin step weights the first measurement of the
  !> next segment and still applies when only the stack spacing changes.
  Logical Function Only_nwrap_changed(saved,current)
    Character(*), intent(in) :: saved,current
    Character(*), parameter :: marker = lf//'q:nwrap='
    Integer :: first,last

    Only_nwrap_changed = .false.
    first = index(saved,marker)
    If (first==0) return
    first = first+len(marker)
    last = first+len(Identity_value(saved,'q:nwrap'))
    Only_nwrap_changed = saved(:first-1)//Identity_value(current,'q:nwrap')//saved(last:)==current
  End Function Only_nwrap_changed

  ! Read a positive dimension without list-directed repeat counts or separators.
  Integer Function Dimension_value(text,key) result(number)
    Character(*), intent(in) :: text,key
    Character(:), allocatable :: token
    Character(128) :: detail
    Integer :: ios

    number = 0
    token = Identity_value(text,key)
    If (len(token)<3 .or. index(token,'i:')/=1) return
    If (verify(token(3:),'0123456789')/=0) return
    Read(token(3:),*,iostat=ios,iomsg=detail) number
    If (ios/=0) number = 0
  End Function Dimension_value

  ! Guard the line grammar before using any input as a key or printing it.
  Logical Function Valid_entry(key,token)
    Character(*), intent(in) :: key, token
    Integer :: first

    Valid_entry = .false.
    If (len(key)==0 .or. verify(key,'abcdefghijklmnopqrstuvwxyz0123456789_.:()')/=0) return
    If (key=='ham') then
       Valid_entry = len(token)>0 .and. verify(token,'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_')==0
    Else If (key=='ops') then
       Valid_entry = len(token)==16 .and. verify(token,hex_digits)==0
    Else
       If (len(token)<2) return
       Select case (token(:2))
       Case ('i:')
          first = 3
          If (index(token,'i:-')==1) first = 4
          If (len(token)<first) return
          Valid_entry = verify(token(first:),'0123456789')==0
       Case ('l:')
          Valid_entry = token=='l:T' .or. token=='l:F'
       Case ('r:')
          Valid_entry = len(token)==18 .and. verify(token(3:),hex_digits)==0
       Case ('s:')
          Valid_entry = mod(len(token),2)==0 .and. verify(token(3:),hex_digits)==0
       Case default
          return
       End select
    Endif
  End Function Valid_entry

  Logical Function Valid_identity(saved,current,flavours)
    Character(*), intent(in) :: saved,current
    Integer, intent(in) :: flavours
    Integer :: pos,last,eq,nfl,i
    Logical :: same_ham
    Character(:), allocatable :: key,token
    Character(19), parameter :: required(*) = [Character(19) :: 'projector','symm','q:sequential','q:global_moves', &
         & 'q:langevin','q:hmc','q:global_mala_moves']

    Valid_identity = .false.
    If (index(saved,header//'ham=')/=1 .or. flavours<1) return
    If (len(saved)>max(2**16,len(current))) return
    If (Dimension_value(saved,'dims(2)')<1) return
    If (index(Identity_value(saved,'dims(6)'),'i:')/=1 .or. index(Identity_value(saved,'dims(7)'),'i:')/=1) return
    same_ham = Identity_value(saved,'ham')==Identity_value(current,'ham')
    pos = len(header)+1
    nfl = 0
    Do while (pos<=len(saved))
       last = index(saved(pos:),lf)+pos-1
       If (last<pos) return
       eq = index(saved(pos:last),'=')+pos-1
       If (eq<=pos) return
       key = saved(pos:eq-1)
       token = saved(eq+1:last-1)
       If (.not.Valid_entry(key,token)) return
       If (key=='calc_fl') then
          nfl = nfl+1
          If (token/='l:T' .and. token/='l:F') return
       Else
          If (index(saved(:pos-1),lf//key//'=')/=0) return
       Endif
       If (key=='ops' .and. last/=len(saved)) return
       If (same_ham .and. index(key,'p:')==1) then
          If (index(current,lf//key//'='//token(:2))==0) return
       Endif
       pos = last+1
    Enddo
    If (key/='ops' .or. nfl/=flavours .or. Dimension_value(saved,'q:nwrap')<=0) return
    Do i = 1,size(required)
       token = Identity_value(saved,trim(required(i)))
       If (token/='l:T' .and. token/='l:F') return
    Enddo
    If (same_ham) then
       pos = index(current,lf//'p:')
       Do while (pos>0)
          eq = index(current(pos:),'=')+pos-1
          If (index(saved,current(pos:eq))==0) return
          pos = eq+index(current(eq:),lf)-1
          If (index(current(pos:),lf//'p:')/=1) exit
       Enddo
    Endif
    Valid_identity = .true.
  End Function Valid_identity

  !> @brief Check the old field layout and derive its cache contract before reading that block.
  !> @details Only the source layout is used for validation. A changed identity always
  !> takes the uncached route on the new run.
  Subroutine Source_layout(saved,current,cache_length,cache_id,ok)
    Character(*), intent(in) :: saved,current
    Integer(int64), intent(inout) :: cache_length
    Character(:), allocatable, intent(inout) :: cache_id
    Logical, intent(out) :: ok
    Logical :: langevin,hmc,mala
    Integer :: i,flavours,n
    Integer(int64) :: forces,determinants
    Character(26), parameter :: fixed(*) = [Character(26) :: 'p:var_lattice.lattice_type','p:var_lattice.l1', &
         & 'p:var_lattice.l2','dims(1)','dims(4)','dims(5)']

    ok = .false.
    flavours = Dimension_value(saved,'dims(3)')
    If (.not.Valid_identity(saved,current,flavours)) return
    Do i = 1,size(fixed)
       If (Identity_value(saved,trim(fixed(i)))/=Identity_value(current,trim(fixed(i)))) return
    Enddo
    If (Identity_value(saved,'ham')/=Identity_value(current,'ham') .or. &
         & Identity_value(saved,'ops')/=Identity_value(current,'ops')) then
       If (.not.Saved_fields_match(saved,Ndim,Op_V(:,1)%type)) return
    Endif
    langevin = Identity_value(saved,'q:langevin')=='l:T'
    hmc = Identity_value(saved,'q:hmc')=='l:T' .and. .not.langevin
    mala = Identity_value(saved,'q:global_mala_moves')=='l:T' .and. .not.langevin
    forces = 1_int64+2_int64*size(Op_V,1)*Ltrot
    determinants = (int(Ndim,int64)+2)*flavours
    If (langevin .or. hmc) then
       If (forces>huge(0)-1 .or. determinants>huge(0)) return
       If (hmc .and. (forces+determinants)*merge(2,1,mala)>huge(0)) return
    Endif
    Call Langevin_cache_layout(size(Op_V,1),Ltrot,Ndim,flavours,langevin,hmc,mala,n,cache_id)
    cache_length = n
    ok = .true.
  End Subroutine Source_layout

  Function Display_value(token) result(word)
    Character(*), intent(in) :: token
    Character(:), allocatable :: word
    Character(128) :: buffer,detail
    Integer(int64) :: bits
    Integer :: i,code,ios

    word = token
    If (len(token)==0) word = '<absent>'
    If (len(token)<2) return
    Select case (token(:2))
    Case ('i:','l:')
       word = token(3:)
    Case ('r:')
       Read(token(3:),'(z16)',iostat=ios,iomsg=detail) bits
       If (ios/=0) return
       If (ibits(bits,52,11)==2047) return
       Write(buffer,'(g0.17)') transfer(bits,0.d0)
       word = trim(adjustl(buffer))
    Case ('s:')
       word = '"'
       Do i=3,len(token),2
          Read(token(i:i+1),'(z2)',iostat=ios,iomsg=detail) code
          If (ios/=0) then
             word = token
             return
          Endif
          If (code<32 .or. code>126) then
             word = token
             return
          Endif
          word = word//achar(code)
       Enddo
       word = word//'"'
    Case default
       return
    End select
  End Function Display_value

  !> @brief Append changed parameters to the accepted continuation's info file.
  !> @details Both directions cover newly active and disappearing keys. The repeated
  !> calc_fl lines are compared by flavour. Only the group root writes.
  Subroutine Write_model_changes(path,saved,current,with_cache,bins)
    Character(*), intent(in) :: path,saved,current
    Logical, intent(in) :: with_cache
    Integer(int64), intent(in) :: bins
    Integer :: unit

    Open(newunit=unit,file=path,status='unknown',position='append',action='write')
    Write(unit,'(a,i0,a)') ' WARNING: restart parameters changed. Completed bins=',bins,'. Check before combining measurements.'
    Call Compare_keys(saved,current,.false.)
    Call Compare_keys(current,saved,.true.)
    If (with_cache) Write(unit,'(a)') ' WARNING: restart discards stored caches. ALF will recompute forces and ' &
         & //'determinants as needed.'
    If (get_Langevin()) then
       If (Only_nwrap_changed(saved,current)) then
          Write(unit,'(a)') ' WARNING: restart will keep the Langevin step from the preceding move.'
       Else
          Write(unit,'(a)') ' WARNING: restart will reset the Langevin step to Delta_t_Langevin_HMC.'
       Endif
    Endif
    Close(unit)

  Contains

    Subroutine Compare_keys(text,other,added)
      Character(*), intent(in) :: text,other
      Logical, intent(in) :: added
      Character(:), allocatable :: key,old_value,new_value
      Character(24) :: suffix
      Integer :: pos,last,eq,nfl,occurrence

      pos = len(header)+1
      nfl = 0
      Do while (pos<=len(text))
         last = index(text(pos:),lf)+pos-1
         eq = index(text(pos:last),'=')+pos-1
         key = text(pos:eq-1)
         occurrence = 1
         If (key=='calc_fl') then
            nfl = nfl+1
            occurrence = nfl
         Endif
         old_value = Identity_value(other,key,occurrence)
         new_value = text(eq+1:last-1)
         pos = last+1
         If (old_value==new_value .or. (added .and. len(old_value)>0)) cycle
         If (key=='calc_fl') then
            Write(suffix,'("(",i0,")")') nfl
            key = key//trim(suffix)
         Endif
         If (added) then
            Call Report(key,old_value,new_value)
         Else
            Call Report(key,new_value,old_value)
         Endif
      Enddo
    End Subroutine Compare_keys

    Subroutine Report(key,before,after)
      Character(*), intent(in) :: key,before,after
      Write(unit,'(a)') ' WARNING: restart '//key//' old='//Display_value(before)//' new='//Display_value(after)
    End Subroutine Report

  End Subroutine Write_model_changes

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
