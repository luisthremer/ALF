! Ticket #113 (KNOWN_ISSUES PO1): Predefined_Obs_{eq,tau}_SpinMz_measure must stop when ONE of the three file names
! (SpinZ, SpinXY, SpinT) is wrong. Before the fix the check stopped only if all three were wrong (.and. for .or.).
! Argument "eq" or "tau": the routine to call. The test passes when the run stops with "Wrong filename"
! (PASS_REGULAR_EXPRESSION in CMakeLists.txt); "NOT STOPPED" means the wrong name was accepted.
Program spinmz_filename_test
  Use Predefined_Obs, only: Predefined_Obs_eq_SpinMz_measure, Predefined_Obs_tau_SpinMz_measure, &
       &                    Obser_Latt, Lattice, Unit_cell, output_unit
  Use Observables, only: Obser_Latt_make, Obser_Latt_Init
  Use Predefined_Lattices, only: Predefined_Latt
  Implicit none
  Type (Lattice)   :: Latt
  Type (Unit_cell) :: Latt_unit
  Integer, allocatable :: LIST(:,:), INVLIST(:,:)
  Integer :: Ndim
  Complex (Kind=Kind(0.d0)), allocatable :: G(:,:,:)
  Complex (Kind=Kind(0.d0)) :: ZS, ZP
  Type (Obser_Latt) :: O1, O2, O3
  Character (len=64) :: fn
  Character (len=8)  :: mode

  Call get_command_argument(1, mode)
  fn = "Square"
  Call Predefined_Latt( fn, 2, 2, Ndim, List, Invlist, Latt, Latt_unit )
  Allocate (G(Ndim,Ndim,2))
  G = cmplx(0.d0, 0.d0, kind(0.d0))
  ZS = cmplx(1.d0, 0.d0, kind(0.d0))
  ZP = cmplx(1.d0, 0.d0, kind(0.d0))
  ! Only the middle name is wrong.
  Call new_obs(O1, "SpinZ");  Call new_obs(O2, "SpinXX");  Call new_obs(O3, "SpinT")
  If ( trim(mode) == "tau" ) then
     Call Predefined_Obs_tau_SpinMz_measure( Latt, Latt_unit, List, 0, G, G, G, G, 1, ZS, ZP, O1, O2, O3 )
  else
     Call Predefined_Obs_eq_SpinMz_measure( Latt, Latt_unit, List, G, G, 1, ZS, ZP, O1, O2, O3 )
  endif
  Write(output_unit,*) 'NOT STOPPED: one wrong SpinMz file name was accepted (', trim(mode), ')'

contains

  Subroutine new_obs(Obs, name)
    Type (Obser_Latt), Intent(inout) :: Obs
    Character (len=*), Intent(in) :: name
    fn = name
    Call Obser_Latt_make( Obs, 1, fn, Latt, Latt_unit, "PH", 0.1d0 )
    Call Obser_Latt_Init( Obs )
  End Subroutine new_obs

end Program spinmz_filename_test
