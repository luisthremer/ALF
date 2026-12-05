! Ticket #13 of spec ALF#2: the eight lattice routines of Predefined_Obs (eq/tau x Green, SpinSUN, SpinMz, Den) share
! one prologue. Fixed input, golden checksums taken from the routines before the prologue moved into
! Predefined_Obs_common. Checks the sign counting (N, Ave_sign; time displaced only at NT = 0), the skipped
! List entry (I = 0) and the values. Bitwise identity is checked by seam S1, here the tolerance is 1e-12 (relative).
Program predefined_obs_lattice_test
  Use Predefined_Obs, only: Predefined_Obs_eq_Green_measure, Predefined_Obs_tau_Green_measure, &
       &                    Predefined_Obs_eq_SpinSUN_measure, Predefined_Obs_tau_SpinSUN_measure, &
       &                    Predefined_Obs_eq_SpinMz_measure, Predefined_Obs_tau_SpinMz_measure, &
       &                    Predefined_Obs_eq_Den_measure, Predefined_Obs_tau_Den_measure, &
       &                    Obser_Latt, Lattice, Unit_cell, output_unit, error_unit
  Use Observables, only: Obser_Latt_make, Obser_Latt_Init
  Use Predefined_Lattices, only: Predefined_Latt
  Implicit none
  Integer, parameter :: nrow = 5, nt_max = 3, ncase = 12
  Real (Kind=Kind(0.d0)), parameter :: ref(2, ncase) = reshape( [ &
       & -2.31330443195698532D+000, -1.81649326070519601D+000, &
       & 2.16278506682308347D+001, -3.15337397873877805D+001, &
       & -9.29663495364430901D+002, -5.22957445925678894D+003, &
       & -1.13685921496912101D+001, 1.85926757887271776D+001, &
       & -5.62031368267347148D+002, -2.98852582117284237D+003, &
       & 5.28877016833176526D+002, 2.66432646993598041D+002, &
       & 7.55584934383198847D-001, -2.01483449224123978D+000, &
       & -1.20150260436172431D+002, 1.17943698115046118D+002, &
       & -3.43008200290757441D+003, 1.66303165029114211D+003, &
       & 1.68430724136311518D+001, -8.49074231252700855D+001, &
       & -1.94018115905952573D+003, 8.75291140289521763D+002, &
       & -2.31343553883368404D+004, -1.40096684886216735D+004 ], [2, ncase] )
  Type (Lattice)   :: Latt
  Type (Unit_cell) :: Latt_unit
  Integer, allocatable :: LIST(:,:), INVLIST(:,:)
  Integer :: Ndim, icase, nfail
  Complex (Kind=Kind(0.d0)) :: GR(nrow,nrow,2), GRC(nrow,nrow,2), GT0(nrow,nrow,2), G0T(nrow,nrow,2), &
       &                       G00(nrow,nrow,2), GTT(nrow,nrow,2), ZS, ZP
  Type (Obser_Latt) :: O1, O2, O3
  Character (len=64) :: fn
  Logical :: print_gold

  nfail = 0
  icase = 0
  print_gold = .false.
  fn = "Square"
  Call Predefined_Latt( fn, 2, 2, Ndim, List, Invlist, Latt, Latt_unit )
  ! Ndim = 4 sites; add one unused entry (I = 0) in the middle of the list, as models with holes do.
  Deallocate (List)
  Allocate (List(nrow,2))
  List(:,1) = [1, 2, 0, 3, 4]
  List(:,2) = 1
  Call fill(GR, 1);  Call fill(GRC, 2);  Call fill(GT0, 3);  Call fill(G0T, 4);  Call fill(G00, 5);  Call fill(GTT, 6)
  ZS = cmplx(-1.d0, 0.d0, kind(0.d0))
  ZP = cmplx(0.8d0, 0.3d0, kind(0.d0))

  ! equal time
  Call new_obs(O1, 1, "Green")
  Call Predefined_Obs_eq_Green_measure( Latt, Latt_unit, List, GR, GRC, 2, ZS, ZP, O1 )
  Call Predefined_Obs_eq_Green_measure( Latt, Latt_unit, List, GR, GRC, 2, ZS, ZP, O1 )
  Call check_count("eq Green", O1, 2)
  Call check_obs("eq Green", O1)
  Call new_obs(O1, 1, "SpinZ")
  Call Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List, GR(:,:,1:1), GRC(:,:,1:1), 3, ZS, ZP, O1 )
  Call check_count("eq SpinSUN", O1, 1)
  Call check_obs("eq SpinSUN", O1)
  Call new_obs(O1, 1, "SpinZ");  Call new_obs(O2, 1, "SpinXY");  Call new_obs(O3, 1, "SpinT")
  Call Predefined_Obs_eq_SpinMz_measure( Latt, Latt_unit, List, GR, GRC, 1, ZS, ZP, O1, O2, O3 )
  Call check_count("eq SpinMz Z", O1, 1);  Call check_count("eq SpinMz XY", O2, 1);  Call check_count("eq SpinMz T", O3, 1)
  Call check_obs("eq SpinMz Z", O1);  Call check_obs("eq SpinMz XY", O2);  Call check_obs("eq SpinMz T", O3)
  Call new_obs(O1, 1, "Den")
  Call Predefined_Obs_eq_Den_measure( Latt, Latt_unit, List, GR, GRC, 2, ZS, ZP, O1 )
  Call check_count("eq Den", O1, 1)
  Call check_obs("eq Den", O1)

  ! time displaced: NT = 0 counts the sign, NT = 2 does not
  Call new_obs(O1, nt_max, "Green")
  Call Predefined_Obs_tau_Green_measure( Latt, Latt_unit, List, 0, GT0, G0T, G00, GTT, 2, ZS, ZP, O1 )
  Call Predefined_Obs_tau_Green_measure( Latt, Latt_unit, List, 2, GT0, G0T, G00, GTT, 2, ZS, ZP, O1 )
  Call check_count("tau Green", O1, 1)
  Call check_obs("tau Green", O1)
  Call new_obs(O1, nt_max, "SpinZ")
  Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, 0, GT0(:,:,1:1), G0T(:,:,1:1), G00(:,:,1:1), &
       &                                   GTT(:,:,1:1), 3, ZS, ZP, O1 )
  Call Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, 2, GT0(:,:,1:1), G0T(:,:,1:1), G00(:,:,1:1), &
       &                                   GTT(:,:,1:1), 3, ZS, ZP, O1 )
  Call check_count("tau SpinSUN", O1, 1)
  Call check_obs("tau SpinSUN", O1)
  Call new_obs(O1, nt_max, "SpinZ");  Call new_obs(O2, nt_max, "SpinXY");  Call new_obs(O3, nt_max, "SpinT")
  Call Predefined_Obs_tau_SpinMz_measure( Latt, Latt_unit, List, 0, GT0, G0T, G00, GTT, 1, ZS, ZP, O1, O2, O3 )
  Call Predefined_Obs_tau_SpinMz_measure( Latt, Latt_unit, List, 2, GT0, G0T, G00, GTT, 1, ZS, ZP, O1, O2, O3 )
  Call check_count("tau SpinMz Z", O1, 1);  Call check_count("tau SpinMz XY", O2, 1);  Call check_count("tau SpinMz T", O3, 1)
  Call check_obs("tau SpinMz Z", O1);  Call check_obs("tau SpinMz XY", O2);  Call check_obs("tau SpinMz T", O3)
  Call new_obs(O1, nt_max, "Den")
  Call Predefined_Obs_tau_Den_measure( Latt, Latt_unit, List, 0, GT0, G0T, G00, GTT, 2, ZS, ZP, O1 )
  Call Predefined_Obs_tau_Den_measure( Latt, Latt_unit, List, 2, GT0, G0T, G00, GTT, 2, ZS, ZP, O1 )
  Call check_count("tau Den", O1, 1)
  Call check_obs("tau Den", O1)

  If ( icase /= ncase ) then
     Write(error_unit,*) 'FAIL: checked', icase, 'observables, expected', ncase
     nfail = nfail + 1
  endif
  If ( nfail == 0 .and. .not. print_gold ) then
     Write(output_unit,*) 'PASS: Predefined_Obs lattice routines'
  else
     Write(output_unit,*) 'FAIL: Predefined_Obs lattice routines', nfail
  endif

contains

  Subroutine fill(G, seed)
    Complex (Kind=Kind(0.d0)), Intent(out) :: G(:,:,:)
    Integer, Intent(in) :: seed
    Integer :: i, j, f
    Do f = 1, Size(G,3)
       Do j = 1, Size(G,2)
          Do i = 1, Size(G,1)
             G(i,j,f) = cmplx( sin(0.37d0*dble(i + 3*j + 7*f + seed)), cos(0.53d0*dble(2*i - j + 5*f + 11*seed)), kind(0.d0) )
          enddo
       enddo
    enddo
  End Subroutine fill

  Subroutine new_obs(Obs, nt, name)
    Type (Obser_Latt), Intent(inout) :: Obs
    Integer, Intent(in) :: nt
    Character (len=*), Intent(in) :: name
    fn = name
    Call Obser_Latt_make( Obs, nt, fn, Latt, Latt_unit, "P", 0.1d0 )
    Call Obser_Latt_Init( Obs )
  End Subroutine new_obs

  Subroutine check_count(label, Obs, n_expected)
    Character (len=*), Intent(in) :: label
    Type (Obser_Latt), Intent(in) :: Obs
    Integer, Intent(in) :: n_expected
    If ( Obs%N /= n_expected .or. Obs%Ave_sign /= -dble(n_expected) ) then
       Write(error_unit,*) 'FAIL sign counting: ', label, Obs%N, Obs%Ave_sign
       nfail = nfail + 1
    endif
  End Subroutine check_count

  Subroutine check_obs(label, Obs)
    Character (len=*), Intent(in) :: label
    Type (Obser_Latt), Intent(in) :: Obs
    Complex (Kind=Kind(0.d0)) :: s
    Integer :: k, i, t, a, b
    icase = icase + 1
    s = (0.d0, 0.d0)
    k = 0
    Do b = 1, Size(Obs%Obs_Latt,4)
       Do a = 1, Size(Obs%Obs_Latt,3)
          Do t = 1, Size(Obs%Obs_Latt,2)
             Do i = 1, Size(Obs%Obs_Latt,1)
                k = k + 1
                s = s + dble(k) * Obs%Obs_Latt(i,t,a,b)
             enddo
          enddo
       enddo
    enddo
    Do a = 1, Size(Obs%Obs_Latt0)
       s = s + dble(1000*a) * Obs%Obs_Latt0(a)
    enddo
    If ( print_gold ) Write(output_unit,'(A,2ES26.17E3)') 'GOLD '//label, s
    If ( icase <= ncase ) then
       If ( abs(dble(s) - ref(1,icase)) > 1.d-12*(1.d0 + abs(ref(1,icase))) .or. &
            & abs(aimag(s) - ref(2,icase)) > 1.d-12*(1.d0 + abs(ref(2,icase))) ) then
          Write(error_unit,*) 'FAIL value: ', label, s
          nfail = nfail + 1
       endif
    endif
  End Subroutine check_obs

End Program predefined_obs_lattice_test
