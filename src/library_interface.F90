!-*- mode: F90 -*-!
!------------------------------------------------------------!
!                                                            !
!                       WANNIER90                            !
!                                                            !
!          The Maximally-Localised Generalised               !
!                 Wannier Functions Code                     !
!                                                            !
! Please cite                                                !
!                                                            !
!  [ref] "Wannier90 as a community code:                     !
!        new features and applications",                     !
!        G. Pizzi et al.,  J. Phys. Cond. Matt. 32,          !
!        165902 (2020).                                      !
!        http://doi.org/10.1088/1361-648X/ab51ff             !
!                                                            !
! in any publications arising from the use of this code.     !
!                                                            !
! Wannier90 is based on Wannier77, written by N. Marzari,    !
! I. Souza and D. Vanderbilt. For the method please cite     !
!                                                            !
! [ref] N. Marzari and D. Vanderbilt,                        !
!       Phys. Rev. B 56 12847 (1997)                         !
!       http://dx.doi.org/10.1103/PhysRevB.56.12847          !
!                                                            !
! [ref] I. Souza, N. Marzari and D. Vanderbilt,              !
!       Phys. Rev. B 65 035109 (2001)                        !
!       http://dx.doi.org/10.1103/PhysRevB.65.035109         !
!                                                            !
! [ref] N. Marzari, A. A. Mostofi, J. R. Yates, I. Souza,    !
!       D. Vanderbilt, "Maximally localized Wannier          !
!       functions: theory and applications",                 !
!       Rev. Mod. Phys. 84, 1419 (2012)                      !
!       http://dx.doi.org/10.1103/RevModPhys.84.1419         !
!                                                            !
! For a full list of authors and contributors, please        !
! see the README file in the root directory of the           !
! distribution.                                              !
!                                                            !
! Copyright (C) 2026 Wannier Developer Group                 !
!                                                            !
! This library is free software; you can redistribute it     !
! and/or modify it under the terms of the GNU Lesser General !
! Public License as published by the Free Software           !
! Foundation; either version 2.1 of the License, or (at your !
! option) any later version.                                 !
!                                                            !
! This library is distributed in the hope that it will be    !
! useful,but WITHOUT ANY WARRANTY; without even the implied  !
! warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR    !
! PURPOSE.  See the GNU Lesser General Public License for    !
! more details.                                              !
!                                                            !
! You should have received a copy of the GNU Lesser General  !
! Public License along with this library; if not, see        !
! <https://www.gnu.org/licenses/>.                           !
!                                                            !
! The webpage of the Wannier90 code is                       !
! <https://www.wannier.org>.                                 !
!                                                            !
! The Wannier90 code is hosted on GitHub                     !
! <https://github.com/wannier-developers/wannier90>          !
!------------------------------------------------------------!

module w90_library
  ! as with fortran routines like allocate, the status variable indicates an error if non-zero
  ! positive is an error, negative is a warning (such as non-convergence) which is recoverable.

  ! note on the naming of output and error-output streams
  !   the specific names stdout and stderr cannot be used because
  !   the python wrapper uses an intermediate c representation with named arguments
  !   in this wrapper stdout/err are already defined as structs inconsistent
  !   which are inconsistent with the integer unit numbers used here.
  !   (The slightly 77 style naming here has no particular significance.)

  use w90_constants, only: dp, w90_physical_constants_type
  use w90_types
  use w90_wannier90_types
  use w90_comms, only: w90_comm_type
  use w90_io, only: prterr
  use iso_c_binding

  implicit none

  private :: dp ! avoid polluting calling program's namespace (dp is defined in w90_constants)
  private :: prterr
  ! helpers of the w90_spread_* routines
  private :: spread_check_state, spread_local_k, spread_bad_shape, spread_to_local, spread_from_local
  private :: spread_rate_local

  ! datatype encapsulating types used by wannier90
  type lib_common_type
    character(len=50) :: seedname ! size=50 is a convention here
    !! base name for reading/writing of files

    ! matrices
    complex(kind=dp), allocatable :: ham_k(:, :, :)
    !! KS Hamiltonian, takes size (number of WF, number of WF, number of k-points)
    complex(kind=dp), allocatable :: ham_r(:, :, :)
    !! RS Hamiltonian, takes size (number of WF, number of WF, number of RS-points)
    complex(kind=dp), pointer :: a_matrix(:, :, :) => null()
    !! pointer to matrix "a" (projections), dimensioned (number of bands, number WF, number of k-points)
    complex(kind=dp), pointer :: m_matrix_local(:, :, :, :) => null()
    !! pointer to rank local part of "m", dimensioned (number of bands, number of bands, FD neighbours, number of k-points on this rank)
    complex(kind=dp), pointer :: u_matrix(:, :, :) => null()
    !! pointer to matrix "u", dimensionsed (number of WF, number of WF, number of k-points)
    complex(kind=dp), pointer :: u_matrix_opt(:, :, :) => null()
    !! pointer to matrix "u_matrix_opt", dimensioned (number of bands, number of WF, number of k-points)
    real(kind=dp), pointer :: eigval(:, :) => null()
    !! pointer to eigenvalue array dimensioned (number of bands, number of k-points)

    integer, allocatable :: dist_kpoints(:)
    !! distribution of k-points; dist_kpoints(i) = rank operating on k-point i
    integer, allocatable :: exclude_bands(:)
    !! index of bands to exclude from the calculation: passed to DFT code to define space for overlaps, projections, etc
    integer, allocatable :: irvec(:, :)
    integer, allocatable :: ndegen(:)
    integer, allocatable :: shift_vec(:, :)

    integer :: mp_grid(3)
    !! Dimensions of the Monkhorst-Pack grid
    integer :: nrpts
    !! Dimensions of the RS grid
    integer :: num_bands
    !! Number of bands (greater or equal to number of WFs)
    integer :: num_kpts
    !! Total number of k-points
    integer :: num_proj = 0
    !! Number of projectors defined
    integer :: num_wann
    !! Number of WFs
    integer :: optimisation = 3
    !! Algorithm control (affects memory use/speed)
    integer :: rpt_origin

    logical :: calc_only_A = .false.
    logical :: gamma_only = .false.
    !! Select gamma_only branch of some algorithms
    logical :: have_disentangled = .false.
    !! Flag that disentanglment has been performed
    logical :: lhasproj = .false.
    !! Flag that projectors are defined
    logical :: lsitesymmetry = .false.
    !! Flag that symmetry-adapted WFs are to be calculated
    logical :: use_bloch_phases = .false.
    !! Flag to bypass disentanglement
    logical :: setup_complete = .false.
    !! Internal flag to indicate completion of setup

    real(kind=dp), allocatable :: fermi_energy_list(:)
    !! Array of energies around the Fermi energy
    real(kind=dp), allocatable :: kpt_latt(:, :)
    !! Tabulation of k-points in crystal coordinates
    real(kind=dp), allocatable :: wannier_centres_translated(:, :)
    real(kind=dp) :: real_lattice(3, 3)

    ! See types.F90 and wannier90_types.F90 for the use and composition of the different types
    type(atom_data_type) :: atom_data
    type(band_plot_type) :: band_plot
    type(dis_control_type) :: dis_control
    type(dis_manifold_type) :: dis_manifold
    type(dis_spheres_type) :: dis_spheres
    type(fermi_surface_plot_type) :: fermi_surface_data
    type(ham_logical_type) :: ham_logical
    type(kmesh_info_type) :: kmesh_info
    type(kmesh_input_type) :: kmesh_input
    type(kpoint_path_type) :: kpoint_path
    type(output_file_type) :: output_file
    type(print_output_type) :: print_output
    type(proj_type), allocatable :: proj(:), proj_input(:)
    type(real_space_ham_type) :: real_space_ham
    type(select_projection_type) :: select_proj
    type(settings_type) :: settings
    !! container for input file (.win) data and options set via library interface
    type(sitesym_type) :: sitesym
    type(timer_list_type) :: timer
    type(transport_type) :: tran
    type(w90_calculation_type) :: w90_calculation
    type(w90_comm_type) :: comm
    type(w90_physical_constants_type) :: physics
    type(w90_system_type) :: w90_system
    type(wann_control_type) :: wann_control
    type(wannier_data_type) :: wannier_data
    type(wannier_plot_type) :: wann_plot
    type(wann_omega_type) :: omega
    type(wann_omega_type) :: wann_omega
    type(ws_region_type) :: ws_region
    type(wvfn_read_type) :: wvfn_read
  end type lib_common_type
  !! container type for all variables used by the Wannier90 library

  public :: w90_print_info
  !! prints a wide variety of simulation parameters to stdout
  public :: w90_print_timings
  !! prints a decorative summary of disentanglement/mlwf/plot timings
  public :: w90_create_kmesh
  ! trigers the generation of k-mesh info (as do get_nn*)
  ! this is called by get_nnkp and get_gkpb
  public :: w90_disentangle
  !! perform disentanglement
  public :: w90_distribute_kpts
  !! provides an MPI k-point distribution for codes that don't have one
  public :: w90_get_centres
  !! get wannier centers
  public :: w90_get_fortran_file
  !! open a file and get the corresponding unit number
  public :: w90_get_fortran_stderr
  !! get a fortran unit number corresponding to standard error
  public :: w90_get_fortran_stdout
  !! get a fortran unit number corresponding to standard output
  public :: w90_get_proj
  !! get projection info (after interpreting projector specification strings)
  public :: w90_get_spreads
  !! get spreads
  public :: w90_get_nnkp
  !! get k' indexes for finite-difference scheme
  public :: w90_get_nn
  !! get number of b-vectors (finite-difference points)
  public :: w90_get_gkpb
  !! get g offsets of k'
  public :: w90_get_num_excl_bands
  !! number of excluded bands, for sizing array arg of w90_get_excl_bands
  public :: w90_get_excl_bands
  !! list of indices of excluded bands (which may be possibly non-contiguous)
  public :: w90_input_reader
  !! optionally read additional input variables from .win file
  public :: w90_input_setopt
  !! act upon (interpret & setup) options specified by set_option interface
  public :: w90_is_mpi_build
  !! whether this build of the library supports MPI
  public :: w90_plot
  !! performs plot functions
  public :: w90_project_overlap
  !! transform overlaps and initial projections
  public :: w90_set_comm
  !! setup MPI communicator in parallel case
  public :: w90_set_comm_integer
  !! setup MPI communicator in parallel case via integer handle to MPI comm
  public :: w90_set_constant_bohr_to_ang
  !! set value of Bohr/Angstrom conversion
  public :: w90_set_eigval
  !! set (pointer to) eigenvalues
  public :: w90_set_m_local
  !! set (pointer to) m (potentially MPI decomposed by k-points)
  public :: w90_set_option
  !! specify options to the library; set_option is overloaded to accept arguments of various types
  public :: w90_set_u_matrix
  !! set (pointer to)  u matrix (nw,nw)
  public :: w90_set_u_opt
  !! set (pointer to) optimised (disentangled) u matrix (nb,nb)
  public :: w90_gauge_velocity
  public :: w90_spread_gradient
  public :: w90_spread_gradient_rate
  !! gradient of the spread with respect to the gauge, at the current gauge
  public :: w90_spread_hessian_apply
  public :: w90_spread_hessian_solve
  !! Hessian-vector product of the spread, at the current gauge
  public :: w90_spread_value
  !! spread and its components at the current gauge (no minimisation)
  public :: w90_transport
  !! perform transport functions
  public :: w90_wannierise
  !! perform wannierisation

  interface w90_set_option
    module procedure w90_set_option_logical
    !module procedure w90_set_option_b1d
    module procedure w90_set_option_text
    module procedure w90_set_option_int
    module procedure w90_set_option_i1d
    module procedure w90_set_option_i2d
    module procedure w90_set_option_r1d
    module procedure w90_set_option_r2d
    module procedure w90_set_option_c2d
    module procedure w90_set_option_real
  end interface w90_set_option

contains

  subroutine w90_get_fortran_stdout(istdout)
    !! fortran unit number for stdout
    use iso_fortran_env, only: output_unit
    implicit none
    integer, intent(out) :: istdout
    istdout = output_unit
  end subroutine w90_get_fortran_stdout

  subroutine w90_get_fortran_stderr(istdout)
    !! fortran unit number for stderr
    use iso_fortran_env, only: error_unit
    implicit none
    integer, intent(out) :: istdout
    istdout = error_unit
  end subroutine w90_get_fortran_stderr

  subroutine w90_get_fortran_file(output, name)
    !! open a (formatted) file and return the corresponding fortran unit number
    implicit none
    integer, intent(out) :: output
    character(len=*), intent(in) :: name
    open (newunit=output, file=name, form='formatted', status='unknown')
  end subroutine w90_get_fortran_file

  logical function w90_is_mpi_build()
    !! Report whether this build of the library supports MPI.
    !!
    !! This is a property of how libwannier90 was compiled, not of the communicator passed to
    !! w90_set_comm and not of the number of ranks in it. A caller running on more than one
    !! process must check this before anything else: a serial build accepts w90_set_comm and
    !! then performs the whole calculation on every rank, using only the data that rank holds.
    !!
    !! No library data object is needed, so this may be called before any is set up.
    implicit none

#ifdef W90_MPI
    w90_is_mpi_build = .true.
#else
    w90_is_mpi_build = .false.
#endif
  end function w90_is_mpi_build

  subroutine w90_input_setopt(common_data, seedname, istdout, istderr, ierr)
    !! mechanism to act upon options supplied to the library
    !! input is parsed and interpreted (any errors are identified) and
    !! the library data structure (variable common_data) is populated ready for use

    ! w90_input_setopt() processes options stored in common_data%settings
    ! w90_input_reader() processes options stored in common_data%in_data (from .win file, should be empty here)

#ifdef W90_MPI08
    use mpi_f08
#endif
#ifdef W90_MPI90
    use mpi
#endif

    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_alloc, set_error_fatal, code_mpi
    use w90_comms, only: w90_comm_type, valid_communicator, mpisize, mpirank
    use w90_readwrite, only: w90_readwrite_write_win
    use w90_wannier90_readwrite, only: w90_wannier90_readwrite_read, &
                                       w90_wannier90_readwrite_read_special
    use w90_overlap, only: overlap_write

    implicit none

#ifdef W90_MPIH
    include 'mpif.h'
#endif

    ! arguments
    character(len=*), intent(in) :: seedname
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data
    !! instance of library data object, modified here

    ! local variables
    type(w90_error_type), allocatable :: error
    logical :: cp_pp

    ierr = 0

    if (.not. valid_communicator(common_data%comm)) then ! when MPI is not defined, valid_communicator returns true (see comms.F90)
      ! this is a problem: how do we exit using the parallel error handler when the communicator is unknown?
      write (istderr, *) ' Error: parallel Wannier90 library invoked with invalid communicator, exiting.  Use w90_set_comm()!'
      ierr = code_mpi
      return
    end if

    if (allocated(common_data%settings%in_data)) then
      call set_error_fatal(error, &
                           ' Error: w90_read_input() and w90_set_option() clash at w90_input_setopt() call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. allocated(common_data%settings%entries)) then
      call set_error_fatal(error, ' Error: w90_input_setopt() called with no input set', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
      !else if (.not. allocated(common_data%dist_kpoints)) then
      !  call set_error_fatal(error, ' input_setopt called but distk unallocated', common_data%comm)
      !  call prterr(error, ierr, istdout, istderr, common_data%comm)
      !  return
    end if

    common_data%seedname = seedname ! set seedname for input/output files

    ! read_special can only be executed once per library object
    ! it sets key variables (eg, number of k-points sizing allocations, etc)
    call w90_wannier90_readwrite_read_special(common_data%settings, common_data%atom_data, &
                                              common_data%kmesh_input, common_data%kmesh_info, &
                                              common_data%kpt_latt, common_data%wann_control, &
                                              common_data%proj, common_data%proj_input, &
                                              common_data%select_proj, common_data%w90_system, &
                                              common_data%w90_calculation, &
                                              common_data%real_lattice, common_data%physics%bohr, &
                                              common_data%mp_grid, common_data%num_bands, &
                                              common_data%exclude_bands, &
                                              common_data%num_kpts, common_data%num_proj, &
                                              common_data%num_wann, common_data%gamma_only, &
                                              common_data%lhasproj, &
                                              common_data%use_bloch_phases, &
                                              common_data%dist_kpoints, istdout, error, &
                                              common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! condition for disentanglement is number of bands > number of WF
    if (common_data%num_bands > common_data%num_wann) then
      allocate (common_data%dis_manifold%ndimwin(common_data%num_kpts), stat=ierr)
      if (ierr /= 0) then
        call set_error_alloc(error, 'Error allocating ndimwin in w90_input_setopt() library call', common_data%comm)
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
      allocate (common_data%dis_manifold%nfirstwin(common_data%num_kpts), stat=ierr)
      if (ierr /= 0) then
        call set_error_alloc(error, 'Error allocating nfirstwin in w90_input_setopt() library call', common_data%comm)
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
      allocate (common_data%dis_manifold%lwindow(common_data%num_bands, common_data%num_kpts), stat=ierr)
      if (ierr /= 0) then
        call set_error_alloc(error, 'Error allocating lwindow in w90_input_setopt() library call', common_data%comm)
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
    end if

    allocate (common_data%wannier_data%centres(3, common_data%num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating wannier_centres in w90_input_setopt() library call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
    common_data%wannier_data%centres = 0.0_dp

    allocate (common_data%wannier_data%spreads(common_data%num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error in allocating wannier_spreads in w90_input_setopt() library call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
    common_data%wannier_data%spreads = 0.0_dp

    ! read all other variables; mostly simple variables can be set and/or reset
    call w90_wannier90_readwrite_read(common_data%settings, common_data%band_plot, &
                                      common_data%dis_control, common_data%dis_spheres, &
                                      common_data%dis_manifold, common_data%fermi_energy_list, &
                                      common_data%fermi_surface_data, common_data%output_file, &
                                      common_data%wvfn_read, common_data%wann_control, &
                                      common_data%real_space_ham, common_data%kpoint_path, &
                                      common_data%w90_system, common_data%tran, &
                                      common_data%print_output, common_data%wann_plot, &
                                      common_data%ws_region, common_data%real_lattice, &
                                      common_data%w90_calculation, common_data%physics%bohr, &
                                      common_data%sitesym%symmetrize_eps, common_data%num_bands, &
                                      common_data%num_kpts, common_data%num_wann, &
                                      common_data%optimisation, common_data%calc_only_A, cp_pp, &
                                      common_data%gamma_only, common_data%lsitesymmetry, &
                                      common_data%use_bloch_phases, common_data%seedname, istdout, &
                                      error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    if (common_data%output_file%write_win_ammats) then
      if (mpirank(common_data%comm) == 0) then
        call w90_readwrite_write_win(common_data%settings, seedname, error, common_data%comm)
      end if
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
    end if

    ! clear settings container (from settings interface not .win file)
    deallocate (common_data%settings%entries, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error in deallocating entries data in w90_input_setopt() library call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_input_setopt

  subroutine w90_input_reader(common_data, istdout, istderr, ierr)
    !! mechanism to act upon tokens read from the input ".win" file
    !! input is parsed and interpreted (any errors are identified) and
    !! the library data structure (variable common_data), already setup by w90_input_setopt, is modified

    ! w90_input_setopt() processes options stored in common_data%settings (must be empty here; emptied by w90_input_setopt call)
    ! w90_input_reader() processes options stored in common_data%in_data (from .win file)

    use w90_comms, only: valid_communicator
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input, set_error_fatal, set_error_alloc, code_mpi
    use w90_readwrite, only: w90_readwrite_in_file, w90_readwrite_clean_infile
    use w90_wannier90_readwrite, only: w90_wannier90_readwrite_read

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    logical :: cp_pp

    ierr = 0

    if (.not. valid_communicator(common_data%comm)) then
      ! this is a problem: how do we exit using the parallel error handler when the communicator is unknown?
      write (istderr, *) ' Error: parallel Wannier90 library invoked with invalid communicator, exiting.  Use w90_set_comm()!'
      ierr = code_mpi
      return
    end if

    if (allocated(common_data%settings%entries)) then
      call set_error_fatal(error, &
                           'Error: input reader called when unspent options present (setopt must be called first)', &
                           common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! read data from .win file to internal string array
    call w90_readwrite_in_file(common_data%settings, common_data%seedname, error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! set options corresponding to string array from .win file
    call w90_wannier90_readwrite_read(common_data%settings, common_data%band_plot, &
                                      common_data%dis_control, common_data%dis_spheres, &
                                      common_data%dis_manifold, common_data%fermi_energy_list, &
                                      common_data%fermi_surface_data, common_data%output_file, &
                                      common_data%wvfn_read, common_data%wann_control, &
                                      common_data%real_space_ham, common_data%kpoint_path, &
                                      common_data%w90_system, common_data%tran, &
                                      common_data%print_output, common_data%wann_plot, &
                                      common_data%ws_region, common_data%real_lattice, &
                                      common_data%w90_calculation, common_data%physics%bohr, &
                                      common_data%sitesym%symmetrize_eps, common_data%num_bands, &
                                      common_data%num_kpts, common_data%num_wann, &
                                      common_data%optimisation, common_data%calc_only_A, cp_pp, &
                                      common_data%gamma_only, common_data%lsitesymmetry, &
                                      common_data%use_bloch_phases, common_data%seedname, &
                                      istdout, error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! remove any remaining acceptable keywords; anything that remains is an input error
    call w90_readwrite_clean_infile(common_data%settings, istdout, common_data%seedname, error, &
                                    common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    if (allocated(common_data%settings%in_data)) deallocate (common_data%settings%in_data)
  end subroutine w90_input_reader

  subroutine w90_disentangle(common_data, istdout, istderr, ierr)
    !! perform disentanglement; assumes library data object is already setup after w90_input_setopt() call
    !! no effect if number of bands == number of WF

    use w90_disentangle_mod, only: dis_main, setup_m_loc
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_fatal
    use w90_overlap, only: overlap_write

    implicit none

    ! arguments
    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0

    ! m_matrix_orig_local (nband*nwann for disentangle)
    if (.not. associated(common_data%m_matrix_local)) then ! (nband*nwann*nknode for wannierise)
      call set_error_fatal(error, 'Error: m_matrix_local not associated for w90_disentangle() call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. associated(common_data%u_matrix)) then
      call set_error_fatal(error, 'Error: u_matrix not associated for w90_disentangle() call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. associated(common_data%u_matrix_opt)) then
      call set_error_fatal(error, 'Error: u_matrix_opt not associated for w90_disentangle() call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. associated(common_data%eigval)) then
      call set_error_fatal(error, 'Error: eigval not associated for w90_disentangle() call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! if not already initialised, set disentanglement window to limits of spectrum
    if (common_data%dis_manifold%win_min == -huge(0.0_dp)) common_data%dis_manifold%win_min = minval(common_data%eigval)
    if (common_data%dis_manifold%win_max == huge(0.0_dp)) common_data%dis_manifold%win_max = maxval(common_data%eigval)
    if (common_data%dis_manifold%frozen_states) then
      if (common_data%dis_manifold%froz_min == -huge(0.0_dp)) then
        common_data%dis_manifold%froz_min = minval(common_data%eigval(:, :))
      end if
    end if

    if (common_data%output_file%write_win_ammats) then
      ! for writing input m,a matrices
      call overlap_write(common_data%kmesh_info, common_data%u_matrix_opt, common_data%m_matrix_local, &
                         common_data%eigval, common_data%num_bands, common_data%num_kpts, &
                         common_data%num_proj, common_data%dist_kpoints, common_data%seedname, error, &
                         common_data%comm)
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
    end if

    ! condition for disentanglement is number of bands > number of WF
    if (common_data%num_bands > common_data%num_wann) then
      call dis_main(common_data%dis_control, common_data%dis_spheres, common_data%dis_manifold, &
                    common_data%kmesh_info, common_data%kpt_latt, common_data%sitesym, &
                    common_data%print_output, common_data%m_matrix_local, common_data%u_matrix, &
                    common_data%u_matrix_opt, common_data%eigval, common_data%real_lattice, &
                    common_data%omega%invariant, common_data%num_bands, common_data%num_kpts, &
                    common_data%num_wann, common_data%gamma_only, common_data%lsitesymmetry, &
                    istdout, common_data%timer, common_data%dist_kpoints, error, common_data%comm)
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if

      call setup_m_loc(common_data%kmesh_info, common_data%print_output, common_data%m_matrix_local, &
                       common_data%m_matrix_local, common_data%u_matrix, common_data%num_bands, &
                       common_data%num_kpts, common_data%num_wann, common_data%timer, &
                       common_data%dist_kpoints, error, common_data%comm)
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if

      common_data%have_disentangled = .true.
    end if
  end subroutine w90_disentangle

  subroutine w90_project_overlap(common_data, istdout, istderr, ierr)
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_fatal
    use w90_overlap, only: overlap_project, overlap_project_gamma
    use w90_overlap, only: overlap_write

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    integer :: ik, iw

    ierr = 0

    if (.not. associated(common_data%m_matrix_local)) then
      call set_error_fatal(error, 'm_matrix_local not set for w90_project_overlap call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. associated(common_data%u_matrix_opt)) then
      call set_error_fatal(error, 'u_matrix_opt not set for w90_project_overlap call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. associated(common_data%u_matrix)) then
      call set_error_fatal(error, 'u_matrixt not set for w90_project_overlap call', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    if (common_data%output_file%write_win_ammats .and. .not. common_data%have_disentangled) then
      ! for writing input m,a matrices
      call overlap_write(common_data%kmesh_info, common_data%u_matrix_opt, common_data%m_matrix_local, &
                         common_data%eigval, common_data%num_bands, common_data%num_kpts, &
                         common_data%num_proj, common_data%dist_kpoints, common_data%seedname, error, &
                         common_data%comm)
    end if

    if (.not. common_data%have_disentangled) then
      if (common_data%num_wann /= common_data%num_bands) then
        call set_error_fatal(error, 'Error: w90_project_overlap(): num_bands /= num_wann but disentanglement() was not called', &
                             common_data%comm)
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if

      ! fixme, document!
      common_data%u_matrix(:, :, :) = common_data%u_matrix_opt(:, :, :) ! u_matrix_opt contains initial projections
      common_data%u_matrix_opt(:, :, :) = 0.d0
      do ik = 1, common_data%num_kpts
        do iw = 1, common_data%num_wann
          common_data%u_matrix_opt(iw, iw, ik) = 1.d0
        end do
      end do

      if (common_data%gamma_only) then
        call overlap_project_gamma(common_data%m_matrix_local, common_data%u_matrix, &
                                   common_data%kmesh_info%nntot, common_data%num_wann, &
                                   common_data%print_output%timing_level, istdout, &
                                   common_data%timer, error, common_data%comm)
      else
        call overlap_project(common_data%sitesym, common_data%m_matrix_local, common_data%u_matrix, &
                             common_data%kmesh_info%nnlist, common_data%kmesh_info%nntot, &
                             common_data%num_wann, common_data%num_kpts, common_data%num_wann, &
                             common_data%print_output%timing_level, common_data%lsitesymmetry, &
                             istdout, common_data%timer, common_data%dist_kpoints, error, &
                             common_data%comm)
      end if
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
    end if
  end subroutine w90_project_overlap

  subroutine w90_wannierise(common_data, istdout, istderr, ierr)
    ! perform MLWF algorithm

    use w90_comms, only: mpirank, comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_fatal, set_error_input
    use w90_wannierise_mod, only: wann_main, wann_main_gamma

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0

    if (.not. associated(common_data%m_matrix_local)) then
      call set_error_fatal(error, 'Error: m_matrix_local not set for call to w90_wannierise()', common_data%comm)
    else if (.not. associated(common_data%u_matrix)) then
      call set_error_fatal(error, 'Error: u_matrix not set for w90_wannierise()', common_data%comm)
    else if (common_data%wann_control%use_newton .and. common_data%gamma_only) then
      call set_error_input(error, 'Error: use_newton is not available with gamma_only', common_data%comm)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    if (common_data%gamma_only) then
      if (mpirank(common_data%comm) == 0) then
        call wann_main_gamma(common_data%kmesh_info, common_data%wann_control, common_data%omega, &
                             common_data%print_output, common_data%wannier_data, &
                             common_data%m_matrix_local, common_data%u_matrix, &
                             common_data%real_lattice, common_data%num_kpts, common_data%num_wann, &
                             istdout, common_data%timer, error, common_data%comm)
        if (allocated(error)) then
          call prterr(error, ierr, istdout, istderr, common_data%comm)
          return
        end if
      end if
      call comms_sync_error(common_data%comm, error, 0) ! this is necessary after root's excursion alone
      if (allocated(error)) then
        call prterr(error, ierr, istdout, istderr, common_data%comm)
        return
      end if
    else
      call wann_main(common_data%ham_logical, common_data%kmesh_info, common_data%kpt_latt, &
                     common_data%wann_control, common_data%omega, common_data%sitesym, &
                     common_data%print_output, common_data%wannier_data, common_data%ws_region, &
                     common_data%w90_calculation, common_data%ham_k, common_data%ham_r, &
                     common_data%m_matrix_local, common_data%u_matrix, common_data%real_lattice, &
                     common_data%wannier_centres_translated, common_data%irvec, &
                     common_data%mp_grid, common_data%ndegen, common_data%nrpts, &
                     common_data%num_kpts, common_data%num_proj, common_data%num_wann, &
                     common_data%optimisation, common_data%rpt_origin, common_data%band_plot%mode, &
                     common_data%tran%mode, common_data%lsitesymmetry, istdout, common_data%timer, &
                     common_data%dist_kpoints, error, common_data%comm)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_wannierise

  subroutine w90_spread_value(common_data, omega_i, omega_d, omega_od, omega_tot, istdout, istderr, ierr)
    !! evaluate the spread functional at the current gauge, without minimising it
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge, i.e. this is called after
    !! w90_project_overlap or w90_wannierise. The centres and spreads returned by
    !! w90_get_centres and w90_get_spreads are updated.

    use w90_error_base, only: w90_error_type
    use w90_wannierise_mod, only: wann_spread_eval

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    real(kind=dp), intent(out) :: omega_i
    !! gauge-invariant part of the spread
    real(kind=dp), intent(out) :: omega_d
    !! diagonal part
    real(kind=dp), intent(out) :: omega_od
    !! off-diagonal part
    real(kind=dp), intent(out) :: omega_tot
    !! total spread
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0
    omega_i = 0.0_dp; omega_d = 0.0_dp; omega_od = 0.0_dp; omega_tot = 0.0_dp

    call spread_check_state(common_data, 'w90_spread_value', error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call wann_spread_eval(common_data%m_matrix_local, common_data%kmesh_info, &
                          common_data%wann_control, common_data%print_output, &
                          common_data%num_wann, common_data%num_kpts, common_data%dist_kpoints, &
                          omega_i, omega_d, omega_od, omega_tot, common_data%wannier_data%centres, &
                          common_data%wannier_data%spreads, common_data%timer, error, &
                          common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    common_data%omega%total = omega_tot
    common_data%omega%invariant = omega_i
    common_data%omega%tilde = omega_d + omega_od
  end subroutine w90_spread_value

  subroutine w90_spread_gradient(common_data, s, istdout, istderr, ierr, h, global)
    !! gradient of the spread with respect to the gauge, at the current gauge
    !!
    !! For a step V_k -> V_k exp(eps A_k) with anti-Hermitian A_k the spread changes as
    !! dOmega/deps = (1/num_kpts) sum_k Re Tr(A_k^dagger S_k).
    !! S_k is the anti-Hermitian part of V_k^dagger Gamma_k and h, if requested, its Hermitian part.
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge.

    use w90_comms, only: comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input
    use w90_wannierise_hessian, only: wann_hess_type, wann_hess_setup

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(out) :: s(:, :, :)
    !! gradient S_k; (num_wann, num_wann, number of k-points on this rank), ordered as
    !! m_matrix_local, or (num_wann, num_wann, num_kpts) if global is true
    complex(kind=dp), intent(out), optional :: h(:, :, :)
    !! Hermitian part H_k, same layout as s
    logical, intent(in), optional :: global
    !! if true the arrays hold all k-points and are valid on every rank on return (default false)
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    type(wann_hess_type) :: hess
    integer, allocatable :: global_k(:)
    integer :: nk3
    logical :: lglobal, lbad

    ierr = 0

    call spread_check_state(common_data, 'w90_spread_gradient', error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    lglobal = .false.
    if (present(global)) lglobal = global
    call spread_local_k(common_data, global_k)
    nk3 = size(global_k)
    if (lglobal) nk3 = common_data%num_kpts

    ! the expected shape depends on the rank, so the error state has to be synchronised
    lbad = spread_bad_shape(s, common_data%num_wann, nk3)
    if (present(h)) lbad = lbad .or. spread_bad_shape(h, common_data%num_wann, nk3)
    if (lbad) then
      call set_error_input(error, 'Error: array argument of w90_spread_gradient() has the wrong shape', &
                           common_data%comm)
    else
      call comms_sync_error(common_data%comm, error, 0)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call wann_hess_setup(hess, common_data%m_matrix_local, common_data%kmesh_info, &
                         common_data%num_wann, common_data%num_kpts, common_data%dist_kpoints, &
                         error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_from_local(common_data, hess%s, s, global_k, lglobal, error)
    if (.not. allocated(error) .and. present(h)) then
      call spread_from_local(common_data, hess%h, h, global_k, lglobal, error)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_spread_gradient

  subroutine w90_spread_hessian_apply(common_data, a, ka, istdout, istderr, ierr, global)
    !! Hessian-vector product K[A] of the spread, at the current gauge
    !!
    !! K is the second derivative of num_kpts*Omega with respect to the gauge: for a step
    !! V_k -> V_k exp(eps A_k), d^2 Omega/d eps^2 = (1/num_kpts) sum_k Re Tr(A_k^dagger K[A]_k).
    !! K is self-adjoint, and the gradient changes as dS = K[A] - [A,S]/2 to first order.
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge.

    use w90_comms, only: comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input, set_error_alloc
    use w90_wannierise_hessian, only: wann_hess_type, wann_hess_setup, wann_hess_apply

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(in) :: a(:, :, :)
    !! anti-Hermitian steps A_k; (num_wann, num_wann, number of k-points on this rank), ordered
    !! as m_matrix_local, or (num_wann, num_wann, num_kpts) if global is true. In the latter
    !! case only the k-points held by the calling rank are read.
    complex(kind=dp), intent(out) :: ka(:, :, :)
    !! K[A]_k, same layout as a
    logical, intent(in), optional :: global
    !! if true the arrays hold all k-points and ka is valid on every rank on return (default false)
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    type(wann_hess_type) :: hess
    complex(kind=dp), allocatable :: a_loc(:, :, :), ka_loc(:, :, :)
    integer, allocatable :: global_k(:)
    integer :: nk3, istat
    logical :: lglobal, lbad

    ierr = 0

    call spread_check_state(common_data, 'w90_spread_hessian_apply', error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    lglobal = .false.
    if (present(global)) lglobal = global
    call spread_local_k(common_data, global_k)
    nk3 = size(global_k)
    if (lglobal) nk3 = common_data%num_kpts

    allocate (a_loc(common_data%num_wann, common_data%num_wann, size(global_k)), &
              ka_loc(common_data%num_wann, common_data%num_wann, size(global_k)), stat=istat)

    ! the expected shape depends on the rank, so the error state has to be synchronised
    lbad = spread_bad_shape(a, common_data%num_wann, nk3) .or. spread_bad_shape(ka, common_data%num_wann, nk3)
    if (lbad) then
      call set_error_input(error, 'Error: array argument of w90_spread_hessian_apply() has the wrong shape', &
                           common_data%comm)
    else if (istat /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in w90_spread_hessian_apply()', common_data%comm)
    else
      call comms_sync_error(common_data%comm, error, 0)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_to_local(a, a_loc, global_k, lglobal)

    call wann_hess_setup(hess, common_data%m_matrix_local, common_data%kmesh_info, &
                         common_data%num_wann, common_data%num_kpts, common_data%dist_kpoints, &
                         error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call wann_hess_apply(hess, common_data%m_matrix_local, common_data%kmesh_info, a_loc, ka_loc, &
                         error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_from_local(common_data, ka_loc, ka, global_k, lglobal, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_spread_hessian_apply

  subroutine w90_spread_hessian_solve(common_data, rhs, x, tol, max_iter, niter, resid, info, &
                                      istdout, istderr, ierr, global)
    !! Solve K[X] = RHS at the current gauge, with K the Hessian of the spread, by conjugate
    !! gradients starting from X = 0.
    !!
    !! K does not determine the k-independent diagonal phase (it is its null space at a
    !! stationary point), so that component is removed from the right-hand side and X has none.
    !!
    !! K is positive only near a minimum of the spread. If a direction of non-positive
    !! curvature is met the iteration stops and info = 2; this is not an error (ierr = 0) and X
    !! is the last iterate. With RHS = -S, from w90_spread_gradient, X is the Newton step.
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge.

    use w90_comms, only: comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input, set_error_alloc
    use w90_wannierise_hessian, only: wann_hess_type, wann_hess_setup, wann_hess_solve

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(in) :: rhs(:, :, :)
    !! anti-Hermitian right-hand side; (num_wann, num_wann, number of k-points on this rank),
    !! ordered as m_matrix_local, or (num_wann, num_wann, num_kpts) if global is true. In the
    !! latter case only the k-points held by the calling rank are read.
    complex(kind=dp), intent(out) :: x(:, :, :)
    !! the solution X_k, same layout as rhs
    real(kind=dp), intent(in) :: tol
    !! the iteration stops when the norm of the residual is tol times that of the right-hand side
    integer, intent(in) :: max_iter
    !! maximum number of iterations (Hessian-vector products)
    integer, intent(out) :: niter
    !! number of iterations made
    real(kind=dp), intent(out) :: resid
    !! norm of the final residual, relative to that of the right-hand side
    integer, intent(out) :: info
    !! 0: converged, 1: max_iter reached, 2: stopped at a direction of non-positive curvature
    logical, intent(in), optional :: global
    !! if true the arrays hold all k-points and x is valid on every rank on return (default false)
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    type(wann_hess_type) :: hess
    complex(kind=dp), allocatable :: rhs_loc(:, :, :), x_loc(:, :, :)
    integer, allocatable :: global_k(:)
    integer :: nk3, istat
    logical :: lglobal, lbad

    ierr = 0
    niter = 0
    resid = 0.0_dp
    info = 0

    call spread_check_state(common_data, 'w90_spread_hessian_solve', error)
    if (.not. allocated(error) .and. (tol <= 0.0_dp .or. max_iter < 1)) then
      call set_error_input(error, 'Error: w90_spread_hessian_solve() needs tol > 0 and max_iter > 0', &
                           common_data%comm)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    lglobal = .false.
    if (present(global)) lglobal = global
    call spread_local_k(common_data, global_k)
    nk3 = size(global_k)
    if (lglobal) nk3 = common_data%num_kpts

    allocate (rhs_loc(common_data%num_wann, common_data%num_wann, size(global_k)), &
              x_loc(common_data%num_wann, common_data%num_wann, size(global_k)), stat=istat)

    ! the expected shape depends on the rank, so the error state has to be synchronised
    lbad = spread_bad_shape(rhs, common_data%num_wann, nk3) .or. spread_bad_shape(x, common_data%num_wann, nk3)
    if (lbad) then
      call set_error_input(error, 'Error: array argument of w90_spread_hessian_solve() has the wrong shape', &
                           common_data%comm)
    else if (istat /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in w90_spread_hessian_solve()', common_data%comm)
    else
      call comms_sync_error(common_data%comm, error, 0)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_to_local(rhs, rhs_loc, global_k, lglobal)

    call wann_hess_setup(hess, common_data%m_matrix_local, common_data%kmesh_info, &
                         common_data%num_wann, common_data%num_kpts, common_data%dist_kpoints, &
                         error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call wann_hess_solve(hess, common_data%m_matrix_local, common_data%kmesh_info, rhs_loc, x_loc, &
                         tol, max_iter, niter, resid, info, error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_from_local(common_data, x_loc, x, global_k, lglobal, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_spread_hessian_solve

  subroutine w90_spread_gradient_rate(common_data, dm0_local, dsdt, istdout, istderr, ierr, global)
    !! Rate of change of the gradient S of the spread when the overlaps between the Bloch
    !! states change at the rate dm0_local and the gauge is held fixed.
    !!
    !! This is the explicit time derivative of S for Bloch states that evolve in time. The
    !! gradient at the gauge V(t) then changes at the rate dS/dt = dsdt + K[A] - [A,S]/2, where
    !! A = V^dagger dV/dt and K is the Hessian (w90_spread_hessian_apply).
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge and u_matrix the gauge.
    !! Needs num_bands = num_wann.

    use w90_error_base, only: w90_error_type
    use w90_wannierise_hessian, only: wann_hess_type

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(in) :: dm0_local(:, :, :, :)
    !! rate of change of the overlaps between the Bloch states, d/dt <u_mk|u_nk+b>; same shape
    !! and k-point distribution as m_matrix_local. As the overlaps themselves, it must obey
    !! dm0^{k+b,-b} = (dm0^{k,b})^dagger.
    complex(kind=dp), intent(out) :: dsdt(:, :, :)
    !! rate of change of S_k; (num_wann, num_wann, number of k-points on this rank), ordered as
    !! m_matrix_local, or (num_wann, num_wann, num_kpts) if global is true
    logical, intent(in), optional :: global
    !! if true dsdt holds all k-points and is valid on every rank on return (default false)
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    type(wann_hess_type) :: hess
    complex(kind=dp), allocatable :: dsdt_loc(:, :, :)
    integer, allocatable :: global_k(:)
    logical :: lglobal

    ierr = 0
    lglobal = .false.
    if (present(global)) lglobal = global

    call spread_rate_local(common_data, 'w90_spread_gradient_rate', dm0_local, dsdt, lglobal, hess, &
                           dsdt_loc, global_k, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_from_local(common_data, dsdt_loc, dsdt, global_k, lglobal, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_spread_gradient_rate

  subroutine w90_gauge_velocity(common_data, dm0_local, eta, adot, tol, max_iter, niter, resid, &
                                info, istdout, istderr, ierr, global)
    !! Velocity of the gauge that keeps the Wannier functions maximally localised while the
    !! Bloch states evolve in time: the anti-Hermitian matrices A_k = V_k^dagger dV_k/dt that
    !! solve
    !!
    !!     K[A] = - dS/dt|_V - eta S
    !!
    !! where S is the gradient and K the Hessian of the spread at the current gauge V, and
    !! dS/dt|_V is the rate of change of S at fixed gauge (w90_spread_gradient_rate).
    !!
    !! Along dV/dt = V A the gradient then obeys dS/dt = -eta S - [A,S]/2: a gauge that is
    !! maximally localised (S = 0) stays so, and with eta > 0 a residual gradient, as left by
    !! a finite time step, decays at the rate eta instead of building up.
    !!
    !! The system is solved by conjugate gradients, as in w90_spread_hessian_solve; tol,
    !! max_iter, niter, resid and info have the same meaning. The solution has no
    !! k-independent diagonal phase.
    !!
    !! m_matrix_local must hold the overlaps in the Wannier gauge and u_matrix the gauge.
    !! Needs num_bands = num_wann.

    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input
    use w90_wannierise_hessian, only: wann_hess_type, wann_hess_solve

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(in) :: dm0_local(:, :, :, :)
    !! rate of change of the overlaps between the Bloch states, d/dt <u_mk|u_nk+b>; same shape
    !! and k-point distribution as m_matrix_local. As the overlaps themselves, it must obey
    !! dm0^{k+b,-b} = (dm0^{k,b})^dagger.
    real(kind=dp), intent(in) :: eta
    !! rate at which a residual gradient is damped, in the inverse of the unit of time of dm0_local
    complex(kind=dp), intent(out) :: adot(:, :, :)
    !! the gauge velocity A_k; (num_wann, num_wann, number of k-points on this rank), ordered as
    !! m_matrix_local, or (num_wann, num_wann, num_kpts) if global is true
    real(kind=dp), intent(in) :: tol
    !! the iteration stops when the norm of the residual is tol times that of the right-hand side
    integer, intent(in) :: max_iter
    !! maximum number of iterations (Hessian-vector products)
    integer, intent(out) :: niter
    !! number of iterations made
    real(kind=dp), intent(out) :: resid
    !! norm of the final residual, relative to that of the right-hand side
    integer, intent(out) :: info
    !! 0: converged, 1: max_iter reached, 2: stopped at a direction of non-positive curvature
    logical, intent(in), optional :: global
    !! if true adot holds all k-points and is valid on every rank on return (default false)
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    type(wann_hess_type) :: hess
    complex(kind=dp), allocatable :: rhs_loc(:, :, :), adot_loc(:, :, :)
    integer, allocatable :: global_k(:)
    logical :: lglobal

    ierr = 0
    niter = 0
    resid = 0.0_dp
    info = 0
    lglobal = .false.
    if (present(global)) lglobal = global

    if (tol <= 0.0_dp .or. max_iter < 1) then
      call set_error_input(error, 'Error: w90_gauge_velocity() needs tol > 0 and max_iter > 0', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ! dS/dt at fixed gauge
    call spread_rate_local(common_data, 'w90_gauge_velocity', dm0_local, adot, lglobal, hess, rhs_loc, &
                           global_k, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    rhs_loc = -rhs_loc - eta*hess%s
    allocate (adot_loc, mold=rhs_loc)

    call wann_hess_solve(hess, common_data%m_matrix_local, common_data%kmesh_info, rhs_loc, adot_loc, &
                         tol, max_iter, niter, resid, info, error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    call spread_from_local(common_data, adot_loc, adot, global_k, lglobal, error)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_gauge_velocity

  subroutine spread_rate_local(common_data, caller, dm0_local, array, lglobal, hess, dsdt_loc, global_k, error)
    !! Work shared by w90_spread_gradient_rate and w90_gauge_velocity: checks, the linearisation
    !! hess of the spread at the current gauge, and the rate of change dsdt_loc of the gradient
    !! at fixed gauge, in the k-distributed layout.
    !!
    !! The rate of change of the overlaps is first taken to the Wannier gauge,
    !! dM^{k,b}/dt = V_k^dagger dM0^{k,b}/dt V_{k+b}.

    use w90_comms, only: comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_input, set_error_alloc, set_error_fatal
    use w90_utility, only: utility_zgemm
    use w90_wannierise_hessian, only: wann_hess_type, wann_hess_setup, wann_hess_rate

    implicit none

    ! arguments
    type(lib_common_type), intent(in) :: common_data
    character(len=*), intent(in) :: caller
    complex(kind=dp), intent(in) :: dm0_local(:, :, :, :)
    complex(kind=dp), intent(in) :: array(:, :, :)
    !! the caller's gauge-matrix argument, for its shape only
    logical, intent(in) :: lglobal
    type(wann_hess_type), intent(out) :: hess
    complex(kind=dp), allocatable, intent(out) :: dsdt_loc(:, :, :)
    integer, allocatable, intent(out) :: global_k(:)
    type(w90_error_type), allocatable, intent(out) :: error

    ! local variables
    complex(kind=dp), allocatable :: dm_loc(:, :, :, :), ctmp(:, :), cv(:, :), cd(:, :)
    integer :: num_wann, nntot, nkl, nk3, istat, ikl, ik, nn
    logical :: lbad

    call spread_check_state(common_data, caller, error)
    if (allocated(error)) return

    if (.not. associated(common_data%u_matrix)) then
      call set_error_fatal(error, 'Error: u_matrix not set for call to '//caller//'()', common_data%comm)
      return
    else if (common_data%have_disentangled .or. common_data%num_bands /= common_data%num_wann) then
      call set_error_input(error, 'Error: '//caller//'() needs num_bands = num_wann', common_data%comm)
      return
    end if

    num_wann = common_data%num_wann
    nntot = common_data%kmesh_info%nntot
    call spread_local_k(common_data, global_k)
    nkl = size(global_k)
    nk3 = nkl
    if (lglobal) nk3 = common_data%num_kpts

    allocate (dsdt_loc(num_wann, num_wann, nkl), dm_loc(num_wann, num_wann, nntot, nkl), &
              ctmp(num_wann, num_wann), cv(num_wann, num_wann), cd(num_wann, num_wann), stat=istat)

    ! the expected shapes depend on the rank, so the error state has to be synchronised
    lbad = spread_bad_shape(array, num_wann, nk3) .or. any(shape(dm0_local) /= [num_wann, num_wann, nntot, nkl])
    if (lbad) then
      call set_error_input(error, 'Error: array argument of '//caller//'() has the wrong shape', common_data%comm)
    else if (istat /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in '//caller//'()', common_data%comm)
    else
      call comms_sync_error(common_data%comm, error, 0)
    end if
    if (allocated(error)) return

    do ikl = 1, nkl
      ik = global_k(ikl)
      do nn = 1, nntot
        ! V_k^dagger dM0 V_{k+b}
        cd = dm0_local(:, :, nn, ikl)
        cv = common_data%u_matrix(:, :, common_data%kmesh_info%nnlist(ik, nn))
        call utility_zgemm(ctmp, cd, 'N', cv, 'N', num_wann)
        cv = common_data%u_matrix(:, :, ik)
        call utility_zgemm(cd, cv, 'C', ctmp, 'N', num_wann)
        dm_loc(:, :, nn, ikl) = cd
      end do
    end do

    call wann_hess_setup(hess, common_data%m_matrix_local, common_data%kmesh_info, num_wann, &
                         common_data%num_kpts, common_data%dist_kpoints, error, common_data%comm)
    if (allocated(error)) return

    call wann_hess_rate(hess, common_data%m_matrix_local, common_data%kmesh_info, dm_loc, dsdt_loc, error, &
                        common_data%comm)
    if (allocated(error)) return
  end subroutine spread_rate_local

  subroutine spread_check_state(common_data, caller, error)
    !! checks shared by the w90_spread_* routines; the outcome is the same on all ranks
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_fatal, set_error_input

    implicit none

    type(lib_common_type), intent(in) :: common_data
    character(len=*), intent(in) :: caller
    type(w90_error_type), allocatable, intent(out) :: error

    if (.not. associated(common_data%m_matrix_local)) then
      call set_error_fatal(error, 'Error: m_matrix_local not set for call to '//caller//'()', common_data%comm)
    else if (.not. common_data%setup_complete) then
      call set_error_fatal(error, 'Error: kmesh is not set up for call to '//caller//'()', common_data%comm)
    else if (.not. allocated(common_data%dist_kpoints)) then
      call set_error_fatal(error, 'Error: k-point distribution not set for call to '//caller//'()', &
                           common_data%comm)
    else if (.not. allocated(common_data%wannier_data%centres)) then
      call set_error_fatal(error, 'Error: library not set up for call to '//caller//'()', common_data%comm)
    else if (common_data%gamma_only) then
      call set_error_input(error, 'Error: '//caller//'() is not available with gamma_only', common_data%comm)
    else if (common_data%lsitesymmetry) then
      call set_error_input(error, 'Error: '//caller//'() is not available with site_symmetry', common_data%comm)
    else if (common_data%wann_control%constrain%selective_loc) then
      call set_error_input(error, 'Error: '//caller//'() is not available with selective localisation', &
                           common_data%comm)
    else if (common_data%wann_control%use_ss_functional) then
      call set_error_input(error, 'Error: '//caller//'() is not available with use_ss_functional', &
                           common_data%comm)
    else if (common_data%wann_control%guiding_centres%enable) then
      call set_error_input(error, 'Error: '//caller//'() is not available with guiding_centres', &
                           common_data%comm)
    end if
  end subroutine spread_check_state

  subroutine spread_local_k(common_data, global_k)
    !! global indices of the k-points held by this rank, in the order of m_matrix_local
    use w90_comms, only: mpirank

    implicit none

    type(lib_common_type), intent(in) :: common_data
    integer, allocatable, intent(out) :: global_k(:)
    integer :: ik, ikl, rank

    rank = mpirank(common_data%comm)
    allocate (global_k(count(common_data%dist_kpoints == rank)))
    ikl = 0
    do ik = 1, common_data%num_kpts
      if (common_data%dist_kpoints(ik) == rank) then
        ikl = ikl + 1
        global_k(ikl) = ik
      end if
    end do
  end subroutine spread_local_k

  logical function spread_bad_shape(array, num_wann, nk3)
    !! whether a gauge-matrix argument has an unexpected shape
    implicit none

    complex(kind=dp), intent(in) :: array(:, :, :)
    integer, intent(in) :: num_wann, nk3

    spread_bad_shape = (size(array, 1) /= num_wann .or. size(array, 2) /= num_wann .or. size(array, 3) /= nk3)
  end function spread_bad_shape

  subroutine spread_to_local(array, array_loc, global_k, lglobal)
    !! copy a gauge-matrix argument into the k-distributed form used internally
    implicit none

    complex(kind=dp), intent(in) :: array(:, :, :)
    complex(kind=dp), intent(out) :: array_loc(:, :, :)
    integer, intent(in) :: global_k(:)
    logical, intent(in) :: lglobal
    integer :: ikl

    if (lglobal) then
      do ikl = 1, size(global_k)
        array_loc(:, :, ikl) = array(:, :, global_k(ikl))
      end do
    else
      array_loc = array
    end if
  end subroutine spread_to_local

  subroutine spread_from_local(common_data, array_loc, array, global_k, lglobal, error)
    !! return a k-distributed result in the layout the caller asked for
    use w90_comms, only: comms_allreduce
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_alloc

    implicit none

    type(lib_common_type), intent(in) :: common_data
    complex(kind=dp), intent(in) :: array_loc(:, :, :)
    complex(kind=dp), intent(out) :: array(:, :, :)
    integer, intent(in) :: global_k(:)
    logical, intent(in) :: lglobal
    type(w90_error_type), allocatable, intent(out) :: error

    complex(kind=dp), allocatable :: buffer(:, :, :) ! contiguous, whatever the caller passed
    integer :: ikl, istat

    if (lglobal) then
      allocate (buffer(size(array, 1), size(array, 2), size(array, 3)), stat=istat)
      if (istat /= 0) then
        call set_error_alloc(error, 'Error allocating buffer in spread_from_local', common_data%comm)
        return
      end if
      buffer = 0.0_dp
      do ikl = 1, size(global_k)
        buffer(:, :, global_k(ikl)) = array_loc(:, :, ikl)
      end do
      call comms_allreduce(buffer(1, 1, 1), size(buffer), 'SUM', error, common_data%comm)
      if (allocated(error)) return
      array = buffer
    else
      array = array_loc
    end if
  end subroutine spread_from_local

  subroutine w90_plot(common_data, istdout, istderr, ierr)
    !! performs a variety of plotting functions

    use w90_error_base, only: w90_error_type
    use w90_plot_mod, only: plot_main

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data ! inout due to ham_logical only

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0

    ! fixme(jj) what are our preconditions?

    call plot_main(common_data%atom_data, common_data%band_plot, common_data%dis_manifold, &
                   common_data%fermi_energy_list, common_data%fermi_surface_data, &
                   common_data%ham_logical, common_data%kmesh_info, common_data%kpt_latt, &
                   common_data%output_file, common_data%wvfn_read, common_data%real_space_ham, &
                   common_data%kpoint_path, common_data%print_output, common_data%wannier_data, &
                   common_data%wann_plot, common_data%ws_region, common_data%w90_calculation, &
                   common_data%ham_k, common_data%ham_r, common_data%m_matrix_local, &
                   common_data%u_matrix, common_data%u_matrix_opt, common_data%eigval, &
                   common_data%real_lattice, common_data%wannier_centres_translated, &
                   common_data%physics%bohr, common_data%irvec, common_data%mp_grid, &
                   common_data%ndegen, common_data%shift_vec, common_data%nrpts, &
                   common_data%num_bands, common_data%num_kpts, common_data%num_wann, &
                   common_data%rpt_origin, common_data%tran%mode, common_data%have_disentangled, &
                   common_data%lsitesymmetry, common_data%w90_system, common_data%seedname, &
                   istdout, common_data%timer, common_data%dist_kpoints, error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_plot

  subroutine w90_transport(common_data, istdout, istderr, ierr)
    !! performs a variety of transport calculations

    use w90_comms, only: mpirank, comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_transport_mod, only: tran_main

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data ! because of ham_logical

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0

    ! fixme(jj) what are our preconditions?

    ! currently tran_main is entirely serial
    if (mpirank(common_data%comm) == 0) then
      call tran_main(common_data%atom_data, common_data%dis_manifold, &
                     common_data%fermi_energy_list, common_data%ham_logical, common_data%kpt_latt, &
                     common_data%output_file, common_data%real_space_ham, common_data%tran, &
                     common_data%print_output, common_data%wannier_data, common_data%ws_region, &
                     common_data%w90_calculation, common_data%ham_k, common_data%ham_r, &
                     common_data%u_matrix, common_data%u_matrix_opt, common_data%eigval, &
                     common_data%real_lattice, common_data%wannier_centres_translated, &
                     common_data%irvec, common_data%mp_grid, common_data%ndegen, &
                     common_data%shift_vec, common_data%nrpts, common_data%num_bands, &
                     common_data%num_kpts, common_data%num_wann, common_data%rpt_origin, &
                     common_data%band_plot%mode, common_data%have_disentangled, &
                     common_data%lsitesymmetry, common_data%seedname, istdout, common_data%timer, &
                     error, common_data%comm)
    end if
    call comms_sync_error(common_data%comm, error, 0) ! this is necessary after root's excursion alone
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_transport

  subroutine w90_set_m_local(common_data, m_matrix_local) ! m_matrix_local_orig
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: m_matrix_local(:, :, :, :)

    common_data%m_matrix_local => m_matrix_local
  end subroutine w90_set_m_local

  subroutine w90_set_u_matrix(common_data, u_matrix)
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: u_matrix(:, :, :)

    common_data%u_matrix => u_matrix
  end subroutine w90_set_u_matrix

  subroutine w90_set_u_opt(common_data, u_matrix_opt)
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: u_matrix_opt(:, :, :)

    common_data%u_matrix_opt => u_matrix_opt
  end subroutine w90_set_u_opt

  subroutine w90_set_eigval(common_data, eigval)
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    real(kind=dp), intent(in), target :: eigval(:, :)

    common_data%eigval => eigval
  end subroutine w90_set_eigval

  subroutine w90_set_constant_bohr_to_ang(common_data, bohr_to_angstrom)
    !! used to set the bohr_to_angstrom value as used in the SCF code
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    real(kind=dp), intent(in) :: bohr_to_angstrom

    common_data%physics%bohr = bohr_to_angstrom
    common_data%physics%bohr_version_str = "-> Using Bohr value from linked main code"
  end subroutine w90_set_constant_bohr_to_ang

  subroutine w90_create_kmesh(common_data, istdout, istderr, ierr)
    !! causes w90 to calculate finite difference neighbour lists
    use w90_error_base, only: w90_error_type
    use w90_kmesh, only: kmesh_get

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error

    ierr = 0
    if (common_data%setup_complete) return

    call kmesh_get(common_data%kmesh_input, common_data%kmesh_info, common_data%print_output, &
                   common_data%kpt_latt, common_data%real_lattice, common_data%num_kpts, &
                   common_data%gamma_only, common_data%seedname, istdout, common_data%timer, &
                   error, common_data%comm)
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    common_data%setup_complete = .true.
  end subroutine w90_create_kmesh

  subroutine w90_get_nn(common_data, nn, istdout, istderr, ierr)
    !! probe w90 library for number of finite difference k-point neighbours
    implicit none

    ! arguments
    integer, intent(out) :: nn, ierr
    !! nn is the number of neighbours in F.D. scheme
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
    !! library data object

    if (.not. common_data%setup_complete) then
      call w90_create_kmesh(common_data, istdout, istderr, ierr)
      !! setup k-mesh (b vectors) if not already done (sets setup_complete)
      if (ierr > 0) return
    else
      ierr = 0
    end if

    nn = common_data%kmesh_info%nntot
  end subroutine w90_get_nn

  subroutine w90_get_nnkp(common_data, nnkp, istdout, istderr, ierr)
    !! probe w90 library for finite difference k-point neighbour indices
    implicit none

    integer, intent(out) :: nnkp(:, :), ierr
    !! nnkp must be dimensioned (n_neighbours, n_fbz)
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
    !! library data object

    if (.not. common_data%setup_complete) then
      call w90_create_kmesh(common_data, istdout, istderr, ierr)
      !! setup k-mesh (b vectors) if not already done (sets setup_complete)
      if (ierr > 0) return
    else
      ierr = 0
    end if

    nnkp = common_data%kmesh_info%nnlist
  end subroutine w90_get_nnkp

  subroutine w90_get_gkpb(common_data, gkpb, istdout, istderr, ierr)
    !! probe w90 library for the triple of reciprocal lattice translations determining phase in k'= k+b
    implicit none

    integer, intent(out) :: gkpb(:, :, :), ierr
    !! gkpb must be dimensioned (3,nk,nnb)
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
    !! library data object

    if (.not. common_data%setup_complete) then
      call w90_create_kmesh(common_data, istdout, istderr, ierr)
      !! setup k-mesh (b vectors) if not already done (sets setup_complete)
      if (ierr > 0) return
    else
      ierr = 0
    end if

    gkpb = common_data%kmesh_info%nncell
  end subroutine w90_get_gkpb

  subroutine w90_get_centres(common_data, centres)
    !! probes w90 library for (current) wannier centres
    implicit none

    real(kind=dp), intent(out) :: centres(:, :)
    !! must be allocated with size >= n_wannier
    type(lib_common_type), intent(in) :: common_data
    !! library data object

    centres = common_data%wannier_data%centres
  end subroutine w90_get_centres

  subroutine w90_get_spreads(common_data, spreads)
    !! probes w90 library for (current) wannier spreads
    implicit none

    real(kind=dp), intent(out) :: spreads(:)
    !! must be allocated with size >= n_wannier
    type(lib_common_type), intent(in) :: common_data
    !! library data object

    spreads = common_data%wannier_data%spreads
  end subroutine w90_get_spreads

  subroutine w90_get_num_excl_bands(common_data, num_excl_bands)
    implicit none

    integer, intent(out) :: num_excl_bands
    !! number of excluded bands, for sizing array arg of w90_get_excl_bands
    type(lib_common_type), intent(in) :: common_data
    !! library data object

    if (.not. allocated(common_data%exclude_bands)) then
      num_excl_bands = 0
    else
      num_excl_bands = size(common_data%exclude_bands(:))
    end if
  end subroutine w90_get_num_excl_bands

  subroutine w90_get_excl_bands(common_data, excl_bands, istdout, istderr, ierr)
    use w90_error, only: w90_error_type, set_error_fatal
    implicit none

    integer, allocatable, intent(inout) :: excl_bands(:)
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    !! must be allocated with size >= num_excl_bands
    type(lib_common_type), intent(in) :: common_data
    !! library data object

    type(w90_error_type), allocatable :: error

    ierr = 0

    if (.not. allocated(excl_bands)) then
      call set_error_fatal(error, &
                           'Error: array argument excl_bands in get_excl_bands() call is not allocated', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (.not. allocated(common_data%exclude_bands)) then
      call set_error_fatal(error, &
                           'Error: common_data%exclude_bands in get_excl_bands() call is not allocated', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(excl_bands) < size(common_data%exclude_bands)) then
      call set_error_fatal(error, &
                           'Error: array argument excl_bands in get_excl_bands() call is incorrectly sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else
      excl_bands(:) = common_data%exclude_bands(:)
    end if
  end subroutine w90_get_excl_bands

  subroutine w90_get_proj(common_data, n, site, l, m, s, rad, x, z, sqa, zona, istdout, istderr, ierr)
    !! probes library data object and returns arrays describing a list of projections
    !! projectors defined either in .win file or passed (using same syntax) through w90_setopt
    !! array arguments assumed allocated at call
    !! array arguments must have length >= number of projectors (checked here)
    !! s is +1 or -1 if spinors = .true., and 0 otherwise
    use w90_error, only: w90_error_type, set_error_fatal
    implicit none
    integer, intent(in) :: istdout, istderr
    integer, intent(inout) :: n, l(:), m(:), s(:)
    !! number of projectors, angular, orbital and spin numbers
    integer, intent(inout) :: rad(:)
    !! radial function defining projector
    integer, intent(out) :: ierr
    !! ierr returned > 0 in case of error
    real(kind=dp), intent(inout) :: site(:, :)
    !! projector origin (kind, site of kind)
    real(kind=dp), intent(inout) :: sqa(:, :), z(:, :), x(:, :), zona(:)
    !! spin quantisation axis, z- an x-axes
    type(lib_common_type), intent(in), target :: common_data
    !! library data object

    ! local variables
    integer :: ip
    type(proj_type), pointer :: proj
    type(w90_error_type), allocatable :: error

    ierr = 0

    if (.not. allocated(common_data%proj_input)) then
      call set_error_fatal(error, &
                           'Error: projectors are not setup in Wannier90 library when requested via get_proj()', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    n = size(common_data%proj_input)

    ! check allocation of main output arrays
    if (size(l) < n) then
      call set_error_fatal(error, 'Error: array argument l in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(m) < n) then
      call set_error_fatal(error, 'Error: array argument m in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(s) < n) then
      call set_error_fatal(error, 'Error: array argument s in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(site, 2) < n) then
      call set_error_fatal(error, 'Error: array argument site in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(sqa, 2) < n) then
      call set_error_fatal(error, 'Error: array argument sqa in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(sqa, 2) < n) then
      call set_error_fatal(error, 'Error: array argument sqa in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(z, 2) < n) then
      call set_error_fatal(error, 'Error: array argument z in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    elseif (size(x, 2) < n) then
      call set_error_fatal(error, 'Error: array argument x in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    else if (size(rad) < n) then
      call set_error_fatal(error, 'Error: array argument rad in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
    if (size(zona) < n) then
      call set_error_fatal(error, 'Error: array argument zona in get_proj() call is insufficiently sized', common_data%comm)
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    do ip = 1, n
      proj => common_data%proj_input(ip)
      l(ip) = proj%l
      m(ip) = proj%m
      if (common_data%w90_system%spinors) then
        s(ip) = proj%s
      else
        s(ip) = 0
      end if
      site(1:3, ip) = proj%site(1:3)
      sqa(1:3, ip) = proj%s_qaxis(1:3)
      z(1:3, ip) = proj%z(1:3)
      x(1:3, ip) = proj%x(1:3)
      rad(ip) = proj%radial
      zona(ip) = proj%zona
    end do
  end subroutine w90_get_proj

  subroutine w90_set_comm(common_data, comm)
#ifdef W90_MPI08
    use mpi_f08
#endif
    implicit none

#ifdef W90_MPIH
    include 'mpif.h'
#endif

    type(lib_common_type), intent(inout) :: common_data
#ifdef W90_MPI08
    type(mpi_comm), intent(in) :: comm
#else
    integer, intent(in) :: comm
#endif
    common_data%comm%comm = comm
  end subroutine w90_set_comm

  subroutine w90_set_comm_integer(common_data, comm)
    implicit none

    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: comm
#ifdef W90_MPI08
    ! MPI_VAL is the internal integer component used within MPI handle derived types
    ! This can safely be set by a passed in integer and allows greater freedom in the
    ! interoperability between a higher level program compiled with any version of
    ! MPI library support, mpif.h or mpi.f90 or mpif08.
    common_data%comm%comm%MPI_VAL = comm
#else
    common_data%comm%comm = comm
#endif
  end subroutine w90_set_comm_integer

  subroutine w90_print_info(common_data, istdout, istderr, ierr)
    use w90_error_base, only: w90_error_type
    use w90_readwrite, only: w90_readwrite_write_header
    use w90_wannier90_readwrite, only: w90_wannier90_readwrite_write
    use w90_comms, only: mpisize, mpirank

    implicit none

    ! arguments
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data

    ! local variables
    type(w90_error_type), allocatable :: error
    integer :: mpi_size

    ierr = 0

    if (mpirank(common_data%comm) == 0) then
      mpi_size = mpisize(common_data%comm)
      ! write jazzy header info
      call w90_readwrite_write_header(common_data%physics%bohr_version_str, &
                                      common_data%physics%constants_version_str1, &
                                      common_data%physics%constants_version_str2, &
                                      mpi_size, istdout)
    end if

    ! write simulation details
    call w90_wannier90_readwrite_write(common_data%atom_data, common_data%band_plot, &
                                       common_data%dis_control, common_data%dis_spheres, &
                                       common_data%fermi_energy_list, &
                                       common_data%fermi_surface_data, common_data%kpt_latt, &
                                       common_data%output_file, common_data%wvfn_read, &
                                       common_data%wann_control, common_data%proj, &
                                       common_data%proj_input, common_data%real_space_ham, &
                                       common_data%select_proj, common_data%kpoint_path, &
                                       common_data%tran, common_data%print_output, &
                                       common_data%wannier_data, common_data%wann_plot, &
                                       common_data%w90_calculation, common_data%real_lattice, &
                                       common_data%sitesym%symmetrize_eps, common_data%mp_grid, &
                                       common_data%num_bands, common_data%num_kpts, &
                                       common_data%num_proj, common_data%num_wann, &
                                       common_data%optimisation, .false., common_data%gamma_only, &
                                       common_data%lsitesymmetry, common_data%w90_system%spinors, &
                                       common_data%use_bloch_phases, istdout)

    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if
  end subroutine w90_print_info

  subroutine w90_print_timings(common_data, istdout)
    use w90_comms, only: mpisize, mpirank
    use w90_io, only: io_print_timings

    implicit none

    ! arguments
    integer, intent(in) :: istdout
    type(lib_common_type), intent(inout) :: common_data

    ! io_print_timings does not test for iprint or rank being root
    ! adopt latter condition here--iprint irrelevant when this function is explicitly requested
    if (mpirank(common_data%comm) == 0) then
      call io_print_timings(common_data%timer, istdout)
    end if
  end subroutine w90_print_timings

  subroutine w90_set_option_text(common_data, keyword, text)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword, text
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%txtdata = text
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_text

  subroutine w90_set_option_logical(common_data, keyword, boolarg)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    logical, intent(in) :: boolarg
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%ldata = boolarg
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_logical

  subroutine w90_set_option_i1d(common_data, keyword, arr)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    integer, intent(in) :: arr(:)
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%i1d = arr ! this causes an automatic allocation
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_i1d

  subroutine w90_set_option_i2d(common_data, keyword, arr)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    integer, intent(in) :: arr(:, :)
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%i2d = arr
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_i2d

  subroutine w90_set_option_int(common_data, keyword, ival)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    integer, intent(in) :: ival
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%idata = ival
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_int

  subroutine w90_set_option_r1d(common_data, keyword, arr)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    real(kind=dp), intent(in) :: arr(:)
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%r1d = arr
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_r1d

  subroutine w90_set_option_r2d(common_data, keyword, arr)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    real(kind=dp), intent(in) :: arr(:, :)
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%r2d = arr
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_r2d

  subroutine w90_set_option_c2d(common_data, keyword, arr)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    character(len=*), intent(in) :: arr(:)
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%c2d = arr
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_c2d

  subroutine w90_set_option_real(common_data, keyword, rval)
    use w90_readwrite, only: init_settings, expand_settings

    implicit none

    character(*), intent(in) :: keyword
    real(kind=dp), intent(in) :: rval
    type(lib_common_type), intent(inout) :: common_data
    integer :: i

    if (.not. allocated(common_data%settings%entries)) call init_settings(common_data%settings)
    i = common_data%settings%num_entries + 1
    common_data%settings%entries(i)%keyword = keyword
    common_data%settings%entries(i)%rdata = rval
    common_data%settings%num_entries = i
    if (common_data%settings%num_entries == common_data%settings%num_entries_max) then
      call expand_settings(common_data%settings)
    end if
  end subroutine w90_set_option_real

  subroutine w90_distribute_kpts(common_data, num_kpts, mpi_size, dist_k, istdout, istderr, ierr)
    !! provide a distribution of num_kpts k-points across mpi_size MPI ranks
    ! should be called from all ranks in a parallel environment for error propagation
    use w90_comms, only: comms_sync_error
    use w90_error_base, only: w90_error_type
    use w90_error, only: set_error_fatal

    implicit none

    ! arguments
    integer, intent(in) :: num_kpts
    !! number of k-points
    integer, intent(in) :: mpi_size
    !! number of ranks in MPI communicator
    integer, intent(in) :: istdout, istderr
    !! destination for error messages
    integer, intent(inout), allocatable :: dist_k(:)
    !! already allocated array
    !! assigned here such that dist_k(i) = rank handling kpt i
    !! size and allocation status are tested
    integer, intent(out) :: ierr
    !! return code, nonzero in case of error
    type(lib_common_type), intent(in) :: common_data
    !! library object: only the communicator type is referenced

    ! local variables
    type(w90_error_type), allocatable :: error
    integer :: ctr, i, nkl

    ierr = 0

    if (mpi_size < 1) then
      call set_error_fatal(error, 'Error: mpi_size < 1 in w90_distribute_kpts call.', common_data%comm)
    elseif (num_kpts < 1) then
      call set_error_fatal(error, 'Error: num_kpts < 1 in w90_distribute_kpts call.', common_data%comm)
    elseif (.not. allocated(dist_k)) then
      call set_error_fatal(error, 'Error: dist_k not allocated in w90_distribute_kpts call.', common_data%comm)
    elseif (size(dist_k) < num_kpts) then
      call set_error_fatal(error, 'Error: size(dist_k) < num_kpts in w90_distribute_kpts call.', common_data%comm)
    end if
    if (allocated(error)) then
      call prterr(error, ierr, istdout, istderr, common_data%comm)
      return
    end if

    ctr = 0
    do i = 0, mpi_size - 1
      nkl = num_kpts/mpi_size ! number of kpoints per rank
      if (mod(num_kpts, mpi_size) > i) nkl = nkl + 1
      if (nkl > 0) then
        dist_k(ctr + 1:ctr + nkl) = i
        ctr = ctr + nkl
      end if
    end do
  end subroutine w90_distribute_kpts

  subroutine w90_free(common_data)
    type(lib_common_type), intent(inout) :: common_data
    type(lib_common_type) :: blank   ! default-initialised, nothing allocated
    common_data = blank
  end subroutine

end module w90_library
