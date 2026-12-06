!-*- mode: F90 -*-!
!------------------------------------------------------------!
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
!                                                            !
!  w90_wannierise_hessian: second derivatives of the spread  !
!                                                            !
!------------------------------------------------------------!

module w90_wannierise_hessian

  !! Gradient and Hessian-vector product of the Marzari-Vanderbilt spread
  !!
  !! Notation. With \(M^{k,b}\) the overlaps in the current gauge \(V_k\),
  !! \(\phi_n^{k,b}=\mathrm{Im}\ln M_{nn}^{k,b}\), the centres
  !! \(\bar r_n=-\frac{1}{N_k}\sum_{k,b}w_b\,b\,\phi_n^{k,b}\) and
  !! \(q_n^{k,b}=\phi_n^{k,b}+b\cdot\bar r_n\), define
  !! \(c_n^{k,b}=-2\,\overline{M_{nn}^{k,b}}-2i\,q_n^{k,b}/M_{nn}^{k,b}\),
  !! \(C^{k,b}=\mathrm{diag}(c_n^{k,b})\) and
  !! \(G_k=V_k^\dagger\Gamma_k=2\sum_b w_b M^{k,b}C^{k,b}\).
  !!
  !! The gradient is \(S_k=\mathrm{skew}(G_k)\) and \(H_k=\mathrm{herm}(G_k)\).
  !! Both are derivatives of \(N_k\Omega\) in the metric
  !! \(\mathrm{Re}\sum_k\mathrm{Tr}(X_k^\dagger Y_k)\), so that for a step
  !! \(V_k\to V_k e^{\epsilon A_k}\) with anti-Hermitian \(A_k\)
  !! \(d\Omega/d\epsilon=\frac{1}{N_k}\sum_k\mathrm{Re\,Tr}(A_k^\dagger S_k)\).
  !! In terms of the array built by wann_domega, \(S_k=-N_k\,\)cdodq.
  !!
  !! The Hessian-vector product is
  !! \(K[A]_k=\mathrm{skew}(V_k^\dagger\delta\Gamma_k)-\frac12\{A_k,H_k\}\) with
  !! \(V_k^\dagger\delta\Gamma_k=2\sum_b w_b\,(M^{k,b}A_{k+b}C^{k,b}+M^{k,b}\delta C^{k,b})\).
  !! It is self-adjoint and its quadratic form is the second derivative of
  !! \(N_k\Omega\) along \(V e^{\epsilon A}\).
  !!
  !! All arrays in this module are distributed over k-points in the same way
  !! as m_matrix_loc. This module must not depend on w90_wannierise_mod.

  use w90_constants, only: dp, cmplx_0, cmplx_i
  use w90_comms, only: w90_comm_type, comms_allreduce, mpirank
  use w90_error, only: w90_error_type, set_error_alloc, set_error_fatal
  use w90_types, only: kmesh_info_type
  use w90_utility, only: utility_zgemm

  implicit none

  private

  public :: wann_hess_type
  public :: wann_hess_setup
  public :: wann_hess_apply
  public :: wann_hess_inner
  public :: wann_hess_project_phase
  public :: wann_hess_solve
  public :: wann_hess_rate

  type wann_hess_type
    !! Linearisation of the spread functional at the current overlaps
    integer :: num_wann = 0
    !! number of Wannier functions
    integer :: num_kpts = 0
    !! total number of k-points
    integer :: nkrank = 0
    !! number of k-points on this rank
    integer, allocatable :: global_k(:)
    !! global index of each local k-point, (nkrank)
    real(kind=dp), allocatable :: rave(:, :)
    !! Wannier centres, (3, num_wann)
    real(kind=dp), allocatable :: q(:, :, :)
    !! q_n^{k,b}, (num_wann, nntot, nkrank)
    complex(kind=dp), allocatable :: c(:, :, :)
    !! c_n^{k,b}, (num_wann, nntot, nkrank)
    complex(kind=dp), allocatable :: s(:, :, :)
    !! gradient S_k, anti-Hermitian, (num_wann, num_wann, nkrank)
    complex(kind=dp), allocatable :: h(:, :, :)
    !! Hermitian part H_k, (num_wann, num_wann, nkrank)
  end type wann_hess_type

  real(kind=dp), parameter :: eps_mnn = 1.0e-12_dp
  !! diagonal overlaps smaller than this make the functional non-differentiable

contains

  !================================================!
  subroutine wann_hess_setup(hess, m_matrix_loc, kmesh_info, num_wann, num_kpts, dist_k, error, &
                             comm, csheet, sheet)
    !================================================!
    !
    !! Linearise the spread functional at the overlaps m_matrix_loc:
    !! centres, q, c, the gradient S and the Hermitian part H
    !
    !================================================!

    implicit none

    ! arguments
    type(wann_hess_type), intent(out) :: hess
    type(kmesh_info_type), intent(in) :: kmesh_info
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    integer, intent(in) :: num_wann, num_kpts
    integer, intent(in) :: dist_k(:)
    !! dist_k(i) is the rank holding k-point i

    complex(kind=dp), intent(in) :: m_matrix_loc(:, :, :, :)
    !! overlaps in the current gauge, (>=num_wann, >=num_wann, nntot, nkrank)
    complex(kind=dp), intent(in), optional :: csheet(:, :, :)
    real(kind=dp), intent(in), optional :: sheet(:, :, :)
    !! choice of branch cut for Im ln M_nn, as set by wann_phases; (num_wann, nntot, num_kpts)
    !! if absent the principal branch is used

    ! local variables
    complex(kind=dp), allocatable :: g(:, :)
    complex(kind=dp) :: mnn
    real(kind=dp) :: phi
    integer :: ierr, my_node_id, nkrank, nntot
    integer :: i, n, nn, nkp, nkp_loc
    logical :: lsheet

    my_node_id = mpirank(comm)
    nkrank = count(dist_k == my_node_id)
    nntot = kmesh_info%nntot
    lsheet = present(csheet) .and. present(sheet)

    hess%num_wann = num_wann
    hess%num_kpts = num_kpts
    hess%nkrank = nkrank

    allocate (hess%global_k(nkrank), hess%rave(3, num_wann), hess%q(num_wann, nntot, nkrank), &
              hess%c(num_wann, nntot, nkrank), hess%s(num_wann, num_wann, nkrank), &
              hess%h(num_wann, num_wann, nkrank), g(num_wann, num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in wann_hess_setup', comm)
      return
    end if

    nkp_loc = 0
    do i = 1, num_kpts
      if (dist_k(i) == my_node_id) then
        nkp_loc = nkp_loc + 1
        hess%global_k(nkp_loc) = i
      end if
    end do

    ! phases of the diagonal overlaps (kept in q until the centres are known)
    hess%rave = 0.0_dp
    do nkp_loc = 1, nkrank
      nkp = hess%global_k(nkp_loc)
      do nn = 1, nntot
        do n = 1, num_wann
          mnn = m_matrix_loc(n, n, nn, nkp_loc)
          if (abs(mnn) < eps_mnn) then
            call set_error_fatal(error, 'Error in wann_hess_setup: a diagonal overlap M_nn vanishes, '// &
                                 'the spread is not differentiable in this gauge', comm)
            return
          end if
          if (lsheet) then
            phi = aimag(log(csheet(n, nn, nkp)*mnn)) - sheet(n, nn, nkp)
          else
            phi = aimag(log(mnn))
          end if
          hess%q(n, nn, nkp_loc) = phi
          hess%rave(:, n) = hess%rave(:, n) - kmesh_info%wb(nn)*kmesh_info%bk(:, nn, nkp)*phi
        end do
      end do
    end do
    hess%rave = hess%rave/real(num_kpts, dp)

    call comms_allreduce(hess%rave(1, 1), 3*num_wann, 'SUM', error, comm)
    if (allocated(error)) return

    ! q, c and G_k = 2 sum_b w_b M^{k,b} C^{k,b}
    do nkp_loc = 1, nkrank
      nkp = hess%global_k(nkp_loc)
      g = cmplx_0
      do nn = 1, nntot
        do n = 1, num_wann
          mnn = m_matrix_loc(n, n, nn, nkp_loc)
          hess%q(n, nn, nkp_loc) = hess%q(n, nn, nkp_loc) &
                                   + sum(kmesh_info%bk(:, nn, nkp)*hess%rave(:, n))
          hess%c(n, nn, nkp_loc) = -2.0_dp*conjg(mnn) - 2.0_dp*cmplx_i*hess%q(n, nn, nkp_loc)/mnn
          g(:, n) = g(:, n) + 2.0_dp*kmesh_info%wb(nn)*m_matrix_loc(1:num_wann, n, nn, nkp_loc) &
                    *hess%c(n, nn, nkp_loc)
        end do
      end do
      hess%s(:, :, nkp_loc) = 0.5_dp*(g - conjg(transpose(g)))
      hess%h(:, :, nkp_loc) = 0.5_dp*(g + conjg(transpose(g)))
    end do

    deallocate (g, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating workspace in wann_hess_setup', comm)
      return
    end if

  end subroutine wann_hess_setup

  !================================================!
  subroutine wann_hess_apply(hess, m_matrix_loc, kmesh_info, a_loc, ka_loc, error, comm)
    !================================================!
    !
    !! Hessian-vector product K[A] for a set of anti-Hermitian steps A_k
    !
    !================================================!

    implicit none

    ! arguments
    type(wann_hess_type), intent(in) :: hess
    type(kmesh_info_type), intent(in) :: kmesh_info
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    complex(kind=dp), intent(in) :: m_matrix_loc(:, :, :, :)
    !! the overlaps hess was set up with
    complex(kind=dp), intent(in) :: a_loc(:, :, :)
    !! A_k, (num_wann, num_wann, nkrank)
    complex(kind=dp), intent(out) :: ka_loc(:, :, :)
    !! K[A]_k, (num_wann, num_wann, nkrank)

    ! local variables
    complex(kind=dp), allocatable :: a_glob(:, :, :), dmd(:, :, :), cw1(:, :), cw2(:, :)
    integer :: ierr, num_wann, num_kpts, nkrank, nntot
    integer :: n, nn, nkp, nkp2, nkp_loc

    num_wann = hess%num_wann
    num_kpts = hess%num_kpts
    nkrank = hess%nkrank
    nntot = kmesh_info%nntot

    allocate (a_glob(num_wann, num_wann, num_kpts), dmd(num_wann, nntot, nkrank), &
              cw1(num_wann, num_wann), cw2(num_wann, num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in wann_hess_apply', comm)
      return
    end if

    ! A at k+b may live on another rank: replicate A on all ranks
    a_glob = cmplx_0
    do nkp_loc = 1, nkrank
      a_glob(:, :, hess%global_k(nkp_loc)) = a_loc(1:num_wann, 1:num_wann, nkp_loc)
    end do
    call comms_allreduce(a_glob(1, 1, 1), num_wann*num_wann*num_kpts, 'SUM', error, comm)
    if (allocated(error)) return

    ! diagonal of dM^{k,b} = -A_k M^{k,b} + M^{k,b} A_{k+b}
    do nkp_loc = 1, nkrank
      nkp = hess%global_k(nkp_loc)
      do nn = 1, nntot
        nkp2 = kmesh_info%nnlist(nkp, nn)
        do n = 1, num_wann
          dmd(n, nn, nkp_loc) = -sum(a_loc(n, 1:num_wann, nkp_loc)*m_matrix_loc(1:num_wann, n, nn, nkp_loc)) &
                                + sum(m_matrix_loc(n, 1:num_wann, nn, nkp_loc)*a_glob(:, n, nkp2))
        end do
      end do
    end do

    ! skew(V^dagger dGamma)
    call hess_response(hess, m_matrix_loc, kmesh_info, dmd, ka_loc, error, comm, a_glob=a_glob)
    if (allocated(error)) return

    ! -1/2 {A, H}
    do nkp_loc = 1, nkrank
      call utility_zgemm(cw1, a_loc(1:num_wann, 1:num_wann, nkp_loc), 'N', hess%h(:, :, nkp_loc), 'N', &
                         num_wann)
      call utility_zgemm(cw2, hess%h(:, :, nkp_loc), 'N', a_loc(1:num_wann, 1:num_wann, nkp_loc), 'N', &
                         num_wann)
      ka_loc(1:num_wann, 1:num_wann, nkp_loc) = ka_loc(1:num_wann, 1:num_wann, nkp_loc) - 0.5_dp*(cw1 + cw2)
    end do

    deallocate (a_glob, dmd, cw1, cw2, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating workspace in wann_hess_apply', comm)
      return
    end if

  end subroutine wann_hess_apply

  !================================================!
  subroutine wann_hess_solve(hess, m_matrix_loc, kmesh_info, rhs_loc, x_loc, tol, max_iter, niter, &
                             resid, info, error, comm)
    !================================================!
    !
    !! Solve K[X] = RHS by conjugate gradients, starting from X = 0.
    !!
    !! The k-independent diagonal phase, which K does not determine, is
    !! projected out of the right-hand side and of every product: the system
    !! solved is P K P X = P RHS and the solution has no such component.
    !!
    !! The iteration stops when the residual has dropped by the factor tol,
    !! after max_iter products, or when a search direction of non-positive
    !! curvature is met (K is positive only close to a minimum of the spread).
    !! In the last two cases X is the last iterate.
    !
    !================================================!

    implicit none

    ! arguments
    type(wann_hess_type), intent(in) :: hess
    type(kmesh_info_type), intent(in) :: kmesh_info
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    complex(kind=dp), intent(in) :: m_matrix_loc(:, :, :, :)
    !! the overlaps hess was set up with
    complex(kind=dp), intent(in) :: rhs_loc(:, :, :)
    !! right-hand side, anti-Hermitian, (num_wann, num_wann, nkrank)
    complex(kind=dp), intent(out) :: x_loc(:, :, :)
    !! solution, (num_wann, num_wann, nkrank)
    real(kind=dp), intent(in) :: tol
    !! requested reduction of the residual norm
    integer, intent(in) :: max_iter
    !! maximum number of Hessian-vector products
    integer, intent(out) :: niter
    !! number of Hessian-vector products made
    real(kind=dp), intent(out) :: resid
    !! norm of the residual relative to that of the right-hand side
    integer, intent(out) :: info
    !! 0: converged, 1: max_iter reached, 2: non-positive curvature

    ! local variables
    complex(kind=dp), allocatable :: r(:, :, :), p(:, :, :), kp(:, :, :)
    real(kind=dp) :: rr, rr_new, rhs_norm, pkp, alpha
    integer :: ierr, iter, num_wann, nkrank

    num_wann = hess%num_wann
    nkrank = hess%nkrank
    niter = 0
    resid = 0.0_dp
    info = 0

    allocate (r(num_wann, num_wann, nkrank), p(num_wann, num_wann, nkrank), &
              kp(num_wann, num_wann, nkrank), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in wann_hess_solve', comm)
      return
    end if

    x_loc = cmplx_0
    r = rhs_loc(1:num_wann, 1:num_wann, 1:nkrank)
    call wann_hess_project_phase(r, hess%num_kpts, error, comm)
    if (allocated(error)) return
    call wann_hess_inner(r, r, rr, error, comm)
    if (allocated(error)) return

    rhs_norm = sqrt(rr)
    if (rhs_norm <= tiny(1.0_dp)) return ! nothing to solve for

    p = r
    info = 1
    do iter = 1, max_iter
      call wann_hess_apply(hess, m_matrix_loc, kmesh_info, p, kp, error, comm)
      if (allocated(error)) return
      call wann_hess_project_phase(kp, hess%num_kpts, error, comm)
      if (allocated(error)) return
      call wann_hess_inner(p, kp, pkp, error, comm)
      if (allocated(error)) return
      niter = iter

      if (pkp <= 0.0_dp) then
        info = 2
        exit
      end if

      alpha = rr/pkp
      x_loc(1:num_wann, 1:num_wann, 1:nkrank) = x_loc(1:num_wann, 1:num_wann, 1:nkrank) + alpha*p
      r = r - alpha*kp
      call wann_hess_inner(r, r, rr_new, error, comm)
      if (allocated(error)) return

      if (sqrt(rr_new) <= tol*rhs_norm) then
        rr = rr_new
        info = 0
        exit
      end if

      p = r + (rr_new/rr)*p
      rr = rr_new
    end do
    resid = sqrt(rr)/rhs_norm

    deallocate (r, p, kp, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating workspace in wann_hess_solve', comm)
      return
    end if

  end subroutine wann_hess_solve

  !================================================!
  subroutine wann_hess_rate(hess, m_matrix_loc, kmesh_info, dm_loc, ds_loc, error, comm)
    !================================================!
    !
    !! Rate of change of the gradient S when the overlaps change at the rate
    !! dm_loc while the gauge is held fixed:
    !! dS_k/dt = skew( 2 sum_b w_b ( dM^{k,b}/dt C^{k,b} + M^{k,b} dC^{k,b}/dt ) ).
    !!
    !! dm_loc is given in the same (Wannier) gauge as m_matrix_loc, and must
    !! obey the same relation between neighbours as the overlaps do,
    !! dM^{k+b,-b}/dt = (dM^{k,b}/dt)^dagger.
    !!
    !! For the change of the overlaps due to a gauge step A,
    !! dM^{k,b} = -A_k M^{k,b} + M^{k,b} A_{k+b}, the result is K[A] - [A,S]/2.
    !
    !================================================!

    implicit none

    ! arguments
    type(wann_hess_type), intent(in) :: hess
    type(kmesh_info_type), intent(in) :: kmesh_info
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    complex(kind=dp), intent(in) :: m_matrix_loc(:, :, :, :)
    !! the overlaps hess was set up with
    complex(kind=dp), intent(in) :: dm_loc(:, :, :, :)
    !! rate of change of the overlaps, (>=num_wann, >=num_wann, nntot, nkrank)
    complex(kind=dp), intent(out) :: ds_loc(:, :, :)
    !! rate of change of the gradient, (num_wann, num_wann, nkrank)

    ! local variables
    complex(kind=dp), allocatable :: dmd(:, :, :)
    integer :: ierr, n, nn, nkp_loc

    allocate (dmd(hess%num_wann, kmesh_info%nntot, hess%nkrank), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in wann_hess_rate', comm)
      return
    end if

    do nkp_loc = 1, hess%nkrank
      do nn = 1, kmesh_info%nntot
        do n = 1, hess%num_wann
          dmd(n, nn, nkp_loc) = dm_loc(n, n, nn, nkp_loc)
        end do
      end do
    end do

    call hess_response(hess, m_matrix_loc, kmesh_info, dmd, ds_loc, error, comm, x_loc=dm_loc)
    if (allocated(error)) return

    deallocate (dmd, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating workspace in wann_hess_rate', comm)
      return
    end if

  end subroutine wann_hess_rate

  !================================================!
  subroutine hess_response(hess, m_matrix_loc, kmesh_info, dmd, ds_loc, error, comm, a_glob, x_loc)
    !================================================!
    !
    !! First-order change of the gradient for a first-order change of the overlaps:
    !! ds_k = skew( 2 sum_b w_b ( X^{k,b} C^{k,b} + M^{k,b} dC^{k,b} ) ).
    !!
    !! dC^{k,b} follows from dmd, the change of the diagonal overlaps M_nn^{k,b}.
    !! X^{k,b} is M^{k,b} A_{k+b} if a_glob is present (gauge step), and
    !! x_loc(:,:,b,k) otherwise (explicit change of the overlaps).
    !
    !================================================!

    implicit none

    ! arguments
    type(wann_hess_type), intent(in) :: hess
    type(kmesh_info_type), intent(in) :: kmesh_info
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    complex(kind=dp), intent(in) :: m_matrix_loc(:, :, :, :)
    complex(kind=dp), intent(in) :: dmd(:, :, :)
    !! change of M_nn^{k,b}, (num_wann, nntot, nkrank)
    complex(kind=dp), intent(out) :: ds_loc(:, :, :)
    !! (num_wann, num_wann, nkrank)
    complex(kind=dp), intent(in), optional :: a_glob(:, :, :)
    !! A_k on all k-points, (num_wann, num_wann, num_kpts)
    complex(kind=dp), intent(in), optional :: x_loc(:, :, :, :)
    !! (>=num_wann, >=num_wann, nntot, nkrank)

    ! local variables
    complex(kind=dp), allocatable :: g(:, :), cm(:, :), cx(:, :)
    real(kind=dp), allocatable :: dphi(:, :, :), drave(:, :)
    complex(kind=dp) :: mnn, dc
    real(kind=dp) :: dq
    integer :: ierr, num_wann, num_kpts, nkrank, nntot
    integer :: n, nn, nkp, nkp_loc

    num_wann = hess%num_wann
    num_kpts = hess%num_kpts
    nkrank = hess%nkrank
    nntot = kmesh_info%nntot

    allocate (g(num_wann, num_wann), cm(num_wann, num_wann), cx(num_wann, num_wann), &
              dphi(num_wann, nntot, nkrank), drave(3, num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating workspace in hess_response', comm)
      return
    end if
    if (.not. (present(a_glob) .or. present(x_loc))) then
      call set_error_fatal(error, 'Error in hess_response: neither a_glob nor x_loc given', comm)
      return
    end if

    ! change of the phases and of the centres (which couples all k-points)
    drave = 0.0_dp
    do nkp_loc = 1, nkrank
      nkp = hess%global_k(nkp_loc)
      do nn = 1, nntot
        do n = 1, num_wann
          dphi(n, nn, nkp_loc) = aimag(dmd(n, nn, nkp_loc)/m_matrix_loc(n, n, nn, nkp_loc))
          drave(:, n) = drave(:, n) - kmesh_info%wb(nn)*kmesh_info%bk(:, nn, nkp)*dphi(n, nn, nkp_loc)
        end do
      end do
    end do
    drave = drave/real(num_kpts, dp)

    call comms_allreduce(drave(1, 1), 3*num_wann, 'SUM', error, comm)
    if (allocated(error)) return

    do nkp_loc = 1, nkrank
      nkp = hess%global_k(nkp_loc)
      g = cmplx_0
      do nn = 1, nntot
        cm = m_matrix_loc(1:num_wann, 1:num_wann, nn, nkp_loc)
        if (present(a_glob)) then
          call utility_zgemm(cx, cm, 'N', a_glob(:, :, kmesh_info%nnlist(nkp, nn)), 'N', num_wann)
        else
          cx = x_loc(1:num_wann, 1:num_wann, nn, nkp_loc)
        end if
        do n = 1, num_wann
          mnn = cm(n, n)
          dq = dphi(n, nn, nkp_loc) + sum(kmesh_info%bk(:, nn, nkp)*drave(:, n))
          dc = -2.0_dp*conjg(dmd(n, nn, nkp_loc)) - 2.0_dp*cmplx_i*dq/mnn &
               + 2.0_dp*cmplx_i*hess%q(n, nn, nkp_loc)*dmd(n, nn, nkp_loc)/mnn**2
          g(:, n) = g(:, n) + 2.0_dp*kmesh_info%wb(nn)*(cx(:, n)*hess%c(n, nn, nkp_loc) + cm(:, n)*dc)
        end do
      end do
      ds_loc(1:num_wann, 1:num_wann, nkp_loc) = 0.5_dp*(g - conjg(transpose(g)))
    end do

    deallocate (g, cm, cx, dphi, drave, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating workspace in hess_response', comm)
      return
    end if

  end subroutine hess_response

  !================================================!
  subroutine wann_hess_inner(a_loc, b_loc, res, error, comm)
    !================================================!
    !
    !! Inner product Re sum_k Tr(A_k^dagger B_k), summed over all ranks
    !
    !================================================!

    implicit none

    ! arguments
    complex(kind=dp), intent(in) :: a_loc(:, :, :), b_loc(:, :, :)
    real(kind=dp), intent(out) :: res
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    res = 0.0_dp
    if (size(a_loc) > 0) res = real(sum(conjg(a_loc)*b_loc), dp)

    call comms_allreduce(res, 1, 'SUM', error, comm)
    if (allocated(error)) return

  end subroutine wann_hess_inner

  !================================================!
  subroutine wann_hess_project_phase(a_loc, num_kpts, error, comm)
    !================================================!
    !
    !! Remove the k-independent diagonal phase from a set of steps A_k.
    !!
    !! The spread is invariant under V_k -> V_k exp(i Theta) with Theta real,
    !! diagonal and the same at all k-points, so these steps span the null
    !! space of K at a stationary point.
    !
    !================================================!

    implicit none

    ! arguments
    complex(kind=dp), intent(inout) :: a_loc(:, :, :)
    !! (num_wann, num_wann, nkrank)
    integer, intent(in) :: num_kpts
    type(w90_comm_type), intent(in) :: comm
    type(w90_error_type), allocatable, intent(out) :: error

    ! local variables
    real(kind=dp), allocatable :: theta(:)
    integer :: ierr, n, nkp_loc, num_wann

    num_wann = size(a_loc, 1)

    allocate (theta(num_wann), stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error allocating theta in wann_hess_project_phase', comm)
      return
    end if

    theta = 0.0_dp
    do nkp_loc = 1, size(a_loc, 3)
      do n = 1, num_wann
        theta(n) = theta(n) + aimag(a_loc(n, n, nkp_loc))
      end do
    end do
    theta = theta/real(num_kpts, dp)

    call comms_allreduce(theta(1), num_wann, 'SUM', error, comm)
    if (allocated(error)) return

    do nkp_loc = 1, size(a_loc, 3)
      do n = 1, num_wann
        a_loc(n, n, nkp_loc) = a_loc(n, n, nkp_loc) - cmplx_i*theta(n)
      end do
    end do

    deallocate (theta, stat=ierr)
    if (ierr /= 0) then
      call set_error_alloc(error, 'Error deallocating theta in wann_hess_project_phase', comm)
      return
    end if

  end subroutine wann_hess_project_phase

end module w90_wannierise_hessian
