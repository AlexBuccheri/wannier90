program hessian_test
  !! Checks of the derivatives of the spread functional exposed by the library:
  !! w90_spread_value, w90_spread_gradient, w90_spread_hessian_apply, w90_spread_hessian_solve,
  !! w90_spread_gradient_rate and w90_gauge_velocity.
  !!
  !! Usage: hessian <seedname> [displacement], with <seedname>.win, .mmn and .amn in the working
  !! directory. The checks are made at the gauge given by the projections, or, if a displacement t
  !! is given, at that gauge rotated by exp(t A) for a fixed set of anti-Hermitian A_k. The second
  !! form gives a gauge that is far from the minimum of the spread (large gradient).
  !!
  !! Notation: S is the gradient and K the Hessian of num_kpts*Omega with respect to the gauge,
  !! <X,Y> = Re sum_k Tr(X_k^dagger Y_k), and a gauge step is V_k -> V_k exp(eps A_k).
  !!
  !!  0. w90_spread_value agrees with the spread reported by w90_wannierise (num_iter = 0)
  !!  1. central difference of Omega              = <S,A>/num_kpts
  !!  2. central difference of S                  = K[A] - [A,S]/2
  !!  3. <A',K[A]> = <A,K[A']>
  !!  4. second difference of Omega               = <A,K[A]>/num_kpts
  !!  5. K[i Theta] = (i/2)[S,Theta] for a k-independent real diagonal Theta
  !!  6. k-distributed and global array layouts agree
  !!  7. a wrongly shaped array is reported as an error on all ranks
  !!  8. the Newton iteration V -> V exp(X), K[X] = -S, converges to the minimum of the spread
  !!  9. at the minimum, the solution of K[X] = K[A] is A
  !! 10. a k-independent diagonal phase in the right-hand side does not change the solution
  !! 11. k-distributed and global array layouts agree for the solve
  !! 12. reaching max_iter is reported in info and is not an error; tol <= 0 is an error
  !! 13. far from the minimum the solve reports that the Hessian is not positive (info = 2)
  !! 14. with overlaps that do not change, the gauge velocity for eta = 1 is the Newton step
  !! 15. central difference of S with respect to the overlaps, at fixed gauge = w90_spread_gradient_rate
  !! 16. overlaps changing as under a gauge step R: w90_spread_gradient_rate gives K[R] - [R,S]/2
  !! 17. at the minimum, for the same change of the overlaps, the gauge velocity is -R
  !! 18. k-distributed and global layouts agree for both; a wrongly shaped array is an error
  !! 19. a time step along the gauge velocity leaves the gradient at zero to first order

#ifdef W90_MPI
  use mpi
#endif
  use w90_library
  use w90_library_extra, only: input_reader_special, overlaps, set_kpoint_distribution

  implicit none

  integer, parameter :: dp = kind(0.d0)
  real(kind=dp), parameter :: pi = 3.141592653589793238462643383279_dp
  complex(kind=dp), parameter :: ci = (0.0_dp, 1.0_dp)

  ! finite-difference steps: first derivatives and the second derivative
  real(kind=dp), parameter :: eps1 = 1.0e-4_dp, eps2 = 1.0e-3_dp
  ! finite-difference step for a change of the overlaps
  real(kind=dp), parameter :: eps3 = 1.0e-4_dp
  ! time step for following overlaps that change in time
  real(kind=dp), parameter :: dt = 1.0e-3_dp
  ! the finite differences are meaningless if a phase Im ln M_nn crosses the branch cut
  real(kind=dp), parameter :: branch_margin = 0.2_dp
  ! Newton iteration: gradient to reach, iterations allowed
  real(kind=dp), parameter :: newton_tol = 1.0e-9_dp
  integer, parameter :: newton_max_iter = 8
  ! the minimum of the spread of the test system (Ang^2), as found by wannier90.x in testw90_example01
  real(kind=dp), parameter :: omega_min = 4.4668810092_dp

  type(lib_common_type), target :: w90
  character(len=:), allocatable :: seedname
  character(len=256) :: arg
  complex(kind=dp), allocatable :: m(:, :, :, :), m0(:, :, :, :)
  complex(kind=dp), allocatable :: u(:, :, :), uopt(:, :, :), v(:, :, :)
  complex(kind=dp), allocatable :: a1(:, :, :), a2(:, :, :), ath(:, :, :)
  complex(kind=dp), allocatable :: s0(:, :, :), h0(:, :, :), sp(:, :, :), sm(:, :, :)
  complex(kind=dp), allocatable :: ka1(:, :, :), ka2(:, :, :), kath(:, :, :), ref(:, :, :)
  complex(kind=dp), allocatable :: x_loc(:, :, :), y_loc(:, :, :), z_loc(:, :, :), bad(:, :, :)
  complex(kind=dp), allocatable :: x1(:, :, :), x2(:, :, :), rhs3(:, :, :)
  complex(kind=dp), allocatable :: d0(:, :, :, :), dgen(:, :, :, :), bad4(:, :, :, :), rate(:, :, :)
  real(kind=dp), allocatable :: theta(:)
  integer, allocatable :: dist_k(:), global_k(:)
  real(kind=dp) :: om_i, om_d, om_od, om0, omp, omm, lhs, rhs, err, displacement
  integer :: nw, nb, nk, nn, nkl, nproc, rank, ierr, stdout, stderr, nfail, ik, ikl, n, i
  integer :: niter, info, iter
  real(kind=dp) :: resid, gnorm

  call get_command_argument(1, arg)
  if (len_trim(arg) == 0) then
    write (*, '(a)') 'usage: hessian <seedname> [displacement]'
    stop 1
  end if
  seedname = trim(arg)
  displacement = 0.0_dp
  call get_command_argument(2, arg)
  if (len_trim(arg) > 0) read (arg, *) displacement
  nfail = 0

  call w90_get_fortran_stderr(stderr)
#ifdef W90_MPI
  call mpi_init(ierr)
  call mpi_comm_rank(mpi_comm_world, rank, ierr)
  call mpi_comm_size(mpi_comm_world, nproc, ierr)
  call w90_set_comm_integer(w90, mpi_comm_world)
#else
  rank = 0
  nproc = 1
#endif

  ! the library writes its log to seedname.wout on the root rank
  if (rank == 0) then
    open (newunit=stdout, file=seedname//'.wout', status='replace')
  else
    open (newunit=stdout, status='scratch')
  end if

  ! setup as in wannier90.x
  call input_reader_special(w90, seedname, stdout, stderr, ierr); call check(ierr, 'input_reader_special')
  call w90_input_reader(w90, stdout, stderr, ierr); call check(ierr, 'w90_input_reader')

  nw = w90%num_wann
  nb = w90%num_bands
  nk = w90%num_kpts
  if (nw /= nb) call check(1, 'this test needs num_bands == num_wann')

  allocate (dist_k(nk))
  call w90_distribute_kpts(w90, nk, nproc, dist_k, stdout, stderr, ierr); call check(ierr, 'w90_distribute_kpts')
  call set_kpoint_distribution(w90, dist_k, stdout, stderr, ierr); call check(ierr, 'set_kpoint_distribution')
  call w90_get_nn(w90, nn, stdout, stderr, ierr); call check(ierr, 'w90_get_nn')

  nkl = count(dist_k == rank)
  allocate (global_k(nkl))
  ikl = 0
  do ik = 1, nk
    if (dist_k(ik) == rank) then
      ikl = ikl + 1
      global_k(ikl) = ik
    end if
  end do

  allocate (m(nb, nb, nn, nkl), m0(nb, nb, nn, nkl), u(nw, nw, nk), uopt(nb, nw, nk), v(nw, nw, nk))
  allocate (a1(nw, nw, nk), a2(nw, nw, nk), ath(nw, nw, nk), theta(nw))
  allocate (s0(nw, nw, nk), h0(nw, nw, nk), sp(nw, nw, nk), sm(nw, nw, nk))
  allocate (ka1(nw, nw, nk), ka2(nw, nw, nk), kath(nw, nw, nk), ref(nw, nw, nk))
  allocate (x_loc(nw, nw, nkl), y_loc(nw, nw, nkl), z_loc(nw, nw, nkl), bad(nw, nw, nk + 1))
  allocate (x1(nw, nw, nk), x2(nw, nw, nk), rhs3(nw, nw, nk))
  allocate (d0(nb, nb, nn, nkl), dgen(nb, nb, nn, nkl), bad4(nb, nb, nn, nkl + 1), rate(nw, nw, nk))
  call w90_set_m_local(w90, m)
  call w90_set_u_matrix(w90, u)
  call w90_set_u_opt(w90, uopt)

  ! overlaps M0 in the Bloch gauge and projections; the reference gauge V is the projected one
  call overlaps(w90, stdout, stderr, ierr); call check(ierr, 'overlaps')
  m0 = m
  call w90_project_overlap(w90, stdout, stderr, ierr); call check(ierr, 'w90_project_overlap')
  v = u

  ! two unrelated steps and a uniform phase
  call make_step(0.3_dp, a1)
  call make_step(1.9_dp, a2)

  ! optionally move the reference gauge away from the projected one
  if (displacement /= 0.0_dp) then
    call make_step(4.2_dp, ath)
    call set_gauge(displacement, ath)
    v = u
  end if
  call check_branch('reference gauge')
  ath = 0.0_dp
  do n = 1, nw
    theta(n) = 0.4_dp + 0.37_dp*real(n, dp)
    ath(n, n, :) = ci*theta(n)
  end do

  ! everything at the reference gauge
  call w90_spread_value(w90, om_i, om_d, om_od, om0, stdout, stderr, ierr); call check(ierr, 'w90_spread_value')
  call w90_spread_gradient(w90, s0, stdout, stderr, ierr, h=h0, global=.true.); call check(ierr, 'w90_spread_gradient')
  call w90_spread_hessian_apply(w90, a1, ka1, stdout, stderr, ierr, global=.true.); call check(ierr, 'apply a1')
  call w90_spread_hessian_apply(w90, a2, ka2, stdout, stderr, ierr, global=.true.); call check(ierr, 'apply a2')
  call w90_spread_hessian_apply(w90, ath, kath, stdout, stderr, ierr, global=.true.); call check(ierr, 'apply theta')

  if (rank == 0) then
    write (*, '(a,a)') 'seedname          : ', seedname
    write (*, '(a,f8.4)') 'displacement      : ', displacement
    write (*, '(a,i0,a,i0,a,i0,a,i0)') 'num_wann, num_kpts, nntot, ranks: ', nw, ', ', nk, ', ', nn, ', ', nproc
    write (*, '(a,f16.10)') 'Omega             : ', om0
    write (*, '(a,es12.4)') '|S|               : ', sqrt(inner(s0, s0))
    write (*, '(a,es12.4)') '|S + S^dagger|    : ', herm_defect(s0, 1.0_dp)
    write (*, '(a,es12.4)') '|H - H^dagger|    : ', herm_defect(h0, -1.0_dp)
  end if

  ! 0. spread against the minimiser's own evaluation (num_iter = 0 leaves the gauge alone)
  call w90_wannierise(w90, stdout, stderr, ierr); call check(ierr, 'w90_wannierise')
  call report('0 spread value vs w90_wannierise', om0, w90%omega%total, 1.0e-10_dp)
  call report('0 components sum to the total', om_i + om_d + om_od, om0, 1.0e-12_dp)

  ! 3. symmetry
  call report('3 symmetry <A2,K[A1]> = <A1,K[A2]>', inner(a2, ka1), inner(a1, ka2), 1.0e-10_dp)

  ! 5. uniform phase: K[i Theta] = (i/2) [S, Theta]
  do ik = 1, nk
    do n = 1, nw
      do i = 1, nw
        ref(i, n, ik) = 0.5_dp*ci*s0(i, n, ik)*(theta(n) - theta(i))
      end do
    end do
  end do
  call report_array('5 uniform phase K[i Theta] = (i/2)[S,Theta]', kath, ref, 1.0e-11_dp)

  ! 6. k-distributed layout
  call w90_spread_gradient(w90, x_loc, stdout, stderr, ierr, h=y_loc); call check(ierr, 'gradient, local layout')
  err = 0.0_dp
  do ikl = 1, nkl
    err = max(err, maxval(abs(x_loc(:, :, ikl) - s0(:, :, global_k(ikl)))), &
              maxval(abs(y_loc(:, :, ikl) - h0(:, :, global_k(ikl)))))
    z_loc(:, :, ikl) = a1(:, :, global_k(ikl))
  end do
  call w90_spread_hessian_apply(w90, z_loc, x_loc, stdout, stderr, ierr); call check(ierr, 'apply, local layout')
  do ikl = 1, nkl
    err = max(err, maxval(abs(x_loc(:, :, ikl) - ka1(:, :, global_k(ikl)))))
  end do
  call report('6 local and global layouts agree', err, 0.0_dp, 1.0e-12_dp, absolute=.true.)

  ! 7. wrong shape: an error, not a crash, and the same answer on every rank
  call w90_spread_gradient(w90, bad, stdout, stdout, ierr, global=.true.)
  call report('7 wrong shape gives an error', real(min(abs(ierr), 1), dp), 1.0_dp, 0.5_dp, absolute=.true.)

  ! 14. overlaps that do not change: no explicit change of the gradient, and the gauge velocity
  !     with eta = 1 is the Newton step
  d0 = 0.0_dp
  call w90_spread_gradient_rate(w90, d0, rate, stdout, stderr, ierr, global=.true.); call check(ierr, 'rate, zero')
  call report('14 rate: zero for constant overlaps', sqrt(inner(rate, rate)), 0.0_dp, 0.0_dp, absolute=.true.)
  call w90_gauge_velocity(w90, d0, 1.0_dp, x1, 1.0e-8_dp, 200, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'velocity, zero')
  rhs3 = -s0
  call w90_spread_hessian_solve(w90, rhs3, x2, 1.0e-8_dp, 200, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'solve, reference gauge')
  call report('14 velocity: converged', real(info, dp), 0.0_dp, 0.5_dp, absolute=.true.)
  call report_array('14 velocity: eta = 1 gives the Newton step', x1, x2, 1.0e-12_dp)

  ! 16. overlaps changing as they would under a gauge step A1: the explicit rate of change of the
  !     gradient is its change under that step, K[A1] - [A1,S]/2
  call rotation_rate(a1, d0)
  call w90_spread_gradient_rate(w90, d0, rate, stdout, stderr, ierr, global=.true.); call check(ierr, 'rate, rotation')
  do ik = 1, nk
    ref(:, :, ik) = ka1(:, :, ik) - 0.5_dp*(matmul(a1(:, :, ik), s0(:, :, ik)) - matmul(s0(:, :, ik), a1(:, :, ik)))
  end do
  call report_array('16 rate: gauge-like change = K[A] - [A,S]/2', rate, ref, 1.0e-12_dp)

  ! 18. k-distributed layout, and a wrongly shaped rate of change of the overlaps
  call w90_spread_gradient_rate(w90, d0, x_loc, stdout, stderr, ierr); call check(ierr, 'rate, local layout')
  err = 0.0_dp
  do ikl = 1, nkl
    err = max(err, maxval(abs(x_loc(:, :, ikl) - rate(:, :, global_k(ikl)))))
  end do
  call report('18 rate: local and global layouts agree', err, 0.0_dp, 1.0e-12_dp, absolute=.true.)
  call w90_spread_gradient_rate(w90, bad4, rate, stdout, stdout, ierr, global=.true.)
  call report('18 rate: wrong shape gives an error', real(min(abs(ierr), 1), dp), 1.0_dp, 0.5_dp, absolute=.true.)

  ! 15, first half: the rate for a general change of the overlaps, at the reference gauge
  call make_dm0(dgen)
  call w90_spread_gradient_rate(w90, dgen, rate, stdout, stderr, ierr, global=.true.); call check(ierr, 'rate, general')

  ! 1 and 2. first derivatives by central differences along A1
  call set_gauge(eps1, a1)
  call w90_spread_value(w90, om_i, om_d, om_od, omp, stdout, stderr, ierr); call check(ierr, 'w90_spread_value +')
  call w90_spread_gradient(w90, sp, stdout, stderr, ierr, global=.true.); call check(ierr, 'w90_spread_gradient +')
  call set_gauge(-eps1, a1)
  call w90_spread_value(w90, om_i, om_d, om_od, omm, stdout, stderr, ierr); call check(ierr, 'w90_spread_value -')
  call w90_spread_gradient(w90, sm, stdout, stderr, ierr, global=.true.); call check(ierr, 'w90_spread_gradient -')

  lhs = (omp - omm)/(2.0_dp*eps1)
  rhs = inner(s0, a1)/real(nk, dp)
  call report('1 dOmega/deps = <S,A>/Nk', lhs, rhs, 5.0e-6_dp)

  do ik = 1, nk
    ref(:, :, ik) = ka1(:, :, ik) - 0.5_dp*(matmul(a1(:, :, ik), s0(:, :, ik)) - matmul(s0(:, :, ik), a1(:, :, ik)))
  end do
  sp = (sp - sm)/(2.0_dp*eps1)
  call report_array('2 dS/deps = K[A] - [A,S]/2', sp, ref, 1.0e-6_dp)

  ! 15, second half: central difference of S for overlaps M0 +- eps D, at the reference gauge
  call set_gauge(0.0_dp, a1, shift=eps3*dgen)
  call w90_spread_gradient(w90, sp, stdout, stderr, ierr, global=.true.); call check(ierr, 'w90_spread_gradient, M+')
  call set_gauge(0.0_dp, a1, shift=-eps3*dgen)
  call w90_spread_gradient(w90, sm, stdout, stderr, ierr, global=.true.); call check(ierr, 'w90_spread_gradient, M-')
  sp = (sp - sm)/(2.0_dp*eps3)
  call report_array('15 rate: dS/dt at fixed gauge', sp, rate, 1.0e-6_dp)

  ! 4. curvature by a second difference along A1
  call set_gauge(eps2, a1)
  call w90_spread_value(w90, om_i, om_d, om_od, omp, stdout, stderr, ierr); call check(ierr, 'w90_spread_value ++')
  call set_gauge(-eps2, a1)
  call w90_spread_value(w90, om_i, om_d, om_od, omm, stdout, stderr, ierr); call check(ierr, 'w90_spread_value --')
  lhs = (omp - 2.0_dp*om0 + omm)/eps2**2
  rhs = inner(a1, ka1)/real(nk, dp)
  call report('4 d2Omega/deps2 = <A,K[A]>/Nk', lhs, rhs, 2.0e-5_dp)

  ! 8. Newton iteration through the library, from the reference gauge: K[X] = -S, V -> V exp(X).
  !    No line search is needed this close to the minimum, and the convergence is quadratic.
  call set_gauge(0.0_dp, a1)
  info = 0
  do iter = 1, newton_max_iter
    call w90_spread_gradient(w90, s0, stdout, stderr, ierr, global=.true.); call check(ierr, 'gradient, Newton')
    gnorm = sqrt(inner(s0, s0))
    if (rank == 0) write (*, '(a,i2,a,es10.3)') '  Newton iteration ', iter, ': |S| = ', gnorm
    if (gnorm < newton_tol) exit
    rhs3 = -s0
    call w90_spread_hessian_solve(w90, rhs3, x1, 1.0e-8_dp, 200, niter, resid, info, stdout, stderr, ierr, &
                                  global=.true.)
    call check(ierr, 'solve, Newton')
    if (info /= 0) exit
    v = u
    call set_gauge(1.0_dp, x1)
  end do
  call w90_spread_value(w90, om_i, om_d, om_od, omp, stdout, stderr, ierr); call check(ierr, 'w90_spread_value, minimum')
  call report('8 Newton: every solve converged', real(info, dp), 0.0_dp, 0.5_dp, absolute=.true.)
  call report('8 Newton: gradient at the last iterate', gnorm, 0.0_dp, newton_tol, absolute=.true.)
  call report('8 Newton: spread at the minimum', omp, omega_min, 1.0e-9_dp, absolute=.true.)
  v = u

  ! 9. at the minimum the solve inverts the Hessian: K[X] = K[A1] gives X = A1, which has no uniform phase
  call w90_spread_hessian_apply(w90, a1, ka1, stdout, stderr, ierr, global=.true.); call check(ierr, 'apply, minimum')
  call w90_spread_hessian_solve(w90, ka1, x1, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'solve, minimum')
  call report('9 solve: converged', real(info, dp), 0.0_dp, 0.5_dp, absolute=.true.)
  call report_array('9 solve: K[X] = K[A] gives X = A', x1, a1, 1.0e-7_dp)

  ! 10. a uniform phase in the right-hand side is not seen
  rhs3 = ka1 + ath
  call w90_spread_hessian_solve(w90, rhs3, x2, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'solve, uniform phase')
  call report_array('10 solve: uniform phase of the RHS ignored', x2, x1, 1.0e-10_dp)

  ! 11. k-distributed layout
  do ikl = 1, nkl
    z_loc(:, :, ikl) = ka1(:, :, global_k(ikl))
  end do
  call w90_spread_hessian_solve(w90, z_loc, x_loc, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr)
  call check(ierr, 'solve, local layout')
  err = 0.0_dp
  do ikl = 1, nkl
    err = max(err, maxval(abs(x_loc(:, :, ikl) - x1(:, :, global_k(ikl)))))
  end do
  call report('11 solve: local and global layouts agree', err, 0.0_dp, 1.0e-12_dp, absolute=.true.)

  ! 12. running out of iterations is reported in info, it is not an error
  call w90_spread_hessian_solve(w90, ka1, x2, 1.0e-10_dp, 1, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call report('12 solve: max_iter gives info = 1, ierr = 0', real(10*abs(ierr) + info, dp), 1.0_dp, 0.5_dp, absolute=.true.)
  ! and a meaningless tolerance is
  call w90_spread_hessian_solve(w90, ka1, x2, 0.0_dp, 10, niter, resid, info, stdout, stdout, ierr, global=.true.)
  call report('12 solve: tol = 0 gives an error', real(min(abs(ierr), 1), dp), 1.0_dp, 0.5_dp, absolute=.true.)

  ! 17. at the minimum, overlaps changing as under a gauge step A1 are followed by the velocity -A1
  call rotation_rate(a1, d0)
  call w90_gauge_velocity(w90, d0, 0.0_dp, x1, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'velocity, minimum')
  call report('17 velocity: converged', real(info, dp), 0.0_dp, 0.5_dp, absolute=.true.)
  rhs3 = -a1
  call report_array('17 velocity: follows a rotation of the states', x1, rhs3, 1.0e-7_dp)

  ! 18. k-distributed layout
  call w90_gauge_velocity(w90, d0, 0.0_dp, x_loc, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr)
  call check(ierr, 'velocity, local layout')
  err = 0.0_dp
  do ikl = 1, nkl
    err = max(err, maxval(abs(x_loc(:, :, ikl) - x1(:, :, global_k(ikl)))))
  end do
  call report('18 velocity: local and global layouts agree', err, 0.0_dp, 1.0e-12_dp, absolute=.true.)

  ! 19. a general change of the overlaps: after a time step dt along the gauge velocity the gauge
  !     is still maximally localised to first order, i.e. the gradient is O(dt^2) where it would
  !     have been dt |dS/dt| had the gauge not moved
  call w90_spread_gradient_rate(w90, dgen, rate, stdout, stderr, ierr, global=.true.); call check(ierr, 'rate, minimum')
  call w90_gauge_velocity(w90, dgen, 0.0_dp, x1, 1.0e-10_dp, 500, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call check(ierr, 'velocity, general')
  call report('19 velocity: converged', real(info, dp), 0.0_dp, 0.5_dp, absolute=.true.)
  call set_gauge(dt, x1, shift=dt*dgen)
  call w90_spread_gradient(w90, sp, stdout, stderr, ierr, global=.true.); call check(ierr, 'gradient, after a time step')
  call set_gauge(0.0_dp, x1, shift=dt*dgen)
  call w90_spread_gradient(w90, sm, stdout, stderr, ierr, global=.true.); call check(ierr, 'gradient, gauge not moved')
  if (rank == 0) write (*, '(a,3es11.3)') '  dt |dS/dt|, |S| gauge fixed, |S| gauge moved: ', dt*sqrt(inner(rate, rate)), &
    sqrt(inner(sm, sm)), sqrt(inner(sp, sp))
  call report('19 velocity: gauge fixed, |S| = dt |dS/dt|', sqrt(inner(sm, sm)), dt*sqrt(inner(rate, rate)), 1.0e-2_dp)
  call report('19 velocity: gauge moved, |S| = O(dt^2)', sqrt(inner(sp, sp))/(dt*sqrt(inner(rate, rate))), 0.0_dp, &
              1.0e-2_dp, absolute=.true.)
  call set_gauge(0.0_dp, x1)

  ! 13. far from the minimum the Hessian is not positive: the solve says so, without an error,
  !     and what it returns is still a descent direction
  call make_step(4.2_dp, a2)
  call set_gauge(1.0_dp, a2, any_branch=.true.)
  call w90_spread_gradient(w90, s0, stdout, stderr, ierr, global=.true.); call check(ierr, 'gradient, far')
  rhs3 = -s0
  call w90_spread_hessian_solve(w90, rhs3, x1, 1.0e-8_dp, 200, niter, resid, info, stdout, stderr, ierr, global=.true.)
  call report('13 solve: far gauge gives info = 2, ierr = 0', real(10*abs(ierr) + info, dp), 2.0_dp, 0.5_dp, &
              absolute=.true.)
  call report('13 solve: far gauge, <S,X> <= 0', max(inner(s0, x1), 0.0_dp), 0.0_dp, 0.0_dp, absolute=.true.)

  if (rank == 0) then
    if (nfail == 0) then
      write (*, '(a)') 'All checks passed'
    else
      write (*, '(i0,a)') nfail, ' check(s) FAILED'
    end if
  end if

#ifdef W90_MPI
  call mpi_finalize(ierr)
#endif
  if (nfail > 0) stop 1

contains

  subroutine check(ierror, what)
    !! stop all ranks on a library error
    integer, intent(in) :: ierror
    character(len=*), intent(in) :: what
    integer :: ie

    if (ierror == 0) return
    write (*, '(a,a,a,i0)') 'hessian test: ', what, ' failed with ierr = ', ierror
#ifdef W90_MPI
    call mpi_abort(mpi_comm_world, 1, ie)
#endif
    stop 1
  end subroutine check

  subroutine report(label, a, b, tol, absolute)
    !! compare two numbers, relative to the larger unless absolute is set
    character(len=*), intent(in) :: label
    real(kind=dp), intent(in) :: a, b, tol
    logical, intent(in), optional :: absolute
    real(kind=dp) :: e
    logical :: ok

    e = abs(a - b)
    if (.not. present(absolute)) e = e/max(abs(a), abs(b), tiny(1.0_dp))
    ok = (e <= tol)
    if (.not. ok) nfail = nfail + 1
    if (rank == 0) write (*, '(a,t48,2es22.13,a,es10.2,a,es8.1,2a)') label, a, b, '  err', e, '  tol', tol, &
      '  ', merge('ok  ', 'FAIL', ok)
  end subroutine report

  subroutine report_array(label, a, b, tol)
    !! compare two sets of matrices in the Frobenius norm
    character(len=*), intent(in) :: label
    complex(kind=dp), intent(in) :: a(:, :, :), b(:, :, :)
    real(kind=dp), intent(in) :: tol
    real(kind=dp) :: e, na, nb_
    logical :: ok

    na = sqrt(inner(a, a))
    nb_ = sqrt(inner(b, b))
    e = sqrt(inner(a - b, a - b))/max(na, nb_, tiny(1.0_dp))
    ok = (e <= tol)
    if (.not. ok) nfail = nfail + 1
    if (rank == 0) write (*, '(a,t48,2es22.13,a,es10.2,a,es8.1,2a)') label, na, nb_, '  err', e, '  tol', tol, &
      '  ', merge('ok  ', 'FAIL', ok)
  end subroutine report_array

  real(kind=dp) function inner(a, b)
    !! Re sum_k Tr(a_k^dagger b_k)
    complex(kind=dp), intent(in) :: a(:, :, :), b(:, :, :)
    inner = real(sum(conjg(a)*b), dp)
  end function inner

  real(kind=dp) function herm_defect(a, sgn)
    !! largest element of a + sgn*a^dagger
    complex(kind=dp), intent(in) :: a(:, :, :)
    real(kind=dp), intent(in) :: sgn
    integer :: k
    herm_defect = 0.0_dp
    do k = 1, size(a, 3)
      herm_defect = max(herm_defect, maxval(abs(a(:, :, k) + sgn*conjg(transpose(a(:, :, k))))))
    end do
  end function herm_defect

  subroutine make_step(seed, a)
    !! a smooth, compiler-independent set of anti-Hermitian matrices with no mean diagonal phase
    real(kind=dp), intent(in) :: seed
    complex(kind=dp), intent(out) :: a(:, :, :)
    complex(kind=dp) :: x(nw, nw)
    real(kind=dp) :: c
    integer :: i, j, k

    do k = 1, nk
      do j = 1, nw
        do i = 1, nw
          x(i, j) = cmplx(sin(1.3_dp*i + 2.1_dp*j + 0.7_dp*k + seed), &
                          cos(0.9_dp*i - 1.7_dp*j + 1.1_dp*k + 2.0_dp*seed), kind=dp)
        end do
      end do
      a(:, :, k) = 0.5_dp*(x - conjg(transpose(x)))
    end do
    do i = 1, nw
      c = sum(aimag(a(i, i, :)))/real(nk, dp)
      a(i, i, :) = a(i, i, :) - ci*c
    end do
  end subroutine make_step

  subroutine set_gauge(eps, a, any_branch, shift)
    !! put the library in the gauge V_k exp(eps a_k): M = V^dagger M0 V
    real(kind=dp), intent(in) :: eps
    complex(kind=dp), intent(in) :: a(:, :, :)
    logical, intent(in), optional :: any_branch
    !! if present the phases of the overlaps are not checked against the branch cut
    complex(kind=dp), intent(in), optional :: shift(:, :, :, :)
    !! if present it is added to the overlaps M0 between the Bloch states
    complex(kind=dp) :: e(nw, nw), term(nw, nw)
    integer :: i, k, p

    do k = 1, nk
      ! exponential by its Taylor series, |eps a| << 1
      e = 0.0_dp
      do i = 1, nw
        e(i, i) = 1.0_dp
      end do
      term = e
      do p = 1, 60
        term = matmul(term, eps*a(:, :, k))/real(p, dp)
        e = e + term
      end do
      uopt(:, :, k) = matmul(v(:, :, k), e)
    end do
    m = m0
    if (present(shift)) m = m0 + shift
    call w90_project_overlap(w90, stdout, stderr, ierr); call check(ierr, 'w90_project_overlap in set_gauge')
    if (.not. present(any_branch)) call check_branch('shifted gauge')
  end subroutine set_gauge

  subroutine rotation_rate(r, d)
    !! the rate of change of the overlaps between the Bloch states that changes the overlaps in the
    !! current gauge as the gauge step r would: V_k (-r_k M + M r_{k+b}) V_{k+b}^dagger
    complex(kind=dp), intent(in) :: r(:, :, :)
    complex(kind=dp), intent(out) :: d(:, :, :, :)
    complex(kind=dp) :: x(nw, nw)
    integer :: k, k2, kl, b

    do kl = 1, nkl
      k = global_k(kl)
      do b = 1, nn
        k2 = w90%kmesh_info%nnlist(k, b)
        x = -matmul(r(:, :, k), m(:, :, b, kl)) + matmul(m(:, :, b, kl), r(:, :, k2))
        d(:, :, b, kl) = matmul(u(:, :, k), matmul(x, conjg(transpose(u(:, :, k2)))))
      end do
    end do
  end subroutine rotation_rate

  subroutine make_dm0(d)
    !! a smooth, compiler-independent rate of change of the overlaps between the Bloch states, with
    !! the symmetry of the overlaps themselves: D^{k+b,-b} = (D^{k,b})^dagger
    complex(kind=dp), intent(out) :: d(:, :, :, :)
    integer :: k, k2, kl, b, b2, bb

    do kl = 1, nkl
      k = global_k(kl)
      do b = 1, nn
        ! the same pair of k-points seen from the other end: k2 = k + b and its neighbour -b
        k2 = w90%kmesh_info%nnlist(k, b)
        b2 = 0
        do bb = 1, nn
          if (w90%kmesh_info%nnlist(k2, bb) == k .and. &
              maxval(abs(w90%kmesh_info%bk(:, bb, k2) + w90%kmesh_info%bk(:, b, k))) < 1.0e-6_dp) b2 = bb
        end do
        if (b2 == 0) call check(1, 'make_dm0: the reverse of a neighbour was not found')
        d(:, :, b, kl) = dm0_term(k, b) + conjg(transpose(dm0_term(k2, b2)))
      end do
    end do
  end subroutine make_dm0

  function dm0_term(k, b) result(f)
    integer, intent(in) :: k, b
    complex(kind=dp) :: f(nb, nb)
    integer :: i, j

    do j = 1, nb
      do i = 1, nb
        f(i, j) = 0.1_dp*cmplx(sin(0.7_dp*i + 1.9_dp*j + 0.3_dp*k + 1.1_dp*b), &
                               cos(1.3_dp*i - 0.5_dp*j + 0.9_dp*k + 0.4_dp*b), kind=dp)
      end do
    end do
  end function dm0_term

  subroutine check_branch(what)
    !! the phases of the diagonal overlaps must stay away from the branch cut of the logarithm
    character(len=*), intent(in) :: what
    real(kind=dp) :: phimax
    integer :: i, k, b

    phimax = 0.0_dp
    do k = 1, nkl
      do b = 1, nn
        do i = 1, nw
          phimax = max(phimax, abs(aimag(log(m(i, i, b, k)))))
        end do
      end do
    end do
    if (phimax > pi - branch_margin) then
      write (*, '(a,a,a,f8.4)') 'hessian test: ', what, ': a phase is too close to the branch cut, max |phi| = ', phimax
      call check(1, 'branch-cut margin')
    end if
  end subroutine check_branch

end program hessian_test
