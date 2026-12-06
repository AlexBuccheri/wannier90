# `wannier90` as a library

Starting with Wannier90 version 4, all functionality of the standalone
executable is available via a Fortran library interface.

The library interface consists of a mechanism to set options and perform
initialisation.  After processing options, the library can be probed for the
${\mathbf{k}}$,${\mathbf{k'}}$ combinations required for calculation of the
$M_{mn}^{(\mathbf{k,k'})}$ matrix. Execution of the library then proceeds using
a set of functions which take pointers to the main matrix quantities and a set
of high level functions which may be called to carry out disentanglement, MLWF
optimisation, plotting and those transport features implemented in Wannier90.
Taking pointers to matrices allocated by the calling code prevents duplication
of potentially large matrices.

Variables set using the library interface take the same name as the
corresponding tokens in the Wannier90 input file.  A minimal set of variables
must be set using the function interface; all others may be set using the
function interface or may be read from the Wannier90 (.win) input file.  An
optional library function is provided to read the input file and collect any
such additional variables.

The library makes use of a data object to record state; this object must be
passed to all Wannier90 library calls.  Data members within the object may be
accessed directly by the calling code, but it is not envisioned that this will
be necessary in normal use.

The library functions in parallel using MPI, with the same performance as the
standalone code.  The largest matrix input, the overlaps matrix
$M_{mn}^{(\mathbf{k,b})}$, is supplied to the library in decomposed form.  The
$U$ and $U^{opt}$ matrices are replicated across ranks.  When the parallel
version of the library is used, a valid and initialised MPI communicator must
be passed to the library.  Compilation of the parallel MPI library must be done
using the same MPI system and interface level as the calling program.

Error handling in the library has been implemented to ensure that errors
encountered by the library need not cause termination of the calling program.
Each of the library functions returns (as an argument) an integer error variable
which is non-zero in case of error.  This allows the calling code to ignore
errors in the Wannier90 library or to exit using the calling program's own error
handling mechanism.  Synchronisation of error state across MPI ranks is
performed prior to all MPI operations.  Error handling internally adopts the
strategy developed by [Bálint Aradi](https://github.com/aradi/errorfx).

Section [Using the Library](#using-the-library) provides detailed instructions
on using the library interface.

Section [Compiling and Linking](#compiling-and-linking) describes how to compile
and link to the Wannier90 library, including the names of the library files.

Section [Examples](#examples) documents some minimal Fortran examples that use
the library in serial and parallel.  These examples are distributed in the
directory `test-suite/library/fortran`.

Section [C-interface](#c-interface) lists the C interface functions and shows
how to use them.  A test is available in `test-suite/library/C-interface`.

$M_{mn}^{(\mathbf{k,b})}$ overlaps (Ref. [@marzari-prb97], Eq. (25)) and
$A_{mn}^{(\mathbf{k})}=\left\langle \psi_{m\mathbf{k}}|g_{n}\right\rangle$
projections (Ref. [@marzari-prb97], Eq. (62); Ref. [@souza-prb01], Eq. (22)).

## Library Specific Keywords

<!-- markdownlint-disable MD013 -->
{{ read_csv('docs/parameters/w90-library-parameters.csv', colalign=('left', 'center', 'left')) }}
<!-- markdownlint-enable MD013 -->

- the `distk` array communicates to Wannier90 how k-points are distributed over
MPI ranks.  In particular this affects the decomposition of the $M$-matrix.

- `total_bands` is provided for convenience when working with `exclude_bands`
when these determine the number of bands in the Wannier90 calculation instead
of vice-versa.

- `dump_inputs` writes a minimal .win file and .mmn, .amn and .eig files for
use by standalone executable.

## Using the Library

```fortran title="Fortran"
  USE w90_library, ONLY : lib_common_type, w90_set_comm, w90_disentangle, &
                          w90_project_overlap, w90_wannierise, w90_set_option, &
                          w90_input_setopt, w90_get_nn, w90_get_nnkp, &
                          w90_get_gkpb, w90_get_proj, w90_get_centres, &
                          w90_get_spreads, w90_plot, w90_set_eigval, &
                          w90_set_u_opt, w90_set_m_local, w90_set_u_matrix, &
                          w90_input_reader, w90_transport, w90_is_mpi_build, &
                          w90_spread_value, w90_spread_gradient, &
                          w90_spread_hessian_apply, w90_spread_hessian_solve, &
                          w90_spread_gradient_rate, w90_gauge_velocity
```

The library exposes a number of functions via a Fortran module that should be
*use*d.  You can check if the library is built with MPI using
`w90_is_mpi_build`.  Use follows these steps:

1. create an instance of the [library data structure](#lib_common_type)
2. set necessary control parameters/flags/options using
   [w90_set_option](#w90_set_option)
3. (optionally) set other parameters/flags/options using
   [w90_set_option](#w90_set_option)
4. process parameters/flags/options using [w90_input_setopt](#w90_input_setopt)
5. (optionally) set other parameters/flags/options by reading the (.win) input
   file using [w90_input_reader](#w90_input_reader)
6. obtain the number of finite difference neighbours using
   [w90_get_nn](#w90_get_nn)
7. obtain the finite difference neighbour indices using
   [w90_get_nnkp](#w90_get_nnkp)
8. obtain the finite difference neighbour BZ offsets using
   [w90_get_gkpb](#w90_get_gkpb)
9. get projector definition corresponding to input string
   [w90_get_proj](#w90_get_proj)  (your code may have its own mechanism for
choosing projectors; this is a convenience function that uses Wannier90 to
parse the .win projector string into a site,l,m,zaxis configuration)
10. calculate projections and overlap matrices
11. pass pointers to $U$, $M$, $U^{opt}$ and (if disentangling) eigenvalue
    matrices using [w90_set_eigval](#w90_set_eigval),
[w90_set_u_matrix](#w90_set_u_matrix), etc
12. initial projections, $A$, should be stored in the $U^{opt}$ matrix
13. if disentangling is required, call [w90_disentangle](#w90_disentangle)
14. prepare for MLWF algorithm by projecting $M$, $U^{opt}$ onto subspace by
    calling [w90_project_overlap](#w90_project_overlap)
15. call [w90_wannierise](#w90_wannierise) (this may be called multiple times
    in order to test convergence)
16. obtain centres and spreads with [w90_get_centres](#w90_get_centres) and
    [w90_get_spreads](#w90_get_spreads)
17. (optionally) evaluate the spread and its derivatives with respect to the
    gauge, see [derivatives of the spread](#derivatives-of-the-spread)
18. to deallocate (free) memory used by the library (allowing its reuse),
    call [w90_free](#w90_free)

### lib_common_type

An instance of this type must be declared and passed to the following library
subroutines.

```fortran title="Fortran"
  type(lib_common_type) :: wannier_data
```

### w90_set_comm

Pass the MPI communicator to the library.

Arguments are an instance of the Wannier90 library datatype and an initialised
MPI communicator.

```fortran title="Fortran"
  subroutine w90_set_comm(common_data, comm)

    type(lib_common_type), intent(inout) :: common_data
#ifdef MPI08
    type(mpi_comm), intent(in) :: comm
#
```

!!! warning
    The MPI inclusion style (Fortran 77 header file, Fortran 90 module or
    Fortran 2008 module) used to compile Wannier90 in parallel must match that
    used to compile the calling code (because it determines the type of the
    communicator variable).

### w90_set_comm_integer

Pass the MPI communicator to the library as an integer handle.

Arguments are an instance of the Wannier90 library datatype and the integer
handle of an initialised MPI communicator.

```fortran title="Fortran"
  subroutine w90_set_comm_integer(common_data, comm)

    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: comm
```

The argument is an integer whichever MPI inclusion style was used to compile
Wannier90, so the calling code may use a different style from the library.
The integer handle is obtained according to the style used by the calling
code:

```fortran title="Fortran"
  ! calling code uses the Fortran 2008 module (use mpi_f08)
  call w90_set_comm_integer(wannier_data, comm%MPI_VAL)

  ! calling code uses the Fortran 90 module or the Fortran 77 header file
  call w90_set_comm_integer(wannier_data, comm)
```

Codes written in other languages can pass the Fortran handle of their
communicator, for example the result of `MPI_Comm_c2f` in C or of `py2f()`
in mpi4py.

!!! warning
    The calling code and Wannier90 must still be built with the same MPI
    library: the integer handle of one MPI library has no meaning to another.

### w90_disentangle

Perform disentanglement.  Arguments are the Wannier90 library object, integer
Fortran unit numbers for standard error and output streams and an integer status
value.  Successful disentanglement returns ierr zero.

```fortran title="Fortran"
  subroutine w90_disentangle(common_data, istdout, istderr, ierr)

    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
```

### w90_project_overlap

Transform the overlaps to the gauge of the initial projections, for a set of
bands that needs no disentanglement (`num_bands = num_wann`).  Arguments are
the Wannier90 library object, integer Fortran unit numbers for standard error
and output streams and an integer status value.

On entry `m_matrix_local` holds the overlaps $M_0^{k,b}$ between the Bloch
states and `u_matrix_opt` the projections $A_k$.  On return `u_matrix` holds the
unitary $V_k$ closest to $A_k$ (Löwdin orthonormalisation), `m_matrix_local`
holds $V_k^\dagger M_0^{k,b}V_{k+b}$ and `u_matrix_opt` is set to the identity.
Only the k-points held by the calling rank need be set in `u_matrix_opt`;
`u_matrix` is valid on all ranks on return.

Because a unitary $A_k$ is returned unchanged, the routine also serves to put
the library in a gauge of the caller's choosing: store $M_0$ in
`m_matrix_local` and the gauge in `u_matrix_opt`, then call it.  Note that both
arrays are overwritten, so the caller has to keep its own copy of $M_0$.

If the bands were disentangled the routine does nothing: `w90_disentangle`
has already transformed the overlaps.

```fortran title="Fortran"
  subroutine w90_project_overlap(common_data, istdout, istderr, ierr)

    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
```

### w90_wannierise

Perform MLWF optimisation.  Arguments are the Wannier90 library object, integer
Fortran unit numbers for standard error and output streams and an integer status
value.  Successful optimisation returns ierr zero; a negative value indicates
that the maximum number of iterations was reached without convergence
(suggesting that w90_wannierise may usefully be called again).

```fortran title="Fortran"
  subroutine w90_wannierise(common_data, istdout, istderr, ierr)

    type(lib_common_type), intent(inout) :: common_data
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
```

### Derivatives of the spread

The routines of this section evaluate the spread functional $\Omega$ and its
first and second derivatives with respect to the gauge, at the gauge the
library is currently in.  They do not change the gauge.  A calling code can use
them to monitor the spread, to drive a minimiser of its own, or to follow the
maximally localised gauge when the overlaps change.

They require that `m_matrix_local` holds the overlaps in the Wannier gauge,
$M^{k,b}=V_k^\dagger M_0^{k,b}V_{k+b}$, which is the case after
[w90_project_overlap](#w90_project_overlap), [w90_disentangle](#w90_disentangle)
or [w90_wannierise](#w90_wannierise).  They are not available with `gamma_only`,
`site_symmetry`, `guiding_centres`, `use_ss_functional` or selective
localisation; an error is returned in those cases.

A change of gauge is written $V_k\rightarrow V_k e^{\epsilon A_k}$, with one
anti-Hermitian `num_wann` $\times$ `num_wann` matrix $A_k$ per k-point.  With
$\phi_n^{k,b}=\mathrm{Im}\ln M_{nn}^{k,b}$, the centres
$\bar{\mathbf r}_n=-\frac{1}{N_k}\sum_{k,b}w_b\,\mathbf b\,\phi_n^{k,b}$ and
$q_n^{k,b}=\phi_n^{k,b}+\mathbf b\cdot\bar{\mathbf r}_n$, define

$$
c_n^{k,b}=-2\,\overline{M_{nn}^{k,b}}-\frac{2i\,q_n^{k,b}}{M_{nn}^{k,b}},
\qquad C^{k,b}=\mathrm{diag}(c_n^{k,b}),
\qquad G_k=2\sum_b w_b\,M^{k,b}C^{k,b}.
$$

The gradient is the anti-Hermitian part of $G_k$,
$S_k=\tfrac12(G_k-G_k^\dagger)$, and $H_k=\tfrac12(G_k+G_k^\dagger)$ is its
Hermitian part.  The Hessian-vector product is

$$
\mathcal K[A]_k=\mathrm{skew}\Big(2\sum_b w_b\big(M^{k,b}A_{k+b}C^{k,b}
+M^{k,b}\delta C^{k,b}\big)\Big)-\tfrac12\{A_k,H_k\},
$$

where $\delta C^{k,b}$ is the first-order change of $C^{k,b}$ under
$\delta M^{k,b}=-A_kM^{k,b}+M^{k,b}A_{k+b}$.  $S$ and $\mathcal K$ are
derivatives of $N_k\Omega$ in the inner product
$\langle X,Y\rangle=\mathrm{Re}\sum_k\mathrm{Tr}(X_k^\dagger Y_k)$:

$$
\frac{d\Omega}{d\epsilon}=\frac{1}{N_k}\langle A,S\rangle,
\qquad
\frac{d^2\Omega}{d\epsilon^2}=\frac{1}{N_k}\langle A,\mathcal K[A]\rangle .
$$

In terms of the gradient $G^{(\mathbf k)}$ of Marzari and Vanderbilt (Ref.
[@marzari-prb97], Eq. (52)), $S_k=-G^{(\mathbf k)}$: the steepest-descent
direction is $-S_k$.

Three properties are worth knowing when using these routines:

- **Change of the gradient.**  To first order the gradient at the gauge
  $Ve^{\epsilon A}$ is $S+\epsilon\,\delta S$ with
  $\delta S_k=\mathcal K[A]_k-\tfrac12[A_k,S_k]$.  The commutator does not
  contribute to the second derivative of $\Omega$, because
  $\mathrm{Tr}(A^\dagger[A,S])=0$ for anti-Hermitian $A$, and it vanishes at a
  stationary point.
- **Symmetry.**  $\mathcal K$ is the Hessian of $N_k\Omega$ on the manifold of
  gauges (the commutator above is the connection term), so it is self-adjoint,
  $\langle A',\mathcal K[A]\rangle=\langle A,\mathcal K[A']\rangle$, at any
  gauge.  It is positive semi-definite only at a minimum.
- **Null space.**  The spread is invariant under a k-independent change of
  phase of each Wannier function, $A_k=i\Theta$ with $\Theta$ real and
  diagonal.  The gradient then transforms as
  $S_k\rightarrow e^{-i\epsilon\Theta}S_ke^{i\epsilon\Theta}$, so that
  $\delta S=i[S,\Theta]$ and $\mathcal K[i\Theta]_k=\tfrac i2[S_k,\Theta]$.
  This vanishes at a stationary point: there, the `num_wann` uniform phases
  span the null space of $\mathcal K$.  A linear solve with $\mathcal K$
  therefore has to exclude them, by removing the mean diagonal phase
  $\frac{1}{N_k}\sum_k\mathrm{Im}(A_k)_{nn}$ from its vectors.

The matrices $A_k$, $S_k$, $H_k$ and $\mathcal K[A]_k$ are passed in arrays of
dimension (`num_wann`, `num_wann`, number of k-points).  By default the last
dimension runs over the k-points held by the calling MPI rank, in the same
order as in `m_matrix_local`.  If the optional argument `global` is true the
arrays hold all `num_kpts` k-points instead: input arrays are then read only at
the k-points held by the calling rank, and output arrays are valid on every
rank on return.

### w90_spread_value

Evaluate the spread and its components at the current gauge, without
minimising it.  `omega_i`, `omega_d` and `omega_od` are the gauge-invariant,
diagonal and off-diagonal parts and `omega_tot` is their sum.  The centres and
spreads returned by [w90_get_centres](#w90_get_centres) and
[w90_get_spreads](#w90_get_spreads) are updated.

```fortran title="Fortran"
  subroutine w90_spread_value(common_data, omega_i, omega_d, omega_od, &
                              omega_tot, istdout, istderr, ierr)

    type(lib_common_type), intent(inout) :: common_data
    real(kind=dp), intent(out) :: omega_i, omega_d, omega_od, omega_tot
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
```

### w90_spread_gradient

Return the gradient $S_k$ of the spread at the current gauge and, if `h` is
present, the Hermitian part $H_k$.

```fortran title="Fortran"
  subroutine w90_spread_gradient(common_data, s, istdout, istderr, ierr, h, &
                                 global)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(out) :: s(:, :, :)
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    complex(kind=dp), intent(out), optional :: h(:, :, :)
    logical, intent(in), optional :: global
```

### w90_spread_hessian_apply

Return the Hessian-vector product $\mathcal K[A]_k$ at the current gauge for a
set of anti-Hermitian matrices $A_k$.  Each call costs about one matrix
product per k-point and neighbour, plus the replication of $A$ on all ranks.

```fortran title="Fortran"
  subroutine w90_spread_hessian_apply(common_data, a, ka, istdout, istderr, &
                                      ierr, global)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(in) :: a(:, :, :)
    complex(kind=dp), intent(out) :: ka(:, :, :)
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    logical, intent(in), optional :: global
```

### w90_spread_hessian_solve

Solve $\mathcal K[X]=R$ at the current gauge for a set of anti-Hermitian
matrices $R_k$, by conjugate gradients starting from $X=0$.  The uniform phases
that $\mathcal K$ does not determine (see [above](#derivatives-of-the-spread))
are removed from $R$, and $X$ has none.

The iteration stops when the norm of the residual has dropped to `tol` times
that of $R$, or after `max_iter` iterations; each iteration costs one
Hessian-vector product.  `niter` is the number of iterations made and `resid`
the norm of the last residual relative to that of $R$.  The outcome is returned
in `info`:

| `info` | Meaning |
|:------:|:--------|
| 0 | converged to `tol` |
| 1 | `max_iter` reached; `x` is the last iterate |
| 2 | a direction of non-positive curvature was met; `x` is the last iterate |

None of these is an error: `ierr` is zero in all three cases.  $\mathcal K$ is
positive only in a neighbourhood of a minimum of the spread, so `info = 2` is to
be expected far from one.  The iterate returned is then what conjugate gradients
had built before meeting that direction, which is zero if it was the first.

With $R=-S$ the solution is the Newton step, and the iteration
$V_k\rightarrow V_ke^{X_k}$ converges quadratically to the minimum of the spread
from a gauge close enough to it.  This is what `wannier90.x` does when
[`use_newton`](parameters.md#logical-use_newton) is set, with a line search and
a fallback on conjugate-gradient steps where $\mathcal K$ is not positive.  A
calling code can do the same with the routines of this section:

```fortran title="Fortran"
    do
      ! gradient at the current gauge
      call w90_spread_gradient(w90main, s, stdout, stderr, ierr, global=.true.)
      if (sqrt(sum(abs(s)**2)) < threshold) exit

      ! Newton step: K[x] = -s
      rhs = -s
      call w90_spread_hessian_solve(w90main, rhs, x, 1.0e-6_dp, 100, niter, &
                                    resid, info, stdout, stderr, ierr, &
                                    global=.true.)
      if (info == 2) exit ! not close enough to a minimum for Newton steps

      ! new gauge v_k = u_k exp(x_k), built by the caller from the current
      ! u_matrix; hand it over in u_opt together with the original overlaps
      u_opt = v
      m_matrix_local = m0_local
      call w90_project_overlap(w90main, stdout, stderr, ierr)
    end do
```

```fortran title="Fortran"
  subroutine w90_spread_hessian_solve(common_data, rhs, x, tol, max_iter, &
                                      niter, resid, info, istdout, istderr, &
                                      ierr, global)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(in) :: rhs(:, :, :)
    complex(kind=dp), intent(out) :: x(:, :, :)
    real(kind=dp), intent(in) :: tol
    integer, intent(in) :: max_iter
    integer, intent(out) :: niter
    real(kind=dp), intent(out) :: resid
    integer, intent(out) :: info
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    logical, intent(in), optional :: global
```

### w90_spread_gradient_rate

Return the rate of change of the gradient $S_k$ when the overlaps between the
Bloch states change in time, at the rate $\dot M_0^{k,b}$, and the gauge is held
fixed:

$$
\left.\frac{\partial S_k}{\partial t}\right|_V=\mathrm{skew}\Big(2\sum_b w_b
\big(\dot M^{k,b}C^{k,b}+M^{k,b}\dot C^{k,b}\big)\Big),
\qquad \dot M^{k,b}=V_k^\dagger\dot M_0^{k,b}V_{k+b},
$$

where $\dot C^{k,b}$ is the rate of change of $C^{k,b}$ that follows from
$\dot M^{k,b}$.  This is for Bloch states that evolve in time, as in a
real-time propagation.  If the gauge moves as well, $\dot V_k=V_k\dot A_k$, the
gradient changes at the rate

$$
\frac{dS}{dt}=\left.\frac{\partial S}{\partial t}\right|_V
+\mathcal K[\dot A]-\tfrac12[\dot A,S].
$$

`dm0_local` holds $\dot M_0^{k,b}$ and has the shape and the distribution over
k-points of `m_matrix_local`.  The overlaps obey
$M_0^{k+b,-b}=(M_0^{k,b})^\dagger$, and so must their rate of change: the
gradient is evaluated assuming it, and this is not checked.

In addition to the requirements of the other routines of this section,
`u_matrix` must hold the gauge $V_k$ that `m_matrix_local` is in, as it does
after [w90_project_overlap](#w90_project_overlap) or
[w90_wannierise](#w90_wannierise), and `num_bands` must equal `num_wann`.

```fortran title="Fortran"
  subroutine w90_spread_gradient_rate(common_data, dm0_local, dsdt, istdout, &
                                      istderr, ierr, global)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(in) :: dm0_local(:, :, :, :)
    complex(kind=dp), intent(out) :: dsdt(:, :, :)
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    logical, intent(in), optional :: global
```

### w90_gauge_velocity

Return the velocity $\dot A_k=V_k^\dagger\dot V_k$ of the gauge that keeps the
Wannier functions maximally localised while the Bloch states evolve in time.
It is the solution of

$$
\mathcal K[\dot A]=-\left.\frac{\partial S}{\partial t}\right|_V-\eta\,S,
$$

with the right-hand side built from `dm0_local` as in
[w90_spread_gradient_rate](#w90_spread_gradient_rate) and the system solved as
in [w90_spread_hessian_solve](#w90_spread_hessian_solve); `tol`, `max_iter`,
`niter`, `resid` and `info` have the same meaning as there, and the requirements
are those of `w90_spread_gradient_rate`.

Along this velocity the gradient obeys $dS/dt=-\eta S-\tfrac12[\dot A,S]$.  A
gauge that is maximally localised, $S=0$, therefore stays so.  In practice the
gauge is advanced in finite time steps and a small gradient builds up; with
$\eta>0$ it decays at the rate $\eta$ instead (its norm, as the commutator does
not change it).  `eta` is in the inverse of the unit of time of `dm0_local`; a
value of the order of the inverse of the time step removes the gradient within
a few steps.

A step of a propagation then reads, for the calling code:

1. store $M_0(t)$ in `m_matrix_local` and the gauge $V(t)$ in `u_matrix_opt`,
   and call [w90_project_overlap](#w90_project_overlap);
2. call `w90_gauge_velocity` with $\dot M_0(t)$;
3. advance the gauge, e.g. $V_k(t+\Delta t)=V_k(t)\,e^{\Delta t\,\dot A_k}$, or
   with the integrator used for the states.

`info = 2` means that the gauge is not close to a minimum of the spread (the
Hessian is not positive there), which the velocity cannot repair: minimise the
spread with [w90_wannierise](#w90_wannierise) first.

```fortran title="Fortran"
  subroutine w90_gauge_velocity(common_data, dm0_local, eta, adot, tol, &
                                max_iter, niter, resid, info, istdout, &
                                istderr, ierr, global)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(in) :: dm0_local(:, :, :, :)
    real(kind=dp), intent(in) :: eta
    complex(kind=dp), intent(out) :: adot(:, :, :)
    real(kind=dp), intent(in) :: tol
    integer, intent(in) :: max_iter
    integer, intent(out) :: niter
    real(kind=dp), intent(out) :: resid
    integer, intent(out) :: info
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    logical, intent(in), optional :: global
```

### w90_set_option

Call w90_set_option to specify options guiding the operation of the library.
Variable names and acceptable data types are the same as for the wannier90.x
executable's input (.win) file (with some exceptions associated with
projections, see below).  Arguments are the Wannier90 library object, a string
specifying the option and the corresponding data.  The type of the data must
match that expected for the specified option.

w90_set_option can be called any number of times, in any order (it accumulates
data in an internal structure).

w90_input_setopt must be called after the last call to w90_set_option.

```fortran title="Fortran"
    CALL w90_set_option(w90main, 'kpoints', kpt_latt)   ! rank-2 real array
    CALL w90_set_option(w90main, 'mp_grid', mp_grid)    ! rank-1 integer array
    CALL w90_set_option(w90main, 'num_iter', num_iter)  ! integer scalar
    CALL w90_set_option(w90main, 'spinors', noncolin)   ! logical
    CALL w90_set_option(w90main, 'dis_froz_max', dis_froz_max) ! real scalar
```

#### k-point path for band-structure plotting

The `kpoint_path` block of the input file mixes labels and coordinates, so in
the library the two are set separately: the coordinates under the name of the
block and the labels under `kpoint_path_labels`.  Both must be set.

For a path of $n$ segments, `kpoint_path` is a real array of dimension
(3,2n) holding the start and end point of each segment in turn, in fractional
coordinates, and `kpoint_path_labels` is a character array of dimension (2n)
holding the corresponding labels.

```fortran title="Fortran"
    real(kind=dp) :: kpath(3, 4)        ! two segments: G-X and X-M
    character(len=1) :: klabels(4)

    kpath(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]; klabels(1) = 'G'
    kpath(:, 2) = [0.5_dp, 0.0_dp, 0.0_dp]; klabels(2) = 'X'
    kpath(:, 3) = [0.5_dp, 0.0_dp, 0.0_dp]; klabels(3) = 'X'
    kpath(:, 4) = [0.5_dp, 0.5_dp, 0.0_dp]; klabels(4) = 'M'

    CALL w90_set_option(w90main, 'bands_plot', .true.)
    CALL w90_set_option(w90main, 'kpoint_path', kpath)
    CALL w90_set_option(w90main, 'kpoint_path_labels', klabels)
```

An explicit list of k-points may be given instead, using three arrays:

| option                   | type and dimension | purpose                       |
|--------------------------|--------------------|-------------------------------|
| `explicit_kpath`         | real (3,K)         | the K k-points of the path    |
| `explicit_kpath_labels`  | real (3,P)         | the P labelled special points |
| `explicit_kpath_symbols` | character (P)      | labels of the special points  |

Labels are used exactly as given; unlike labels read from the input file,
they are not converted to upper case.

### w90_input_setopt

Call w90_input_setopt to initialise the library after setting all options using
w90_set_option.

Arguments are the Wannier90 library object, a string specifying the base of
filenames to be created (or read) by the library, integer Fortran unit numbers
for standard error and output streams and an integer status value.  Successful
processing of input returns ierr zero.

!!! warning
    w90_input_setopt must follow all w90_set_option calls.

```fortran title="Fortran"
  subroutine w90_input_setopt(common_data, seedname, istdout, istderr, ierr)

    character(len=*), intent(in) :: seedname
    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_get_nn

Returns number of points used in finite difference scheme (k' for each k).  This
should be used to allocate arrays.

Must follow w90_input_setopt

```fortran title="Fortran"
  subroutine w90_get_nn(common_data, nn, istdout, istderr, ierr)

    integer, intent(out) :: nn, ierr
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_get_nnkp

Returns tabulation of finite difference scheme k' indices.

On entry, nnkp must be allocated with dimension(num_kpts,nn) where nn is the
number of points in the FD scheme (returned by w90_get_nn) and num_kpts is the
total number of k-points (FBZ).

Must follow w90_input_setopt

```fortran title="Fortran"
  subroutine w90_get_nnkp(common_data, nnkp, istdout, istderr, ierr)

    integer, intent(out) :: nnkp(:, :), ierr
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_get_gkpb

Get BZ offsets corresponding to each k,k' pair described in nnkp.

On entry, gkpb must be allocated with dimension(3,num_kpts,nn) where nn is the
number of points in the FD scheme (returned by w90_get_nn) and num_kpts is the
total number of k-points (FBZ).

Must follow w90_input_setopt

```fortran title="Fortran"
  subroutine w90_get_gkpb(common_data, gkpb, istdout, istderr, ierr)

    integer, intent(out) :: gkpb(:, :, :), ierr
    integer, intent(in) :: istdout, istderr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_get_proj

The Wannier90 library can be used to translate a set of strings describing
projections into a set of arrays containing the position, angular momentum,
spin projection, etc, that can be directly used for setting up the projection
matrix $A$.

This is a convenience function for plane-wave codes that do not have a natural
basis for projection, or to take advantage of Wannier90's flexible projection
description mechanism.

Parsing the projection tokens requires the specification of both the atom
positions and their symbols, as well as the projection strings.

Unlike for other array inputs, when specifying projections it is necessary to
call w90_set_option successively for each projection string.

w90_get_proj takes as arguments a series of pre-allocated arrays, which must be
adequately sized

```fortran title="Fortran"
  subroutine w90_get_proj(common_data, n, site, l, m, s, rad, x, z, sqa, zona, &
                          istdout, istderr, ierr)

    integer, intent(in) :: istdout, istderr
    integer, intent(inout) :: n, l(:), m(:), s(:)
    integer, intent(inout) :: rad(:)
    integer, intent(out) :: ierr
    real(kind=dp), intent(inout) :: site(:, :)
    real(kind=dp), intent(inout) :: sqa(:, :), z(:, :), x(:, :), zona(:)
    type(lib_common_type), intent(in), target :: common_data
```

| argument | type                             | purpose                        |
|----------|----------------------------------|--------------------------------|
| n        | integer                          | number of projections          |
| site     | double precision, dimension(3,n) | origin of projections          |
| l        | integer, dimension(n)            | angular quantum number         |
| m        | integer, dimension(n)            | orbital quantum number         |
| s        | integer, dimension(n)            | spin quantum number            |
| rad      | integer, dimension(n)            | model for radial function      |
| x        | double precision, dimension(3,n) | vector defining $x$            |
| z        | double precision, dimension(3,n) | vector defining $z$            |
| sqa      | double precision, dimension(3,n) | spin quantisation vector       |
| zona     | double precision, dimension(n)   |                                |
| istdout  | integer                          | Fortran unit number for stdout |
| istderr  | integer                          | Fortran unit number for stderr |
| ierr     | integer                          | error status, zero on success  |

The spin quantum number s is +1 or -1 if `spinors = .true.`, and 0 otherwise.

Must follow w90_input_setopt.

### w90_get_centres

Probe library for position of WF centres.

On entry, centres must be a double precision array allocated with
dimension(3,num_wannier)

Must follow w90_input_setopt

(No error code.)

```fortran title="Fortran"
  subroutine w90_get_centres(common_data, centres)

    real(kind=dp), intent(out) :: centres(:, :)
    type(lib_common_type), intent(in) :: common_data
```

### w90_get_spreads

Probe library for position of WF spreads.

On entry, spreads must be a double precision array allocated with
dimension(num_wannier).

Must follow w90_input_setopt

(No error code.)

```fortran title="Fortran"
  subroutine w90_get_spreads(common_data, spreads)

    real(kind=dp), intent(out) :: spreads(:)
    type(lib_common_type), intent(in) :: common_data
```

### w90_plot

Perform plotting functions.  Arguments are the Wannier90 library object, integer
Fortran unit numbers for standard error and output streams and an integer status
value.  Successful optimisation returns ierr zero.

```fortran title="Fortran"
  subroutine w90_plot(common_data, istdout, istderr, ierr)

    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_transport

Perform those transport property calculations that are implemented in the
Wannier90 main executable (note that this is a much smaller functionality than
that afforded by postw90.x).  Arguments are the Wannier90 library object,
integer Fortran unit numbers for standard error and output streams and an
integer status value.  Successful optimisation returns ierr zero.

```fortran title="Fortran"
  subroutine w90_transport(common_data, istdout, istderr, ierr)

    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_set_eigval

Pass a pointer to a preexisting double precision array of dimension(nbands,
num_kpts).

This must be accomplished before calling w90_disentangle.  Contents of the array
(the eigenvalues of each band at each k-point) need not be valid at call to
set_eigval, but must be valid at call to w90_disentangle.

This must follow w90_input_setopt.

```fortran title="Fortran"
  subroutine w90_set_eigval(common_data, eigval)

    type(lib_common_type), intent(inout) :: common_data
    real(kind=dp), intent(in), target :: eigval(:, :)
```

### w90_set_u_opt

Pass a pointer to a preexisting double precision complex array of
dimension(nbands, num_wannier, num_kpts).

This must be accomplished before calling w90_disentangle.

This must follow w90_input_setopt.

```fortran title="Fortran"
  subroutine w90_set_u_opt(common_data, u_matrix_opt)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: u_matrix_opt(:, :, :)
```

### w90_set_m_local

Pass a pointer to a preexisting double precision complex array of
dimension(nbands, nbands, nn, nklocal), where nklocal is the number of kpoints
associated with this rank and nn is the number of finite difference k-point
neighbours.  In serial, nklocal equals num_kpoints.  The distribution of M
across k-points is described by the `distk` array.

This must be done before calling w90_disentangle or w90_wannierise and must
follow w90_input_setopt.

```fortran title="Fortran"
  subroutine w90_set_m_local(common_data, m_matrix_local)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: m_matrix_local(:, :, :, :)
```

### w90_set_u_matrix

Pass a pointer to a preexisting double precision complex array of
dimension(num_wannier, num_wannier, num_kpoints).

The full U matrix is duplicated on all ranks.

This must be accomplished before calling w90_disentangle or w90_wannierise.

This must follow w90_input_setopt.

```fortran title="Fortran"
  subroutine w90_set_u_matrix(common_data, u_matrix)

    type(lib_common_type), intent(inout) :: common_data
    complex(kind=dp), intent(inout), target :: u_matrix(:, :, :)
```

### w90_input_reader

w90_input_reader provides an optional mechanism for passing additional flags to
the library using the input (.win) file.  All valid input tokens of the main
program may be specified in this way, except for variables listed in
[w90_set_option](#w90_set_option), i.e. the most important variables defining the
calculation must be specified by w90_set_option.

w90_input_reader must be called after w90_input_setopt.

If optional variables are specified using w90_input_setopt and then subsequently
found in the input file during a call to w90_input_reader, then the input file
value overwrites the former value.

The name of the input file that is read is 'seedname.win' where seedname is the
string passed to w90_input_setopt.

Arguments are the Wannier90 library object, integer Fortran unit numbers for
standard error and output streams and an integer status value.  Successful
optimisation returns ierr zero.

```fortran title="Fortran"
  subroutine w90_input_reader(common_data, istdout, istderr, ierr)

    integer, intent(in) :: istdout, istderr
    integer, intent(out) :: ierr
    type(lib_common_type), intent(inout) :: common_data
```

### w90_free

Deallocates all memory used by the library object and nullifies pointers to
external matrices.  Call this function to re-use a library data object.

A demonstration of repeated use is in test_suite/library/fortran-free/.

```fortran title="Fortran"
  subroutine w90_free(common_data)
```

## Compiling and Linking

Depending on whether a serial or MPI compilation has happened, different
library files are produced:

| filename              | description                                 |
|-----------------------|---------------------------------------------|
| libwannier90.a        | static library                              |
| libwannier90.so.4     | dynamic library                             |
| w90_library.mod       | fortran module                              |
| wannier90.h           | C header (compile with WANNIER90_WITH_C=ON) |

To generate dynamic libraries using GNU make, you need to build the target
"dynlib"

```bash
    make dynlib
```

The directory containing the libraries must be added to your link line
and library search path.

You need to "use" the library fortran module to have access to the type and
function definitions in your code: the directory containing the module file
must be added to your "include" path.

The library should be compiled with the same compiler as the calling code.

If you link to the parallel library, you must initialise the MPI system
(mpi_init) and must pass a valid communicator to the library (failure to do
this results in an error:  "Error: parallel Wannier90 library invoked with
invalid communicator, exiting.  Use w90_set_comm()!" )

## Examples

See directory: test-suite/library/fortran/

## C Interface

A C interface is provided using fortran 2003's iso_c_binding; the functions
available are described in the header file "wannier90.h" and follow the
fortran interface except for the passing of multi-dimensional arrays as options,
where different functions must be called for 1-d and 2-d data.

An example that re-implements the main wannier90 executable is given in
directory test-suite/library/C-interface/

## Python interface

The directory `test-suite/library/py-f90wrap/` in the sources contains an
Python wrapping of the Fortran library.  It is constructed using the [f90wrap
package](https://github.com/jameskermode/f90wrap) (See also DOI
10.1088/1361-648X/ab82d2).  Specifiy `F90WRAP` in the build configuration.

### Build instructions

- Make sure f90wrap is installed
- cd test-suite/library/py-f90wrap
- make -f Makefile

Edit the makefiles as appropriate.

### Use

- if wannier90 is installed in e.g. W90DIR then export
  PYTHONPATH=$(W90DIR)/test-suite/library/py-f90wrap

- since the wannier90 wrapper is built as a separate shared lib, also export
  LD_LIBRARY_PATH=$(W90DIR)/test-suite/library/py-f90wrap

- run python3 and type commands or 'python3 script.py' (the mpi version is
  something like 'mpirun -np n python3 script.py')

The serial example is for diamond; just edit the seedname in the read call and
alter what you want to run after wannierise. MPI the same with the extra
imports.

example-dos.py tests one of the DOS examples with the draft postw90 interface.

## Frequently Asked Questions

### Can symmetry adapted WF be calculated using the library?

Not yet.

### C-interface is not built

The library needs to be built in serial for c_interface and you must set the
environment variable WANNIER90_WITH_C before invoking make.

### Error messages "Fortran runtime error: File cannot be deleted"

Likely you are using the incorrect mpirun command (causing several serial
instances to be executed concurrently); the mpirun command must correspond to
the library used during compilation.

### Inconsistency in library compilation and compilation of code calling library

Fortran modules are compiler specific.  Errors such as "Fatal Error: Reading
module ‘w90_library.mod’ at line 1 column 2: Unexpected EOF" suggest that
different compilers (or compiler versions) are being used.

### Inconsistency in MPI flavour used

MPI libraries for Fortran may support both old style ('use mpi') and more
modern interfaces ('use mpi_f08'); depending on the interface used to build the
library, communicator objects may be specially typed or treated as integer and
this must be consistent with what is used in the calling code.  This behaviour
can be adjusted by compiling Wannier90 with use of COMMS=MPI90 , MPI08 or MPIH,
as needed.

```bash
696 | call input_setopt(w90main, filename, stdout, stderr, ierr, comm)
    |
Error: Type mismatch in argument ‘comm’ at (1); passed INTEGER(4) to TYPE(mpi_comm)
```

### Build requirements

1. Do not use 'no_realloc_lhs' option

2. [libasan](https://github.com/google/sanitizers/wiki/AddressSanitizer) may fail
for gcc/openmpi builds (at pmpi_init() call); similarly ifx/impi builds with
"-check" ("-check all")

### Parallel libraries cannot be called from serial code

Parallel libraries cannot be called from serial code because mpi_init() must be
called before any call to the Wannier90 library when it is built with MPI.
Recomple a serial version if necessary.

This direction is reported: a parallel build whose communicator was never set
fails in [w90_input_setopt](#w90_input_setopt) with an invalid-communicator
error.

### Serial libraries called from parallel code

The converse is *not* detected by the library.  A serial build accepts
[w90_set_comm](#w90_set_comm), ignores it, and then performs the whole
calculation on every process using only the data that process holds; on more
than one rank the results are wrong and no error is raised.  The library cannot
detect this by itself: with no MPI support compiled in it has no way to ask how
many ranks the caller has.  A parallel caller should therefore check
`w90_is_mpi_build` and fail on its own terms.
