! SPDX-License-Identifier: GPL-2.0-only
! Regression check for examples/scf.in + examples/j.in (two sites, q=0).
program check_si
  use iso_fortran_env, only: dp => real64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: u, i, site, principal
  character(256) :: header
  character(8) :: species, orbital
  real(dp) :: j(2), g0(2,2), g(2,2), reference(2)
  open(newunit=u,file='si.Hund_J.dat',status='old',action='read')
  read(u,'(A)') header
  read(u,'(A)') header
  if (index(header,'J_long_eV') == 0) error stop 'Unexpected file format'
  do i=1,2
     read(u,*) site, species, principal, orbital, j(i)
     if (site /= i .or. species /= 'Si' .or. principal /= 3 .or. orbital /= 'p') &
         error stop 'Expected Si 3p'
  end do
  call matrix('# gamma0',g0)
  call matrix('# gamma ',g)
  close(u)
  reference = inverse_diagonal(g) - inverse_diagonal(g0)
  if (.not.all(ieee_is_finite(j)) .or. .not.all(ieee_is_finite(reference))) error stop 'Nonfinite J'
  if (maxval(abs(j-reference)) > 1.e-10_dp) error stop 'Inverse or sign mismatch'
  if (maxval(abs(j-0.404225_dp)) > 0.002_dp) error stop 'Unexpected J for q=0'
  ! Central differences of the two site moments at +/-0.01 eV.
  if (maxval(abs(g(:,1)-[-0.6135_dp,0.5385_dp])) > 0.003_dp) error stop 'Spin response mismatch'
  print '(a,2f14.8)', 'PASS  J_long (eV) ', j
contains
  subroutine matrix(label,a)
    character(*), intent(in) :: label
    real(dp), intent(out) :: a(2,2)
    integer :: row
    read(u,'(A)') header
    if (index(header,label) /= 1) error stop 'Use j.in with iverbosity=2'
    do row=1,2
       read(u,*) a(row,:)
    end do
    if (.not.all(ieee_is_finite(a))) error stop 'Nonfinite response'
  end subroutine
  function inverse_diagonal(a) result(d)
    real(dp), intent(in) :: a(2,2)
    real(dp) :: d(2), det
    det = a(1,1)*a(2,2) - a(1,2)*a(2,1)
    if (abs(det) < 1.e-12_dp) error stop 'Singular test matrix'
    d = [a(2,2),a(1,1)] / det
  end function
end program
