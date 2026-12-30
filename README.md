# Longitudinal Hund’s J from DFPT in Quantum ESPRESSO 7.5

This experimental Fortran extension adds a longitudinal spin-response calculation to `hp.x`. Set `hund_j=.true.` to compute an effective on-site Hund parameter in eV using density functional perturbation theory (DFPT). Leave the option unset to run the standard Hubbard U and V calculation.

The repository includes eight complete replacement files for [Quantum ESPRESSO 7.5](https://github.com/QEF/q-e/tree/qe-7.5), example inputs, and a Fortran 2008 regression test. The extension builds within the QE source tree. No Python or patch utility is required.

**Validation status.** The serial build was tested on silicon. MPI, GPU execution, and magnetically ordered materials remain unvalidated. The spin-response mode requires collinear spin and does not support spin–orbit coupling.

## Build the serial executables

Install Git, Make, GCC, GFortran, and the development packages for BLAS, LAPACK, and FFTW3. On Debian or Ubuntu, run the following command.

```sh
sudo apt-get install git build-essential gfortran libblas-dev liblapack-dev libfftw3-dev
```

Run the following commands from the root of this repository. Use a fresh clone because the copy step overwrites eight files in `HP/src/`.

```sh
git clone --depth 1 --branch qe-7.5 https://github.com/QEF/q-e.git qe-7.5
git -C qe-7.5 submodule update --init external/devxlib external/mbd
cp HP/src/*.f90 qe-7.5/HP/src/
cd qe-7.5
./configure --disable-parallel
make -j4 pw hp
cd ..
```

Use the executables in `qe-7.5/bin/` throughout. An unmodified installation of `hp.x` will reject the new input option.

## Run the silicon example

The example uses a pseudopotential distributed with QE 7.5. Run the ground-state calculation first, then compute J and check the result.

```sh
mkdir -p demo/tmp
cd demo
cp ../qe-7.5/EPW/examples/sic/pp/Si.pz-vbc.UPF .
../qe-7.5/bin/pw.x -in ../examples/scf.in > scf.out
../qe-7.5/bin/hp.x -in ../examples/j.in > j.out
cat si.Hund_J.dat
gfortran -std=f2008 -Wall -fcheck=all ../tests/check_si.f90 -o check_si
./check_si
cd ..
```

Check both logs for `JOB DONE.`. The test should print `PASS` with approximately **0.404225 eV** for each Si site. It independently inverts the two response matrices using the analytical formula for a 2 × 2 matrix and checks the screened response against stored finite-difference values.

The test applies only to the supplied two-site example at $\mathbf q=0$. The finer 2 × 2 × 2 grid in [q.in](examples/q.in) gave approximately 0.468700 eV. These values are regression targets. Converge the plane-wave cutoffs, k and q meshes, and response thresholds before interpreting J physically.

## Calculate J for another material

1. Run `pw.x` with `nspin=2`, a compatible `HUBBARD` card, and zero initial `J0`. Use `atomic` or `ortho-atomic` projectors. List Hubbard atoms first in `ATOMIC_POSITIONS`.
2. Set `prefix` and `outdir` in `&INPUTHP` to match the ground-state calculation. Select a q mesh for your system and keep `background='no'`.
3. Run the modified `hp.x` with the spin-response option enabled. The input below uses the silicon example settings.

```fortran
&INPUTHP
  prefix = 'si',
  outdir = './tmp',
  nq1 = 1, nq2 = 1, nq3 = 1,
  hund_j = .true.,
  background = 'no',
  conv_thr_chi = 1.d-7,
  iverbosity = 2
/
```

| Output | Contents |
| --- | --- |
| `<prefix>.Hund_J.dat` | Reciprocal condition estimates, site indices, species, orbital labels, and longitudinal J in eV |
| `gamma0` and `gamma` in the same file | Bare and screened spin-response matrices in inverse eV, printed when `iverbosity >= 2` |
| `<outdir>/HP_J/` | Intermediate spin-response files, kept separate from the charge-response files in `<outdir>/HP/` |

Use a fresh working directory when changing the structure, ground state, projectors, or q mesh. Save the final output before repeating a calculation with the same prefix.

### Calculate U, V, and J from the same ground state

Run separate charge and spin calculations. The following example uses [uv.in](examples/uv.in) to prepare the ground state and [huv.in](examples/huv.in) for the standard U and V calculation. The `sed` command sets the matching prefix for J.

```sh
mkdir -p demo-uv/tmp
cd demo-uv
cp ../qe-7.5/EPW/examples/sic/pp/Si.pz-vbc.UPF .
../qe-7.5/bin/pw.x -in ../examples/uv.in > scf.out
../qe-7.5/bin/hp.x -in ../examples/huv.in > uv.out
sed "s/'si'/'uv'/" ../examples/j.in > j.in
../qe-7.5/bin/hp.x -in j.in > j.out
cat uv.Hubbard_parameters.dat uv.Hund_J.dat
cd ..
```

## Method and conventions

A local perturbation shifts the spin-up and spin-down levels on site $K$ by $+\beta_K$ and $-\beta_K$, respectively. The splitting is $2\beta_K$. The projected magnetization $M_I=N_{I\uparrow}-N_{I\downarrow}$ is measured in electron counts. At fixed external charge field $\alpha$, the code evaluates

$$
\Gamma_{IK}=\left.\frac{\partial M_I}{\partial\beta_K}\right|_{\alpha},
\qquad
J_{\mathrm{long},I}=\left[\Gamma^{-1}-\Gamma_0^{-1}\right]_{II}.
$$

The first Sternheimer iteration gives the bare response $\Gamma_0$. Self-consistent relaxation gives the screened response $\Gamma$. The code inverts both full site-response matrices before extracting the diagonal, so the result includes the response of neighboring sites.

The external charge field stays fixed while the charge density can relax. When charge and spin responses couple, jointly inverting both channels can yield a different curvature. The reported J describes a longitudinal on-site response. It should not be interpreted as an intersite Heisenberg exchange constant.

See the [full derivation and validation notes in Portuguese](Teoria_J_DFPT.md) and the [upstream HP input reference](https://www.quantum-espresso.org/Doc/INPUT_HP.html). The `hund_j` option is specific to this extension.

## Source guide

| Files under [HP/src](HP/src/) | Role |
| --- | --- |
| `hpcom.f90`, `hp_readin.f90`, `hp_bcast_input.f90` | Declare, validate, and broadcast the new option |
| `hp_dvpsi_pert.f90` | Reverse the external perturbation for spin-down states |
| `hp_solve_linear_system.f90` | Check convergence of the bare response |
| `hp_dnsq.f90`, `hp_calc_chi.f90` | Monitor convergence and form the spin-resolved trace difference |
| `hp_postproc.f90` | Check conditioning, invert the response matrices, and write J |

## License

The modified sources derive from Quantum ESPRESSO 7.5 and retain the original copyright notices. See [LICENSE](LICENSE) for the GNU General Public License, version 2.

