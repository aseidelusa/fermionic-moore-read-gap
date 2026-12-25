# The fermionic Moore–Read spectral gap

**Alexander Seidel and Xiang Tang** · v0.2

[Planar proof (PDF)](planar/Moore-Read-Mixed-Occupations.pdf) · [Spherical proof (PDF)](sphere/Moore-Read-Spherical-Gap.pdf) · [Original proof (PDF)](v0.1/Fermionic-Moore-Read-gap.pdf) · [Run the checks](#reproduce-the-finite-checks) · [Provenance](PROVENANCE.md)

The fermionic Moore–Read parent Hamiltonian penalizes the closest approach allowed to three spin-polarized electrons in the lowest Landau level. We take the penalty for each unordered triple to be one. We prove a positive lower bound on the energy of any excitation orthogonal to the entire zero-energy space. The bound is uniform in particle number, on the plane and on the sphere.

The two geometries differ in the numerical information we obtain.

| Geometry | Lower bound on the positive spectrum |
| --- | --- |
| Plane, every particle number and angular momentum | **0.021973974496** |
| Sphere, lower limit as the flux increases, uniformly in particle number | **0.021973974496** |
| Sphere, every flux and every allowed particle number | **A uniform positive constant** |
| Sphere, flux at least $10^{22}$ | $1/50$ |
| Sphere, flux 2 through 17 | Strictly greater than $1/3$ by exact finite tests |

The spherical result includes the Moore–Read sequence $L=2N-3$ for even $N$. The explicit estimate for the intermediate fluxes is much weaker. Whether $1/50$ holds at **every** flux is left open.

## The operator inequalities

On the plane, $H_N$ is the sum of the orthogonal projectors onto relative degree three, with the identity on the trimer center. On the sphere at flux $L$, each projector selects the spin $(3L-6)/2$ subspace of the antisymmetric three-electron space. In the respective geometries we obtain

$$
H_N^2 \succeq D_{\ge 35} + 0.021973974496\,H_N ,
$$

$$
H_{N,L}^2 \succeq D_{\ge 35}^{L}
 + \left(0.021973974496-\frac{10^{19}}{L}\right)H_{N,L}
 \qquad (L\ge 2).
$$

The two $D$ terms are positive semidefinite. They retain the ordered disjoint triple contacts at relative trimer angular momentum or spin deficit at least 35. Dropping them gives the corresponding bounds on positive eigenvalues. On the sphere there are only $L+1$ one-particle orbitals, so below any fixed flux threshold there are only finitely many nontrivial spectra. Page 15 of the [spherical note](sphere/Moore-Read-Spherical-Gap.pdf) also gives an explicit, very small constant for this finite range.

## How eighteen orbitals suffice

Removing a compact triple leaves its center and the remaining electrons, which we call spectators. For fixed particle number the total number of spectators is known, but their occupations relative to the triple carry considerably more information. The Pauli principle bounds suitable combinations of those occupations independently of how many electrons are present.

One can resolve the trimer center in orbital $a$ and remove a further electron in orbital $k$. Different choices of $(a,k)$ with the same sum can leave the same state behind. In v0.2 we retain the interference between these alternatives. It survives tracing out the common center and changes the weight assigned to each relative angular momentum. The [planar note](planar/README.md) explains the improvement from the [v0.1 bound](v0.1/THEOREM.md) of 0.011399947481.

The finite operator inequality acts on eighteen orbitals and extends by the identity on all exterior modes. Thus the estimate applies to arbitrary electron configurations outside the eighteen orbitals as well. For the [spherical transfer](sphere/README.md) it matters that the finite operators have a compact triple on both sides. This allows us to estimate the errors after lifting them to arbitrary particle number in units of the energy itself.

## Reproduce the finite checks

**One external file is required for a full replay.** Download [calm17h.npz from v0.1](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/download/v0.1/calm17h.npz). An existing copy with the same [SHA-256 digest](calm17h.npz.sha256) works unchanged. The verifier checks all 651,025,906 bytes before using the file. The adjusted witness is reconstructed locally from this file and the small updates in the repository.

Use x86-64 Linux, Bash, GNU core utilities, g++ with C++17 support, the GMP development libraries including gmpxx, and CPython 3.12. Choose a scratch filesystem with several GB available that permits loading a compiled shared library. From the repository root, with the downloaded witness and virtual environment outside the source tree, run

```bash
python3.12 -m venv ../mr-check-env
source ../mr-check-env/bin/activate
python -m pip install -r requirements.txt
bash verify.sh /path/to/calm17h.npz 3
```

Replace the example path with the location of the downloaded file. The last argument is the number of workers. Use one or two on machines with limited memory. The script prints a fresh working directory under `TMPDIR` (default `/tmp`) and leaves the logs and intermediate data there. No optimizer or second checkout is needed.

A complete run exits successfully after printing

```text
Verified H_N^2 >= D_{>=35} + 21973974496/1000000000000 H_N
```

and, after the spherical checks,

```text
v0.2 finite checks passed. See the two proof notes for the analytical implications.
```

Three partial checks are available without the external witness.

| Command | Scope |
| --- | --- |
| `bash verify.sh --integrity` | SHA-256 checks of the distributed source, data and documents |
| `bash verify.sh --angular 3` | Both angular tests, rational occupation estimates and the fixed-data comparison. Python standard library only |
| `bash verify.sh --small 3` | Reconstruct the spherical Hamiltonians through flux 17 and run a second spectral check through flux 12. Requires NumPy and python-flint |

Floating point proposes changes of basis. Integer and rational inequalities with explicit error allowances certify the signs. The programs check the finite steps of the proofs. To reproduce only the original v0.1 calculation, run `bash v0.1/verify.sh /path/to/calm17h.npz 3`. The analytical reductions are given in the notes and remain open to independent review.

## Reading and citing this version

- [Planar supplement](planar/README.md) · [TeX](planar/Moore-Read-Mixed-Occupations.tex) · [Verification records](planar/receipt/)
- [Spherical supplement](sphere/README.md) · [TeX](sphere/Moore-Read-Spherical-Gap.tex) · [Small-flux checks](sphere/small/)
- [Complete v0.1 distribution](v0.1/) · [Center trace](v0.1/CENTER.md) · [Exchange kernels](v0.1/PLAIN.md) · [Laboratory construction](v0.1/SHADOW.md)
- [Provenance and original checksums](PROVENANCE.md) · [Citation metadata](CITATION.cff) · [Distribution checksums](SHA256SUMS)

Alexander Seidel and Xiang Tang, *The fermionic Moore–Read spectral gap*, v0.2. Please identify the version used. The [v0.1 archive](https://doi.org/10.5281/zenodo.25609557) documents the earlier planar proof.

This joint work builds on our [Laughlin spectator formalism](https://github.com/aseidelusa/laughlin-spectator-formalism). The [bosonic Moore–Read problem](https://github.com/aseidelusa/bosonic-moore-read-gap) is treated separately. We used AI assistance in the research, implementation and preparation of these notes.

The software is licensed under [MIT](LICENSE-MIT). Original research documents and supporting data, including the witness, are licensed under [CC BY 4.0](LICENSE-CC-BY-4.0). See [LICENSE.md](LICENSE.md) for scope.
