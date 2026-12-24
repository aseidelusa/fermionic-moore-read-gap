# The fermionic Moore–Read spectral gap

**Alexander Seidel and Xiang Tang**

[Read the December 24 proof notes (PDF)](Fermionic-Moore-Read-gap.pdf) · [LaTeX source](Fermionic-Moore-Read-gap.tex) · [Verifier](verify.sh) · [Verification output](verification.txt)

Theorem 1 of *A uniform gap for the planar fermionic Moore–Read Hamiltonian* gives a lower bound of **0.011399947481** on the positive spectrum, uniformly in particle number and angular momentum in the planar fermionic lowest Landau level.

For each unordered triple $I$, let $P_I$ be the orthogonal projector onto relative degree three, with the identity on the triple's center of mass. Set $H_N=\sum_{|I|=3} P_I$. We obtain

$$
H_N^2 \succeq D_{\ge 35} + \frac{11399947481}{10^{12}} H_N.
$$

The term $D_{\ge 35}$ retains ordered pairs of disjoint triple contacts at relative angular momentum at least 35 between their centers. It is a sum of squares. Thus every positive eigenvalue $E$ satisfies $E^2\ge 0.011399947481 E$. The zero-energy space may be degenerate. This result concerns the plane.

Why do eighteen orbitals suffice? After removing one triple we keep track of its center and of the electrons left behind, the spectators. A positive operator on eighteen laboratory orbitals acts by the identity on all exterior modes. Tracing out the collective center of mass then gives an inequality for arbitrary particle number. A separate estimate bounds the exchange terms at high relative angular momentum.

For the argument in the browser, start with [the theorem and its proof](THEOREM.md). The supporting notes cover the [center-of-mass trace](CENTER.md), [exchange kernels and occupation bounds](PLAIN.md), [finite matrices and their verification](SHADOW.md), [orbital transformations](SECTOR.md) and [refined pair tail](PAIRWEIGHTS.md).

## Reproduce the finite checks

**Obtain the witness separately.** Download [calm17h.npz](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/download/v0.1/calm17h.npz) under **Assets** in [v0.1](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/tag/v0.1). Save the file outside the checkout. It has 651,025,906 bytes. The source archives contain the verifier and the [witness checksum](calm17h.npz.sha256). A full verification also requires the NPZ file. The verifier checks its size and SHA-256 digest before reading it. The [release candidate](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/download/v0.1-rc.1/calm17h.npz) supplies a byte-identical copy.

We tested on x86-64 Linux with Bash, GNU core utilities, g++ with C++17 support, the GMP development libraries (including gmpxx), and CPython 3.12. Use a filesystem that permits loading a compiled shared library. From the repository root, with the virtual environment and witness outside that directory, run

```sh
python3.12 -m venv ../mr-check-env
source ../mr-check-env/bin/activate
python -m pip install -r requirements.txt
bash verify.sh /path/to/calm17h.npz 4
```

Replace the witness path with the actual location. The last argument specifies the number of workers. Reduce it if memory is limited. The script uses a fresh private directory under `TMPDIR` (default `/tmp`) and prints its location. It leaves the log, intermediate matrices and receipts there for inspection. To check only the files in the checkout, use `bash verify.sh --integrity`.

A successful full run exits with status zero and prints

```text
Verified H_N^2 >= D_{>=35} + 11399947481/1000000000000 H_N
```

The programs reconstruct the finite operators, check all 936 sectors (771 nonempty), and bound the omitted exchanges. Floating point proposes changes of basis. Integer and rational tests with explicit rounding allowances establish the sign. No optimization software is required. The analytical reductions are in the proof notes and remain open to independent review.

| Treatment of the pair tail | Total deduction from 0.017733 | Certified lower bound |
| --- | ---: | ---: |
| Geometric estimate from degree 63 | 0.006648319946 | 0.011084680054 |
| Three bands through 120 and geometric estimate from 121 | 0.006333052519 | 0.011399947481 |

Each row uses the same finite inequality. The second row replaces the first tail estimate. The small inputs are [ledger13.json](ledger13.json), [pay_37_50_fg.json](pay_37_50_fg.json) and [t53.json](t53.json).

## Provenance and citation

See [PROVENANCE.md](PROVENANCE.md) for the chronology and original file digests, [SHA256SUMS](SHA256SUMS) for the distributed files, and [CITATION.cff](CITATION.cff) for citation metadata.

This joint work builds on the [Seidel–Tang spectator formalism](https://github.com/aseidelusa/laughlin-spectator-formalism). The [bosonic Moore–Read result](https://github.com/aseidelusa/bosonic-moore-read-gap) is treated separately. We used AI assistance in the research, implementation and preparation of the proof notes. We welcome independent review.

> Alexander Seidel and Xiang Tang, *A uniform gap for the planar fermionic Moore–Read Hamiltonian*, proof notes, December 24, 2026, Theorem 1. Version v0.1.

## Licenses

The Python, C++ and shell programs are licensed under [MIT](LICENSE-MIT). The original research documents and supporting data, including the witness, are licensed under [CC BY 4.0](LICENSE-CC-BY-4.0). See the [licensing notice](LICENSE.md) for details.
