# Provenance of the fermionic Moore–Read gap certificates

**Alexander Seidel and Xiang Tang** · v0.2

The proof notes and verification materials are joint work. We used AI assistance, including Codex and Claude, to develop and test arguments, search for certificates, implement the calculations, and prepare the exposition. We welcome independent verification. The dates below document the research and the preparation of the materials. For public release dates, see the corresponding repository and archival records.

## The original planar proof

The [v0.1 archive](https://doi.org/10.5281/zenodo.25609557) records a planar lower bound of 0.011399947481. The [original provenance record](v0.1/PROVENANCE.md) gives the chronology of December 23–24, 2026, the original research archive digest, and the digests of the individual source files. We preserve the complete public [v0.1 tree](https://github.com/aseidelusa/fermionic-moore-read-gap/tree/1597d8904d885ff76e96845a66b30ecb543524ed) in [v0.1/](v0.1/), including the earlier proof, verifier, and [manifest](v0.1/SHA256SUMS).

The original witness remains available as a [v0.1 release asset](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/download/v0.1/calm17h.npz). It has 651,025,906 bytes. Its SHA-256 is

```text
7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca  calm17h.npz
```

## Mixed occupations and the sphere

The new December 24 notes use the same three local cores, the same eighteen laboratory orbitals and the same normalization as v0.1. The [planar certificate](planar/) includes off-diagonal occupation matrix elements, changes to the Ward multipliers, a new angular comparison through degree 76 and an exact final optimization for the fixed residual. The result is a planar lower bound of 0.021973974496. The [sphere argument](sphere/) transports the finite operator estimates and controls the exchange tails uniformly in particle number. Its asymptotic coefficient is the same. The all-flux bound is weaker.

These are the SHA-256 digests of the original research supplements before editing and rearrangement.

```text
0074c2ca757d45df4e005ef90d343e487ced0178750d5ed59eec3d14cb071f17  Moore-Read-Mixed-Occupations-Checks.zip
86b175910d9b0d26a3e3d9f8f6a3b788d518261a540ac0ae752fcd494a2d34ab  Moore-Read-Spherical-Gap-Checks.zip
```

The second archive contained a byte-identical copy of the full first archive's extracted directory. We distribute one copy of the planar files. The primary data for the mixed-occupation test have the following digests.

```text
3bdba9245c7c87b7c09145b2f37e9f2e7f7aa9f716b6da8d81346680b5f199af  planar/ledger13.json
cee1e446bee368f9432b0f3cf18f30377cd1349eb6cb263b8560af821b3c745b  planar/witness.json
df887cc4f1a5547a8d3b40b0d1c861304143c1e159b1dd074cd17fd1960cf675  planar/ward.json
836e112186e9375a6d3e9c5d4b676385481a3c5689af394609dad8363fcca5c3  planar/updates.npz
b9cc39f7732e542bd9a521a8b2c0a4b8bd8a376f2c370d78452bc67fa74289fc  planar/optimal-m3.json
```

## Preparing this distribution

The original supplements referred to [v0.1-rc.1](https://github.com/aseidelusa/fermionic-moore-read-gap/tree/c62f9a514a2e486546a6af31b79279e4a6f3a4c0). Its executable sources, proof data, dependency list and verification records are byte-identical to those of v0.1. The latter includes additional explanations of two fermionic permutations and of the crossed orbital indices. The new [rebuild script](planar/rebuild.sh) pins the v0.1 manifest, whose SHA-256 is `90be55f7bb979ae15702a798bab1eb570ac3b1bbb42903e14595df6765151abe`.

We combined the entry points in the root [verify.sh](verify.sh), changed the spherical arithmetic script's path to the accompanying planar data and regenerated the distribution manifest. We normalized trailing whitespace in two Python files without changing their instructions. We added the joint byline to the two supplements, clarified their dependencies, compiled both PDFs, and compared the planar theorem directly to the public v0.1 bound. The development notes also discussed an intermediate diagonal calculation. It is unnecessary for the proof and is distinct from the fixed-data comparison on pages 7 and 10 of the new planar note.

## What the records establish

The full replay reconstructs the modified arrays from the original witness. The SHA-256 of the ordered stream of Ward arrays is `0473e5f11a179dff5414f1d3d618fa9ce3fa7f38aa622230bda8538d6d344037`. The array digest is independent of how the NPZ container is packaged. The [signed receipt](planar/receipt/signed.res) contains sector ranks, integer margin bit lengths and timings for one run. Parallel order and timings vary. Its [header record](planar/receipt/head.json) binds the receipt to that run.

The [planar records](planar/receipt/) and [spherical records](sphere/receipt/) preserve the original check outputs. The [small-flux tests](sphere/small/) reconstruct all central blocks from the Hamiltonian. The top-level verifier regenerates the numerical checks in a fresh working directory. The finite calculations depend on the analytical reductions stated in the proof notes. The additional Slater checks sample the larger matrices, whereas the primary integer congruences check all 771 nonempty sectors.

See [SHA256SUMS](SHA256SUMS) for the files distributed in this version and [LICENSE.md](LICENSE.md) for the licensing terms.
