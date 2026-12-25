# Provenance of the fermionic Moore–Read gap certificate

**Alexander Seidel and Xiang Tang**

These dates record the development and checking of the result. They make no claim about the date of public dissemination. The proof notes and verification package are joint work. We used AI assistance, including Codex and Claude, to investigate estimates, search for multipliers, implement and test verification programs, and prepare the exposition.

## From the search to a positive bound

On December 23, 2026, the available eighteen-orbital estimates still gave a negative coefficient after the exchange deduction. A calculation at sixteen orbitals suggested changing the optimization procedure. The next run started on the evening of December 23 and continued into December 24. With the direct objective, the eighteen-orbital calculation used intrinsic cutoffs 35, 37 and 39 for the four-, five- and six-body operators.

The December 24 research journal records the following milestones in Central Standard Time. The times refer to recorded calculations and checks, not to an external timestamping service.

| Time | Recorded result |
| --- | --- |
| 04:54 | A numerical fit reached approximately 0.017745345854. The rational target for verification was set to 17733/1000000. |
| 05:02 | The first complete positive check gave 0.009827405 after deductions. |
| 05:05 | A separate reconstruction with a different exchange estimate gave 0.009489730711. |
| 05:11 | An estimate using the signed orbital correction gave 0.011373323417. |
| 05:15 | The direct signed check gave 0.011084680054 with the geometric tail and 0.011399947481 with the refined tail. |

This edition supplies the last argument. The earlier calculations explain how the result was obtained. Reproducing the last argument requires neither their search programs nor their output files.

## What was prepared for this edition

The [proof notes](Fermionic-Moore-Read-gap.pdf) combine six technical notes from the December 24 archive. We edited them for a standalone presentation, added the joint byline, introduction and reproduction instructions, and linked the supporting arguments. The six Markdown files provide a browser-readable version of the mathematical sections.

The Python and C++ sources and three JSON inputs retain their original bytes. We placed the files in a single directory and adjusted relative paths in `joined4.sh` and `prove4.sh`. The new [verify.sh](verify.sh) checks the distribution, sets up a private working directory, runs the signed proof and checks the reported conclusion. [requirements.txt](requirements.txt) records the Python package versions used for the replay.

The [verification transcript](verification.txt) records a fresh run from a clean checkout of the verification files. The sector ranks can be compared using [signed.res](signed.res). The corresponding [signed.json](signed.json) records the first tail estimate and the hash of this particular run's sector file. [late.json](late.json) records the refinement. Timings and completion order vary from run to run, so the sector file's hash also varies. The exact coefficient and the rank associated with each sector are reproducible.

The checks certify the finite inequalities and the arithmetic of the estimates, subject to the analytical arguments and the correctness of the implementation. The existence of a transcript alone cannot establish these claims. We invite independent mathematical and computational verification.

## Changes since the release candidate

Version v0.1 expands the derivation of the full Gram matrix and the interchanged electron indices in Section 3. Section 4 distinguishes the permutation within a four-electron state from the shuffle with its spectators. These changes also appear in the Markdown notes. All programs, input data, verification records and the witness are byte-for-byte identical to those used for [v0.1-rc.1](https://github.com/aseidelusa/fermionic-moore-read-gap/commit/c62f9a514a2e486546a6af31b79279e4a6f3a4c0).

## Original SHA-256 checksums

The first digest identifies the original research archive, retained separately. The second identifies the external witness, first supplied with the [release candidate](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/tag/v0.1-rc.1) and distributed unchanged with [v0.1](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/tag/v0.1). Only the witness is needed in addition to the repository files.

```text
304a452d4af0096b330c5f663738657bd462309fb38f346efde7697793aea609  Fermionic_MR_Christmas_IV_2026-12-24.zip
7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca  calm17h.npz
```

The following are the checksums of the source materials before editing and rearrangement. The paths are relative to the original project directory. For this edition use [SHA256SUMS](SHA256SUMS) and [calm17h.npz.sha256](calm17h.npz.sha256).

```text
612f2e2ed7281ddc563ebca5135f2da24ac49bdd5a6e6bf2fb4dec194f696e6f  research/xmas4/CENTER.md
18da809915cb79d919cdee1f82e9cb5fc43a3b948bbf814b3f5a8136f3f93ef6  research/xmas4/PAIRWEIGHTS.md
472f1335b1950170aa1b966fdc7a91e2efd1aec439685ca02da6dd14ea06d6e6  research/xmas4/PLAIN.md
2b6bea5e0dd2582273707c639eb7a6e85828e8be63004539a2d745145f47dbcc  research/xmas4/SECTOR.md
b4adae20066cdac833ebd11afb75464f240092c50fdeb3cea9f88f31b1bb0b09  research/xmas4/SHADOW.md
bc725e70f096a1cfed78d1dc00569b065800540da9747fb336121a7093d9fa5a  research/xmas4/THEOREM.md
e3c94056c3edda2cea0f728a0ed58b35a990a0d2d43003943466f9f533bcbd5a  results/xmas3/pay/pay_37_50_fg.json
301c09e84e831d2b0be7ec4b26a2f550eefede6898539d5099b4686228a514ab  results/xmas3/pay/t53.json
5cd9dac27167afb45921f0c0d43871a028da0f33c362bf7f01e306b0af6cae2d  results/xmas4/ledger13.json
53712d6963182853eb2e7af8f0968c3a114c87c462002c80c20644de4b0b4542  scripts/xmas4/ideal4.py
57c15206340d9c98ee67f95785cce81ba085584c0e08574832da9b02b219b108  scripts/xmas4/joined4.py
d0f6e585f7a0347c30235de6d23b3be7c5f3da8611bf716b316518afbcbef5b6  scripts/xmas4/joined4.sh
cd70faeb3bb08d408ef9f73d3e56c79602d14a3312af48d22a625b6d80e983cf  scripts/xmas4/late4.py
01d8cf14eee50d80612a863ceb485c8f0f6fcd4438e33b13e34f507c668fb8fb  scripts/xmas4/matrixprice4.py
99c711711d74a141c747314767e63071069cf3181a65b2d484085758d60c7afc  scripts/xmas4/plain4.py
adb677727fccb74ea80f4936fec731b8b570792fba2384754f0ebc9d7c99b940  scripts/xmas4/prove4.sh
14f8c6ad3911a5479a3e779bd88b7f43853c9796f56b43eea13c10e427c096e3  scripts/xmas4/shadow4.cpp
d7562bbc37c58118e56ec556f5a2cbfaca97bf16eca52df3b09b591201adbd7a  scripts/xmas4/shadow4.py
142012f9329b1fc672f2e54f32171ce03ef3e6d7b08263d01d60de3be245c25d  scripts/xmas4/standalone4.py
```
