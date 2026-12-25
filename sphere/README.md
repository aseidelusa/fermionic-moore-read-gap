# A uniform Moore–Read gap on the sphere

**Alexander Seidel and Xiang Tang** · [Proof (PDF)](Moore-Read-Spherical-Gap.pdf) · [LaTeX source](Moore-Read-Spherical-Gap.tex) · [Planar input](../planar/) · [Repository overview](../README.md)

At flux $L$ each electron has spin $L/2$. The projector on each unordered triple selects its maximal allowed spin $(3L-6)/2$. The positive spectrum of their sum has a lower bound independent of both $L$ and $N$. If we minimize the gap over $3\le N\le L+1$ at each flux, the resulting sequence has lower limit at least **0.021973974496** as $L$ increases.

## What has to be transferred

Knowing the numerical value of a planar gap is insufficient. Pages 2–8 use the structure of the positive operator on eighteen orbitals, its center traces and the support of the local terms on the trimer span. A diagonal change of basis carries this span to its spherical counterpart. After lifting an error to many electrons, a marked triple remains on both sides of the quadratic form. The spectator estimates then bound the error relative to the energy uniformly in particle number.

Pages 9–10 control exchange at unbounded relative angular momentum. Pages 11–14 transfer the angular inequalities and occupation estimates. Together they give

$$
H_{N,L}^2 \succeq D_{\ge35}^{L}+
\left(0.021973974496-\frac{10^{19}}{L}\right)H_{N,L}.
$$

In particular **$1/50$ holds for $L\ge10^{22}$**. At $2\le L\le17$ the exact computations give a gap strictly above $1/3$. For $18\le L<10^{22}$, page 15 supplies a much smaller positive bound by an integer denominator estimate. We leave the specific constant $1/50$ open in this intermediate range.

## Verification

From the repository root run `bash verify.sh /path/to/calm17h.npz 3` as described in the [main instructions](../README.md#reproduce-the-finite-checks). The complete run first verifies the planar certificate. It then invokes the following checks.

- [inputs.py](inputs.py) checks the norms of the three regenerated cores, the Ward multiplier estimate, occupation coefficients, packet sizes, restricted angular minors and weighted sixth moments. It checks the hashes before loading the freshly generated core data. Use only trusted data from the current replay.
- [small/](small/) contains the integer congruence checks through flux 17 and the characteristic-polynomial check through flux 12. The verifier compares the freshly generated logs to the distributed ones.
- [arithmetic.py](arithmetic.py) checks exact numerical allowances in the transfer and the coverage of the distributed low-flux logs. It assumes the coefficient bounds checked by `inputs.py`. The operator comparisons are proved analytically in the note.

Two commands can be run from the repository root without the large witness.

```bash
python -B sphere/arithmetic.py
bash verify.sh --small 3
```

The first uses the Python standard library. The second needs NumPy and python-flint. These commands do not verify the laboratory certificate. See the [input bounds](receipt/inputs.log), [arithmetic output](receipt/arithmetic.log) and [small-flux explanation](small/README.md).

To rebuild the note, run pdfLaTeX twice on `Moore-Read-Spherical-Gap.tex` in this directory, using a standard TeX Live installation.
