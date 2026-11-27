# Sharp polarization sensitivity of multimode photon bunching

[Research manuscript (PDF)](photon-bunching.pdf) · [中文研究稿](photon-bunching-zh.md) · [Verification notes](verification-notes.md)

This preprint studies independent photons with the same polarization spectrum in passive, polarization-independent linear optics. It compares the probability that all photons exit within a selected set of ports under different preparations of their polarization axes. The model assumes ideal input preparation and detection.

When the single-photon degree of polarization is $v_n$ and $nv_n$ converges to $c$, the largest probability ratio to a common-axis reference converges to $\sinh(c)/c$, with continuous value 1 at zero. The upper bound applies to any number of output ports. Two ports attain the limit. The manuscript also gives the sharp fixed-polarization exponential base at fixed output rank.

## Finite example

With 14 photons at $v=1/2$, the three preparations below use the same two monitored outputs. The 91 pairwise Hong–Ou–Mandel visibilities of the original and individually reversed preparations agree entry by entry.

| Preparation | Probability per ideal trial |
|---|---:|
| Original nominal axes | $4.6126210\times10^{-7}$ |
| All axes aligned | $2.6218331\times10^{-7}$ |
| Each nominal axis individually reversed | $1.3590892\times10^{-7}$ |

Original versus aligned gives a ratio of 1.759311. Original versus individually reversed gives 3.393906. The manuscript and [verification transcript](verification.txt) give the exact fractions.

## Reproduce the results

The checks were run with Python 3.12.14. The exact finite-probability program uses SymPy. The figure and its numerical cross-check also use NumPy, SciPy and Matplotlib. The package versions used are in [requirements.txt](requirements.txt).

```sh
python -m pip install -r requirements.txt
python verify.py
python check_rates.py
python figure.py
pdflatex -interaction=nonstopmode -halt-on-error photon-bunching.tex
pdflatex -interaction=nonstopmode -halt-on-error photon-bunching.tex
```

The included [figure](rates.pdf) allows the [LaTeX source](photon-bunching.tex) to compile with a standard TeX Live installation without regenerating the plot. The calculations generate theoretical probabilities. All input states and spatial columns are specified by the code.

| Research material | File |
|---|---|
| Exact finite-size calculations, all-visibility polynomial, pairwise test | [verify.py](verify.py) |
| Results of the exact calculations | [verification.txt](verification.txt) |
| Figure and numerical cross-check | [figure.py](figure.py), [check_rates.py](check_rates.py), [rate-check.txt](rate-check.txt) |
| Proof audit, model assumptions and literature boundaries | [verification-notes.md](verification-notes.md) |
| SHA-256 digests of the distributed files | [SHA256SUMS](SHA256SUMS) |

## Status

Research preprint, 28 November 2026. Generated with AI assistance and checked analytically and computationally. Independent expert review and priority assessment are pending.
