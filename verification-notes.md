# Verification notes

28 November 2026. These are checks performed during preparation of the manuscript. The analytic statements concern an ideal lossless interferometer, independent inputs, identical single-photon polarization spectra and polarization-insensitive detection.

## Analytic checks

1. **Probability normalization.** Projecting the normalized input from distinct spatial modes gives the vector $\sqrt{n!}P_{\rm sym}\bigotimes_i(w_i\otimes\phi_i)$ for pure tags. Multilinearity in the input density operators yields the mixed-state projector formula. The dimension factor in the Haar integral cancels after weighting by the unpolarized reference.
2. **Uniform upper bound.** Under the unpolarized measure a common internal rotation preserves the law. Every single rotated dot product is uniform on $[-1,1]$. Hölder bounds the product moment with no independence assumption on these dot products. Jensen bounds it from below, including the logarithmically integrable endpoint at $v=1$. Single-port aligned tags attain the upper product moment.
3. **Two-port construction.** Each pair of opposite spatial qubit projectors sums to the identity, giving two orthonormal rows with the stated scaling. Under the reweighted measure the reduced spatial Bloch vector has weight proportional to $\prod_j(1-p_j^2)^{m_j}$. The Haar mass of a projective ball of radius $O(n^{-1/2})$ about a maximally entangled test vector is of order $n^{-3}$. Together these imply concentration with $m_*\gg\log n$. The residual internal rotation is Haar for every spatial marginal of full rank. In the critical construction its $zz$ entry survives the directional average and the common-axis average vanishes. The extra column at odd photon number changes the weight by a bounded factor and the average by $O(1/n)$.
4. **Diverging scaled polarization.** With positive fractions of polarizations on all three axes, the atypical-marginal tail is exponentially small in $n$ for fixed angular tolerance. It dominates the multiplicative integrand bound $e^{nv}$ when $v\to0$. A ball of rotations about the identity has positive Haar measure independent of $n$. Taking the angular tolerance to zero after the large-$n$ limit gives the matching lower rate.
5. **Fixed spectrum.** For matrices $F,B$ with Frobenius norms one, Haar integration gives $\mathbb E\|FUB\|_F^2=1/2$ in internal dimension two. This supplies the factor two in the reference bound. Ordering the two eigenvalues reduces the remaining integral to the scalar optimization in the manuscript. In the matching example, first adding a positive constant inside the logarithm justifies the weak-limit argument even at a rank-one endpoint. The pure-reference threshold concerns a different denominator.
6. **Absolute rates.** The physical columns obey $\sum_iw_iw_i^*\preceq I$. On the even tight frames, the maximally entangled test vector gives lower bounds with per-column factors $(1+v)/(2n)$ for the original preparation and $(1-v)/(2n)$ for the aligned preparation. The probabilities remain exponentially small in the weak-polarization regime.

## Exact checks

- Six labelled photons were checked by an explicit sum over all 720 permutations using cycle traces.
- The degree-14 polynomial for the 14-photon frame was checked by exact coefficient extraction at all integers from 0 to 14. The points outside the physical interval are algebraic interpolation points. A second algorithm using subset inclusion–exclusion and characteristic polynomials checks the same identity at all 15 physical points $k/14$. Each set suffices because the degree is at most 14.
- The original, aligned and individually reversed probabilities at $v=1/2$ use physical tight-frame normalization. Coefficient extraction and inclusion–exclusion give the same finite values. The 91 pairwise visibilities of the original and reversed inputs are matched individually by direct density-matrix multiplication.
- The pure six- and twelve-photon ratios agree with the values published in the unrefereed fixed-rank preprint cited below. The fixed-polarization plot is checked separately by integrating the objective and its derivative at four interior parameter values and evaluating both endpoints.

[Exact output](verification.txt) · [Rate cross-check output](rate-check.txt)

## Literature and scope

Mixed-input multiphoton probabilities are established in the theory of partial indistinguishability. Pure-state bunching anomalies and three-photon effects beyond pairwise overlaps have published precedents. The prior fixed-rank preprint also treats the pure-tag exponential endpoint. The present claims concern the equal-spectrum mixed-state comparison, its sharp weak-polarization limits and the explicit finite calculations. The proofs describe an optimized event in an ideal apparatus. Predicting typical-device behavior and sample-efficient diagnostics requires additional analysis.

- [Shchesnovich, Physical Review A (2015)](https://doi.org/10.1103/PhysRevA.91.013844)
- [Menssen and colleagues, Physical Review Letters (2017)](https://doi.org/10.1103/PhysRevLett.118.153603)
- [Seron, Novo and Cerf, Nature Photonics (2023)](https://doi.org/10.1038/s41566-023-01213-0)
- [Pioge and colleagues, near-identical pure inputs (2023)](https://arxiv.org/abs/2308.12226)
- [Pioge, Novo and Cerf, a unified framework (2026)](https://arxiv.org/abs/2607.19499)
- [Fixed-rank exponential rates, unrefereed preprint (2026)](https://doi.org/10.5281/zenodo.24550760)
- [Yuan and Parrilo, products of linear forms](https://doi.org/10.1007/s10107-021-01616-3)
