# Can the measured electron–photon pairs be swapped into an entangled pair of free electrons?

**Not using two independent copies of the released central state and measurements on the two photons alone.** This is a statement about the published reconstructed two-qubit matrix, not a refutation of the electron–photon entanglement result or a limit on improved sources. The source matrix itself is entangled.

[Henke et al., Nature Physics (2026)](https://doi.org/10.1038/s41567-026-03508-9) measured entanglement between a free electron's path and a photon's polarization. Their Fig. 5 and Supplementary Section 5 illustrate an approach to entangling two electrons using photon interference. That calculation starts from a model with a perfectly coherent incoming electron and equal path populations. We instead use their **measured posterior mean** from Fig. 4, released in [the authors' dataset](https://doi.org/10.5281/zenodo.22145272), and test every photon-only heralding outcome in the two-qubit model.

| Check on the released central state | Value |
| --- | ---: |
| Lowest eigenvalue of its partial transpose | −0.0579901 |
| Lowest partial-transpose eigenvalue after the proposed ideal photonic singlet projection | +0.0228121 |
| Squared contraction sum after local filtering | 0.782911251 |
| Boundary above which an ideal joint photon outcome can swap entanglement for two identical copies | 1 |

The positive singlet value alone would only rule out one analyzer setting. The contraction sum rules out all joint photon outcomes for these two copies, even an ideal analyzer. Changing a detector or rotating a polarization basis alone cannot make this specific input state sufficient.

## Calculation

1. In electron-path then photon-polarization order, take the 4-by-4 matrix in `Data/Figure4a_rho_avg.mat`. Enforce Hermiticity by averaging with its adjoint to remove the binary roundoff, and divide by the resulting trace. The result is positive definite.
2. An invertible local filter on each side brings a full-rank two-qubit matrix to a state with both marginals maximally mixed. Local rotations then make its Pauli correlations diagonal. This is the two-qubit filtering normal form of [Verstraete, Dehaene and De Moor](https://doi.org/10.1103/PhysRevA.64.010101). The absolute diagonal correlations are approximately 0.758521262, 0.408056939 and 0.202598820. The normal-form state is also the normalized Choi matrix of a unital Pauli channel; the transpose convention can flip the sign of its Y correlation but does not change the absolute contractions.
3. Contracting two copies of a Choi matrix with a positive joint photon effect gives the product channel applied to the transpose of that effect, up to a positive normalization. The invertible photon filters send positive effects to positive effects by congruence; the electron filters preserve separability in both directions. Hence unrestricted effects on the original photon qubits are covered by testing the product of two identical unital channels. For this product, the [Filippov–Frizen–Kolobova criterion](https://arxiv.org/abs/1708.08208) (Proposition 1) is precisely that the squared contractions sum to at most 1 for an entanglement-annihilating map. The rounded sum is 0.782911251; the rational check brackets it between 0.782911250 and 0.782911253.
4. The exact check isolates the four eigenvalues of `R G R.T G`, with `R[i,j] = Tr(rho (sigma_i ⊗ sigma_j))` and `G = diag(1,-1,-1,-1)`. Positive definiteness of `R G R.T - 0.45 G` identifies the sole timelike value above 0.45; dividing the sum of the other three by that value gives the squared contraction sum. An independent numerical check instead whitens the marginals iteratively, computes a 3-by-3 SVD, and contracts the original matrix with all four Bell projectors.

## Reproduce

With Python, NumPy, SciPy, SymPy and curl installed, run:

```sh
python fetch_matrix.py
python exact_check.py
python numerical_check.py
```

The fetch uses a byte range of the authors' ZIP and checks the source member's CRC and SHA-256. If the server does not honor a byte range, download the ZIP directly from the DOI above and extract only `Data/Figure4a_rho_avg.mat` into this directory. No experimental data are redistributed here.

**Scope:** Two identical independent copies of the published central reconstruction, encoded in the reported path and polarization qubits. We have not propagated the tomography posterior or calibration uncertainty, tested access to other optical degrees of freedom, modelled correlations between emissions, or evaluated multiple-copy distillation. The result does not say that stronger states cannot work. In particular, it does not contradict the authors' different, fully coherent source model. This is a computational reanalysis, not a new experiment, and has not been externally peer reviewed. Analysis and code were developed with AI assistance; the original experiment, reconstruction and data are the authors' work.
