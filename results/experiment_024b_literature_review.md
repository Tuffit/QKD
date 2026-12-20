# Experiment 024B | Prior work and priority

## Transport and locality

[Christandl, Datta, Ekert and Landahl](https://arxiv.org/abs/quant-ph/0309131) establish engineered perfect transfer on fixed networks. The spin-rotation construction supplies the product profile and its single-excitation mirror. The full two-rail bond norm and dimensionless clock in 024B come from diagonalizing the actual exchange, with both rails present.

[Burgarth and Bose](https://arxiv.org/abs/quant-ph/0406112) combine dual rails and receiver-end measurements for conclusive communication. The receiver obtains an occupation success flag. That setting motivates separating passive arrival, an explicit boundary strategy, and a supremum over strategies.

[Hamza, Sims and Stolz](https://arxiv.org/pdf/1108.3811), particularly section 3, reduce XY dynamics to one-body evolution and analyze how Jordan–Wigner strings affect locality. Their work concerns disordered systems. Reversing spatial order on a protected path here places the bare endpoint at the beginning of the string convention. Independent rail transformations avoid cross-rail CAR requirements. [Szalay et al.](https://arxiv.org/abs/2006.03087) explain the dependence of embeddings, subsystem reductions and parity restrictions on fermionic conventions. This is precisely why an exact qubit matrix representation and the physically local spin Hamiltonian must be checked separately.

[Lieb and Robinson](https://www-thphys.physics.ox.ac.uk/talks/CMTjournalclub/sources/LR.pdf) give the historical framework for finite-speed propagation estimates. [Nachtergaele, Sims and Young on fermionic locality](https://arxiv.org/abs/1705.08553) develop corresponding CAR techniques. Their [quasi-locality analysis](https://arxiv.org/abs/1810.02428) provides general comparisons between dynamics. We use a particular exact protected endpoint coefficient before taking norms.

## Superselection and interactive discrimination

[Vidal et al.](https://arxiv.org/abs/2102.09074) treat fermionic operations, their dilations and operator-sum forms. The even lab in F includes a private fermionic system. Requiring the observed terminal occupation itself to preserve parity would exclude physical exchanges with that system.

[Kitaev, Mayers and Preskill](https://arxiv.org/abs/quant-ph/0310088) analyze the simulation of operations subject to superselection constraints using reference systems and invariant encodings. This is a close conceptual precedent for the even lift. Our proof uses one private parity bit, the invariant initial density and an invariant final decision. The additional problem of moving strings between protected and terminal rail factors is handled by a separate history-sign calculation. Neither equivalence follows just by matching one-body transition probabilities.

[Gutoski](https://arxiv.org/abs/1008.4636) develops an interactive analogue of trace or diamond distance and semidefinite formulations for strategy discrimination. The archived one-slot tester is a small example. Its fixed schedule is essential to interpreting the dual cap.

## Fixed-source perturbation bounds

The targeted search covered projected perturbation series, ancilla-return blocks, partial trace of a unitary dilation, second-order reduced-channel estimates, repeated interactions, spin-chain locality and superselection simulations. Two primary sources together come particularly close to the lemma.

* [Attal and Joye](https://arxiv.org/pdf/math-ph/0501012), Lemma 3.3 and equation (3.22), treat a projection commuting with the free generator and a perturbation off-diagonal between the projection and its complement. Their compressed propagator has no linear correction. The 024B lemma requires only the vanishing initial diagonal block, permits a nonzero complementary block, and bounds a time-dependent return error by half the squared integral of the input column norm.
* [Rall](https://arxiv.org/pdf/2103.09717), Lemma 17 and its proof, converts a spectral error on the ancilla-return block approximating a unitary into diamond-norm control after discarding the ancilla. The return error and complementary weight are separated there. With target identity and return error $F^2/2$, the factor four in that conversion gives $2F^2$ in trace norm, or $F^2$ in trace distance. This supplies a close ancestor of the second half of Theorem 1.

[Yang and Liu](https://arxiv.org/abs/0807.4058) use order parity in time-ordered perturbation expansions for decoupling. [Cattaneo et al.](https://arxiv.org/abs/2010.13910) analyze collision-model channel approximations and error control for multipartite open systems. The present proof works at a finite deadline with adversarial exterior dynamics and one inaccessible input. There is no assumption of bath resetting or a Markov limit. For validated matrix exponentials, [Goldsztejn](https://arxiv.org/abs/0908.3954) addresses interval dependency. This experiment relies specifically on the [024 unitary Taylor and integer dual error analysis](experiment_024_numerical_certification.md).

## What can be claimed

The central mathematical steps have clear antecedents. The projection argument is a short consequence of Duhamel comparison, and a norm conversion of the needed strength is already available. I found no exact statement in this focused search combining the input-column integral for general noncommuting controls, the reverse protected ordering, the explicit dual-rail constant and the three-model decision equivalence. This is not a comprehensive priority search.

The results established **within this repository's model** are the spin certificate, the conditional transfer of the archived brackets and a separate equivalence proof for the ideal receiver games. They are applications and combinations of known mathematical tools. Priority for the exact abstract statement or the rail-history simulation remains unresolved. No claim of mathematical novelty or external peer review is made.
