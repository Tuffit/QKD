# 024C C | Conditional composition

**VERIFIED.** Fix an ordered pair of classical hypotheses, a common clock and a joint strategy. Condition on shared data $z$ coupled with identical distribution, preserving the actual times at which information is delivered. Given $z$, the initial state for hypothesis $b$ has the form
$$
\bigotimes_{i=1}^N \rho_{i,b,z}\otimes \rho_{\rm lab,z}.
$$
Each factor is the corresponding honest physical preparation with vacuum outside its source. The private lab can be internally entangled. There is one physical symbol per dual-rail chain. For this pair define $\mathcal D(z)=\{i:\rho_{i,0,z}\ne\rho_{i,1,z}\}$ and $M=|\mathcal D(z)|$. A worst-case budget is an upper bound on this count. Neither the message length, number of differing logical input bits nor total terminal count is generally $M$.

Enumerate the differences. Hybrid $j$ has the first $j$ replacements from hypothesis one, the rest from zero. Intermediate strings are physical inputs to the same map and need not be valid codewords. Keep the same coupled public inputs and the same adaptive rule even on intermediate strings. For each adjacent pair the unchanged factors, all other protected devices, accessible outputs and memory are a common initial system. Their subsequent evolutions need not coincide. Their joint dynamics belong in the source-independent part of that step because the changed prefix interacts with them only through its own fixed bridge. In F and Q make a protected-only reorder for the changed prefix. Honest occupation inputs are unaffected as density matrices by the resulting signs.

The [single-chain theorem](experiment_024c_physical_certificate.md) therefore bounds the complete joint output difference of that step by $4E_i^2$. No measurement or discard of the other terminals is required. Trace distance and triangle inequality give
$$
D_{\rm active}(t)\le\min(1,4\sum_{i\in\mathcal D}E_i(t)^2).
$$
For identical profiles this reduces to $\min(1,4ME_L^2)$. Convexity applied to the coupled distribution, or a direct sum if the data are visible, permits averaging or a uniform maximum. A remaining difference in transcript distributions requires its own bound. Postselection on a strategy-dependent event is not the same operation as conditioning on common data. The estimate is uniform in the chosen strategy, so the supremum and operational limits preserve it.

In the archived ideal masked construction, fix the retained set after audit and the common disclosures. Three retained registers times diameter 257 or 516 give budgets 771 and 1,548. The latter counts 1,548 differences among 1,551 retained symbols. This use assumes authenticated labels, retired audited registers and zero transport before the protected start. It is a conditional receiver-privacy calculation. It makes no statement about the soundness of an arbitrary deposit.

## Checks and boundaries

The [circuit table](experiment_024c_circuits.csv) includes equal lengths $(2,2)$ and distinct lengths $(2,3)$, with one and two changes, shared two-dimensional memory, two outcome-dependent instruments and four retained histories. There is no product restriction on the controls. The simulator computes the sum of the trace norms of the subnormalized lab differences, divided by two. Shared randomness can correlate the symbols if a valid common conditioning restores the stated product structure. Merely equal site marginals fail to establish this. The [negative controls](experiment_024c_counterexamples.md) also show why the independence of protected interiors cannot be removed on the basis of a single-device result.
