# 024C B | Physical reduction and continuous controls

**VERIFIED** for the stated finite strategies and **CONDITIONALLY VERIFIED** for continuous controls admitting a common well-defined local picture and the stipulated closure. No equality of the three decision games is needed.

## Device

Cells $1,\ldots,L$ each have two independent rails. Put $d=L-1$, $n=|1\rangle\langle1|$, $s^-=|0\rangle\langle1|$, $Z=I-2n$. For S the link on each rail is $J_j(s_j^+s_{j+1}^-+s_j^-s_{j+1}^+)$ with $J_j=\omega\sqrt{j(L-j)}$. Its two-dimensional exchange block is $J_j X$ and the two remaining entries vanish. For F the same local spectrum follows by diagonalizing the bonding and antibonding modes. The two rail terms commute and their extreme eigenvalues can be attained together. Thus the complete link norm is $2|J_j|$, including injected particles. Its maximum is $2|\omega|\sqrt{\lfloor L^2/4\rfloor}$. At even $L$ and $\hbar=g_{\max}=1$ use $\omega=1/L$.

Bob controls the terminal pair, other exposed pairs and private memory, including nonlinear joint gates, injection, removal, feedback, stored measurement results and arbitrary finite ancillas. All source and interior controls, extra links and accelerated protected clocks are excluded. The two source states are $|10\rangle,|01\rangle$ and the honest device begins otherwise empty. Common external inputs and conditioning are required as in [C](experiment_024c_multichain_composition.md).

## Spatial support and signs

Cut the last link on both rails. Let $V$ be the isolated protected propagator. Since $V$ acts only on protected factors, the picture change $V^\dagger$ preserves terminal observables and leaves all ordinary lab drives unchanged. The generator of $V$ cancels. The one-body cut matrix $h$ has off-diagonal $J_j$ for $1\le j<d$, calculated with the **original** length.

For S work separately on each rail and put $a_j=(\prod_{\ell>j}^d Z_\ell)s_j^-$. The endpoint $a_d$ is bare. On the same rail the string crosses the other lowering operator once, giving the canonical anticommutation signs. On different rails operators commute. The two neighboring strings cancel except for $Z_{j+1}s_{j+1}^-=s_{j+1}^-$. Thus each protected generator is $a^\dagger h a$. The commutator $[a_i^\dagger a_j,a_k]=-\delta_{ik}a_j$ fixes the sign in
$$
V^\dagger s^-_{d,r}V=\sum_{k=1}^d [e^{-ihs/\hbar}]_{dk}a_{k,r}.
$$
Write $f(s)$ for coefficient $k=1$. All $k>1$ factors omit both source qubits. With $b_r=s^-_{L,r}$, the source part of the transformed bridge is
$$
W=J_d\sum_r\left(f\, b_r^\dagger S_r s_{1,r}^-+
\overline f\,s_{1,r}^+ S_r b_r\right),\qquad S_r=\prod_{\ell=2}^d Z_{\ell,r}.
$$
The strings are exterior unitaries. The entire remainder, including controls and all other devices, has the exact form $I_A\otimes H_R(s)$.

For Q choose the changed protected chain first, its two source factors first within the chain, then the remaining protected cells, then all terminals. In a forward Jordan–Wigner order $c_i=(\prod_{j<i} Z_j)s_i^-$. For $i<j$, the product $c_i^\dagger c_j$ leaves exactly the strictly intervening factors since $s_i^+Z_i=s_i^+$. The protected quadratic evolution sends the cut endpoint annihilator to the corresponding linear combination of CAR annihilators. The terminal CAR factor commutes with this even protected evolution. Each nonsource bilinear has its source strings twice, which cancel. Source bilinears flip one source occupation with unit-modulus signs. A graded permutation within the protected factors is allowed for each hybrid, since it commutes with the terminal tensor algebra. Q permits ordinary qubit operations on the terminal factors.

F uses these same matrices with physically even operations on the entire enlarged lab. Even operators on the outside have identity on the protected factors in this order. A lab dilation may exchange parity with private modes. A definite-parity Kraus component can be paired with an environment label of the same parity and extended separately in each total parity sector. No such restriction is used on S or Q.

## Factor check

Let $R$ propagate the source-free part, $G=(I\otimes R)^* W (I\otimes R)/\hbar$ and $B_b$ insert the fixed occupation. Removal from the occupied rail ends in $|00\rangle$ and filling the vacant rail ends in $|11\rangle$. The two rows are orthogonal and neither is the input row. The remaining factors have operator norm at most one, even on superpositions of exterior occupations. Hence
$$
B_b^*GB_b=0,\qquad \|GB_b\|^2\le 2|J_df(s)/\hbar|^2 .
$$
Define $E_L(t)=|J_d|\int_0^t |f(s)|ds/\hbar$. By [A](experiment_024c_fixed_source_lemma.md) each distance to the common reference is at most $2E_L^2$. First trace only the source. Then restore $R$ on the entire complement before reducing to the lab. The earlier protected frame has no effect on the lab. Triangle inequality proves $\min(1,4E_L^2)$ for the pair. The proof does not evolve the receiver within a one-particle subspace.

## Schedules and limits

Every finite instrument has an isometric dilation by stacking its Kraus maps. Include a duplicate outcome register for classicalization and take subsequent operations controlled on the retained outcome. Pad inactive branches with identity. Keep all branches. A dilated pulse in the full and reference evolutions cancels at its jump in the residual picture. This covers arbitrary finite times, including insertion at zero. A pulse cannot change the bridge independently of ordinary lab conjugation.

For a finite-dimensional time-dependent lab generator in $L^1$, the reference and residual propagators are absolutely continuous between pulses, so A applies directly. To compare continuous and finite-schedule games, approximate the generator by piecewise constants in $L^1$. Duhamel bounds endpoint error by the integrated generator error in angular units. On a constant piece of duration $h$ with drift $P$ and control $C$, splitting into $n$ repeated drift and pulse pairs costs at most $h^2\|[C,P]\|/(2n)$ in operator norm. This follows by integrating the conjugation change of $P$ under $C$, then summing unitary product errors. For a more general measurable lab propagator in a local picture, approximate its conjugation of the fixed links by simple interval controls in integrated norm. In finite dimension the unitary group is compact, so one can choose approximants with actual unitary values and correct the final lab frame by a pulse. This requires the dressed links to come from the **same lab conjugation**. Uniform bounds survive limits of decision probabilities even as memory sizes grow. No uniform convergence rate over unlimited control strengths is implied. Arbitrary new time-dependent bridges or unspecified infinite-system dynamics are not covered.

[Operator checks](experiment_024c_operators.csv) enumerate occupation transitions, obtain the reference by normalized partial trace and reconstruct the source perturbation separately. They include complex phase, support, edge norms and the compressed column at three times for each model S and Q at lengths two to four. [Continuous-drive checks](experiment_024c_continuity.csv) compare a constant noncommuting drive with four pulse resolutions. These are diagnostics of the proof steps.
