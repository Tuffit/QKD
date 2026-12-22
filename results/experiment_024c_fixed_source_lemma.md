# 024C A | Fixed-source lemma

**VERIFIED** for the tensor embedding in 024B. **REFUTED** for a bare isometry if the comparison state is the original exterior input and the isometry may change it. This distinction matters when stating the result in a paper.

## Precise statement

Let $A$ and $R$ be finite-dimensional spaces. A fixed unit vector $a$ defines $Bv=a\otimes v$, so $B^*B=I_R$. The input is $B\rho B^*$ for an arbitrary density matrix on $R$. Include all spectator systems in $R$. In a common reference picture let $i\dot U=G U$, $U(0)=I$, with measurable Hermitian $G$ of integrable operator norm on the time interval. Set $g(s)=\|G(s)B\|$ and $F(t)=\int_0^t g(s)ds$. Suppose $B^*G(s)B=0$ almost everywhere. Compare $\operatorname{Tr}_A(UB\rho B^*U^*)$ with $\rho$ after the same exterior channel on both. Their trace distance is at most $\min(1,F^2)$. A sufficient reference is $I_A\otimes R(t)$ followed by an arbitrary common reduction. A hidden-only change of basis at readout is immaterial.

## Derivation, with each norm accounted for

1. Integrability gives the finite-dimensional integral equation and its unique absolutely continuous solution. Iteration is dominated by the exponential series in $\int\|G\|$. The product rule and Hermiticity give $(U^*U)'=0$ almost everywhere, hence unitarity. Define $U(t,s)=U(t)U(s)^*$. The derivative in the lower time is $+iU(t,s)G(s)$.
2. Integrating this identity from $0$ to $t$ with $B$ fixed gives
   $$(U(t)-I)B=-i\int_0^t U(t,s)G(s)B\,ds.$$
   Norm subadditivity of the integral and unitary invariance bound the displacement by $F(t)$. The lower-time derivative matters because $G$ acts on the original column here.
3. Let $K=B^*U B$. It is a contraction as a compression of a unitary by an isometry. Its derivative satisfies $i\dot K=B^*G(U-I)B$ by centering. Taking adjoints and using Hermiticity gives $\|B^*G\|=\|GB\|$. Thus $\|\dot K(s)\|\le g(s)F(s)$ and
   $$\|K(t)-I\|\le\int_0^t g(s)F(s)\,ds=F(t)^2/2.$$
   Here $K(0)=I$ and the ordinary absolutely continuous chain rule was used. No commutation between times was assumed.
4. Complete $a$ to an orthonormal basis $(a,a_1,\ldots)$ of $A$. The other output blocks are $L_j=(\langle a_j|\otimes I)UB$. The partial trace sums diagonal blocks, giving $K\rho K^*+Q$, with $Q=\sum_j L_j\rho L_j^*\succeq0$. This step uses the tensor embedding. An arbitrary encoder can entangle the retained system with the discarded one even at time zero.
5. Since $K^*K+\sum L_j^*L_j=I$ by unitarity and completeness, $\operatorname{Tr}Q=1-\operatorname{Tr}(K\rho K^*)$. Put $H=K\rho K^*-\rho=(K-I)\rho K^*+\rho(K^*-I)$. The ideal property $\|XYZ\|_1\le\|X\|\|Y\|_1\|Z\|$ gives $\|H\|_1\le(1+\|K\|)\|K-I\|\le F^2$. Also $\|Q\|_1=\operatorname{Tr}Q=-\operatorname{Tr}H\le\|H\|_1$.
6. Hence $\tfrac12\|H+Q\|_1\le F^2$. The physical bound one comes from comparing normalized states. A common quantum channel contracts trace distance by the effect characterization and the positive unital adjoint. This covers reference restoration, final measurement and discarding any records.
7. For two embeddings and a common exterior state and reference, triangle inequality gives $D\le\min(1,F_0^2+F_1^2)$. A bound between different reference outputs would require their own distance as an extra term. Mixed $\rho$ was used directly. Tensoring with an untouched spectator preserves every operator norm and the centering condition. A mixed source diagonal in a common ensemble can be treated by convexity only if every component meets the hypotheses with its own valid bound.

## Separate check

For a purification, the loss of any effect $I_A\otimes C$ with $0\le C\le I$ is at most the difference of its expectations in the two return vectors. The orthogonal output contributes a nonnegative amount and the effect commutes with $BB^*$. The return-vector change is at most $F^2/2$ and both norms are at most one. Cauchy–Schwarz gives loss at most $F^2$. Apply this to $I-C$ for the opposite sign. This recovers the trace-distance constant.

The factor one is sharp for the abstract estimate at small time. A rotation between $|0,0\rangle$ and $|1,1\rangle$ with angular frequency one and input $|0,0\rangle$ gives $F=t$ and distance $\sin^2 t$. This says nothing about attaining the physical pair constant.

## Evidence and limits

[72 independently drawn cases](experiment_024c_lemma.csv) use random source bases, centered complex Hermitian generators with unrestricted complementary blocks, one to five constant pieces, pure and mixed inputs and spectator dimensions one to three. They check every intermediate inequality. [Countermodels](experiment_024c_counterexamples.md) separate failure of centering, tensor encoding, reference independence, input independence and unitarity. The statement concerns a reduced state after a common exterior channel. It is generally false for an observer retaining the source.
