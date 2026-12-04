# A directional stability bound for the basis-element ensemble

See the [complete benchmark derivation](../../THEORY.md) for the ensemble, channel, and threshold observable. The supporting-tree erasure comparison below adapts the proof of Theorem 3 and Appendix III of Wang, Kulkarni and Poor. The direction matrix accounts for the ratio of two independent labels in the specified basis. For uniform nonzero labels its spectral radius reduces to the scalar expression in Rathi and Urbanke, Lemma 4.5.

References

- [Wang, Kulkarni and Poor, journal article](https://doi.org/10.1109/TIT.2006.887085)
- [Wang, Kulkarni and Poor, public manuscript](https://arxiv.org/abs/cs/0610052)
- [Rathi and Urbanke, density evolution and nonbinary stability](https://arxiv.org/abs/cs/0511100)
- [Gao and Lenstra, optimal normal bases](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1992e/art.pdf)

## Necessary condition

Write S for the m type-II basis elements. For nonzero directions a and d, let

$$
T_{a,d}=\Pr_{h_0,h_i\ \mathrm{iid}\ \operatorname{Unif}(S)}(d=h_0 a/h_i),\qquad
B(p)=2\sqrt{p(1-p)/3}+2p/3,\qquad K=5\,\mathrm{diag}(B(p)^{\mathrm{wt}(a)})T.
$$

The directional matrix is symmetric before the channel diagonal is applied, since h_0 and h_i are identically distributed. The conditional child directions at a check share h_0. The single-path expectation used here needs only the marginal T. A full check update retains their joint distribution.

View source inference as uniform-input additive-channel inference with noiseless checks. If U is uniformly random and Y=U+E, then E is independent of Y and the received word Y and the known syndrome of U determine the syndrome of E. Fix an outgoing root X direction a, reveal all Z inputs, and reveal the coset of every X input modulo its two-element line. Propagate the descendant X directions from the root by d=h_0a/h_i. The remaining tree constraints are binary parities, since every possible child change at a check has the common field contribution h_0a. Subtracting the affine syndrome and coset offsets gives binary variables with symmetric channels. The channel W_a at a node of direction a has Bhattacharyya coefficient B(p) raised to its physical-coordinate weight. Its log likelihood is bounded at fixed 0<p<3/4. Thus the genie can only improve the root binary pair decision.

At depth k, replace the 5^k boundary observations by independent binary erasure channels BEC(epsilon). Exactly one erased leaf gives a binary decision with the product of the k channel observations along its root-to-leaf path. Every off-path branch is determined from its known leaves. For a fixed direction sequence, let Z be the product of the k overlaps and let L be the path log likelihood under the law tilted by the geometric mean of the two input-conditioned likelihoods. Symmetry gives mean zero, and bounded single-node log likelihood gives variance at most k times a constant. The identity 2P_e=Z E_tilt exp(-|L|/2) and Chebyshev give 2P_e at least c exp(-C sqrt(k)) Z, with constants uniform over all direction sequences. The output of the depth-k extrinsic channel includes the subtree labels. For each root type a, summing the single-erasure events over all paths and averaging over the labels gives

$$
2P_{\mathrm e}(a)\ge \epsilon(1-\epsilon)^{5^k-1}c e^{-C\sqrt{k}}(K^k\mathbf{1})_a.
$$

When K is irreducible and its spectral radius exceeds one, the positive Perron vector gives a single k for which the multiplier of epsilon exceeds one for every direction when epsilon is small enough. For a binary channel with output laws P_0 and P_1, the common mass is G = sum_y min(P_0(y),P_1(y)) = 2P_e. When 0 < epsilon <= G and epsilon < 1, the channel can be simulated from BEC(epsilon). On erasure sample from r(y) = min(P_0(y),P_1(y))/G. On receiving bit i sample from (P_i - epsilon r)/(1-epsilon). Apply this comparison to the channel **including** its random labels in the output. The bound averages over the labels of each subtree.

Choose epsilon below the minimum common mass of the physical directional channels as well. Conditional on the upper tree, the boundary directions, and the corresponding input bits, the descendant subtrees are independent. Up to the known coset offsets, each subtree supplies the channel of its boundary direction. Consequently each depth-k block can be replaced by a BEC(epsilon) upgrade independently at its boundary. At depths jk the extrinsic channels remain degraded versions of BEC(epsilon).

For the root APP choose a direction a of physical weight one, so its binary line decision is a physical-bit decision. Each of its two checks has five independent child branches. With the BEC upgrades a check fails to resolve its parity if at least one child is erased. Both parities are unresolved with probability $[1-(1-\epsilon)^5]^2$. In this event the only observation of the root bit is its physical channel W_a. The original root bit therefore has MAP error at least $[1-(1-\epsilon)^5]^2 P_{\mathrm e}(W_a)>0$ along the corresponding sequence of depths. For a binary posterior with mass u on one bit, the expected posterior mass on the wrong bit is $2u(1-u)\ge\min(u,1-u)$. Hence the benchmark error cannot vanish. This yields the necessary condition $\rho(K)\le1$ for m=2,3, where the accompanying certificate verifies irreducibility.

## Sufficient local convergence

For each nonzero displacement d let z_d be the mean directional Bhattacharyya coefficient of a variable-to-check message under the exact channel-output law. Its zero component is one. For a fixed target label h_0 the averaged input in output direction d is u_d = E_{h_i}[z_{h_0 d/h_i}]. For the check bound convolve five of the averaged vectors on the additive group, resetting the zero entry to one after each convolution. This is the directional form of the square-root-of-sums inequality for a sum channel. Average those bounds over h_0 to obtain C_d.

The variable update is bounded componentwise by

$$
F_a=C_a\left[B^{\mathrm{wt}(a)}+\sum_{d\ne0} B^{\mathrm{wt}(a\,\mathrm{OR}\,d)}C_d^2\right].
$$

The two independent opposite-component inputs produce the squared coefficient, and the one remaining same-component input gives C_a. All coefficients in this bound are nonnegative. Its linear term is K. For a rational positive vector w and a rational scale s, the certificate checks F(sw)<=gamma sw at gamma<1, using an exact rational upper bound for B(p). Since each monomial has degree at least one, this implies F(t sw)<=t gamma sw for 0<t<=1. Exact DE therefore converges from the box. The mean over q-1 directions is enough to enter that box if it is at most s min(w)/(q-1).

The code checks rational Collatz–Wielandt inequalities on both sides of rho(K)=1 near the printed cap. It certifies the local box at the test rates below the cap. The importance-sampled estimates show entry into this box for a finite population. Entry of the exact density from the channel initialization remains unverified.
