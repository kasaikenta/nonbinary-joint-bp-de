# Joint nonbinary density evolution for two independent (2,6) parity-check graphs

This benchmark measures how the field degree and edge coefficients affect sum-product decoding of a depolarizing source with two known syndromes. The binary threshold is exact. At degrees two and three, the upper limits are analytical and the approach to a certified local convergence region is numerical. At larger degrees, the reported endpoints describe finite-population runs.

## Ensemble and physical channel

Let $q=2^m$. For $N\ge6$ divisible by three, take $N$ shared symbol variables and $N/3$ checks of each of two types. Independently for each type, sample a uniform labeled simple bipartite graph with variable degree two and check degree six. Each matrix has column weight two. A symbol therefore has four incident checks in the combined graph. For every edge, independently choose a nonzero coefficient $h$ uniformly from the specified set. Both matrices use field multiplication in the same coordinate system. Their syndromes are supplied as classical parity information without a commutation constraint.

* **All nonzero coefficients.** The coordinate basis is polynomial and the allowed set is $\mathbb F_q^\times$. For degrees one through nine the defining polynomial bit masks, with bit $j$ representing the coefficient of $t^j$, are $3,7,11,19,37,67,137,285,529$. For example, 529 gives $t^9+t^4+1$.
* **Type-II basis coefficients.** The coordinate basis and allowed coefficient set are the same $m$ type-II optimal normal basis elements. Write $p=2m+1$ and $\beta_i=\zeta^i+\zeta^{-i}$ for an element $\zeta$ of order $p$ in characteristic two. The criterion is that $p$ be prime and the powers of 2 generate the nonzero residue classes modulo $p$ up to sign. This gives degrees $1,2,3,5,6,9$ in the benchmark. The implementation uses the representatives $1,\ldots,m$. The identity $\beta_i\beta_j=\beta_{i+j}+\beta_{i-j}$ with $\beta_{-j}=\beta_j$ and $\beta_0=0$ gives symmetric multiplication matrices in these coordinates. [Gao and Lenstra, *Optimal normal bases*](https://doi.org/10.1007/BF00125200)

Choosing $h$ uniformly from all nonzero coefficients makes $hb$ uniform over nonzero bit vectors for each fixed basis vector $b$. Each multiplication-matrix column has expected weight $m2^{m-1}/(2^m-1)$. For any type-II basis coefficient one column has weight one and the other $m-1$ have weight two, giving mean $(2m-1)/m$. At $m=9$ these means are $2304/511$ and $17/9$, respectively.

Each symbol has a physical error $(x_*,z_*)\in\mathbb F_q^2$. In the selected bit coordinates, the $m$ qubits are independent, with probabilities $1-\varepsilon,\varepsilon/3,\varepsilon/3,\varepsilon/3$ for $(0,0),(1,0),(0,1),(1,1)$. Write $\Psi_\varepsilon$ for the resulting product distribution. A $Z$ check observes a weighted sum of the $x$ components and an $X$ check observes a weighted sum of the $z$ components. The decoder uses the joint distribution at each symbol.

## Sum-product recursion and threshold

At fixed depth the combined graph has a tree neighborhood with probability tending to one as $N\to\infty$. In the bipartite configuration model for each type, expose pairings as needed from the root. The depth bounds the number of exposed sockets independently of $N$, and the probability of revisiting a vertex is $O(1/N)$. With fixed degrees the probability of simplicity stays bounded away from zero for each type. The two graphs are sampled independently, so conditioning on simplicity of both preserves the vanishing collision probability. The incoming subtrees consequently give independent channel observations conditional on their boundary inputs. [Janson, Theorem 6.1 in the journal version](https://doi.org/10.1239/jap/1417528471) · [Richardson and Urbanke, computation-tree analysis](https://doi.org/10.1109/18.910577)

Center each message at its true component value, so a displacement $u=0$ denotes the truth. Let $V_i$ be an incoming variable message, and let $h_0$ be the coefficient of the outgoing edge at a check. The check output is

$$
C(u)=\sum_{d_1,\ldots,d_5:\,\sum_i h_i d_i=h_0u}\prod_{i=1}^{5}V_i(d_i).
$$

All five input coordinate transformations share $h_0$. A displacement $d_i$ contributes $(h_i/h_0)d_i$ to the outgoing difference. Conversely, for an outgoing difference $u$, the corresponding single input difference is $(h_0/h_i)u$.

For an $x$-component variable-to-check message, draw a fresh $(x_*,z_*)$ from $\Psi_\varepsilon$ and combine the one remaining same-component check and the two opposite-component checks,

$$
V'_x(u)\ \propto\ C_{x,1}(u)
\sum_{v\in\mathbb F_q}\Psi_\varepsilon(x_*+u,z_*+v)\,C_{z,1}(v)C_{z,2}(v).
$$

Normalize the sum over $u$ to one. Exchanging $x,z$ gives $V'_z$. Initialize either component with the corresponding marginal of the truth-centered prior. At the root the joint posterior contains both same-component checks and both opposite-component checks. These are sum-product updates on the two field-valued check graphs coupled by the prior. The binary joint-Pauli formulation appears in [Lee et al., Appendix G.1, Figure 11](https://arxiv.org/abs/2609.30069v1).

After $\ell$ iterations, average the root posterior probability assigned to the incorrect binary value over observations, coordinates and both components. Call this $e_\ell(\varepsilon)$. The ensemble BP threshold is

$$
\varepsilon_{\mathrm{BP}}=\sup\{\varepsilon\in[0,3/4]:\lim_{\ell\to\infty}e_\ell(\varepsilon)=0\}.
$$

The limit in $N$ precedes the limit in $\ell$. For a bit with posterior probability $u$ of being one, the conditional mean mass assigned to the wrong value is $2u(1-u)$. The minimum bit decision error $r=\min(u,1-u)$ satisfies $r\le 2u(1-u)\le2r$. Either error criterion therefore defines the same zero-error limit.

A fixed pair-partition CSS graph can have extensive short-cycle overlap. For example, in the two short designs motivating this benchmark, any overlapping pair of opposite-type checks shares exactly two symbols. Each of the $6P$ symbols meets four opposite-type check pairs. Counting each resulting four-cycle at its two shared symbols gives $12P$ mixed four-cycles. The tree model supplies a field and coefficient comparison before the pair-partition and commutation constraints are imposed. Logical frame error on a fixed code requires a separate calculation.

## Directional stability as a necessary condition

Embed source inference into an additive channel by introducing independent uniform input pairs $U$ and observing $Y=U+E$ together with the checks of $U$. Since $Y$ is independent of $E$, the checks of $U$ and those of $E$ determine each other given $Y$. The posterior decisions are equivalent under translation.

On the $x$-component tree give the decoder all $z$ inputs and the coset of each $x$ input modulo a two-element additive subgroup. Fix a nonzero root difference $a$. When the parent difference at a check is $a$, set the $i$th child difference to $d_i=h_0a/h_i$. All candidate changes have the same field contribution at that check, so after subtracting known coset offsets the remaining constraint is a binary parity. The two choices at a node of type $a$ give an output-symmetric binary-input channel $W_a$. Denoting the Hamming weight in the selected basis by $\operatorname{wt}$, its Bhattacharyya coefficient is

$$
Z(W_a)=B^{\operatorname{wt}(a)},\qquad
B=2\sqrt{(1-\varepsilon)\varepsilon/3}+2\varepsilon/3.
$$

The factor $B$ is the one-qubit overlap for each nonzero Pauli displacement. Set

$$
T_{ad}=\Pr(h_0a/h_i=d),\qquad K_{ad}=5B^{\operatorname{wt}(a)}T_{ad}\qquad(a,d\ne0).
$$

For $m=1,2,3$ and $\varepsilon>0$ the matrix is irreducible. At $m=2,3$ a ratio of two different labels generates the multiplicative group, whose order is the prime 3 or 7. At $m=1$ the matrix is scalar. In these cases $\rho(K)\le1$ is necessary for convergence to zero error. The supporting-tree argument below uses the erasure comparison of [Wang, Kulkarni and Poor, Theorem 3 and Appendix III](https://arxiv.org/abs/cs/0610052).

Replace each of the $5^k$ boundary observations in a depth-$k$ extrinsic tree by an independent binary erasure channel of erasure probability $\eta$. When exactly one leaf is erased, all variables off its path are determined. The two remaining path hypotheses have a product of $k$ channel observations, with input-conditional laws $f_0,f_1$. Put $D=\sum_y\sqrt{f_0(y)f_1(y)}$, $\nu(y)=\sqrt{f_0(y)f_1(y)}/D$, and $L=\log(f_0/f_1)$. The equal-prior error satisfies

$$
2P_{\rm e}=D\,\mathbb E_\nu[\exp(-|L|/2)].
$$

At fixed $0<\varepsilon<3/4$ and $m$, the log likelihood is a sum of $k$ independent bounded terms under $\nu$, each of mean zero by output symmetry. Chebyshev's inequality gives $2P_{\rm e}\ge\tfrac12 e^{-C\sqrt{k}}D$ for a constant uniform over path types. The product overlap is the product of the $k$ individual $B^{\operatorname{wt}(a)}$ factors. Summing the single-erasure events and averaging the independently drawn labels along each path yields

$$
2P_{{\rm e},k}(a)\ge
\tfrac12\eta(1-\eta)^{5^k-1}e^{-C\sqrt{k}}(K^k\mathbf1)_a.
$$

Here the augmented binary channel outputs the actual edge labels, side information, syndromes and observations. Its minimum error averages the minimum errors conditional on the known labels. The five siblings' ratios share $h_0$. Linearity of expectation only requires the marginal law along each individual path.

If $\rho(K)>1$, a positive Perron eigenvector gives uniform exponential growth of $(K^k\mathbf1)_a$. Choose $k$ large and then $\eta>0$ small so that the right-hand side is at least $\eta$ for every $a$. Any binary channel with output laws $Q_0,Q_1$ and $G=\sum_y\min(Q_0(y),Q_1(y))\ge\eta$ can be simulated from a binary erasure channel of erasure probability $\eta$. With $g(y)=\min(Q_0(y),Q_1(y))$, output from $g/G$ on erasure and from $(Q_i-\eta g/G)/(1-\eta)$ when input $i$ was revealed. Choose $\eta$ also below the positive overlaps of the finitely many initial $W_a$. Conditioned on the upper block's labels and boundary inputs, the lower blocks have independent labels and observations, and each lower channel is specified by its boundary type up to a known translation. Thus independent erasure channels dominate the actual lower subtrees jointly. Applying the simulator recursively proves the comparison at depths $jk$.

At the full posterior root, each of two same-component checks is uninformative if at least one of its five child messages is erased. Both are uninformative with probability $[1-(1-\eta)^5]^2$. On this event only $W_a$ remains informative about the binary input. For a unit-coordinate direction $a$, even the augmented decoder thus has root bit error at least $P_{\rm e}(W_a)[1-(1-\eta)^5]^2>0$ along this subsequence. The original decoder also has a positive lower bound. At $\varepsilon=3/4$ the prior and messages remain uniform.

Uniform all-nonzero coefficients give $T_{ad}=1/(q-1)$ and

$$
\rho(K)=5\,\frac{(1+B)^m-1}{q-1}.
$$

This factor also appears in the classical uniform-label nonbinary stability condition for a binary memoryless symmetric channel. For type-II labels the $m^2$ ordered coefficient pairs determine $T$. The roots of $\rho(K)=1$ lie in $[0.0394333749,0.0394333750]$ at $m=2$ and $[0.0595182235,0.0595182236]$ at $m=3$. Rational positive test vectors give $\max_a(Kw)_a/w_a<1$ at the lower ends and $\min_a(Kw)_a/w_a>1$ at the upper ends, using rational bounds on $B$. Monotonicity of $B$ extends the upper bounds to all larger channel probabilities through $3/4$. [Rathi and Urbanke, Lemma 4.5](https://arxiv.org/abs/cs/0511100) · [Directional calculation](proofs/type_ii/STABILITY.md) · [Rational certificates](proofs/type_ii/directional_stability.json)

## Sufficient local convergence tests at degrees two and three

For the posterior $M$ on a variable-to-check edge under a uniform input, define

$$
z_a=\mathbb E\sum_x\sqrt{M(x)M(x+a)},\qquad z_0=1,\qquad
b=\frac{1}{q-1}\sum_{a\ne0} z_a.
$$

The expected value uses the actual output law. The sum is invariant under translations, so true-centered messages can be used for its estimation. For a fixed outgoing coefficient $h_0$ define $u_d=\mathbb E_h z_{h_0d/h}$. Start with the vector $u$, successively convolve four further copies over the additive group, and reset the zero component to one after each convolution. Average the result over $h_0$, writing $C_d$ for the directional upper bound. Expanding the joint likelihoods and using $\sqrt{\sum_i A_i}\le\sum_i\sqrt{A_i}$ gives

$$
z'_a\le F_a(\mathbf z)=C_a\left[B^{\operatorname{wt}(a)}
 +\sum_{e\ne0}B^{|\operatorname{supp}(a)\cup\operatorname{supp}(e)|}C_e^2\right]\qquad(a\ne0).
$$

The union counts qubits shifted in at least one component. The two independent opposite-component observations contribute $C_e^2$. The restricted-label certificate finds positive rational $s,w$ and $0<\gamma<1$ such that $F(sw)\le\gamma sw$ componentwise. Because $F$ has nonnegative coefficients and zero constant term on the nonzero directions, $\mathbf z\le sw$ implies $\mathbf z^{(j)}\le\gamma^j sw$. The scalar condition $b\le s\min_a(w_a)/(q-1)$ implies the required componentwise bound. For any posterior, $1-\max_x M(x)\le\sum_{x<y}\sqrt{M(x)M(y)}$ for an arbitrary total order. On averaging, the edge symbol decision error is bounded by $\tfrac12\sum_{a\ne0}z_a$. Adding the remaining observation at the root can only reduce the minimum error. [Vector contraction implementation](proofs/type_ii/directional_stability.py)

For all-nonzero labels each incoming nonzero direction has average coefficient $b$ even at fixed $h_0$. After $k$ inputs let $c_k$ bound every nonzero coefficient. The convolution rule gives $c_1=b$ and $c_{k+1}=b+c_k+(q-2)bc_k$. Averaging the previous variable bound gives

$$
D_q(b)=c_5=\frac{[1+(q-2)b]^5-1}{q-2},\qquad
b'\le D_q(b)[A+S D_q(b)^2],
$$

$$
A=\frac{(1+B)^m-1}{q-1},\qquad
S=\frac{(1+3B)^m-2(1+B)^m+1}{q-1}.
$$

The expression for $S$ sums the union-support factor over $a,e\ne0$. The right-hand side divided by $b$ is nondecreasing, so checking it at a positive $b_0$ against $\gamma<1$ proves contraction on $[0,b_0]$. The rationally verified radii at the plotted test points are approximately $8.5562\times10^{-6}$ for $m=2$ and $2.1038\times10^{-6}$ for $m=3$. For both ensembles the numerical target was one tenth of the certified upper limit on $b$. The contraction guarantee starts once the exact density enters the region. Finite populations estimate whether the channel-initialized recursion reaches it. [Scalar derivation](proofs/all_nonzero/local_basin_derivation.txt) · [Certificate calculation](proofs/all_nonzero/basin_certificate.py)

## Exact binary threshold

At $m=1$ both ensembles have the single label 1 and $K=5B$. Let $b,c$ be the variable and subsequent check Bhattacharyya coefficients. The equality of the two component laws follows from channel symmetry. For independent binary check inputs with posterior differences $D_i$, set $u_i=\sqrt{1-D_i^2}$. A parity check multiplies the posterior differences. The pointwise inequality $\sqrt{u_1^2+u_2^2-u_1^2u_2^2}\le u_1+u_2-u_1u_2$ gives $c\le g(b)=1-(1-b)^5$. At a variable the two opposite hypotheses with equal opposite component give $B$, while those with differing opposite component give $Bc^2$. The other same-component check adds a factor $c$. Hence

$$
b'\le B\,g(b)[1+g(b)^2].
$$

For $0<b\le1$, one has $g(b)+g(b)^3<5b$. For $b<1$, substitute $t=b/(1-b)$. After multiplying $5b-g(b)-g(b)^3$ by $(1+t)^{15}$ one obtains

$$
3(1+t)^{15}-5(1+t)^{14}+4(1+t)^{10}-3(1+t)^5+1.
$$

Its coefficients through degree six are $0,0,10,-5,-85,4,840$. For $7\le j\le15$, the first two terms contribute $(j-6)\binom{15}{j}/3\ge0$ and the remaining coefficients are nonnegative. Dividing by $t^2$ leaves a polynomial bounded below by $10-5t-85t^2+840t^4$. This equals $5(1-9t^2)^2+435t^4+5(1-t+t^2)>0$. The strict inequality also holds directly at $b=1$.

For $5B\le1$ this continuous scalar update bound is strictly below $b$ for every positive $b$, so the recursion converges to zero from every initial value, including at equality. The binary decision error is at most $b/2$. Combining sufficiency with the necessary condition above yields

$$
\varepsilon_{\mathrm{BP}}=\frac{9-6\sqrt2}{20}\simeq 0.02573593129.
$$

The archived independent rational positivity test can be run with the verifier. [Binary convergence derivation](proofs/binary/binary_global_convergence.txt) · [Certificate and checker](proofs/binary/binary_contraction_certificate.py)

## Interpreting the numerical endpoints

At $m=2,3$ the lower plotted endpoint is the selected test rate. Importance-sampled runs estimate $b$ below the local-basin target there. The upper endpoint is the analytical stability ceiling, with the restricted-label values rounded outwards. The gaps are about $0.0005$ percentage points for all-nonzero labels and $0.002$ percentage points for type-II labels. An early restricted-label pilot at $m=2$ passed a different $10^{-7}$ criterion in all three 100,000-proposal runs at $3.95\%$, already above the stability ceiling. This illustrates the effect of low-probability tails on finite-sample stopping. [Exact plot values and degree coverage](figure/type_ii_onb_de_20261204/summary.json)

At $m\ge4$ the implementation checks the mean wrong-bit posterior mass against $10^{-7}$ and the mean wrong-bit variable-message mass against $\sqrt{10^{-7}}$. It evaluates both at iteration one and at subsequent multiples of ten. Three consecutive joint passes flag convergence. Under the selected run settings the lower endpoint is the highest tested rate where every run passed. The upper endpoint is the lowest tested rate where none passed. The interval has no assigned confidence level. [Runs and parameters](raw/index.json)

For $m=9$, the type-II runs used 30,000 messages. At $9.3250\%,9.3375\%,9.3500\%$, respectively 3/3, 2/3 and 0/3 runs passed within caps of 500, 600 and 600 iterations. With all nonzero labels, 60,000 messages and a cap of 600, the rates $9.5750\%$ and $9.5875\%$ gave 2/2 and 0/3 passes. The two interval midpoints differ by about 0.24 percentage points. The coordinate basis, coefficient set, population and number of seeds all enter this comparison. For an example of cap sensitivity, at $m=5$ with type-II labels, $8.900\%$ and a 30,000-message population, the three seeds passed after 370, 430 and 820 iterations. The full sweep, including the absent type-II degrees 4, 7 and 8, is given in the [benchmark data](figure/type_ii_onb_de_20261204/summary.json).
