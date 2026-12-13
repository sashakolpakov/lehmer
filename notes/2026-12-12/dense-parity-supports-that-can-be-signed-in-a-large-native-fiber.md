# Dense parity supports that can be signed in a large native fiber

Let $`\alpha`$ be a nontorsion algebraic unit. Choose a uniformly random subset $`J`$ of the $`m`$ binary positions. Say it admits a returning signing if there is a choice $`\epsilon_j=\pm1`$ on every $`j\in J`$ with $`\sum_{j\in J}\epsilon_j\alpha^j=0`$. For the ordinary binary endpoint distribution $`\mu_m`$ let $`\lambda_2(\alpha)=\lim_m-m^{-1}\log\sum_z\mu_m(z)^2`$. Let
```math
  L=\left\lceil\frac{\log2}{\log\max_\sigma|\sigma\alpha|}\right\rceil,
          \qquad e^{L\gamma_L}=4(2-e^{\gamma_L}),\quad \gamma_L>0.
```
For every fixed $`t>\lambda_2(\alpha)`$, with probability at least
```math
                \exp[-m(2\lambda_2(\alpha)-\gamma_L+o_\alpha(1))]
```
the support $`J`$ occurs as the disagreement positions of two distinct words at one native endpoint of mass at least $`e^{-tm}`$. Here and below the $`o(1)`$ may also depend on the fixed threshold. The same exponential lower bound holds for a returning signing without the endpoint-mass requirement. These bounds apply when $`2\lambda_2(\alpha)-\gamma_L<\log2`$, which includes the small Salem sources below, so removing the empty support is negligible. Including the empty support, the analogous estimate without requiring distinct words holds for all sources.

In particular, for a positive Salem number $`\beta=e^H<2`$ of small logarithmic measure, $`\lambda_2(\beta)\le H`$ and
```math
         0\le 2H-\gamma_{\lceil\log2/H\rceil}
                        \le (4/\log2+O(H))H^2 .
```
For fixed $`\beta`$ the lower bound is thus exponential in $`mH^2`$, with explicit source-dependent exponent $`2H-\gamma_{\lceil\log2/H\rceil}`$. It applies, for example, to every fixed threshold $`t>H`$. In the successive limits of large width and then small $`H`$ the cost per site is $`O(H^2)`$. The earlier sparse-layer estimates treat prescribed support size comparable to $`mH`$ and give a different scale. [Sparse-layer signing law](../2026-12-09/how-many-signings-of-a-sparse-support-can-return-at-the-original-multiplier.md) · [Native endpoint exponents](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## Two signings on the same dense support

Let $`s_J`$ be the probability that independent fair signs on $`J`$ give a return. With the uniform law on $`J`$, the digits have the ordinary difference law (zero with probability $`1/2`$, either sign with probability $`1/4`$). Hence $`E_J s_J=\sum_z\mu_m(z)^2`$.

Give each occupied site two independent fair signs. Adding and subtracting the two resulting return equations splits the occupied sites into those at which the signs agree and those where they are opposite. This equivalence uses injective doubling. Generate this joint law by independently coloring every site red or blue with probability $`1/2`$, independently of occupancy and of the first sign. On an occupied red site the second sign equals the first and on an occupied blue site it is opposite. Given the coloring, a simultaneous return means two independent ordinary difference returns, one on each color.

In each color greedily keep its earliest site and then its earliest site at distance at least $`L`$ from the preceding retained one. Call the two retained counts $`N_R,N_B`$. At an embedding of maximum modulus, the moduli of successive retained powers grow by a factor at least two. The modulus of a last power strictly exceeds the sum of all preceding moduli, so binary sums on those sites are distinct even for a complex embedding. In each colored difference expose all bits except the bits of one ordinary word at the retained sites. A return has probability at most $`2^{-N_R}`$ in red and $`2^{-N_B}`$ in blue. By Cauchy–Schwarz and symmetry,
```math
                 E_J s_J^2\le E\,2^{-N_R-N_B}\le E\,4^{-N_R}.
```

For a list of length $`m`$ set $`a_m=E\,4^{-N_R}`$, with $`a_m=1`$ for $`m\le0`$. Revealing the first site's color gives the exact recurrence
```math
             a_m=\tfrac12a_{m-1}+\tfrac18a_{m-L},\qquad m\ge1 .
```
The first red site contributes a factor $`1/4`$ and its next $`L-1`$ sites are skipped. The positive real solution in the definition of $`\gamma_L`$ is unique. From the recurrence and initial values, $`a_m\le e^{-\gamma_L m}`$ by induction. A lower constant multiple follows by the same argument with minima of the finitely many initial ratios. In particular the exponent of this upper comparison is exactly $`\gamma_L`$.

For the heavy-fiber version, let $`z_J`$ be the conditional probability that a pair, given its disagreement positions, agrees in an endpoint of mass at least $`e^{-tm}`$. Here the common bits outside $`J`$ are also sampled. We have $`0\le z_J\le s_J`$. The contribution to the pair return from all lighter endpoints is at most $`e^{-tm}`$, hence $`E z_J\ge e^{-m\lambda_2(\alpha)+o(m)}-e^{-tm}`$. Cauchy–Schwarz gives $`\Pr(z_J>0)\ge (Ez_J)^2/E s_J^2`$, proving the lower estimate. The empty mask costs $`2^{-m}`$. The bound for Salem sources follows by putting $`u=\log2/H`$ and using $`L\in[u,u+1]`$. Taking logs in the recurrence equation yields $`(L+1)\gamma_L=\log4+O(\gamma_L^2)`$ as $`L\to\infty`$, and therefore $`\gamma_L\ge2H-(4/\log2)H^2-O(H^3)`$.

At the degree-ten Lehmer number $`H\approx0.1623576120`$, $`L=5`$ and $`\gamma_5\approx0.2205755410`$. The lower bound on the fraction of dense supports in heavy fibers is $`\exp[-(0.104140+o(1))m]`$ for any fixed $`t>H`$. The elementary mod-two condition still restricts it to at most $`2^{-10}`$ for $`m\ge10`$. The quadratic estimate does not require a positive limiting fraction at fixed source. [Parity obstruction and its exact degree law](which-disagreement-patterns-exclude-large-prime-fibers-for-every-signing.md)

## A degree-uniform second moment from the two random colors

For any monic nontorsion algebraic unit, in every conjugate signature, write $`H=\log M(\alpha)`$. For all sufficiently small $`H>0`$,
```math
           E_J s_J^2\le \exp[-2mH+C m H^{3/2}]
```
with an absolute $`C`$, at every width $`m`$. The two-color representation above is crucial: it provides two predictable scalar tests and a fresh fair choice of which one receives the digit. In particular for every fixed $`t>\lambda_2(\alpha)`$, the support probability for a collision in an endpoint of mass at least $`e^{-tm}`$ is at least $`\exp[-C mH^{3/2}-o_{\alpha,t}(m)]`$. The ordinary pair exponent is at most $`H`$ by the archimedean endpoint-count bound. The probability loss for the empty support is negligible for small $`H`$.

Use the real stable companion $`A`$ and cyclic defect vector $`u`$ with
```math
           |\det A|=e^{-H},\qquad AA^t=I-uu^t,\qquad
                     |u|^2=1-e^{-2H}.
```
The minimal polynomial of $`\alpha`$ annihilates $`A`$. Rescale an ordinary difference digit to variance one, writing $`Y=\sqrt2(U-V)`$ for two independent fair bits. Its moment-generating function is $`\cosh^2(z/\sqrt2)`$. On one lane take the increment $`uY`$ at active sites of its color and zero at other sites. The two lanes are conditionally independent given the colors. For each lane use its own reference Gaussian covariance, defined by
```math
 V_0=\eta I,\quad V_i=A V_{i-1}A^t+(\eta+e_i)uu^t,\qquad
              \eta=\sqrt H,\quad e_i=\boldsymbol1_{\text{lane active}} .
```
In fact $`V_i=\eta I+\sum_{j\le i}e_j A^{i-j}uu^t(A^{i-j})^t`$, so it stays above $`\eta I`$. Adaptation of these reference Gaussians to previous site colors leaves the digit law unchanged. [Stable companion construction](../../solved-conjectures/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

Before revealing the color at site $`i`$ put $`g=u^t(AV_{i-1}A^t)^{-1}u`$. Since $`V_{i-1}\ge\eta I`$ and $`AA^t\ge e^{-2H}I`$,
```math
              0\le g\le e^{2H}(1-e^{-2H})/\eta=O(\sqrt H).
```
In coordinates normalized by consecutive covariances the linear map is $`A_i=V_i^{-1/2} A V_{i-1}^{1/2}`$. Its negative log determinant is $`s_i=\tfrac12\log(1+(\eta+e_i)g)`$ by the determinant lemma. Its normalized noise direction has rank-one covariance defect $`\mu=1-e^{-2s_i}=O(\sqrt H)`$. At an active site the normalized increment is a vector of length $`\sqrt{\mu/(1+\eta)}`$ times $`Y`$. For a standard Gaussian input the output density ratio has supremum $`e^{s_i}\exp(\sup_z\Psi(z))`$, where
```math
 \Psi(z)=\log E\exp[-\mu k^2Y^2/2+zY]-z^2/(2k^2),\qquad
                    k^2=((1+\eta)(1-\mu))^{-1}.
```
This follows by completing the square on the single defect direction. At inactive sites the supremum of the Gaussian density ratio is simply $`e^{s_i}`$.

Uniformly at the active sites, $`\sup_z\Psi(z)\le-(1-C\sqrt H)s_i`$. Indeed the log normalizing factor of the tilted law is $`-\mu k^2/2+O(\mu^2)\le-\mu/2+O(\eta\mu+\mu^2)`$. The symmetric tilt decreases the probability of nonzero $`Y`$, so its normalized moment-generating function is at most the original $`\cosh^2(z/\sqrt2)`$. Also $`1/k^2\ge1-\mu`$. The supremum of $`2\log\cosh(z/\sqrt2)-(1-\mu)z^2/2`$ is $`O(\mu^2)`$: at $`\mu=0`$ the function is strictly negative away from zero, tends to minus infinity at infinity, and its quadratic terms cancel with a strictly negative fourth-order term at zero. These facts give the upper bound $`C\mu z^2-cz^4`$ near the maximizing point for small $`\mu`$. Finally $`s_i=\mu/2+O(\mu^2)`$, giving the assertion.

Iterate the positive Gaussian density comparison. In the final normalized coordinates each word component is a translated Gaussian with density at its center $`e^{\sum_i s_i}`$ times the standard peak, before weighting. This determinant factor cancels the factors $`e^{s_i}`$ in the density bounds. Thus the one-lane probability of a prescribed endpoint is at most $`\exp[-k_0\sum_{\rm active}s_i]`$ with $`k_0=1-C\sqrt H>0`$. Equalities at the algebraic unit map into one vector sum since its polynomial annihilates the stable companion. The reversed indexing of the normalized time recursion can be used for both lanes because the random color sequence is invariant under reversal. [Gaussian component argument](quadratic-excess-in-three-word-binary-collisions.md#a-two-dimensional-digit-law)

In one lane the determinant identity telescopes to $`\sum_i s_i=mH+\tfrac12\log(\det V_m/\det V_0)\ge mH`$. Across both lanes denote the sum on active steps by $`T`$ and the sum on inactive steps by $`U`$; hence $`T+U\ge2mH`$ for every color sequence. We control $`U`$ before averaging the product of the two lane bounds. Given the colors before a site, in lane $`j`$ its possible active and inactive costs are
```math
     a_j=\tfrac12\log(1+(1+\eta)g_j),\qquad b_j=\tfrac12\log(1+\eta g_j).
```
Both are predictable, $`a_j=O(\sqrt H)`$ and $`b_j\le2\eta a_j`$. Put $`k'=k_0/(1+8\eta)`$. The conditional expectation of $`\exp[k'(\Delta U-8\eta\Delta T)]`$ is at most one. Its two equally likely terms are bounded by $`e^{2\eta x-8\eta y}`$ and $`e^{2\eta y-8\eta x}`$ with $`x=k'a_1`$, $`y=k'a_2`$. For small $`H`$, $`e^{2\eta x}\le1+3\eta x`$ and $`e^{-8\eta y}\le1-4\eta y`$ in this range. The average is therefore at most one. Successive conditioning gives $`E\exp[k'(U-8\eta T)]\le1`$. Consequently
```math
       E_J s_J^2\le E e^{-k_0 T}
           \le e^{-2k'mH} E e^{k'(U-8\eta T)}
           \le \exp[-2mH+O(mH^{3/2})] .
```
Combining with the first moment for heavy fibers as above proves the degree-uniform second-moment claim and its fixed-source support consequence.

## Transfer to the actual ordinary prime multiplier

For a fixed source of degree $`d`$ with $`H=\log M(\alpha)<\log2`$, all width-$`m`$ labeled binary equalities agree with their native counterparts at every scalar reduction $`x`$ modulo an $`m`$-bit prime, once $`m`$ is large enough depending on the source. Indeed a nonzero native signed value has absolute norm at most $`m^d e^{(m-1)H}<2^{m-1}`$. A positive fixed fraction of the primes in the dyad have an eligible reduction of this source. Thus the same lower exponent supplies actual uniform supports and an eligible ordinary multiplier at one random prime. Conditional on a prime with an eligible root the result holds at that root. [Eligible fixed-source reductions](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## An exponential obstruction without unit-circle conjugates

Suppose every conjugate of $`\alpha`$ is off the unit circle. Put $`H=\log M(\alpha)`$ and
```math
     C_\alpha=\prod_\sigma \big|\,|\sigma\alpha|-1\,\big|^{-1},
            \qquad R\ge1,\quad R H>\log C_\alpha ,
```
counting each complex embedding. No signable support can contain the contiguous indicator pattern $`0^R1\,0^R`$. Consequently
```math
 \Pr(J\text{ admits any returning signing})
     \le (1-2^{-(2R+1)})^{\lfloor m/(2R+1)\rfloor}.
```
For a signed return with digits $`u_i`$ the carry at a cut $`j`$ is the algebraic integer $`c_j=\alpha^{-j}\sum_{i<j}u_i\alpha^i`$. Its value also equals $`-\sum_{i\ge j}u_i\alpha^{i-j}`$. If a run of $`R`$ zero digits starts at $`j`$, the past expression gives $`|\sigma c_j|\le (|\sigma\alpha|-1)^{-1}`$ at each expanding embedding. At a contracting embedding the future expression gives $`|\sigma c_j|\le|\sigma\alpha|^R/(1-|\sigma\alpha|)`$. Since $`\alpha`$ is a unit, the product of the contracting moduli is $`e^{-H}`$. Thus $`|N(c_j)|\le C_\alpha e^{-RH}<1`$, forcing $`c_j=0`$ and also $`c_{j+R}=0`$. Two such runs separated by one occupied site would require the single nonzero digit to take a zero carry back to zero. Independent disjoint blocks now give the probability bound. It is still exponential after conditioning on mod-two divisibility by the degree-$`d`$ minimal polynomial, an event of probability $`2^{-d}`$ at $`m\ge d`$.

For example at the golden ratio $`\beta`$, $`C_\beta=\beta^3`$, since the moduli are $`\beta,\beta^{-1}`$. One may take $`R=4`$. A nine-site pattern is already forbidden for every returning signing. This is a fixed-source obstruction; neutral conjugates invalidate its fixed reset length.

For each fixed source the exponential rate of the fraction of signable masks exists. Concatenate two returning signings on disjoint consecutive blocks to get another, so the signability probabilities are supermultiplicative, and all widths have positive probability from the empty support. Without unit-circle conjugates the rate is computable by a finite automaton. The past and future bounds above place every carry in one fixed bounded archimedean box of the lattice $`\mathbb Z[\alpha]`$. On support bit zero move by $`c\mapsto c/\alpha`$; on support bit one allow both $`(c\pm1)/\alpha`$. Keeping subsets of the finite carry set makes the automaton deterministic. A support is accepted when zero belongs to its terminal subset starting from $`\{0\}`$. After removing states that never occur on an accepted path, the spectral radius of its nonnegative integer transition-count matrix gives the exponential growth rate of the number of signable supports. Division by $`2^m`$ gives the requested probability.

## An exact count in unbounded degree

At the golden ratio $`\phi=(1+\sqrt5)/2`$ the number of signable width-$`m`$ supports, including the empty support, is the Fibonacci number $`F_m`$ for $`m\ge1`$, with $`F_1=F_2=1`$. To verify the complete count, use the carry from the preceding proof. It satisfies the strict bounds $`|c|<\phi`$ and $`|c'|<\phi^2`$ at the two real embeddings because both geometric sums are finite. Write $`c=a+b\phi`$ with integers $`a,b`$. Subtracting the conjugate values gives $`|b|\sqrt5<\phi+\phi^2<2\sqrt5`$, so $`b=0,1,-1`$. The two strict inequalities leave exactly $`0,\pm1,\pm(\phi-1)`$.

At an unoccupied site the next carry is $`c/\phi`$. At an occupied site choose either $`(c+1)/\phi`$ or $`(c-1)/\phi`$. Starting at zero, the possible sets of states after a given support prefix are $`A=\{0\}`$, $`B=\{\pm(\phi-1)\}`$, $`C=\{\pm1\}`$, and the empty set. A support is accepted precisely if it ends in $`A`$. The exact transitions are

| Starting set | Unoccupied site | Occupied site |
| --- | --- | --- |
| $`A`$ | $`A`$ | $`B`$ |
| $`B`$ | Empty | $`C`$ |
| $`C`$ | $`B`$ | $`A`$ |

A first-return path from $`A`$ to $`A`$ has label $`0`$ or $`11(01)^j1`$ for $`j\ge0`$. Therefore the count including width zero has generating function $`(1-z^2)/(1-z-z^2)`$, as claimed. Directly the successive counts at widths one through eight are $`1,1,2,3,5,8,13,21`$. For all $`m\ge2`$, a uniform support passes divisibility by $`T^2+T+1`$ modulo two with probability $`1/4`$, but the fraction that really lifts is $`F_m/2^m`$.

For $`q=2^a`$, $`a\ge0`$, put $`\alpha_q=\phi^{1/q}`$. Its minimal polynomial is $`T^{2q}-T^q-1`$. Indeed at $`q=1`$ the norm of $`\phi`$ is $`-1`$. Inductively $`\alpha_q`$ has field norm $`-1`$ because its monic even-degree minimal polynomial has constant coefficient $`-1`$. It cannot be a square in that field, since a squared field norm is nonnegative. Adjoining its positive square root doubles the degree, proving the assertion. Thus $`1,\alpha_q,\ldots,\alpha_q^{q-1}`$ are linearly independent over $`\mathbb Q(\phi)`$. A support is signable exactly when each residue class of positions modulo $`q`$ is signable at $`\phi`$ after compression. Writing $`m_j`$ for its available number of sites and $`a_0=1`$, $`a_\ell=F_\ell`$ for $`\ell\ge1`$, its exact probability is
```math
                      2^{-m}\prod_{0\le j<q}a_{m_j}
                            \ \le\ (\phi/2)^m .
```
This is uniform in the degree. At any scalar root of the same polynomial modulo an $`m`$-bit prime the formula remains exact whenever $`m^{2q}\phi^{m-1}<2^{m-1}`$: all native labeled equalities transfer in both directions by the norm bound. It thus covers growing $`q`$ in a range of order $`m/\log m`$, whenever such a scalar reduction exists.
