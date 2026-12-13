# Predicting reciprocal sums of exceptional binary multipliers

Fix $`C,\delta>0`$. Let $`E=E_p(C,\delta)`$ consist of the multipliers of order at least $`(\log_2p)^2`$ whose first $`\lceil C\log p\rceil`$ powers have at most $`p^\delta`$ distinct binary sums. Choose each element of $`E`$ independently with probability one half, and write $`\epsilon_x`$ for its indicator. For every nonzero integer $`j`$ form

```math
                   Z_j=\sum_{x\in E}\epsilon_x x^j\quad\hbox{in }\mathbb F_p .
```

**If Lehmer fails**, fix any $`0<a<1`$. On a set of primes of positive lower density, simultaneously for every function $`f:\mathbb F_p\to\mathbb F_p`$,

```math
          \Pr[Z_{-1}=f(Z_1)]\le p^{-1}\exp(A(\log p)^a).                    \tag{1}
```

The constant and the prime set may depend on the fixed parameters. The best constant predictor always succeeds with probability at least $`1/p`$. Thus (1) attains the exponent for uniform guessing. This is a statement about all subsets sampled with their natural multiplicities. It allows individual values of $`Z_1`$ at which a predictor performs better.

More generally, for every fixed finite nonempty set $`J`$ of distinct nonzero integers, on a positive lower density of primes one has

```math
 \max_{w\in\mathbb F_p^{J}}\Pr[(Z_j)_{j\in J}=w]
                   \le p^{-|J|}\exp(A_J(\log p)^a).                        \tag{2}
```

Each conclusion already holds unconditionally whenever a fixed nontorsion algebraic unit has binary support growth rate $`h_{\rm bin}<\min(\delta,1)/C`$. Failure of Lehmer supplies a unit with that property for each $`C,\delta`$. For sufficiently small $`\delta/C`$, on a density-one set of primes every equality of two nonzero pair sums of exceptional multipliers determines the same unordered pair. Estimate (1) measures what can happen at longer words despite this pair-sum constraint. [Rate of a fixed source and the conditional lists](subset-sums-of-the-exceptional-multipliers-themselves.md) · [Nonzero pair sums](additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md).

## Inversion on pairs of independently sampled labels

We recall the parts of the source construction that the proof uses. On a dyad $`X<p\le2X`$, it supplies an arbitrarily large fixed multiple of $`\log p`$ different exceptional labels at a positive lower proportion of primes. They are reductions of $`y=\zeta_t^j\gamma^{D/b}`$, with $`0\le j<\varphi(t)`$, $`t\mid b`$, $`B/2<b\le B`$ and $`B\asymp\log X`$. All $`b`$ divide $`D`$. At one reduction $`y^b=x_0`$, where the order of $`x_0`$ may be required to exceed $`2B`$ and twice the eligibility threshold by deleting primes dividing the norms of $`\alpha^j-1`$ for the indicated indices. Inversion preserves eligibility and the size of the binary power support by reversing the powers. Thus all $`y,y^{-1}`$ lie in $`E`$. No direct label equals an inverse label since this would give $`x_0^{b+c}=1`$ for two denominators. These pairs use disjoint physical bits. [Denominators, phases and simultaneous reduction](subset-sums-of-the-exceptional-multipliers-themselves.md#keeping-enough-labels-in-the-prime-field).

Take a list of $`k`$ such pairs. Put $`u_y=y+y^{-1}`$ and $`v_y=y-y^{-1}`$. If the two bits in a pair agree, their contribution to $`(Z_1,Z_{-1})`$ is a fair choice between zero and $`(u_y,u_y)`$. If they disagree, it is a translate of a fair choice between zero and $`(v_y,-v_y)`$. Conditional on which pairs agree, all these choices are independent. The two lines are complementary at every odd prime.

For either scalar list, $`(u_y)`$ or $`(v_y)`$, the native values are rationally linearly independent. Indeed multiply a proposed relation by $`\gamma^{\max_b D/b}`$. All its exponents are now in an interval of length $`O(D/B)`$, below the degree of $`\gamma`$ over the fixed source and phase field. Positive powers originally had distinct exponents across denominators. At each denominator their coefficients were rational linear combinations of the independent $`\zeta_t^j`$. The same reasoning works separately for the negative exponents. At every embedding $`y`$ and $`y^{-1}`$ are bounded by a constant depending only on the fixed unit.

Write $`W`$ for the random set of agreeing pairs. Let $`C_U(W)`$ denote the collision probability of a fair binary sum on the indicated trace list, and $`C_V(W^c)`$ the one on the complementary difference list. Outside a density-zero set of primes, for all the denominator choices used in the construction,

```math
 \mathbb E_W C_U(W),\ \mathbb E_W C_V(W^c)
       \le (3/4)^k+X^{-1}\exp(A_0(\log X)^a).                              \tag{3}
```

For two independent words conditional on $`W`$, a given trace coefficient differs with unconditional probability $`1/4`$. The probability that all coefficients agree is exactly $`(3/4)^k`$, and the same computation applies to the differences. For every realized nonzero word difference the native scalar difference is a nonzero algebraic integer. Its log absolute norm is at most $`O(D\log(2B))`$, with $`\log D=O((\log X)^a)`$. Divide by $`\log X`$ to bound the number of primes that can identify the two words under any reduction. Average over the masks and the words **before** summing over primes. The bounded number of source factors, the $`\exp(O((\log\log X)^2))`$ possible denominator lists for typical primes, and their possible consecutive sublists are covered by a total excess-collision budget $`\exp(O((\log X)^a))`$. Markov's inequality gives (3), as in the unmasked estimate. [Reduction budgets over all admissible lists](subset-sums-of-the-exceptional-multipliers-themselves.md#collision-probability-and-exact-dissociation).

Let $`\nu`$ be the law of the pair of sums from this list, using counting measure on $`\mathbb F_p^2`$. Conditional on $`W`$, its squared $`\ell^2`$ norm is $`C_U(W)C_V(W^c)`$. By the triangle inequality followed by Cauchy–Schwarz,

```math
 \|\nu\|_2\le\mathbb E_W\sqrt{C_U(W)C_V(W^c)}
       \le\sqrt{\mathbb E_W C_U(W)\,\mathbb E_W C_V(W^c)} .
```

Choose $`k>2\log p/\log(4/3)`$. Two disjoint lists of this length give independent laws $`\nu_1,\nu_2`$ with $`\|\nu_i\|_2\le p^{-1}\exp(O((\log p)^a))`$. Their convolution has maximum mass at most $`\|\nu_1\|_2\|\nu_2\|_2`$ by Cauchy–Schwarz. Adding the independent remaining bits in $`E`$ preserves that upper bound. This proves (2) for the pair. The graph of an arbitrary predictor has $`p`$ points, proving (1). For two independent draws, conditional on identical $`Z_1`$ values, the probability that the $`Z_{-1}`$ values also match is at most $`p^{-1}\exp(O((\log p)^a))`$, by dividing the joint collision bound by the scalar collision lower bound $`1/p`$.

## Isolating any fixed set of powers

Take $`m`$ divisible by every $`|j|`$ in $`J`$. For each distinct absolute exponent $`r`$, set $`d_r=m/r`$ and define the Ramanujan filter

```math
 Q_r(T)=\sum_{l=0}^{m-1}c_{d_r}(l)T^l,\qquad
 c_d(l)=\sum_{\substack{h\bmod d\\(h,d)=1}}\zeta_d^{hl}.
```

Its coefficients are rational integers, by Galois invariance and integrality. For $`s\in J`$ orthogonality gives $`Q_r(\zeta_m^s)=m`$ if $`|s|=r`$, and zero otherwise. Indeed the order of $`\zeta_m^s`$ is $`m/|s|`$. The identities reduce modulo every prime splitting the fixed cyclotomic field away from $`m`$.

Choose a fixed squarefree $`q`$ coprime to $`m`$ with enough prime factors to encode every integer coefficient of the filters and their negatives. For each divisor $`e\mid q`$ the sum of the primitive $`e`$th roots raised to any $`s\in J`$ is $`\mu(e)`$ by inclusion-exclusion, since $`(s,q)=1`$. There are equally many disjoint strata with sums $`+1`$ and $`-1`$. For each coefficient $`c`$, a union of $`|c|`$ strata of the desired sign encodes $`c`$ in every coordinate, with distinct physical roots.

Require each denominator to be $`b=mq\,u v`$, with $`u`$ dividing the product of the wheel primes coprime to $`mq`$, and $`v`$ coprime to that wheel and $`mq`$. In the source construction use $`y=\zeta_u^j\gamma^{D/b}`$ for $`0\le j<\varphi(u)`$. It still supplies any fixed multiple of $`\log p`$ base labels, since the divisor sum has the unbounded factor $`\prod_{\ell\le z,\,\ell\nmid mq}(2-1/\ell)`$ against only the fixed-wheel sieve factor. Reserve the full set of $`mq`$ phases on each $`y`$ and on $`y^{-1}`$. All are exceptional, since their $`b`$th powers are $`x_0`$ or $`x_0^{-1}`$. Distinct base labels give disjoint phase orbits: at different denominators intersection would force $`x_0^{b-c}=1`$ or $`x_0^{b+c}=1`$, and at one denominator the $`\mu_u`$ phases are in different $`\mu_{mq}`$ cosets. [Construction with a prescribed phase factor](subset-sums-of-the-exceptional-multipliers-themselves.md#the-constant-from-a-finite-set-of-roots-of-unity).

For one base label, apply the filter to its $`\mu_m`$ phases, encoding coefficients with the $`\mu_q`$ phases. There are two binary configurations of this reserved set whose difference is supported only on the coordinates of absolute exponent $`r`$. One may use the empty configuration for one choice. If $`s`$ is the only chosen exponent of that absolute value, the difference is $`m y^s`$ times its coordinate vector. If both signs occur, use the inverse orbit as well, and apply an equal or a negated filter there. The two possible directions are $`e_r+e_{-r}`$ and $`e_r-e_{-r}`$, with respective scalar differences $`m(y^r+y^{-r})`$ and $`m(y^r-y^{-r})`$. The singleton axes and these two axes for each pair form a basis of $`\mathbb F_p^J`$ for large $`p`$. For each direction the scalar values are natively independent across base sites, by the Laurent-exponent proof above with the exponents multiplied by $`r`$. Raising the $`\zeta_u^j`$ to $`s`$ takes a rational basis to another rational basis because $`(u,s)=1`$.

Assign a disjoint sublist of $`k`$ base sites to each direction. Observe for each block whether its independent fair bits exactly match either of its two prescribed configurations, revealing the full configuration when neither matches. The activation probability $`\theta=2^{1-2mq}`$ is positive and fixed, using both orbits including all unused bits. Conditional on this information, every active block contributes one fair bit on its own axis up to a translation. Its masked collision estimate is (3) with $`(1-\theta/2)^k`$ in place of $`(3/4)^k`$. Choose $`k`$ a sufficiently large fixed multiple of $`\log p`$. For one set of all axes the conditional squared $`\ell^2`$ norm factors as the product of these scalar collision probabilities. The axis sublists have independent masks. Convexity of the squared norm therefore gives an unconditional squared norm at most $`p^{-|J|}\exp(O_J((\log p)^a))`$. A second disjoint copy, convolution and Cauchy–Schwarz give (2).

## A predictor criterion for Lehmer

For $`C=1`$, Lehmer is equivalent to the existence of $`\delta,\eta>0`$ such that at a density-one set of primes the best predictor of $`Z_{-1}`$ from $`Z_1`$ succeeds with probability at least $`p^{-1+\eta}`$. Under Lehmer there is a positive support exponent with $`E`$ empty on a density-one set, giving success probability one. Under its failure, (1) contradicts the proposed gain for every $`\delta,\eta>0`$ on a positive lower density of primes. The elementary pair-sum restriction establishes the predictor for words of size two. A gain by a fixed power of $`p`$ on the whole cube remains unproved. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Binary counting criterion](binary-sums-at-power-preimages-of-a-fixed-unit.md).

The same criterion can be stated as a trace bound for a walk on the additive group $`\mathbb F_p^2`$. For each $`x\in E`$ independently include the step $`(x,x^{-1})`$ with probability one half. Apply this walk and its adjoint. The resulting positive operator is diagonal in the additive characters. Its trace equals

```math
 \sum_{\xi,\eta\in\mathbb F_p}\prod_{x\in E}
   \cos^2\!\left(\frac{\pi(\xi x+\eta x^{-1})}{p}\right)
  =p^2\,\Pr[(Z_1,Z_{-1})=(Z'_1,Z'_{-1})],
```

where the primed copy is independent, and any integer representative can be used inside the squared cosine. This follows either from character orthogonality or by taking the Fourier transform of each Bernoulli step. Under failure the trace is at most $`\exp(O((\log p)^a))`$ on the indicated primes, since the collision probability is at most the maximum mass. Under Lehmer it equals $`p^2`$ on a density-one set at a suitable positive support exponent. A lower bound $`p^\eta`$ for this trace for some fixed $`\eta,\delta>0`$ on a density-one set of primes is therefore another equivalent form.
