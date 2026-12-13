# Arbitrarily slowly growing sets of prime strides recover nearly all binary information

Let $`m=\lceil\log_2 p\rceil`$. Choose any integer $`k=k(m)\to\infty`$ with $`k\le (\ln m)/(100\ln\ln m)`$. Select $`k-1`$ distinct primes between $`k^6`$ and $`2k^6`$, let $`F`$ be their product, and let $`q_0`$ be the first prime strictly greater than $`m/F`$. Denote the resulting set of $`k`$ primes by $`J`$ and put $`D=q_0F`$. The prime number theorem supplies enough small primes. For all sufficiently large $`m`$,

```math
                  F\le m^{0.07},\qquad m\lt D<2m,\qquad q_0>m^{0.93}.
```

Indeed $`\ln F\le k\ln(2k^6)\le0.07\ln m`$, and Bertrand's postulate applies to $`\lfloor m/F\rfloor`$.

Choose a binary word $`U(T)=\sum_{j=0}^{m-1}\epsilon_jT^j`$ with fair independent digits. On a density-one set of primes, for **every** $`w\in\mathbb F_p^\times`$ with order greater than $`\sqrt p`$, the tuple $`(U(w^q))_{q\in J}`$ has collision probability at most $`p^{-1+o(1)}`$. In particular its support has size $`p^{1-o(1)}`$, and its Shannon entropy is $`(1-o(1))\ln p`$. A single prime set works for all the allowed small-prime choices, even if they are made after seeing $`p`$ and $`w`$. The little-oh tends to zero whenever $`k\to\infty`$, with no further lower rate of growth.

For any prescribed choices depending only on $`m`$, the same $`J`$ permits centers at which **every individual reading** has exponent arbitrarily close to the infimum $`\sigma`$ of the native binary growth rates of nontorsion algebraic units. These centers exist on a positive proportion of every sufficiently large dyadic interval. Thus almost complete recovery by the common word does not give a fixed positive lower bound on any individual exponent. [Two- and three-stride comparisons](when-two-or-three-prime-strides-distinguish-the-same-binary-words.md) · [The construction at all divisor strides](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#a-construction-giving-the-complete-list-of-growth-rates)

## A common complex root for each modular collision

Work on $`X=2^{m-1}<p\le2X`$. Let $`V`$ be the difference of two independent fair words. If it is nonzero, remove its initial zero coefficients and normalize its leading sign. A nonconstant trimmed $`V`$ is monic with unit constant and $`\ln M(V)\le(\ln m)/2`$ by the coefficient $`\ell^2`$ bound on Mahler measure. Take the product of the **distinct** monic irreducible factors of $`\prod_{a=1}^{2m}V(T^a)`$ and call it $`S`$. Its degree is $`N=O(m^3)`$ and $`\ln M(S)=O(m\ln m)`$. The Vandermonde determinant gives $`\ln|\mathop{\mathrm{disc}}S|\le N\ln N+2(N-1)\ln M(S)`$. At most $`O(m^3\ln m)`$ dyadic primes divide it. A constant trimmed difference has no roots.

Let $`E_p`$ be the probability that the difference is nonconstant after trimming and the discriminant is divisible by $`p`$. Averaging the preceding count gives $`\sum_p E_p=O(m^3\ln m)`$. Outside $`o(X/\ln X)`$ primes we therefore have $`E_p\le m^6/X`$. At a collision outside this event fix a place over $`p`$ in the splitting field. All roots of $`S`$ have distinct reductions, so there is a single $`\theta`$ reducing to $`w`$ at which $`V(\theta^q)=0`$ for all $`q\in J`$. Any root of unity among these roots has order at most $`2N^2<\sqrt p`$ for large $`p`$, since $`\varphi(n)^2\ge n/2`$. Thus $`\theta`$ is a nontorsion algebraic unit. The lift may depend on the word difference. [Discriminant argument for simultaneous roots](when-two-or-three-prime-strides-distinguish-the-same-binary-words.md#transferring-all-the-roots-of-a-single-word-difference)

## Bounding the degree of the common power

Put $`\gamma=\theta^D`$, $`K=\mathbb Q(\gamma)`$, $`d=[K:\mathbb Q]`$ and $`\beta_q=\theta^q`$. Write $`H(z)=\ln M(z)= [\mathbb Q(z):\mathbb Q]h(z)`$, where $`h`$ is the absolute logarithmic Weil height. Each $`\beta_q`$ has degree less than $`m`$ and $`H(\beta_q)\le(\ln m)/2`$, because its minimal polynomial divides $`V`$. The field $`\mathbb Q(\beta_q)`$ contains $`K`$. For $`b_q=D/q`$, set $`e_q=[\mathbb Q(\beta_q):K]`$ and $`u_q=N_{\mathbb Q(\beta_q)/K}(\beta_q)`$. Then $`u_q^{b_q}=\gamma^{e_q}`$, $`h(u_q)=e_q h(\beta_q)`$ and $`e_q\le b_q`$.

Use brackets for classes in the free abelian group of units of $`K`$ modulo torsion. If $`q`$ divides $`[\gamma]`$, the equality $`b_q[u_q]=e_q[\gamma]`$ and $`(q,b_q)=1`$ imply that $`[u_q]=q[\lambda]`$ for a nontorsion unit $`\lambda\in K`$. Consequently

```math
                    H(\lambda)\le d h(u_q)/q=H(\beta_q)/q.               \tag{1}
```

Dobrowolski's theorem, together with finiteness in bounded degree, gives $`H(\lambda)\gg(\ln(2d))^{-3}`$. First apply (1) at $`q=q_0`$ using $`d<m`$. Its right side is at most $`(\ln m)/(2q_0)`$, so $`q_0`$ cannot divide $`[\gamma]`$. Now take any small $`q\in J`$. As $`q_0\mid b_q`$, reduction of the same norm equality modulo $`q_0`$ implies $`q_0\mid e_q`$. Hence

```math
         d\lt m/q_0\lt F,\qquad H(\gamma)=F H(\beta_{q_0})/e_{q_0}
                                                    \le(F/2)\ln m.         \tag{2}
```

These conclusions apply to every possible native lift. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## The sum of the logarithmic Mahler measures grows

If any $`H(\beta_q)\ge k`$, the sum is at least $`k`$. Otherwise all of them are smaller than $`k`$. At every selected $`q`$, (1) would now give $`H(\lambda)\le k^{-5}`$. This contradicts the degree bound in (2) and Dobrowolski for sufficiently large $`k`$, since $`\ln(2F)=O(k\ln(2k))`$. Thus no prime factor of $`D`$ divides $`[\gamma]`$. Reducing $`b_q[u_q]=e_q[\gamma]`$ modulo each prime factor of $`b_q`$ and using squarefreeness gives $`b_q\mid e_q`$, hence $`e_q=b_q`$.

It follows that $`H(\beta_q)=H(\gamma)`$ for each $`q`$. Taking a smallest selected prime also gives $`d<m/b_q<q\le2k^6`$. A second application of Dobrowolski yields, in both alternatives, the uniform bound

```math
                  \sum_{q\in J} H(\beta_q)
                        \ge L_k= c k/(\ln(2k))^3 \longrightarrow\infty   \tag{3}
```

for some absolute positive $`c`$. Even when some $`H(\beta_q)\ge k`$, all the minimal polynomials $`P_q`$ of the $`\beta_q`$ are distinct. Their roots have absolute logarithmic Weil heights $`q h(\theta)`$, which differ since $`\theta`$ is nontorsion. Thus $`\ln M(\prod_{q\in J}P_q)`$ is exactly the sum in (3), and vanishing at all $`\beta_q`$ means divisibility by this product.

## Counting the possible lifts and their binary collisions

By (2), a monic minimal polynomial of $`\gamma`$ has degree less than $`F`$ and all coefficients bounded by $`2^F\exp((F/2)\ln m)`$, by the elementary symmetric function formula. Counting integer coefficient choices and roots gives at most $`\exp(O(F^2\ln m))`$ possibilities for $`\gamma`$. Each admits at most $`D\le2m`$ choices for $`\theta`$. Consequently there are $`\exp(o(m))`$ possible lifts, uniformly for the allowed packets. For each packet keep only those candidates satisfying (3) and the distinctness just proved. This finite list includes every common root that can arise from a nonconstant word difference outside its discriminant event.

For any candidate on this list put $`G=\prod_{q\in J}P_q`$. The largest probability of any one residue of a fair width-$`m`$ word modulo a monic integral unit polynomial $`G`$ is at most $`\exp(-m I(\ln M(G)))`$, where

```math
 I(u)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],\qquad
                       v=\sqrt{1-e^{-2u}} .
```

The function increases to $`\ln2`$. The fair collision probability modulo $`G`$ is bounded by its largest word probability. Applying the result to the original, untrimmed difference is legitimate because its removed monomial is a unit modulo $`G`$. Summing over the listed candidates, and then including identical words and the discriminant event, bounds the modular collision probability by

```math
       2^{-m}+m^6/X+
       \exp\big(O(F^2\ln m+\ln m)-m I(L_k)\big)=p^{-1+o(1)} .
```

The error terms are uniform, since $`F^2\ln m=o(m)`$ and $`I(L_k)\to\ln2`$. Cauchy–Schwarz gives the support bound. Shannon entropy is at least the negative log collision probability and at most $`m\ln2`$. [Native maximum-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Finally $`\min_{q\mid D}q\to\infty`$ and $`\sum_{q\mid D}1/q\le k/k^6+1/q_0=o(1)`$. Together with $`m\lt D<2m`$, these verify all hypotheses of the fixed-source divisor-stride construction. For any fixed nontorsion unit $`\alpha`$ it supplies centers where each of the $`k`$ marginal supports has size $`p^{s(\alpha)+o(1)}`$, uniformly in the selected prime divisor, while the joint collision estimate above holds. Taking fixed $`\alpha`$ with $`s(\alpha)<\sigma+\epsilon`$ gives the asserted marginal examples. [Exact marginal rates at the divisor strides](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#a-construction-giving-the-complete-list-of-growth-rates)

## How many small probes can be omitted

One can retain $`q_0`$ and omit any $`j=o(k^{1/3}/\ln(2k))`$ small primes, with the same conclusion $`p^{1-o(1)}`$. Write $`F'`$ for the product of the remaining small primes, use $`D'=q_0F'`$, and set $`\gamma=\theta^{D'}`$. The same argument at $`q_0`$ and any remaining small prime still gives $`d\lt m/q_0\lt F`$, and $`H(\gamma)\le(F'/2)\ln m`$. Thus the previous count of possible lifts still applies. If each retained reading has $`H(\beta_q)<k`$, none of the primes dividing $`D'`$ divides $`[\gamma]`$ and again $`e_q=D'/q`$. Now the smallest retained prime gives

```math
            d \lt mq/D' \le 2k^6 F/F' \le (2k^6)^{j+1}.
```

The sum of the $`k-j`$ measures is therefore at least $`c(k-j)/((j+1)\ln(2k))^3\to\infty`$. If one measure is at least $`k`$, the sum diverges directly. The discriminant event already handles all these probe choices simultaneously.

## The information lost by any bounded selection of probes

On a positive proportion of every large dyad, no fixed number of probes from the prescribed packet recovers a support of size $`p^{1-o(1)}`$. This holds simultaneously for every selection, even if it depends on the center. Use the fixed-source construction with the golden ratio and its relation $`W(T)=T^2-T-1`$. More generally take any fixed source $`\alpha`$ with a signed relation $`W`$ of degree $`L`$ and weight $`h`$, the number of nonzero coefficients. This includes any source with $`s(\alpha)<1`$, since some two binary words must then agree. In particular one can impose the near-minimal marginal rates above at the same centers.

At the constructed centers, $`w^D`$ is the reduction of $`\alpha`$. For a nonempty selection $`T\subseteq J`$ of size $`t`$ form

```math
       Z(X)=\prod_{q\in T}W(X^{D/q}),\qquad
       n=\deg Z=LD\sum_{q\in T}1/q=o(m),\qquad b=h^t .
```

All exponents in this product occur once for large $`k`$. In fact, reducing a sum of local exponents $`\sum i_qD/q`$ modulo $`q`$ determines $`i_q`$ because $`0\le i_q\le L<q`$. Thus $`Z`$ is signed with support $`S`$ of size $`b`$. It vanishes at every $`w^q`$ in the selection. The degree estimate is uniform even for $`t=k`$.

Write $`Y_T`$ for the number of joint readings from this selection. In each class take the lexicographically least word and draw uniformly from those $`Y_T`$ representatives. On every shifted support $`S+i`$, $`0\le i<m-n`$, one of the $`2^b`$ patterns is absent. Indeed the assignments given by the positive and negative coefficients of $`Z`$ have the same reading, and the larger one can always be replaced by the smaller one while leaving all other positions untouched. Each position belongs to at most $`b`$ shifts. Add singleton position sets, with repetitions, until each position is covered exactly $`b`$ times. The sum of the entropies of the restrictions to this cover is at least $`b\ln Y_T`$ by the chain rule in the fixed position order, since conditioning on all earlier sites only reduces the entropy at each covered site. There are $`m-n`$ shifted restrictions, each of entropy at most $`\ln(2^b-1)`$, and $`bm-b(m-n)`$ singleton restrictions of entropy at most $`\ln2`$. Consequently

```math
               Y_T\le2^m(1-2^{-b})^{(m-n)/b}.                            \tag{4}
```

For any fixed $`t_0`$ this gives a constant $`c_{t_0,\alpha}>0`$ such that $`Y_T\le p^{1-c_{t_0,\alpha}}`$ simultaneously for every selection of at most $`t_0`$ probes, for all sufficiently large selected primes. Thus the divergence in the number of probes is necessary to guarantee exponent one on these packets. With the golden ratio, $`b=3^t`$. Whenever $`3^t\le(1-\epsilon)\log_2 m`$ for fixed $`0<\epsilon<1`$, (4) gives $`Y_T\le2^m\exp(-c m^\epsilon/\ln m)`$ for large $`m`$. One may even choose $`k\to\infty`$ sufficiently slowly that this applies to the **entire** packet. A uniform lower bound $`p/(\ln p)^C`$ for fixed $`C`$ therefore fails in the range where the exponent-one theorem holds.
