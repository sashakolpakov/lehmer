# Recovering one binary word from the first powers of a connected multiplier

For a nonzero field element $`x`$ and a fair word $`F(T)=\sum_{i=0}^{N-1}e_iT^i`$ with independent binary digits, observe the tuple
```math
                 (F(x),F(x^2),\ldots,F(x^L)).
```
Its min-entropy is minus the logarithm of the largest probability of any tuple. Fix $`C>0`$, $`0<\epsilon<1`$ and $`n=\lceil C\log p\rceil`$. Let $`k=k(p)\to\infty`$ with $`k\le\sqrt n`$, and put
```math
          D(k)=\left(\frac{\log k}{\log\log k}\right)^3,\qquad
          L=\left\lceil B_\epsilon\sqrt{D(k)}\right\rceil .
```
Suppose $`x`$ has multiplicative order greater than $`\sqrt p`$ in $`\mathbb F_p`$ or in the norm-one group of $`\mathbb F_{p^2}`$, and its graph of minimal signed zero sums on the first $`k`$ positions is connected. At every sufficiently large prime the tuple has min-entropy at least $`(1-\epsilon)N\log2`$ in the following cases.

- At $`N=k`$ an absolute choice of $`B_\epsilon`$ depending only on $`\epsilon`$ suffices.
- At $`N=n`$ the same $`L`$ suffices if the binary sums at $`x`$ on the first $`k`$ sites number at most $`e^{bk}`$, for a sufficiently small fixed $`b=b(C,\epsilon)>0`$.

Thus even at full logarithmic width, each joint fiber contains at most $`2^{\epsilon n}`$ words under the stated support test. The proof counts the distinct irreducible factors encountered by positive powers of one source. Prior joint entropy bounds count factors at distinct power *preimages*. [Graph and short-prefix lifting](connected-binary-relations-in-a-prime-cycle.md#an-unconditional-stopping-bound-under-repeated-squaring) · [Entropy at power preimages](near-full-binary-entropy-at-several-power-preimages.md)

## How frequently a power retains its measure after twisting

Let $`\alpha`$ be a nontorsion algebraic unit with irreducible polynomial $`P`$ whose positive exponents have gcd one. Write $`E=\mathbb Q(\alpha)`$, $`d=[E:\mathbb Q]`$, $`H_j=\log M(\alpha^j)`$, $`H=H_1`$, and put
```math
           H_*=\min_{\xi\in\mu(E)}\log M(\xi\alpha),
```
where $`\mu(E)`$ is the finite group of roots of unity in $`E`$. For every integer $`L\ge1`$, at least $`L/12`$ of the integers $`1\le j\le L`$ satisfy $`H_j\ge jH_*`$. In particular
```math
                 \sum_{j=1}^L H_j\ge \frac{L^2}{288} H_* .             \tag{1}
```
A second bound that will control the largest individual measure needed in the prime-field test is
```math
                 \sum_{j=1}^L H_j\gg HL\log(2L).                       \tag{2}
```

To prove (1) take $`S`$ to be the product of the primes through $`L`$. In the splitting field of $`X^S-\alpha^S`$ over $`\mathbb Q(\alpha^S)`$, the Galois group acts faithfully by affine maps on the labels of $`\alpha\mu_S`$. It has no nonidentity translation. A power of such a translation would give the full orbit $`\alpha\mu_q`$ among the conjugates of $`\alpha`$ for some prime $`q\mid S`$. Applying all conjugations would partition the roots of $`P`$ into full $`\mu_q`$-orbits, contrary to the exponent gcd. Projection onto the slopes is thus injective and the group is abelian. In particular $`E/\mathbb Q(\alpha^S)`$ is Galois. Let $`G`$ denote this latter group. The ratios $`g\alpha/\alpha`$ for $`g\in G`$ generate $`\mu_v\subset E`$ for some squarefree $`v\mid S`$. [Affine Galois action under powering](how-far-small-binary-supports-can-recur-under-smooth-powers.md#degree-loss-under-powering)

Identify $`\mu_v`$ with a product of additive lines $`\mathbb F_q`$ for $`q\mid v`$. In these coordinates each $`g`$ acts on $`\alpha\mu_v`$ by affine permutations and the element $`\alpha`$ has coordinates zero. In each coordinate where some slope differs from one, that affine map has a unique fixed point. Every element of $`G`$ fixes that point because the maps commute. Let $`R`$ denote the remaining primes, where every slope equals one. Multiply $`\alpha`$ by a root of unity from $`\mu_v`$ to put its coordinates at the chosen fixed points outside $`R`$ and at zero on $`R`$. For the resulting unit $`\beta`$, the ratios $`g\beta/\beta`$ are recorded by a homomorphism
```math
                      \psi:G\longrightarrow\prod_{q\in R}\mathbb F_q .
```
Each coordinate projection is onto by the definition of $`v`$. The image order is divisible by each distinct $`q\in R`$, so the image is the whole product. Its kernel $`K`$ fixes $`\beta`$, giving $`[\mathbb Q(\beta):\mathbb Q]\le d/|K|`$. The absolute logarithmic height is unchanged by the twist, hence $`H/|K|\ge\log M(\beta)\ge H_*`$.

For each $`q\in R`$ choose an element $`g_q`$ of the Sylow $`q`$-subgroup of $`G`$ with nonzero translation at $`q`$. It has zero translation at every other prime in $`R`$, by its prime-power order. It must also move the zero point at some coordinate $`\ell(q)\notin R`$. Otherwise its powers put all of $`\alpha\mu_q`$ among the conjugates. Its nontrivial action at $`\ell(q)\ne q`$ has a slope of order divisible by $`q`$, since a pure translation there would have order $`\ell(q)`$. In particular $`\ell(q)>q`$.

For squarefree $`j\le L`$ put $`r_j=[E:\mathbb Q(\alpha^j)]`$, the size of the subgroup of $`G`$ fixing $`\alpha^j`$. If $`r_j`$ does not divide $`|K|`$, it has higher valuation at some $`q\in R`$ and so contains the entire $`q`$-part of $`|G|`$. Since $`G`$ is abelian its subgroup fixing $`\alpha^j`$ then contains the full Sylow $`q`$-subgroup. In particular it contains $`g_q`$. The order of $`g_q\alpha/\alpha`$ is divisible by $`q\ell(q)`$, which forces $`q\ell(q)\mid j`$. Thus every squarefree $`j`$ avoiding these products has $`r_j\mid |K|`$ and $`H_j=jH/r_j\ge jH_*`$.

The excluded fraction through $`L`$ is at most
```math
                  \sum_{q\ \mathrm{prime}}q^{-2}
                  +\sum_{q\in R}\frac1{q\ell(q)}
                  \le \frac12+\frac5{12}.
```
For the first sum, bound the odd prime terms by $`\sum_{i\ge1}1/((2i)(2i+2))=1/4`$ and add $`1/4`$ at two. For the second sum, use $`\ell(q)\ge q+1`$ and the same odd bound, now adding $`1/6`$ at two. At least $`L/12`$ indices remain and their sum is at least $`L^2/288`$. This proves (1). For (2), the degree loss at $`2^a`$ is at most two for $`a\ge1`$ by the affine degree lemma. Therefore $`H_{2^a}\ge 2^{a-1}H`$. Raising any algebraic unit to another positive power cannot decrease its logarithmic Mahler measure, since the binomial degree bound makes the degree loss at most the exponent. For each $`2^a\le L/2`$, at least $`L/(4\cdot2^a)`$ indices have exact two-adic valuation $`a`$. Summing the contributions proves (2), adjusting the absolute constant for small $`L`$. [Dyadic degree bound](how-far-small-binary-supports-can-recur-under-smooth-powers.md#degree-loss-under-powering)

## Transferring a joint word to the prime

Let $`P_j`$ be the minimal polynomial of $`\alpha^j`$. The $`P_j`$ are distinct because their roots have different positive absolute logarithmic heights. Joint native equality through coordinate $`m`$ is therefore exactly divisibility of the signed word difference by $`\prod_{j=1}^m P_j`$. At every word length $`N`$, the binary atom bound gives joint min-entropy at least
```math
 N I(W_m),\qquad W_m=\sum_{j=1}^m H_j,\qquad
 I(w)=\sqrt{1-e^{-2w}}\,\mathrm{arctanh}\sqrt{1-e^{-2w}}-w .
```
Here $`I`$ increases from zero to $`\log2`$. Choose a fixed $`w_\epsilon`$ with $`I(w_\epsilon)>(1-\epsilon)\log2`$. [Finite word estimate for products](near-full-binary-entropy-at-several-power-preimages.md#why-the-masses-of-the-factors-add)

For the given $`x`$, the short connected graph supplies a signed relation and therefore a marked irreducible unit polynomial $`P`$ of degree $`d<k`$ with $`H\le\tfrac12\log k`$. Its root $`\alpha`$ reduces to $`x`$. The order cutoff excludes cyclotomic factors. Every nonzero signed word of width $`k`$ at $`\alpha`$ has absolute norm at most $`k^d e^{kH}<p`$, so the entire short equality pattern transfers to $`x`$. If $`P`$ were a polynomial in $`X^q`$ for a prime $`q`$, independence over $`\mathbb Q(\alpha^q)`$ would split every short signed return by exponents modulo $`q`$, contradicting connectivity. All hypotheses of (1) apply. Each torsion twist in $`E`$ has degree at most $`k`$ and is nontorsion, so Dobrowolski's theorem gives $`H_*\ge c/D(k)`$ with an absolute $`c>0`$, also covering bounded degrees. Choose $`B_\epsilon`$ so (1) gives $`W_L\ge w_\epsilon`$. At each $`j\le L`$ the log absolute norm of a nonzero signed difference at width $`k`$ is at most $`d\log k+k jH=o(\log p)`$. Hence every short joint equality transfers and proves the first conclusion. [Short-prefix degree and measure bounds](binary-subset-sums-at-square-powers-of-a-connected-multiplier.md#the-degree-that-survives-a-square) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For full width put $`\lambda=1/(4C)`$ and take $`H_0\in(0,\lambda/4)`$ sufficiently small in terms of $`C,\epsilon`$. By the same short exact transfer, the observed support bound implies $`I(H)\le b`$. Choosing $`b\le I(H_0)`$ ensures $`H\le H_0`$. Retain only the first
```math
                    m=\min\{L,\lfloor\lambda/H\rfloor\}
```
coordinates. If $`m=L`$, then $`W_m\ge w_\epsilon`$ by (1). Otherwise (2) gives $`W_m\gg \lambda\log(\lambda/(2H_0))`$, greater than $`w_\epsilon`$ by the choice of $`H_0`$. For every retained coordinate $`j`$ we have $`H_j\le jH\le\lambda`$. In the field of $`\alpha^j`$ the log norm of any nonzero signed word difference is at most $`d\log n+nH_j<\log p`$ at all sufficiently large primes. Thus equalities of retained tuples transfer exactly at full width. Observing the remaining coordinates can only lower the largest atom.

For a power-reduced source, meaning $`\mathbb Q(\alpha^j)=E`$ for all $`j`$, the native mass is exactly $`W_L=HL(L+1)/2`$. For each fixed source and packet the separate native lattice bounds give
```math
 \limsup_{N\to\infty}\frac1N\log
   \#\{(F(\alpha),\ldots,F(\alpha^L)):F\text{ a binary word of width }N\}
    \le \min\{\log2,HL(L+1)/2\}.
```
Consequently along any such family with $`H\to0`$, a fixed positive joint rate at every length requires $`L\gg1/\sqrt H`$, and this radius suffices natively by the atom bound. Near-full joint recovery yields an individual coordinate of entropy at least $`(1-\epsilon)N\log2/L`$ by Shannon subadditivity. A uniform positive individual rate would be stronger and remains open. [Native lattice bound](near-full-binary-entropy-at-several-power-preimages.md#why-the-masses-of-the-factors-add)

## A common phase for one scalar trace polynomial

Write $`C_j(y+y^{-1})=y^j+y^{-j}`$ and set $`D_L=\sum_{j=1}^L C_j`$. For a phase $`s`$ consider the binary subset sums in $`\mathbb F_p`$ of the single list
```math
       D_L(x^{s+i}+x^{-(s+i)}),\qquad 0\le i\lt N .
```
For the full-width hypotheses above, a fraction $`1-o(1)`$ of the integers $`0\le s<p`$ give at least
```math
        \exp\bigl(\min\{(1-\epsilon)n\log2,\log\mathop{\mathrm{ord}}(x)\}
                        -o(\log p)\bigr)
```
distinct scalar sums, **simultaneously** for every eligible $`x`$ in both groups. At short width $`N=k`$, outside a fraction $`p^{-1/2+o(1)}`$ of the same phases, any two words with distinct joint tuples also have distinct scalar sums, simultaneously over the connected sources. No small-support ceiling is needed at this width.

Indeed for a pair of words with difference $`U`$ the scalar difference is the value at $`a=x^s`$ of
```math
                \sum_{j=1}^L \bigl(a^j U(x^j)+a^{-j}U(x^{-j})\bigr).
```
If the positive-power tuples differ, this gives a nonzero polynomial of degree at most $`2L`$ after multiplication by $`a^L`$. For uniform $`0\le s<p`$, each phase value in the group generated by $`x`$ occurs with probability at most $`1/\mathop{\mathrm{ord}}(x)+1/p`$. Thus the mean probability of collision between two independent fair words with distinct tuples is $`O(L/\mathop{\mathrm{ord}}(x))`$, counting this as an unconditioned event. The number of connected sources in each group is at most $`k3^k`$, by counting the roots of all nonzero short signed returns. Markov's inequality with multiplier $`\exp((\log p)^{3/4})`$ and a union bound control these extra collisions at once for all sources. The probability that the two tuples agree is at most their largest atom. The reciprocal of the total collision probability bounds the scalar support size from below. At short width one can instead take the union over all $`4^k`$ ordered word pairs to obtain the stated exact separation.

For sharp estimates of the normalized cost over many powers with a prescribed prime factorization, see the [power-cost formula](when-several-prime-powers-of-a-small-binary-support-fail-to-expand.md#the-exact-normalized-cost-of-testing-finitely-many-powers).
