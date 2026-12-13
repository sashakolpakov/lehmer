# How much fair entropy accumulates in the doublings before the Mahler width

Let $`p`$ be prime, $`Q=\ln p`$, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order greater than $`2n^2`$. Write $`h_t`$ for the Shannon entropy in nats of the sum of independent fair bits on the first $`t`$ powers of $`x`$, starting at $`1`$. For a mask $`U`$ write $`E_x(U)`$ for minus the logarithm of the collision probability of two independent fair words supported on $`U`$.

Let $`f=f(n)\to\infty`$, with $`f\le (\ln n)^C`$ for a fixed $`C`$. Assume the logarithmic Mahler measure of every nontorsion algebraic unit of degree at most $`n`$ is at least $`(1-o(1))/f`$. Unconditionally one may take $`f=(\ln n/\ln\ln n)^3/A`$ for any fixed $`0<A<9/4`$. If the degree-$`n`$ minimum $`L(n)`$ tends to zero, one may take $`f=1/L(n)`$. Put $`\ell=\ln\ln f`$ and $`b=\ln\ell`$. For any fixed $`\beta>-1`$ and integer widths satisfying $`\ln(W/(nf))=(\beta+o(1))b`$, at **every sufficiently large prime**, uniformly in the eligible multiplier,

```math
 \frac{h_W}{Q}\ge\left(\frac{1+\beta}{8}-o(1)\right)\frac b\ell .       \tag{1}
```

In particular $`W=\lfloor nf\rfloor`$ gives a lower bound with coefficient $`1/8`$. The estimate uses the entropy gained between successive widths even when the corresponding congruence lattices have no slopes above the chosen cutoff. The earlier single-width largest-atom estimate at $`nf`$ gives a lower bound of order $`Q/\ln f`$. Summing the earlier single-bit estimate already improves this to order $`Q\ln\ln f/\ln f`$ when $`f`$ is comparable to the Dobrowolski scale. [Long-word lower bounds and Louboutin's constant](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md) · [Earlier single-bit estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md)

## Entropy on the last dyadic widths

Use the filtration of the index-$`p`$ integer evaluation lattice at slope cutoff $`w=b`$. Let $`k_t`$ be the codimension of its span through slopes at most $`w`$. Then $`k_t\le Q/w`$. For $`t\gg Q`$ the low span is nonzero, and these codimensions cannot increase as the width increases. Set

```math
                  t_0=\left\lceil nf\, b^2/\ell\right\rceil .
```

Suppose $`k_t>0`$ at some $`t_0\le t\le W`$. There are consecutive equal positive codimensions at widths $`u,u+1`$ with $`t-O(Q/w)\le u<t`$. Indeed the codimensions are positive throughout this earlier interval, and there are more widths than possible strict decreases. The low span at $`u`$ consists of the multiples of a primitive polynomial of degree at most $`Q/w`$ marked at $`x`$. For a signed difference of independent fair words at width $`u`$, its probability of evaluating to zero modulo $`p`$ is at most its probability of zero projection off the low span times

```math
       \exp\!\left(O\big((Q/w)\exp[-c\exp(2w)]\big)\right),
```

with $`c>0`$ absolute. If the zero projection forces the zero word, that probability is $`2^{-u}`$. Otherwise a marked irreducible factor of the primitive polynomial divides a nonzero signed word. A monomial factor cannot be marked since $`x\ne0`$, so the factor is a monic unit polynomial up to sign. A cyclotomic factor of conductor $`v`$ would have $`\mathop{\mathrm{ord}}_p(x)\mid v`$ and $`\varphi(v)\ge\sqrt{v/2}>n`$, whereas its degree is at most $`Q/w<n`$. The factor thus has log Mahler measure $`H\ge(1-o(1))/f`$. Its native maximum atom at width $`u`$ is bounded by $`e^{-uI(H)}`$, where $`I`$ is increasing and $`I(H)/H\to1`$ as $`H\downarrow0`$. The native collision probability is bounded by this maximum atom. A zero projection forces a native collision. As $`h_t`$ is at least the collision entropy at $`u`$, this proves

```math
 h_t\ge (1-o(1))t/f
             - O\big((Q/w)\exp[-c\exp(2w)]\big)
        \gg Q b^2/\ell .                                                  \tag{2}
```

Here $`u/t\to1`$ and $`e^{2w}=\ell^2`$. Thus (2) alone suffices for (1). [Filtration and projected collision estimate, equations (4)–(5)](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#a-long-prefix-at-one-prime)

At any remaining width $`t`$ one has $`k_t=0`$. On $`t\le nf^2`$, the truncated Gaussian digit estimate gives

```math
 Q-o(Q)\le h_t+8(j-1)(h_{2t}-h_t),
       \qquad j\le\frac{w+\ln\ln f+O(1)}{\ln2}.                       \tag{3}
```

The inputs to (3) are a wide digit with a distribution whose endpoint has entropy $`Q-o(Q)`$, fair individual binary digit planes, and an entropy bound for summing the planes with their actual dependence. The bit-plane comparison costs at most four times the entropy increase under addition of an independent copy per extra plane. This increase is at most twice the increase from width $`t`$ to $`2t`$. All errors in (3) are uniform over the widths used here. [Truncated Gaussian digits and the coupled-plane inequality](truncated-gaussian-digits-and-fair-subset-sums-in-a-prime-cycle.md)

If $`h_W\ge Q\sqrt{b/\ell}`$, (1) follows immediately. Otherwise $`h_t=o(Q)`$ uniformly through $`W`$. Apply (3) at $`t=2^it_0`$ for every $`i\ge0`$ with $`2t\le W`$. Each such doubling adds at least $`(1-o(1))Q\ln2/(8\ell)`$ since $`w=o(\ell)`$. The number of doublings is

```math
       \left\lfloor\log_2(W/t_0)\right\rfloor
          =\frac{(1+\beta+o(1))b}{\ln2},
```

using $`\ln(W/t_0)=(1+\beta+o(1))b-2\ln b`$. Summing these increases proves (1).

## Every mask and independent choices in prescribed rows

In the same range, every nonempty $`U\subseteq[0,W)`$ satisfies

```math
 E_x(U)\ge\left(\frac{1+\beta}{16}-o(1)\right)
                         \frac{|U|}{W}\frac{Qb}{\ell}.                    \tag{4}
```

Indeed at every comparison width $`V`$ the Shannon translate-covering bound and the fair-bit collision inequality give $`E_x(U)\ge |U| h_V/[2(V+W-1)]`$. Choose $`V=\lfloor W/b^2\rfloor`$. Since $`\ln b=o(b)`$, this shorter comparison still satisfies the hypothesis of (1) with the same $`\beta`$, while $`V/W\to0`$. This removes the extra factor of two that taking $`V=W`$ would give. [Fair collision entropy on arbitrary masks, equation (1)](../2026-12-09/fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)

For a concrete consequence let $`W=nr(r+1)/2`$ be in the stated range. In each of the consecutive prescribed rows of lengths $`n,2n,\ldots,rn`$ there are ordinary binary alphabets $`B_i`$ with jointly injective addition at $`x`$ and

```math
 \ln|B_i|\ge\left(\frac{1+\beta}{32}-o(1)\right)
                         \frac{in}{W}\frac{Qb}{\ell}\qquad(1\le i\le r).
                                                                         \tag{5}
```

This gives one product of independently selectable alphabets of total log size at least $`((1+\beta)/32-o(1))Qb/\ell`$ inside a single ordinary sum. The same result holds for any partition of the $`W`$ sites into masks of these cardinalities, with the alphabets chosen after the masks.

Here is the finite deletion estimate behind (5). Let $`\rho_T`$ be the probability that two independent sums on rows in a nonempty index set $`T`$ agree. Independently sample $`2K_i`$ ordinary fair words with replacement in row $`i`$. A collision can be specified by its changed row set $`T`$ and an ordered pair of distinct labels on each of those rows. The expected number of named collisions of this type is at most $`\rho_T\prod_{i\in T}(2K_i)^2`$. Charge a collision to a row of largest $`K_i`$ among its changed rows and delete one of the two labels there. If

```math
          \sum_{T\ne\varnothing}
             \frac{\rho_T\prod_{i\in T}(2K_i)^2}
                  {\max_{i\in T}K_i}<1,                                \tag{6}
```

some sample has fewer than $`K_i`$ charged collisions in each row. After all deletions at least $`K_i`$ labels remain there, and every tuple has a distinct value. A duplicate word among the surviving labels would itself give a collision changing only one row. [Deleting in the last changed row for the native infinite construction](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

To apply (6), use any lower rate $`v`$ in (4), so $`-\ln\rho_T\ge vn\sum_{i\in T}i`$. Set $`K_i=\lfloor\exp[(1-\delta)vn i(r+1)/(2r)]\rfloor`$. If $`m=\max T`$, then $`\sum_{i\in T}i\le m(r+1)/2`$. Therefore $`2\sum_{i\in T}i-m\le[2r/(r+1)]\sum_{i\in T}i`$. The left side of (6) is bounded by $`2\prod_{i=1}^r(1+4e^{-\delta vn i})-2`$. Since $`vn\to\infty`$ uniformly here by the polylogarithmic upper bound on $`f`$, take $`\delta\to0`$ with $`\delta vn\to\infty`$. This proves (5), with a finite proportional-rate factor $`(r+1)/(2r)`$ before passing to the limit $`r\to\infty`$.
