# One sparse integer increment in the original prime cycle

## A fixed integer shift

Let $p$ have $n$ bits and be prime. Take $x\ne2$ of order at least $n$ modulo $p$. For a nonnegative integer $B$ let $`F_x(B)`$ denote its ordinary binary digits read at $x$ modulo $p$, including the leading digit. Choose integers $q\ge2$, $k\ge1$, $qk\le n$. Define

~~~math
 \begin{aligned}
     s&=1+2^q+\cdots+2^{(k-1)q},
     \\ U&=\max_{z\in\mathbb F_p}\#\{0\le B<2^n:
                               F_x(B+s)-F_x(B)=z\},
     \\ A&=\ln(2^n/U).
 \end{aligned}
~~~

Add as integers, retaining any overflow. At $x=2$ the increment would be constant.

**Theorem.** Prescribe any sequence of primes $q=q(n)\to\infty$ and any integers $k=k(n)\to\infty$ with $qk\le n$. Uniform exponential growth of ordinary subset sums of the first $n$ powers at every eligible $p,x$ is equivalent to the existence of $c>0$ such that

~~~math
                         \boxed{U\le 2^n e^{-ck}}                    \tag{1}
~~~

for every such input at all sufficiently large $n$. It suffices to prove this at orders in $(\sqrt p,(p-1)/2]$ on a proportion tending to one of the primes along arbitrarily large bit lengths. In particular the number of ones of this **single prescribed shift** can tend to infinity arbitrarily slowly. The constant in (1) is open. A [separate test on square arrays](#a-square-array-at-a-single-bit-length) uses $n=k^2$ and $q=k$ for every integer $k$, with matching first-order bounds at most dyadic sizes under failure.

Here are unconditional bounds with **no primality condition on the spacing**. Write $h(k)$ for the least positive log Mahler measure among algebraic units of degree at most $k$, for $k\ge2$, and put

~~~math
                    W_k=(\ln\ln k/\ln k)^3 .
~~~

Uniformly as $k\to\infty$,

~~~math
 \boxed{\displaystyle
     A\ge (9/4-o(1))k W_k\min\{q,\log_2(1/W_k)\}.}                   \tag{2}
~~~

If $h(k)\to0$, we have more precisely

~~~math
       A\ge(1-o(1)) k h(k)\min\{q,\log_2(1/h(k))\}.                 \tag{3}
~~~

The extra factor for widely separated ones is asymptotic to $`3\log_2\ln k`$ in (2). The proof works even when taking a power lowers the degree. We also give examples under failure with a matching logarithmic multiplier on the log measure of the unit used.

## A finite estimate using only ordinary sums

Put $y=x^q$ and

~~~math
  S(J)=\ln\left|\sum_{i\in J}\{0,x^i\}\right|,
  \quad J_b=\{qj+i:0\le j\lt k,\ 0\le i\lt b\},\quad
  g=S(J_1)/k,\quad b=\min\{q,\lceil\log_2(1/g)\rceil\}.
~~~

Here $`0<g\le\ln2`$ and the order of $y$ is at least $k$. With absolute constants at every input,

~~~math
                       \boxed{A\asymp S(J_b).}                      \tag{4}
~~~

Indeed binary addition gives

~~~math
      F_x(B+s)-F_x(B)=F_x(s)+(x-2)\sum_{i\lt n}c_{i+1}x^i ,
~~~

where $`c_i`$ is the incoming carry. Require that in each of the $k$ blocks the first $b$ bits of $B$ are not all ones. The probability is $(1-2^{-b})^k$ and the possible carry sums then number at most $`\exp(S(J_b))`$. When $b=q$ we can instead require only that the last bit of the last block be zero. This prevents any carry into the remaining unmarked tail because $q\ge2$. Thus

~~~math
              A\le S(J_b)+
              \begin{cases}
              2k\,2^{-b}& b\lt q,
              \\ \ln2 & b=q.
              \end{cases}                                         \tag{5}
~~~

This proves the upper bound since $`S(J_b)\ge kg\ge\ln2`$.

For the lower bound use the [carry comparison (2)](the-largest-atom-of-a-binary-carry-sum.md#a-comparison-with-independently-sampled-positions) with $`v_i=x^i`$. It bounds $A$ below by a constant times the expected log support on the independently sampled set with probabilities $`p_i`$. At sites $qj+i$, $`0\le i<q`$, we have $`p_{qj+i}\ge2^{-i}/4`$ by (1) there since every $qj$ is a mark. In particular $`A\gg S(J_1)`$ by splitting that row uniformly into four colors and using subadditivity of log support. This already suffices if $g$ is bounded below.

For $g\to0$ let $l=\max(1,\lfloor b/4\rfloor)$. The set $`J_b`$ is covered by a bounded number of translates of $`J_l`$. The sampling probabilities on $`J_l`$ are at least $a=2^{-l-2}$. We show that even sampling with this common probability retains expected log support $`\gg S(J_l)`$.

Write $`B_t(I)`$ for the minimum of $`\ln\det M+t(|I|-\mathrm{rank} M)`$ over sublattices of the integer kernel on $I$, using Euclidean covolume. Put $u=\ln\sqrt2$. By the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $`S(I)\le2B_u(I)\le96 S(I)`$. For $I$ sampled on $`J_l`$ at probability $a$, the [arbitrary list estimate (3)](../2026-12-22/retaining-the-rank-cost-after-thinning-to-a-power-of-the-rate.md#a-mesh-of-deletion-thresholds) at exponent two gives

~~~math
               \mathbb E B_u(I)\gg B_{a^2}(J_l).
~~~

We explain why this last cost retains almost all of $`B_u(J_l)`$. Take $t=256g$, eventually below $u$ and $a^2$ since $a^2\gg\sqrt g$. On either end half of a row of $k$ sites the cost at $t$ is at most $48kg$ by monotonicity. Thus a greatest-rank optimizer on $\lfloor k/2\rfloor$ successive sites in that row is nonzero, since the zero lattice costs more. Take a shortest subinterval of this row with nonzero optimizer. Both endpoints occur there by minimality. Translating that shorter interval through the row covers all sites by its endpoints. By [nesting on sublists](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) every coordinate of every row is therefore active in the full optimizer on $`J_l`$.

The [active coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) now bounds the codimension by $`O(B_t(J_l)/\ln(1/t))`$. Testing this optimizer at $u$ proves $`B_u(J_l)\le(1+o(1))B_t(J_l)`$. This proves (4).

## Why the logarithmic factor survives a drop of degree

Work along a sequence with $g\to0$. We use the [single-mask lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) at the original bit length with mask $`J_1`$. It gives a nontorsion unit $\beta$ reducing to $x$ at which every greatest-rank optimizer at price $9$ on any sublist of the $n$ sites vanishes. More precisely, a common price at least $9$ works for all the greatest-rank optimizers, and the smaller-price optimizers are contained in them. Write

~~~math
       \alpha=\beta^q,\quad
       d=[\mathbb Q(\alpha):\mathbb Q],\quad
       e=[\mathbb Q(\beta):\mathbb Q(\alpha)],\quad H=\ln M(\alpha).
~~~

Here $M$ denotes Mahler measure. Then

~~~math
     d\ll kg,\qquad 0\lt H\ll g,\qquad
       e\le q,\qquad [\mathbb Q(\beta):\mathbb Q]=de,\qquad
                       \ln M(\beta)=eH/q .                           \tag{6}
~~~

Indeed $`B_9(J_1)\ll B_u(J_1)\ll kg`$ by testing the same lattice. Its optimizer has rank $r=k-O(kg)$, and the rows, after removing the stride, are polynomials of degree below $k$ vanishing at $\alpha$. Hence $d\le k-r$. Also $rH$ is at most the log covolume. Order an integral echelon basis by increasing highest site. Each orthogonal residual remains divisible over the reals by the minimal polynomial and has integral nonzero leading coefficient. Its Euclidean length is at least $e^H$ by Jensen and Parseval. This proves the first estimates. Counting the extensions of every embedding proves the last identity.

For any positive integer $m\le e$ such that $2^mH\to0$ we have

~~~math
                      \boxed{A\ge(1-o(1))kmH.}                       \tag{7}
~~~

Indeed by [the forward estimate (3)](the-largest-atom-of-a-binary-carry-sum.md#the-forward-estimate) and Fourier inversion, since the probabilities on $`J_m`$ are at least $2^{-m-1}$, one has

~~~math
        e^{-A}\le\mathbb E_\chi
           \exp\left(-H\sum_{i\in J_m}(1-\Re\chi(x^i))\right).
~~~

Here we absorbed the nonzero scalar $x-2$ by relabeling the characters. For a multiplier $z$ let $`Z_I^z(t)`$ count signed zero sums on $I$ with coefficients $0,1,-1$ and weight $t$ per occupied position. Use equality in the prime field or the number field as appropriate. Replacing $e^{H\cos\theta}$ by $1+H\cos\theta$ costs a multiplicative $\exp(O(H^2))$ per site. Consequently

~~~math
      e^{-A}\le e^{-kmH+O(kmH^2)} Z_{J_m}^x(H/2).
~~~

The [signed series transfer (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) for the same lift at parameter $H/(1+H)$ gives

~~~math
        \ln Z_{J_m}^x(H/2)
            \le\ln Z_{J_m}^\beta(H/2)+O(kmH^3).
~~~

At $\beta$ the first $m$ rows are independent over $\mathbb Q(\alpha)$ because $1,\beta,\ldots,\beta^{m-1}$ are linearly independent there. Thus

~~~math
      Z_{J_m}^\beta(H/2)
           =\left(Z_{[0,k)}^\alpha(H/2)\right)^m
           =\exp(o(kmH))
~~~

by the [full limiting pressure estimate (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), which is uniform in $k$. This proves (7).

To deduce (3), abbreviate $h=h(k)$ and $`R=\log_2(1/h)`$. It suffices to consider sequences with $A=O(khR)$, since the right side is at most $khR$. Then $g\ll hR$ by (4), so (6) applies. Set

~~~math
             l=\lfloor R-3\log_2 R\rfloor,\qquad m=\min(e,l).
~~~

This gives $2^mH=o(1)$. If $e\ge l$, then $H\ge h$ since $d\le k$ and $mH\ge(1-o(1))Rh$. If $`e<l`$, then $de\ll khR^2=o(k)$, so $\beta$ itself has degree at most $k$. This gives $mH=eH=q\ln M(\beta)\ge qh$. Applying (7) in the two cases proves (3).

Finally $`h(k)\ge(9/4-o(1))W_k`$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree and bounded measure. The function $`h\min(q,\log_2(1/h))`$ is increasing for small positive $h$. Thus (3) implies (2) if $h(k)\to0$. Otherwise $g$ is bounded away from zero by (6), and (4) gives (2) directly.

## The converse at prescribed spacings

If uniform growth holds, log Mahler measure on nontorsion units has a positive lower bound. Otherwise one could take fixed units of arbitrarily small log measure with reductions of order above $\sqrt p$ at arbitrarily large $n$-bit primes by the [prime ideal count](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval). At degree $d$ and log measure $H$ their ordinary log support is at most $nH+d\ln(1+2n)$ by [embedding packing](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction), contradicting growth. Thus (6) rules out $g\to0$, proving (1).

Suppose uniform growth fails. The [common lift at small binary rate](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) supplies fixed nontorsion units $\alpha$ of arbitrarily small log measure $H>0$. For each such unit of degree $d$, at a positive proportion of primes of every sufficiently large bit length there is a square reduction $y$ of order above $\sqrt p$ by the same prime ideal count. The proportion can depend on the unit. The [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) discards only $O(2^n/(qn))$ primes with $q\mid p-1$, since $q\le n$ is prime. On the remaining primes the equation $x^q=y$ has a unique solution of the same order, also a square. We have $x\ne2$ for large $n$ because the reducing polynomial $P$ of $\alpha$ satisfies $P(2^q)\ne0$ with $`\ln|P(2^q)|=O_P(q)=o(n)`$.

Choose $`b_+=\lceil\log_2(1/H)\rceil`$, eventually below $q$. As in (5), requiring the first $`b_+`$ digits of each block not to be all ones gives

~~~math
        \frac Ak\le b_+\left(H+\frac{d\ln(1+2k)}k\right)+2H .         \tag{8}
~~~

Indeed each row has at most $e^{kH}(1+2k)^d$ values at $y$. Taking $H$ sufficiently small and then $n$ sufficiently large contradicts any proposed $c$ in (1), even on the specified density-one subsequence. Excluding the multiplier $2$ from the test loses no case of ordinary growth, since its binary sums cover the prime cycle.

## Sharpness at the unit used to make the shift

In the preceding construction we can take one sequence of units with $H\to0$ and bit lengths sufficiently large at each unit that

~~~math
                A=(1+o(1))\,kH\log_2(1/H).                          \tag{9}
~~~

This compares with the height of the unit in the construction, which need not minimize at degree $k$. For the upper bound use (8). For the lower bound the lift can now be made exact on the relevant rows.

For a fixed $\alpha$, the polynomial $T^q-\alpha$ is irreducible over $\mathbb Q(\alpha)$ for all sufficiently large primes $q$. Otherwise a root $\beta$ of degree $`e<q`$ there has relative norm $u$ satisfying $u^q=\alpha^e$. Bézout gives a $q$-th root of $\alpha$ in this same field. Such a root would be a nontorsion unit of degree at most $d$ and absolute logarithmic height tending to zero, impossible by finiteness at bounded degree and height. Thus $P(T^q)$ is irreducible and has a root $\beta$ reducing to $x$ with $\beta^q=\alpha$.

Write $`R=\log_2(1/H)`$ and choose $`m=\lfloor R-3\log_2 R\rfloor`$. A nonzero value at $\beta$ of a signed polynomial supported on $`J_m`$ has absolute norm at most

~~~math
                 (km)^{qd} e^{qkH}\lt p
~~~

for sufficiently large $k$ at the fixed unit, since $qk\le n$ and $\ln M(\beta)=H$. Hence all signed zeros on this list lift exactly and their generating sum factors into $m$ copies at $\alpha$. The proof of (7) with this exact equality gives (9).

## A square array at a single bit length

A particularly simple choice is $n=k^2$ and $q=k$. The $k$ marked bits then form the first column of a square array. Primality of $k$ is unnecessary. Write

~~~math
      f(k)=\min_{p,x}\frac Ak,\qquad L(v)=v\log_2(1/v),
             \qquad k'=\lfloor k/(\ln k)^6\rfloor ,
~~~

using just the $k^2$-bit primes with the original order and $x\ne2$ requirements. If uniform growth fails, then

~~~math
       \boxed{\displaystyle
        (1-o(1))L(h(k))\le f(k)\le(1+o(1))L(h(k')).}                \tag{10}
~~~

Consequently the positive lower bound $`\liminf_{k\to\infty}f(k)>0`$ is equivalent to uniform growth. Under failure we even have

~~~math
                f(2^j)\sim L(h(2^j))
~~~

outside a set of indices $j$ of natural density zero. Every minimum in this test refers to just one specified shift and one finite set of inputs.

Indeed, under failure $h(k)\to0$ and the degree estimate gives $`\log_2(1/h(k))=O(\ln\ln k)`$. This proves the lower bound by (3). For the upper bound take a unit $\alpha$ realizing $h(k')=H$ and let $\beta$ be any $k$-th root of $\alpha$. Its degree $D$ is at most $kk'$ and its log measure at most $H$. Thus $D\ln(2D)=o(k^2)$. By [the uniform prime reduction estimate](../2026-12-23/the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide), using [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2), there is a $k^2$-bit prime at which $\beta$ reduces to an element $x$ of order at least $k^2$. Also $x\ne 2$, since the nonzero norm of $\beta-2$ is bounded by $`3^D e^H<p`$. Now $x^k$ is a reduction of $\alpha$. Use (8) with $d\le k'$ and note $d\ln(1+2k)/k=o(H)$ by the degree bound. This proves (10), with no degree-preservation condition on the root. Under growth (4) and (6) give the claimed positive lower bound.

For the density assertion write $`u_j=\ln(1/h(2^j))`$, a nondecreasing sequence with $`u_j=O(\ln j)`$ for large $j$. In the range $`J\le j<2J`$ the cutoff $k'$ at $k=2^j$ is at least $2^{j-r}$ for some common $r=O(\ln J)$. Therefore

~~~math
       \sum_{J\le j<2J}(u_j-u_{j-r})=O((\ln J)^2).
~~~

Outside $O((\ln J)^3)$ indices the difference is at most $1/\ln J$. Taking dyadic $J$ proves the assertion by (10).

## A comparison at the actual row count

The degree argument also gives an estimate directly in terms of $g$. Let $g\to0$ with $q$ unrestricted. For $e$ as in (6), set $r=\gcd(e,q)$. We have

~~~math
       \frac q r\le \frac H{h(k)}
                     \le(1+o(1))\frac g{h(k)} .                      \tag{11}
~~~

Indeed the relative norm $u$ of $\beta$ over $\mathbb Q(\alpha)$ satisfies $u^q=\alpha^e$. Choose integers $a,c$ with $ae+cq=r$. Then $v=u^a\alpha^c$ is a unit in $\mathbb Q(\alpha)$ with $v^q=\alpha^r$. By counting embeddings, its log measure is $rH\deg(v)/(qd)\le rH/q$. Its degree is at most $d\le k$, proving the first inequality. For the second, the collision probability on the row $`J_1`$ is at least $e^{-kg}$ by Cauchy–Schwarz. In its Fourier integral the factors $1-(1-\Re\chi(x^i))/2$ are at most $\exp(-H(1-\Re\chi(x^i)))$. The argument for (7) on that one row therefore gives $g\ge(1-o(1))H$.

In particular, if $g\le(2-\eta)h(k)$ with fixed $\eta>0$, then $e=q$, since $q/r$ is integral. The same follows if every prime factor of $q$ exceeds $2g/h(k)$.

When $e\ge b$ we obtain

~~~math
                        A\asymp kgb .                               \tag{12}
~~~

Indeed the [support estimate (1) for the single-mask lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) differs from the modular log support by at most $\epsilon$ per selected site, with $\epsilon=o(g)$ because the price is $\gg\ln(1/g)/g$. The algebraic support on $`J_b`$ factors into $b$ independent row supports at $\alpha$, each of log size at least $kg$ by reduction. Hence $`kb(g-\epsilon)\le S(J_b)\le kbg`$. Apply (4). This holds in particular for **all** $q\ge 1/h(k)$ when $g$ is small, since by (11) then $e\ge (1-o(1))/g\ge b$. By (2) of the cited degree bound it suffices to take $`q\ge1/W_k`$ for large $k$. When $g$ stays bounded below, (12) follows directly from (4) since $b$ is bounded. Thus (12) holds uniformly, for example throughout the square array.

At inputs with $g\sim h(k)\to0$ the sharper conclusion for every $q\ge2$ is

~~~math
           A\sim kg\min\{q,\log_2(1/g)\}.
~~~

The lower bound is (3), and the upper bound follows from (5) and $`S(J_b)\le kbg`$. When $b=q$, the additive constant in (5) is negligible since $kg\ge\ln(k+1)$ by the distinct singleton readings and zero.
