# How large the integer carries for powers of one plus a slow multiplier must be

For a prime $`p`$, set $`n=\lfloor\log_2 p\rfloor`$ and let $`S_n(x)`$ be the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. Measure an individual residue $`v`$ by its least squared coefficient norm on these same sites,

```math
  E_x(v)=\min\left\{\sum_{i=0}^{n-1}a_i^2:
                   a_i\in\mathbb Z,\quad v=\sum_{i=0}^{n-1}a_i x^i\pmod p\right\}.
```

Fix $`\kappa>0`$ and $`0<\epsilon<1/2`$. Write $`h=n^{-1}\ln|S_n(x)|`$, $`w=\ln(1/h)`$, and $`F(w)=w^{3/2}/\sqrt{\ln w}`$ for $`w\ge3`$. There are positive constants $`a,c,h_0`$, depending only on $`\kappa,\epsilon`$, such that the following holds on a set of primes of relative natural density one. Simultaneously for every multiplier of order at least $`\kappa n`$ with $`h\le h_0`$, put

```math
        V=\max\{a w/h,\ a F(w)/h-2\ln(2n)\}.
```

At every integer exponent in the indicated range,

```math
 \quad C[\ln(2n)+V]\le j\le p^{1/2-\epsilon}
         \quad\Longrightarrow\quad E_x((1+x)^j)\ge c n e^{2V}.          \tag{1}
```

Here $`C`$ is an absolute constant after adjusting $`a,c`$. Thus a sparsely representable power in this range gives an actual lower bound on the original binary support. For example, if $`n\le j\le p^{1/2-\epsilon}`$ and $`E_x((1+x)^j)\le C_1 n`$ for fixed $`C_1`$, then $`|S_n(x)|\ge\exp(c_{\kappa,\epsilon,C_1}n)`$. The cost in (1) applies to each power separately and allows all integral coefficients, arbitrary carries, and overlapping positions.

## Counting native values in an integer Euclidean ball

On a dyad $`X<p\le2X`$, set $`L=\ln X`$. There are at most two widths $`n`$. Bin the possible $`h`$ with $`b/2<h\le b`$ at dyadic $`b`$. Only $`O(\ln(2n))`$ bins are needed since $`h\ge(\ln2)/n`$. The original inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0`$ and, for a root $`\alpha`$ and $`u=\ln(1/b)`$,

```math
 d=\deg P\ll_\kappa nb/F(u),\qquad H=\ln M(P)\ll_\kappa b,\qquad
 A=-\ln\big(\text{largest native fair binary atom at width }n\big)
                                                    \ll_\kappa nb.       \tag{2}
```

Across each dyad the list of all possible labels at bounded measure and degree below the larger width has size $`\exp(O(L/\ln L))`$. Decreasing $`h_0`$ makes all the labels in (2) reciprocal by Smyth's theorem and forces arbitrarily large minimum degree by Northcott's theorem. Each then has a conjugate $`z`$ with $`|z|\le1`$ and $`|1+z|\ge3/2`$. Indeed the absolute logarithmic height is $`H/d`$, and equidistribution of conjugates of small nontorsion points puts a conjugate near one. If it lies outside the disk, the reciprocal conjugate $`1/\overline z`$ lies inside, still near one. Finally (2) and Dobrowolski give $`b\gg_\kappa (\ln\ln n/\ln n)^3`$ at each used bin for large $`n`$. Consequently both $`u/b`$ and $`F(u)/b`$ are bounded by a fixed power of $`\ln(2n)`$. [Source and the native atom comparison](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Bounded-measure catalogue](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf) · [Explicit Dobrowolski bound](https://arxiv.org/abs/1211.3110)

Write $`Y_m(n;\alpha)`$ for the support size on these $`n`$ sites with digits $`0,\ldots,m-1`$. We use the two estimates

```math
 \ln Y_m(n;\alpha)\ll_\kappa nb u^2+(nb/u)\ln m,\qquad
 \ln Y_m(n;\alpha)\le nH+d\ln(Cnm).                                   \tag{3}
```

For the first, (4) and (5) of the translated dissociated-set argument apply on the character torus of $`\mathbb Z[\alpha]`$. Multiplication by a unit preserves Haar measure on that torus and the integral of each nontrivial character is zero. Thus the proof there applies to the prefix of length $`m_0=n-\lceil n/\ln(n/A)\rceil+1`$ and gives $`\ln Y_m(m_0;\alpha)\ll A\ln^2(n/A)+(A/\ln(n/A))\ln m`$. The omitted suffix is a scalar copy of a prefix of length at most $`m_0`$. Consequently the full support is at most the square of the prefix support. Inserting $`A\ll nb`$ proves the first inequality of (3), since $`v\ln^2(1/v)`$ and $`v/\ln(1/v)`$ are increasing near zero. For the second inequality put the evaluations into the product of their conjugate disks or real intervals, of radii at most $`nm\max(1,|z_i|)^{n-1}`$. Partition into cells of diameter below one in each embedding. Two distinct algebraic integers cannot occupy the same product cell because their difference has nonzero integral norm. Use both real dimensions of a complex embedding, giving exactly $`d`$ dimensions in all. [Digit boxes from translated supports, (4)–(5)](how-deep-a-band-of-fourier-frequencies-a-concentrated-binary-sum-forces.md#increasing-the-alphabet-and-returning-to-the-same-binary-word)

Fix $`\sigma>0`$ sufficiently small in terms of $`\epsilon`$. Choose $`a_1>0`$ small and take the digit width $`m=\lceil e^{V_b}\rceil`$, where

```math
              V_b=\max\{a_1u/b,\ a_1F(u)/b-2\ln(2n)\}.
```

When the first term attains the maximum use the first inequality of (3). When the second attains it use the second inequality of (3). In either case, by choosing $`a_1,h_0`$ small enough, $`\ln Y_m(n;\alpha)\le\sigma n`$. The finite list for a bin retains the polynomials satisfying (2).

For $`0<\delta<1`$, each vector $`c\in\mathbb Z^n`$ with $`\|c\|_2^2\le\delta n m^2`$ has a coordinatewise decomposition $`c=mq+r`$. Choose remainders in a single centered interval of $`m`$ consecutive integers. Each nonzero component of $`q`$ then satisfies $`|q_i|\le 2|c_i|/m`$. Thus $`\|q\|_2^2\le4\delta n`$. For $`s>0`$ their number is at most

```math
   \exp\!\left(n\left[4\delta s+\ln\sum_{k\in\mathbb Z}e^{-sk^2}\right]\right).
```

Taking $`s`$ large and then $`\delta`$ small makes this at most $`e^{\sigma n}`$. The remainders contribute a translate of the digit box in (3). Hence the full Euclidean ball of coefficient vectors has at most $`e^{2\sigma n}`$ different evaluations at $`\alpha`$. Choose one representative in the ball for each of them, before choosing the prime. This count concerns the values of all admissible carry vectors, including ones with a few very large coordinates.

## Lifting all the affordable representations at once

At the conjugate in the closed disk, each representative polynomial $`U`$ has $`|U(z)|\le\sqrt n\|c\|_2\le n m`$. In contrast $`|(1+z)^j|\ge(3/2)^j`$. For any $`j`$ with $`(3/2)^j>nm`$ the two native values differ. For each candidate label, each such index and each representative, the nonzero integer norm has the bound

```math
 \ln\big|N((1+\alpha)^j-U(\alpha))\big|
              \le d\ln(2nm)+jd\ln2+\max(n,j)H.                         \tag{4}
```

Indeed at a conjugate $`z_i`$ bound the two terms by $`2^j\max(1,|z_i|)^j`$ and $`nm\max(1,|z_i|)^n`$. A modular representation of the indicated cost at a root of $`P`$ forces the prime to divide one of the norms, since equivalent native representatives also agree after reduction.

Divide (4) by $`L`$ to count dyadic prime divisors. Sum over the labels, widths, bins, representatives and $`j\le J=\lceil(2X)^{1/2-\epsilon}\rceil`$. The excluded prime count is at most

```math
               e^{2\sigma n+O(L/\ln L)}(1+L)^{O(1)}J^2=o(X/L)
```

when $`2\sigma<2\epsilon\ln2`$. This estimate also works by summing just the nonzero norms over all $`j\le J`$. After decreasing $`a`$, the stated $`V`$ is bounded by $`V_b`$ throughout the bin. For the lower limit on $`j`$ a small bookkeeping point matters when $`F(u)/b`$ and $`2\ln(2n)`$ nearly cancel. The bin bounds give $`V_b\ll V+\ln(2n)`$ after $`a,a_1`$ are fixed, so a constant $`C`$ suffices. This proves (1). The polylogarithmic upper bound for $`V_b`$ in the nonempty bins makes the example $`j\ge n`$ an immediate consequence.

## A square-root certificate with linearly many signed entries

Write $`D(p)=\sqrt p/(\sqrt{\ln p}\,\ln\ln p)`$ and $`K_2(x)`$ for the reciprocal collision probability of two independent fair original words. For any $`0<\epsilon<1/2`$, there is $`c_\epsilon>0`$ such that on a set of primes of relative density one,

```math
 \mathrm{ord}_p(x)>n^2,\quad n\le j\le p^{1/2-\epsilon},\quad
 E_x((1+x)^j)\le c_\epsilon n
                    \quad\Longrightarrow\quad K_2(x)>D(p).              \tag{5}
```

For a single prescribed $`j=n`$ one may take $`c=2/9`$. The number of integer vectors of squared norm at most $`2n/9`$ is at most $`[8^{2/9}\sum_{k\in\mathbb Z}8^{-k^2}]^n<2^n e^{-c' n}`$ for an absolute $`c'>0`$, since the sum is less than $`1.251<2^{1/3}`$. For the whole range take any $`c_\epsilon`$ for which some $`s>0`$ has $`c_\epsilon s+\ln\sum_k e^{-sk^2}<2\epsilon\ln2`$.

To prove (5), suppose $`K_2(x)\le D(p)`$. On a density-one prime set, the square-root inverse provides a nontorsion irreducible unit $`\alpha`$ with $`H<\ln m_*`$, $`m_*=(3\sqrt3/2)^{1/2}`$, at the marked reduction. The source list again has $`\exp(O(L/\ln L))`$ members. Let $`h_{\rm abs}`$ denote absolute logarithmic Weil height. Zagier's theorem applied to $`-\alpha`$ gives $`h_{\rm abs}(\alpha)+h_{\rm abs}(1+\alpha)\ge(\ln\phi)/2`$, $`\phi=(1+\sqrt5)/2`$. For $`d\ge4`$ it follows that

```math
 h_{\rm abs}(1+\alpha)-h_{\rm abs}(\alpha)
          \ge (\ln\phi)/2-2(\ln m_*)/d\ge (\ln\phi-\ln m_*)/2>0 .
```

For every test vector $`\|c\|_2^2\le n`$ we have $`h_{\rm abs}(U(\alpha))\le\ln n+n h_{\rm abs}(\alpha)`$ by evaluating at the embeddings. Consequently $`U(\alpha)\ne(1+\alpha)^j`$ for every $`j\ge n`$ and sufficiently large $`n`$. [Square-root inverse](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold) · [Zagier, *No algebraic number can be close to both 0 and 1*](https://people.mpim-bonn.mpg.de/zagier/files/kokyuroku/844/fulltext.pdf)

In degree three, every such unit has a conjugate with positive real part. Otherwise its real monic polynomial would be $`T^3+aT^2+bT+1`$ with $`a,b`$ positive integers. This follows by multiplying the negative-real linear factors and the quadratic factors for nonreal pairs in the closed left half-plane. Since every absolute root value is less than $`\phi`$, the product of $`\phi+z_i`$ over the roots is positive. Thus $`(2-a+b)\phi-a>0`$. This excludes $`a>b`$ since then $`a\ge2>\phi`$. The reciprocal polynomial excludes $`b>a`$ in the same way. Then $`a=b`$ makes $`-1`$ a root, a contradiction. At a conjugate with positive real part $`|1+z|>\max(1,|z|)`$, which likewise excludes all the test values at $`j\ge n`$ for sufficiently large $`n`$. The cubic list is finite, and degrees one and two give no nontorsion units below $`m_*`$ by the integral quadratic trace and norm. The norm counting in (4), now with the raw list of test vectors, proves (5).

For ordinary binary or signed words one can retain every Hamming weight if the conclusion is about $`|S_n(x)|`$. If $`|S_n(x)|\le D(p)`$, then outside a further $`o(X/L)`$ primes every bounded-measure label of the inverse catalogue marked at $`x`$ has native binary support $`Y\le2D(p)`$. In fact, sample two independent canonical representatives uniformly from its distinct native values. If $`Y>2D(p)`$, Cauchy–Schwarz on their modular outputs shows that the probability of a modular coincidence with distinct native values is at least $`1/(2D(p))`$. Every nonzero signed-word norm costs only $`(d\ln n+nH)/L`$ dyadic primes. Averaging then taking the union over the subexponential catalogue costs $`D(2X)\exp(o(L))=o(X/L)`$ primes. Now test one native representative per possible binary output, at most $`2D(2X)`$ per label, or per signed output, at most $`(2D(2X))^{\log_2 3}`$ by the binary-cube face bound. The native separation above also applies to whole signed words, whose squared norm is at most $`n`$. Thus at $`n\le j\le p^{1/4-\epsilon}`$, a single equality $`(1+x)^j\in S_n(x)`$ implies $`|S_n(x)|>D(p)`$. At $`n\le j\le p^{(1-(\log_23)/2)/2-\epsilon}`$ even $`(1+x)^j\in S_n(x)-S_n(x)`$ implies that conclusion. These statements still require a carry identity. [Signed output count for canonical representatives](../../solved-conjectures/research/lehmer-mahler-measure/which-algebraic-factors-realize-one-observed-binary-partition.md#from-all-returning-differences-to-one-minor)

## Ordinary words of unrestricted weight and the original collision probability

For any homomorphism from $`\mathbb Z^n`$ to any abelian group let $`Y`$ be the cardinality of its image on the binary cube and $`u`$ the probability of the largest fair binary atom. Then

```math
   \log_2(2^n u)/n
                   \le 0.4228+\sqrt{1-(\log_2 Y)/n},                    \tag{6}
```

where both code rates use base-two logarithms. To see this, take one representative per output as the first codebook and the full largest fiber as the second. The integer coordinatewise sum of a representative and a fiber element determines their two original words. Its image determines the representative, after which subtraction recovers the fiber member. The two codebooks therefore form a uniquely decodable pair for the binary adder channel. Apply the unbalanced code-pair bound of Austrin, Kaski, Koivisto and Nederlof. Its asymptotic formulation also gives the finite inequality by taking the Cartesian power of the codebooks. [Austrin et al., Theorem 1](https://arxiv.org/abs/1605.00462)

Under the inverse at $`K_2(x)\le D(p)`$, the native maximum atom is at least its fair collision probability, at least $`1/(2D(p))`$. Consequently its native support has size at most $`2^{(1-\gamma+o(1))n}`$, where $`\gamma=(1/2-0.4228)^2=0.00595984`$. Testing just one native representative per ordinary endpoint in (4), the entire cost through $`J`$ is at most $`p^{1-\gamma+o(1)}J^2`$ on the dyad, with $`p`$ interchangeable with $`X`$ at this scale. Therefore at $`n\le j\le p^{\gamma/2-\epsilon}`$ a single membership $`(1+x)^j\in S_n(x)`$ implies $`K_2(x)>D(p)`$ itself, for every fixed $`0<\epsilon<\gamma/2`$ on density-one primes.

The same argument applies at any lower onset at which the bounded-height candidates of the square-root inverse have been shown unable to realize the ordinary identity natively. A candidate sometimes excluded using its native support is the cubic $`T^3+T+1`$. Its native collision rate also gives this exclusion. Changing signs at odd sites preserves the fair difference law, and reversing all sites preserves collision probability after division by the last power. These two operations reduce the cubic to the positive real root $`\beta`$ of $`T^3-T^2-1`$. Read differences by $`z\mapsto\beta z+e`$ with weights $`1,2,1`$ at $`e=-1,0,1`$. Every state of a path that can still return to zero obeys $`|z|\le1/(\beta-1)<9/4`$, by summing the possible future digits backward. From a triple $`(a,b,c)`$ in the power basis the next state is $`(c+e,a,b+c)`$. Enclosing $`\beta`$ between $`1465571/10^6`$ and $`1465572/10^6`$, and retaining every triple whose enclosing interval meets $`[-9/4,9/4]`$, gives 55 reachable states. For this graph the largest total weighted number of length-32 paths from any one state is $`R=245918481727224`$, with $`R^2<8^{32}`$. Grouping into length-32 blocks bounds the weighted zero returns by $`4^{31}R^{\lfloor n/32\rfloor}`$. The full weight of the fair differences is $`4^n`$. Thus the native reciprocal collision probability grows at an exponential rate at least $`4/R^{1/32}>\sqrt2`$, excluding this source when the inverse requires its reciprocal collision probability at most $`2D(p)`$. [Exact rational state and path check](verify_cubic_binary_collision_carries.py)
