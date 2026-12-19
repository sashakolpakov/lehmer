# A single collision or bounded expansion at one fixed stride

There is a version of the growth problem with a fixed numerical size cutoff and just two sets. Fix the stride before varying the width. A single failure of injectivity at this stride implies examples with **bounded expansion at every sufficiently large width**. In the other direction even expansion tending to infinity arbitrarily slowly suffices at one stride.

## A question in a prime field

Take integers $q\ge2$, $w\ge\max(68,q)$, a prime $p>2^{w^3}$, and $x\in\mathbb F_p^\times$ with $y=x^q$ of order greater than $2w^2$. Let

~~~math
      A=\left\{\sum_{i=0}^{w-1} b_i x^{qi}:b_i\in\{0,1\}\right\},
       \qquad B=|A|,\qquad K=\frac{|A+xA|}{B}.
~~~

Here $xA$ is the dilation of $A$ by $x$. Use only inputs with

~~~math
                            B^{68}\le2^w .                            \tag{1}
~~~

Thus the positions used for the double sum are the two residues $0,1$ modulo $q$ in a word of length $qw$. Both choices are ordinary binary words.

**Question.** Is there a single integer $q\ge2$ for which $K$ tends uniformly to infinity as $w\to\infty$? Equivalently, for each fixed $L$ and all sufficiently large $w$, must $K>L$ on every input at that stride?

We can also require the weaker assertion for arbitrarily large widths, with a lower bound tending to infinity just on those widths. The question is equivalent to uniform exponential growth of ordinary binary sums at the original prime bit length. It remains open.

## The dichotomy

Write $u=(\ln2)/68$ and let $`H_*`$ be the infimum of the log Mahler measures of nontorsion algebraic units.

**Theorem.** For each fixed $q\ge2$ precisely one alternative holds.

1. If $`qH_*\ge u`$, **every** input has $|A+xA|=B^2$. Thus $K=B\ge w$.
2. If $`qH_*<u`$, there is a finite $L_q$ such that for every sufficiently large $w$ a positive proportion of primes in every sufficiently large bit length admit an input with $K\le L_q$. The bit length may depend on $w$.

In particular even a single input with $|A+xA|<B^2$ forces the second alternative. The strides admitting a collision form an initial segment starting at two, possibly empty or infinite. In the first alternative the addition map on $A\times A$ is injective. In the second one the same map can lose a factor at least $B/L_q$ in cardinality.

**Unconditional estimate.** For every input at sufficiently large $q$,

~~~math
             \boxed{\displaystyle
                 K\ge \min\{B,\ 2^{\exp(c q^{1/3}\ln q)}\}}                      \tag{2}
~~~

with an absolute $c>0$. In particular the expansion tends uniformly to infinity for every varying stride tending to infinity. The question is whether it does so at one **fixed** stride. The distinction matters because $L_q$ is allowed to depend arbitrarily on $q$.

## Lifting at a single input

A binary collision within $A$ exists by (1). Trim initial zero coefficients from its nonzero difference polynomial, and change sign if necessary, to obtain a monic integer polynomial with constant term $\pm1$, degree less than $w$ and coefficients in $`\{-1,0,1\}`$, vanishing at $y$ modulo $p$. Choose a monic irreducible factor $P$ vanishing there. Let $\beta$ be a root of $P$, of degree $d$, and write $H=\ln M(\beta)$. It is a unit. It cannot have finite order $l$, since $\varphi(l)^2\ge l/2$ would give $l\le2d^2$, and $y^l=1$. Jensen and Parseval give $H\le\tfrac12\ln w$.

Every comparison between two binary readings transfers exactly from $y$ to $\beta$. Indeed the log absolute norm of a nonzero difference at $\beta$ is at most $d\ln w+wH<\ln p$. Reduction sends $\beta$ to $y$ on the order $\mathbb Z[\beta]$. In particular the first $d$ positions are independent for binary sums, so

~~~math
                             d\le \log_2 B\le w/68.                   \tag{3}
~~~

### The exact cost of the fixed cutoff

We claim $H<u$. First apply the [triangular Gaussian collision estimate (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) to the fair word at $\beta$. Its collision probability is at least $1/B$, so

~~~math
     I(H)\le(\ln B)/w\le u,\qquad
     I(h)=\ln\frac{\sum_{j\in\mathbb Z}e^{-j^2}}
                         {\sum_{j\in\mathbb Z}\exp(-e^{2h}j^2)} .
~~~

The increasing function $I$ satisfies $I(h_0)>u$ at $h_0=\tfrac12\ln(49/48)$. Indeed by Poisson summation $I(h)=h+\ln D(0)-\ln D(h)$ with $D(h)=\sum_j\exp(-\pi^2e^{-2h}j^2)$. For $0\le h\le h_0$,

~~~math
         0\le D'(h)/D(h)\le40\sum_{j\ge1} j^2 e^{-9j^2}<0.006 ,
~~~

using $e^9>8000$ and $\sum_{j\ge1}j^2 z^j=z(1+z)/(1-z)^3$. Thus $I(h_0)\ge0.994 h_0>u$, using $\ln(49/48)\ge1/48-1/(2\cdot48^2)$ and $\ln 2<0.694$.

Consequently $H<h_0$. The [dimension independent binary estimate (8)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) now gives $B\ge e^{wH}$, so $H\le u$. Equality is impossible since $M(\beta)$ is an algebraic unit, being up to sign a product of expanding conjugates, and its 68th power cannot be two.

### One mixed collision

If $|A+xA|<B^2$, then $x=F(y)/G(y)$ for two signed differences of binary words of length $w$, with $G(y)\ne0$. Thus $F(y)^q-yG(y)^q=0$. The log absolute norm of a nonzero value at $\beta$ would be at most

~~~math
           d\ln(2w^q)+(q(w-1)+1)H< w^3\ln2<\ln p ,
~~~

by $q\le w$, $w\ge68$ and the bounds above. Hence

~~~math
         \alpha=F(\beta)/G(\beta)\in\mathbb Q(\beta),\qquad
         \alpha^q=\beta .
~~~

Here $G(\beta)\ne0$ by reduction. The two fields coincide, and $\alpha$ and its inverse are integral since their $`q`$th powers are integral. Consequently $\alpha$ is a nontorsion unit of the **same degree** and

~~~math
                        \ln M(\alpha)=H/q\lt u/q .                       \tag{4}
~~~

This proves the first alternative and explains the need to count distinct readings. A collision obtained by changing two words without changing their individual readings supplies no quotient.

## From small measure to bounded expansion

Suppose $`qH_*<u`$. Choose a nontorsion unit $\alpha$ of smallest degree with $\ln M(\alpha)<u/q$. Then $\beta=\alpha^q$ generates the same field. Otherwise the product of the conjugates of $\alpha$ over $\mathbb Q(\beta)$ is a nontorsion unit in the smaller field, since its $`q`$th power is a positive power of $\beta$. Its log measure is no larger by grouping the conjugates. This contradicts minimality. Write $H=\ln M(\beta)=q\ln M(\alpha)<u$.

Let $A_w$ be the ordinary binary set at $\beta$ in that field. We will prove

~~~math
                 |A_w+\alpha A_w|\ll_{\alpha,q}|A_w| .               \tag{5}
~~~

The embedding box gives $|A_w|\le (10w)^d e^{wH}$ by norm separation, so (1) holds for all sufficiently large $w$. For each such $w$ reduce at a prime admitting a degree-one prime of this fixed field. These have positive lower proportion in every sufficiently large bit length by the [prime ideal theorem](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes). Exclude primes dividing the nonzero norms of $\beta^j-1$ for $j\le2w^2$, and exclude the finitely many for which different elements of $A_w$ coalesce, again by norms. Take $p>2^{w^3}$. The numerator in (5) can only shrink on reduction while its denominator stays fixed. This proves the second alternative once (5) is established.

### Rounding in the expanding and unit circle coordinates

Use the real embedding space for the conjugates $\lambda$ of $\beta$ with $|\lambda|\ge1$, keeping one real plane for a complex pair. Write $`v_i=(\lambda^i)_\lambda`$ for the embedding vectors and put

~~~math
       Z_w=\sum_{i=0}^{w-1}[-v_i,v_i],\qquad
       S_w=\left\{\sum_{i=0}^{w-1} s_i v_i:s_i\in\{-1,1\}\right\}.
~~~

For $w\ge d$ the zonotope $Z_w$ contains a fixed ball at the origin by Vandermonde. We claim each point of $Z_w/32$ is at bounded distance from $S_w$, uniformly in $w$ for the fixed unit. To verify this, use the following filter with real coefficients, taking the products over all indicated conjugates including both members of complex pairs.

~~~math
     f(z)=\prod_{|\lambda|>1}\frac{1-\lambda z}{1-z/\bar\lambda}
             \prod_{|\lambda|=1}\frac{1-\lambda z}{1-r\lambda z}
         =\sum_{j\ge0} f_j z^j .
~~~

Take $0<r<1$ fixed sufficiently close to one. On the unit circle the first product has modulus $e^H$ and each factor of the second has modulus at most $r^{-1/2}$ by squaring. As $e^{2H}<49/48$, Parseval gives $\sum_{j\ge1} f_j^2\le1/48$ since $f_0=1$. The coefficients decay exponentially because all poles are outside the closed disk.

Given real $|t_i|\le1/32$, apply the [triangular rounding theorem (2)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) in reverse order. Its column condition holds since $1/48<67/3200$. We get signs $s_i$ and real $|u_i|\le50$ with

~~~math
                   s_i-t_i=\sum_{j=i}^{w-1} f_{j-i}u_j .
~~~

For each selected conjugate the total discrepancy is

~~~math
   \sum_{i=0}^{w-1}(s_i-t_i)\lambda^i
     =\sum_{j=0}^{w-1} u_j\lambda^j\sum_{l=0}^{j} f_l\lambda^{-l}
     =-\sum_{j=0}^{w-1} u_j\lambda^j\sum_{l>j} f_l\lambda^{-l} .
~~~

Here $f(1/\lambda)=0$, so the absolute value is bounded by $50\sum_l l|f_l|$. This proves the claim. Covering $Z_w/32$ by fixed-radius balls now gives

~~~math
                    |A_w|=|S_w|\gg_\beta \mathop{\mathrm{vol}} Z_w . \tag{6}
~~~

### The upper bound in the same coordinates

Let $T$ multiply each embedding coordinate by the corresponding conjugate of $\alpha$. We have $T Z_w\subseteq C Z_w$ with a constant independent of $w\ge d$. Indeed write $\alpha$ as a fixed rational linear combination of $1,\beta^{-1},\ldots,\beta^{-(d-1)}$. For each fixed backward shift of the indices, the shifted zonotope is contained in $Z_w$ plus the sum of the finitely many segments at negative indices. The latter is contained in a constant dilate of $Z_w$ by the fixed ball inclusion. Take the linear combination and use convexity and symmetry.

It follows that $S_w+T S_w$ is contained in $(1+C)Z_w$. These points are uniformly separated for fixed $\alpha,q$. The difference of two distinct readings is a nonzero algebraic integer. At every omitted coordinate with $|\lambda|<1$ its absolute value is bounded by a fixed geometric sum times a fixed constant. The absolute norm is at least one, giving the required separation in the retained coordinates. Thus balls of a fixed small radius around the points have disjoint interiors and lie in a fixed dilate of $Z_w$. Volume comparison and (6) give (5), since the passage from bits to signs just doubles and translates the sumset.

## A lower bound that grows with the stride

Suppose we are in the noninjective case. With the lift $\beta$ above, $A$ and $A+A$ have exactly their algebraic sizes. For the latter the log norm bound for a nonzero difference is $d\ln(2w)+wH<\ln p$.

Partition the $w$ positions into $k=\lfloor w/d\rfloor$ consecutive blocks each having at least $d$ positions. There is a block whose deletion leaves at least $B^{1-1/k}$ readings. To see this, take a uniform element of $A$, choose one deterministic representative word, and record its $k$ block readings. The tuple has entropy $\ln B$. The sum of the entropies of the $k$ projections dropping one coordinate is at least $(k-1)\ln B$ by the entropy chain rule and conditioning. To pass to the **sums** after deletion, choose the representatives to be the lexicographically first words. Each retained subword must itself be the lexicographically first for its retained sum, since an improvement would improve the original word. Thus the projected tuples are determined by the retained sums.

In characteristic zero let $R$ be the readings remaining after this deletion and $V$ the binary readings on $d$ consecutive sites of the deleted block. The $2^d$ elements of $V$ are distinct modulo $2\mathbb Z[\beta]$, since $1,\ldots,\beta^{d-1}$ form an integral basis of this order and $\beta$ is a unit in it. Therefore $2\cdot R+V$, where $2\cdot R$ denotes dilation, has exactly $2^d |R|$ elements. It is contained in the sum of two copies of the original binary set. Hence

~~~math
                |A+A|\ge 2^d B^{1-1/k}\ge 2^{66d/67}B,
~~~

since $w/k\le(68/67)d$ by (3). The set $A$ is centrally symmetric by bit complementation, so $|A-A|=|A+A|$. Ruzsa's triangle inequality gives $B|A-A|\le|A+xA|^2$. Indeed fix one representation $a-b$ of each difference and send it together with $c\in xA$ to $(a+c,b+c)$ injectively. This proves

~~~math
                       K\ge2^{33d/67}.                               \tag{7}
~~~

By (4) and the [degree lower bound (8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), $(\ln\ln d/\ln d)^3\ll1/q$ as $q\to\infty$, with $d\to\infty$ by finiteness in bounded degree. Inverting gives $\ln d\gg q^{1/3}\ln q$, proving (2) by (7). In the injective case (2) is immediate. The $w$ singleton positions already give $B\ge w$ by the order assumption.

## What one fixed stride would prove

The [all-prime estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) shows that $`H_*>0`$ gives uniform exponential growth at the original bit length. Conversely any fixed nontorsion unit of small positive log measure has reductions of order at least the bit length $n$ at arbitrarily large primes. For example use degree-one primes as above and discard the prime divisors of the norms of $\alpha^j-1$ through $j=n$, costing only polynomially many primes per bit length. By the embedding box the reduced width-$`n`$ log count is at most $n\ln M(\alpha)+O_\alpha(\ln n)$. Thus uniform growth implies $`H_*>0`$.

A positive answer at a single $q$ would give the explicit bound $`H_*\ge(\ln 2)/(68q)`$. Under failure, each fixed stride would have examples with bounded expansion for all large widths. Estimate (2) constrains how large those bounds would have to be across strides. It does not exclude them at a fixed stride.
