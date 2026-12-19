# Almost all subset sums on every short progression at the same multiplier

Assume uniform exponential growth fails. At infinitely many lengths the multiplier minimizing the entropy of the **full** word has almost maximal binary growth on **every** short arithmetic progression of exponents. One can use any mask on the progression. At stride $q$ the guaranteed length decreases as $1/\sqrt q$, so the span of the progression can grow as $\sqrt q$. There is no coprimality condition and no exceptional stride.

The main bound concerns every independent family of integer relations. It also applies to words with more than two digit choices. The proof selects an entropy decrease whose successor is controlled, then compares to the norm of the minimizing unit down to each power field. This prevents a small degree after powering from spoiling the estimate.

## A simultaneous finite obstruction

Put $n=2^j$. At each sufficiently large $j$ take a prime $p$ of bit length $4n^2$ and $x$ of multiplicative order at least $4n^2$ minimizing the Shannon entropy of a fair binary sum on the first $2n$ powers. Ties are arbitrary. This is the [integer selection rule](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient). Write

~~~math
                V=\frac{n(\ln j)^2}{j^4}.
~~~

Uniform growth means that for some fixed $c>0$, every sufficiently large prime of bit length $m$ and every multiplier of order at least $m$ give at least $\exp(cm)$ distinct ordinary binary sums on the first $m$ powers.

**Theorem.** If uniform growth fails, there is a sequence $j\to\infty$ with the following property. Fix any $C>0$. At every sufficiently late selected pair, simultaneously for all positive integers $q,w$ with $w\sqrt q\le C V$, take the lattice

~~~math
        \Lambda=\left\{z\in\mathbb Z^w:
                       \sum_{i=0}^{w-1}z_i x^{qi}=0\bmod p\right\}.
~~~

For every integer matrix $B$ of $r\ge1$ independent rows in $\Lambda$,

~~~math
      \boxed{\displaystyle
          \big(\det(BB^{\mathsf T})\big)^{1/(2r)}
                                  \ge j^{c_C}}                         \tag{1}
~~~

for some $c_C>0$. In particular every nonzero signed binary relation requires at least $j^{2c_C}$ nonzero sites.

There is also $\delta_C>0$ such that for **every** set of $s\ge1$ positions on such a progression and alphabet $`\{0,\ldots,M-1\}`$ with $2\le M\le j^{\delta_C}$, each sum occurs at most

~~~math
                          \exp(s j^{-\delta_C})                        \tag{2}
~~~

times among the $M^s$ words. Thus the number of distinct sums is at least $M^s\exp(-s j^{-\delta_C})$. One can start the progression at any integer by scaling all sums. The same constants work for all masks, all strides and all starting positions.

For instance, to prove uniform growth it suffices to find, at every sufficiently large $j$, **one** such progression with **one** masked binary fiber of log size at least $s/\ln j$. One can instead exhibit a family of relations with left side in (1) at most $\exp(\sqrt{\ln j})$. Either witness can change with $j$. Establishing that such witnesses must occur remains open.

## Selecting a drop with a controlled successor

Use the minimum rates $a_i$ in nats at length $2^i$, with prime bit length $2^{2i}$. The [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) identifies these with the native minima over nontorsion algebraic units for all large $i$. Under failure we have

~~~math
       a_i\downarrow0,\qquad a_i\gg(\ln i/i)^3,\qquad
         0\le D_i:=\ln(a_i/a_{i+1})\le\ln2.
~~~

The last bound follows since the minimum total entropy is nondecreasing. We can select infinitely many indices with

~~~math
            D_j\ge\frac{\kappa(\ln j)^{3/4}}
                             {j^{7/4}a_j^{1/4}},
                \qquad D_{j+1}\le 4/j                               \tag{3}
~~~

for an absolute $\kappa>0$. Indeed choose $\kappa$ so the first threshold is at most $1/(4j)$ eventually. If only finitely many indices meet that threshold, summation gives $a_j\gg j^{-1/4}$. Substitution makes the thresholds summable, contradicting $a_j\to0$. If eventually every index meeting the first threshold had $D_{j+1}>4/j$, its successor would also meet the first threshold. Induction would give $a_j\ll j^{-4}$, contradicting the lower bound.

At the selected index put $a=a_{j+1}$, $\Delta=a_j-a$ and $L=\ln j$. Then

~~~math
               \Delta\gg a^{3/4}L^{3/4} j^{-7/4}.                     \tag{4}
~~~

This follows from $a_j\le2a$ and $e^{D_j}-1\ge D_j$. The two requirements in (3) will be used for different degree estimates.

## How close the unit is to a measure minimum

By the partition lift at length $2n$ there is a nontorsion unit $\alpha$ reducing to $x$ at a prime above $p$ and giving precisely the chosen binary partition. Write $P$ for its minimal polynomial, $d$ for its degree and $H=\ln M(\alpha)$ for its log Mahler measure.

First we have the estimates

~~~math
     \Delta\ll dj/n,\qquad dj/n=o(a),\qquad H\le a+O(a^2).             \tag{5}
~~~

For the first use the [conditional entropy bound (7)](a-single-short-fiber-at-a-changing-minimizer.md#which-prefixes-have-no-collisions-at-all). For the second use the [first-bit loss bound after (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates). If $I$ is the last entropy increment at $2n$ for this unit, then

~~~math
      d a^{-1/3}\ln(1/a)\ll 2n(a-I),\qquad
                         4n a_{j+2}\le2na+2n I .
~~~

The latter follows by decreasing increments at this same unit. Thus $d j/n\ll j a^{1/3}(a-a_{j+2})/\ln(1/a)=o(a)$ by (3).

For the last estimate of (5) we give the short regression argument. Use independent fair signs in place of bits, which preserves entropy by translation and scaling. In the power basis let $v_i$ represent $\alpha^i$. For $l\ge d$ the matrix $G_l=\sum_{i<l}v_i v_i^{\mathsf T}$ over $i\ge0$ is invertible. The variance explained by linear regression of the last sign on the length-$`l`$ sum is

~~~math
             v_{l-1}^{\mathsf T}G_l^{-1}v_{l-1}
              =1-\det G_{l-1}/\det G_l\ge1-e^{-2H}.
~~~

For $l=d$ use $\det G_{d-1}=0$. For larger $l$ the [Gram identity and monic shift bound](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) give the inequality since the orthogonalized shift is a monic multiple of $P$ of norm at least $e^H$. Conditional expectation explains at least this much variance. A sign of conditional mean $z$ has entropy deficit at least $z^2/2$ by convexity, so the information on the last sign is at least $(1-e^{-2H})/2$. This is the entropy increment. Earlier increments through length $d$ equal $\ln2$. Averaging gives $a\ge(1-e^{-2H})/2$, proving (5).

Write $H_d$ for the minimum positive log measure of units of degree at most $d$. At length $2n$ the [finite entropy upper bound (8)](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#a-second-positive-factor-gives-a-faster-decrease) applied to a unit attaining $H_d$ gives $a\le H_d+O(dj/n)$. In particular

~~~math
                    H_d\le H\le(1+o(1))H_d .                         \tag{6}
~~~

Also $P$ has exponent gcd one. If $P(X)=P_0(X^m)$ with $m\ge2$, then $1,\alpha,\ldots,\alpha^{m-1}$ are independent over the field of $\alpha^m$ by degrees. The entropy of the full word is the sum of the entropies of the residue classes modulo $m$ read at $\alpha^m$. Each class has length at most $n$ and hence rate at least $a_j$ by decreasing increments and the native minimum at $n$. This contradicts $\Delta>0$.

## Degree after every powering

For a positive integer $q$ write

~~~math
       e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad
       d_q=d/e,\qquad H_q=\ln M(\alpha^q)=(q/e)H.
~~~

By (6) and the exponent gcd, the [divisor bound (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives $e\mid q$ and $e\mid 2\varphi(\mathop{\mathrm{rad}}(q/e))$. In particular

~~~math
                        e\le\sqrt{2q}.                               \tag{7}
~~~

At every odd prime power $e=1$, and at a power of two $e\le2$. At $q=2$ equality $e=2$ would be a full substitution, so every prime preserves degree.

There is a second bound with no factor depending on $q$. Put

~~~math
              R=n a^{3/4} L^{3/4} / j^{11/4}.
~~~

By (4)–(5) we always have $d\gg R$. In the range $a\le j^{-3/2}$ we claim

~~~math
                          d_q\gg R\qquad(q\ge1).                      \tag{8}
~~~

Indeed the norm $\beta=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^q)}\alpha$ is a unit of degree at most $d_q$. It is a root of unity times $\alpha^e$, since every conjugate over the power field has the same $q$-th power. Thus it is nontorsion and $\ln M(\beta)\le H$ by absolute logarithmic heights. Compare its entropy at length **$`n`$** to the minimum at that length, using again the finite entropy bound. This gives

~~~math
               a_j\le H+O(d_q j/n),\qquad
               \Delta\le O(a^2)+O(d_qj/n).
~~~

Here $a^2/\Delta\ll a^{5/4}j^{7/4}/L^{3/4}=o(1)$ when $a\le j^{-3/2}$. This proves (8). Using just (7) in this range would lose a power of the stride.

## A uniform lower bound on the relation lattice

First replace $x$ in the relation by $\alpha$ and require equality in characteristic zero. Let $\lambda$ be the minimum of the log covolume divided by rank over nonzero sublattices of these relations, taking infinity if there are none. We claim that $\lambda\gg_C L$.

If $a>j^{-3/2}$, then

~~~math
             \frac{d}{V}\gg\frac{R}{V}
                  =\frac{j^{5/4}a^{3/4}}{L^{5/4}}
                  \ge\frac{j^{1/8}}{L^{5/4}}\to\infty.
~~~

By (7) this gives $d_q>w$ for every allowed progression eventually. Thus there are no relations.

In the other case we may assume $w>d_q$ and put $T=w/d_q$. By (5), (8) and the unconditional lower bound on $a$,

~~~math
        H_q T^2 j
            \ll_C q a \frac{V^2 j}{q R^2}
             =\frac{L^{5/2}}{j^{3/2}\sqrt a}
             \ll L .                                                  \tag{9}
~~~

In particular $H_q\ll_C L/j$ and $\ln(1/H_q)\gg L$. Apply the [slope estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) at $\alpha^q$. Its energy parameter $A$ is $O(j)$ since it is bounded by a constant times the discriminant loss, at most $\frac12\ln d_q+H_q$ by integrality. We obtain

~~~math
           \lambda\gg
               \min\left\{\ln(1/H_q),
                   \frac{\ln^2(1/H_q)}{H_q T^2 A}\right\}
                        \gg_C L .
~~~

This proves the claim.

### Lifting the whole matrix

The span of a progression can exceed the length of the original word, so the initial partition lift alone does not suffice. Suppose $\sqrt{\det(BB^{\mathsf T})}\le j^r$. Choose an invertible $r$-column minor matrix $B_0$. The rows of $\mathop{\mathrm{adj}}(B_0) B$ have entries equal up to signs to minors of $B$. Their absolute values are bounded by $j^r$ by Cauchy–Binet. For each such row $z$ put $Z(X)=\sum_{i=0}^{w-1} z_i X^{qi}$. Then

~~~math
       \ln |N_{\mathbb Q(\alpha)/\mathbb Q}Z(\alpha)|
           \le d(\ln w+r\ln j)+q(w-1)H=o(n^2)
~~~

if the norm is nonzero. Indeed $d\le2n$, $r\le w\le C V$, and $qw\le C^2 V^2$ uniformly. But the nonzero integer norm would be divisible by $p$ since $Z(x)=0\bmod p$, impossible at bit length $4n^2$. Thus every transformed row vanishes at the lifted power. The transformation is invertible over the rationals, so the rows of $B$ themselves vanish there.

The native lower bound now gives (1), taking $c_C\le1$ to cover also the larger determinants.

### Counting a fiber on a mask

Restrict to the $s$ selected sites, so (1) still holds by padding with zeros. Multiply this relation lattice by $e^{-v}$ with $v=c_C\ln j$. Every sublattice of the scaled lattice has covolume at least one. Subtract any one word of a nonempty fiber from all its words. The resulting distinct points after scaling lie in the ball of radius $M e^{-v}\sqrt{s}$.

By the [stable Gaussian count](../2026-12-18/recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words), with the squared radius term multiplied by $M^2$, the log number of such points is at most

~~~math
           -2s\ln(1-e^{-2v})+4\pi\mathrm e\,s M^2 v e^{-2v}.
~~~

Take $\delta_C=c_C/3$. This upper bound is at most $s j^{-\delta_C}$ eventually for $M\le j^{\delta_C}$. This proves (2).
