# An Abel bound for the first slow progression of rows

## Two counting polynomials in the prime cycle

Fix a prime $p$ of bit length $`n=\lceil\log_2p\rceil`$ and a multiplier $x$ of order at least $n$. Write

~~~math
 S(I)=\ln\left|\left\{\sum_{i\in I}\xi_i x^i\bmod p:
                               \xi_i\in\{0,1\}\right\}\right|,\qquad
 g=\frac{S([0,n))}{n}.
~~~

Fix a small positive constant $\lambda$. For an increasing sequence of sets $`I_j`$, call the first index satisfying $`S(I_j)\le\lambda |I_j|`$ the first slow index $J$. Put $J=\infty$ if there is none and use $z^\infty=0$ for $`0\le z<1`$.

Consider the following two experiments.

**Progressions.** Take the first prime strictly above $\sqrt n$ and the first prime strictly above $2\sqrt n$. From these two candidates choose the $q$ maximizing $S(q[0,L))/L$ with $L=\lfloor n/q\rfloor$ evaluated separately for each candidate. Break ties toward the smaller $q$. For a uniform nonzero step $a\bmod q$ use the first $j$ rows in this order,

~~~math
       I_j=\{r+ql: r\in a[0,j)\bmod q,\ 0\le r\lt q,\ 0\le l\lt L\},
                  \qquad 1\le j\le q.
~~~

Use bit lengths $n\ge 16$ so the two choices are distinct and at most $n$. Set $Q=q-1$.

**Permutations.** Uniformly permute the $n$ positions and take the first $j$ positions as $`I_j`$ for $1\le j\le n$. Set $Q=n$.

In either experiment put

~~~math
       N(t)=Q\Pr(J\le t),\qquad P(z)=Q\,\mathbb E z^J .
~~~

Thus $P$ is a finite polynomial with nonnegative coefficients. In the first experiment its coefficients are integers counting steps by their first slow index. The factor $Q$ is important.

**Theorem.** For all sufficiently small fixed $\lambda>0$ the following bounds are uniform in $p,x$. Write $X=1/(1-z)$ and
$`L_*(t)=(\ln(3+t)/\ln\ln(3+t))^3`$ for $t\ge1$.

| Experiment | Cumulative count | Abel bound |
| --- | --- | --- |
| Progressions | $`N(t)\ll t L_*(t)\ln\ln(3+t)`$ | $`P(z)\ll X L_*(X)\ln\ln(3+X)`$ |
| Permutations | $`N(t)\ll t L_*(t)`$ | $`P(z)\ll X L_*(X)`$ |

For **either** experiment separately, uniform positive exponential growth of the ordinary subset counts is equivalent to

~~~math
   \boxed{\displaystyle
      \text{For some }\lambda>0,\qquad
      \liminf_{z\uparrow1}\ (1-z)\sup_{p,x} P(z)<\infty .}              \tag{1}
~~~

Equivalently, boundedness of $`\sup_{p,x}N(t)/t`$ along **any one** unbounded sequence of integers $t$ suffices. For the permutation test the unconditional loss from this target is at most a cube of a logarithm divided by a cube of an iterated logarithm.

## The two directions of the test

The [lattice comparison (1) and covering argument proving (10)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) give, for any nonempty mask $I\subseteq[0,n)$,

~~~math
                 \frac{S(I)}{|I|}\ge g/192 .                          \tag{2}
~~~

Indeed the cost at $\ln\sqrt2$ on the full word is at least $ng/2$, the cost per position on the mask is at least half that on the full word by translating the mask, and $48S(I)$ bounds its cost from above. Uniform growth thus makes all the polynomials zero at sufficiently small $\lambda$, after accounting for the finitely many smaller primes.

Conversely suppose uniform growth fails. Then for every $\eta>0$ and **every sufficiently large bit length** there is an eligible pair with $g\le\eta$. To recall the quantifiers, the [common lift](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) supplies a fixed nontorsion unit of positive log measure $`H<\min(\eta/2,1/4)`$. Its length-$`n`$ binary sums have log count at most $`nH+O_\alpha(\ln n)`$ by counting lattice points of its fixed order in the embedding box with radii $`n\max(1,|\sigma\alpha|)^n`$. A reduction cannot increase this count. The [degree-one prime count](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) supplies eligible reductions at every sufficiently large bit length.

Fix any integer $A\ge2$ and take $\eta=\lambda/(16A)$. Given a sufficiently large integer $t$, use $n=(At)^2$ in the progression experiment. Then $`At<q<4At`$ by Bertrand's postulate and $tL\ge n/(8A)$. In the permutation experiment use $n=At$. In both cases every sample has $`S(I_t)\le ng\le\lambda |I_t|`$ and $Q\ge At$. Therefore

~~~math
        \lim_{t\to\infty}\frac{\sup_{p,x}N(t)}t=\infty
                       \qquad\text{if uniform growth fails}.         \tag{3}
~~~

This holds for every fixed $\lambda>0$. The elementary identities

~~~math
         P(z)=(1-z)\sum_{j\ge1}N(j)z^j,\qquad
                         z^t N(t)\le P(z)                            \tag{4}
~~~

give (1) by taking $t=\lfloor X\rfloor$ near the boundary. In particular, divergence in (3) cannot hide between selected radii. Conversely any upper bound in the table for $N$ gives the displayed bound for $P$ by summing up to $X$ and then over dyadic intervals $[2^iX,2^{i+1}X)$. On these intervals $z^j\le\exp(-2^i)$ and $`L_*(2^{i+1}X)\ll (i+2)^3 L_*(X)`$. The second inequality in (4) at $z=\exp(-1/t)$ gives the reverse comparison. This is the Abelian and Tauberian passage for these nonnegative coefficients.

## Progressions of rows

By (2) it suffices to consider $g\le192\lambda$. Choose $\lambda$ so small that the [ordinary row theorem](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md) applies, and consider large $n$. Use $s,T$ from that theorem. At least one candidate prime does not divide $s$, since their product exceeds $n$.

For any candidate not dividing $s$, the single row has log count per bit greater than $3\ln2/4$. Indeed take $k=D=1$ and a sufficiently large fixed $v\le T$ so that $`Ce^{-v}<\ln2/4`$. For large $n$ there is at least one successful step and its conclusion includes this row. Conversely if $q\mid s$, apply the estimate for $`R_I(q)`$ to the first $qL$ positions. All $q$ full rows have equal support sizes, so

~~~math
         \frac{S(q[0,L))}{L}
           \le\frac{ng}{qL}+Ce^{-T}<\frac{\ln2}{2}
~~~

for sufficiently small $\lambda$. The selected $q$ therefore does not divide $s$.

For integer $t\ge1$ with $`t+v\le q^{\gamma_1}`$, use $k=1,D=t$ with this fixed $v$. Every prefix through $t$ is a mask inside the sampled progression. The ordinary row theorem leaves at most $`(2+t+v)^{C_1}`$ exceptional steps, and every other prefix has rate exceeding $\lambda$. For larger $t$, $`Q\le q<(t+v)^{1/\gamma_1}`$ suffices. This first argument gives $N(t)\ll t^C$ for an absolute $C$. The [linear count of early steps](a-linear-count-of-early-slow-steps.md) gives $N(t)\ll\lambda^2t$ through a constant times $`\sqrt q/L_*(n)`$. The [nested factor argument](nested-factors-and-shorter-progressions-of-rows.md) gives the global bound in the first row, improving the [prime multiple estimate](prime-multiples-of-a-slow-step-and-the-abel-bound.md) by a factor of order $\ln t/\ln\ln t$. These proofs use the choice of $q$ just established, the covering estimate and the common lift independently of the global bound.

There is also a restriction on the exceptional steps themselves. When $t\le q^\xi$ for a sufficiently small absolute $\xi>0$, every two steps counted by $N(t)$ are rational multiples of each other modulo $q$ with numerator and denominator of magnitude at most $(2+t)^{C'}$. Indeed their slow prefixes force a lattice of slope below $v$ by [the projection bound](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md#counting-after-orthogonal-projection) and the binary fiber lower bound $`B_I\ge \exp((\ln2-\lambda)|I|)`$. Transfer the minimum at $v$ to the common lift, then use [the polynomial witness (3)](near-full-entropy-on-a-fixed-number-of-random-residue-classes.md#from-a-relation-lattice-to-one-polynomial) with $D=t,V=(t+1)v$. Its powered log measure satisfies $`b\gg q/L_*(n)\ge q^{3/4}`$ for large $n$. Thus [the inverse theorem (1)–(2)](inverse-structure-for-two-exceptional-tuples.md#affine-congruences-for-the-exceptional-steps) applies for small enough $\xi$.

## Random permutations of positions

Again suppose $g\le192\lambda$, take $\lambda$ sufficiently small and use the common lift $\alpha$ of log measure $H\le48g$. Write $u=\ln\sqrt2$ and let $C(I)$ be the minimizing cost at $u$ on $I$, equal for $x$ and $\alpha$. It is monotone and submodular with single-position increments in $[0,u]$.

We first partition all $n$ positions into at most $2u/H$ groups $G$ with $`C(G)=u|G|`$. For a dyadic $h$ write $`e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]`$. Take the first dyadic $h$ with $`H_h=\ln M(\alpha^h)=hH/e_h\ge u`$. This exists since $`e_h\le\deg\alpha`$, and $`H_h<2u`$ since each doubling at most doubles the measure. Also $`e_h\mid h`$ since every step of the field tower has relative degree one or two. Group positions by consecutive intervals of $`e_h`$ residue classes modulo $h$. There are $`h/e_h<2u/H`$ groups even if $h>n$.

Within one group the readings of the $`e_h`$ classes are independent over $\mathbb Q(\alpha^h)$ in the sense that a zero reading must vanish class by class, by the power basis. On each class, any relation is a polynomial multiple of the minimal polynomial of $\alpha^h$ after removing the initial power. Echelon any relation lattice by last nonzero coordinate in order of increasing exponent. Each orthogonal residual retains a nonzero integral leading coefficient and divisibility over the reals. Parseval and Jensen give norm at least $`\exp(H_h)`$. The direct sum has the same determinant lower bound per rank by projecting onto one component at a time. This proves the group cost assertion, as in [the row sampling argument (8)](completing-a-mask-by-progressions-at-a-change-of-length.md#how-the-groups-are-chosen).

For any previously exposed set $A$ and group $G$, submodularity and monotonicity give

~~~math
 \sum_{i\in G}\left(1-\frac{C(A\cup\{i\})-C(A)}u\right)
     \le |G|-\frac{C(A\cup G)-C(A)}u
     \le C(A)/u\le |A|.
~~~

For the next position of the permutation put $`X_j=1-(C(I_j)-C(I_{j-1}))/u`$. Summing over groups shows that for $j\le n/2$ its conditional expectation given the past is at most $4u j/(nH)$. Also $`0\le X_j\le1`$. If index $j$ is slow then $`C(I_j)\le48\lambda j\le uj/2`$, so $`\sum_{i\le j}X_i\ge j/2`$. With $`r=4uj/(nH)<1/2`$, applying the chord inequality for $`\exp(\theta X_i)`$ successively gives

~~~math
    \Pr\{S(I_j)\le\lambda j\}
       \le e^{-\theta j/2}\big(1+r(e^\theta-1)\big)^j
       \le (C_0 j/(nH))^{j/2}
~~~

on taking $e^\theta=1/(2r)$. All $j\le 7$ are impossible for small $\lambda$, since every nonempty mask has at least two sums. Choose $`c_0>0`$ small enough that the displayed majorants decrease geometrically from $j=8$ through $`\lfloor c_0 nH\rfloor`$. Indeed the ratio of successive terms is at most $`\sqrt{e C_0(j+1)/(nH)}`$. Thus

~~~math
           n\Pr\{J\le c_0 nH\}\ll n(nH)^{-4}\ll 1
~~~

by the [degree estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime), which gives $`H\gg1/L_*(n)`$. For $`t>c_0 nH`$ this same estimate gives $`n\ll tL_*(n)\ll tL_*(t)`$, since then $t\ge\sqrt n$ for large $n$. The trivial bound $N(t)\le n$ finishes the proof.

The factor $`L_*(t)`$ enters at the transition between these two ranges. Its removal, even along a subsequence in one of the tests, remains open.

## The finite range at each cutoff

For all sufficiently large $t$ the search for violations of a linear bound can be restricted to the following finite ranges of bit lengths.

* For progressions take $`(t/4)^2<n<t^5`$. Below the range $q\le4\sqrt n\le t$. Above it $t\le q^{2/5}$ so the [early linear estimate](a-linear-count-of-early-slow-steps.md) applies for large $t$.
* For permutations take $`t<n<t\ln^3(3+t)`$. Below this range $N(t)\le n\le t$. Above it $`t\le c_0 nH`$ for large $t$ on any input with a slow mask, by $`H\gg1/L_*(n)`$ and the eventual increase of $`n/L_*(n)`$. The early probability estimate then gives $N(t)\ll1$.

Consequently each cutoff uses finitely many primes and multipliers, with no dependence on an unknown gap. A single cutoff cannot settle the question by (1). In either experiment a common linear bound on the indicated finite ranges for an unbounded sequence of cutoffs suffices.
