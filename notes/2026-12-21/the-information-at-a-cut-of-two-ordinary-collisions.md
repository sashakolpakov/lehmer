# The information at a cut of two ordinary collisions

## Removing contributions with predictable intermediate sums

Use the [ordinary collision series](one-ordinary-collision-series-and-a-local-differential-equation.md#a-test-without-a-higher-collision-order). At an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, take two independent copies of

~~~math
   D(T)=\sum_{j=0}^{n-1}(F_j-G_j)T^j,\qquad
   U=\Pr(D(x)=0),\qquad t=-\frac{\ln U}{n},
~~~

with all bits independent and fair. Write $`a_n=\mathbb E_p\sum_x U^2`$. At cut $i$ of one copy the state is

~~~math
            Z_i=\sum_{j\lt i}(F_j-G_j)x^j,\qquad 1\le i\le n .
~~~

Under a collision it is also minus the sum on the remaining positions. We give a lower bound for the information needed to describe this state, even after revealing most of the past. Compare the [upper bound on its entropy](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#a-bound-at-any-cut) at an algebraic unit.

**Theorem.** Up to $O(e^{-cn})$ in $`a_n`$, both collisions take place at one nontorsion unit of degree $d$, with exactly the same binary partitions as at $x$. The degree may vary with the multiplier. Fix any $K>0$ and $`0<\epsilon<1`$. At each cut one may supply an arbitrary list of at most $\exp(Kd)$ guesses for the state, using

* $p,x$, the unit and all bits of the other collision,
* all bits of this copy at positions $`j<i-Ld`$,

where $L=L(K,\epsilon)$ is a fixed integer. The contribution to $`a_n`$ of double collisions on which **at least $\epsilon n$ cuts are guessed correctly** is $`O_{K,\epsilon}(e^{-c_{K,\epsilon} n})`$. One may test both copies and delete on success for either. The statement is uniform over the choice of the prediction rules, fixed before sampling the two words of the copy being predicted.

In particular deleting these contributions changes the ordinary collision series by a function analytic on a larger disk. This includes testing for a return to zero or for a prescribed family of short descriptions of the quotient coefficients. For the quotient coefficients, each individual guess may even be an affine subspace of codimension at least $\eta d$ for any fixed $`0<\eta\le1`$, with the delay and decay constants also depending on $\eta$. It does not require independence of the guesses across cuts.

There is also a quantitative bound when $t\to0$. Use the law conditioned on the collision and let $`\mathcal D_s`$ denote both bit strings on positions $`0\le j<s`$, empty for $s\le0$. For $L=\lfloor1/(8t)\rfloor$,

~~~math
    \boxed{\displaystyle
          \frac1n\sum_{i=1}^n
              \mathsf H(Z_i\mid\mathcal D_{i-Ld})
                    \ge \frac d2\ln(1/t)-O(d).}                         \tag{1}
~~~

The same bound holds if at each cut one also reveals the entire other copy under the double collision law. In fact lists of size $`(c_\epsilon/\sqrt t)^d`$ at this delay catch $\epsilon n$ or more cuts with conditional probability at most $\exp(-c nt)$ for all sufficiently small $t$. All conditional assertions here and below are at the individual multipliers with the indicated lift.

## A sum over single factors with exponentially small error

For an irreducible monic integer polynomial $P$ of a nontorsion unit, let $`U_n(P)=\Pr(P\mid D)`$ over the integers, and let $`r_n(P)`$ be the average number of roots of $P$ at the indicated primes and orders. Fix $\theta=10^{-4}$ and take

~~~math
             \mathcal P_n=\{P:U_n(P)\ge e^{-\theta n}\}.
~~~

For large $n$ this is a finite list. We have

~~~math
   \boxed{\displaystyle
             a_n=\sum_{P\in\mathcal P_n}r_n(P)U_n(P)^2
                                      +O(e^{-cn}).}                     \tag{2}
~~~

At all but $O(e^{-cn})$ of the primes, in relative proportion, every root counted on the right has the following properties.

1. It belongs to just one polynomial on the list.
2. For any root $\alpha$ of that polynomial, every binary equality of length at most $n$ at $x$ holds at $\alpha$, and conversely.

This uses the [resultant method with one word per algebraic value](../2026-12-09/how-long-all-subset-sums-at-a-slow-first-reunion-agree-with-one-algebraic-source.md#resultants-after-choosing-one-representative-per-algebraic-value). Here we give the counts for this series, with no first return or other comparison tests.

Each nonzero difference has fewer than $n$ distinct irreducible factors. Thus $`\sum_P(U_n(P)-2^{-n})\le n`$, so $`|\mathcal P_n|\le2n e^{\theta n}`$ and $`\sum_{P\in\mathcal P_n} U_n(P)\le 2n`$. Every polynomial on the list has degree $`d<n`$ and log measure at most $\frac12\ln n$ by Jensen and Parseval on one nonzero difference. A common residue root of two distinct polynomials forces $p$ to divide their nonzero resultant. Its log absolute value is $O(n\ln n)$ by the Vandermonde bound on the discriminant of their product. Excluding these prime divisors costs $O(\ln n)$ primes per pair.

At a given $P$, the [support and peak comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds the number of binary values at $\alpha$ by $e^{96\theta n}$, since the peak is at least $`U_n(P)`$. Keep one word per value. If two different values become equal at any residue root, the difference of the retained representatives has nonzero norm divisible by $p$. Its log absolute value is at most $d\ln n+n\ln M(P)=O(n\ln n)$. All the exclusions together therefore cost at most

~~~math
           n^{O(1)}e^{193\theta n}
~~~

primes. This proves both properties by the prime number theorem.

It remains to check coverage. Put $\tau=\theta/100$. At $t\le\tau$ the [common lattice profile theorem (1)–(2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) supplies a nontorsion unit $\alpha$ reducing to $x$ with

~~~math
       \ln |S_n(\alpha)|\le2B_n(\alpha,\ln\sqrt2)
            =2B_n(x,\ln\sqrt2)\le96nt .
~~~

Here $`S_n`$ denotes the binary support and $`B_n`$ is the lattice minimum there. Take $\tau$ smaller if necessary to meet the absolute cutoff of that theorem. Cauchy–Schwarz gives $`U_n(P)\ge |S_n(\alpha)|^{-1}`$, so this polynomial is on the list. The contribution at $t>\tau$ omitted on the left is at most $n e^{-\tau n}$ per prime since $`\sum_x U\le n`$ by the root count. The exceptional primes likewise cost only an exponentially small error since each side before averaging is at most $2n^2$, using $`d<n`$ on the right. This proves (2).

## A bound for a fresh block

Let $P$ be on the list, let the two properties above hold at $x$ and $\mathcal O=\mathbb Z[\alpha]$. Every $d$ consecutive powers of $\alpha$ form an integral basis of $\mathcal O$ since $\alpha$ is a unit. For an integer $L\ge1$ and $m=Ld\le n$ put

~~~math
                \gamma_L=4^{-L}\binom{2L}{L}\le L^{-1/2}.
~~~

Under the unconditioned law of a fresh block of $m$ positions, each value of the difference sum has probability at most $`\gamma_L^d`$, both at $\alpha$ and at $x$. Indeed the peak occurs at zero by Cauchy–Schwarz, and the two zero probabilities agree by exact transfer. At $\alpha$ the zero probability is the integral over the character torus of

~~~math
                      \prod_{j\lt m}\cos^2(\pi y_j),
~~~

where $`y_j`$ is the turn at $\alpha^j$. Apply Hölder to the $L$ successive blocks of size $d$. The turns in each block are independent Haar coordinates. Raising one block to power $L$ gives integral $`\gamma_L^d`$, proving the bound. The upper estimate on $`\gamma_L`$ also follows by multiplying the ratios $1-1/(2j)$ and using $`\sum_{j\le L}1/j\ge\ln L`$.

Suppose the lists have size at most $R$. At each tested cut $i\ge m$, given the allowed history, the unconditioned probability of a hit is at most $`R\gamma_L^d`$. Separate the cuts into residue classes modulo $m$. In each class every earlier test is determined by the present history. Thus when $`R\gamma_L^d\le1`$, the probability of at least $\epsilon n$ hits, conditioning only on the entire other copy, is at most

~~~math
                   m\,2^{\lceil n/m\rceil}
                     (R\gamma_L^d)^{\epsilon n/(2m)}
                   \qquad (m\le\epsilon n/2).                          \tag{3}
~~~

Indeed the first $m-1$ cuts cost at most $m-1$ hits. Some residue class has at least $\epsilon n/(2m)$ further hits. Take a union bound on the set of these cuts and condition successively, starting with the last.

For $R=e^{Kd}$ choose $L$ fixed with $\frac12\ln L\ge K+8/\epsilon$. Then (3) is at most $`e^{-c_{K,\epsilon}n}`$ for large $n$. The size condition on $m$ holds if $t$ is small enough in terms of $L,\epsilon$, since $d\ln2\le nt$ by independence on the first $d$ positions. All larger $t$ already give exponentially small total contribution. In the remaining terms require the other collision, condition on its words and drop the terminal requirement on the tested copy. This costs at most $U$ times the probability in (3). Sum using $`\sum_x U\le n`$ to prove the stated deletion bound.

## The entropy and the scale of the lists

Take $L=\lfloor1/(8t)\rfloor$ and $m=Ld$. We have $`m<n`$ for small $t$ by $d\ln2\le nt$. Moreover $U$ is at most the peak on the first $m$ positions, so

~~~math
                  nt\ge \tfrac d2\ln L,\qquad
                  \frac mn\le\frac1{4\ln L}.                           \tag{4}
~~~

For $`R=(c_\epsilon/\sqrt t)^d`$ choose $`c_\epsilon`$ small enough that $`R\gamma_L^d\le e^{-8d/\epsilon}`$. Thus (3) applies for small $t$ and is at most $m\exp(\ln2-3n/L)$. Conditioning on the terminal collision multiplies this upper bound by at most $e^{nt}$. As $nt\gg\ln n$ for large $n$ by the [short word estimate](one-ordinary-collision-series-and-a-local-differential-equation.md#unconditional-smoothness), the result is at most $e^{-c nt}$.

For (1) let $\lambda$ be the unconditioned law and $\nu$ the law conditioned on the collision. The relative entropy is $D(\nu\Vert\lambda)=nt$. The sum, over all $m\le i\le n$, of the conditional relative entropies of the blocks $[i-m,i)$ given their entire preceding bits, averaged under $\nu$, is at most $mnt$. This follows by the chain rule on single bit pairs, since each position belongs to at most $m$ such blocks. For each history, projecting to the final state of the block gives

~~~math
    \mathsf H_\nu(Z_i\mid\mathcal D_{i-m})
          \ge -d\ln\gamma_L
             - \mathbb E_\nu D\big(
                     \nu_{\rm block\mid past}\Vert
                     \lambda_{\rm block}\big).
~~~

Indeed the cross entropy against the unconditioned state law given the past is at least $`-d\ln\gamma_L`$. Averaging over $i$ and discarding the first $m-1$ sites proves (1) since $mt\le d/8$ and $(m/n)\ln L=O(1)$ by (4).

## Quotient coefficients and their residues

Under a collision the normalized algebraic state

~~~math
         \alpha^{-i}\sum_{j\lt i}(F_j-G_j)\alpha^j
~~~

determines, and is determined by, the last $d$ coefficients before $i$ of the integer quotient $D/P$, using zeros outside its support. To see this write $`H=(D/P)_{<i}`$ for the truncation in positions below $i$. Then $`D_{<i}=(PH)_{<i}`$. The polynomial $`T^{-i}(PH)_{\ge i}`$ has degree below $d$ and evaluates to minus the displayed state. Its coefficients are a triangular transform with unit diagonal, in reverse order on both sides, of $`H_{i-1},\ldots,H_{i-d}`$. This identity also holds without a collision using the causal integral power series $D/P$, since $P(0)=\pm1$. Consequently (1) and the list estimates hold for these quotient blocks too, using the fresh block bound at $\alpha$.

### Partial linear readings

Write $`V_i^\infty\in\mathbb Z^d`$ for this quotient block. For any $1\le r\le d$ one can take $r$ independent integer linear forms on it, chosen separately at each cut using the allowed history. When $dt/r$ is sufficiently small, take $`L_r=\lfloor r/(8dt)\rfloor`$. For the vector $`Y_i`$ of these readings we have

~~~math
        \frac1n\sum_{i=1}^n
              \mathsf H_\nu(Y_i\mid\mathcal D_{i-L_r d})
            \ge \frac r2\ln\frac r{dt}-O(r).
~~~

Indeed for any delay $Ld$ the peak bound becomes $`\gamma_L^r`$. In each fresh basis block choose $r$ columns with independent images in $\mathbb Z^r$. Their turns under a Haar character are independent Haar turns, because the induced map of tori is surjective. Discarding the other factors only increases the integral in the Hölder bound. The matrices are fixed given the history. The entropy proof now costs at most $`L_r dt\le r/8`$ and $`(L_r d/n)r\ln L_r=O(r)`$ by (4).

For lists of affine subspaces of codimension at least $\eta d$, the same peak bound with $r=\lceil\eta d\rceil$ holds for each entry. The integer points in an affine subspace, if nonempty, lie in a translate of a rational subspace of no larger dimension, by spanning their differences. They therefore prescribe the values of $r$ independent integer forms. Using the union bound over entries, (3) applies with $`R\gamma_L^r`$ in place of $`R\gamma_L^d`$. It suffices to take $\frac\eta2\ln L\ge K+8/\epsilon$ for the asserted exponential bound.

### Reduction modulo an integer

There is a further conclusion for every integer modulus $q\ge2$. Reduce the quotient block modulo $q$, writing the result as $`V_i\in(\mathbb Z/q)^d`$. For $L\ge q^2$, $m=Ld\le n$ one has

~~~math
     \frac1n\sum_{i=1}^n
         \big(d\ln q-\mathsf H_\nu(V_i\mid\mathcal D_{i-m})\big)
         \le \frac mn d\ln q+ mt+ C d e^{-cL/q^2}.                     \tag{5}
~~~

In fact the same fresh block proof over $\mathcal O/q\mathcal O$ bounds its peak by

~~~math
       \left(\frac1q\sum_{j=0}^{q-1}
              \cos^{2L}(\pi j/q)\right)^d
          \le q^{-d}\exp(Cd e^{-cL/q^2}),
~~~

by pairing $j,q-j$ and summing the Gaussian bound. The triangular transformation is invertible modulo $q$. The relative entropy argument now gives (5).

If $t\to0$ and $q^2t\to0$, take $L=\lceil q/\sqrt t\rceil$. Then (5) is $o(d)$, uniformly in this range. Indeed $Lt\to0$ and $L/q^2\to\infty$. Also $d/n\ll t/\ln(1/t)$ by (4) and $\ln q\le\frac12\ln(1/t)$ eventually. Hence even given the older bits, the quotient coefficients at a typical cut have entropy within $o(d)$ of the uniform value modulo every such $q$.

These bounds leave open the possibility of two collisions with large, unpredictable intermediate states. A uniform exponential bound on that remaining contribution is still needed.
