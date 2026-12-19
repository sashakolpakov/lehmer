# Predictable parities on a short power stride

We give a converse to the [prime-cycle parity bound](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md) using extra observations that depend only on the original bits. We keep a **single fixed parity determined by the first half sum**. At a sufficiently large fixed prime stride, uniform growth implies almost perfect prediction given the total and a random binary linear map with one output bit per four input bits. If growth fails, at every fixed stride the map gives exponentially little extra advantage, and predictability tends to zero at **any** rate of failure.

Without the extra observations we give two bounds. Under growth a stride of order $\ln j$ suffices for almost perfect recovery of the subsampled word in a block of width $2^{j+1}$. For a joint parity deficit the stride can be as small as order $1+\ln(1+\ln(2n/d))$, where $d$ is the degree of the unit giving the ordinary partition.

## An exact test with a fixed prime stride

Put $n=2^j$ and select an [entropy minimizing pair](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient) at prime bit length $4n^2$. Write $b$ for the entropy per site in nats of the length $2n$ fair binary sum. For an integer stride $1\le q\le n$, take $w=\lfloor n/q\rfloor$, $W=2w$ and independent fair bits $B=(B_0,\ldots,B_{W-1})$. Form the two ordinary prime-cycle readings

~~~math
       A_q=\sum_{i=0}^{w-1} B_i x^{qi},\qquad
       Z_q=\sum_{i=0}^{W-1} B_i x^{qi}.
~~~

Before seeing the bits, choose a nonzero linear parity $f$ of the first $w$ positions taking the same value on words of equal $A_q$. For instance one can take the lexicographically first solution of this finite system with the zero solution excluded. Such a parity exists at all sufficiently large $j$, as shown below.

Independently choose an $r$-by-$`W`$ matrix $M$ of independent fair bits and reveal $M$ and $MB$ over $\mathbb F_2$. Put

~~~math
            D_q(r;f)=\mathbb E
                 \left|\mathbb E[(-1)^f\mid Z_q,M,MB]\right|.
~~~

This is twice the optimal prediction advantage. It is a rational number computable by counting in each fiber for each matrix. The zero-row case uses just the total.

**Theorem.** With $r=\lfloor W/4\rfloor$ the following alternatives hold.

* Under uniform exponential growth there is a fixed odd prime $q$ for which $D_q(r;f)\ge1-\exp(-cW)$ at every sufficiently large $j$, simultaneously for every choice of $f$. In fact this holds at each sufficiently large fixed odd prime.
* If growth fails, at every fixed positive integer $q$ and all sufficiently large $j$,

~~~math
          \boxed{\displaystyle
           D_q(r;f)\le C\exp(-c/(qb))+\exp(-cW)}                      \tag{1}
~~~

for every such parity. In particular the bias tends to zero.

Here uniform growth means at least $\exp(c m)$ ordinary subset sums at every sufficiently large prime of bit length $m$ for every multiplier of order at least $m$, for some absolute $c>0$. Thus any positive limsup at a single fixed stride suffices. Even just the existence of a fixed odd prime stride giving a positive limsup for the first parity in lexicographic order is equivalent to uniform growth. We have not established that positive limsup.

## The random linear observations

For any deterministic reading $Z$ of a uniform $W$-bit word, let $k_z$ denote the size of its fiber at $z$, and let $d_z$ be the absolute mean of a sign on this fiber. Given $Z=z$ let $D_z(r)$ be the expected absolute posterior mean after the $r$ observations. Then

~~~math
  \begin{aligned}
       1-D_z(r)&\le 2(k_z-1)2^{-r},
       \\ 0\le D_z(r)-d_z&\le \sqrt{2^r/k_z}.
  \end{aligned}                                                       \tag{2}
~~~

For the first inequality any two distinct words have equal matrix outputs with probability $2^{-r}$. Use a union bound over alternatives. If there are no alternatives the sign is known.

For the second, write $s_a$ for the sign on word $a$ and $m_z$ for its signed mean in this fiber. At fixed $M$ the increase of the absolute mean is bounded above by

~~~math
      k_z^{-1}\sum_y
                \left|\sum_{a:\,Z(a)=z,\,Ma=y}(s_a-m_z)\right|.
~~~

The sum of the squares of the inner sums has expectation
$`(1-2^{-r})\sum_{a:\,Z(a)=z}(s_a-m_z)^2\le k_z`$ by expansion and the zero total of the centered signs. Cauchy–Schwarz gives (2). The lower bound is Jensen's inequality.

Write $D(r)$ for the average over $z$. In terms of the collision probability of independent readings $Z,Z'$ and the number of possible totals, (2) yields

~~~math
  \begin{aligned}
      1-D(r)&\le 2^{1-r}\big(2^W\Pr(Z=Z')-1\big),
      \\ D(r)-D(0)&\le \sqrt{2^{r-W}|\mathop{\mathrm{supp}} Z|}.
  \end{aligned}                                                       \tag{3}
~~~

The second bound follows by summing $\sqrt{k_z}$ and applying Cauchy–Schwarz once more.

### Averaging the number of observations

There is also an exact approximation on averaging $r$ uniformly from $0$ through $W$. At each fiber use the second estimate of (2) below $\log_2 k_z$ and the first at and above it. The errors have bounded sum by geometric series, including any rounding at the threshold. Therefore

~~~math
 \boxed{\displaystyle
     \frac1{W+1}\sum_{r=0}^W D(r)
        =\frac{\mathsf H(Z)}{W\ln2}
           +\frac{\mathbb E[d_Z\log_2 k_Z]}{W}
           +O(1/W).}                                                  \tag{4}
~~~

Indeed $\mathbb E\log_2 k_Z=W-\mathsf H(Z)/\ln2$. This calculation holds even when the sign is an arbitrary function of the word. At $q=1$ and for the tested parities, the second term is at most $D_1(0;f)\ll \exp(-c/b)$ by the [prime-cycle bound (1)](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md). Hence under failure the left side equals $(1+o(1))b/\ln2$, since $b\gg(\ln j/j)^3$ by the [minimum criterion](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls). Under growth the left side stays bounded below.

## The powered partition at the selected prime

By the [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) the chosen pair has the identical labeled binary partition at width $2n$ as a nontorsion algebraic unit $\alpha$ of degree $d<2n$ minimizing the native entropy at this width. Take $\alpha$ from an irreducible factor vanishing at $x$ of any nonzero signed binary collision as in that proof.

This immediately gives the **entire** binary partition at width $W$ for $\alpha^q$ and $x^q$. Insert zeros off the progression, since $q(W-1)<2n$. The same applies to the left half. In particular if $d_q$ denotes the degree of $\alpha^q$, the first $\min(w,d_q)$ coefficient forms of the left reading in its integral power basis, reduced modulo two, give independent parities determined by $A_q$. Independence follows by restricting to the first $\min(w,d_q)$ sites. This proves the existence assertion.

The minimal polynomial of $\alpha$ has exponent gcd one. Indeed its entropy per site at $2n$ is less than $\ln2$ by the same minimum theorem. If the polynomial were $P_0(T^a)$ for $a\ge2$, splitting into residue classes of exponents modulo $a$ would add the entropies of words at $\alpha^a$ of positive lengths strictly below $2n$, omitting empty classes. This follows by linear independence of $1,\alpha,\ldots,\alpha^{a-1}$ over the field of $\alpha^a$ by degrees. The rate at each shorter length is at least that at $2n$ at $\alpha^a$, by decreasing entropy increments. The inequality is strict if the latter rate is below $\ln2$, since the first increment is $\ln2$. In either case the resulting weighted rate is strictly above the minimum at $2n$, a contradiction.

By the [all-prime equivalence](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md), under uniform growth there is $h>0$ bounding the log Mahler measure of every nontorsion unit from below. For every odd prime $q$,

~~~math
                 H_q=\ln M(\alpha^q)\ge qh .                           \tag{5}
~~~

Indeed in the [exact factorization of a stride (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) one has $q=tu$ and $`u\mid 2\varphi(\mathop{\mathrm{rad}}(t))`$. Thus $t=1$ is impossible for odd prime $q$, so $t=q$ and the displayed inequality follows from the log measure formula there. We only need $d_q\ge d/q$, which follows directly by adjoining a $`q`$th root.

## Opposite estimates at a fixed stride

Suppose first that uniform growth holds. Write

~~~math
       \delta(q)=\exp(-(e^{2qh}-1)/2).
~~~

By (5), the [one-site collision bound (2)](../2026-12-18/a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) and the equality of powered partitions,

~~~math
         2^W\Pr(Z_q=Z'_q)\le (1+\delta(q))^W\le\exp(W\delta(q))       \tag{6}
~~~

for every odd prime $q\le n$. Choose $q$ sufficiently large that $\delta(q)<(\ln2)/8$. At $r=\lfloor W/4\rfloor$ the first estimate in (3) gives the asserted exponential error. In fact the proof of (2) shows that except with exponentially small probability the full word is determined by these observations.

Suppose instead growth fails. Monotonicity of entropy under independent addition gives

~~~math
               b_q=\mathsf H(Z_q)/W\le 2nb/W\le 2qb.
~~~

The [prime-cycle parity estimate (1)](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md) gives $D_q(0;f)\le C\exp(-c/(qb))$. The [abelian atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`\ln|\mathop{\mathrm{supp}} Z_q|\le96W b_q`$. At fixed $q$ we have $b_q\to0$, so (3) proves (1).

## Strides with no extra observations

Under growth let $q$ be an odd prime in $[K\ln j,2K\ln j]$ for sufficiently large fixed $K$. Such primes exist by Bertrand's postulate. Then $W\delta(q)\to0$ by taking $2Kh>1$. The expected number of other words with the same total is at most $\exp(W\delta(q))-1=o(1)$ by (6). Thus almost every word is a singleton of its fiber and **every** parity has bias $1-o(1)$. If instead growth fails and $b\ln j\to0$, every eligible parity at these same strides has bias tending to zero by the preceding bound for $D_q(0;f)$.

For a shorter stride use the joint entropy of a basis $F$ of all parities of the first $w$ sites determined by $A_q$. Write $a$ for the number of basis elements. The quantity

~~~math
           J_q=1-\frac{\mathsf H(F\mid Z_q)}{a\ln2}
~~~

is independent of the basis and computed from the original partitions. By the [joint parity estimate (2)](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md), $J_q\le C\exp(-c/(qb))$. On the other hand under uniform growth and at odd prime strides,

~~~math
        \mathsf H(F\mid Z_q)\le\mathsf H(B\mid Z_q)
                        \le\ln\big(2^W\Pr(Z_q=Z'_q)\big)
                        \le W\delta(q) .
~~~

The middle inequality follows by Jensen applied to the log fiber size. Since $a\ge\min(w,d_q)$, we have $W/a\le \max(2,2n/d)$. Consequently

~~~math
       \boxed{\displaystyle
       1-J_q\le\frac{\max(2,2n/d)}{\ln 2}\,
                     \exp(-(e^{2qh}-1)/2).}                            \tag{7}
~~~

Choose

~~~math
      R=2n/d,\qquad q\text{ an odd prime in }
              [K(1+\ln(1+\ln R)),2K(1+\ln(1+\ln R))] .
~~~

For large enough fixed $K$ this gives $J_q\ge 1/2$ uniformly for all sufficiently large widths under growth, since $e^{2qh}\ge e^{2Kh}(1+\ln R)^{2Kh}$. It gives $J_q\to1$ if $R\to\infty$. Under failure $J_q\to0$ whenever $b(1+\ln(1+\ln R))\to0$. In particular if $d\ge n/j^C$ for a fixed $C$, this last condition only requires $b\ln\ln j\to0$. These statements for selected indices hold along any subsequence satisfying the indicated conditions.

### An explicit stride from a drop in the minimum

One can weaken the rate hypothesis by using a subsequence of drops. Let $a_j$ denote the minimum rate at width $2^j$, so $b=a_{j+1}$. If growth fails, then infinitely many $j$ satisfy

~~~math
                 a_j-a_{j+1}\ge j^{-4}.
~~~

Indeed otherwise telescoping to zero would give $a_j=O(j^{-3})$, contradicting $a_j\gg(\ln j/j)^3$. At these indices the [upper bound for the half entropy](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls) gives $d\gg n/j^5$. At every width take $q_j$ to be the least odd prime at least the following expression, with $K$ a fixed positive integer.

~~~math
          K\max\{\ln\ln j,1+\ln(1+\ln(2n/d))\}.
~~~

This rule yields $J_{q_j}\to1$ under growth for sufficiently large fixed $K$ by (7). Under failure, at the infinitely many indices just selected, the rule gives $q_j=O_K(\ln\ln j)$. Hence if $b\ln\ln j\to0$ we have $\liminf_j J_{q_j}=0$ for every fixed $K$. This last rate hypothesis holds, for instance, under failure and the [Abel bound (1)](abel-means-of-failed-tests-and-the-radius-of-the-parity-series.md#the-two-series), by the integral estimate there.

The shorter stride controls a joint deficit. It need not give a predictable individual parity without extra observations. The fixed-stride test (1) avoids the rate qualification by using its random binary linear map.
