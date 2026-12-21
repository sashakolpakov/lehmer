# What an ordinary collision implies at a prime power reading

Use $2N$-bit primes $p$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Put $`S_N(x)=\ln|A_N(x)|`$ for the log number of distinct sums of subsets of $1,x,\ldots,x^{N-1}$. Let $q$ be prime, $m=\lceil N/q\rceil$, and choose two independent uniform binary polynomials $f,g$ on positions $0,\ldots,m-1$. Consider the probability

~~~math
         C_q(N,x)=\Pr\big(f(x^q)=g(x^q)\ \big|\ f(x)=g(x)\big).
~~~

The condition has positive probability since $f=g$ is allowed. We compare an ordinary collision with the very same pair of words read at the $q$-th power. At a single input Cauchy–Schwarz on each ordinary fiber gives

~~~math
      C_q(N,x)\ge |A_m(x^q)|^{-1}\ge |A_N(x)|^{-1}.
~~~

## A question about one conditional probability

**Theorem.** With $q$ tending to infinity through primes,

~~~math
 \boxed{\displaystyle
  \lim_{q\to\infty}\liminf_{N\to\infty}
            \max_{p,x}\frac{-\ln C_q(N,x)}{S_N(x)}
   =\begin{cases}
         0 &\text{under uniform growth},
         \\ 1 &\text{under failure}.
     \end{cases}}                                                       \tag{1}
~~~

The inner upper limit gives the same answer. Uniform growth means $`S_v(x)\ge cv`$ for an absolute $c>0$ at every sufficiently large $v$-bit prime for every multiplier of order at least $v$. As in the [joint reading theorem](joint-binary-readings-at-neighboring-rough-strides.md#two-evaluations-of-a-single-binary-polynomial), we may discard a vanishing fraction of primes $p$ and restrict to

~~~math
           S_N(x)/N<\epsilon,\qquad
           |S_{2N}(x)/S_N(x)-3/2|<\epsilon
~~~

for any fixed $\epsilon>0$, using zero for an empty maximum. Thus the positive problem is to find a $\delta>0$ such that, for arbitrarily large primes $q$ and then arbitrarily large $N$, all tested inputs satisfy

~~~math
                  \boxed{C_q(N,x)\ \ge\ |A_N(x)|^{-1+\delta}.}        \tag{2}
~~~

Under growth we have $`S_N\ge S_{2N}/2\ge cN`$, whereas $`-\ln C_q\le m\ln2`$. For the converse the conditioning costs information of its own. At a short width the ordinary reading could already have a log count comparable with $`S_N`$. We need the joint cost **in excess** of that conditioning.

More generally replace the condition by
$f(x^j)=g(x^j)$ for every $j$ in any fixed nonempty finite set $J$ of positive integers. Take $q>\max J$. Then (1)–(2) are unchanged. In fact the result applies to every sequence of integers $q$ whose least prime factor tends to infinity.

## The cost that survives at short lengths

Assume failure and use the [degree records (4) and normalized energy (5)](joint-binary-readings-at-neighboring-rough-strides.md#which-factors-can-have-a-large-correlation). The record unit $\alpha$ has degree $d$, log measure $H\to0$ and minimal polynomial $P$. Write $`P_j`$ for the minimal polynomial of $\alpha^j$, of degree $d$ and log measure $jH$. Put $T=nH$, with $`S_n(\alpha)\sim2T`$, $`S_{2n}(\alpha)\sim3T`$ and $d\ln(2n/d)=o(T)$. For monic integer polynomials of unit constant coefficient write $`h_F=\ln M(F)`$ and $`e(F)=E_F(n)/T`$, the normalized excess of the log volume of the first $n$ shifts over $`nh_F`$. Write $H'\sim H$ for the least positive log measure of a unit through degree $\lfloor d(\ln d)^5\rfloor$.

Put $`R=\prod_{j\in J}P_j`$. For a length $l$ let $`B_R(l)`$ be minus the log probability that $R$ divides $f-g$ over the integers for two independent fair binary polynomials of length $l$. This is exactly the cost of the conditioning at $\alpha$. It is nondecreasing in $l$, since convolving a distribution with a probability cannot increase its squared two-norm. For any fixed integer $v\ge\max J$, all the listed progressions of length $\lceil n/v\rceil$ fit in the first $n$ sites. Therefore

~~~math
                 B_R(\lceil n/v\rceil)\le |J| S_n(\alpha).
~~~

Take a common subsequence of the records as in the joint reading theorem, with

~~~math
       t_v=\lim B_R(\lceil n/v\rceil)/T,\qquad
                         t_*=\lim_{v\to\infty}t_v.
~~~

The latter limit exists by monotonicity. The constant in the correlation lemma there can be taken to be $`100(|J|+2)^2`$.

Here is the useful lower bound. For **any** sequence of monic integral multiples $F$ of $R$ with unit constant term, degree $o(T)$, bounded $e(F)$ and $`h_F=O(H)`$,

~~~math
                          \liminf e(F)\ge t_* .                       \tag{3}
~~~

Indeed use length $l=\lceil n/v\rceil$ for an arbitrary fixed $v$. Remainders modulo $F$ determine those modulo $R$. Collision entropy is at most Shannon entropy. The [projection entropy bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) applied to the lattice of all fitting multiples of $F$ gives

~~~math
       B_R(l)\le(l-\deg F)h_F+E_F(l-\deg F)+O(\deg F).
~~~

The shifts are a lattice basis by monic division. For late records $l>\deg F$, and the excess is at most $`E_F(n)`$ by monotonicity. Hence $`t_v\le\liminf e(F)+O(1/v)`$. The constant may depend on the sequence of multiples but is independent of $v$. Let $v$ tend to infinity. In particular, when $F$ comes from a fixed test stride $q$, the auxiliary parameter $v$ goes to infinity before $q$ changes.

## The new coordinate

Fix $q>\max J$ and let $w=\lceil n/q\rceil$. The negative log of the joint collision probability is $`B_{RP_q}(w)`$, by pairwise coprimality. This is at most $`(|J|+1)S_n(\alpha)`$ by comparison with log support. By [the collision estimate (1)](the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) there is a monic integral multiple $G$ of $`RP_q`$, with unit constant term, such that

~~~math
 \deg G=O_{J,q}(T/\ln(1/H)),\quad h_G=O_{J,q}(H),\quad
     B_{RP_q}(w)/T=w h_G/T+e(G)+o(1).
~~~

We used the [fixed width comparison](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) to replace $w-\deg G$ by $n$ in the excess. Remove cyclotomic factors exactly as in [the joint reading proof (9)–(10)](joint-binary-readings-at-neighboring-rough-strides.md#paying-for-every-exceptional-coordinate), retaining every marked factor. Thus there is a divisor $`P_q B`$ with $R\mid B$, all roots nontorsion, satisfying

~~~math
       B_{RP_q}(w)/T
                  \ge 1+h_B/(qH)+e(P_q B)-o(1) .                     \tag{4}
~~~

Both $`e(P_q B)`$ and $e(B)$ are bounded by the constant chosen above. By (3) **each** has lower limit at least $`t_*`$.

* If some root $\beta$ of $B$ is $\xi\gamma^q$ for $\gamma\in\mathbb Q(\beta)$ and a root of unity $\xi$, then $`h_B\ge qH'`$. Indeed $\gamma$ is a nontorsion algebraic unit in the degree cutoff with absolute logarithmic height $1/q$ times that of $\beta$. In this case use (3) on $`P_q B`$ in (4), giving at least $`2+t_*-o(1)`$.
* Otherwise use (3) on $B$ itself and [the correlation lemma (7)](joint-binary-readings-at-neighboring-rough-strides.md#which-factors-can-have-a-large-correlation). With $`E_q=\lim e(P_q)`$ and $`b_q`$ the limiting maximum negative pairing there, (4) is at least $`1+E_q+t_*-b_q-o(1)`$.

These estimates hold along subsequences of either type. Since $`E_q\le1`$ and $`b_q\ge0`$, subtraction of the conditioning cost gives

~~~math
       \liminf\frac{B_{RP_q}(w)-B_R(w)}T
                      \ge 1+E_q-b_q-(t_q-t_*).                       \tag{5}
~~~

As the least prime factor of $q$ tends to infinity, $`E_q\to1`$, $`b_q\to0`$ and $`t_q\to t_*`$. Thus the right side tends to two. The upper bound is $`S_n(\alpha)/T=2+o(1)`$ by the conditional Cauchy–Schwarz bound.

## Preservation of the conditioning at the prime

For fixed $q$ round $n$ up to a multiple of $q$, leaving $w$ unchanged. Use the [joint repetition and reduction](joint-binary-readings-at-neighboring-rough-strides.md#returning-to-the-prime-field) with the list $`J\cup\{q\}`$. The simultaneous binary partitions of both the full tuple and its projection to $J$ are products over the auxiliary residue classes. Each negative log collision probability therefore multiplies by the same auxiliary prime. The $o(N)$ extra bits change each cost by at most $o(N)$, since adding a bit lowers collision probability by a factor of at most two by retaining pairs with equal new bits. After reduction all equalities in either tuple are preserved by the full binary partition. Thus the normalized difference in (5), divided by $`S_n(\alpha)/T`$, transfers to all sufficiently large $N$ on a positive fraction of primes at each fixed $q$ and tolerance. This proves (1).

For a count with no probabilities, write $`D_{q,J}`$ for the set of $h(x^q)$ from ternary words $h$ of length $m$ with $h(x^j)=0$ for $j\in J$. Under these constraints $h=f-g$ with the stated conditional law has its largest point probability at zero. Indeed after fixing the common tuple at $J$, the two outputs at $q$ are independent with the same law, whose autocorrelation is largest at zero by Cauchy–Schwarz. Averaging preserves this property. Thus

~~~math
          C_q(N,x)^{-1}\le |D_{q,J}|\le |A_N(x)-A_N(x)|,
~~~

using the generalized conditioning in $`C_q`$. On the constructed inputs the upper bound has log $`(1+o(1))S_N(x)`$ to any prescribed tolerance by [the difference count (13)](joint-binary-readings-at-neighboring-rough-strides.md#returning-to-the-prime-field). Hence (1) holds also with the ratio $`\ln|D_{q,J}|/\ln|A_N(x)-A_N(x)|`$, using $`|D_{q,J}|\le3^m`$ under growth.

The [all-stride lower bound (1)–(2)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#all-strides-with-one-common-dimension) gives some unconditional improvement on the elementary probability bound. When $`S_N/N\to0`$ and $`S_{2N}/S_N\to3/2`$, uniformly in prime $q$,

~~~math
             C_q(N,x)\ge
        \exp\left[-S_N(x)\left(1-(1-o(1))
                      \min\{1,\ln q/\ln N\}\right)\right].
~~~

This follows already from the size of the available output alphabet. At a fixed $q$ it gives no fixed positive exponent saving in (2). Establishing (2) remains open.
