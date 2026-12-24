# A lower bound on every subset of an almost linear random sample

## A statement at every prime

Take any $n$-bit prime $p$ and any $x$ of order at least $n$ in its multiplicative group. Choose $m$ positions uniformly without replacement from $[0,n)$, forming $I$. Put

~~~math
         Z=\frac{\ln n}{\ln\ln n},\qquad
         b=\ln\frac{n}{mZ^2},\qquad a=\frac{b}{\ln n}.
~~~

**Theorem.** If $b\to\infty$ and $a\to0$, with probability tending to one,

~~~math
 \boxed{\displaystyle
     \min_{\varnothing\ne J\subseteq I}
        \frac1{|J|}\ln\left|\sum_{i\in J}\{0,x^i\}\right|
                \ge\left(\tfrac12-o(1)\right)a\ln(1/a).}             \tag{1}
~~~

The estimate is uniform in $p,x$. Only the sample is random. In particular no positions have to be removed before the minimum is taken. For fixed $A>2$ and $m=\lfloor n/(\ln n)^A\rfloor$ the right side becomes

~~~math
           \left(\frac{A-2}2-o(1)\right)
                         \frac{(\ln\ln n)^2}{\ln n}.
~~~

For any fixed relative loss in (1) the failure probability is at most $\exp(-c b/a)$ for some $c>0$ depending on that loss. The rate in (1) still tends to zero. It gives no positive absolute lower bound on the log count divided by $n$ for the full word.

## Choosing groups of positions

Write $`S_J(x)`$ for the log count in (1). Fix $`0<\epsilon<1/4`$ and put

~~~math
                 u=\frac{1-\epsilon}2 a\ln(1/a).
~~~

We may assume that the least $`S_J(x)/|J|`$ over **all** nonempty subsets of the original $n$ positions is below $u$. Otherwise the claim holds deterministically. By the [common lift (1)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement), since $u\to0$ there is a nontorsion algebraic unit $\alpha$ of degree at most $n$ such that

~~~math
             S_J(x)\ge S_J(\alpha)-o(u)|J|
~~~

simultaneously on all sets of positions. Indeed the transfer loss divided by the rate on the minimizing set tends to zero. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness give $`H=\ln M(\alpha)\ge c_0 Z^{-3}`$ with absolute $`c_0>0`$.

Take $`R=C_\epsilon Z^2\ln n`$ with $`C_\epsilon`$ sufficiently large. There is a prime $r\in[R,2R]$ such that

~~~math
                   U=\ln M(\alpha^r)=rH
                      \ge 100\epsilon^{-1}\ln\ln n .
~~~

Indeed $Z^2\ln n=Z^3\ln\ln n$, and by the [exceptional stride bound](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle) only $O(\ln n/\ln R)$ primes in this range can reduce the degree. This is smaller than the number of primes there by the prime number theorem. We fix one such prime before seeing the sample.

## How to specify a low-cost set

Use the lattice costs $`C_t(J)`$ of the [change-of-price inequality (6)](the-sharp-rate-on-every-nonempty-subset-of-random-rows.md#a-nonzero-minor-bounds-the-cost-of-changing-the-price). It suffices that $`C_u(J)=u|J|`$ for every subset of the sample. Indeed the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) at auxiliary integer $\lfloor u^{-2}\rfloor$ then bounds the negative log largest atom at the unit by $`(1-o(1))u|J|`$ from below, as in the [sampling theorem (4)](the-sharp-rate-on-every-nonempty-subset-of-random-rows.md#a-general-sampling-theorem). Apply the transfer bound at the prime.

A violation gives a nonempty $D\subseteq I$ of size $h$ consisting of the active positions of a minimizing lattice at price $u$. As in that calculation,

~~~math
             \frac{C_U(D)}U
                 \le h\left(\frac uU+\frac{2u}{\ln(1/(2u))}\right)
                 \le (1-3\epsilon/4)ah .                              \tag{2}
~~~

Indeed $\ln(1/a)\le\ln\ln n$ eventually, and $\ln(1/(2u))\sim\ln(1/a)$. A singleton has cost $U$ by the determinant bound on powers of $\alpha^r$, so $h\ge1/a$.

Set $\delta=1-\epsilon/8$. Starting with the empty set add any position of $D$ increasing $`C_U`$ by more than $\delta U$ until none is available. The resulting $K$ has size $k\le (1-\epsilon/2)ah$. Also $D$ lies in the set

~~~math
        B_K=\{i\in[0,n):C_U(K\cup\{i\})-C_U(K)\le\delta U\}.
~~~

On each residue class modulo $r$ the score $`C_U`$ is $U$ times cardinality on every subset, by the [one-class estimate (7)](the-sharp-rate-on-every-nonempty-subset-of-random-rows.md#reducing-a-violation-to-a-small-set-of-labels). Intersect $`B_K`$ with each of the $r$ classes and use monotonicity and submodularity as in that proof. This gives

~~~math
     |B_K|\le\frac{r C_U(K)}{(1-\delta)U}
                   \ll_\epsilon r a h\ll_\epsilon bZ^2 h .           \tag{3}
~~~

## The probability calculation

At fixed $h$ expose the sample as an ordered draw. For a given $k$ and given slots for $K$, expose those slots first, discarding any selection with $`C_U(K)>(1-3\epsilon/4)ahU`$. This cutoff uses the size $h$ of the putative witness, by monotonicity and (2). Since $`B_K`$ contains $K$, the favorable proportion among the remaining positions is no larger than $`|B_K|/n`$. To find $D$ we need at least $h-k$ more hits. The probability of this is at most

~~~math
      \binom{m-k}{h-k}\left(\frac{|B_K|}{n}\right)^{h-k}
             \le\left(C'_\epsilon b e^{-b}\right)^{h-k},
~~~

using $h-k\ge h/2$ and (3). This estimate uses just the probability of hitting a fixed collection of slots without replacement.

There are at most $m^k\le\exp((1-\epsilon/2)bh)$ choices of slots. Since $k/h\le a=o(1)$ and $\ln b=o(b)$, the total probability for fixed $h,k$ is at most $\exp(-\epsilon b h/4)$ eventually. Sum over at most $h+1$ values of $k$ and all $h\ge1/a$. This gives the claimed exponential probability bound. Letting $\epsilon$ decrease sufficiently slowly proves (1).

## One permutation and a tradeoff with the failure probability

For each fixed $`0<\lambda<1`$ the same proof gives

~~~math
 \Pr\left\{\min_{\varnothing\ne J\subseteq I}
      S_J(x)/|J|<\tfrac{\lambda}2 a\ln(1/a)\right\}
                      \le n^{-((1-\lambda)/\lambda-o(1))}.             \tag{4}
~~~

In fact take fixed $`\lambda<\lambda'<\lambda''<1`$, set $u=(\lambda'/2)a\ln(1/a)$ and take the constant in $R$ sufficiently large and $\delta$ sufficiently close to one that $k\le\lambda''ah$. We have $h\ge1/(\lambda''a)$ since the first position always has cost $U$ and $k\ge1$. The exponent after the slot count is at most $-(1-\lambda''-o(1))bh$. Summing and then taking $\lambda''$ arbitrarily close to $\lambda$ proves (4).

In particular randomly permute all $n$ positions. With probability tending to one, (1) holds simultaneously on all subsets of **every cyclic window of $m$ positions** in this order. Use windows of length $2m$ starting at multiples of $m$ between zero and $n-1$. Each prescribed window fits inside one of these, $b$ changes by only $\ln2$ in magnitude, and the number of tests is $n^{o(1)}$. Apply (4) with a fixed loss and then let the loss go to zero sufficiently slowly.

## Denser samples

For comparison let $`H_0=1/(4 Z^3)`$, and suppose $m\le n$ and $mZ^2/n\to\infty$. Then with probability tending to one,

~~~math
 \boxed{\displaystyle
         \min_{\varnothing\ne J\subseteq I} S_J(x)/|J|
                                  \ge (1-o(1))\,nH_0/m.}              \tag{5}
~~~

We detail the use of a lower bound instead of the unknown measure at the lift. Put $`w=nH_0/m`$. Then $w=o(1/Z)$ and $w\ln m=o(\ln(1/w))$. Use $u=(1-\epsilon)w$ and the same split according to the minimum on the full list as above. In the case requiring a lift we have $`H\ge H_0`$ for large $n$ by [Voutier's theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=3) for degrees at least three, eventual monotonicity of $\ln\ln t/\ln t$, and bounded-degree finiteness. The same argument works with any positive fixed multiple of $Z^{-3}$ known to lower bound all the lifted log measures.

Select a prime preserving the degree between $R$ and $2R$ at

~~~math
               R=\sqrt{w\ln m\ln(1/w)}/H_0.
~~~

Indeed $R/\ln n\to\infty$ since $`H_0\le w`$, $\ln m\sim\ln n$ and $w\ln m=o(\ln(1/w))$. Write $`U_0=rH_0`$ and $U=rH$. In (2) the bound on $`C_U(D)/U`$ is now at most

~~~math
          hu\left(\frac1{U_0}+\frac2{\ln(1/(2u))}\right)
                           \le (1-\epsilon/2)hw/U_0 .
~~~

Consequently $`h\ge U_0/w`$. Use $\delta=\epsilon/8$ to get $`k\le wh/(\delta U_0)`$ and $`|B_K|/n\le(1-\epsilon/4)h/m`$. The [sampling estimate for every size](the-sharp-rate-on-every-nonempty-subset-of-random-rows.md#counting-possible-failures-at-every-size) now applies since $`w\ln m=o(U_0)`$. Thus (5) follows. In particular, for each fixed loss the failure probability is at most $`\exp(-c_\epsilon U_0/w)`$, smaller than any fixed inverse power of $n$.
