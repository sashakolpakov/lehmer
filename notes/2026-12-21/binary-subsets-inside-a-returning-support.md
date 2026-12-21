# Binary subsets inside a returning support

## The support and its binary sums

Fix a nontorsion algebraic unit $\theta$ with $0<H=\ln M(\theta)\le 1/20$. Use the [disjoint coefficient at the Bessel transition](one-disjoint-coefficient-at-the-bessel-transition.md). In particular, set

~~~math
 z=\frac{e^H-1}{2},\qquad b=\frac{1-e^{-H}}2,\qquad
 C=\lim_{n\to\infty}\frac1n\ln\left(A_{n,k}z^{2k}\right),
 \qquad k=\lfloor nb/2\rfloor ,
~~~

where $A_{n,k}$ counts ordered pairs of disjoint $k$-subsets of positions $0,\ldots,n-1$ with equal sums of powers. All logarithms are natural. Fix $0<r\le1$ and put

~~~math
                    a=2br,\qquad m=2\lfloor an/2\rfloor .
~~~

Call an $m$-set $S$ of positions **returning** if it can be partitioned into two sets of the same size with equal sums of powers of $\theta$. Write $\mathcal F$ for the family of these supports. It is nonempty for all sufficiently large $n$. For any $m$-set $S$ put

~~~math
 \begin{aligned}
 N_S(y)&=\#\left\{U\subseteq S:\sum_{i\in U}\theta^i=y\right\},
 \\ B(S)&=2^{-m}\sum_y N_S(y)^2 .
 \end{aligned}
~~~

Thus $\ln B(S)$ is the loss in collision entropy from $m\ln2$ when one observes the sum of a uniform binary word on $S$. The definition of $\mathcal F$ requires a collision at the center. We bound the total over **all** readings. For $S$ uniform in $\mathcal F$,

~~~math
          \boxed{\displaystyle
          \limsup_{n\to\infty}\frac1n\ln\mathbb E_{\mathcal F} B(S)
                   \le 4C.}                                         \tag{1}
~~~

Sampling a uniform ordered pair counted by $A_{n,m/2}$ and taking its union instead gives the upper bound $2C$. Both bounds use the same $C$ for every $r$, including $r=1/2$ at the defining coefficient and $r=1$ at twice that density. The width limit always comes first at the fixed unit.

For Salem numbers with $H\to0$, the right side of (1) is $O_\epsilon(H^{3-\epsilon})$ for each fixed $0<\epsilon<1/4$ by the [signed return bound (2)](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates). In this case we will also show that after deleting $O_\epsilon(n H^{2-\epsilon})$ sites from a typical $S$, the same retained set has **all binary sums distinct at every integer power** $\theta^j$ for $j\ge2$. This conclusion transfers to a range of powers growing exponentially in the bit length at a positive proportion of primes.

## Two finite comparisons

For a multiplier $u$ let $M_u(T)$ count all signings of $T$ with $\sum_{i\in T}\sigma_i u^i=0$, without balancing the signs. Include the empty signing. Write

~~~math
              Z_n(u,w)=\sum_{T\subseteq[0,n)} w^{|T|}M_u(T).
~~~

Let $M(S)$ count the balanced returning signings at $\theta$ on $S$, so its sum over $m$-sets is $A_{n,m/2}$. First, for $w\ge0$,

~~~math
                 w^m\sum_{|S|=m}M(S)^2\le Z_n(\theta,w)^2 .         \tag{2}
~~~

Extend two signings by zero to the whole interval. Their half sum and half difference are returning ternary words with disjoint supports of total size $m$. The map is injective, since adding and subtracting recovers the signings.

Second, for $0<w\le1/2$, $v\ge0$ and any multiplier $u$,

~~~math
   w^m\sum_{|S|=m}M(S)\sum_{T\subseteq S} v^{|T|}M_u(T)
                  \le Z_n(\theta,w) Z_n(u,2wv).                     \tag{3}
~~~

Indeed, for a fixed $T$ prescribe arbitrary signs at its sites in the first word. Drop the size and balance restrictions on the remaining sites. They must hit a prescribed target. Their weighted count at that target is a Fourier coefficient of

~~~math
        \prod_{i\notin T,\ 0\le i\lt n}
             (1+2w\Re\chi(\theta^i))
~~~

on the character torus of $\mathbb Z[\theta]$, with $\chi$ taking values on the unit circle. This product is nonnegative. Every coefficient is therefore at most its constant coefficient in modulus, and the latter is at most $Z_n(\theta,w)$ by adding the omitted sites. The prescribed signs together cost $(2w)^{|T|}$ after summing over them. Multiply by $v^{|T|}M_u(T)$ and sum. Both proofs work in a finite cyclic group of odd order, where division by two in (2) is valid.

At $u=\theta$ and $v=1/2$, the inner sum in (3) is exactly $B(S)$. A difference of two binary words has a signed support $T$ and has $2^{m-|T|}$ possible completions on the other sites. Thus both (2) and the weighted sum of binary collision counts in (3) have the same upper bound.

## Choosing the weight and counting supports

We give the details of the weight choice because the supports are sampled without multiplicity in (1). In the notation of the [balanced signed coefficients](one-disjoint-coefficient-at-the-bessel-transition.md#the-balanced-signed-coefficients), let

~~~math
 Q(t)=\lim_n n^{-1}\ln\sum_l A_{n,l}(ze^t)^{2l},
 \qquad c(s)=\inf_t(Q(t)-2st).
~~~

We use $Q(t)=\lim_n n^{-1}\ln Z_n(\theta,ze^t)$ when $ze^t\le1/2$, $Q(0)\le2C$, and concavity of $c$ with $c(0)=0$, $c(b)\ge0$, $c(b/2)=C$. The [exact integer limit](one-disjoint-coefficient-at-the-bessel-transition.md#hitting-the-exact-integer) gives

~~~math
    \lim_n n^{-1}\ln\left(A_{n,m/2}z^m\right)=c(rb).
~~~

This includes $r=1$. Indeed $Q(2)\ge4H$ and $Q(0)\le H$ in the cited proof. Since all slopes defining $Q$ are at most twice the largest attainable limiting density per side, that density is at least $3H/4>b$.

Apply (2) and (3) with $w=ze^t$ and multiply by $e^{-mt}$. In each of the two cases we get the logarithmic upper rate

~~~math
 \limsup_n n^{-1}\ln\left(z^m\sum_{|S|=m}M(S)D(S)\right)
      \le 2c(rb/2),\qquad D(S)=M(S)\ \text{or}\ B(S).                \tag{4}
~~~

Indeed the bound before taking the infimum is $2Q(t)-2rbt$. It suffices to use $t\le2$, where $ze^t<1/2$, since beyond $2$ the secant from $0$ to $2$ gives slope at least $3H/2>rb$ for $Q$.

Cauchy–Schwarz applied to $M(S)$ gives the first bound below. The last follows since every support in the family has a signing.

~~~math
 \begin{aligned}
 2c(rb)-2c(rb/2)
 &\le \liminf_n n^{-1}\ln(|\mathcal F|z^m)
 \\ &\le \limsup_n n^{-1}\ln(|\mathcal F|z^m)\le c(rb).
 \end{aligned}                                                       \tag{5}
~~~

The useful interpolation inequalities are

~~~math
           c(rb/2)\le(2-r)C,\qquad
           c(rb)\ge\frac{2(1-r)}{2-r}c(rb/2).
~~~

For both use the chord from $rb/2$ to $b$, evaluating at $b/2$ and $rb$ respectively. Thus $2c(rb/2)-c(rb)\le2C$. Dividing (4) for $B(S)$ by $A_{n,m/2}z^m$ proves the bound for the uniform signing. Dividing instead by $|\mathcal F|z^m$ and using $M(S)\ge1$ on $\mathcal F$ gives the bound $4c(rb/2)-2c(rb)\le4C$ in (1).

For the rarity of the conditioning event let $P_n$ be its probability for a uniform $m$-set and put $h(a)=-a\ln a-(1-a)\ln(1-a)$. By (5), Stirling and the same two chords,

~~~math
 \boxed{\begin{aligned}
 -2r C
 &\le \liminf_n\big(n^{-1}\ln P_n+h(a)-a\ln(1/z)\big)
 \\ &\le \limsup_n\big(n^{-1}\ln P_n+h(a)-a\ln(1/z)\big)
           \le 2\max(r,1-r)C .
 \end{aligned}}                                                      \tag{6}
~~~

For the upper bound on $c(rb)$ interpolate to $b/2$ using $0$ when $r\ge1/2$ and $b$ otherwise. At $r=1/2$ the error in (6) is bounded by $C$ on each side. At $r=1$ the main term $a\ln(1/z)-h(a)$ equals $-H+(1-e^{-H})\ln2$.

## All higher powers on one retained set

Let $\ell_j(S)$ be the largest size of a signed return supported inside $S$ at $\theta^j$, taking zero if only the empty return occurs. For any $j\ge2$ and $\lambda>0$, (3) at $w=z$, $v=e^\lambda$ gives

~~~math
 |\mathcal F| z^m\mathbb E_{\mathcal F} e^{\lambda\ell_j(S)}
      \le Z_n(\theta,z) Z_n(\theta^j,2ze^\lambda).                    \tag{7}
~~~

Assume now that $\theta$ has a positive real conjugate $e^H$, as for a Salem number. Fix $0<\epsilon<1/4$ and take $H$ sufficiently small. With $z_l=(e^{lH}-1)/2$ we claim

~~~math
 \ln Z_n(\theta,z)\ll_\epsilon nH^{3-\epsilon},
 \qquad
 \ln Z_n(\theta^j,z_l)\ll_\epsilon nH^{3-\epsilon}
                          \quad(l=2,3,\ j\ge l).                     \tag{8}
~~~

The first is the [real conjugate bound (2)](../2026-12-20/the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates). To make the second uniform even for large $j$, take $d'=\lfloor j/l\rfloor$ and $\eta=e^{jH/d'}$. This is an algebraic unit and $lH\le\ln\eta<2lH$. Every return at $\theta^j$ is one at $\eta^{d'}$ by conjugation. Interlacing $d'$ such words on separate residue classes gives an injection preserving total weight, so

~~~math
              Z_n(\theta^j,z_l)^{d'}\le Z_{nd'}(\eta,z_l).
~~~

Use the same bound at the positive real unit $\eta$, increasing its weight to $(\eta-1)/2$ and dividing the logarithm by $d'$. Only the logarithm of the chosen real conjugate enters that bound.

In particular $C\le Q(0)\ll_\epsilon H^{3-\epsilon}$. For $j=2$ in (7) take $\lambda=\ln(z_2/(2z))=\ln((1+e^H)/2)\ge H/2$. For every $j\ge3$ take $\lambda=\ln(z_3/(2z))\ge\ln(3/2)$. Equations (5)–(8) and Markov's inequality give, with probability tending to one at the fixed unit,

~~~math
              \ell_2(S)\ll_\epsilon n H^{2-\epsilon},
     \qquad \max_{j\ge3}\ell_j(S)\ll_\epsilon n H^{3-\epsilon}.
                                                                         \tag{9}
~~~

Indeed the logarithm of each exponential moment is at most $O_\epsilon(nH^{3-\epsilon})$ for sufficiently large $n$, and increasing the constants in (9) makes each exceptional probability at most $\exp(-nH^{3-\epsilon})$. When $jH\ge\ln2$ the leading real power dominates all earlier ones in a finite signed word, so only $O(1/H)$ indices need a union bound.

For every relevant $j$ remove the support of one longest return, taking the union of all these removals. A signed return on the remainder could be added to the chosen one at that $j$, contradicting maximality. Hence with the stated probability there exists $S'\subseteq S$ such that

~~~math
 \boxed{\begin{gathered}
 |S\setminus S'|\ll_\epsilon nH^{2-\epsilon},
 \\ \#\left\{\sum_{i\in U}\theta^{ji}:U\subseteq S'\right\}=2^{|S'|}
                          \qquad\text{for every integer }j\ge2 .
 \end{gathered}}                                                      \tag{10}
~~~

The original balanced relation is on $S$. The argument does not require it to persist on $S'$. The deletion argument is also used for [ordinary random samples](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations). Here the sample is conditioned to have a relation using every site, an exponentially rare event by (6) for small $H$ and fixed $r$.

## Transfer to prime cycles

For any reducing root $x$ at an $n$-bit prime $p$, all binary equalities at the original multiplier agree with those at the fixed unit once $n$ is sufficiently large. Indeed a nonzero signed word at $\theta$ has absolute norm at most $n^{\deg\theta}e^{nH}<p$ eventually. In particular the family, its rarity and the binary collision counts agree.

For the higher powers choose $0<\delta<1/2$ satisfying

~~~math
                   2\delta\ln2+h(a)+a\ln2<\ln2 .
~~~

Then for all but a vanishing proportion of the $n$-bit primes, at every reducing root $x$, all signed returns using at most $m$ positions agree at $\theta^j$ and $x^j$ simultaneously for $1\le j\le p^\delta$. Indeed there are at most $\exp(n(h(a)+a\ln2+o(1)))$ such ternary words. For each, any nonzero value at $\theta^j$ has log absolute norm at most $(\deg\theta)\ln n+njH$. A new modular zero requires a prime divisor of this norm, costing $O_\theta(1+j)$ primes of that bit length. Summing up to $2^{n\delta}$ costs $o(2^n/n)$ primes by the displayed inequality.

By the [fixed-field prime ideal estimate](../2026-12-20/a-harmonic-sum-over-multipliers-in-one-rate-interval.md#mean-contribution-of-a-fixed-list), a positive proportion of the $n$-bit primes admit a reduction for every sufficiently large $n$. We can also require [order](../2026-12-20/a-harmonic-sum-over-multipliers-in-one-rate-interval.md#transferring-the-interval-to-a-prime) greater than $p^{1/3}$. Thus in the setting of (10) the same conclusion holds in these prime cycles for every $2\le j\le p^\delta$ at once. For each fixed $\delta<1/2$ in the indicated range of positive exponents the required inequality holds once $H$ is sufficiently small.

A uniform lower bound of order $H^{3-\eta}$ for any fixed $0<\eta<1$ on the left side of (1) for Salem numbers would exclude a sequence of them with $H\to0$, by taking $\epsilon<\min(\eta,1/4)$ in (8). That lower bound remains open.
