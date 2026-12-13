# Which root primes can bound the two-radius progression ratio

Fix $0<t<1/4$. At an odd prime $p$ put $n=\lceil\log_2p\rceil$, $f=n^{1/3}$, $K=2^{\lceil n/f\rceil}$ and $r=1/(2K)$. Write $T_s(y)$ for the number of ordered geometric progressions of $n$ distinct nonzero terms whose elements $z$ and reciprocals $y/z$ all have least absolute representatives of magnitude at most $ps$. The nonzero product $y=y_p$ may be chosen separately at every prime. For a monic irreducible integer polynomial $P$ of a nontorsion algebraic unit, write $h(P)=\log_2 M(P)$.

Define $D_t$ to be the least integer $D$ with the following property. For every such $P$ with $h(P)<t$, form the finite list

```math
       \mathcal Q_D(P)=\{Q:\deg Q\le D,\quad h(Q)\le h(P)\}
```

of monic irreducible polynomials of nontorsion units. In the joint splitting field of $P$ and this list, every Galois element fixing a root of $P$ must fix a root of at least one member of $\mathcal Q_D(P)$. Put $D_t=\infty$ if no finite $D$ works. By Chebotarev this is equivalent to covering the unramified primes where $P$ has a scalar root by corresponding root primes of the finite list. [Chebotarev's density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

If at least one unit satisfies $h(P)<t$, then

```math
 \limsup_{\substack{p\to\infty\\ T_r(y_p)\ge p^{1-2t}}}
             \frac{T_{\sqrt2 r}(y_p)}{T_r(y_p)}=2^{D_t},               \tag{1}
```

where $2^\infty=\infty$. The answer is unchanged after omitting any set of primes of relative density zero. If $D_t$ is finite, the primes in (1), with finitely many exceptions, are exactly the primes at which at least one nontorsion unit polynomial of degree at most $D_t$ and measure below $2^t$ has a scalar root. They have positive rational relative density. If there is no unit with $h(P)<t$, then $T_r(y_p)<p^{1-2t}$ for all sufficiently large primes.

## Counts from the available recurrences

For a ratio of order at least $n$ with a nonzero orbit at radius $\sqrt2 r$, let $P_x$ be its recovered unit recurrence and $d=\deg P_x$. The degree is $O(f)$ and $M(P_x)<2$. There are at most $\exp(Cd)$ such ratios of degree $d$ at a prime. For $P=P_x$ let $V_n(P)$ be the real initial-value volume of the orbit remaining in the unit interval $[-1,1]$. Set $b_x=p r^{2d} V_n(P_x)^2$. If $T_r(y)\ge p^{1-2t}$, the profile and volume bounds give, uniformly over $1\le z\le2$,

```math
 \begin{split}
 T_{r\sqrt z}(y)&=\sum_x b_x z^{d_x}
                         +O\big(T_r(y)e^{-c_t n/f}\big),
 \\ b_x&\le p\,2^{-2nh(P_x)}K^{-2d}e^{C d}.
 \end{split}                                                            \tag{2}
```

The first bound holds after summing the absolute errors separately at each degree. For any fixed finite list of marked polynomials $Q$ of degrees $e\le D$ and $h(Q)<t$, at **each** scalar root $v$ and every sufficiently large prime,

```math
                R_v(y)\gg_D p\,2^{-2nh(Q)}K^{-2e},                     \tag{3}
```

where $R_v$ is the contribution at radius $r$. Indeed the volume lower bound gives $V_n(Q)\ge(c/e)^e M(Q)^{-(n-1)}$. The underlying one-interval count exceeds $p^{3/4+\epsilon_t}$, since $t<1/4$ and $K^{O_D(1)}=p^{o(1)}$. The covering and Kloosterman estimates therefore give (3). All roots have order at least $n$ for sufficiently large $p$, since otherwise $p$ divides a nonzero $|N(\alpha^j-1)|\le2^e M(Q)^j<p$ for some $j<n$. The same argument gives (3) at every scalar root of any one fixed $P$ with $h(P)<t$, with a constant depending on $P$. [Volume, equidistribution and degree profile, (4)–(6)](when-the-reciprocal-progression-count-agrees-with-its-mean.md)

## The upper bound from root coverage

Suppose the defining coverage holds at $D$. At a prime meeting the numerical threshold, the terms of (2) with $h(P_x)\ge t$ contribute $O(T_r(y)e^{-c n/f})$ even at $z=2$. Indeed their degree-$`d`$ sum is at most $p^{1-2t}K^{-2d}e^{C'd}$, and $d\ge1$. If no unit has $h<t$, this estimate already contradicts (2) at $z=1$.

For a contributing $P=P_x$ with $h(P)<t$ and $d>D$, the prime is unramified in the splitting field of $P$: Hadamard's bound gives $`|\mathop{\mathrm{disc}}P|\le d^d M(P)^{2d-2}<p`$. The same holds for the fixed finite list of all $Q$ of degree at most $D$ with $h(Q)<t$. The joint splitting field is unramified at $p$. The Frobenius at this prime fixes a root of $P$ and therefore fixes a root of some $Q\in\mathcal Q_D(P)$. Thus the cover supplies a scalar root $v$ at the actual prime even when $P$ varies with $p$.

Comparing (2) with (3) at this $v$, and writing $e=\deg Q$, gives

```math
                  2^d b_x\le T_r(y)\, K^{-2(d-e)}e^{O_D(d)}.
```

The sum for $d>D$ is $O_D(T_r(y)e^{-c n/f})$, including the number of ratios of each degree. For $d\le D$ one has $2^d\le 2^D$, so (2) bounds the ratio in (1) by $2^D+O_{D,t}(e^{-c_t' n/f})$. The same estimates show that a prime meeting the threshold must mark one of the finite lower-degree units with $h(Q)<t$. Conversely, each of these units satisfies (3) and exceeds the threshold eventually because its $h(Q)$ is strictly smaller than $t$. Chebotarev applied to their joint splitting field proves the density assertion.

## The lower bound on a class of primes

Suppose the coverage fails at an integer $D$. Fix a witnessing polynomial $P$ and a Galois element fixing a root of $P$ and none from $\mathcal Q_D(P)$. Primes in its conjugacy class have positive relative density. Every sufficiently large such prime marks $P$, and (3) gives $T_r(y)\ge p^{1-2h(P)-o(1)}>p^{1-2t}$, uniformly in $y$. Every marked degree-$`\le D`$ source of measure below two has strictly larger measure than $P$ by the choice of the class. There are finitely many possibilities, so their $h$ values exceed $h(P)$ by some fixed positive margin when the marked list is nonempty. Their combined contribution to the proxy at $z=1$ in (2) is consequently $o(T_r(y))$. The remaining degrees contribute at least $(1-o(1))2^{D+1}T_r(y)$ at $z=2$.

When $D_t<\infty$ apply this argument at $D=D_t-1$; when $D_t=\infty$ apply it at every fixed $D$. Removing a density-zero set preserves each witnessing class's positive density. This proves (1).

## What happens at the infimum of Mahler measures

Write $`h_*=\inf_P h(P)`$ and $`d_*`$ for the smallest degree attaining $`h_*`$, with $`d_*=\infty`$ when the infimum is not attained. The explicit degree-ten Salem unit shows $`h_*<1/4`$. On every sequence where $`\delta=1-\log T_r(y)/\log p\to 2h_*`$ the lower limit of the two-radius ratio is at least $`2^{d_*}`$. Indeed for any fixed $`D<d_*`$ all possible degree-$`\le D`$ recurrences have a fixed positive measure gap above the infimum. Equation (2) shows that their fraction tends to zero. Such sequences exist by the progression exponent identity. [Extremal progression count](counting-long-geometric-progressions-on-one-modular-hyperbola.md)

If the infimum is attained, take a minimizing polynomial of degree $`d_*`$. At its scalar-root primes (3) gives $`\delta\to 2h_*`$ by comparison with the uniform upper exponent. Every larger degree in (2) loses at least one factor $K^{-2}$ against this source, even at $z=2$, and each lower degree has a fixed positive measure gap. Hence the two-radius ratio at these primes is $`2^{d_*}+O(e^{-c n/f})`$ with $c>0$ depending on the minimizing source. They include a positive proportion in each large dyad. Thus the smallest possible lower limit on extremal sequences recovers $`d_*`$ exactly.

A bound $\exp(C\delta^{-A})$ in the range $0<\delta<2t$ would already imply Lehmer's conjecture by the known growth of this ratio when $\delta\to0$. With a positive $`h_*`$, the uniform progression exponent gives $`\delta\ge2h_*-o(1)`$, so the proposed bound is then bounded by a constant throughout its range. The lower-bound argument uses primes strictly above the numerical threshold and therefore applies also to this open range. Thus such a bound is equivalent to the finite root coverage just proved. If $`0<h_*<t`$ but the infimum is not attained, the ratio diverges even along sequences with $`\delta\to2h_*>0`$. On this nonempty threshold range the proposed estimate would prove both a positive gap and attainment. [Two-radius implication and quantitative lower bound (8)](when-the-reciprocal-progression-count-agrees-with-its-mean.md#measuring-recurrence-degree-by-widening-the-interval)

## An obstruction to working at one ratio alone

There is an unconditional example at a single ratio. Take Lehmer's degree-ten Salem unit $\beta$ with $h(\beta)=\log_2(1.1762808\ldots)$, and primes $q\sim f/1000$. At a positive proportion of primes on each large dyad, $x$ reduces a root of $P_\beta(T^q)$ of degree $d=10q$ and measure $M(\beta)$. This is the full-degree radical construction. The effective exponent $h(\beta)+d/f$ tends to $h(\beta)+0.01<1/4$, so the volume and individual reciprocal estimate apply at both radii. In particular,

```math
 1-\frac{\log R_x(y)}{\log p}\ \longrightarrow\ 2h(\beta)+0.02<0.49,
 \qquad
 \frac{R_{x,\sqrt2 r}(y)}{R_{x,r}(y)}
            =(1+o(1))2^{10q}.
```

Here $R_{x,s}(y)$ is the count restricted to the ratio $x$ at aperture $s$, and $R_x=R_{x,r}$. Thus a bound depending only on the single-ratio deficit can fail with that deficit approaching a fixed positive constant below $1/2$. At exactly the same primes the ratio $x^q$ marks the lower-degree unit $\beta$ of equal measure. It suppresses the radical's contribution to the aggregate by a power of $p$, as the root-coverage proof predicts. The uniform bound for the aggregate remains open. [Radical prime construction](when-a-prime-power-test-excludes-every-narrow-geometric-progression.md#the-extremal-unit-and-the-prime-construction) · [Removal of power substitutions from the aggregate](when-the-reciprocal-progression-count-agrees-with-its-mean.md#removing-recurrences-obtained-by-substituting-a-power)
