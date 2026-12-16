# Exponential decay from a divisor of the multiplicative index

Write $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, $r=\operatorname{ord}_p(x)$ and $I=(p-1)/r$. Let $N(p,x)$ count $\xi\bmod p$ for which $|\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)|\ge a-1$. Write $S_w(x)$ for the ordinary subset sums of the first $w$ powers of $x$.

There is an absolute $C>0$ such that, on a density-one set of primes, **every** $x$ with $r\ge n$ satisfies

```math
       N(p,x)\le p(5/6)^a
       \quad\text{if some }m\mid I\text{ satisfies}\quad
       \exp\!\left(\frac{Ca}{(\log a)^2}\right)\le m\le \frac{n}{a^3}.       \tag{1}
```

The divisor may be composite. For instance the estimate holds throughout every attained order $(p-1)/m$ with $m$ in this interval and at every eligible divisor of each such order. The interval is determined before counting any frequencies. In particular, at a violating multiplier on these primes, the part of $I$ supported on primes at most $(n/a^3)\exp(-Ca/(\log a)^2)$ is smaller than the lower endpoint in (1). Otherwise multiply its prime factors, with multiplicity, until that endpoint is first reached.

There is also a bound at the original binary widths. Fix $0<\eta<1$. There exist $b_\eta>0$ and a density-one prime set such that if $I$ has a divisor in $[n^{1/4},n/a^3]$ and $r\ge n$, put $k=\lfloor b_\eta a\log a\rfloor$. Then

```math
 \begin{split}
  & |S_w(x)|\ge 2^{(1-\eta)w}\qquad(1\le w\le k),\\
  & |S_k(x)|<2^k\quad\Longrightarrow\quad
         |S_w(x)|\ge2^{(1-\eta)w}\qquad(1\le w\le n).                 \tag{2}
 \end{split}
```

Both lower bounds in (2) also hold for the reciprocal collision probability of two independent fair binary words, which is at most $|S_w(x)|$ by Cauchy–Schwarz. Thus the estimate bounds how the words are distributed on the original endpoints. Both conclusions are simultaneous over the multipliers of the indicated orders. In particular, a slow multiplier in (2) would have an exactly collision-free prefix of length $k$, growing faster than the Fourier width $a$. Orders with small index, including index two, remain outside (1). The full natural-width ordinary estimate remains open without the prefix condition in (2).

## An upper bound for power residues of a growing list of algebraic units

Use prime dyads $X<p\le2X$. Set $L=\log X$ and $A=\log L$. Fix $M_0>1$ and let $P$ be monic irreducible and nontorsion with unit constant term, degree $d\ll A\log A$, and $M(P)\le M_0$. For $m\ll L/A^3$, the proportion of dyadic primes for which a scalar root of $P$ has index divisible by $m$ is

```math
          \ll_{M_0} \frac{d(\log(2d))^4}{m\varphi(m)}.                \tag{3}
```

All implied constants in this calculation are uniform over the indicated polynomials. Take a root $\alpha$, put $K=\mathbb Q(\alpha)$, $F=K(\mu_m)$ and $E=F(z)$ with $z^m=\alpha$. The cyclic group $\operatorname{Gal}(E/F)$ acts through the $m$th roots of unity. Write $t=[E:F]$. Then $z^t\in F$, and its absolute logarithmic height is $h(\alpha)/(m/t)$. The cyclotomic height bound of Amoroso and Zannier gives $h(z^t)\gg 1/[d(\log(2d))^4]$ since $z^t\in K(\mu_m)$ is nontorsion. As $h(\alpha)\le (\log M_0)/d$, we have $m/t\ll_{M_0}(\log(2d))^4$. Also $[F:K]\ge\varphi(m)/d$. Thus the right side of (3), up to a constant, bounds $1/[E:K]$. [Amoroso and Zannier, Proposition 5.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=13)

The extension $E/K$ is the splitting field of $T^m-\alpha$. A counted scalar root gives a degree-one prime of $K$ splitting completely in $E/K$. Indeed $p\equiv1\pmod m$, and this root is an $m$th power modulo $p$. All the roots in the residue field are simple. The dyadic primes exceed both $m$ and $|\mathrm{disc}(P)|$ for large $X$, by $|\mathrm{disc}(P)|\le d^d M_0^{2d-2}$. Thus a scalar root specifies the required degree-one prime of $K$. Each counted rational prime can be charged to such a prime ideal.

Apply effective Chebotarev to the identity class for $E/K$, using the abelian subgroup $\operatorname{Gal}(E/F)$. Put $f=[F:\mathbb Q]\le dm$. The root discriminant of $F$ is at most $d M_0^2 m$, by the polynomial discriminant bound for $K$, the cyclotomic discriminant bound and the root-discriminant inequality for composita. Each character of the abelian extension $E/F$ has finite conductor dividing $m^3\mathcal O_F$. At a place $v\nmid m$ the extension is unramified because the unit $\alpha$ gives a separable unit polynomial $T^m-\alpha$ modulo $v$. At $v\mid m$, Hensel's lemma at one shows that every element of $1+\mathfrak p_v^{2v(m)+1}$ is an $m$th power locally. The local characters have order dividing $m$ and hence vanish on this subgroup by local reciprocity. This gives the asserted conductor bound. Therefore, if $Q$ denotes the maximum conductor norm, then

```math
    \log\big(|\mathrm{disc}(F)|\,Q\,f^f\big)
          \ll_{M_0} dm\log(2dm)=o(L).
```

Thorner and Zaman's Theorem 1.4 now bounds the count of these prime ideals up to $2X$ by $O(\operatorname{Li}(2X)/[E:K])$. A possible exceptional-zero term is harmless for this upper bound. The ordinary prime number theorem gives (3). [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

Summing (3) over all $m\ge Y$ in range costs $O_{M_0}(d(\log(2d))^4/Y)$ per polynomial. Indeed $j/\varphi(j)=\sum_{b\mid j}\mu^2(b)/\varphi(b)$ has bounded arithmetic mean, from the convergence of $\sum_b\mu^2(b)/(b\varphi(b))$, and partial summation gives $\sum_{j\ge Y}1/(j\varphi(j))\ll1/Y$. The number of monic irreducibles through degree $h$ with $M(P)\le M_0$ is at most $\exp(C_{M_0}h/\log(2h))$. Hence the exceptional prime fraction for the whole list of degrees through $h\ll A\log A$ is at most

```math
                 Y^{-1}\exp\!\left(O_{M_0}(h/\log(2h))\right).        \tag{4}
```

The absolute bound in (4) also controls the relative exceptional fraction among primes $p\equiv1\pmod m$ for **one prescribed** $m\ge Y$ in range. Use (3) at that single $m$ and divide by its progression fraction, asymptotic to $1/\varphi(m)$ by Siegel–Walfisz uniformly here. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Siegel–Walfisz theorem](https://people.maths.ox.ac.uk/~sanders/tant/notes.pdf#page=21)

## The full exponent for near-maximal frequencies

A failure at level $\log(6/5)$ gives a monic irreducible nontorsion unit polynomial of measure less than $6/5$ and degree $O(a/\log a)$ vanishing at $x$ modulo $p$. This uses the short recurrence obstruction and the dimension bound obtained by projecting a frequency into disjoint blocks of coordinates. On this dyad $a=A/\log2+O(1)$. Apply (4) with $h=O(A/\log A)$. With $C$ sufficiently large, the resulting proportion goes to zero even after summing over **all** eligible divisors. The bounded changes to the width and endpoints within one dyad can be absorbed by enlarging $C$. Summation over dyads proves relative natural density one. [Degree bound and finite obstruction](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#reading-a-block-of-d-coordinates)

The index range in (1) contains divisors of $p-1$ at a density-one set of primes. In a dyad use slightly smaller fixed endpoint ranges and count the primes $q$ in range dividing $p-1$. The sum $\mu=\sum_q 1/(q-1)$ is $2\log\log A+O(1)$ by Mertens' theorem. Siegel–Walfisz for the moduli $q$ and $qq'$ gives a mean $\mu+o(1)$ and variance at most $\mu+o(1)$, since all moduli are $O(L^2)$ and the summed progression errors are negligible. The count tends to infinity in probability. For the narrower prime-divisor range used in (2), the mean tends to $\log4$. The same argument for ordered tuples of any fixed number $j$ of distinct primes gives factorial moments tending to $(\log4)^j$ since the products are $O(L^j)$ and the least $q$ grows. Bonferroni's inequalities followed by $j\to\infty$ give a limiting prime fraction $1-e^{-\log4}=3/4$ carrying at least one such prime factor. Each gives an attained order $(p-1)/q\ge n$. The changing endpoints inside the dyad can be bounded above and below by ranges with the same asymptotic reciprocal-prime sums.

## Original binary support at a short relation

If $|S_k(x)|<2^k$, a signed word difference of degree below $k$ vanishes at $x$. Trim initial zeros, normalize the leading sign, and choose an irreducible monic factor $P$ with $P(x)=0\bmod p$. It is a unit polynomial of degree $d<k$ and $M(P)\le\sqrt{k}$. It is nontorsion because any cyclotomic factor of degree at most $k$ has index at most $2k^2<n\le r$ for large $p$.

Choose $M_0=M_0(\eta)$ large enough that for every such $P$ with $M(P)>M_0$, the largest native atom at every width $w$ is at most $2^{-(1-\eta/2)w}$. This uses the finite-width binary atom bound whose exponent increases to $\log2$ with the measure. All $P$ with $M(P)\le M_0$ and $d<k$ are excluded on a density-one set by (4) with $Y\asymp L^{1/4}$ and $k\asymp b_\eta A\log A$. Choose $b_\eta$ sufficiently small that the numerator in (4) is at most $L^{1/8}$. [Finite-width native bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For larger $M(P)$ use each $1\le w\le n$ and sample two independent fair binary words. If their modular collision probability is greater than $2^{-(1-\eta)w}$, coincident reductions with distinct native endpoints contribute at least $(1-2^{-\eta/2})2^{-(1-\eta)w}$. Indeed the native collision probability is at most the largest native atom. For each distinct native pair its signed difference at $\alpha$ has nonzero integral norm of log absolute value at most $d\log(2w)+(w-1)\log M(P)$. Counting its dyadic prime divisors bounds by $O(\log(2k))$ the sum over primes of the probability that the norm vanishes modulo $p$. This estimate also covers the existence of a scalar root with excessive collision probability when $P$ has several roots modulo $p$, since collision at any one root forces the same norm to vanish.

There are $O(k3^{k+1})$ possible factors of the signed words and $O(\log X)$ widths. Thus the total number of discarded dyadic primes is $X^{1-\eta+o(1)}$. The same estimate remains negligible relative to any one of the progression counts above. For primes retained by both bounds, a collision at $k$ therefore gives the full profile in (2). If the first $k$ bits are injective, each of their prefixes is injective as well, proving the first assertion of (2).
