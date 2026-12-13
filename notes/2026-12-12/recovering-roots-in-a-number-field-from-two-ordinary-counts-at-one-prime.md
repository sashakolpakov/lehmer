# Recovering roots in a number field from two ordinary counts at one prime

Let $A_n(x)$ be the subset sums of $1,x,\ldots,x^{n-1}$ and write $Y_n(x)=|A_n(x)|$. At a prime $p$ put $m=\lfloor(\log_2p)/2\rfloor$ and $b=\lfloor\sqrt m\rfloor$. Take any $y\in\mathbb F_p^\times$ of order greater than $p^{1/3}$ with $Y_b(y)\le e^{0.20b}$. There is no lower bound on $Y_m(y)$, and the conclusions apply at every sufficiently large prime.

Recover $u$ from any irreducible factor marked by $y$ in a shortest signed prefix collision, and put $K=\mathbb Q(u)$ as described below. For $2\le j\le\sqrt m/(\log m)^5$ and every $w\in\mathbb F_p$ with $w^j=y$, two ordinary counts determine whether $w$ lifts to a $`j`$th root of $u$ in $K$. Specifically,

```math
    w\text{ lifts to such a root in }K
             \quad\Longleftrightarrow\quad Y_m(w)^{\,2j}\lt Y_m(y)^3 .
```

The same $u$ and the same marking work for all $j,w$. For a square there is also a test by direct comparison: $Y_{\lfloor3m/2\rfloor}(w)<Y_m(y)$ if $u$ is a square in $K$, and $Y_{\lfloor3m/2\rfloor}(w)>Y_m(y)$ otherwise. Either modular square root gives the same answer.

## A model valid at this prime

The prefix size bound forces a collision on the first $\lceil0.20b/\log2\rceil+1$ sites for large $b$. Subtract the words, remove the initial monomial, normalize the leading sign and select any irreducible factor $P$ vanishing at $y$ modulo $p$. The factor is monic, with constant coefficient $\pm1$, has degree $d=O(b)$ and measure $M(P)\le\sqrt{b+1}$ by the coefficient norm of the host. Its root $u$ is nontorsion: a cyclotomic index $h$ would be a multiple of the order of $y$ yet $\varphi(h)\ge\sqrt{h/2}>d$. The mark gives $\mathbb Z[u]\to\mathbb F_p$.

Every nonzero difference of two width-$`b`$ words has absolute norm at most $b^d M(P)^{b-1}<p$. Thus the prefix partitions agree exactly at $u,y$. The finite Gaussian bound $\log Y_n(u)\ge nG(H(u))$, where $H(u)=\log M(u)$, $G$ is increasing and $G(0.204)>0.20$, gives $0<H(u)<0.204$. The same norm argument now gives the entire binary partition at width $m$ because $d\log m+mH(u)<\log p$. The field marking extends uniquely to a degree-one prime of $\mathcal O_K$: Mahler's discriminant inequality gives $\log|\mathop{\rm disc}P|\le d\log d+(2d-2)H(u)=o(\log p)$. [Finite Gaussian inequality and its measure bound](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#a-uniform-upper-bound-for-the-mahler-measure-of-a-marked-lift)

Factor $P(Z^j)$ over $\mathbb Q$, select an irreducible factor $Q$ vanishing at $w$ modulo $p$ and a root $\omega$, identifying $\omega^j$ with $u$. Write $e=[K(\omega):K]$. Then $\deg Q=ed$, $e\le j$, and $H(\omega)=eH(u)/j$ by the equality of absolute heights under powering. The marking on $\mathbb Z[\omega]$ reduces $\omega$ to $w$. Even the whole squarefree polynomial $P(Z^j)$ has discriminant prime to $p$: its degree is $jd$, its measure is $M(P)$, and its log absolute discriminant is $O(jd\log(jd)+jdH(u))=o(\log p)$. It is squarefree in characteristic zero since the conjugates of $u$ are distinct and nonzero. In particular there is just one marked factor $Q$. If a root in $K$ reduces to $w$ it belongs to this factor and $e=1$. Conversely $e=1$ gives such a root with the specified marking.

For every $n\le\lfloor3m/2\rfloor$, each nonzero native difference at $\omega$ has log absolute norm at most $ed\log(2m)+nH(\omega)<\log p$. Therefore the full width-$`n`$ word partition at the actual modular root $w$ agrees with its native partition. Every estimate so far is deterministic and uniform in $j$ in the stated range.

## Separating a root in the field from a root in an extension

For $0<s\le0.204$ the Gaussian bound satisfies $G(s)\ge0.96s$. Indeed the error $s-G(s)$ vanishes at zero. Its derivative is

```math
       \frac{4B\sum_{h\ge1}h^2e^{-Bh^2}}{1+2\sum_{h\ge1}e^{-Bh^2}},
                 \qquad B=\pi^2e^{-2s}>6.55 .
```

Each term $Bh^2e^{-Bh^2}$ decreases with $B$ in this range. Setting $x=e^{-6.55}$ bounds the derivative by $4(6.55)x(1+x)/(1-x)^3<0.04$. On the upper side the archimedean embedding box of any unit $\alpha$ of degree $f$ gives $\log Y_n(\alpha)\le nH(\alpha)+O(f\log(2n))$ with an absolute constant, by counting in coordinate cells of side $1/4$. The same box applies at every degree, and its proof needs no regulator estimate.

Put $s=H(u)$. Dobrowolski's lower bound gives $s\gg(\log(2m))^{-3}$, absorbing bounded degrees by finiteness. Thus $jd\log(2m)=o(ms)$ uniformly in the stated range. Applying the two bounds at $u,\omega$ gives

```math
       (0.96-o(1))e\le \frac{j\log Y_m(w)}{\log Y_m(y)}
                         \le (1/0.96+o(1))e .
```

The upper error at $\omega$ is $O(ed\log(2m))$ before multiplication by $j$, hence its relative size is $o(1)$ independently of $e$. The disjoint intervals for $e=1$ and $e\ge2$ prove the integer comparison in the statement. At width $\lfloor3m/2\rfloor$ and $j=2$ the ratio of logs is at most $0.75/0.96+o(1)$ if $e=1$ and at least $1.5\cdot0.96-o(1)$ if $e=2$. The square-root counts at $w,-w$ also agree by complementing the bits at the odd sites. [Dobrowolski's degree-dependent bound](https://doi.org/10.4064/aa-34-4-391-401)

The lower side at equal widths can be sharpened to $(1-o(1))e$ using only binary supports after transfer. Put $t=\lfloor m/j\rfloor$ and use the first $e$ residue classes of sites modulo $j$. The powers $1,\omega,\ldots,\omega^{e-1}$ are independent over $K$, giving at least $Y_t(u)^e$ endpoints. On the other hand $Y_m(u)\le Y_t(u)^j 2^j$ by splitting off the remainder after $j$ consecutive blocks. Hence $j\log Y_m(w)\ge e(\log Y_m(y)-j\log 2)$, and $j=o(\log Y_m(y))$ as above.

## Recovering every division exponent from the same prime

The finite range of the test suffices to determine the whole set of integers $j$ for which $u$ has a $`j`$th root in $K$. Such a root $v$ has degree $d$ and $H(v)=H(u)/j$, so Dobrowolski bounds $j\ll(\log(3d)/\log\log(6d))^3$. This is below $\sqrt m/(\log m)^5$ for every sufficiently large $m$. Within the tested range the roots in $K$ and the modular roots passing the integer comparison correspond bijectively. Indeed every integral root reduces at the marked degree-one prime. Distinct roots have distinct reductions since $P(Z^j)$ has discriminant prime to $p$.

Thus adding $1$ to the list of passing exponents gives exactly all divisors of a single integer $D_{\max}$. The list is closed under divisors, and under least common multiples by taking the largest available power of each prime and combining the resulting roots by Bézout. In particular the largest passing exponent and a modular root passing at that exponent certify a generating unit $v$ of the same field with $H(v)=H(u)/D_{\max}$. No search through number fields is required to read $D_{\max}$ from the two finite counts.

## A quantitative finite test for a Mahler gap

Fix a finite nonempty set of distinct primes with product $D$. For every sufficiently large $p$ and every $y$ satisfying the prefix and order conditions above and admitting all these prime roots in $\mathbb F_p$, test the following condition: there is a tested prime $q$ such that **every** solution $w^q=y$ has $Y_m(w)^{2q}\ge Y_m(y)^3$. For the singleton set consisting of two, the equivalent condition is $Y_{\lfloor3m/2\rfloor}(w)>Y_m(y)$.

Let $`H_*`$ be the infimum of the positive log Mahler measures of units. If $`DH_*\ge0.204`$, this finite test holds at every sufficiently large prime. A failing mark would give a $`q`$th root in the same $K$ for every $q$. Coprimality combines these into a unit $v$ satisfying $v^D=u$ and $\mathbb Q(v)=K$, giving $0<H(v)<0.204/D$.

Conversely, even passing the test merely on a density-one set of primes implies $`DH_*\ge0.20`$. Indeed if $`DH_*<0.20`$, choose a nontorsion unit $\beta$ with $DH(\beta)<0.20$ for which every positive power generates $K=\mathbb Q(\beta)$. One first takes a sufficiently small unit, then descends along the classes of its conjugates differing by roots of unity, preserving its measure. Put $u=\beta^D$. Since $H(u)=DH(\beta)<0.20$, the fixed-field box implies the required prefix cap as $b\to\infty$. A positive fraction of rational primes in each sufficiently large dyad admit a degree-one reduction of $K$, for example the completely split primes in its normal closure. Those where any such reduction of $u$ has order at most $p^{1/3}$ contribute only $O_u(X^{2/3})$ primes in the dyad $[X,2X)$, by taking norms of $u^k-1$ for $k\le(2X)^{1/3}$. At every remaining selected prime, reduction of each $\beta^{D/q}$ gives a modular root of $y$ with the small count. This can also be seen directly by applying the two word bounds in the fixed field and the norm transfer there, irrespective of how the prefix collision is chosen. [Power-stable descent](one-prescribed-power-of-a-slope-of-the-ordinary-subset-sum-grid.md#ordinary-witnesses-in-the-fixed-size-window)

Consequently existence of a fixed finite set passing the test is equivalent to Lehmer's conjecture. The square test on its own, if established, would certify $`H_*\ge0.10`$. An unconditional uniform increase for a fixed set of primes is still missing.

## Any fixed improvement over the elementary block bound would suffice

For any $x\in\mathbb F_p^\times$ and integer $D\ge2$, taking every $`D`$th site and then chopping into $D$ blocks gives the elementary inequalities

```math
                    Y_m(x^D)\le Y_{Dm}(x)\le Y_m(x)^D .
```

Lehmer's conjecture is equivalent to the existence of a fixed integer $D\ge2$ and a fixed $\epsilon>0$ for which

```math
                  Y_m(x)^D\ge Y_m(x^D)^{\,1+\epsilon}
```

for all sufficiently large primes and all $x$ for which $y=x^D$ passes the prefix and order conditions. Requiring the inequality only on a density-one set of primes gives the same equivalence. If the gap holds, for each prescribed $0<\epsilon<1$ a fixed $D$ works. Under failure, every fixed $D$ and $\epsilon>0$ have counterexamples on a positive fraction of primes in every sufficiently large dyad.

In the forward direction take $`DH_*\ge0.204`$. The marked extension degree is at least two everywhere. The bound from the $e$ independent residue classes gives $D\log Y_m(x)/\log Y_m(y)\ge2-o(1)$. For the converse let $k\ge1$ satisfy $(1+\epsilon)^k>1/0.96$. Passing the proposed test at a fixed $D$ implies the quantitative gap $`H_*\ge 0.20/D^k`$. Indeed if $`H_*<0.20/D^k`$, choose a power-stable $\beta$ with $D^k H(\beta)<0.20$. Take the fixed chain $x_i=\beta^{D^i}$ for $0\le i\le k$. All its members generate the same field. On a positive fraction of primes in each sufficiently large dyad their reductions simultaneously have order greater than $p^{1/3}$ and their width-$`m`$ partitions transfer. This follows by the fixed-field norm bounds above for these finitely many units. The box bound at width $b$ makes every needed prefix eligible.

At those primes all the quantities $R_i=D\log Y_m(x_i)/\log Y_m(x_{i+1})$ are at least one. Their exact product satisfies

```math
            \prod_{i=0}^{k-1}R_i
              =\frac{D^k\log Y_m(\beta)}{\log Y_m(\beta^{D^k})}
              \le\frac{1+o(1)}{0.96}.
```

The numerator is bounded by the fixed-field box and the denominator by the Gaussian inequality at $\beta^{D^k}$. The proposed improvement at every step would violate this product bound for large $m$.

In fact under failure, for any fixed $D,\epsilon$ and any prescribed length, there are chains of that many consecutive steps with $1\le R_i<1+\epsilon$ at the same prime. Take $k$ arbitrarily large and fixed before selecting the source. At most $O_\epsilon(1)$ steps can have $R_i\ge1+\epsilon$ since the total product stays bounded. Dividing the remaining steps into consecutive runs proves the assertion. At each step in such a run every divisor $q\ge2$ of $D$ simultaneously satisfies

```math
        1\le\frac{q\log Y_m(x_i^{D/q})}{\log Y_m(x_{i+1})}<1+\epsilon,
```

by the same elementary block inequality applied at $x_i$ with multiplier $D/q$. Thus the obstruction to a fixed positive saving can persist at the same prime across consecutive levels and across any prescribed finite collection of divisors.
