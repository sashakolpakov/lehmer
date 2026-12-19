# Consecutive depths for slow binary fibers under squaring

Let $p$ be a sufficiently large odd prime, $n=\lceil\log_2p\rceil$, $k=\lfloor\log_2 n\rfloor$, $m=\lceil4\log_2\ln n\rceil$. Fix $x$ of order at least $n$ modulo $p$ and put $y_j=x^{2^j}$. Write $W=\sum_{i=0}^{n-1}b_i X^i$ with $`b_i\in\{0,1\}`$. Assume that for independent fair bits,

~~~math
                -\ln\max_z\Pr(W(y_j)=z)\le ns
                               \qquad (0\le j\le k).                  \tag{1}
~~~

The equalities here are in $\mathbb F_p$.

Fix $B\ge2$ and suppose $s$ sufficiently small in terms of $B$. At a multiplier $y$ say that depth $t$ can be recovered with error $E$ if each ordinary fiber $W(y)=z$ attains at most $e^E$ different readings modulo $\mathfrak m_y^t$, where $\mathfrak m_y=(p,X-y)$ uses any integral lift of $y$. These readings include all the Hasse coefficients through order $t-1$ modulo $p$, and the scalar sums at every lift modulo $p^t$.

**Theorem.** The following conclusions hold among the first $m+1$ indices alone, with $c>0$ depending only on $B$.

1. At least $\lfloor c/s\rfloor$ indices admit recovery at depth $\lfloor c/\sqrt s\rfloor$ with error $ns^B$. At each of these indices there are **two nonconjugate nontorsion units** reducing to $y_j$. In each ordinary fiber their joint pair of evaluations attains at most $\exp(n\exp(-c\ln(1/s)/s))$ values.
2. There is a run of at least $\lfloor c/\sqrt s\rfloor$ **consecutive** indices admitting recovery at depth $\lfloor c/s\rfloor$ with error $ns^B$. More generally for every fixed $0<\eta<1$ there is a run of length $\gg_{B,\eta}\ln(1/s)/\sqrt s$ with depth $\lfloor s^{-1+\eta}\rfloor$ and the same error.

Each statement applies in any translated window with (1) available for the following $k$ squarings and starting order at least $n$. Previously the [single change argument](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md) gave one index of depth $\gg_B1/s$ per window.

## Following one set of minimal polynomials

Take the relation polynomials $G_j$ at threshold $v=(B+2)\ln(1/s)$ from the [lattice construction (3)–(4)](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#a-polynomial-at-each-reading). They are monic with unit constant term, satisfy $G_j(y_j)=0\bmod p$ and

~~~math
             \deg G_j + D_{G_j}(4n)\ll_B ns,                          \tag{2}
~~~

where $D_F(w)$ is the log covolume of the first $w$ shifts. Each ordinary fiber has at most $\exp(ns^B)$ remainders modulo $G_j$ over the integers by the [projection bound](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words). Every irreducible factor marked by vanishing at $y_j$ modulo $p$ is nontorsion.

Fix the set $\mathcal S$ of minimal polynomials of $\alpha^{2^m}$ over **all** roots $\alpha$ of $G_0$. At index $j$ put a factor of $G_j$ in the first group if its roots powered by $2^{m-j}$ have minimal polynomial in $\mathcal S$. Put all other factors in the second group. The test is invariant under conjugacy and is defined on arbitrary monic polynomials. In particular, on pulling a polynomial from $j+1$ back to $j$ by $X\mapsto X^2$, each factor stays in its group even if it splits.

Write $\nu_j$ for the order at $\mathfrak m_{y_j}$. For $G_j$ let $a_j,b_j$ be the orders contributed by the two groups, retaining multiplicities, and set

~~~math
      N_j=a_j+b_j=\nu_j(G_j)\ge1,\qquad r_j=a_j/N_j .
~~~

Orders add by taking the initial homogeneous forms in $p,X-y_j$. Substitution from $j+1$ preserves the order since $2y_j\ne0$ modulo $p$. Each $N_j$ is already an admissible depth at error $ns^B$ by (2) and the remainder bound.

We have $r_0=1$ and $r_m=0$. To verify the last assertion, suppose some marked terminal factor has a root $\beta=\alpha^{2^m}$ for $\alpha$ a root of $G_0$. Then $\alpha$ is nontorsion. The [degree bound (5) and propagation argument](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#a-factor-has-to-disappear) apply with just these endpoints. Indeed the height identity and $\ln M(P_\beta)\ll_B s$ give $\deg\beta=o(n/\ln n)$, writing $P_\gamma$ for the minimal polynomial. From $\beta$ onwards ordinary collisions lift by the norm estimate at the marked terminal root. Small ordinary support then keeps log measure small under every further squaring through index $k$, contradicting the lower bound for $\alpha^{2^k}$ there. Neither marking of $\alpha$ nor intermediate divisibility is needed.

## Comparing two proportions

At one residue use two monic polynomials $F,G$ with nonzero constant terms and

~~~math
             \deg P+D_P(n)\le en\quad(P=F,G),
~~~

with any fixed bound on $e$. Split irreducible factors by the same test for both polynomials. Write $(a,b),(a',b')$ for the two pairs of local orders and $N=a+b>0,\ N'=a'+b'>0$. For positive integers $u,v$ we claim

~~~math
      (ua-va')_+(vb'-ub)_+\ll e(u+v)^2.                              \tag{3}
~~~

The estimate also holds with the polynomials exchanged. Take $C=\gcd(F^u,G^v)$. The local orders of the two quotients dominate the respective positive parts, since the cancellation happens inside each group. The [resultant divisibility estimate (4)](an-abel-bound-for-ordinary-powers-at-one-lift-of-a-prime-residue.md#a-discriminant-estimate-including-repeated-factors) bounds the product of these orders times $\ln p$ by the log absolute resultant of the quotients. The [shift inequality (3)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $w=(u+v)n$ for $e\le1$ bounds the latter by $D_{F^u}(w)+D_{G^v}(w)$. For larger bounded $e$ enlarge $w$ by a fixed integer factor. By the [power and width estimate (5)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width),

~~~math
 D_{F^u}(un)\le u^2(D_F(n)+\deg F/2)\le u^2 en.
~~~

Split $w$ shifts into blocks of at most $un$ to bound the first term by $O(u(u+v)en)$, and similarly for the second. This proves (3) since $\ln p\asymp n$.

Taking $u=N',v=N$ makes the two signed differences equal. Using the appropriate orientation gives

~~~math
     \left|\frac aN-\frac {a'}{N'}\right|
                   \ll\sqrt e\left(\frac1N+\frac1{N'}\right).          \tag{4}
~~~

There is a stronger bound when $a'=0<a$. Take $u=1$ and $v=\lceil 2N/N'\rceil$. Then $vN'-b\ge vN'/2$ and (3) gives $aN'\ll ev$. Since $a,N'\ge1$, for sufficiently small $e$ we must have $v>1$, so $v\le4N/N'$. Consequently

~~~math
                         a/N\ll e/(N')^2.                              \tag{5}
~~~

Apply these bounds to $F=G_j$ and $G=G_{j+1}(X^2)$. The shifts of the latter split into two orthogonal parity classes, so $e\ll_B s$ by (2). Thus for a constant $C$ depending only on $B$,

~~~math
     |r_j-r_{j+1}|\le C\sqrt s(1/N_j+1/N_{j+1}),\qquad
        r_{j+1}=0\ \Longrightarrow\ r_j\le Cs.                         \tag{6}
~~~

## A consecutive run at greater depth

Let $l$ be the first index with $r_l=0$. Then $0<r_{l-1}\le Cs$. For $j<l$ integrality gives $1/N_j\le r_j$. Thus for $j+1<l$,

~~~math
      |r_j-r_{j+1}|\le C\sqrt s(r_j+r_{j+1}),\qquad
      r_{l-1-h}\le Cs\exp(C'\sqrt s\,h) \quad(0\le h\lt l)
~~~

for an absolute multiple $C'$ of $C$. Since $r_0=1$, there are $\gg_B\ln(1/s)/\sqrt s$ terms. For $0\le h\le 1/\sqrt s$ we have $N_{l-1-h}\gg_B1/s$. For $h\le\eta\ln(1/s)/(2C'\sqrt s)$ we have $N_{l-1-h}\ge s^{-1+\eta}$ at small $s$. This proves the second assertion.

## Many indices with two distinct lifts

Put $Q=\lfloor c_0/\sqrt s\rfloor$ with $c_0$ sufficiently small in terms of $C$. From $[1/3,2/3]$ exclude the intervals of radius $2C\sqrt s/q$ around every $a/q$ with $1\le q\le Q$ and $0\le a\le q$. Their total length is at most $8C\sqrt s Q$, leaving length at least $1/6$.

Join the $r_j$ by successive line segments. Any segment meeting the retained set has both denominators $N_j,N_{j+1}>Q$. Otherwise take the smaller denominator $q$ and use (6) to put the whole segment in an excluded interval. Each such segment has length at most $2C\sqrt s/Q=O_B(s)$, and its two ends lie in $[1/4,3/4]$ for small $s$. Since the full path covers $[0,1]$, there are $\gg_B1/s$ different left indices $j$ with these properties.

At any one of these indices increase the original minimizing threshold to $v'=c_1\ln(1/s)/s$. For an arbitrarily small fixed $\epsilon>0$, choosing $c_1$ sufficiently small ensures that the new gcd $G'$ is monic with unit constant term, vanishes at $y_j$, and satisfies

~~~math
                  \deg G'+D_{G'}(n)\le \epsilon n.
~~~

Indeed the [codimension bound and threshold increase in (8)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-binary-count-at-every-prime) give minimizing cost $O(n(s+c_1))$, and the [shift estimate (7)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#capturing-every-relevant-minimizing-lattice) gives the claim. The marked factors are nontorsion by the same cycle exclusion as for $G_j$. The projection argument at $v'$ bounds the log number of remainders modulo $G'$ in any ordinary fiber by

~~~math
       -2n\ln(1-e^{-2v'})+4\pi\mathrm e\,n v'e^{-2v'}
                      \le n\exp(-c_1\ln(1/s)/s).
~~~

Use (4) at $G_j,G'$ with $e=\epsilon$ and $s$ sufficiently small. Both denominators are at least one, so the new proportion is within $O(\sqrt\epsilon)$ of $r_j\in[1/4,3/4]$. Choose $\epsilon$ so that both groups still have positive local order. Taking one marked factor in each gives the two nonconjugate units, and the remainder modulo $G'$ determines both evaluations. This finishes the proof.

The argument forces these long runs and simultaneous lifts if (1) holds. It still permits an unbounded sequence of such windows with $s$ tending to zero.
