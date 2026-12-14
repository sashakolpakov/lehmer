# A fixed set of shifts for every doubling of the remainder modulus

Let $f$ be a monic irreducible integer polynomial of degree $d$ with constant term $\pm1$ and nontorsion root $\alpha$. Write $R=\mathbb Z[\alpha]$. The first extra equality modulo $q$ occurs at the least width $r_f(q)$ for which a ternary polynomial $G$ of degree below that width has $`G(\alpha)\in qR\setminus\{0\}`$. A ternary polynomial has coefficients in $`\{-1,0,1\}`$. [First-equality problem and disjoint-shift bound](the-first-extra-binary-equality-modulo-an-integer.md#how-much-one-doubling-can-cost)

There is a set $M\subseteq[0,\lceil 9d/2\rceil]$ of at most $d+1$ integer shifts, depending only on $f$, with the following properties.

1. The sum of $\alpha^j$ over $j\in M$ belongs to $2R$.
2. Every signed sum $\sum_{j\in M}\epsilon_j\alpha^j$ with $`\epsilon_j\in\{-1,1\}`$ is nonzero.

One may use $M\subseteq[0,3d]$ whenever $\alpha$ has a real conjugate. Thus at **every modulus** $q$, if $G$ is an earliest witness and some signing gives

```math
                  \left\|\sum_{j\in M}\epsilon_j T^jG(T)\right\|_\infty\le1,                \tag{1}
```

then $r_f(2q)-r_f(q)\le\max M$. Here the norm is the largest magnitude of a coefficient. The conclusion allows overlapping translates with arbitrarily large multiplicity. At any depth whose increment exceeds $\max M$, the same prescribed set $M$ has discrepancy at least two for the translates of **every** earliest witness. The degree-ten example below has bounded gaps between depths where (1) fails for every earliest witness. The general question is whether some absolute linear shift budget suffices with the shifts allowed to vary.

## Finding a support with no native zero signing

In the ordinary integral power basis form the $d$-row matrix of $1,\alpha,\ldots,\alpha^b$, $b=\lceil9d/2\rceil$ (or $3d$ in the real case). Consider the minimal dependent sets of columns after reduction modulo two. Their unique binary relations have all coefficients one. Suppose each of these sets admitted a signed zero relation over the integers. Then a set independent over the rationals must be independent modulo two: any binary dependence in it would contain one of those minimal sets. Conversely a rational dependence yields a binary dependence by dividing its integer coefficients by their gcd and reducing. Thus the two fields have the same independent sets. Every minimal dependence over the rationals consequently has primitive coefficients of absolute value one.

It follows that every nonzero determinant of $d$ columns has absolute value one. Indeed the first $d$ columns form the identity, and one can transform this basis to any other by single exchanges. At an exchange the determinant ratio has absolute value one by the signed relation on the fundamental circuit. Any square minor of fewer rows can be completed up to sign to a $d$-row determinant by appending the standard columns for the complementary rows. A repeated appended column only occurs when the smaller minor is zero. Hence the entire matrix in the power basis is totally unimodular.

The cubing bound excludes such a rational model of $b+1$ consecutive powers when $b\ge9d/2$, or $b\ge3d$ at a real conjugate. Therefore some minimal binary dependence has no native zero signing. Its support gives the claimed $M$, and rank $d$ bounds its size by $d+1$. The set can be found by finite enumeration using only the coefficients of $f$. If $f$ itself has a coefficient of magnitude at least two, the support of $f\bmod2$ already works with $b=d$: a signing that vanished natively would be $f$ or $-f$ by its degree and leading coefficient. [Cubing bound for a totally unimodular power model](../2026-12-11/cubing-bounds-the-length-of-a-totally-unimodular-model-of-irreducible-powers.md)

Given (1), the signed polynomial multiplying $G$ has nonzero value in $2R$ by the two properties of $M$. Since $R$ is an integral domain, the product has nonzero value in $2qR$, as required.

## The signed overlap graph

For a coefficient index $i$ join the shifts $j\in M$ with $G_{i-j}\ne0$. If no index sees more than two shifts, (1) is exactly a signed graph consistency test. For every index shared by shifts $u,v$ impose $\epsilon_u\epsilon_v=-G_{i-u}G_{i-v}$. Parallel edges are retained. These equations have a solution precisely when their labels multiply to $+1$ along every cycle, by propagating one chosen sign along a spanning tree in each component. Thus any delayed doubling has either a triple overlap on the fixed shifts or a cycle with label product $-1$. At unrestricted multiplicities, total unimodularity of the signed coefficient matrix $A_{ij}=G_{i-j}$ also suffices: the Ghouila-Houri characterization applied to its transpose gives (1) for any prescribed subset of columns. [Ghouila-Houri's criterion](https://www.cs.dartmouth.edu/~deepc/PUBS/CKP-full.pdf#page=17)

Even without a restriction on multiplicity, every delayed doubling forces a parity obstruction on at most $d+1$ columns and equally many rows. Indeed the matrix on $M$ cannot be totally unimodular. By Camion's criterion, some square submatrix has even row and column sums and total entry sum congruent to two modulo four. The row and column parities count the nonzero incidences. This applies even when several shifts overlap at one coefficient. [Camion's criterion, Theorem 1](https://www.lamsade.dauphine.fr/~rgrappe/papers/tu.pdf#page=1)

For a ternary $f$, let $g$ be the smallest difference of two nonzero coefficient indices. If the products $f_i f_{i-g}$ on the nonempty overlaps take both signs, a shorter explicit choice is

```math
                      M=\mathop{\mathrm{supp}}\big((1+T^g)f\bmod2\big)
                               \subseteq[0,d+g].
```

Indeed a native zero signing would equal $fQ$ with $\deg Q=g$ and with both extreme coefficients of $Q$ equal to $\pm1$. For $0<i<g$ the coefficient $f_i$ vanishes by minimality of $g$ and $f_0\ne0$. The proposed support contains none of these indices, hence the interior coefficients of $Q$ vanish too. At every overlap the two shifted copies would have to cancel. Opposite overlap products make this impossible.

## Alternation along an order of the shifts

There is a second sufficient condition using fewer than $\lceil9d/2\rceil$ consecutive shifts. Choose distinct nonnegative shifts $a_0,\ldots,a_{l-1}$ in any order, and fix column signs $\kappa_j$. Suppose that in each row of $(\kappa_j G_{i-a_j})_j$ the nonzeros form a single interval in this order, and have one sign on that interval. Write $d'$ for the binary rank of the vectors $\alpha^{a_j}G(\alpha)/q\bmod 2R$. If $l\ge 2d'$ and $l\ge1$, then

```math
                         r_f(2q)\le r_f(q)+\max_j a_j .                 \tag{2}
```

The fixed shifts need not contain the preceding set $M$. Let $U\subseteq\mathbb F_2^l$ be the kernel of these binary syndrome columns. Given a selected support $u\in U$, alternate the signs of its selected positions in their chosen order and multiply by $\kappa_j$. In every coefficient row the selected interval receives an alternating sum, so the signed sum of translates is ternary. The evaluation in $R$ is in $2qR$.

It remains to find $u$ for which this evaluation is nonzero. Write $w_j=\kappa_j\alpha^{a_j}$ and $\chi_j(u)=(-1)^{u_0+\cdots+u_{j-1}}$ for $0\le j\le l$. Twice the signed evaluation divided by $G(\alpha)$ equals

```math
                w_0\chi_0+\sum_{j=1}^{l-1}(w_j-w_{j-1})\chi_j-w_{l-1}\chi_l.
```

Each coefficient here is nonzero since distinct powers of a nontorsion unit cannot be equal up to sign. The distinct prefix characters include the constant character and span the dual of $U$, because their successive quotients are all coordinate characters. There are at least $l-d'+1$ distinct characters among $l+1$ positions, so for $l\ge2d'$ at least one occurs exactly once. Character orthogonality on $U$ makes the displayed function nonzero somewhere. This proves (2).

For example take a stride $t\ge1$ and suppose that in each residue class modulo $t$ the nonzero coefficients of $G$ occupy one contiguous interval of that class. Suppose further that for some $`\delta\in\{-1,1\}`$ they have the form $c_r\delta^k$ at positions $r+kt$, with $`c_r\in\{-1,1\}`$ depending on the occupied class. The shifts $0,t,2t,\ldots$ satisfy the signed interval criterion with $\kappa_j=\delta^j$. Consequently the doubling costs at most $(2d-1)t$ sites, regardless of each interval's length. At a depth with increment greater than $(2d-1)t$ this pattern of coefficients is excluded for every earliest witness.

## Opposite overlap signs both occur at a known small unit

Consider the Salem polynomial

```math
             T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1
```

with real root $\beta=1.176280818\ldots$ and $H=\ln\beta$. There is a constant $B$ such that **in every sufficiently late interval of $B$ dyadic depths** some depth $k$ has this property: every earliest witness $G$ for $2^k$ has nonzero coefficient pairs at distance 31 of **both** relative signs.

Indeed $T^{31}+1$ is divisible by $f$ modulo two. Its quotient has support $`\{0,1,2,5,7,9,10,11,12,14,16,19,20,21\}`$. Thus both $1+\beta^{31}$ and $1-\beta^{31}$ are nonzero elements of $2R$. If either relative sign of overlap is missing, one of $(1\pm T^{31})G$ is ternary and the increment costs at most 31.

For this fixed source the two-term first-equality formula gives $r_f(2^k)=Ak-C\ln k+O_f(1)$ with $A=10\ln 2/H>42$ and $C=8/H$. Choose a fixed $B$ with $(A-31)B$ greater than twice a bound on the absolute remainder plus one. At large $k$ the logarithmic correction in $r_f(2^{k+B})-r_f(2^k)$ tends to zero. This difference exceeds $31B$, so some intervening increment exceeds 31. The same argument gives bounded gaps for exceeding any fixed budget smaller than $A$. In particular at these depths every choice of the real-conjugate template of span at most 30 fails (1) for every earliest witness. For this polynomial one explicit such support is $`\{0,4,6,8,9,10,11,12,13,14\}`$: the ten power columns sum to zero modulo two and have determinant $-2$ in the integral power basis in their given order. [Two-term formula and its range](the-first-extra-binary-equality-modulo-an-integer.md#neutral-conjugates-determine-the-second-term)

## How frequently a slow source must defeat the shifts

Put $H=\ln M(f)$, $b=\pi^2/(2\mathrm e)$ and $\delta=\exp(-b/H)$. Consider a sequence with $H\to0$. Fix $0<\epsilon<1$. Among the depths $1\le k<d$, at least
```math
              \gg_\epsilon\ \delta^{-1}
                   \ln\!\left(1+\frac{d\delta}{\ln(2d)}\right)
```
distinct depths satisfy
```math
              r_f(2^{k+1})-r_f(2^k)\ge (1-\epsilon)d\ln2/H.
```
This number tends to infinity. At each of those depths, (1) fails for every earliest witness. Also the positive differences of that witness's support have at least $(1-\epsilon)(\ln2)/H-1$ distinct values. In particular many distinct levels exhibit the obstruction simultaneously. [Disjoint-shift inequality](the-first-extra-binary-equality-modulo-an-integer.md#how-much-one-doubling-can-cost)

Here are the estimates behind the count. Take $l$ nearest to $1/(2H)$ in the reflected Gaussian bound. Its exponent $Y=\pi^2 l e^{-2lH}$ is $b/H+O(H)$ by Taylor expansion at the maximum. Its loss per site is $O(e^{-Y}/l)=O(H\delta)$. Dropping the nonnegative rank term gives, at every width $m$, at least $\exp(mH(1-O(\delta)))$ distinct integer sums. [Gaussian inequality and Poisson summation](the-measure-window-for-a-first-extra-equality-after-five-degree-squares.md#an-estimate-with-an-exponentially-small-loss)

Write $r_j=r_f(2^j)$. Pigeonhole gives $r_k\le 1+dk\ln2/[H(1-O(\delta))]$. At the other endpoint the norm of a witness gives $(r_j-1)H\ge dj\ln2-d\ln r_j$. For $1\le j\le d$ one has $\ln r_j\ll\ln(2d)$, using the degree bound $H\gg1/d$ along the sequence. Subtracting the bounds at $k$ and $k+L\le d$ yields
```math
         H(r_{k+L}-r_k)/d\ge L\ln2-O(\ln(2d)+k\delta).
```
Thus every full interval of $\lceil B_\epsilon(\ln(2d)+k\delta)\rceil$ consecutive depths starting at $k$ contains one of the asserted large jumps, for a sufficiently large constant $B_\epsilon$. Form consecutive disjoint intervals of those lengths, starting at one. The integral of $1/(\ln(2d)+u\delta)$ on each interval, and on the last unfinished interval, is at most $B_\epsilon+1$. The integral up to $d$ gives the claimed lower count. [Norm and degree bounds](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)
