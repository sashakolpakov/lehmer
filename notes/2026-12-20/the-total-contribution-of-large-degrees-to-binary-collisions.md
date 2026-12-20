# The total contribution of large degrees to binary collisions

At an odd $n$-bit prime $p$, let $S_x$ be the set of sums of subsets of $1,x,\ldots,x^{n-1}$, and put $s_x=|S_x|$. Use the multipliers

~~~math
   \mathcal X_p=\{x\in\mathbb F_p^\times:
                 \mathop{\mathrm{ord}}_p(x)\ge n,\quad s_x^{68}\le 2^n\}.
~~~

For $x\in\mathcal X_p$ define

~~~math
   q_x(y)=\frac{\#\{(a,b,c,d)\in S_x^4:a-b=y(c-d)\ne0\}}{s_x^3},
             \qquad y\in\mathbb F_p^\times .
~~~

There is no averaging over $x$ or $y$ in the bounds below. They concern the **sum** of the contributions at a prime.

## An exponential tail

Use $d_x$ for the degree of the marked nontorsion unit in [the additive energy theorem (1)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime), choosing any one of its witnesses from the projection proof. Write $H_x$ for the log Mahler measure of that unit. For every integer $D\ge1$,

~~~math
 \boxed{\begin{aligned}
    \sum_{\substack{x\in\mathcal X_p\\d_x\ge D}}\ \sum_{y\ne0}q_x(y)^5
             &\ll e^{-D/18} &&\text{at every prime},
    \\ \sum_{\substack{x\in\mathcal X_p\\d_x\ge D}}\ \sum_{y\ne0}q_x(y)^3
             &\ll e^{-D/18} &&\text{outside }\mathcal E .
 \end{aligned}}                                                       \tag{1}
~~~

Here $`\#\{p\le X:p\in\mathcal E\}=O(X^{1/8})`$. The second line also holds **on average over all primes at each bit length**, including the exceptional ones, and at **every prime** if we keep only $q_x(y)\ge\exp(-n/(100\ln(2n)))$. All constants in (1) are absolute.

In particular the same third-moment bounds hold, uniformly in $j\ge0$, for the coefficients

~~~math
     a_j(x)=\sum_{y\ne0}q_x(y)^3(1-q_x(y))^j
~~~

of the [positive collision series](one-coefficient-of-a-positive-series-of-collision-counts.md). At $1\le j\le e^{D/20}$ the sum of $j a_j(x)$ over the degree tail is $O(e^{-D/180})$. In the clipped version retain only the same slopes in the coefficients.

The argument gives a bound close to the critical power two. For each fixed integer $R\ge68$, restrict to $s_x^R\le2^n$. Outside the same $\mathcal E$ one has

~~~math
          \sum_{\substack{x:\ s_x^R\le2^n,\ x\in\mathcal X_p\\d_x\ge D}}
                    \ \sum_{y\ne0} q_x(y)^{2+6/R}
                        \ll_R e^{-D/(50R)} .                           \tag{2}
~~~

The tail at this power permits a small loss in the coefficient estimate. For $j\ge1$ the sum of $a_j(x)$ over those $x$ is $\ll_R j^{-1+6/R}e^{-D/(50R)}$, since $q^{1-6/R}(1-q)^j\ll j^{-1+6/R}$ on $[0,1]$. The [fixed-unit obstruction](one-coefficient-of-a-positive-series-of-collision-counts.md#a-sufficient-estimate-at-one-integer) would require $j a_j(x)$ bounded below even at arbitrarily large $j$ in its range for a single fixed degree. The bounds here still allow that possibility.

## Counting the candidate degrees

Put $u=(\ln2)/68$ and $\kappa=\tfrac12\ln(8/7)-31/10000$. The marked unit $\beta_x$ reduces to $x$ and satisfies

~~~math
    d_x\le n/40,\qquad
    nH_x+0.38d_x\le\ln s_x,\qquad
    \max_{y\ne0}q_x(y)\le e^{-\kappa d_x}.                            \tag{3}
~~~

For every fixed $R\ge68$ the number of possible monic irreducible polynomials of degree $d$ with nonzero constant term and log measure at most $(\ln2)/R$ is at most

~~~math
                   \exp\big(((\ln2)/(2R)+o(1))d\big)                 \tag{4}
~~~

as $d\to\infty$, by [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3) with fixed $T=2^{1/R}$. The number of possible $x$ at one prime costs at most another factor $d$, absorbed by the error in (4). For $R=68$ there is therefore an absolute bound $C e^{0.0052d}$ on this number at every $d$.

## Preserving all ratios

Write $A$ for the native set of binary sums at $\beta_x$. The proof of [the remainder estimate (6)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#reduction-of-pairs-of-sums) gives

~~~math
          s_x\le |A|\le s_x e^{9 n/800000}\le e^{0.01021 n}.           \tag{5}
~~~

Indeed the full remainder set maps onto $A$ and its multiplicity over a residue is at most $\exp(9f/20000)$ with $f\le n/40$.

For each $n$ take the list in (4) at $R=68$ through degree $n/40$, keeping nontorsion units satisfying the last bound on $|A|$ in (5). For each polynomial discard every $n$-bit prime dividing the absolute field norm of a nonzero element

~~~math
            (a-b)(g-h)-(c-d')(e-f'),\qquad
                     a,b,c,d',e,f',g,h\in A .                        \tag{6}
~~~

The log norm is at most $d\ln(2n^2)+2n u$, by bounding the factors at each embedding by $n\max(1,|\sigma\beta_x|)^n$ with the corresponding unit for that polynomial. Thus each nonzero value costs $O(\ln(2n))$ primes in the dyad. By (4)–(5) the number discarded is

~~~math
             \ll\ln(2n)\exp\big((8\cdot0.01021+0.0052/40)n\big)
                            \ll 2^{n/8}.
~~~

Summing over widths proves the asserted size bound for $\mathcal E$. A nonzero element of the order reducing to zero has norm divisible by $p$, by the determinant of multiplication in the order. Taking one factor in (6) to be one and one product to be zero preserves the individual readings. Cross multiplication now shows that all nonzero ratios of differences and their multiplicities agree exactly with those at one complex embedding. This holds simultaneously at all $x\in\mathcal X_p$ outside $\mathcal E$.

There is also a deterministic range. If $q_x(y)\ge\exp(-n/(100\ln(2n)))$, (3) forces $d_x\le n/(100\kappa\ln(2n))$. In this range $d_x\ln(2n^2)+2nu<\ln p$ for sufficiently large $n$, so the norm argument preserves all ratios for this $x$ at any prime.

## Incidences and the sums over all multipliers

For any complex set $A$ of size $s$ define $q(y)$ by the same nonzero-difference formula. We claim

~~~math
                          \#\{y:q(y)\ge1/L\}\ll L^2
                                      \qquad(L\ge1).                  \tag{7}
~~~

Take $t$ distinct nonzero slopes. The sum of $s^3 q(y)$ over them counts ordered pairs of distinct points of $A\times A$ on lines of the chosen slopes. It is at most $s^4$, sufficient for the bound $O(s^3\sqrt t)$ when $t\ge s^2$. For $1\le t<s^2$ put $K=s/\sqrt t$. Lines with at most $K$ points contribute at most $K t s^2$, since a point lies on just one line of each slope. By the [complex Szemerédi–Trotter theorem](https://arxiv.org/abs/math/0305283) the number of lines containing at least $k\ge2$ points is $O(s^4/k^3+s^2/k)$, with the bounded small $k$ range following by counting pairs. Group the remaining lines by dyadic occupancy from $\max(2,K)$ through $s$. Summing the squared occupancy gives $O(s^4/K+s^3)$. Thus the sum is $O(s^3\sqrt t)$, proving (7) by taking all slopes at or above the threshold.

At an arbitrary prime write $T_x=q_x(1)+1/s_x$. Then

~~~math
                         \#\{y:q_x(y)\ge1/L\}\ll T_x^2 L^4
                                        \qquad(L\ge1).                \tag{8}
~~~

Indeed the number $N$ on the left is at most $Ls_x$ because $\sum_y q_x(y)=(s_x-1)^2/s_x\le s_x$. For $L\le s_x$ we thus have $N\le s_x^2$ and $s_x^2 N\le p^2$ by the cutoff. Applying [Rudnev's estimate in Petridis, Theorem 2](https://arxiv.org/pdf/1602.02142#page=3) to these $N$ slopes and dividing by $s_x^3$ gives

~~~math
           N/L\ll T_x^{1/2}(N^{3/4}+N/s_x^{1/2})
                           \ll T_x^{1/2}N^{3/4}.
~~~

This proves (8). For $L>s_x$ use $N\le L s_x$ and $T_x\ge1/s_x$.

If the tail is bounded by $C L^b$ and all terms are at most $\Delta$, integration gives, at each $v>0$,

~~~math
             \sum_{y\ne0} q_x(y)^{b+v}
                        \le C\frac{b+v}{v}\Delta^v .                  \tag{9}
~~~

This uses $b=2$ or $4$ and integrates $`(b+v)t^{b+v-1}\#\{y:q_x(y)\ge t\}`$ on $0<t\le\Delta$. At $v=1$ take $\Delta=e^{-\kappa d_x}$ and sum over the degree list in (4). Since $\kappa-0.0052>1/18$, we obtain (1), including the deterministic restriction by the preceding section. For (2) use $b=2$, $v=6/R$ and $6\kappa-(\ln2)/2>1/50$ with (4).

On the exceptional primes the entire third-moment sum is at most $O(e^{(u+0.0052/40)n})$ by the trivial first moment and (4). The prime number theorem and the exceptional count bound their contribution to the prime average by $O(n2^{-7n/8} e^{(u+0.0052/40)n})$. For a nonempty tail $D\le n/40$, so this is $O(e^{-D/18})$ as well.

## A finite truncation with no algebraic input to the test

At degree cutoff $D$ retain an $x\in\mathcal X_p$ only if it is a root of a monic irreducible nontorsion unit polynomial of degree less than $D$ and log measure at most $u$. The list is finite and independent of $p$. Equation (1) bounds the total omitted mass. There is also a test needing no polynomial list. At a prime outside $\mathcal E$, discard every $x$ with

~~~math
                 \#\{(a,b,c,d)\in S_x^4:a-b=c-d\}\le e^{-D/16}s_x^3 .
~~~

The total discarded third moment is $O(e^{-D/18})$. Indeed the $d_x\ge D$ terms satisfy (1), while the remaining $O(e^{0.0052D})$ inputs satisfy (9) with $b=2$, $v=1$, $\Delta=e^{-D/16}$ by the mixed energy bound. Here $1/16-0.0052>1/18$. With the fifth moment the same proof applies at **every** prime. The number of retained inputs in either case is $O(e^{0.0052D})$ by (3) and the full energy bound used there.

Thus a bounded number of multipliers, independently of the prime, captures all but a prescribed **absolute** error. An arbitrarily small positive mass can still come from an arbitrarily high degree. This estimate alone cannot certify that the mass is zero.

## The critical moment with one additional additive equation

Put $Z_x=\sum_{y\ne0}q_x(y)^2$. This moment is the [eight-variable count](the-critical-moment-of-ratios-of-binary-differences.md#one-equation-in-the-prime-field) divided by $s_x^6$. Multiplying it by $T_x$ adds one independent equation $a-b=c-d$ on four further entries, with an additional factor $s_x^{-3}$. Uniformly in $D$ we have

~~~math
   \boxed{\displaystyle
      \mathbb E_p\sum_{\substack{x\in\mathcal X_p\\d_x\ge D}}
                         T_x\frac{Z_x}{\ln s_x}\ll e^{-D/18},}         \tag{10}
~~~

where the average is over all $n$-bit primes. The same estimate holds pointwise outside $\mathcal E$. Indeed (7) gives $Z_x\ll\ln s_x$ since every nonzero term before squaring is at least $s_x^{-3}$. Use $T_x\le e^{-d_x/16}$ and (4). On exceptional primes the same trivial bound $\sum_y q_x(y)\le s_x$ as before suffices for the average. Similarly (8) gives $\sum_y q_x(y)^4\ll T_x^2\ln s_x$ at every prime, so even **without** the extra equation the fourth moment divided by $\ln s_x$ has total degree tail $O(e^{-D/9})$ at every prime.

### Passing to the degree sum

There is an asymptotic formula in (10) using no choices of witnesses. Fix $R\ge68$ an integer, restrict to $s_x^R\le2^n$, and denote the average on the left of (10) without a degree restriction and with this support restriction by $B_n(R)$. For each monic irreducible nontorsion unit polynomial $P$ with $\deg P\le n$ and $H(P)=\ln M(P)<(\ln2)/R$, define $b_n(P)$ to be $T Z/\ln s$ at the native binary set of width $n$ in $\mathbb Q[X]/(P)$, with all slopes taken in that field. Then

~~~math
                    B_n(R)=\sum_P b_n(P)+o(1).                        \tag{11}
~~~

The part of the right side in degrees at least $D$ is $O(e^{-D/18})$ uniformly in $n$. Indeed (7) applies at a complex embedding. The first $\deg P$ positions give a full cube, so [the free-direction bound (5)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#an-energy-inequality-on-parallel-lines) gives $T\le(7/8)^{\deg P/2}$. Now sum (4). The restriction $\deg P\le n$ in (11) ensures the cube is present.

For fixed $D$ take all the polynomials of degree less than $D$ in this list. At sufficiently large widths every reduction of their roots occurs among the eligible inputs, with all the same ratios and energies. Indeed the norms in (6) are below $p$, and for $j<n$ the nonzero norm of $\beta^j-1$ at a root is bounded by $2^d e^{nH(P)}<p$. The upper bound $s\le (3n)^d e^{nH(P)}$ gives the support cutoff eventually. No two polynomials on the finite list share a root after reduction for large $n$, by their resultants. Conversely any input with $d_x<D$ comes from this list by (3) and the positive degree term in the [energy theorem (1)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime).

For each fixed irreducible polynomial the mean number of its roots over the primes in the dyad tends to one. This is the prime ideal theorem in the root field, removing the primes dividing the index of the power order and the prime ideals of residue degree above one. The finitely many $b_n(P)$ here are bounded. Thus the contribution of the union of these reductions is the finite sum up to $o_D(1)$. The omitted prime-side contribution is bounded by (10), since every omitted input has $d_x\ge D$. Let $D$ tend to infinity to prove (11).

If $`h_*=\inf_P H(P)`$ over all nontorsion units is below $(\ln2)/R$, fix just one such polynomial below this threshold. Its $b_n(P)$ is bounded below by a positive constant for large $n$. For $H(P)\le1/100$ this follows from the [critical tail](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces) and $T\ge s/|S+S|$. The same proof applies through $H(P)<(\ln2)/68$ because the [binary embedding count](a-power-saving-for-the-exceptional-geometric-lists.md#the-size-at-a-prescribed-count) applies throughout that range, giving $s\asymp_P n^b e^{nH(P)}$ with $b$ neutral conjugates. Conversely if $`h_*\ge(\ln2)/R`$ the cutoff is empty by the positive degree term. Therefore

~~~math
     \liminf_n B_n(R)=0
             \quad\Longleftrightarrow\quad h_*\ge(\ln2)/R.             \tag{12}
~~~

This gives the exponent $1/R$ at every prime if the left side vanishes. The exchange of the finite degree truncations and the width limit in (11) is justified by exponential tails on **both** sides. Showing that the limiting lower mass vanishes for some $R$ remains open.
