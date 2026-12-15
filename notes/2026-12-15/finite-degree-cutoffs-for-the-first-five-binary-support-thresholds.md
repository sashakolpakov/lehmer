# Finite degree cutoffs for the first five binary support thresholds

For a nontorsion algebraic unit $\alpha$, let $Y_t(\alpha)$ count distinct sums of subsets of $1,\alpha,\ldots,\alpha^{t-1}$. A budget $j$ permits $2^j$ distinct sums. Write $L_j$ for the longest width any unit can reach on that budget, and set

~~~math
 Q_0=0,\qquad Q_N=\max_{1\le j\le N}\left\lceil\frac{L_j}{j}\right\rceil,
 \qquad J(z)=\sum_{N\ge1}(Q_N-Q_{N-1})z^N .
~~~

A threshold $k+1$ is first reached at the least budget $j$ at which some unit has $Y_{kj+1}(\alpha)\le2^j$. The following cutoffs hold over **all** nontorsion algebraic units.

| Threshold reached | First budget or upper bound | Sufficient degrees to locate its first occurrence |
| --- | ---: | --- |
| 1 | 1 | Degree two suffices |
| 2 | 6 | Golden ratio, degree two |
| 3 | 27 | Plastic number, degree three |
| 4 | At most 186 | Every witness at the first occurrence has degree at most 52 |
| 5 | At most 1281 | Every witness at the first occurrence has degree at most 310 |

Thus the first five thresholds have a finite search in ordinary polynomial degree. The fourth and fifth entries give search bounds. The exact first budgets in those two rows have yet to be computed. A sixth threshold, if it occurs at budget $j$, requires a unit of stable degree at least 56 and Mahler measure strictly below $1.149$. It also requires $j\ge257$ and ordinary degree less than $(5j+1)/22$. Here stable degree is the least degree of any positive power of the unit. [Exact arithmetic for the table and exclusions](verify_subset_sum_budget_thresholds.py)

There are two resulting generating polynomials for restricted classes. For the class of all units of Pisot measure, repeating the definitions within the class gives **exactly** $J(z)=z+z^6+z^{27}$. The same three-term answer holds over **all units of measure at least $1.2605$**. For the search class consisting of every unit of stable degree at most 55 together with every unit of measure at least $1.149$, its record series has the form

~~~math
             z+z^6+z^{27}+z^u+z^v,
             \qquad 28\le u\le186,\qquad u\le v\le1281 .
~~~

This class allows arbitrarily large ordinary degrees. No coefficient past index 1281 is needed, and the two unspecified exponents have a finite search through degrees 52 and 310, respectively. Here and below the series index is the budget. The degree bounds in the table refer to the polynomials defining the units. For the unrestricted series we give below a stopping rule from any proved polynomial-coefficient recurrence. Such a recurrence and a last unrestricted threshold remain open.

## Locating the finite thresholds

The certified unrestricted minimum of $Y_t$ is known through width 56. Inverting these counts for $1\le j\le27$ gives jumps of the running ceiling at budgets 1, 6 and 27, with widths 1, 7 and 55, respectively. For example, the minima at 55 and 56 are 118,301,700 and 156,750,645, on opposite sides of $2^{27}$. At these initial widths the minimizing units are golden or plastic, so the same first three records apply to either restricted class. [Exact minimum through width 56 and the Pisot class at all widths](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md)

Let $\tau$ be the degree-ten Lehmer unit. The explicit lattice-volume upper bound for its counts is $U_t=C(t+7/10)^8(117629/100000)^t$ for $t\ge236$, with rational $C$ as in the cited proof. Integer cross-multiplication gives

~~~math
              Y_{559}(\tau)\le U_{559}<2^{186},\qquad
              Y_{5125}(\tau)\le U_{5125}<2^{1281}.
~~~

These establish the fourth and fifth threshold in the full class and the class containing every unit of stable degree at most 55. [Degree-ten lattice-volume bound and exact constant](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings)

For the exclusions, write $t=qd+s$ with $0\le s<d$ and put $F_d(t)=(q+1)^{d-s}(q+2)^s$. Then $Y_t(\alpha)\ge F_d(t)$ in degree $d$, by counting rationally independent sublists of the power vectors arranged in consecutive bases. For fixed $d$, the successive ratios of $F_d(t)$ are $(q+2)/(q+1)$ on each block, so $F_d(t)^{1/t}$ decreases weakly as $t$ increases. For fixed $t$, $F_d(t)$ increases weakly with $d$. Indeed it is the maximum of $\prod_i(1+v_i)$ over $d$ nonnegative integers with sum $t$, attained when the entries are as equal as possible. Appending a zero preserves that product. [Independent-sublist bound and proof](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

The two integer comparisons

~~~math
                  F_{53}(559)^3>2^{559},\qquad
                  F_{311}(5125)^4>2^{5125}
~~~

therefore exclude all degrees at least 53 for a crossing at width $3j+1\le559$ and all degrees at least 311 at width $4j+1\le5125$. In particular the fourth threshold is attained at the same budget over all units as it is over units of stable degree at most 55. To carry out the finite searches, factor the nonzero signed polynomials of degree at most $j$. Every witness with $Y_{kj+1}\le2^j$ for $k\ge1$ has a collision in its first $j+1$ positions, giving one such polynomial. Keep nontorsion unit factors in the degree range, and count binary remainders modulo each factor through the indicated width. For the restricted search, Mahler measure is a real algebraic comparison. Stable degree can be tested by raising all roots to one common multiple of the orders of their torsion quotients. Each such order is at most $2d^4$. [Finite torsion quotient test](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#the-integer-inequality-to-prove)

## Where a sixth threshold can come from

For the Pisot-measure class the known minimum counts at all widths and block concatenation give $Y_t(\alpha)\ge\rho^t$, where the plastic number satisfies $\rho^3=1+\rho>2$. Indeed for large multiples of $t$ the class minimum is attained at $\rho$, whose real binary sums have gaps at most one and cardinality at least $\rho^{mt}$. Use $Y_{mt}(\alpha)\le Y_t(\alpha)^m$. Hence the third threshold is the last in that class.

For every unit of stable degree at most 55, the all-width bound is $Y_t(\alpha)\ge\tau^t$, and $\tau^5>2$. For any unit in any degree the two-group collision bound gives, with $\Theta(v)=\sum_{i\in\mathbb Z}\exp(-vi^2)$,

~~~math
       Y_t(\alpha)^2\ge
       \left(\frac{\Theta(1/2)}{\Theta(M(\alpha)^4/2)}\right)^t .
~~~

The ratio of theta values increases with $M$. Its third power at $M=1.2605$, fourth power at $M=1.1895$, and fifth power at $M=1.149$ each exceed four, by the rational bounds in the verifier. In particular a fourth threshold requires $M<1.2605$ and a fifth requires $M<1.1895$. Both known witnesses of the first three thresholds belong to the class $M\ge1.2605$, giving the asserted three-term polynomial there. The fifth-power comparison proves $Y_t>2^{t/5}$ for all units in the second restricted class. The degree-ten witness already reaches threshold five there, so this proves its generating-polynomial cutoff. [Stable-degree lower bound and two-group estimate](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

Any witness crossing threshold six at $t=5j+1$ consequently has $d\ge56$ and $M<1.149$. Since $F_{56}(1281)^5>2^{1281}$, the same monotonicity proves $j\ge257$. If $d\ge t/22$, the balanced occupancy numbers in $F_d(t)$ are all at most 22. For $1\le i\le22$, $(1+i)^{1/i}\ge23^{1/22}>2^{1/5}$. Multiplying the bounds gives $F_d(t)>2^{t/5}$ and excludes these degrees at every budget.

## An exact stopping rule for a Wilf-style recurrence

Every coefficient $f_N=Q_N-Q_{N-1}$ is an exactly computable nonnegative integer. Every $L_j$ is finite, and the explicit unconditional estimate

~~~math
          L_j\le 2j\log 2\left(1+\frac{\log^3(3j)}4\right)\qquad(j\ge2)
~~~

gives $\sum_{N\le X}f_N=Q_X=O(\log^3(3X))$. In particular the occupied indices have density zero. The estimate uses Voutier's degree bound on a unit giving a short collision, and a largest-atom estimate for its native binary sums. [Proof and finite computation of each budget](how-large-the-degrees-at-doubled-binary-support-budgets-must-be.md#an-absolute-bound-for-the-logarithm-in-6) · [Voutier, Corollary 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf#page=4)

Suppose one proves an identity $\sum_{i=0}^r p_i(N)f_{N+i}=0$ for all $N\ge N_0\ge1$, with rational polynomials $p_0p_r\ne0$. Then **all records occur through**

~~~math
   B=\max\big(\{1,N_0-1\}\cup\{n\in\mathbb Z_{\ge1}:p_0(n)=0\}\big).
~~~

For $r>0$, beyond all integer roots of $p_r$ the sequence has a run of $r$ zeros, because its support has density zero. The recurrence propagates these zeros forever. If its last occupied index $b$ is at least $N_0$, the recurrence at $b$ now reads $p_0(b)f_b=0$. The same cutoff follows directly for $r=0$. Only the integer roots of the coefficient of $f_N$ and the recurrence onset are needed in the displayed bound.

Compute $Q_B$ from the finitely many budgets through $B$, using the degree-$`j`$ signed collision test when $L_j>j$ and the fallback $L_j=j$ otherwise. Then for every unit and every $t\ge1$ one has

~~~math
                         Y_t(\alpha)\ge 2^{t/Q_B},
             \qquad       M(\alpha)\ge 2^{1/Q_B}.
~~~

Indeed $mt\le Q_B\lceil m\log_2 Y_t(\alpha)\rceil$ by concatenating $m$ words. Send $m$ to infinity. For the measure conclusion the number of native endpoints is at most $(1+2t)^d M(\alpha)^{t-1}$ by embedding-box packing. Conversely a uniform measure gap implies a uniform exponential lower bound on $Y_t$ by the theta inequality above. It makes $Q_N$ a bounded nondecreasing integer and $J$ a polynomial. [Embedding-box count](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

This also identifies what an analytic asymptotic would need to exclude. If there are infinitely many jumps, $J$ has radius one by the coefficient bound and integrality. Analytic continuation across any point of that circle would make $J$ rational by the Pólya–Carlson theorem. Its constant-coefficient recurrence would then force finite support by the preceding proof. Thus $J$ is either a polynomial or has the entire unit circle as a natural boundary. A certified recurrence supplies the effective cutoff above. Exact arithmetic on a finite prefix alone supplies no identity for the unrestricted tail. [Pólya–Carlson theorem](https://arxiv.org/pdf/1211.6645#page=3)

## Which series to use even in the solved Pisot class

The raw series $W(z)=\sum_{j\ge1} L_j z^j$ for the Pisot-measure class already has the entire unit circle as a natural boundary. Indeed $L_j/j\to (\log2)/(\log\rho)$. The upper bound follows from $Y_t\ge\rho^t$, and the lower bound follows by taking the plastic number itself, whose binary count has exponential rate $\log\rho$ by the embedding-box upper bound. The limit is irrational, since a rational value would give $\rho^a=2^b$ for positive integers $a,b$, contradicting the absolute field norm of a unit. Abel averaging gives

~~~math
                \lim_{r\uparrow1}(1-r)^2 W(r)=\frac{\log2}{\log\rho}.
~~~

An integer-coefficient series of radius one admitting continuation through any point of the circle is rational by Pólya–Carlson. Such a rational series has rational numerator and denominator over the rationals, as follows by solving the linear equations for its shortest normalized denominator over the coefficient field. A finite limit after multiplication by $(1-r)^2$ would then be rational. This proves the natural boundary. In this class taking the record increments turns the raw series into the three-term polynomial above. In particular a Wilf search for a polynomial-coefficient recurrence of the raw widths in this class cannot succeed, since a linear differential equation with polynomial coefficients has only finitely many possible finite singularities. [Pólya–Carlson and the obstruction to D-finiteness](https://arxiv.org/pdf/1211.6645#page=3)
