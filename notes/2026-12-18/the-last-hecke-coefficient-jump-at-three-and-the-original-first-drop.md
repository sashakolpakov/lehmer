# The last Hecke coefficient jump at three and the original first drop

Let $G_w$ minimize $2^{\deg P}\lVert P^{[w]}\rVert_1$ over minimal polynomials of nontorsion algebraic units. Root powering retains multiplicities. Write $T_w$ for the score of the degree-ten Lehmer polynomial. Let $D$ be the first width $64\cdot2^J$ with $G_D<T_D$, if it exists. For $m=2^v u$ with $u$ odd, use the existing score bits and their Lambert coefficients

~~~math
 w(m)=64\cdot2^v u^4,\qquad c_m=(G_{w(m)}/1024)\bmod 2,\qquad
 L(q)=\sum_{m\ge1}\frac{mc_m q^m}{1-q^m}=\sum_{n\ge1}a_nq^n .
~~~

Define $R_{-1}=0$ and $R_j=4a_{2^j}-a_{3\cdot2^j}$ for $j\ge0$. The first drop is exactly determined by the last change of these integers modulo nine. If the benchmark persists, every $R_j$ is zero. If a first drop occurs, then

~~~math
 D=128\cdot2^{\,\max\{j\ge0:R_j\not\equiv R_{j-1}\pmod 9\}} .
 \tag{1}
~~~

A second test reads this same series on arbitrarily late dyadic indices. The benchmark persists at all original dyadic widths **if and only if** $a_{3\cdot2^j}\equiv4a_{2^j}\pmod{81}$ for unboundedly many $j$. The earlier test modulo 25 uses a different schedule, in which the bit at $m$ is read at $64m^6$. [Earlier dyadic Hecke test](../2026-12-16/one-more-hecke-digit-at-five-on-the-dyadic-coefficients.md)

## Which digit can distinguish the alternatives

The established score comparison gives the following arithmetic input. At an index prime to 31, the bit is one precisely for equality $G_{w(m)}=T_{w(m)}$. Multiples of 31 have bit zero, and $c_{2m}\le c_m$. A strict loss at any sampled width $w$ implies strict loss at every integer width at least $17w/6$. To recall the last step, the winning polynomial has degree $d\ge56$ and measure $\mu$ with $2^d\mu^w<2^{20}\tau^w$, where $\tau$ is the benchmark measure. For $s/w\ge17/6\ge(2d-10)/(d-20)$ this gives $4^d\mu^s<2^{10}\tau^s\le T_s$. The dyadic widths 64, 128 and 256 all have equality. If the dyadic benchmark persists, the full selector is $c_m=\mathbf1_{31\nmid m}$. [Original-width bits and dyadic persistence](../2026-12-17/the-critical-period-at-the-original-dyadic-first-drop.md#which-widths-the-bits-detect) · [Propagation across ordinary widths](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For a series with zero constant term, use the formal weight-two Hecke formula $[q^n]T_3 L=a_{3n}+3a_{n/3}$ for positive $n$, taking nonintegral subscripts as zero. The operator gives zero constant term here. On the full selector, restoring the constant $5/4$ gives the weight-two form $(31E_2(31z)-E_2(z))/24$ of level 31 and eigenvalue four. Removing that constant preserves the Hecke equality on every positive coefficient. [Good-prime Hecke coefficient formula](https://wstein.org/books/ribet-stein/main.pdf#page=77) · [Level-31 Eisenstein series](../2026-12-15/the-hecke-relation-at-two-for-the-first-drop-generating-function.md)

For $n=3^v t$ with $3\nmid t$, direct divisor expansion gives

~~~math
 [q^n]\,(4L-T_3L)
 =3^{v+1}\sum_{d\mid t}d(c_{3^vd}-c_{3^{v+1}d}).
 \tag{2}
~~~

Indeed $a_{3n}-a_n$ sums the divisors with 3-adic valuation $v+1$, while $a_n-a_{n/3}$ sums those with valuation $v$. Every summand in (2) is nonnegative for the actual bits. Tripling any index multiplies its sampled width by 81, which carries a loss past the propagation threshold, and it preserves divisibility by 31. Reduction modulo three therefore gives the Hecke equality under either alternative. In fact divisibility in (2) holds for arbitrary integral selector weights, irrespective of their signs.

Taking $n=2^j$ in (2) and subtracting the preceding dyadic coefficient gives

~~~math
             R_j-R_{j-1}=3\cdot2^j(c_{2^j}-c_{3\cdot2^j}).              \tag{3}
~~~

Suppose $D=64\cdot2^J$ exists. Then $c_{2^j}$ is one exactly for $0\le j<J$, and $c_{3\cdot2^j}$ also forms an initial string of ones. Its length $s$ is at most $J-1$, because $w(3\cdot2^{J-1})=81D/2\ge17D/6$. Thus the nonzero jumps in (3) occur exactly for $s\le j<J$. Each is divisible by three exactly once. This proves (1), including $s=0$.

At the first vanished bit in the shorter string the width is $w(3\cdot2^s)=81\cdot64\cdot2^s$. Since $256\ge81\cdot17/6$, the original dyadic width $64\cdot2^{s+8}$ already has a strict loss. Thus $1\le J-s\le8$. Summing (3) gives the stabilized value

~~~math
 R_\infty=3\cdot 2^s(2^{J-s}-1),\qquad
 D=128\cdot 2^{\lfloor\log_2(R_\infty/3)\rfloor}.
~~~

For $1\le k\le8$ the valuation $v_3(2^k-1)$ is zero at odd $k$. At $k=2,4,6,8$ it equals $1,1,2,1$, respectively. Hence $81\nmid R_\infty$, proving the criterion on unboundedly many indices. The outstanding step is an arithmetic reason that the actual coefficients receive this additional divisibility infinitely often.

The automatic digit and any prescribed finite prefix can coexist with failure of the stronger congruence. Fix an arbitrarily large number $W$ and use the model bits $\mathbf1_{31\nmid m}\mathbf1_{w(m)\le W}$. They are decreasing under doubling and tripling, and vanish at every width after the cutoff. They agree with the benchmark on any prescribed prefix for sufficiently large $W$. The two initial strings in (3) still have lengths differing by at least one and at most eight. Indeed the first dyadic width exceeding $W$ is at most twice $W$, whereas tripling the preceding index multiplies its width by 81. If $81\cdot64\cdot2^s>W$ then $64\cdot2^{s+8}>W$ as well. Hence the model fails modulo 81 at every sufficiently late dyadic index. An argument lifting the automatic congruence must use a property of the minimizing polynomials beyond these support bounds.

There is an exact distance statement across all positive Fourier coefficients. Put $`\|f\|_3=\sup_{n\ge1}|[q^n]f|_3`$ with $|3|_3=1/3$. After a drop, $L$ has distance exactly $1/3$ from the formal eigenspace $T_3f=4f$ in $q\mathbb Z_3[[q]]$. To attain it, put $[q^{3^vt}]f=(1+3+\dots+3^v)a_t$ for $3\nmid t$. The coefficient recurrence gives $T_3f=4f$, and the divisor expansion gives $a_{3^vt}\equiv a_t\pmod3$. For the lower bound, $4-T_3$ is a contraction, and its coefficient at $2^s$ is $3\cdot2^s$ by (3). At the benchmark the distance is zero.

For the positive coefficients of classical holomorphic modular forms of positive integral weight and congruence level, with integral Fourier coefficients up to a common denominator prime to three, the distance after a drop is exactly one. Indeed the support $`S=\{m:c_m=1\}`$ is finite in that case since $w(m)\ge64m$ and every width beyond $17D/6$ loses. As $1\in S$, one has $a_n=1$ on the positive-density progression $`n\equiv1\pmod{\mathop{\mathrm{lcm}}(S)}`$. Serre's divisibility theorem makes the positive coefficients of each such modular form zero modulo three on a density-one set. These conclusions persist when the level and weight are unrestricted. The level-31 benchmark supplies distance zero on the other branch. [Serre's divisibility theorem](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0/) · [Fixed-prime coefficient density for the sixth-power schedule](../2026-12-15/how-close-the-score-lambert-series-is-to-modular-forms-in-density-modulo-seven.md)

The same two tests locate the first original dyadic width below any fixed growth threshold $0<\lambda<(\ln2)/64$. Use $c_m=\mathbf1_{31\nmid m}\mathbf1_{G_{w(m)}\ge e^{\lambda w(m)}}$ in the same Lambert series. The first bit is one because $G_{64}\ge2$. If a degree-$`d`$ winner of measure $\mu$ has $G_w<e^{\lambda w}$, then $2^d\mu^w<e^{\lambda w}$ and $4^d\mu^t<e^{\lambda t}$ for all $t\ge2w$. Conversely a unit of log measure below $\lambda$ falls below the threshold at every sufficiently large width by the same upper bound. These facts give the initial strings, transfer of a loss after doubling, and $J-s\le8$ because $2\cdot81\le256$. Thus (1) recovers the exact first dyadic threshold failure if one exists. A positive uniform gap is equivalent to the congruence modulo 81 occurring at unboundedly many $j$ for some such fixed $\lambda$.

## A leading coefficient on the sixth-power schedule

For the separate selector $c_m=(G_{64m^6}/1024)\bmod2$, keep the definitions of $L,a_n$. If a first drop occurs, let $M\ge2$ be the first omitted index prime to 31 and put $b=(17/6)^{1/6}$. All eligible indices below $M$ are present and all indices at least $bM$ are absent. For every $n$ coprime to 93 in $bM/3\le n<2M/3$, equation (2) gives the integer identity $4a_n-a_{3n}=3n$. Indeed $c_n=1$, $c_{3n}=0$, and each proper divisor $d\le n/2$ satisfies $3d<M$. This includes even indices. The interval contains $(20/93)(2-b)M+O(1)$ witnesses modulo nine by periodicity. For the sparse test, the largest dyadic $2^k<M$ satisfies $M/2\le2^k<M$ and $3\cdot2^k>bM$. The first nonzero jump is therefore at a dyadic $M/3\le2^j<M$, where $R_j=3\cdot2^j$. This covers $M=2$ as well. Here the underlying ordinary score is taken at width $64M^6$; formula (1) uses the original dyadic widths. [Sixth-power transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)
