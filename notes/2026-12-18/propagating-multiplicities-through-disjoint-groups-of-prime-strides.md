# Propagating multiplicities through disjoint groups of prime strides

Use nonzero algebraic numbers $\gamma_i$ which are not roots of unity. Require that for $i\ne j$ no quotient $\gamma_i^a/\gamma_j^b$ with **positive** integers $a,b$ is a root of unity. Fix positive integers $t_i$ and put
~~~math
                    B=\sum_i t_i^2,\qquad R=N/B .
~~~
The list is finite and nonempty. It need not be closed under conjugation.

**Theorem.** Let $F$ be any monic integer polynomial with nonzero constant term, degree $D$, and multiplicity at least $t_i$ at each $\gamma_i$. Write $T_F(N)$ for the Euclidean covolume of the first $N$ shifts of $F$. With absolute constants, for all sufficiently large $R$,
~~~math
               \boxed{\displaystyle
        D+\ln T_F(N)\gg B R^{1/4}(\ln R)^{3/4}.}                       \tag{1}
~~~
The marked roots can have extra multiplicity in $F$. All other roots and multiplicities are unrestricted.

For the minimal polynomial $P$ of a nontorsion algebraic unit, let $d$ count the classes of its roots modulo roots of unity. Take $N$ independent fair binary digits and let $A_{N,t}$ be the negative logarithm of the largest atom of the remainder of their polynomial modulo $P^t$. Then (1) gives
~~~math
               \boxed{\displaystyle
         A_{N,t}\gg N\left(\frac{\ln(2+R)}{1+R}\right)^{3/4},
                   \qquad R=\frac{N}{dt^2}.}                          \tag{2}
~~~
In particular this lower bound applies to the log number of remainders. We have $d=\deg P$ whenever there are no torsion quotients between distinct conjugates, including for Salem numbers. For this application equal absolute logarithmic heights ensure that any positive-power quotient which is torsion has equal exponents. Choosing one root in each class therefore gives a valid list.

The [full-degree extension](#when-all-conjugates-can-be-used) below also gives (2) with $d=\deg P$ in a range depending on how close $\ln M(P)$ is to the minimum at its degree.

For $t=1$ and no torsion quotients this recovers the [fourth-root estimate](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md). At variable depth the factor $t^2$ enters the effective number of roots. For $1\ll t\ll\sqrt{N/d}$ with $R\to\infty$ the estimate is of order
~~~math
                 N^{1/4} d^{3/4} t^{3/2}
                         \big(\ln(N/(dt^2))\big)^{3/4}.
~~~
The [parity estimate](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) alone gives a logarithm instead of a positive power of $R$ in the lower bound per unit of $B$. The proof below uses that estimate repeatedly on different sets of roots of the **same** polynomial.

## Why one comparison of powered roots is insufficient

Write $V_q$ for the monic polynomial on the $q$-th powers of the roots of $F$, keeping the maximum multiplicity in each fiber. Initially compare $F^m$ with $V_q$ at each prime $q$ in a set of order $m^2$ primes. A root $\gamma$ of multiplicity $t$ in $F$ should contribute about $mt^2\ln q$ to a log resultant. But even $\lceil t/m\rceil$ copies of $\gamma^q$ already in $F$ could conceal this entire contribution when taking least common multiples.

The main step shows that if the comparisons have low total cost, then the sum of squared multiplicities of the powered roots **in $F$ itself** grows by a factor at least four. We then repeat with a new group of primes, halving $m$. Thus the number of primes needed decreases geometrically. Primes in different groups must be disjoint to control how other products of powers can interfere.

## The two estimates used at each stage

Suppose towards a contradiction that $R\to\infty$ and (1) fails by a factor tending to infinity. Write
~~~math
 \begin{aligned}
            Q&=(R\ln R)^{1/2},\qquad M=(R/\ln R)^{1/4},
            \qquad W=\lfloor N/(8Q)\rfloor\asymp BM^2,
            \\ E&=D+\ln T_F(N)=o(BM\ln Q).
 \end{aligned}                                                         \tag{3}
~~~
In particular $N/D\ge R^{1/2}$ for large $R$. By the [weighted parity lemma (6)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) with width $N+D$, writing $`\nu(z)=\mathop{\mathrm{ord}}_z F`$, we have
~~~math
       D=o(BM),\qquad
            \sum_{z\in Z}\nu(z)^2\ll E/\ln Q=o(BM)                     \tag{4}
~~~
for **any** set $Z$ of distinct complex numbers. For the first assertion use the disjoint-block estimate at the start of that lemma. Zeros of $\nu$ in (4) can be ignored. All the little-oh estimates derived from (3) are uniform in the choices below.

For an integer $2\le m\le M$, take any $s\le64m^2$ primes $q$ in $[Q,4Q]$. In any order, start with $C=F^m$ and for each $q$ write
~~~math
       J_q=\gcd(C,V_q),\qquad
       L_q=\ln|\mathop{\mathrm{Res}}(C/J_q,V_q/J_q)|,
           \qquad C\longleftarrow \mathop{\mathrm{lcm}}(C,V_q).
~~~
Then throughout the procedure $\deg C<W$ and
~~~math
                         \sum_q L_q\le (m^2+s)E .                       \tag{5}
~~~

Here are the details of this use of [successive resultants (3)–(7)](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step). For any initial segment that fits at width $W$ the upper bound follows by telescoping the log shift determinants at that width. The first term is at most $m^2 E$ by the [finite Toeplitz power bound](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial), and each $V_q$ costs at most $\ln T_F(N)$ by restricting to a stride $q$, since $qW\le N$. Each resultant also satisfies
~~~math
                   L_q\ge\lfloor m/2\rfloor(g_q-2D/m)\ln Q
~~~
when $g_q\ge 2D/m$, with $g_q$ the increase in degree. This follows because $V_q\bmod q$ divides $F\bmod q$ and at most $2D/m$ degrees of $F$ need to be discarded to retain at least half the multiplicities of $F^m$ after division by $J_q$. For smaller $g_q$ the displayed inequality holds by integrality. Thus the final degree of any such segment is
~~~math
                 \le mD+2sD/m+O((m^2+s)E/(m\ln Q))=o(BM^2).
~~~
The starting degree $mD$ is already $o(W)$ and the next step adds at most $D=o(W)$. So the full group fits, proving (5).

## How many multiplicities can disappear at one group of primes?

Suppose $\mathcal B$ is a set of distinct positive integers, none divisible by any prime in the current group $\mathcal Q$. For each $a=(i,b)$ with $b\in\mathcal B$ set
~~~math
             x_a=\gamma_i^b,\qquad w_a=\nu(x_a),\qquad
             Z=\sum_a w_a^2,\qquad Z'=\sum_a\sum_{q\in\mathcal Q}\nu(x_a^q)^2 .
~~~
In the last sum $a$ ranges over all the pairs and $q$ over $\mathcal Q$. The $x_a^q$ are distinct even modulo torsion, since $bq$ determines $b$ and $q$.

Write $v_q(y)$ for the multiplicity of $y$ in $V_q$. Define
~~~math
      u_{a,q}=v_q(x_a),\qquad
      z_{a,q}=\max_{r\in\mathcal Q,\ r\ne q}v_r(x_a^q),
~~~
taking the empty maximum to be zero. We have
~~~math
                \sum_a\sum_{q\in\mathcal Q}(u_{a,q}^2+z_{a,q}^2)
                                =o(BM).                                \tag{6}
~~~
Indeed for each positive $u_{a,q}$ choose a root of $F$ of this multiplicity whose $q$-th power is $x_a$. For each positive $z_{a,q}$ choose a prime $r$ attaining it and a root of that multiplicity whose $r$-th power is $x_a^q$. Up to torsion these roots are labeled by $i$ and respectively
~~~math
                              b/q,\qquad bq/r .
~~~
If two chosen roots have a torsion quotient, their labels must have the same $i$ by hypothesis, and the rational numbers must coincide because $\gamma_i$ is nontorsion. They are in reduced form, and the primes of $\mathcal Q$ occurring in the numerator and denominator recover the type and all indices. Thus the chosen roots are pairwise distinct even modulo torsion. Equation (4) proves (6).

At the comparison with $V_q$, the multiplicity of $x_a$ in $C/J_q$ is at least $(mw_a-u_{a,q})_+$. The multiplicity of $x_a^q$ in $V_q/J_q$ is at least $(w_a-m\nu(x_a^q)-z_{a,q})_+$ since $C$ is the least common multiple of $F^m$ and earlier polynomials. Consequently
~~~math
         \frac{L_q}{\ln Q}\ge
                \sum_a (mw_a-u_{a,q})_+
                      (w_a-m\nu(x_a^q)-z_{a,q})_+ .                    \tag{7}
~~~

To justify the sum, group its nonzero terms by the pair of monic minimal polynomials $P_1,P_2$ of $x_a,x_a^q$. They divide the two coprime arguments of the resultant. The polynomial whose roots are the $q$-th powers of the conjugates of $x_a$ with repetitions is a power of $P_2$ and reduces to $P_1$ modulo $q$ by Frobenius. Thus $\overline{P_2}$ divides $\overline{P_1}$ and $q^{\deg P_2}$ divides their resultant. This also follows by reducing $\mathbb Z[T]/(P_1,P_2)$ modulo $q$. There are at most $\deg P_2$ terms for this pair, since the $x_a^q$ are distinct. Each term is at most the product of the actual multiplicities of $P_1$ and $P_2$ in the two arguments. Multiplicativity now gives (7), even when taking $q$-th powers lowers the degree.

For nonnegative $A,B_0,c,d$ one has $(A-c)_+(B_0-d)_+\ge AB_0-cB_0-dA$. Sum (7) over $q$ and use Cauchy–Schwarz with (6), obtaining
~~~math
       \frac{\sum_q L_q}{\ln Q}
          \ge msZ-m^2\sqrt{sZ\,Z'}-o\left(m\sqrt{sZ\,BM}\right).       \tag{8}
~~~
The error term is uniform in the collection $\mathcal B$.

## Choosing the groups

Put $J=\lceil\log_4 M\rceil$. For $0\le j<J$ take
~~~math
             m_j=\lfloor c M/2^j\rfloor,\qquad s_j=64m_j^2
~~~
for a sufficiently small fixed $c>0$. The least $m_j$ tends to infinity. Choose disjoint groups $\mathcal Q_j$ of $s_j$ primes in $[Q,4Q]$. This is possible because their total size is $O(c^2 M^2)$ and the [prime count on this interval](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) is $\gg Q/\ln Q\gg M^2$.

Let $`\mathcal B_0=\{1\}`$, $`\mathcal B_{j+1}=\{bq:b\in\mathcal B_j,\ q\in\mathcal Q_j\}`$ and $Z_j=\sum_i\sum_{b\in\mathcal B_j}\nu(\gamma_i^b)^2$. We prove
~~~math
                            Z_j\ge 4^j B\qquad (0\le j\le J).
~~~
This holds at zero. Assuming it at $j<J$, start the comparisons afresh with $C=F^{m_j}$ and the current group. Use (8) with $m=m_j$, $s=s_j$, $Z=Z_j$, $Z'=Z_{j+1}$. We have
~~~math
                 sZ\gg BM^2,\qquad mZ\gg BM .
~~~
The error term in (8) is therefore $o(msZ)$. By (3) and (5) its left hand side is at most $(m^2+s)E/\ln Q=o(msZ)$. Dividing by $msZ$ yields
~~~math
                 1-o(1)\le \frac{m}{\sqrt{s}}\sqrt{Z'/Z}
                                 =\frac18\sqrt{Z'/Z}.
~~~
In particular $Z'\ge4Z$ for all sufficiently large $R$, uniformly over the stages. This proves the induction. But $Z_J\ge MB$, whereas (4) applied to the distinct marks at level $J$ gives $Z_J=o(MB)$. This proves (1).

## From the determinant to every binary reading

Write $\lambda$ for the minimum log covolume per rank of any nonzero lattice of integer polynomials of degree below $N$ divisible by $P^t$, using infinity when the kernel is zero. We prove
~~~math
               \lambda\gg \left(\frac{\ln(2+R)}{1+R}\right)^{3/4},
                        \qquad R=N/(dt^2).                             \tag{9}
~~~
This gives (2) by the [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since $48 A_{N,t}\ge N\min(\lambda,\ln\sqrt2)$.

We may assume $\lambda$ is smaller than an absolute positive constant. At threshold $\lambda$ use the [minimum-slope padding argument](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#passing-to-arbitrary-sublattices), which needs just $P(0)\ne0$ here. At some width $2N\le w<3N$ the minimizing lattice has the $w-D$ shifts of a primitive $F$ of degree $D<N$ as its basis, with $P^t\mid F$, $F(0)\ne0$, and
~~~math
                    \ln T_F(w-D)\le (w-D)\lambda .
~~~
Each shift contributes at least $\ln M(F)$ by Jensen and orthogonalization. Thus $F$ is monic up to sign because $\lambda<\ln2$. The disjoint-block bound gives $D\ll N\lambda$ since $w\ge2D$, and the weighted parity lemma gives $N\lambda\gg dt^2$ by marking one conjugate per class. This proves (9) in any bounded range of $R$. For large $R$ we have $w-D\ge N$, hence (1) gives
~~~math
             N\lambda\gg D+\ln T_F(N)\gg dt^2 R^{1/4}(\ln R)^{3/4}.
~~~
This completes the proof. More generally the same reasoning works for simultaneous divisibility by several factors with different multiplicities, using any eligible list of marks on those factors.

## When all conjugates can be used

Let $d_0=\deg P$, $H=\ln M(P)$, and let $H_{d_0}$ be the least log measure of a nontorsion unit of degree at most $d_0$. Even if conjugates have torsion quotients, (2) and (9) hold with $d_0$ in place of $d$ and $R_0=N/(d_0t^2)$ in place of $R$ provided
~~~math
            \ln(H/H_{d_0})\le c_0\sqrt{R_0/\ln(2+R_0)}                  \tag{10}
~~~
for an absolute $c_0>0$. In particular this covers every minimizing polynomial at its degree and, up to a constant depending on the factor, every polynomial within a fixed factor of that minimum. For bounded $H$, [the degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) shows that a sufficient condition is $\ln\ln(3d_0)\le c_1\sqrt{R_0/\ln(2+R_0)}$ for sufficiently small $c_1$ depending on the bound for $H$.

First assume $P$ is not of the form $P_0(X^a)$ with $a>1$. Use $B=d_0t^2$ in (3). It suffices to work at large $R_0$, since for bounded $R_0$ the [parity estimate (1)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) already gives the assertion. We need a collection of $\gg Q/\ln Q$ primes such that for their product $L'$, **all conjugates stay distinct after raising to $L'$**. It is important that they stay distinct on taking products of the strides.

Start with an independent set of at least half the primes in $[Q,4Q]$ for the condition $q\mid r-1$ on distinct selected primes. Indeed orient such an edge from $r$ to $q$. Each prime has at most one smaller neighbor since $Q^2>4Q$. Greedy two-coloring in increasing order works. Let $L$ be the product of this initial set, so $\gcd(L,\varphi(L))=1$.

Fix a root $\alpha$ of $P$. In a splitting field containing all $L$-th roots of unity, the group fixing $\alpha^L$ acts on the roots $\alpha\zeta_L^j$ by affine maps $j\mapsto uj+v\bmod L$, where $\zeta_L$ is primitive. As in the [simultaneous removal argument](simultaneous-removal-of-roots-of-unity-at-prime-strides.md#counting-all-prime-degree-losses-at-once), a nontrivial translation in the image would give a translation of order $q$ for some $q\mid L$. All $q$ rotations of $\alpha$ would then be conjugate, forcing $P(X)=P_q(X^q)$ for the minimal polynomial $P_q$ of $\alpha^q$, by the degree formula. Consequently the affine image injects into the multiplier group, of order $\varphi(L)$.

The orbit size $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^L)]$ thus divides $\varphi(L)$, so $\gcd(e,L)=1$. The relative norm of $\alpha$ has $L$-th power $(\alpha^L)^e$. Bézout gives a unit $\beta\in\mathbb Q(\alpha^L)$ with $\beta^L=\alpha^L$. It generates this field, has degree $d_0/e$ and has the same absolute logarithmic height as $\alpha$, hence $\ln M(\beta)=H/e$. We conclude $e\le H/H_{d_0}$.

To reduce the orbit of label zero to a singleton, successively restrict to the stabilizer of zero in one more prime coordinate on which the orbit is nonconstant. At each step the subgroup index is at least two and the final subgroup contains the original stabilizer of zero. Thus at most $\log_2 e$ coordinates are used. Delete those primes from the initial set and let $L'$ be the product of the remaining primes. Any conjugate of $\alpha$ with the same $L'$-th power has the same $L$-th power and its label vanishes in every deleted coordinate. Its label is therefore zero. Transitivity gives the desired injectivity for all conjugates. By (10) enough primes remain, since $Q/\ln Q\asymp\sqrt{R_0/\ln R_0}$.

Choose the disjoint groups from this reduced set with the constant $c$ sufficiently small. Repeat (3)–(9) with all the conjugates marked. Equality of any two powered targets forces equality of the positive exponents by height. These exponents divide $L'$, so injectivity distinguishes the conjugates. In (6) equality of two chosen roots forces equal rational numbers $b/q$ or $bq/r$ by the same height argument. This recovers every prime label and $b$ by unique factorization. Raising to the common denominator equates powers with exponent $b$ or $bq$, again dividing $L'$. Hence all selected roots are distinct. The unrestricted version of (4) is essential here. This proves the full-degree bounds for $P$ without a pure composition.

In general write $P=P_0(X^a)$ with $a$ maximal. The log measure is unchanged and $H_{d_0/a}\ge H_{d_0}$. Writing a binary word as $\sum_{j<a} X^j U_j(X^a)$, reduction modulo $P^t$ is equivalent to the separate reductions of $U_j$ modulo $P_0^t$. If $N\le d_0t$ there are no relations. Otherwise the lengths lie between $N/(2a)$ and $2N/a$, giving new ratios between $R_0/2$ and $2R_0$. Decrease $c_0$ by an absolute factor so the preceding argument applies at these lengths. The logarithmic peak costs add. The minimum slope is at least the minimum over the summands. Indeed for a sublattice $L$ project to the first block by $\pi$. The ranks of the kernel on $L$ and the image add to the rank of $L$, and $\det L\ge\det(\ker(\pi|_L))\det(\pi L)$ since projection contracts the orthogonal quotient by that kernel. Iterate over the blocks. This gives the assertions for $P$.

## An additive gain for the count at a finite prime

Let $p$ have bit length $n$, and $x$ have order at least $n$. Let $Y_t$ count the binary remainders of width $n$ modulo $(T-x)^t$ over $\mathbb F_p$. Suppose at this pair the multiplicities of all nonzero binary differences agree with their multiplicities at $P$ over the integers. This holds simultaneously for all sufficiently slow multipliers outside [the exceptional set of the recovery theorem](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md). Set
~~~math
                b=\frac{\ln Y_t}{n},\qquad l=tH,\qquad H=\ln M(P).
~~~
For sufficiently small $b$ we have
~~~math
 \boxed{\displaystyle
       b\ge l\left(1-C\exp\left(-\frac{\pi^2}{2\mathrm e\, l}\right)\right)
                        +c\frac{dt^2}n b^{-1/3}\ln(1/b).}             \tag{11}
~~~
Here $d$ again counts classes modulo torsion. The **full degree** $d_0$ can be substituted when
~~~math
                     \ln(H/H_{d_0})\le c_2 b^{-2/3}                    \tag{12}
~~~
for a sufficiently small absolute $c_2$. These estimates also apply to the native count modulo $P^t$ at any width $n$ without reference to primes.

To prove this, let $S_j$ be the Shannon entropy of the binary sum of width $j$ in $\mathbb Z[T]/(P^t)$, measured in nats. We have $S_n\le nb$ since the two partitions agree. The increments decrease weakly. Indeed multiplication by $T$ is invertible, so $S_j-S_{j-1}$ equals the mutual information of the first bit with the sum, which cannot increase upon adding the next independent digit. Thus every increment is at least the limiting rate $\lim_{j\to\infty}S_j/j$. By the [Gaussian estimate (4)–(5) for one repeated factor](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor), using collision entropy as a lower bound for Shannon entropy, the rate is $\gg\min(1,l)$. Hence $l\ll b$ and we can use the lower bound
~~~math
                 L=l(1-C\exp(-\pi^2/(2\mathrm e\, l)))\le b
~~~
for each increment.

Take $d'=d$ or, assuming (12), $d'=d_0$. Set
~~~math
             j=\left\lfloor c_3d't^2 b^{-4/3}\ln(1/b)\right\rfloor
~~~
for a sufficiently small absolute $c_3>0$. The ratio $j/(d't^2)$ tends to infinity as $b$ tends to zero. In the full-degree case (10) holds at this width by taking $c_2$ small after $c_3$. By (2), $S_j\ge A_{j,t}\ge 4jb$, since the lower bound per site is at least an absolute constant times $c_3^{-3/4}b$. If $j>n$, partitioning into blocks of at most $n$ positions would give $S_j\le\lceil j/n\rceil nb\le2jb$. Therefore $j\le n$. Adding the entropy increments after $j$ gives $nb\ge S_j+(n-j)L\ge nL+3jb$, proving (11).

For example, each depth with $b\le\eta$ for small $\eta$ obeys
~~~math
                  t\ll\sqrt{\frac n{d'}}\,
                         \frac{\eta^{2/3}}{\sqrt{\ln(1/\eta)}},
~~~
using the full degree when (12) holds at $\eta$. This controls how long the support can stay below an exponential threshold. It still allows arbitrarily many such depths when the width is large compared with the degree and $H$ is small.
