# Which dyadic score series admit modular approximation with a bounded power of two in the level?

Let $q=e^{2\pi iz}$ and $E(z)=\sum_{n\ge1,\ n\text{ odd}}\sigma_1(n)q^n$, where $\sigma_1$ sums the positive divisors. Given complex coefficients $a_j=O(2^j)$, set

~~~math
 A(z)=\sum_{j\ge0}a_j E(2^jz),\qquad
 \|A\|_*=\sup_{x\in\mathbb R,\ y>0}y^2|A(x+iy)|.
~~~

The coefficient of $q^{2^j}$ is $a_j$. Each summand $E(2^jz)$ is a weight-two form of level $2^{j+2}$ with norm $4^{-j}/64$. Thus dyadic truncations converge in this norm. We ask what happens when only the odd part of the level can grow. For holomorphic weight-two forms of trivial character on $\Gamma_0(N)$ put

~~~math
 \delta_v(A)=\inf_{v_2(N)=v}\ \inf_{f\in M_2(\Gamma_0(N))}\|A-f\|_* .
~~~

**Theorem.** For $v\ge1$, $\delta_v(A)=0$ exactly when there are constants $b,c$ such that $a_j=b2^j+c$ for every $j\ge v-1$. For $v=0$ the condition is $a_j=b(2^{j+1}-1)$ for every $j\ge0$. For each $r\ge\max(1,v)$,

~~~math
 \delta_v(A)\ \ge\ \frac{|2a_{r-1}-3a_r+a_{r+1}|}{320\,4^r}. \tag{1}
~~~

For the actual dyadic log scores, an error tending to zero therefore requires $v_2(N)\to\infty$. This also holds after subtracting any affine function of $2^j$ from their coefficients, whether the benchmark persists or has a first drop.

## Cusp constants shared by every candidate

Put $C_r(A)=-24\cdot4^r\lim_{y\downarrow0}y^2 A(2^{-r}+iy)$ for $r\ge0$. The transformation of the odd divisor sum gives, for $r\ge1$,

~~~math
 C_r(A)=\frac38\left(4a_{r-1}-\sum_{k\ge0}4^{-k}a_{r+k}\right),\qquad
 4C_r(A)-C_{r+1}(A)=3(2a_{r-1}-a_r). \tag{2}
~~~

At $r=0$, periodicity gives $C_0(A)=-(3/8)\sum_{k\ge0}4^{-k}a_k$. Absolute convergence in the norm justifies termwise radial limits. [Cusp calculation for each dilated divisor sum](../2026-12-16/the-dyadic-cusp-recurrence-excludes-exact-modularity-of-the-log-scores.md#the-score-measured-by-the-cusps)

Write $N=2^vD$, $D$ odd. For every form $f$ at this level its values $C_r(f)$ coincide for all $r\ge v$. Indeed let $\gamma_r=\left(\begin{smallmatrix}1&0\\2^r&1\end{smallmatrix}\right)$ and $T=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$. For $r,s\ge v$ choose $k$ with $k2^{r+s}\equiv2^s-2^r\pmod D$. The lower-left entry of $\gamma_sT^k\gamma_r^{-1}$ is $2^s-2^r-k2^{r+s}$, a multiple of $N$. The constant terms of $f|_2\gamma_r$ and $f|_2\gamma_s$ therefore agree, since translation preserves the constant term. Weight-two transformation at $2^{-r}+iy$ gives $C_r(f)$ as 24 times this constant term. [Modular forms and cusp expansions, Milne](https://www.jmilne.org/math/CourseNotes/MF.pdf)

If $\|A-f\|_*\le\eta$, the common value $K=C_r(f)$ satisfies $|C_r(A)-K|\le24\cdot4^r\eta$ for $r\ge v$. Subtract (2) at $r+1$ from (2) at $r$. The resulting combination $4C_r-5C_{r+1}+C_{r+2}$ kills $K$ and gives (1). For distance zero, $2a_{r-1}-a_r$ must be constant for $r\ge\max(1,v)$. Solving this recurrence gives the asserted affine tail. At odd levels we additionally have $C_0(A)=C_1(A)$ by taking errors tending to zero. For $a_j=b2^j+c$ those constants are $-3b/4-c/2$ and $c$, respectively. Thus $b=-2c$.

## Constructing the approximants

Write $E_2(z)=1-24\sum_{n\ge1}\sigma_1(n)q^n$. Comparing coefficients gives

~~~math
 L(z)=\sum_{k\ge0}2^k E(2^kz)=\frac{E_2(2z)-E_2(z)}{24},\qquad
 B(z)=\sum_{k\ge0}E(2^kz)=\frac{2E_2(2z)-E_2(z)-1}{24}.
~~~

For odd $s>1$, both $L(z)-sL(sz)$ and $B(z)-B(sz)$ are holomorphic modular of weight two at level $2s$. For the first, group terms into differences $E_2(z)-sE_2(sz)$ and their dilations. For the second use modularity of $2E_2(2z)-E_2(z)$. Their errors relative to $L$ and $B$ are $\|L\|_*/s$ and $\|B\|_*/s^2$ by scaling. When $v\ge1$, the prefix through $j=v-2$ has level dividing $2^v$. An affine tail is a linear combination of $L(2^{v-1}z)$ and $B(2^{v-1}z)$. The dilated approximants converge along every sequence of levels $2^v s$ with odd $s\to\infty$. [Weight-two Eisenstein differences, Zagier](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf)

For $v=0$, the allowed series are multiples of $S(z)=(1-E_2(z))/24$, since $\sigma_1(2^j u)=(2^{j+1}-1)\sigma_1(u)$ for odd $u$. At every odd composite level $N$, let $r=N/\ell$ for its least prime divisor $\ell$, so $r\ge\sqrt{N}$ and $N\ge3r$. Use the form

~~~math
 S(z)-\frac{r(N-1)}{N-r}S(rz)+\frac{N(r-1)}{N-r}S(Nz).
~~~

The three coefficients sum to zero, and their sum after division by their respective dilations $1,r,N$ also vanishes. Thus constants and the weight-two anomalous term cancel, equivalently by expressing the combination in terms of the classical modular differences $E_2(z)-rE_2(rz)$ and $E_2(rz)-(N/r)E_2(Nz)$. The norm of the error is $O(\|S\|_*/r)=O(N^{-1/2})$. This proves sufficiency for the union of odd levels.

Along odd prime levels $p$, the distance of $bS$ is instead exactly $|b|/24$. Finite distance requires constant term zero at infinity. A holomorphic form of weight two on $\Gamma_0(p)$ then also has zero constant term at the only other cusp, zero, by the residue theorem applied to its differential. Now $y^2 S(iy)\to1/24$ at zero. This already equals $\|S\|_*$, since $S=\sum_j(2^{j+1}-1)E(2^jz)$ and all these positive terms reach their limiting norms on that ray. The zero form gives the matching upper bound. [Weight two, cusps and the residue theorem](https://wstein.org/books/modform/modform/dimension_formulas.html)

## Application to the true scores

For minimal polynomials $P$ of nontorsion algebraic units put $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, where $P^{[m]}$ raises every root to its $m$th power with multiplicities and the norm sums the absolute coefficients. Set $g_j=\ln G_{64\cdot2^j}$. Suppose $g_j=b2^j+c$ on a tail. Then $2g_j-g_{j+1}=c$. Root squaring bounds every winning degree by $c/\ln2$ there. The measures of the winners are bounded by testing a fixed competitor, so some polynomial wins on an unbounded subsequence. The score bounds $m\ln M(P)+d\ln2\le\ln(2^d\|P^{[m]}\|_1)\le m\ln M(P)+2d\ln2$ yield $\ln M(P)=b/64$ for that polynomial. Its measure exceeds one by Kronecker's theorem and is an algebraic unit, being up to sign a product of its roots outside the unit circle. Yet at every tail index

~~~math
 M(P)^{64\cdot2^j}=\exp(g_{j+1}-g_j)=G_{64\cdot2^{j+1}}/G_{64\cdot2^j}\in\mathbb Q.
~~~

A rational algebraic unit has absolute value one. Thus some numerator of (1) is nonzero beyond every index, and subtracting any affine sequence leaves these numerators unchanged. Each fixed $v$ gives a positive lower bound independent of the odd part of $N$. Taking the minimum of these bounds over any finite range of $v$ proves the assertion for bounded powers of two in the level. The rate at growing dyadic levels needed to settle the first drop remains open. [Score bounds and root squaring](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Approximation rate sufficient to exclude a drop](the-diagonal-cusp-limit-of-the-score-series-at-every-modular-level.md)
