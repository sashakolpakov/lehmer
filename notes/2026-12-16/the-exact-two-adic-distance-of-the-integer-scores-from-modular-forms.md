# The exact two-adic distance of the integer scores from modular forms

For the minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[n]}$ raise each root to the $n$th power, retaining multiplicities. Write $\|P\|_1$ for the sum of absolute coefficients and put

~~~math
 G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1,\qquad S(q)=\sum_{n\ge1}G_nq^n .
~~~

Allow a meromorphic modular form $F$ of any integral weight on any finite-index subgroup of $\mathrm{SL}_2(\mathbb Z)$, meromorphic also at the cusps. Take its ordinary Laurent expansion in $q=e^{2\pi iz}$ with coefficients in a number field equipped with a place above two. Normalize the absolute value by $|2|_2=1/2$. For the coefficient norm $\|A\|_2=\sup_{n\in\mathbb Z}|[q^n]A|_2$, allowing infinity,

~~~math
                       \inf_F\|S-F\|_2=\frac14 .                         \tag{1}
~~~

The zero form attains the infimum. For rational expansions the sharp failure is already modulo eight. The obstruction is the following first nonzero binary digit of the unrestricted scores:

~~~math
                 \frac{S(q)}4\equiv q+q^2+q^4+q^5\pmod 2.               \tag{2}
~~~

There is a different answer if an arbitrary finite prefix may be discarded. If the degree-ten benchmark is optimal, then

~~~math
           \inf_F\limsup_{n\to\infty}|G_n-[q^n]F|_2=2^{-10}.            \tag{3}
~~~

If a smaller unit exists, the latter infimum is at most $2^{-12}$. Thus (1) is unconditional, while (3) distinguishes the two outcomes. Establishing which tail occurs still requires information about the arithmetic minimum.

## Why the first digit has finite support

Every admissible degree is at least two, so $4\mid G_n$. Put $\phi=(1+\sqrt5)/2$ and let $\rho$ be the real root of $T^3-T-1$. Every quadratic nontorsion unit has measure at least $\phi$. For norm $-1$ the absolute trace is at least one, and for norm $+1$ it is at least three. Nonreal quadratic units are torsion. A quadratic score is therefore at least $4\phi^n$, whereas the cubic competitor has score at most $64\rho^n$, by multiplying the coefficient norms of its linear factors. Since $\rho<\phi$, no quadratic wins at large widths. Also $G_1=12$ since a nontorsion unit polynomial has coefficient norm at least three, and the golden quadratic realizes equality. These two observations already give the nonconstant polynomial reduction needed for (1).

Here are the details for the explicit polynomial in (2). The least quadratic score is $4(2+\ell_n)$, where $\ell_n=\phi^n+(-1/\phi)^n$. For a root of maximum modulus $r$, the absolute trace after powering is $r^n\pm r^{-n}$. Both expressions increase for $r>1$. For norm $-1$ the golden quadratic realizes the least $r$. For norm $+1$ one has $r\ge\phi^2$, so the trace cannot improve the minimum. In widths one through five the unrestricted scores are respectively $12,20,24,36,52$. The first three follow from the lower bound $3\cdot2^d$ at every degree $d\ge3$.

For widths four and five a strict rival must have degree three or four and $M(P)<3/2$, by $2^d M(P)^n\le G_n$ for a winner. Write $P=\sum_{j=0}^d c_j T^{d-j}$ with $c_0=1$ and $c_d=\pm1$. The finite check uses $|c_j|\le\lfloor 3\binom dj/2\rfloor$. At either width the only cubics beating the quadratic score anywhere in this range are, up to $T\mapsto -T$ and restoring monicity,

~~~math
 T^3-2T^2+2T-1,\quad T^3-T^2-T+1,\quad
 T^3-T^2+T-1,\quad T^3-1 .
~~~

The quartics are $T^4-T^2+1$, $T^4-1$, $T^4+1$, and $T^4+T^2+1$. All eight polynomials have only roots of unity. To reproduce the enumeration, for each allowed coefficient tuple compute its power sums $s_i$ for $1\le i\le5d$ by Newton's recurrence

~~~math
s_i=-\sum_{j=1}^{\min(d,i-1)}c_js_{i-j}
       -\begin{cases} i c_i&i\le d,\\0&i>d.\end{cases}
~~~

At each $n=4,5$ start with $b_0=1$ and compute $b_j=-j^{-1}\sum_{i=1}^j b_{j-i}s_{ni}$ through $d$. Retain $2^d\sum_j|b_j|<4(2+\ell_n)$. These recurrences give four cubic tuples and zero quartic tuples at width four, and eight cubic and four quartic tuples at width five.

For $6\le n\le15$ the plastic cubic scores in increasing order are $72,80,136,168,200,200,296,424,528,616$, each strictly below the golden quadratic. They follow from the same recurrence. For $n\ge16$, $64\rho^n<4\phi^n$ follows from $\rho<4/3$, $\phi>8/5$, and $16(5/6)^{16}<1$. Hence eight divides every $G_n$ after width five, proving (2).

## Reduction of a meromorphic modular form

Let $F$ have weight $k$, with all its Laurent coefficients integral at the chosen place and residue field $\kappa$. Put $U=F^{12}/\Delta^k$. This weight-zero function lies in the function field of a compact modular curve with a finite map to the $j$-line, so it is algebraic over $\mathbb C(j)$. Its Laurent series is integral at the place even for $k<0$, because $\Delta/q$ is a unit with integral inverse. The polynomial relation on $U,j$ descends to the coefficient field by linear algebra on a finite set of monomials. Indeed the equations on their Laurent coefficients have rows over that field and the row span has a finite basis. Rescale a nonzero relation so that its minimum coefficient valuation is zero. Reduction gives a nonzero polynomial relation over $\kappa$. It must involve $\bar U$ because $\bar j=q^{-1}+O(1)$ is nonconstant. Finally $j\Delta=E_4^3$ and $E_4\equiv1\bmod2$, so $\bar U=\bar F^{12}\bar j^k$. It follows that $\bar F$ is algebraic over $\kappa(\bar j)$. Interior poles and poles at other cusps are allowed throughout. A finite-order character can be removed by restricting to its kernel. The argument also covers ordinary Laurent components of finite-image vector representations on their kernels. [Milne, Proposition 1.16](https://www.jmilne.org/math/CourseNotes/MF.pdf#page=20) · [Modular relation for the score problem](why-the-integer-score-series-has-no-meromorphic-modular-model.md#an-integral-relation-with-the-modular-invariant)

Every nonconstant member of $\kappa(q)$ is transcendental over $\kappa(\bar j)$. Indeed $\bar j=1/\bar\Delta$ is transcendental over $\mathbb F_2(q)$, hence also over its finite extension $\kappa(q)$. To verify transcendence, $\bar\Delta$ is supported on the odd squares. For every $e\ge3$, the subsequence of its coefficients at $2^e n+1$ starts with one, and its next one occurs at $n=2^{e-2}-1$. This follows from the four odd square roots of one modulo $2^e$. The resulting infinitely many distinct subsequences contradict Christol's finite-kernel criterion for algebraicity. A nonconstant rational function of $q$ algebraic over $\kappa(\bar j)$ would make $q$ algebraic there too, forcing $\bar j$ algebraic over $\kappa(q)$ by transcendence degree. [Nicolas and Serre, discriminant modulo two](https://arxiv.org/abs/1204.1036) · [Christol, Kamae, Mendès France and Rauzy](https://www.numdam.org/item/BSMF_1980__108__401_0/)

If $\|F-S\|_2<1/4$, all coefficients of $F/4$ are integral at the place and reduce to (2). This contradicts the preceding two facts. The zero form has distance exactly $1/4$, proving (1), also when the coefficient field ramifies above two.

## The distance after a finite prefix

At the benchmark the unrestricted scores eventually satisfy $G_n\equiv 2^{10}\mathbf1_{31\nmid n}\pmod{2^{11}}$. After a strict drop the scores are eventually divisible by $2^{12}$. These arithmetic facts already prove the two upper bounds by taking the zero form. [Actual ordinary score residues in both cases](the-first-nonperiodic-binary-digit-of-the-unthresholded-score-series.md)

Suppose that the benchmark is optimal and that $F$ has tail distance strictly below $2^{-10}$. Write $F_*(z)=F(z)-F(2z)$. This is meromorphic of the same weight on a common finite-index subgroup, and has constant coefficient zero. Indeed the subgroup and its conjugate under dilation by two are commensurable with the modular group. All sufficiently late coefficients of $F_*$ have valuation at least ten, with $v(2)=1$. If any coefficient had valuation below ten, choose one of least valuation and divide $F_*$ by it. The reduction would be a nonconstant finite Laurent polynomial, since the constant is zero and eventually all coefficients reduce to zero. This contradicts modular algebraicity proved above.

Consequently $F_*/2^{10}$ is integral at the place. Its reduction differs by a finite Laurent polynomial from $R(q)-R(q^2)$, where

~~~math
 R(q)=\sum_{31\nmid n,\ n\ge1}q^n
     =\frac{q}{1-q}-\frac{q^{31}}{1-q^{31}}\quad\text{in }\kappa(q).
~~~

At a primitive $31$st root of unity in $\bar\kappa$, $R$ has a simple pole and $R(q^2)=R(q)^2$ has a double pole. A Laurent polynomial cannot cancel that double pole. The resulting reduction is therefore a nonconstant rational function of $q$, again contradicting modular algebraicity. This proves (3).
