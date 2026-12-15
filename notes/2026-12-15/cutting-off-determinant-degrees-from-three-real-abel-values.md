# Cutting off determinant degrees from three real Abel values

There is a one-sided asymptotic test directly in polynomial degree. The series converges at every evaluation point. A proof of the test with a specified onset gives a last degree by a finite algorithm. A lower bound starting at scale ten, or an upper bound starting at scale five, would use only the existing degree-55 census. The uniform asymptotic estimate for the unrestricted series remains open.

For each admissible polynomial $P$ of degree $d$ write $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $\Delta_k$ is the Gram determinant of the coefficient vectors of the first $k$ shifts of $P$. The list consists of the monic irreducible reciprocal noncyclotomic integer polynomials of even degree at least eight, coefficient magnitudes at most $2^{d+1}$, and no torsion quotient between distinct roots. Let $B_N$ be the maximum of one and the integers $\lceil 1/(R(P)-1)\rceil$ over this finite list through degree $N$. Start with $B_0=1$. Mark degree $d$ when $\lfloor\log_2 B_d\rfloor$ increases. Count that degree once regardless of the size of the increase. Use ordinary real coefficients in

~~~math
 S(r)=\sum_{d\ {\rm marked}} r^d,\qquad
 r_m=(2/5)^{1/2^m},\qquad
 C_m=S(r_m)-2S(r_m^2)+S(r_m^4).
~~~

Here $r_m^2=r_{m-1}$ and $r_m^4=r_{m-2}$. Thus $C_m$ uses ordinary second differences of three consecutive samples on the positive real axis. The established bounds and initial values are

~~~math
    B_N\le1+16(1+\log_2N)^3,\qquad
    B_{55}=3,\qquad S(r)=r^8+\sum_{d>55\ {\rm marked}}r^d .
~~~

Boundedness of $B_N$ is equivalent to a positive uniform determinant margin and hence to a positive Mahler gap. [Finite list and gap equivalence](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Record bound](../2026-12-14/a-degree-cutoff-from-one-value-of-the-record-series.md) · [Degree-55 census](../2026-12-14/a-degree-cutoff-from-a-generating-function-modulo-two.md#the-known-prefix-and-an-infinite-class-where-the-identity-holds)

**Theorem.** Unconditionally, $\sum_{m=1}^U |C_m|=O(\log(U+2))$. If the records terminate, $C_m\to0$. If the records continue indefinitely, then

~~~math
        \liminf_{m\to\infty}C_m\le-1/25,\qquad \limsup_{m\to\infty} C_m\ge 66/625.
~~~

Consequently even the existence of the ordinary real limit of $C_m$ would give a gap. The lower estimate gives the simplest effective rule. If one proves $C_m\ge-1/32$ for all $m\ge M$ with $M\ge4$, then

~~~math
                     \text{every marked degree satisfies }d<2^{M-4}.
~~~

Compute the record maximum through that cutoff to obtain a margin. If the lower bound starts at scale ten, the known prefix already gives $R(P)\ge4/3$ in every admissible degree. The upper estimate $C_m\le1/32$ for every $m\ge M$ also suffices for any specified onset. For that direction scale five already gives the same margin.

## Detecting a new degree

A single marked degree contributes $f(t)=t-2t^2+t^4=t(1-t)(1-t-t^2)$ with $t=r_m^d$. For $2^m\le d<2^{m+1}$ this puts $4/25<t\le2/5$. On that interval $f''(t)=12t^2-4<0$, so the contribution is at least $\min(f(4/25),f(2/5))=66/625$. Every later degree contributes nonnegatively at that scale. At an earlier degree $a$, $f(r_m^a)\ge-(1-r_m^a)\ge-\log(5/2)a/2^m$. In particular the total negative contribution is controlled by the sum of the earlier marked degrees.

Let $W_m$ be the sum of the marked degrees strictly below $2^m$, and let $K(X)$ be the number of marks through $X$. Geometric summation gives

~~~math
       \sum_{m=1}^U W_m/2^m\le 2K(2^U)
                       \le 2\log_2\big(1+16(1+U)^3\big).
~~~

Indeed each mark $a$ contributes $\sum_{m:2^m>a}a/2^m<2$. This proves that $W_m/2^m$ tends to zero along a subsequence. If the marks are infinite, take the first mark $d\ge2^m$ after each such prefix. At $k=\lfloor\log_2 d\rfloor\ge m$, the earlier marked degrees have exactly the same sum $W_m$. We obtain $C_k\ge66/625-\log(5/2)W_m/2^m$. This proves the claimed lower bound on the upper limit. If the records terminate, $S$ is a polynomial, so $C_m\to0$ by continuity at one.

For the absolute-sum bound put $A_m=S(r_m)-S(r_{m-1})\ge0$. Telescoping gives $\sum_{m=1}^U|C_m|\le2S(r_U)$. The contribution to $S(r_U)$ from degrees below $2^U$ is at most $K(2^U)$. The contribution from the interval starting at $2^{U+h}$ and ending before $2^{U+h+1}$ is at most $(2/5)^{2^h}K(2^{U+h+1})$. Summing gives $S(r_U)=O(\log(U+2))$. In particular only $O(\log(U+2))$ of the first $U$ scales can violate $C_m\le1/32$. A finite limit of $C_m$ must be zero.

## A late last record forces negative curvature

Suppose first that the marks are infinite, listed as $d_1<d_2<\cdots$. Infinitely often the next mark $D$ after a mark $d$ satisfies $D>d^{11/10}$. Otherwise iteration would give $\log_2\log_2 d_i\le i\log_2(11/10)+O(1)$. The established census gives $i\le3\log_2\log_2 d_i+O(1)$, which contradicts $(11/10)^3<2$.

At each such $d$ choose $k=\lfloor\log_2 d\rfloor+4$. Its argument $t=r_k^d$ lies between $(2/5)^{1/8}$ and $(2/5)^{1/16}$, inside $[8/9,19/20]$ by integer powers. The polynomial $f$ is convex there and

~~~math
              f(8/9)=-440/6561,\qquad f(19/20)=-6479/160000 .
~~~

Both values are below $-1/25$. All earlier marks have even larger arguments and contribute nonpositively by the factored formula for $f$. The later marks contribute at most $4r_k^D/(1-r_k)$ in absolute value, even if every degree from $D$ onward is counted. Since $8d<2^k\le16d$, this is $O(d)\exp(-\log(5/2)D/(16d))=o(1)$. This proves the negative upper bound on the lower limit.

Now suppose $C_m\ge-1/32$ for every $m\ge M$. The negative oscillation just proved forces the marks to terminate. If $d$ is the last mark, the same choice of $k$ has **no contribution from later marks**. Thus $C_k<-1/25$ and $k<M$, proving $d<2^{M-4}$. If $D$ is the resulting last degree to inspect, compute $h=\lfloor\log_2 B_D\rfloor$. The ratios in every degree satisfy $R(P)\ge1+1/(2^{h+1}-1)$ since the record level cannot increase. If the cutoff gives an empty list use $B_0=1$.

For $M=10$ the general bound leaves only the degrees 56 through 63 beyond the known prefix. A last mark in this interval would have $r_{10}^d\in[8/9,20/21]$, using $(2/5)^7<(20/21)^{128}$. Convexity and $f(20/21)=-7580/194481<-1/32$ give $C_{10}<-1/32$ with all predecessors contributing nonpositively. This excludes these remaining degrees as well, so the verified value $B_{55}=3$ implies $R(P)\ge4/3$.

## A finite algorithm using an upper bound

Given the upper bound $C_m\le1/32$ at every $m\ge M$, inspect degrees through $2^m-1$ for successive $m\ge M$ until $16W_m\le 2^m$. At that scale stop. A first subsequent mark would contribute at least $66/625$ at its own dyadic scale. Its predecessors would cost at most $\log(5/2)/16<1/16$, and $66/625-1/16>1/32$. This contradicts the assumed estimate. Thus $D=2^m-1$ bounds every marked degree.

The search has an a priori bound. Take the first integer $U\ge M$ for which

~~~math
                       2^{U-M+1}>\big(1+16(1+U)^3\big)^{32}.
~~~

This integer exists. If every scale from $M$ to $U$ failed the stopping test, their normalized masses would sum to more than $(U-M+1)/16$, contradicting the bound above. Once the search stops, put $h=\lfloor\log_2 B_D\rfloor$. At every degree $B_N\le2^{h+1}-1$, so each polynomial satisfies $R(P)\ge1+1/(2^{h+1}-1)$.

For the particular onset five, one can use the known prefix directly. The global minimum of $f$ on $[0,1]$ exceeds $-37/500$. On $[0,4/7]$ the factored formula gives $f\ge0$. On $[4/7,3/4]$ its derivative is at most $1-7t/4\le0$, with $f(3/4)>-37/500$. On $[3/4,1]$ we have $f''\ge2$. Its value and derivative at $5/6$ give the quadratic lower bound

~~~math
     f(t)\ge -95/1296-(t-5/6)/54+(t-5/6)^2
            \ge -95/1296-1/11664>-37/500.
~~~

If a second mark ever occurs, its degree exceeds 55, so its scale is at least five. The only earlier mark is degree eight. All later marks contribute nonnegatively. At that scale we get $C_m>66/625-37/500=79/2500>1/32$. Thus a proved bound from scale five would force $S(r)=r^8$ in all degrees. The known value $B_{55}=3$ then gives $R(P)\ge4/3$.

At any fixed scale the curvature itself has rigorous finite approximations. Truncating at degree $D$ makes an absolute error of at most $4r_m^{D+1}/(1-r_m)$, by the geometric series. The truncated sum and this error bound are real algebraic numbers. The outstanding estimate controls all late scales. The unconditional average allows isolated excursions of either sign. In the infinite Pisot-shift family whose record series is already known to be $r^8$, the same curvature is nonpositive for $m\ge5$ by the sign of $f(r_m^8)$. [Complete record series for those shifts](../2026-12-14/a-degree-cutoff-from-a-generating-function-modulo-two.md#the-known-prefix-and-an-infinite-class-where-the-identity-holds)
