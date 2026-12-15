# A finite stopping rule from the first failing degree

Fix an integer $n\ge1$ and the rational target $s_n=1+n^{-3}$. We can encode the first failure of this target in one rational number $a_n$. The number is either zero or an inverse power of two. At $n=10$, a positive value would have a reduced denominator with more than 150 billion binary digits. A proved ordinary linear recurrence for the $a_n$, with polynomial coefficients and a specified starting index, would give an explicit positive Mahler gap by locating the integer roots of one polynomial. The recurrence and a denominator upper bound for any sufficiently small target both remain open.

## A tail estimate directly on the determinant series

For the original list in exact degree $d$ (reciprocal irreducibles with the coefficient bound and no torsion quotient between distinct roots), let $c_d=\sum_P R_{d^2}(P)^{-d^2}$ and $G(r)=1+\sum_d c_dr^d$. The proved bound $c_d\le2\exp(-2d^2/\log^3(3d))$ for $\log d\ge32$ makes $G$ entire. It gives a computable upper bound at every prescribed finite positive $r$, since the tail is eventually bounded by $2e^{-d^{3/2}}r^d$ with an effective onset. [Full degree lists and coefficient estimate (4)](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md)

Write $L_j=\log G(\exp(2^j))$. A sufficient asymptotic estimate, **on dyadic arguments alone**, is that for specified $B\ge0$ and $J\ge1$,

~~~math
             L_{j+1}-4L_j\le B\,4^{j+1}/(j+1)^2
             \qquad (j\ge J).                                             \tag{1}
~~~

In fact any explicitly summable upper bound for the normalized differences works. To get a finite cutoff from (1), choose a rational $C>4^{-J}L_J+B/J$. Dividing by $4^{j+1}$ and summing gives $L_j\le C4^j$ for every $j\ge J$. For each integer $d\ge 2^{J+1}C$ there is a $j\ge J$ with $d/(4C)<2^j\le d/(2C)$. Positivity yields $c_d\le\exp(C4^j-d2^j)\le\exp(-3d^2/(16C))$. Keeping the term of a single polynomial gives

~~~math
        R_{d^2}(P)\ge \exp(3/(16C))
        \qquad\text{whenever }d\ge 2^{J+1}C .                            \tag{2}
~~~

Every degree below this explicit threshold has a finite list. The factor four in (1) comes from the square $d^2$ in the determinant weights. An inequality $G(r^2)\le H(r)G(r)^4$ with an explicit fixed polynomial $H$ of nonnegative coefficients for $r\ge1$ would imply (1), since $\log H(\exp(2^j))=O(2^j)$ with computable constants. No such estimate has been established for these coefficients. For example the model coefficients $\exp(-d^2/\log^2(3d))$ obey the same known upper bound in large degrees, yet their $d^2$-th roots tend to one. Thus that coefficient bound alone cannot give (1).

## Two generating variables

For a monic integer polynomial $P$, let $\Delta_k(P)$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$ in the ordinary Euclidean inner product, with $\Delta_0=1$. Write $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$. At ordinary degree cutoff $D\ge1$, use all monic irreducible noncyclotomic integer polynomials of degrees $d\le D$ with constant term $\pm1$ and coefficient magnitudes at most $2^{d+1}$. Put $b_{D,n}=1$ if some member of this finite list satisfies $R_{D^2}(P)<s_n$, and zero otherwise. Each bit is an exact finite rational comparison. The lists here include nonreciprocal unit polynomials.

The shift norm $R_k(P)^{1/2}$ is the minimum coefficient norm of $PQ$ for a monic real polynomial $Q$ of degree $k-1$. Multiplying a competitor by $X$ shows that the ratios decrease in $k$. Jensen's inequality and Parseval give $R_k(P)\ge M(P)^2$, where $M(P)$ is the product of the moduli of the roots outside the unit circle. For each fixed irreducible $P$ these ratios tend to $M(P)^2$. Indeed the complementary-minor estimate for squarefree monic integer polynomials gives $\log\Delta_k(P)\le 2(k+d-1)\log M(P)+d\log(k+d)$. Monotonicity gives $R_k(P)^k\le\Delta_k(P)$. [Determinant proof](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Let $D_n$ be the first $D$ with $b_{D,n}=1$, taking $D_n=\infty$ if there is none. The lists are nested and their common test index increases, so every bit after the first one equals one. Consequently the **degree** series and its value at one half are exactly

~~~math
 F_n(z)=\sum_{D\ge1} b_{D,n} z^D
 =\begin{cases}0&D_n=\infty,\\ z^{D_n}/(1-z)&D_n<\infty,\end{cases}
 \qquad a_n=\tfrac12 F_n(1/2).
~~~

Thus $a_n=0$ or $a_n=2^{-D_n}$. The finite prefix through $D$ computes $a_n$ with absolute error at most $2^{-D-1}$. In particular these rational numbers are uniformly approximable even when their reduced denominators are unknown.

Write $`M_*`$ for the infimum of the Mahler measures of nontorsion algebraic units. Then $a_n=0$ exactly when $`M_*^2\ge s_n`$. One direction is the Gram lower bound. For the other, a unit with minimal polynomial $P$ and $M(P)^2<s_n$ enters the list, since its coefficients are bounded by $\binom dj M(P)\le2^d\sqrt2$. Its Gram ratios eventually fall below $s_n$. In particular $a_n$ decreases weakly with $n$. Qualitative rationality of each $F_n$ gives no upper bound on the degree of its possible numerator.

## How small a positive value must be

Voutier proved that every nontorsion algebraic number of degree $d\ge2$ satisfies both bounds

~~~math
 2\log M(P)>\frac{4}{(\log(3d))^3},
 \qquad 2\log M(P)>\frac12
       \left(\frac{\log\log d}{\log d}\right)^3 .
~~~

There are no nontorsion units of degree one. If $n\ge2$ and $d\le 2^n$, then $\log(3d)<3n/2$. The first bound exceeds $32/(27n^3)>\log s_n$. Thus all the bits through $D=2^n$ vanish, giving $0\le a_n\le 2^{-(2^n+1)}$. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

The second bound gives $D_n>n^{n/2}$ for every $n\ge8$ if a failure occurs. For $32\le d\le n^{n/2}$ put $T=(n/2)\log n$. Then $e<\log d\le T$, and $\log T\ge\log n$ since $\log n\ge2$. The decreasing function $\log t/t$ at $t=\log d$ is at least $\log T/T\ge2/n$. Thus $2\log M(P)>4/n^3$. For $2\le d<32$, the first bound gives $2\log M(P)>4/125>1/n^3$.

For a concrete target, **$`M(P)^2>1001/1000`$ for every nontorsion unit of degree at most $D_0=150{,}000{,}000{,}000$.** For $2\le d<32$ use $\log(3d)<5$ in the first bound. For $32\le d\le D_0$ the number $t=\log d$ lies between $e$ and $103/4$. Since $\log t/t$ decreases there and $\log(103/4)>649/200$, the second bound exceeds $(649/5150)^3/2>1/1000>\log(1001/1000)$. These strict comparisons also prove a uniform margin throughout this finite degree range without enumerating its polynomials.

The same finite range controls units of **unbounded ordinary degree**. Let $L=\mathbb Q(\alpha)$ for a nontorsion unit $\alpha$. For any subfield $K$ and $\gamma=N_{L/K}(\alpha)$,
~~~math
              \log M(\alpha)\ge[K:\mathbb Q(\gamma)]\log M(\gamma).
~~~
Indeed each conjugate of $\gamma$ under an embedding of $K$ is the product of the conjugates of $\alpha$ over that embedding. The positive part of the sum of their log moduli is at most the sum of the positive parts. Hence the target holds as soon as any such norm is nontorsion and has degree at most $D_0$.

In particular the target holds if **any positive power** of $\alpha$ has degree at most $D_0$. Take $K=\mathbb Q(\alpha^t)$. The moduli within each fiber agree since the conjugates above a fixed embedding $\sigma$ of $K$ are roots of $X^t-\sigma(\alpha^t)$. The displayed norm inequality is then an equality. Moreover $\gamma^t=(\alpha^t)^{[L:K]}$ so $\gamma$ is nontorsion. Thus any exception to this margin would have to keep the degrees of *all* its positive powers above 150 billion.

There is an arithmetic certificate at this particular margin. If $a_{10}$ is a root of any nonzero integer polynomial whose leading coefficient has magnitude at most $2^{D_0}$, then $`M_*^2\ge1001/1000`$. Indeed a nonzero $a_{10}$ would have reduced denominator $2^{D_{10}}\ge2^{D_0+1}$, which by the rational root theorem must divide that coefficient. An approximation to $a_{10}$ supplies no such polynomial identity.

## A recurrence that would give an explicit margin

Form the **threshold** series $A(t)=\sum_{n\ge1}a_nt^n$. Its coefficients have the unconditional double-exponential bound above. Suppose an identity

~~~math
        \sum_{j=0}^r p_j(n)a_{n+j}=0\qquad(n\ge n_0),
        \qquad p_j\in\mathbb Q[n],\quad p_0\ne0
~~~

has been proved. Choose $N\ge\max(1,n_0)$ strictly above every positive integer root of $p_0$. Then **$`M_*^2\ge1+N^{-3}`$**. Computing $N$ from a supplied recurrence takes only polynomial root bounds or integer root tests.

For order zero this follows immediately. Otherwise, for all integers $n\ge N$ one can choose constants $C\ge1$ and $h\ge0$ with $\sum_{j=1}^r |p_j(n)/p_0(n)|\le Cn^h$. Positivity and monotonicity give $a_n\le Cn^h a_{n+1}$. If $a_N>0$ this gives $a_n\ge a_N C^{-(n-N)}((n-1)!)^{-h}$ for all $n\ge N$. This contradicts the proved double-exponential upper bound. Hence $a_N=0$, which proves the stated margin for every degree. Conversely, a positive gap makes $A$ a polynomial. In particular the existence of an eventual polynomial-coefficient recurrence for this particular sequence is equivalent to the positive gap. A recurrence proved with its onset would turn that equivalence into a finite certificate.

## A single exact nonlinear identity also suffices

The degree functions allow a second choice of evaluation point. Put $v_n=a_n^{n!}$. Equivalently $v_n=(1-z)F_n(z)$ at $z=2^{-n!}$. Fix integers $N\ge2$ and $r\ge0$. Let $Q(X_0,\ldots,X_r)$ be a nonzero integer polynomial, of degree at most $N$ in each variable, with every coefficient of absolute value strictly less than $2^{N!(2^N+1)}$. Then

~~~math
          Q(v_N,\ldots,v_{N+r})=0
          \quad\Longrightarrow\quad M_*^2\ge1+(N+r)^{-3}.               \tag{3}
~~~

To prove this, suppose all the indicated samples are positive and write $v_{N+j}=2^{-w_j}$. The first-failure degrees increase weakly, so $w_0\ge N!(2^N+1)$ and $w_j\ge(N+1)w_{j-1}$ for $j\ge1$. In particular $w_j-N\sum_{i<j}w_i\ge w_0$ by induction. For any two distinct monomials in $Q$, take the largest index $j$ where their exponents differ. Their denominator exponents $\sum_i \nu_i w_i$ differ by at least $w_0$, because the lower positions can cancel at most $N\sum_{i<j}w_i$. Let $E$ be the largest denominator exponent. After multiplying the alleged identity by $2^E$, reduction modulo $2^{w_0}$ leaves just the coefficient of its unique largest-denominator monomial. This coefficient is nonzero and has magnitude less than $2^{w_0}$, a contradiction. Thus some $a_{N+j}=0$, giving (3).

Consequently **any** nonzero polynomial recurrence $Q(n,v_n,\ldots,v_{n+r})=0$ with integer coefficients and a proved onset would give a finite stopping rule, including recurrences nonlinear in every sample. Take $N$ above the onset and the individual degrees in the sample variables, increasing it until the specialization is nonzero and the coefficient size condition holds. This search terminates since the coefficients of the specialization grow at most polynomially in $N$. Conversely a uniform gap makes $v_n=0$ eventually. The factorial power is a choice of sampling point that enforces separation of powers of two. It gives no independent identity for the samples. Exact equality in (3) needs a proof; these samples can be extremely close to zero.

## An exact initial value

For a nonzero calibration, $a_1=1/8$. In degree two a nontorsion unit has measure at least $(1+\sqrt5)/2$, by the quadratic formula applied to $X^2+bX\pm1$, so the cutoffs one and two pass the target $s_1=2$. The cubic $X^3-X-1$ gives $R_9=240/133<2$, hence $D_1=3$. The following exact checks reproduce the ratio and verify the rational comparisons used above. For $x=649/200$, the remainder after term 24 of the exponential series is bounded by its next term times $1/(1-x/26)$.

~~~gp
P=x^3-x-1; H=P*polrecip(P);
g(k)=matdet(matrix(k,k,i,j,polcoef(H,3+i-j)));
if(g(9)/g(8)!=240/133,error("cubic ratio"));
t=103/4; v=649/200;
if(sum(j=0,60,t^j/j!)<=150000000000,error("degree threshold"));
if(sum(j=0,24,v^j/j!)+v^25/25!/(1-v/26)>=t,error("log bound"));
if((v/t)^3/2<=1/1000,error("degree margin"));
~~~

A separate reduction recovers the same infimum in degrees $2(m-1)$ at every sufficiently large prime period $m$, using squarefree reciprocal polynomials with a prescribed binary convolution kernel. This gives another asymptotic test at a fixed margin. If $e_j$ records a strict failure at the $`j`$th odd prime, then either all $e_j$ vanish or eventually all equal one. Consequently $\lim_{z\uparrow1}(1-z)\sum_{j\ge1} e_jz^j$ is zero or one respectively. A bound strictly below one on any sequence approaching one would certify the proposed margin in every degree. Obtaining that bound for any margin above one also remains open. [Proof of the prime-period limit](all-prime-periods-for-the-determinant-degree-tail.md)
