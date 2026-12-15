# Counting zeros of the determinant degree series

For a polynomial of each cutoff degree $m$, the largest zero modulus to the power $1/m$ tends to the fourth power of the least possible Mahler measure (taking the infimum). One zero outside a fixed exponential radius at arbitrarily large cutoffs would therefore suffice. A separate bound on one positive sum over zeros gives an explicit last degree for the full determinant problem. The bound can be proved on dyadic samples alone. For a second series using one minimizing polynomial per cutoff, a bounded subsequence of normalized zero counts at arbitrary radii already controls every input. On the shifts of the plastic polynomial the zero count has an asymptotic with bounded error. In that family the integer counts in dyadic annuli have no linear recurrence with polynomial coefficients, even though the degree cutoff is known.

## The series and the finite stopping rule

Use the monic irreducible reciprocal noncyclotomic integer polynomials $P$ of even degree $d\ge8$ with coefficients of magnitude at most $2^{d+1}$ and with no root-of-unity quotient between distinct roots. Write $\Delta_k(P)$ for the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$. Define

~~~math
 R(P)=\frac{\Delta_{d^2}(P)}{\Delta_{d^2-1}(P)},\qquad
 c_d=\sum_{\deg P=d}R(P)^{-d^2},\qquad G(w)=1+\sum_{d\ge8}c_dw^d .
~~~

Empty degrees have coefficient zero. The exponent of $w$ is the ordinary degree $d$. Each $R(P)>1$. The unconditional estimate $c_d\le2\exp[-2d^2/(\log(3d))^3]$ for $\log d\ge32$ makes $G$ entire of order zero. Indeed it gives $c_d\le\exp(-d^{3/2})$ there, and maximizing $dt-d^{3/2}/2$ gives $\log G(e^t)=O((1+t)^3)$ for $t\ge0$. All constants here can be bounded from the estimate and the finite initial coefficient list. [Degree lists and the required uniform margin](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Effective coefficient estimate, equation (4)](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

List the moduli $r_j$ of the zeros of $G$ in increasing order, with multiplicity. Define the regularized count $Z(s)=\sum_j r_j^{-s}$ for real $s>0$. Write $n(R)$ for the number of zeros of modulus at most $R$. Jensen's formula gives $n(e^t)\le\log G(e^{2t})/t$ for $t>0$, so $Z(s)$ is finite at each positive $s$. The order-zero product is $G(w)=\prod_j(1-w/w_j)$, with $|w_j|=r_j$, because $G(0)=1$. [Jensen's formula and Hadamard factorization](https://www.math.hkust.edu.hk/~machiang/5030/notes/Chap4.pdf)

**Stopping rule.** Suppose explicit $B>0$ and $0<s_0\le1$ satisfy $sZ(s)\le B$ for every $0<s\le s_0$. Put

~~~math
 D=\left\lceil\max\{eB/s_0,\,2eB\}\right\rceil .
~~~

Every input of degree $d\ge D$ satisfies $\log R(P)\ge1/(2eB)$. The minimum of $\exp(1/(2eB))$ and the finitely many exact ratios below $D$ is therefore a uniform margin above one. The bound on $sZ(s)$ for the full series remains open.

To prove the rule, set $v_d=\sum_{j=1}^d\log r_j$ whenever $c_d>0$. There are at least $d$ zeros in the product in this case. By the arithmetic-geometric mean inequality on the first $d$ terms of $Z(s)$,

~~~math
 v_d\ge \frac d s\log\frac d{Z(s)} .
~~~

Every product of $d$ distinct indexed inverse moduli is at most $e^{-v_d}$. Split each such product into its powers $1-s$ and $s$. Sum the latter powers and allow repeated indices in $Z(s)^d$. Vieta's formula and $d!\ge(d/e)^d$ give

~~~math
 c_d\le e^{-(1-s)v_d}\frac{Z(s)^d}{d!},\qquad
 \log R(P)\ge\frac{1}{sd}\log\frac d{Z(s)}-\frac1d .                 \tag{1}
~~~

The second inequality uses $R(P)^{-d^2}\le c_d$. At $s=eB/d$ it gives $\log R(P)\ge1/(eB)-1/d$, proving the rule. If the hypothesized bound holds only at $s=s_0/2^j$ for integers $j\ge0$, take $d\ge2B/s_0$ and select a sample with $2\le ds/B\le4$. The minimum of $\log x/x$ on $[2,4]$ is $(\log2)/2$. Thus in the dyadic version

~~~math
 \log R(P)\ge\frac{\log 2}{2B}-\frac1d .                               \tag{2}
~~~

Each sample can be enclosed by finite calculations. For $T\ge1$ the omitted sum over $r_j>e^T$ is at most $`s\int_T^\infty e^{-st}n(e^t)\,dt`$. The effective quadratic upper bound for $n(e^t)$ above makes this tail arbitrarily small for fixed $s$. Inside a bounded disk the series and its derivative have effective uniform truncations. The argument principle then counts the zeros on subdivisions with zero-free boundaries, which can be found by trying rational perturbations. Refining the subdivisions encloses the sum inside with multiplicities. This separates certified computation of individual samples from control of all samples as $s$ tends to zero.

## How much of the bound holds for the full list?

Put $\ell(t)=(\log\log t/\log t)^3$ for large $t$. The established height and counting bounds give $c_d\le\exp[-a d^2\ell(d)]$ for some absolute $a>0$ at large $d$. For $d\le t^2$ beyond a fixed initial segment use $\ell(d)\ge\ell(t^2)$ and complete the square in $2dt-a d^2\ell(t^2)$. For $d>t^2$, $a d\ell(d)>2t+1$ eventually, so the remaining sum is bounded by $\sum e^{-d}$. Consequently, as $t\to\infty$ and $s\downarrow0$ respectively,

~~~math
 n(e^t)=O\!\left(\frac{t}{\ell(t)}\right),\qquad
 sZ(s)=O\!\left(\frac{1}{\ell(1/s)}\right).                           \tag{3}
~~~

For the latter bound use $`Z(s)=s\int_{-\infty}^{\infty}e^{-st}n(e^t)\,dt`$. The finitely many zeros of modulus at most one contribute $O(1)$ to $Z(s)$. On $1\le t\le s^{-2}$ the logarithmic loss is $O(1/\ell(1/s))$, and beyond $s^{-2}$ the effective quadratic bound suffices. Thus (3) falls short of a constant by a specific diverging factor. Conversely, a positive uniform margin gives $c_d\le e^{-b d^2}$ eventually for some $b>0$ by the existing coefficient count. The same proof gives $n(e^t)=O(t)$ and $sZ(s)=O(1)$. [Coefficient rate and height bound](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#the-unconditional-asymptotic-for-the-derivatives)

## One minimizing polynomial per cutoff removes the choice of scales

At each integer $D\ge23$, minimize $\Delta_{D^2}(P)/\Delta_{D^2-1}(P)$ over the same inputs of **all degrees through $D$**, always using the common shift index $D^2$. Call the minimum $q_D$. Put

~~~math
 G_{\min}(w)=1+\sum_{D\ge23} q_D^{-D^2} w^D,\qquad
 H_* = \inf_{P}\log M(P).
~~~

Here the infimum ranges over the positive log measures on the admissible lists. The degree reduction equates it to the unrestricted nontrivial infimum. Its finite error estimate gives $`\log q_D\to 2H_*`$ at all degrees. Write $n_{\min},Z_{\min}$ for the counts of this new series. With $1/0=+\infty$ we have the two actual limits

~~~math
 \lim_{t\to\infty}\frac{n_{\min}(e^t)}{t}
  =\lim_{s\downarrow0}sZ_{\min}(s)=\frac{1}{4H_*}.                      \tag{4}
~~~

In particular, for any $B>0$, an upper bound $n_{\min}(e^{t_j})\le B t_j$ along **any** sequence $t_j\to\infty$ proves $M(P)\ge\exp(1/(4B))$ for every admissible $P$. The same holds for $s_j Z_{\min}(s_j)\le B$ along any sequence $s_j\downarrow0$. This captures a small measure occurring in just one degree, since its polynomial stays in all the later minimizations. No bound for the onset or spacing of the sequence is needed. The remaining arithmetic question is whether such a $B$ exists. [Record construction and error bound, equation (2)](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For the proof, write $L(t)=\log G_{\min}(e^t)$. The coefficients are $`\exp[-(2H_*+o(1))D^2]`$. For each $`v>2H_*`$ retain the term with $D$ nearest $t/(2v)$ to obtain $\liminf L(t)/t^2\ge1/(4v)$. If $`H_*>0`$, each $`0<v<2H_*`$ gives the matching upper bound $1/(4v)$ by completing the square and summing a translated Gaussian. Thus $`L(t)/t^2\to 1/(8H_*)`$, including the infinite limit. To pass to the zeros even in the infinite case, Voutier's bound and the Gram inequality give $q_D^{-D^2}\le\exp[-4D^2/(\log(3D))^3]$. For $t\ge2$ split the degree sum at $D=t^2$. Below this point completing the square gives $L(2t)=O(t^2\log^3(2+t))$, and beyond it the tail is summable since $4D/(\log(3D))^3>2t+1$ eventually. Hence the series has order zero and $n_{\min}(e^t)=O(t\log^3(2+t))$. [Voutier, Corollary 2](https://arxiv.org/abs/1211.3110)

Let $J(t)=\sum_j(t-\log r_j)_+$ for these zeros. Jensen and the order-zero product give $0\le L(t)-J(t)\le\sum_j\log(1+e^{-|t-\log r_j|})$. Using the last count on unit intervals of $\log r_j$ and summing against exponential decay bounds this difference by $O((1+t)\log^3(2+t))$. In particular $`J(t)/t^2\to1/(8H_*)`$. For a finite limit, convexity bounds the right derivative $n_{\min}(e^t)$ between the secant slopes from $(1-\delta)t$ and to $(1+\delta)t$. Divide by $t$ and send $\delta\downarrow0$. For an infinite limit the slope from zero to $t$ suffices. Finally integrate the count as in (3). If its slope is finite, integration of the eventual upper and lower linear bounds gives the Abel limit. If infinite, integrate each eventual linear lower bound. This proves (4).

## The full distribution for finite polynomials

Truncate $G_{\min}$ at degree $m\ge23$, calling the polynomial $T_m$. All its coefficients are rational and its constant coefficient is one. For $u>0$ let $N_m(u)$ count its zeros of modulus at most $e^{mu}$, with multiplicity. If $L_m$ is the largest zero modulus, then

~~~math
 \lim_{m\to\infty}\frac{N_m(u)}m=\min\!\left(1,\frac{u}{4H_*}\right),
 \qquad \lim_{m\to\infty}L_m^{1/m}=e^{4H_*}.                           \tag{5}
~~~

For $`H_*>0`$ the logarithms of the zero moduli divided by $m$ have limiting distribution uniform on $`[0,4H_*]`$. For $`H_*=0`$ the limit is a point mass at zero. In particular a single zero with modulus at least $b^m$, for a fixed rational $b>1$ at infinitely many cutoffs, proves $M(P)\ge b^{1/4}$ for every admissible input. One can decide each such test by real algebraic root isolation. The requirement of infinitely many successful cutoffs remains.

Here is a finite calculation behind the limiting law. Put $`g=2H_*`$ and $a_D=\log q_D$. For each fixed real $u$, maximizing the exponent in $T_m(e^{mu})$ gives

~~~math
 \frac1{m^2}\log T_m(e^{mu})\longrightarrow
 \Phi(u)=\max_{0\le x\le1}(ux-gx^2).
~~~

Indeed $\max_{23\le D\le m}|a_D-g|D^2/m^2\to0$ by splitting off a fixed initial interval. The points $D/m$ together with zero approximate $[0,1]$, and taking a sum in place of a maximum costs at most $\log(m+1)$. For the zeros of $T_m$ let $J_m(t)=\sum_j(t-\log r_j)_+$. By the finite product and Jensen,

~~~math
 0\le \log T_m(e^t)-J_m(t)\le m\log 2 .
~~~

Thus $J_m(mu)/m^2\to\Phi(u)$. The derivative from the right with respect to $u$ is $N_m(u)/m$. Its upper and lower bounds by secant slopes converge to $\Phi'(u)$ at every differentiability point. For $u>0$ that derivative is the first expression in (5), including when $g=0$. For $u<0$ it is zero, which also gives the claimed distribution when $g=0$.

For the largest modulus, $q_D$ decreases weakly with $D$: the admissible lists grow and the ratio for a fixed polynomial decreases with the shift index. On the circle of radius $2q_m^{2m}$, the ratio of the magnitude of the degree-$`(m-k)`$ term to the leading term is at most $2^{-k}q_m^{-k^2}$ for $1\le k\le m$, including the constant term and any missing terms. The sum is strictly below one. Rouché gives $L_m<2q_m^{2m}$, hence $\limsup (\log L_m)/m\le2g$. If $g>0$, every $u\in(0,2g)$ has $\Phi'(u)<1$, so eventually some zero is outside $e^{mu}$. For $g=0$, the product of the $m$ zero moduli is $q_m^{m^2}>1$, which gives the required lower bound. This proves the second part of (5), including possible isolated outlying zeros.

**An exact test on the unrestricted lists through degree 55.** For every $24\le m\le55$, $T_m$ has a zero of modulus greater than $(33/20)^m$. At $m=23$, $T_{23}$ has only its constant and leading terms and $L_{23}^{1/23}=q_{23}<33/20$.

The published census through these degrees leaves only the degree-ten Lehmer polynomial $L$ and a degree-eighteen Salem polynomial $S$, up to reflection, at measure at most $6/5$. An exact Sturm count gives $M(S)>19/16$. Direct evaluation gives $R_{529}(L)<(19/16)^2$. Since the ratios for $L$ decrease with the shift index, and any competitor has ratio at least the square of its measure, $q_m=R_{m^2}(L)$ for every $23\le m\le55$. Reflection yields the same ratios. Vieta's bound on the sum of the roots then gives $m L_m\ge q_m^{m^2}/q_{m-1}^{(m-1)^2}$ for $m\ge24$. The following exact comparisons prove the stated outer radius at all 32 cutoffs. Rounding the Gram ratios outwards keeps the integer powers smaller. [Exhaustive degree census and identification of the two factors](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Companion-matrix determinant formula](../2026-12-14/what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

```gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
S=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
minor(P,k)={my(d=poldegree(P),A=matcompanion(P^2)^k); matdet(A[d+1..2*d,d+1..2*d])};
q(m)=minor(L,m^2)/minor(L,m^2-1);
if(polsturm(S,[1,19/16])!=0 || q(23)>=(19/16)^2, error("census threshold"));
a=vector(33,i,floor(10^6*q(22+i)));
{
  for(m=24,55,
    if((a[m-22]/10^6)^(m^2) <= m*(33/20)^m*((a[m-23]+1)/10^6)^((m-1)^2),
      error("outer radius at degree ",m)));
  print("Verified all 32 outer radii.");
}
v=vector(33,i,Mod(q(i+22)-1,1000003));
W=matrix(25,25,i,j,(22+i)^((j-1)%5)*v[i+(j-1)\5]);
if(lift(matdet(W))!=620440, error("recurrence minor"));
```

There is also an obstruction to simultaneous exact recurrences. For integers $b=2,3$ count zeros of $G_{\min}$ in $(b^m,b^{m+1}]$ with multiplicity and form the ordinary power series of those integer counts. **At least one of these two series has the unit circle as a natural boundary, unconditionally.** Both have radius one by the polynomial growth estimate and infinitely many occupied annuli. In the positive-gap case their cumulative counts divided by $m$ tend to $`(\log b)/(4H_*)`$. A rational generating function with rational coefficients and a finite positive mean has rational mean, by evaluating the limit of $(1-z)$ times the function at one. The quotient $\log 2/\log 3$ rules out two rational means. If $`H_*=0`$, each mean tends to infinity, with cumulative count $O(m\log^3(2+m))$. Its generating function times $1-z$ then grows to infinity as $z\uparrow1$ but more slowly than $(1-z)^{-1}$. This follows by Abel summation on the cumulative counts, or by bounding them by $O(m^{3/2})$ for the upper estimate. A rational function cannot grow at this intermediate rate. Pólya–Carlson now gives the assertion in both cases. Rationality over the complex numbers for a series with rational coefficients implies rationality over the rationals by solving its finite-rank linear recurrence equations over the rationals. An upper estimate for either series is sufficient in (4), without an exact recurrence. [Carlson's theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

## A Wilf-style certificate using the ratios before taking powers

An ordinary linear recurrence with rational polynomial coefficients for $v_D=q_D-1$, proved beyond a specified index, would suffice to establish an effective positive gap. One can use the rational numbers $q_D-1$ themselves. The exact data already exclude every nonzero recurrence of order at most four with coefficient degrees at most four that holds from index 23. The 25 columns $D^h v_{D+j}$, with $0\le j,h\le4$, on rows $D=23,\ldots,47$ have determinant 620440 modulo 1000003 in the column order used above. This test permits recurrences with a later onset or larger parameters.

To see this, extend $v_D$ by zero before index 23 and put $f(x)=t\sum_{D\ge0} v_D(1-t)^D$ at $t=e^{-x}$. As $x\to\infty$, $f(x)$ tends to $`v_\infty=e^{2H_*}-1`$ by convergence of $v_D$. Every fixed derivative of $f$ in $x$ is bounded effectively for $t\le1/2$. Differentiating by $`-t\,d/dt`$ gives a finite sum bounded by constant multiples of $\sup_D|v_D|$ using $t^{j+1}\sum_{D\ge j}(D)_j(1-t)^{D-j}=j!$, where $(D)_j$ is the falling factorial. The supremum is at most $q_{23}$.

A supplied recurrence gives a polynomial-coefficient differential equation for the generating function by summing the recurrence, including the known starting terms. Homogenize by differentiating away its polynomial right side. Substitute $1-t$ for its argument, multiply the solution by $t$, and rewrite in $`t\,d/dt`$. Clearing denominators and dividing out the lowest power of $t$ gives an equation with constant term a nonzero polynomial $`Q(t\,d/dt)`$ in this differentiation operator. All remaining terms carry positive powers of $t$. The derivative bounds therefore give $Q(-d/dx)f=O(e^{-x})$ with a computable constant. An order-zero homogeneous equation for the original generating function would already contradict its nonzero coefficients.

For clarity, this last equation forces $|f(x)-v_\infty|\le K e^{-\delta x}$ with computable $K,\delta>0$. If $Q$ is constant the estimate on $f$ itself suffices. Otherwise put the constant-coefficient equation into a first-order system and split its Jordan blocks by the sign of the real part of the eigenvalue. On negative blocks integrate the forcing forward from $x=\log 2$, using the effective derivative bounds there. On the other blocks a particular solution is given by integrating the forcing backwards from infinity. These integrals converge and are $O(e^{-x})$ there. The remaining homogeneous components are exponential polynomials. Boundedness and the existence of the scalar limit eliminate all growing terms, nonconstant polynomial terms and nonconstant oscillatory terms, leaving only the constant limit in the scalar solution. A finite trigonometric sum tending to zero has zero coefficients, by averaging its squared modulus. One may take $\delta$ smaller than both one and every nonzero absolute real part of a stable eigenvalue. Computing the Jordan blocks and integrating polynomial times exponential majorants gives the claimed constants.

Voutier gives $v_D\ge4/(\log(3D))^3$. For $t\le1/2$ the geometric distribution in $f$ puts an effectively bounded positive mass on $1/t\le D\le2/t$ once $1/t\ge23$. Indeed there are at least $1/(2t)$ such integers and each has probability at least $t(1-t)^{2/t}\ge t/16$. Thus $f(x)\ge1/(8(x+\log6)^3)\ge c/(1+x)^3$ with $c=1/64$. Find one $x$ above this onset with $K e^{-\delta x}<c/(2(1+x)^3)$. This gives $v_\infty\ge c/(2(1+x)^3)>0$ from a finite computation. The missing input is a recurrence proved for the full sequence. The obstruction for the annulus counts above applies to a different sequence.

## A family where the zero count can be proved

Use only the distinct factors from $`X^m A\pm A^*`$ at shifts $m\ge3$, where $A=X^3-X-1$ and $`A^*(X)=X^3A(1/X)`$. Form the corresponding $G_A$ on degrees at least eight. Let $\rho>1$ solve $\rho^3=\rho+1$, and put $g=2\log\rho$. Uniformly at all large even $d$ its coefficients satisfy

~~~math
 \log c_d=-g d^2-d+O(1).
~~~

Indeed the degree-$`d`$ multiplicities lie between one and eight. Each factor satisfies $\log R(P)=g+1/d+O(d^{-2})$. The finite multiplicity computation checks all 180 residue classes of $d/2$. [Gram-ratio expansion](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md) · [Multiplicity proof and exact verifier](the-degree-coefficients-for-all-pisot-shifts-of-at-least-three.md#counting-the-plastic-seed-in-each-degree)

Writing $n_A$ and $Z_A$ for the zero counts of this family, we obtain

~~~math
 n_A(e^t)=\frac{t}{4\log\rho}+O(1),\qquad
 Z_A(s)=\frac{1}{4s\log\rho}+O(1).                                    \tag{6}
~~~

For the proof let $L(t)=\log G_A(e^t)$. Completing the square in $d(t-1)-gd^2$ and retaining the nearest large even degree for the lower bound gives $L(t)=(t-1)^2/(4g)+O(1)$. The error is bounded because the sum of a translated Gaussian over the integers is uniformly bounded. Write $k$ for that nearest even degree. The entire function of $v$ given by $G_A(e^{t+v})e^{-kv}/G_A(e^t)$ equals one at zero. It is bounded uniformly for $|v|\le8$, since $L(t+u)-L(t)-ku=O(1)$ for $|u|\le8$ and the coefficients are positive. Jensen's formula bounds the number of zeros in $|v|\le4$ by an absolute constant independent of $t$. Every zero in $e^{t-1}\le |w|\le e^{t+1}$ has a lift in this disk since $\sqrt{1+\pi^2}<4$. Thus each such annulus contains $O(1)$ zeros.

Let $J(t)=\sum_j(t-\log r_j)_+$ for this family. Jensen and the order-zero product give

~~~math
 0\le L(t)-J(t)\le\sum_j\log(1+e^{-|t-\log r_j|})=O(1),
~~~

by the annulus bound and a geometric series. Hence $J(t)=(t-1)^2/(4g)+O(1)$. Its right derivative is $n_A(e^t)$. Convexity brackets that derivative between the backward and forward differences of step one, proving the first part of (6). Integration as in (3) proves the second.

There is a consequence for a Wilf-style recurrence search. Let $b_m=n_A(2^{m+1})-n_A(2^m)$ for $m\ge0$. These bounded nonnegative integers have mean $\log2/(4\log\rho)$ by (6). The mean is irrational, since a rational value would equate a positive power of the algebraic unit $\rho$ to a positive power of two. A bounded integer sequence with a rational generating function is eventually periodic. Its constant-coefficient recurrence would propagate one of finitely many previous blocks, giving rational mean. The series $\sum b_m z^m$ therefore has radius one and is irrational as a function. By Pólya–Carlson the unit circle is its natural boundary. In particular these exact annulus counts satisfy no eventual linear recurrence with polynomial coefficients, since such a recurrence would give a linear differential equation with only finitely many possible singularities. The upper bound needed in (1) allows bounded irregularity of precisely this kind. [Carlson's theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf) · [Exact finite degree cutoff in the same family](two-terms-for-the-gaussian-degree-sum-of-the-plastic-seed.md#an-exact-last-degree-after-raising-the-threshold)
