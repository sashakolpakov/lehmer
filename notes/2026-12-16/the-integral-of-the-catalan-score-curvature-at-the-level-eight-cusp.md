# A local integral at the level-eight cusp detects a positive gap

Let $G_n$ be the minimum of $2^{\deg P}\|P^{[n]}\|_1$ over minimal polynomials of nontorsion algebraic units. The roots of $P^{[n]}$ are the $n$th powers of the roots of $P$, with multiplicity. Write $a_j=(\ln G_{64\cdot2^j})/(64\cdot2^j)$ and $h=\inf_P\ln M(P)$. The $a_j$ decrease to $h$. We study the actual scores before taking any parities. Put

~~~math
 c_m=4^{-m}\binom{2m-2}{m-1}/m,\quad
 \Phi(z)=\sum_{m\ge1}a_{\lfloor\log_2 m\rfloor}c_m z^m,\quad
 K(z)=z^2\big(\Phi'(z)/2-(1-z)\Phi''(z)\big).
~~~

The differential operator annihilates the contribution of a constant sequence $a_j$. Its values on the circular arc $z(\theta)=\cos\theta\,e^{i\theta}$ come from the vertical approach to the cusp $1/4$ in the level-eight construction. In its notation $z=4W=1-t^2$ and $\Re(t^2)=|t|^4$, giving $\Re z=|z|^2$. Also $\arg z>0$ near the cusp and tends to zero there, so all sufficiently small positive angles on this arc occur. Define

~~~math
 \mathcal I(T)=\int_0^T |K(\cos\theta\,e^{i\theta})|\,d\theta
                 \quad(0<T<1/4).
~~~

**The integral is finite and tends to zero unconditionally.** If $h=0$, its absolute mass on *every* sufficiently short arc satisfies

~~~math
 \liminf_{T\downarrow0}
  \left(\frac{\ln(1/T)}{\ln\ln(1/T)}\right)^3\mathcal I(T)
 \ \ge\ \frac{9}{128\sqrt\pi}
      \int_{\sqrt{\ln2}}^{\sqrt{2\ln2}} e^{-s^2/2}\,ds.                  \tag{1}
~~~

An upper estimate beating this constant on any sequence $T\to0$ would give a positive gap. In particular $\mathcal I(T)=O((\ln(1/T))^{-3})$ on such a sequence would suffice. This condition uses no unknown coefficient of a linear term. If the infimum is attained, $K$ is bounded on the closed disk and $\mathcal I(T)=O(T)$. The positive gap and the estimate beating (1) for the unrestricted scores remain open. [The Catalan generating function and its cusp coordinate](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-boundary-slope-before-taking-parities)

## Cancellation of the slope

Write $L_j=2^j$ and $\delta_j=a_{j-1}-a_j$ for $j\ge1$. There is an exact identity

~~~math
 K(z)=\sum_{j\ge1} A_j z^{L_j},\qquad
 A_j=(L_j-1)(L_j-3/2)c_{L_j-1}\,\delta_j
     =\frac{\sqrt{L_j}}{4\sqrt\pi}(1+O(1/L_j))\delta_j.               \tag{2}
~~~

Indeed $(m+1)c_{m+1}=(m-1/2)c_m$, and the coefficient of $z^{m+1}$ in $K$ is $m(m-1/2)c_m(a_{\lfloor\log_2 m\rfloor}-a_{\lfloor\log_2(m+1)\rfloor})$. Stirling's formula gives the asymptotic form. All $A_j$ are positive and $\sum\delta_j=a_0-h$. On the cusp arc the $j$th term is $A_j(\cos\theta)^{L_j} e^{iL_j\theta}$. Since $\cos\theta\le e^{-\theta^2/2}$ on this arc, its integral in absolute value is $O(A_j/\sqrt{L_j})=O(\delta_j)$. Summation proves integrability and hence $\mathcal I(T)\to0$. The same majorization and dominated convergence give $\theta |K(z(\theta))|=o(1)$.

For an attaining polynomial of degree $d$, testing this polynomial yields $0\le a_j-h\le 2d\ln(2)/(64L_j)$. Then $A_j=O_d(L_j^{-1/2})$, a summable sequence. More generally let $d_j$ be the least degree of a winner at width $64L_j$. The comparison between successive dyadic winners gives

~~~math
  \frac{d_{j-1}\ln2}{64L_j}\le\delta_j\le
                \frac{3d_j\ln2}{64L_j}.
~~~

Thus $K(1)$ is finite exactly when $\sum_j2^{-j/2}d_j$ is finite. [Score and degree inequalities](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-change-between-two-consecutive-graeffe-transforms)

## Isolating a single score decrease on the arc

Fix $b>0$ and a real smooth test function $0\le\psi\le1$ supported in $(b,\sqrt2 b)$. Let $r=L_j^{-1/2}$ and let $I_j=[br,\sqrt2 br]$. For every $A>0$, as $j\to\infty$,

~~~math
 \int_{I_j}\psi(\theta/r)e^{-iL_j\theta}K(z(\theta))\,d\theta
 =\left(\frac{1}{4\sqrt\pi}\int_b^{\sqrt2 b}\psi(s)e^{-s^2/2}\,ds
             +O_\psi(1/L_j)\right)\delta_j+O_{\psi,A}(L_j^{-A}).        \tag{3}
~~~

To check the error, abbreviate $L=L_j$ and change variables to $s=\theta/r$. The term at $L$ follows from $r A_j$ in (2) and $(\cos(rs))^L=e^{-s^2/2}(1+O_b(1/L))$ uniformly on the support. For another dyadic frequency $l$, the integral after factoring out $r$ has phase $(l-L)rs$. For each fixed $k$ the amplitude $\psi(s)\exp(l\ln\cos(rs))$ has its first $k$ derivatives bounded by a constant depending on $k,b,\psi$ uniformly in $l$ and $L$. Indeed the exponential is at most $e^{-b^2lr^2/2}$ and each positive-order derivative of $\ln\cos(rs)$ on the support is $O_{b,k}(r^2)$ for large $L$. Thus the derivatives of the exponential cost at most $O_{b,k}((1+lr^2)^k e^{-b^2lr^2/2})$. Integration by parts gives $O_{k,b,\psi}(|l-L|r)^{-k}$ for the oscillatory integral. For $l<L$ we have $l\le L/2$, and the corresponding $A_i$ sum to $O(\sqrt L)$ by (2). For $l>L$ we have $l\ge2L$ and each $A_i=O(\sqrt l)$. Multiplying by $r$ and summing the resulting geometric series gives $O_{k,b,\psi}(L^{-k/2})$ altogether for $k\ge2$. This proves (3).

In particular an integral on $I_j$ bounds the normalized winning degree at the preceding width through (3) and the lower degree inequality. If $|K(z(\theta))|\ll \theta^{-1}(\ln(1/\theta))^{-4}$ throughout a sufficiently short arc, then $\delta_j=O(j^{-4})$. The integral criterion in (1) permits much greater local variations.

## Summing the readings

For a small $T>0$ take $J$ to be the first index with $\sqrt2 b\,2^{-J/2}\le T$. The intervals $I_j$ for $j\ge J$ have disjoint interiors and lie in $(0,T]$. Let $C_\psi=(4\sqrt\pi)^{-1}\int\psi(s)e^{-s^2/2}ds$. Summing (3) using the triangle inequality yields, for every fixed $A>0$,

~~~math
 \mathcal I(T)\ge (C_\psi-O_\psi(2^{-J}))(a_{J-1}-h)
                         -O_{\psi,A}(2^{-AJ}).                          \tag{4}
~~~

If $h=0$, the degree-height bound gives $a_{J-1}\ge(9/(4(\ln2)^3)-o(1))(\ln J/J)^3$. The fixed initial factor $64$ shifts the index by six and preserves the asymptotic constant. Since $J=2\ln(1/T)/\ln2+O_b(1)$, (4) proves (1) with constant $9C_\psi/32$. Taking smooth cutoffs approaching the interval indicator recovers its full Gaussian integral. The interval mass $\int_b^{\sqrt2 b} e^{-s^2/2}ds$ is largest at $b=\sqrt{\ln2}$ by differentiation. [Louboutin's lower bound in the dyadic score variable](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity) · [The degree-height estimate](https://arxiv.org/pdf/1211.3110#page=2)

One may also allow exceptional short arcs by using an integrability test. Set $u=\ln(1/\theta)$ and restrict to $\theta$ small enough that all the following logarithms are positive. The condition

~~~math
 \int_0^{T_0}\! |K(z(\theta))|
       \frac{u^3}{(\ln u)^4\ln\ln u}\,d\theta<\infty                  \tag{5}
~~~

already implies $h>0$. If $h=0$, (1) gives $\mathcal I(e^{-u})\gg (\ln u/u)^3$ for every large $u$. For $w(u)=u^3/((\ln u)^4\ln\ln u)$, $w'(u)\sim3u^2/((\ln u)^4\ln\ln u)$. By Tonelli, after the finite initial term the integral in (5) equals $\int_{\ln(1/T_0)}^\infty w'(u)\mathcal I(e^{-u})\,du$. This dominates a positive multiple of the divergent integral of $1/(u\ln u\ln\ln u)$. The same proof permits any fixed finite number of successive iterated logarithms in the denominator, each with exponent one.

## A sign condition at one point per scale

There is a test using only the real parts at the angles $\theta_J=2\pi/(3\cdot2^J)$. If $\Re K(z(\theta_J))\ge0$ for every sufficiently large $J$, then $h>0$. More generally the same conclusion holds if the negative parts $(-\Re K(z(\theta_J)))_+$ are $O(2^J/J^4)$ there. If the degree-ten benchmark wins at every dyadic width from 64 onward, the real parts are **strictly positive at every $J\ge20$**. Thus a single nonpositive value with $J\ge20$ would certify a first strict loss for that benchmark.

For $i\ge J$, the residue of $2^{i-J}$ modulo three is one or two, so $\cos(2^i\theta_J)=-1/2$. For $i<J$ the angle lies in $(0,\pi/3]$. With $r=\cos\theta_J$ this gives

~~~math
 \Re K(z(\theta_J))=
  \sum_{1\le i<J} A_i r^{2^i}\cos(2^i\theta_J)
                      -\tfrac12\sum_{i\ge J} A_i r^{2^i}.             \tag{6}
~~~

At $i=2J,2J+1$ the powers $r^{2^i}$ tend respectively to $\exp(-(2\pi/3)^2/2)$ and $\exp(-(2\pi/3)^2)$. They are bounded below by a positive constant, while the first sum in (6) is $O(2^{J/2})$ by (2). Therefore

~~~math
  \delta_{2J}+\delta_{2J+1}\ll 2^{-J/2}
                        +2^{-J}(-\Re K(z(\theta_J)))_+ .               \tag{7}
~~~

Eventual nonnegativity gives $a_j-h=O(2^{-j/4})$ by summation. The stated negative-part bound gives $a_j-h=O(j^{-3})$. Either alternative contradicts the lower estimate on $a_j$ when $h=0$. In particular the eventual sign implies a positive power saving for the actual score cusp expansion by equation (2) of the [level-eight theorem](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-boundary-slope-before-taking-parities).

For the explicit benchmark statement, the unrestricted scores in this branch have $10\ln 2\le64L_j\delta_j\le30\ln2$ by the degree-ten score bounds and doubling. Also $(L-1)(L-3/2)c_{L-1}\le\sqrt L$ for every $L\ge2$. Indeed $c_{L-1}=\binom{2L-4}{L-2}/((L-1)4^{L-1})$ and $\binom{2k}{k}4^{-k}\le1/\sqrt{k+1}$ by induction using the ratio $(2k+1)/(2k+2)$. The negative part of (6) is therefore at most
~~~math
     \frac{15\ln2}{64(1-2^{-1/2})}\,2^{-J/2}.
~~~
For $J\ge20$ the positive contribution from $i=1$ alone is at least $A_1/2=\delta_1/16\ge10\ln2/2048$, since $r^2\cos(2\theta_J)>1/2$. This exceeds the negative-part bound. [Degree-ten score bounds and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

The same angles give a sharp benchmark test using a second value with the same modulus. Put $b_i=(L_i-1)(L_i-3/2)c_{L_i-1}/(64L_i)$ and
~~~math
 R_J=\frac{K(r)-\Re K(z(\theta_J))}
            {\sum_{i\ge1} b_i r^{L_i}(1-\cos(L_i\theta_J))}.
~~~
This is a positively weighted average of the exact defects $64L_i\delta_i$. Its denominator is positive and $\gg 2^{-J/2}$ by the $i=J$ term and (2). Every fixed finite prefix contributes $O(\theta_J^2)$ to the denominator and numerator because the difference of the two phases vanishes to second order. When the benchmark always wins, $10\ln2\le R_J\le30\ln2$ for all sufficiently large $J$. If a first drop occurs, all later winners have degree at least 56. Thus $64L_i\delta_i\ge56\ln2$ for every sufficiently large $i$, giving $\liminf_J R_J\ge56\ln2$. Hence a liminf strictly below $56\ln2$ excludes a first drop. The radial evaluation $K(r)$ is inside the convergence disk; it is the value at a real argument with no cusp-limit subtraction. No uniform sign or benchmark upper bound for the unrestricted scores is proved here.

## Attainment from radial regularity at any one boundary point

Fix any $\xi\in\mathbb C$ with $|\xi|=1$. The infimum $h$ is attained by a nontorsion unit if and only if for some $b\in\mathbb C$ the following estimate holds along the **single radius** ending at $\xi$:

~~~math
                      K(e^{-v}\xi)=b+O_\xi(\sqrt v)
                           \qquad(v\downarrow0).                       \tag{8}
~~~

In this case $K$ is Hölder continuous with exponent $1/2$ on the entire closed disk. For every $\xi$ and $b$, in either outcome, the error in (8) cannot be $o(\sqrt v)$. Even local boundedness along one such radius suffices for $h>0$. This radial test uses the complex modulus of the error. The distinct sign test (6) uses only the real part on the specified level-eight arc.

Here is a kernel that extracts one dyadic coefficient while sampling only positive radial heights. Put $\lambda=\pi/\ln2$ and, on the closed right half-plane away from zero, use the principal logarithm to form

~~~math
  f(s)=\frac{e^2}{\lambda}\,
        e^{-s^{1/4}-s^{-1/4}}\frac{\sin(\lambda\log s)}{\log s}.
~~~

The removable value at one is one, and $f(2^k)=0$ for each nonzero integer $k$. It is holomorphic in the open right half-plane. Set $f(0)=0$. The boundary function $f(iu)$ is Schwartz, flat at zero, since the real parts of $s^{1/4}$ and $s^{-1/4}$ are at least $\cos(\pi/8)$ times their moduli on this half-plane, and $|\Im\log s|\le\pi/2$. Differentiation costs at most powers of $|s|$ and $|s|^{-1}$ at the two ends, with the exponential bounds absorbing them.

Let $g(t)=(2\pi)^{-1}\int_{\mathbb R}f(iu)e^{itu}\,du$. This is a Schwartz function supported on $[0,\infty)$ with Laplace transform $f$. Indeed Cauchy's theorem permits shifting the line to $s=x+iu$ for each $x>0$, giving $g(t)=e^{xt}(2\pi)^{-1}\int f(x+iu)e^{itu}\,du$. In moving off the boundary, the flatness at zero permits an arbitrarily small semicircular indentation there. The integrals of $|f(x+iu)|$ are bounded uniformly for $x\ge1$ by the same exponential decay. Taking $x\to\infty$ proves vanishing for $t<0$. Fourier inversion on each line gives $\int_0^\infty g(t)e^{-xt}dt=f(x)$, which at $x\downarrow0$ also gives $\int g=0$.

Thus, for every $j$ and every constant $b$,

~~~math
             A_j\xi^{L_j}=\int_0^\infty g(t)
                       \big[K(e^{-t/L_j}\xi)-b\big]dt .                \tag{9}
~~~

Termwise integration is valid since $\sum_i |A_i|e^{-L_i u}\ll u^{-1/2}$ for $u>0$ by the dyadic spacing and $A_i\ll\sqrt{L_i}$. Every exponent quotient $L_i/L_j$ is one of the interpolation arguments for $f$. Under (8) the integral through $t\le\epsilon L_j$ is $O_\xi(L_j^{-1/2}\int |g(t)|\sqrt t\,dt)$ for some fixed $\epsilon>0$. The remaining tail is $O_{\epsilon,B}(L_j^{-B})$ for every fixed $B$, by rapid decay. A little-oh estimate in (8) gives $A_j=o(L_j^{-1/2})$ by dominated convergence and the same tail estimate. This is impossible since (2) and the positive degree bound imply $A_j\gg L_j^{-1/2}$. An ordinary big-oh estimate gives $A_j=O(L_j^{-1/2})$, so (2) gives bounded winning degrees. A subsequence repeats a single winning polynomial because its measure is bounded and integral polynomials of bounded degree and measure have bounded coefficients. Its log measure equals $h$ by its scores along this subsequence. Conversely attainment gives $A_j=O(L_j^{-1/2})$ as proved above. For points $z,w$ in the closed disk sum $A_j\min(2,L_j|z-w|)$, splitting where $L_j|z-w|=1$, to get global Hölder continuity as asserted.

For the positive gap alone it suffices even to have

~~~math
              |K(e^{-v}\xi)|=O_\xi\!\left(
                   v^{-1/2}(\ln(1/v))^{-4}\right)\qquad(v\downarrow0).
~~~

Use (9) with $b=0$. For $t\le\sqrt{L_j}$ we have $\ln(L_j/t)\ge(\ln L_j)/2$. The remaining tail is negligible by the unconditional $O((L_j/t)^{1/2})$ bound and rapid decay of $g$. It follows that $A_j=O(\sqrt{L_j}/j^4)$, giving $\delta_j=O(j^{-4})$. The degree-height bound again forces $h>0$. Every wider approach region containing this radius suffices as well. The complex points here are in the variable of $\Phi$; the level-eight vertical path itself was treated separately in (6).
