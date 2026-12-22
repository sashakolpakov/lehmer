# The volume of a recurrence zonotope from the shift excess

This is an alternative proof using a median of the Poisson density and finite Blaschke products. For integer polynomials with unit constant coefficient and bounded log measure, the [earlier recurrence bound (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) gives a sharper estimate with the individual radial terms. The argument here gives an absolute comparison for arbitrary real monic polynomials with nonzero constant term.

## A uniform bound at every width

Let $G$ be a real monic polynomial of degree $d\ge1$ with $G(0)\ne0$. Set $H=\ln M(G)$ and write $`E_G(v)`$ for the log volume of the first $v$ coefficient shifts of $G$ minus $vH$, with $`E_G(0)=0`$. For $n\ge d$ let $`V_n`$ have as columns the remainders of $1,T,\ldots,T^{n-1}$ modulo $G$ in the power basis. Put

~~~math
    Z_G(n)=\mathrm{vol}_d(V_n[0,1]^n),\qquad
    F_G(n)=\tfrac12\ln\det(V_nV_n^{\mathsf T})
                          =(n-d)H+E_G(n-d).
~~~

Indeed the rows of $`V_n`$ and the fitting shifts span orthogonal complements. Their complementary maximal minors agree in modulus up to a common factor, which is one by the first $d$ power columns and the leading coefficients of the shifts. Apply Cauchy–Binet. The excess is nonnegative and nondecreasing by Jensen's inequality on the successive monic residuals.

**Theorem.** With absolute implied constants, allowing repeated roots,

~~~math
 \boxed{\displaystyle
  0\le \ln Z_G(n)-F_G(n)\ll E_G(n-d)+d .}                            \tag{1}
~~~

In particular $`\ln Z_G(n)\le nH+O(E_G(n)+d)`$. For monic integral $G$, at any complex or modular root of $G$ the log number of readings with digits from zero through $b$ is at most

~~~math
                   nH+O\big(E_G(n)+d\ln(b+1)\big),\qquad b\ge1 .
~~~

Indeed all remainders are integral and equal remainders give equal readings. Translate the half-open unit cube by each distinct remainder. These cells are disjoint and lie in $`(b+1)V_n[0,1]^n`$ since the first $d$ columns form the identity.

By the [zonotope formula](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#statements), $`Z_G(n)`$ is the sum of the absolute maximal minors. The exponential of $`F_G(n)`$ is their Euclidean norm. This proves the lower bound and the upper bound with error $\tfrac12\ln\binom nd$. We can therefore suppose $n/d$ exceeds a sufficiently large absolute constant. We will control the error even when $d\ln(n/d)$ is large compared with the right side of (1).

## A threshold for each root

List the roots $`z_i`$ with multiplicities. Use the circle in turns and put

~~~math
     u_i=\big|\ln|z_i|\big|,\qquad
     a_i=\begin{cases}
          \bar z_i,&|z_i|\le1,
          \\ 1/\bar z_i,&|z_i|>1 .
          \end{cases}
~~~

Thus $`|a_i|=e^{-u_i}`$. Conjugating the inner list leaves its multiset unchanged since $G$ is real. For $`u_i>0`$ let $`P_i`$ be the Poisson probability density
$`P_i(x)=(1-|a_i|^2)/|e^{2\pi i x}-a_i|^2`$.
Let $\mu$ be the sum of these measures together with a point mass at each boundary root, and put $`f=\sum_{u_i>0}P_i`$.

For $`u_i>0`$ let $`T_i`$ be a median of $f$ under the probability $`P_i(x)\,dx`$. Give boundary roots $`T_i=\infty`$. We first show

~~~math
        \sum_{i=1}^d \ln\left(1+\frac{\min(T_i,n)}d\right)
                      \ll E_G(n-d)+d.                                \tag{2}
~~~

Use the [circle potential and variational estimate](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at $v=n-d$ with kernel $`V(x)=-\ln|2\sin\pi x|`$. There is a density $\nu$ of mass $d$ with $0\le\nu\le n$, and a function $h\ge0$, such that

~~~math
 \begin{gathered}
   V*(\mu-\nu)=h-\Delta,\qquad \Delta=\int h,
   \\ v\Delta+\tfrac12\mathcal E(\nu)\le E_G(v)+d/2,\qquad
          \mathcal E(\nu)=\sum_{l\ge1}|\widehat\nu(l)|^2/l .
 \end{gathered}
~~~

The same formulas apply with boundary atoms, either by the [limiting formulation (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) or by contracting the points first. Indeed the squared symbols converge uniformly, the capped densities have a weakly converging subsequence, and the energy is lower semicontinuous. The nonnegative functions $h$ then converge in distributions along a further subsequence to $`V*(\mu-\nu)+\Delta`$, which is integrable and nonnegative.

For $s\ge1$ smooth by the Poisson kernel $`\Pi_s`$ of Fourier coefficients $`e^{-|l|/s}`$, writing $`\mu_s,\nu_s`$ for the smoothings. Then

~~~math
  \|\mu_s-\nu_s\|_1\ll s\Delta,\qquad
  \int_1^n \|\nu_s-d\|_2^2\frac{ds}{s^2}\ll\mathcal E(\nu).         \tag{3}
~~~

Indeed $V$ has multiplier $`1/(2|l|)`$ off zero. Thus $`\mu_s-\nu_s=2(|\partial|\Pi_s)*h`$, where $`|\partial|`$ has multiplier $`|l|`$. With $r=e^{-1/s}$ the derivative kernel has modulus bounded by $`2r/|1-r e^{2\pi i x}|^2`$ by the differentiated geometric series. Its integral is $O(s)$ by the Poisson formula. For the second estimate use Parseval and $`\int_1^n e^{-2l/s}\,ds/s^2\le1/(2l)`$ for $l\ge1$.

Put $`K(s)=\#\{i:u_i\le1/s\}`$ and $`B_s=\|\nu_s-d\|_2`$. For a large enough absolute $C$ and $s\ge Cd$,

~~~math
         K(s)\ll B_s^2/s+s\Delta,\qquad
              \#\{i:T_i>s\}\ll B_s^2/s+s\Delta.                     \tag{4}
~~~

For the first bound take the union of arcs of radius $1/s$ about the $K(s)$ directions. Its length is at most $2K(s)/s$. Each listed point contributes an absolute positive mass there after smoothing, since its new radial parameter $`u_i+1/s`$ lies in $[1/s,2/s]$. This follows directly from the Poisson formula, which gives density $\gg s$ on its arc. Therefore

~~~math
             cK(s)\le 2dK(s)/s+B_s\sqrt{2K(s)/s}+O(s\Delta)
~~~

by (3). Absorb the first term and use the quadratic inequality.

For the second bound set $`A=\{x:f(x)>s\}`$, $`m=\int_A f`$. At most $2m$ off-circle roots have $`T_i>s`$, by the definition of a median. Also $`|A|\le m/s`$. The roots with $`u_i\le1/s`$ contribute at most $K(s)$ to $m$. For each remaining root the unsmoothed Poisson density is bounded by an absolute multiple of the smoothed one. In fact $`1-e^{-u_i-1/s}\le2(1-e^{-u_i})`$ and the denominator distance increases by at most $`1-e^{-u_i}`$, while the numerator increases. Hence

~~~math
        m\le K(s)+O\big(dm/s+B_s\sqrt{m/s}+s\Delta\big).
~~~

Increasing $C$ and absorbing as above proves (4). Integrate the second bound with $ds/s$ from $Cd$ to $n$. The part below $Cd$ in (2) costs $O(d)$ and the integral is $O(\mathcal E(\nu)+n\Delta)$ by (3). This proves (2).

## Controlling all the earlier Poisson kernels

For any nonempty subset $I$ of off-circle roots with $`T_i\le s`$ on $I$,

~~~math
                  \sup_x\sum_{i\in I}P_i(x)\ll s .                   \tag{5}
~~~

To prove this fix $x$ and put $`w_i=1-|a_i|`$, with $`\theta_i`$ the argument of $`a_i`$ in turns. Choose $j\in I$ minimizing $`r=w_j+\|x-\theta_j\|`$, where $`\|\cdot\|`$ denotes distance modulo one. Uniformly,

~~~math
                P_i(x)\asymp\frac{w_i}{(w_i+\|x-\theta_i\|)^2}.
~~~

For $`|a_i|\ge1/2`$ this follows by expanding the denominator, and otherwise both sides are comparable to one. In particular the arc about $`\theta_j`$ of radius $`C_0 w_j`$ carries more than half of $`P_j`$ for a sufficiently large absolute $`C_0`$, by integration of the tail. This arc contains a point $y$ with $f(y)\le s$ since $`T_j\le s`$. We have $`\|y-x\|\le(C_0+1)r`$, so for every $i\in I$ the displayed comparison gives $`P_i(x)\ll P_i(y)`$. Summing proves (5).

## Orthogonal geometric rows near each end

Keep the roots with $`T_i\le\sqrt{nd}`$ and let $`b_0`$ count all omitted roots. By (2),

~~~math
                       b_0\ln(n/d)\ll E_G(n-d)+d .                   \tag{6}
~~~

Make two lists of kept points, one for $`|z_i|<1`$ and one for $`|z_i|>1`$. In each list separately order by increasing $`T_i`$ and relabel from one. For this list use the finite Blaschke products and Takenaka–Malmquist functions

~~~math
      B_j(z)=\prod_{i\le j}\frac{z-a_i}{1-\bar a_i z},
      \qquad e_j(z)=B_{j-1}(z)\frac{\sqrt{1-|a_j|^2}}{1-\bar a_j z}.
~~~

Here $`B_0=1`$. The coefficient rows of the $`e_j`$ are orthonormal in $`\ell^2(\mathbb N_0)`$. Multiplication by a Blaschke product preserves the boundary two-norm, the final kernel has norm one by geometric summation, and its inner product against an analytic function evaluates that function at $`a_j`$ up to the normalization. After removing the common factor $`B_{j-1}`$ every later function vanishes there.

For a prefix through $j$ let $`s=\max(1,T_j)`$. For any linear combination $`g(z)=\sum_{k\ge0}g_kz^k`$ of its functions we claim

~~~math
             \sum_{k\ge0}(1+k)^2|g_k|^2
                   \ll s^2\sum_{k\ge0}|g_k|^2 .                     \tag{7}
~~~

Here are details of the derivative estimate. On the unit circle define $`g^*(z)=B_j(z)\overline{g(z)}/z`$. It extends analytically to the disk with the same boundary two-norm. Indeed on the basis element $`e_i`$ the operation gives $`(B_j/B_i)\sqrt{1-|a_i|^2}/(1-\bar a_i z)`$. Thus the rational functions satisfy
$`g(z)=B_j(z)\overline{g^*(1/\bar z)}/z`$ by agreement on the circle.

From (5), $`1/(1-|a_i|)\ll s`$ throughout the prefix by evaluating $`P_i`$ at its peak. Take $R=1+c/s$ with a sufficiently small absolute $c>0$. No pole of the prefix occurs in $`|z|\le R`$, and at $z=R e^{2\pi i x}$ we have

~~~math
  \left|\frac{z-a_i}{1-\bar a_i z}\right|^2
    =1+\frac{(R^2-1)(1-|a_i|^2)}{|1-\bar a_i z|^2}
    \le 1+O\big((R-1)P_i(x)\big).
~~~

Indeed the denominator distance decreases by at most $R-1$, at most half its original size. Multiplication and (5) give $`\sup_{|z|=R}|B_j(z)|\ll1`$. The rational identity and Parseval on the circles of radii $R$ and $1/R$ give $`\sum_k R^{2k}|g_k|^2\ll\sum_k|g_k|^2`$. Since $1+k\ll s R^k$, this proves (7).

For the inner list truncate the coefficient rows to positions $0,\ldots,n-1$. For the outer list truncate and then reverse those positions. All these rows belong to the complex row space of $`V_n`$. Indeed each $`e_j`$ is a proper rational function with denominators from the prefix. Partial fractions give coefficient sequences of the form $`k\mapsto p(k)\bar a_i^k`$, where the degree of $p$ is less than the multiplicity of $`a_i`$ in the prefix. At the left end $`\bar a_i=z_i`$. At the right end reversal changes $`z_i^{-k}`$ into a constant times $`z_i^k`$ and preserves the polynomial degree. Such rows are combinations of evaluations and derivatives of order below the root multiplicity, all of which factor through reduction modulo $G$.

The Gram matrix of the combined finite rows is bounded below by an absolute positive multiple of the identity. To see this, apply (7) to each full list with $s\le\sqrt{nd}$. A combination with coefficient vector of norm $a$ in that orthonormal list has norm at most $O(\sqrt{d/n})a$ in positions $k\ge\lfloor n/2\rfloor$ before reversal. If each list is first restricted to its own half, the two outputs have disjoint supports and preserve the input norms up to a relative $O(d/n)$. Restoring the discarded positions within the word changes the combined vector by at most $O(\sqrt{d/n})$ times the combined input norm. This proves the lower bound for $n/d$ sufficiently large.

## Weighted minors

Complete the finite rows to a basis of the row space of $`V_n`$ by adjoining $`b_0`$ orthonormal rows perpendicular to them. Write $U$ for the resulting matrix. We have $`\det(UU^*)\ge e^{-O(d)}`$. Changing the row basis multiplies every maximal minor by the same factor, so

~~~math
                Z_G(n)e^{-F_G(n)}
                 =\frac{\sum_{|I|=d}|\det U_I|}{\det(UU^*)^{1/2}} .
~~~

Give column $k$ weight $`w_k=(1+\min(k,n-1-k)/d)^{-2}`$. By Cauchy–Schwarz and Cauchy–Binet,

~~~math
 \left(\sum_{|I|=d}|\det U_I|\right)^2
    \le \frac{(\sum_k w_k)^d}{d!}
              \det\big(U\,\mathrm{diag}(1/w_k)\,U^*\big).
~~~

The prefactor is at most $e^{O(d)}$ since $`\sum_k w_k\ll d`$. Apply Hadamard to the determinant. Each kept row indexed by $i$ has weighted norm at most $`O(1+T_i/d)`$ by (7) for its own prefix, measuring distance from its chosen end. Each added row has weighted norm at most $1+n/d$. Consequently

~~~math
   \ln Z_G(n)-F_G(n)
       \ll d+\sum_{i\ \mathrm{kept}}\ln(1+T_i/d)+b_0\ln(1+n/d)
       \ll E_G(n-d)+d
~~~

by (2) and (6). This proves (1).
