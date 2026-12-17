# A quadratic gap test using only dyadic Fourier coefficients

Write $`H_P=\ln M(P)`$ and let $`g_m`$ minimize $`\ln(2^{\deg P}\|P^{[m]}\|_1)`$ over minimal polynomials of nontorsion algebraic units. The transform raises each root to its $`m`$th power with multiplicity. The norm sums the absolute coefficients. Let $`h=\inf_P H_P`$ and $`L=\ln2`$. At powers of two the Fourier coefficients of the doubling difference have the simple form $`b_{2^j}=2g_{2^j}-g_{2^{j+1}}`$. Define

~~~math
 s_j=2^{-j}g_{2^j},\qquad e_j=2^{-j}b_{2^j},\qquad
 Q(J)=\sum_{j=3}^J e_j^2
          \left(\frac{jL}{\ln(jL)}\right)^7,\qquad
 B_2=\left(\frac{27}{2}\right)^2\ln2 .
~~~

**Theorem.** If the infimum is zero, then $`\limsup_{J\to\infty}Q(J)/\ln\ln J\ge B_2`$. If this upper limit is finite and the infimum is zero, the lower limit is also at least $`B_2`$. A strict upper limit below $`B_2`$ therefore proves a positive gap. The test permits a diverging sum and uses only the $`J-2`$ coefficients at $`8,16,\ldots,2^J`$. For any fixed $`\epsilon\in(0,B_2)`$ one has the finite bound

~~~math
 \ln\ln(e^e+1/s_{J+1})\le C_\epsilon+\frac{Q(J)}{B_2-\epsilon}.
 \tag{1}
~~~

The upper estimate on $`Q(J)`$ needed for a gap remains open. The constant is sharp for the existing abstract integer-score model consistent with Louboutin's degree bound, as verified below. [Dyadic coefficient identity](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md#one-inequality-on-a-dyadic-sequence) · [Quadratic moment across all indices](the-critical-quadratic-moment-of-the-unrestricted-score-coefficients.md)

## The exact tails

Root squaring gives $`e_j\ge0`$. Testing an arbitrary polynomial of degree $`d`$ and log measure $`H`$ gives $`2^j h\le g_{2^j}\le 2^j H+2dL`$, so $`s_j\to h`$. A minimizing degree is $`O(2^j)`$ by comparison with a fixed polynomial. Louboutin's height bound in large degree and finiteness at bounded degree give

~~~math
 s_j\ge(c-o(1))(\ln j/j)^3,\qquad c=\frac{9}{4L^3}.
~~~

Since $`e_j=2(s_j-s_{j+1})`$, the finite tail from $`k`$ through $`J`$ equals $`2(s_k-s_{J+1})`$. [Asymptotic degree bound, Smyth §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

Put $`w_j=(jL/\ln(jL))^7`$ and $`\phi(t)=t^3/(\ln t)^4`$ at sufficiently large $`t`$. Take $`S=\lfloor s_{J+1}^{-1/3}\rfloor`$. Bounded $`S`$ contributes to the constant in (1), and the height bound gives $`S\le J`$ for large $`S`$. Summation by parts against $`\phi(\min(j,S))`$ and the finite tail identity give

~~~math
 \sum_{j=j_0}^J e_j\phi(\min(j,S))\ge (6c-o(1))\ln\ln S .
~~~

Indeed $`\phi(k)-\phi(k-1)\sim3k^2/(\ln k)^4`$, and the terminal loss is at most $`2s_{J+1}\phi(S)=O(1)`$. The squared dual norm satisfies

~~~math
 \sum_{j=j_0}^J\frac{\phi(\min(j,S))^2}{w_j}
       =(L^{-7}+o(1))\ln\ln S .
~~~

The summands through $`S`$ are asymptotic to $`L^{-7}/(j\ln j)`$, and the sum beyond $`S`$ is $`O(1/\ln S)`$ by the integral test. Cauchy–Schwarz yields $`Q(J)\ge(36c^2 L^7-o(1))\ln\ln S`$. Since $`36c^2L^7=B_2`$, this proves (1).

For the gap threshold assume $`Q(J)=O(\ln\ln J)`$ and $`h=0`$. By Cauchy–Schwarz on successive dyadic blocks $`[D,2D)`$ beyond $`J`$, the identity $`2s_J=\sum_{j\ge J}e_j`$ gives $`s_J\ll J^{-3}(\ln J)^{7/2}\sqrt{\ln\ln J}`$. Indeed the sum of $`w_j^{-1}`$ on each block costs $`O(D^{-6}(\ln D)^7)`$ and its energy costs $`O(\ln\ln(2D))`$. Consequently $`\ln\ln(1/s_J)=\ln\ln J+O(1)`$ using also the height lower bound. Now (1) and $`\epsilon\downarrow0`$ prove the lower-limit assertion, and hence the upper-limit alternative.

## A cutoff shorter than the natural binary width

Let $`n=\lceil\log_2p\rceil`$ and let $`x`$ have order at least $`n`$ in the prime field. Put $`Y=|\{\sum_{i=0}^{n-1}\varepsilon_i x^i:\varepsilon_i\in\{0,1\}\}|`$ and $`g=(\ln Y)/n`$. On any sequence with $`g\to0`$, for each fixed $`0\le\alpha<1`$,

~~~math
 \liminf \frac{Q(\lfloor\log_2(ng^\alpha)\rfloor)}
                    {\ln\ln(1/g)}\ \ge B_2 .
 \tag{2}
~~~

The finite-field inverse supplies a nontorsion unit of degree $`d=O(ng)`$ and log measure $`H=O(g)`$ at this same input. Set $`J=\lfloor\log_2(ng^\alpha)\rfloor`$. It tends to infinity since $`Y\ge2`$ and $`ng^\alpha\ge(\ln2)^\alpha n^{1-\alpha}`$. Testing that unit gives $`s_{J+1}\le H+2dL/2^{J+1}=O(g^{1-\alpha})`$. Apply (1) and then let $`\epsilon`$ decrease. For $`\alpha=1/2`$ the largest Fourier index used is at most $`\sqrt{n\ln Y}`$. [Simultaneous measure and degree at a slow prime-field input](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

For example, an upper bound $`Q(\lfloor\log_2 n\rfloor)\le(\beta B_2+o(1))\ln\ln\ln n`$ along some widths, with $`0<\beta<1`$, forces $`g\ge\exp(-(\ln\ln n)^{\beta+o(1)})`$ for every eligible multiplier there. Inequality (1) gives this first with any fixed exponent greater than $`\beta`$, then a diagonal limit gives the assertion.

## Sharpness within the abstract score model

The previously constructed abstract family has integer scores with any prescribed finite initial segment and, at large $`m`$, log scores $`g_m=F(m)+O(1)`$, where $`F(m)=a m(\ln\ln m/\ln m)^3`$ with $`a=9/4`$. Its assigned heights tend to zero. Thus $`s_j=a(\ln(jL)/(jL))^3+O(2^{-j})`$. Taking a unit difference of this explicit smooth function of $`j`$ gives

~~~math
 e_j\sim\frac{6a}{L^3}\frac{(\ln j)^3}{j^4},\qquad
 e_j^2w_j\sim\frac{36a^2 L}{j\ln j}.
~~~

It follows that $`Q(J)\sim B_2\ln\ln J`$ in that model. Improving the threshold for genuine polynomials requires more of their arithmetic than the degree bound and powering inequalities shared by that construction. [Abstract family and prefix preservation](degree-windows-and-sharpness-of-the-two-radius-eisenstein-criterion.md)
