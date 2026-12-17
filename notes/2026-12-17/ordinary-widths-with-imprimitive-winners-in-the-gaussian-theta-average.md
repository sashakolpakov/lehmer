# Ordinary widths with imprimitive winners in the Gaussian theta average

For the minimal polynomial $`P`$ of a nontorsion unit $`\alpha`$, put $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`L=\ln2`$. Raise all roots to their $`m`$th powers with multiplicity to form $`P^{[m]}`$. Write

~~~math
 g_m=\min_P(d_PL+\ln\|P^{[m]}\|_1),\qquad
 u_m=2g_m-g_{2m},\qquad r(x)=\min_P(H_P+d_PL/x).
~~~

Use primes on $`g_m,u_m`$ to denote restriction to units primitive in $`\mathcal O_K^\times/\mu(K)`$ for their own field $`K=\mathbb Q(\alpha)`$. Write $`\mathcal B`$ for the integers $`k\ge0`$ such that **some ordinary integer width** $`2^k\le m<2^{k+1}`$ has an imprimitive winner, including a tie.

**Theorem.** For integers $`0\le a\le b`$,

~~~math
 |\mathcal B\cap[a,b]|\le \frac1L\ln
 \frac{\displaystyle\prod_{i=0}^2 r(2^{a-1+i})}
      {\displaystyle\prod_{i=0}^2 r(2^{b+i})}.                         \tag{1}
~~~

In particular $`|\mathcal B\cap[0,J]|\le(9/L)\ln(J/\ln J)+O(1)`$. Thus outside these few dyadic intervals, every winner at every integer width is primitive.

Let $`A(X)=X^{-1}\sum_{m\ge1}u_m W(m/X)`$ be the Gaussian theta average, and let $`A'(X)`$ use $`u'_m`$ with the same kernel. Here the prime marks the restricted class. The kernel is $`W(z)=-(d/dz)\vartheta_4(0,e^{-\pi^2/z^2})`$. There are absolute constants $`c,C>0`$ and a set $`\mathcal S`$ of nonnegative integers with

~~~math
 |\mathcal S\cap[0,J]|\le C\ln^2(J+2),\qquad
 |A(2^j)-A'(2^j)|\le C e^{-c j^2}\quad(j\notin\mathcal S).             \tag{2}
~~~

The same set works for every $`J`$. The exclusion and the estimate apply at every possible value of $`h=\inf_P H_P`$. [Theta transform and kernel tails](a-positive-theta-transform-of-the-actual-hecke-error.md#theta-reciprocity-and-positivity) · [Primitive units and dyadic score comparison](how-often-an-imprimitive-unit-can-win-at-a-dyadic-width.md)

## One winner controls the interval

The log score of $`P`$ is between $`mH_P+d_PL`$ and $`mH_P+2d_PL`$, so $`r(m)\le g_m/m\le r(m/2)`$. The function $`r`$ is positive and decreasing. If an imprimitive unit wins at $`m`$, write it as $`\zeta\beta^e`$ with $`e\ge2`$, $`\zeta\in\mu(K)`$ and $`\beta`$ a unit in $`K`$. If the winner has degree $`d`$ and log measure $`H`$, then $`\deg\beta\le d`$ and $`\ln M(\beta)\le H/e`$ by the absolute height formula. In particular

~~~math
 r(2m)\le H/2+dL/(2m)\le g_m/(2m)\le r(m/2)/2.
~~~

By monotonicity, a bad interval at $`k`$ therefore satisfies $`r(2^{k+2})\le r(2^{k-1})/2`$. Every such interval contributes at least $`L`$ to the sum of the nonnegative logarithms $`\ln(r(2^{k-1})/r(2^{k+2}))`$. Telescoping gives (1), including intervals of fewer than three indices, where common factors cancel. Testing a fixed unit shows that the degree of an $`r(x)`$-minimizer is $`O(x)`$ for $`x\ge1`$. Louboutin's degree bound and bounded-degree finiteness give $`r(2^j)\gg(\ln j/j)^3`$ at large $`j`$. This proves the global count. [Degree lower bound in Smyth, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## Gaussian tails and the exceptional scales

The two theta expansions imply $`0<W(z)\le C\exp(-c(z^2+z^{-2}))`$ for $`z>0`$. Both $`u_m`$ and $`u'_m`$ are $`O(m)`$ by testing fixed competitors. A fixed primitive competitor exists by taking a primitive representative of a nonzero unit class in a number field. Such a representative is primitive in its own field as well.

Put $`w_j=\lceil\log_2(j+2)\rceil`$. Include $`j`$ in $`\mathcal S`$ when some $`k\in\mathcal B`$ has $`|k-j|\le w_j+2`$. For $`j\le J`$ this tests only $`k\le J+w_J+2`$, and each such $`k`$ accounts for at most $`2w_J+5`$ indices. Equation (1) gives the count in (2).

If $`j\notin\mathcal S`$, set $`X=2^j`$ and $`B=2^{w_j}`$. At every ordinary width with $`B^{-1}\le m/X\le B`$, both $`m`$ and $`2m`$ lie in intervals free of imprimitive winners. Consequently $`u_m=u'_m`$ throughout this range. Outside it the Gaussian bound gives

~~~math
 |A(X)-A'(X)|
 \le \frac{C}X e^{-cB^2/2}
      \sum_{m\ge1}m e^{-c(m/X)^2/2}
 \le C' X e^{-cB^2/2}.
~~~

The last sum is $`O(X^2)`$ uniformly for $`X\ge1`$ by comparison with the Gaussian integral or by summing over intervals of length $`X`$. Since $`B\ge j+2`$, absorbing $`X=2^j`$ proves (2).

For any fixed $`p>0`$, one can instead obtain $`|A(2^j)-A'(2^j)|\ll_p 2^j/(j+2)^p`$ with only $`O_p(\ln(J+2)\ln\ln(J+3))`$ exceptions through $`J`$. Use $`w_j=\lceil\tfrac12\log_2\ln(j+3)\rceil+C_p`$ with a sufficiently large integer $`C_p`$. This includes the comparison at the scale $`X/(\ln X)^4`$. An upper bound at that scale for the primitive average itself remains open.

If $`h>0`$, even an unattained infimum gives eventual equality $`g'_m=g_m`$ at all ordinary widths. An imprimitive winner would have $`H\ge2h`$, while every winner has $`H\le g_m/m\to h`$. In this case the Gaussian transform gives the last ordinary width modified by the restriction. If $`M`$ is the largest $`m`$ with $`\Delta_m=g'_m-g_m>0`$, then

~~~math
 A'(X)-A(X)\sim\frac{8\pi^2\Delta_M}{M^3}X^2e^{-\pi^2 X^2/M^2}
 \qquad (X\to\infty).
~~~

Indeed $`u'_m-u_m=2\Delta_m-\Delta_{2m}`$ has finite support and its last coefficient is $`2\Delta_M`$. The expansion $`W(z)\sim4\pi^2z^{-3}e^{-\pi^2/z^2}`$ at zero suppresses every earlier term by an additional exponential factor. If all scores agree the two transforms agree identically.
