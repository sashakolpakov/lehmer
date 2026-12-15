# The first Gram ratio below two in a five-term prime family

For each prime $`q\ge7`$ take

~~~math
 Q_q(X)=1-X^{q-1}-X^q-X^{q+1}+X^{2q},\qquad d=2q.
~~~

Write $`\Delta_k`$ for the Gram determinant of the first $`k`$ shifts of $`Q_q`$, set $`\Delta_0=1`$, and put $`R_k=\Delta_k/\Delta_{k-1}`$. The first index $`K_q`$ at which $`R_k\le2`$ is

~~~math
                         K_q=6q-8=3d-8\qquad(q\ge31).
~~~

The seven earlier first indices are as follows. Both inequalities on either side of every crossing are strict.

| $`q`$ | 7 | 11 | 13 | 17 | 19 | 23 | 29 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $`K_q`$ | 46 | 55 | 77 | 93 | 113 | 129 | 167 |

These are irreducible reciprocal polynomials with a unique conjugate of largest modulus, hence no quotient of distinct conjugates is a root of unity. Their measures converge to a constant $`M_*`$ strictly between one and the plastic number. In particular they are an infinite family within the determinant problem. The ratio at its prescribed index $`d^2`$ converges to $`M_*^2<2`$. At widths $`k\sim t q`$ for fixed nonintegral $`t>0`$, the ratios converge to an explicit value depending on $`\lfloor t\rfloor`$. This gives a quantitative obstruction to using the fixed-polynomial limit uniformly in degree. [Irreducibility and limiting measure](../../research/lehmer-mahler-measure/small-reciprocal-measures-with-unbounded-pure-crossing-denominator.md) · [Unique conjugate of largest modulus](../../research/lehmer-mahler-measure/long-power-trace-deficits-with-normalized-discriminant-above-one.md) · [Finite error at the square of the degree](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## What the generating coefficients do at linear width

Use probability Haar measure on each copy of the circle and the corresponding $`L^2`$ norm. For a polynomial $`Q`$ the Gram projection formula gives

~~~math
 R_k(Q)=\min\{\|QB\|_2^2:\deg B\lt k,\ B(0)=1\}.
~~~

Indeed one projects the first shift on the span of the next $`k-1`$ shifts. In particular the ratios decrease with $`k`$. Write $`F(z,w)=1-(1+z+z^{-1})w+w^2`$ and $`F_z(w)=F(z,w)`$, so $`Q_q(X)=F(X,X^q)`$. Its bivariate Mahler measure is $`M_*`$.

Let $`L\ge0`$ be a fixed integer. Whenever both $`k-Lq`$ and $`(L+1)q-k`$ tend to $`+\infty`$ as $`q`$ tends to infinity,

~~~math
 R_k(Q_q)\longrightarrow E_L=
    \exp\!\int_{|z|=1}\log R_{L+1}(F_z)\,dz_{\rm Haar}.                 \tag{1}
~~~

Moreover the deviation has order $`1/(L+1)`$, with explicit bounds

~~~math
 \left(1+\frac1{L+2}\right)^{2/3}
 \le\frac{E_L}{M_*^2}\le 1+\frac9{\lfloor L/2\rfloor+1}.                \tag{2}
~~~

For the lower direction of (1), take an extremizing $`B_q`$. Its coefficients have bounded square sum uniformly in $`q`$ at fixed $`L`$. Indeed $`Q_q=1-W_q`$ where $`W_q`$ has coefficient length four and begins in degree $`q-1`$. The reciprocal expansion $`1+W_q+W_q^2+\cdots`$, truncated at degree $`k-1`$, has coefficient length bounded in terms of $`L`$ alone. Recovering the first $`k`$ entries of $`B_q`$ by convolution with $`Q_q B_q`$ proves the bound, since the competitor $`B=1`$ has energy five.

Index each coefficient by $`j=lq+r`$, taking the representative $`-q/2\le r<q/2`$. Along a subsequence attaining the lower limit, extract a coordinatewise limit on $`\mathbb Z^2`$. Its square sum is finite, and it represents $`B(z,w)=\sum_{l=0}^L b_l(z)w^l`$. At each fixed $`r`$, the two conditions on $`k`$ rule out $`l=L+1`$ and admit $`l=L`$ for all large $`q`$. At $`l=0`$ only $`r\ge0`$ is admitted and $`b_0(0)=1`$. Thus $`b_0`$ is in the Hardy space $`H^2`$ and the other $`b_l`$ are in $`L^2`$ of the circle. At every fixed pair $`(l,r)`$ the corresponding coefficient of $`Q_q B_q`$ tends to that of $`FB`$, because multiplication uses only the five fixed shifts. Fatou's lemma gives $`\liminf R_k\ge\|FB\|_2^2`$.

Conversely, for any choice of trigonometric polynomials $`b_l`$, with $`b_0`$ analytic and $`b_0(0)=1`$, the same coefficient array gives an allowed univariate $`B_q`$ for every sufficiently large $`q`$. Distinct pairs in the fixed support of $`FB`$ give distinct univariate indices and hence the two norms agree. Trigonometric polynomial approximation in $`L^2`$ and the boundedness of $`F`$ extend the upper estimate to the infimum over the full space just described.

For a prescribed $`b_0`$, minimization at each $`z`$ in the remaining $`w`$ coefficients gives energy $`W(z)|b_0(z)|^2`$, where $`W(z)=R_{L+1}(F_z)`$. The minimizing coefficients for constant one depend continuously on $`z`$ by inversion of their finite positive definite Gram matrix, including when $`F_z`$ has a root on the circle. Multiplying them by $`b_0`$ therefore gives permissible $`L^2`$ coefficients. The positive continuous weight $`W`$ is bounded above and below. Jensen gives $`\int W|b_0|^2\ge\exp\int\log W`$. Equality is attained by the outer analytic function with boundary modulus squared $`E_L/W`$ and value one at zero, obtained by exponentiating the analytic Poisson integral of half its logarithm. This proves (1).

For $`z=e^{i\theta}`$ with $`|1+2\cos\theta|\le2`$, a set of circle mass $`2/3`$, both zeros of $`F_z`$ have modulus one. Any product $`F_z U`$ with $`U(0)=1`$, $`\deg U\le L`$, has constant term one and vanishes at a unit root. Evaluating there and applying Cauchy–Schwarz to its at most $`L+2`$ remaining coefficients bounds its energy below by $`1+1/(L+2)`$. Elsewhere Jensen bounds the energy below by $`M(F_z)^2`$. Integrating the log gives the lower bound of (2).

For the upper bound, reflect the two factors on the circle to write $`|F_z(w)|=M(F_z)|(1-\beta_1w)(1-\beta_2w)|`$ with $`|\beta_j|\le1`$. For $`N=\lfloor L/2\rfloor`$, multiply each factor by $`\sum_{h=0}^N(1-h/(N+1))\beta_j^h w^h`$. The result for each factor equals one plus a polynomial of zero constant coefficient, supremum norm at most one, and square norm at most $`1/(N+1)`$ by Parseval. After multiplying, the three nonconstant remainders together have norm at most $`3/\sqrt{N+1}`$ and are orthogonal to one. This gives the upper bound on each circle and proves (2). By monotonicity, even an arbitrary choice of widths $`k\le C d`$ with fixed $`C`$ leaves a positive asymptotic separation from $`M_*^2`$ on this family.

## Where the asymptotic transition occurs

In (1) the measures needed at $`L=5,6`$ are ratios of ordinary univariate measures. Let $`D_j(a)`$ be the determinant of the $`j`$ by $`j`$ matrix with diagonal $`a^2+2`$, first off-diagonals $`-2a`$, second off-diagonals one and other entries zero. Set $`T_j(z)=z^{2j}D_j(1+z+z^{-1})`$, a monic reciprocal integer polynomial of degree $`4j`$. Then $`E_L=M(T_{L+1})/M(T_L)`$. Numerically these give $`E_5=2.002653465146\ldots`$ and $`E_6=1.950917425049\ldots`$. Here is a self-contained PARI/GP check of the strict inequalities $`E_5>2>E_6`$.

~~~gp
T(n) = {
  my(D = matdet(matrix(n,n,i,j, if(i==j, y^2+2, if(abs(i-j)==1, -2*y, abs(i-j)==2)))));
  numerator(x^(2*n)*subst(D,y,1+x+1/x))
}
square_roots(P) = {
  my(d = poldegree(P));
  my(E = sum(j=0,d\2,polcoef(P,2*j)*x^j));
  my(O = sum(j=0,(d-1)\2,polcoef(P,2*j+1)*x^j));
  E^2-x*O^2
}
graeffe_height(j) = {
  my(P=T(j));
  for(h=1,14,P=square_roots(P));
  vecmax(abs(Vec(P)))
}
height5=graeffe_height(5); height6=graeffe_height(6); height7=graeffe_height(7);
if (height6<=2^(16384+24)*21*height5, error("lower comparison"));
if (29*2^24*height7>=2^16384*height6, error("upper comparison"));
~~~

The transform squares every root, hence raises the measure to the power $`2^{14}=16384`$ after the fourteen steps. For degree $`D`$ and maximum coefficient magnitude $`h`$, the measure lies between $`h/2^D`$ and $`(D+1)h`$. These are the bounds in the two integer comparisons. Thus (1) already implies $`K_q/q\to6`$. In fact $`K_q-6q`$ stays bounded. If that difference tended to $`+\infty`$ along a subsequence, an index halfway from $`6q`$ to $`K_q`$ would have limiting ratio $`E_6<2`$ despite preceding the first crossing. A difference tending to $`-\infty`$ contradicts $`E_5>2`$ in the same way. The exact bounded offset requires the next calculation.

## Certificates for the two consecutive indices

For $`q\ge263`$ the certificate applies to every integer $`q`$. Put $`k=6q+s`$ with $`s=-9`$ or $`s=-8`$. Take two-index integer coefficients $`b_{l,r}`$ supported on $`0\le l\le6`$, $`|r|\le128`$, with $`r\ge0`$ at $`l=0`$ and $`r<s`$ at $`l=6`$. The constant is $`b_{0,0}=S=2^{48}`$. Form $`Y=Fb`$, $`A=\sum_{l,r}|Y_{l,r}|^2`$, and let $`D=F^*Y`$ denote the integer correlations, where the adjoint reverses both indices. All indices of $`D`$ have $`|r|\le130`$. Distinct such pairs map to distinct exponents $`lq+r`$ for $`q\ge263`$. Among them $`0\le lq+r<k`$ holds exactly in lanes $`1,\ldots,5`$, in lane zero at $`r\ge0`$, or in lane six at $`r<s`$. This identifies precisely which correlations a competing univariate polynomial can see.

At $`s=-8`$ the verifier constructs an array with $`A<2S^2`$. Dividing $`b`$ by $`S`$ gives a valid constant-one competitor at width $`k`$ and proves $`R_k<2`$. At $`s=-9`$ let $`E^2`$ be the sum of squares of the admitted entries of $`D`$ other than the constant entry. The verifier gives

~~~math
                D_{0,0}-2000\left(\lfloor E\rfloor+1\right)
                       >\lfloor\sqrt{2A}\rfloor+1.
~~~

Suppose a constant-one competitor $`B`$ of degree less than $`k`$ had energy $`\|Q_q B\|_2^2\le2`$. The first $`k`$ coefficients of $`Q_q^{-1}`$ come from $`\sum_{j=0}^5(1-Q_q)^j`$, since $`6(q-1)\ge k`$. Convolution gives $`\|B\|_2\le\sqrt2\sum_{j=0}^5 4^j<2000`$. Pairing its product with $`Y`$ now gives $`\sqrt{2A}\ge |\langle Q_q B,Y\rangle|\ge D_{0,0}-2000 E`$, a contradiction. Hence $`R_{6q-9}>2>R_{6q-8}`$. The real minimizer suffices since the Gram matrix is real and positive definite.

Run the following single command in this directory. A banded floating-point solve proposes dyadic coefficients, after which the verifier evaluates both certificates by exact integer convolution and integer square roots. For every prime $`7\le q<263`$ it proposes the crossing by Levinson recursion and checks its two consecutive indices directly with the same integer inequalities in one variable. The finite run checks all 52 smaller primes and the seven displayed exceptions. It also verifies the same formula at every integer from 36 through 262, so the crossing formula itself holds at every integer $`q\ge36`$, independently of irreducibility. [Python verifier](verify_five_term_first_gram_crossing.py)

~~~sh
python3 verify_five_term_first_gram_crossing.py
~~~

The result determines the degree-dependent truncation exactly for this family and threshold. The finite-search question for all reciprocal polynomials at a uniform margin above one remains open.
