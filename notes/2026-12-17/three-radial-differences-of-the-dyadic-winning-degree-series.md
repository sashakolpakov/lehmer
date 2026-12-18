# Three radial differences of the dyadic winning-degree series

Let $`P`$ range over the minimal polynomials of nontorsion algebraic units, put $`h=\inf_P\ln M(P)`$, and write $`P^{[n]}`$ for the monic polynomial whose roots are the $`n`$th powers of the roots of $`P`$, with multiplicity. Write $`\|\cdot\|_1`$ for the sum of the absolute coefficients. Define the integer score and the least degree achieving it by

~~~math
G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1,\qquad
t_n=\min\{\deg P:2^{\deg P}\|P^{[n]}\|_1=G_n\}.
~~~

The generating function $`D(q)=\sum_{j\ge0}t_{2^j}q^j`$ converges absolutely at $`q=1/2`$. Put $`F(s)=D(e^{-s}/2)`$ for $`s\ge0`$. Its third differences at the boundary and in the interior are

~~~math
\Phi(s)=F(0)-3F(s)+3F(2s)-F(3s),\qquad
\Psi(s)=F(s)-3F(2s)+3F(3s)-F(4s).
~~~

**Theorem.** If $`h=0`$, then with $`c_*=9/(16(\ln2)^4)`$ one has

~~~math
\liminf_{s\downarrow0}\frac{\Phi(s)}{s^3(\ln(1/s))^4}\ge c_*,\qquad
\limsup_{m\to\infty}\frac{\Psi(2^{-m})}{2^{-3m}(m\ln2)^4}\ge c_*.
~~~

Thus a strict upper bound below $`c_*`$ for either of these limits proves a positive gap. The second test uses only interior values of the convergent series. The first test also applies if $`F`$ agrees to error $`o(s^3(\ln(1/s))^4)`$ with a function three times continuously differentiable at zero. A modular form regular in the nome at $`q=1/2`$ supplies such a smooth comparison function. Establishing this approximation for the actual winning degrees is open. The conclusion $`h>0`$ allows values below the degree-ten benchmark.

## The positive tail and its third difference

Put $`\gamma_n=\ln(G_n)/n`$, $`b_j=2^{-j}t_{2^j}`$, and $`T_k=\sum_{j>k}b_j`$. The coefficient inequalities for root squaring give

~~~math
\frac{t_n\ln2}{2n}\le\gamma_n-\gamma_{2n}\le\frac{3t_{2n}\ln2}{2n},\qquad
\gamma_n\longrightarrow h.
~~~

Summing the lower bound gives $`\sum_{j\ge0}b_j\le 2(\gamma_1-h)/\ln2`$, which proves absolute convergence at the boundary. Summing the upper bound from $`n=2^k`$ gives $`\gamma_{2^k}-h\le3\ln(2)T_k`$. [Graeffe inequalities and telescoping proof](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-change-between-two-consecutive-graeffe-transforms)

Every winner at $`n`$ has degree $`O(n)`$, by comparison with the score of any fixed polynomial. Its log measure is at most $`\gamma_n`$. Louboutin's asymptotic degree bound gives $`\ln M(P)\ge (9/4-o(1))(\ln\ln d/\ln d)^3`$ as $`d=\deg P\to\infty`$. The expression in parentheses decreases for large $`d`$, and log measure has a positive lower bound in each bounded range of degrees. If $`h=0`$, these facts give

~~~math
T_k\ge \frac{\gamma_{2^k}}{3\ln2}
\ge \left(\frac{3}{4(\ln2)^4}-o(1)\right)\frac{(\ln k)^3}{k^3}.
~~~

Voutier's explicit degree bound with coefficient $`1/4`$ gives the same argument with $`c_*=1/(16(\ln2)^4)`$. [Voutier's theorem and his account of Louboutin's bound](https://arxiv.org/pdf/1211.3110#page=2)

For fixed $`0<\delta<1`$, put $`N=\lfloor\delta/s\rfloor`$ and $`a_\delta=(1-e^{-\delta})/\delta`$. Concavity and monotonicity give $`1-e^{-js}\ge a_\delta s\min(j,N)`$. Positivity and summation by parts now yield

~~~math
\Phi(s)=\sum_{j\ge0}b_j(1-e^{-js})^3
\ge a_\delta^3s^3\sum_{k=0}^{N-1}((k+1)^3-k^3)T_k.
~~~

Since $`\sum_{2\le k<N}(\ln k)^3/k\sim(\ln N)^4/4`$, division by $`s^3(\ln(1/s))^4`$ gives a lower limit of at least $`a_\delta^3c_*`$. Send $`\delta\downarrow0`$. The same positivity gives a bound at a single scale. For $`w_k=(1-e^{-(k+1)s})^3-(1-e^{-ks})^3`$ one has $`\Phi(s)=\sum_{k\ge0}w_k T_k`$. At every $`s>0`$ and integer $`K\ge0`$ it follows that

~~~math
h\ge\frac{\sum_{k=0}^K w_k\gamma_{2^k}-3\ln(2)\Phi(s)}{\sum_{k=0}^K w_k}.
~~~

An upper bound for the full difference $`\Phi(s)`$ therefore gives a certificate whenever the numerator is positive.

## Four interior values suffice

Set $`J(s)=\sum_{j\ge1}j^3b_j e^{-js}`$ for $`s>0`$. Integrating the exponential term by term with nonnegative coefficients gives

~~~math
\Phi(s)=\int_{[0,s]^3}J(u+v+w)\,du\,dv\,dw,\qquad
\Psi(s)=\int_{[0,s]^3}J(s+u+v+w)\,du\,dv\,dw\ge s^3J(4s).
~~~

Let $`B`$ be the dyadic upper limit in the theorem, and assume $`B<\infty`$. The second inequality bounds $`J(4\cdot2^{-m})\le(B+o(1))(m\ln2)^4`$. Monotonicity of $`J`$ extends this to $`J(v)\le(B+o(1))(\ln(1/v))^4`$ as $`v\downarrow0`$. In the first integral, rescale to the unit cube and divide by $`s^3(\ln(1/s))^4`$. The average of $`(\ln(1/(s(u+v+w)))/\ln(1/s))^4`$ on this cube tends to one by dominated convergence, since $`|\ln(u+v+w)|^4`$ is integrable there. Consequently the upper limit for $`\Phi`$ is at most $`B`$. This proves the second assertion.

If $`h=0`$, the first bound precludes a $`C^3`$ continuation at $`s=0`$, since the third difference of a $`C^3`$ function is $`O(s^3)`$. A meromorphic continuation of $`D`$ across $`q=1/2`$ would be regular there because its radial limit is finite. If the infimum is attained by a polynomial of degree $`d`$, testing that polynomial gives $`G_n\le 2^{2d}e^{nh}`$, whereas each winner costs at least $`2^{t_n}e^{nh}`$. Thus $`t_n\le2d`$ for all $`n`$ and $`D`$ is holomorphic throughout $`|q|<1`$.
