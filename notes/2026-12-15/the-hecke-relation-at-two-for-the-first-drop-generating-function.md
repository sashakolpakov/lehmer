# The Hecke relation at two for the first-drop generating function

The parity Lambert series of the minimum Graeffe scores satisfies a coefficientwise one-sided Hecke relation at two. Its error, divided by the odd part of the same series with the normalization below, lies between zero and one. At the degree-ten benchmark it vanishes identically. After a first drop it tends to one, however late the drop occurs. Its second-order term then measures the scale of the first missing parity.

For each monic irreducible polynomial $`P\in\mathbb Z[X]`$ of a nontorsion algebraic unit, let $`P^{[n]}`$ have the $`n`$th powers of the roots, with multiplicity. Let $`G_n`$ be the minimum of $`2^{\deg P}\sum_j|[X^j]P^{[n]}|`$. A first drop means a strict improvement on the score of the degree-ten Lehmer polynomial at a dyadic width at least 64. Put

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad S=\{m\ge1:c_m=1\},\qquad
 L(q)=\frac54+\sum_{m\in S}\frac{m q^m}{1-q^m},\quad |q|<1 .
~~~

The arithmetic inputs are $`c_1=1`$, $`c_{hm}\le c_m`$, and the following alternatives. Without a first drop, $`S=\{m:31\nmid m\}`$. Otherwise let $`M`$ be its first missing index prime to 31, and set $`b=(17/6)^{1/6}<6/5`$. Then $`S`$ contains every positive integer below $`M`$ prime to 31 and is contained among the positive integers below $`bM`$ prime to 31. The score width corresponding to $`M`$ is $`64M^6`$. [Divisibility of the actual parities](a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Transition interval](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For $`f(q)=\sum a_nq^n`$ use the weight-two Hecke formula $`[q^n]T_2f=a_{2n}+2a_{n/2}`$, where a noninteger subscript gives zero. Its constant term is $`3a_0`$. This formula defines an operator on the series before any modularity assumption. Define, for $`q=e^{-t}`$ and $`t>0`$,

~~~math
 H(q)=3L(q)-(T_2L)(q),\qquad
 R(t)=\frac{H(e^{-t})}{L(e^{-t})-L(-e^{-t})}.
~~~

At the benchmark $`L=(31E_2(31z)-E_2(z))/24`$, with $`q=e^{2\pi iz}`$. This is a weight-two Eisenstein series on $`\Gamma_0(31)`$, and two is prime to its level. [Eisenstein identity](how-much-of-the-first-drop-series-can-any-fixed-modular-form-capture.md#the-upper-bound-for-an-arbitrary-fixed-form) · [Weight-two Hecke formula](https://www.math.mcgill.ca/darmon/courses/16-17/mf/blog.html)

## The error counts ends of doubling chains

If $`n=2^v u`$ with $`u`$ odd, the divisor formula for $`a_n=[q^n]L`$ gives

~~~math
 [q^n]H=2^{v+1}\sum_{d\mid u}d(c_{2^vd}-c_{2^{v+1}d})\ge0 .
~~~

Indeed $`a_{2n}-a_n`$ adds only the divisors with 2-adic valuation $`v+1`$ and $`a_n-a_{n/2}`$ keeps only those of valuation $`v`$. Thus $`[q^0]H=0`$ and

~~~math
 H(q)=2\sum_{m\in S:\,2m\notin S}m\,\frac{q^m}{1-q^{2m}},
 \qquad L(q)-L(-q)=2\sum_{u\in S:\,u\ {\rm odd}}u\,\frac{q^u}{1-q^{2u}}.
~~~

The second expression is positive for real $`0<q<1`$ since $`1\in S`$. Each odd $`u\in S`$ starts one chain $`u,2u,4u,\ldots`$ in $`S`$. Write $`v_u`$ for its last member, taking $`v_u=\infty`$ if the chain is infinite. Set $`\psi(s)=s/\sinh s`$, $`\psi(0)=1`$, $`\psi(\infty)=0`$. The two formulas become

~~~math
 R(t)=\frac{\sum_{u\in S,\ u\ {\rm odd}}\psi(tv_u)}
            {\sum_{u\in S,\ u\ {\rm odd}}\psi(tu)}.
~~~

The kernel decreases, by the power series for $`\sinh(s)/s`$, so $`0\le R(t)\le1`$. At the benchmark every chain is infinite and $`R(t)=0`$ for all $`t`$. After a drop every chain is finite, and both finite sums tend to the number of odd members as $`t\downarrow0`$. Hence $`R(t)\to1`$. In particular **any independent bound $`R(t_j)\le1-\delta`$ with fixed $`\delta>0`$ on one sequence $`t_j\downarrow0`$ would exclude a first drop**.

The separation already holds at the scale of the first missing parity. After a drop and for every $`0<t\le 1/M`$, the last member of every chain satisfies $`tv_u<b`$. The denominator is at most the number of chains. Since $`(2k+1)!\ge6^k`$, we have $`\psi(s)\ge1-s^2/6`$ on $`[0,6/5]`$. It follows that

~~~math
                         R(t)\ge 19/25>3/4 \qquad(0<t\le 1/M).
~~~

## Sharp bounds throughout the transition scale

For a proposed first missing parity $`M`$, the stated support and divisibility conditions allow an exact optimization without listing any competing polynomials. Telescoping the kernel on each chain gives, after a drop,

~~~math
 1-R(t)=
 \frac{\sum_{m\in S,\ m\ {\rm even}}(\psi(tm/2)-\psi(tm))}
      {\sum_{u\in S,\ u\ {\rm odd}}\psi(tu)} .
~~~

The numerator increases on adding any even member and the denominator increases on adding any odd member. All optional indices are in $`(M,bM)`$ and prime to 31. Since $`b<2`$, every proper divisor of an optional index is already mandatory. The smallest possible $`R(t)`$ under these conditions therefore takes all optional even indices and none of the optional odd ones. The largest takes all optional odd indices and none of the optional even ones. This holds for every $`t>0`$ with the same two extremizing sets.

For $`s>0`$ fixed put $`I(s)=\int_0^s u/\sinh(u)\,du`$. As $`M`$ grows through indices prime to 31, the two extremal values at $`t=s/M`$ tend respectively to

~~~math
 1-\frac{2I(bs/2)-I(bs)}{I(s)},\qquad
 1-\frac{2I(s/2)-I(s)}{I(bs)}.
~~~

Indeed the even and odd indices prime to 31 each have density $`15/31`$ with bounded discrepancy. Their normalized kernel sums are Riemann sums on the two cutoff intervals. Omitting $`M`$ costs $`O(1/M)`$ in each normalized sum. These bounds are sharp for the stated conditions on the bits. Realizing an extremal set by actual minimum scores is a separate question.

In fact the ratio decreases weakly as the parameter grows from zero to the reciprocal cutoff. Write $`y=u/2`$. The numerator kernel equals $`y\operatorname{sech}(y)\tanh(y/2)`$. Both factors $`y\operatorname{sech}(y)`$ and $`\tanh(y/2)`$ increase for $`0<y<1`$, since $`1-y\tanh y>0`$ there. The denominator decreases and every active index satisfies $`tm<b`$ when $`t\le1/M`$.

For example, a sufficiently late drop gives $`R(t)\ge R(1/M)>0.92`$. To see this analytically, $`1-\operatorname{sech} v\le v^2/2`$ follows by integrating $`\operatorname{sech}(v)\tanh(v)\le v`$. Hence $`\psi(u/2)-\psi(u)=\psi(u/2)(1-\operatorname{sech}(u/2))\le u^2/8`$. Also $`I(1)\ge17/18`$ by the bound $`\psi(u)\ge1-u^2/6`$. The limiting upper bound for $`1-R(1/M)`$ is consequently at most $`3b^3/68<0.08`$. This holds throughout the interval up to the reciprocal cutoff. The quadratic term derived below gives the dependence on $`M`$ even closer to the boundary.

## The quadratic term measures the first missing index

In the drop case let $`A`$ be the number of odd members of $`S`$. Expanding $`\psi(s)=1-s^2/6+O(s^4)`$ at zero gives

~~~math
 C=\lim_{t\downarrow0}\frac{1-R(t)}{t^2}
 =\frac{\sum_{u\in S,\ u\ {\rm odd}}(v_u^2-u^2)}{6A}
 =\frac{1}{8A}\sum_{m\in S,\ m\ {\rm even}}m^2 .
~~~

The last equality sums the consecutive differences $`(2j)^2-j^2=3(2j)^2/4`$ on each chain. In particular the constant recovers the following interval for the size of a late drop, with absolute constants in the errors,

~~~math
          \frac{M^2}{24b}-O(M)\ \le\ C\ \le\
                          \frac{b^3M^2}{24}+O(M).
~~~

Both odd and even integers prime to 31 have density $`15/31`$, with bounded error in their counting functions by periodicity modulo 62. Partial summation gives $`(15/31)X^3/3+O(X^2)`$ for the sum of the squares of the even indices prime to 31 below $`X`$. Using $`M`$ and $`bM`$ as lower and upper cutoffs in the formulas for the numerator and $`A`$ proves the bounds.

The arithmetic of the minimum gives positivity and $`R(t)\le1`$ unconditionally. To deduce that the benchmark is optimal one still needs a strict saving below one along some sequence approaching the boundary. The model sets $`S_J=\{m\le J:31\nmid m\}`$ satisfy the divisor condition, agree with the benchmark for arbitrarily long initial segments, and give $`R(t)\to1`$ for every fixed $`J`$. Thus the desired saving would use further information about which polynomials realize the minimum.
