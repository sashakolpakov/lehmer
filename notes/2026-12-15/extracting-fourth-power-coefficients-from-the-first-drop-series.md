# Fourth-power coefficients of the parity generating function

Let $`G_n`$ be the minimum of $`2^{\deg P}L(P^{[n]})`$ over monic irreducible integer polynomials of nontorsion units. The roots of $`P^{[n]}`$ are the $`n`$th powers of the roots of $`P`$, with multiplicity, and $`L`$ sums the absolute values of the coefficients. Write $`c_m=(G_{64m^6}/1024)\bmod2`$, represented by zero or one. A first drop means that at some dyadic width of at least 64 the score falls strictly below that of the degree-ten benchmark. The established dichotomy is that $`c_m=\mathbf1_{31\nmid m}`$ for all $`m`$ if there is no first drop, while the support of $`c_m`$ is finite if a drop occurs. In both cases $`c_1=1`$ and $`c_{31m}=0`$. [Integrality, seeded parities and the score comparison](a-level-31-modular-unit-for-the-first-graeffe-drop.md)

Work in characteristic two. Use the modular discriminant $`\delta(q)=\sum_{u\ge1,\ u\text{ odd}}q^{u^2}`$ and form the power series

~~~math
 v(q)=q^{-30}\prod_{m\ge1}(1-q^m)^{24c_m},\qquad
 F(q)=v(q)\delta(q^{31}).
~~~

For $`b\ge1`$ define the coefficient extraction $`U_b(\sum a_n q^n)=\sum a_{bn}q^n`$. As $`t`$ tends to infinity through odd integers the following limit exists coefficientwise:

~~~math
 \lim_{t\to\infty,\ t\ {\rm odd}}U_{t^4}F=
 \begin{cases}
 \delta &\text{if there is no first drop},
 \\ 0      &\text{if there is a first drop}.
 \end{cases}
~~~

In particular the single coefficient $`[q^{t^4}]F`$ is one for every odd $`t`$ in the first case and zero for every sufficiently large odd $`t`$ in the second. **An independent proof of oddness along any unbounded sequence of odd fourth powers would establish the sharp benchmark bound.** Taking $`t=3^j`$ amounts to iterating the single operator $`U_{81}`$. There is no upper bound here on when a possibly very late drop becomes visible.

## Proof of the extraction limit

Without a drop, $`v=\delta(q)/\delta(q^{31})`$, so $`F=\delta`$. For odd $`t`$, the positive integer $`nt^4`$ is an odd square exactly when $`n`$ is an odd square. This proves exact invariance in this case. [The discriminant modulo two](https://www.numdam.org/item/CRMATH_2012__350_7-8_343_0/)

If a drop occurs, $`v`$ is a nonzero Laurent polynomial. Its finite support $`S`$ consists of integers $`h\equiv-30\pmod8`$, since $`(1-q^m)^{24}=(1-q^{8m})^3`$ in characteristic two. In particular $`0\notin S`$. Fix any $`n\ge1`$. For a nonzero coefficient of $`F`$ at $`nt^4`$ one of the finitely many $`h\in S`$ must satisfy

~~~math
                       nt^4=31u^2+h
~~~

with $`u`$ positive and odd. The quartic $`31nX^4-31h`$ has four simple complex roots because $`nh\ne0`$. The equation $`Y^2=31nX^4-31h`$ therefore has only finitely many integral solutions, by Siegel's theorem. Apply it with $`X=t`$ and $`Y=31u`$. This proves eventual vanishing for every fixed $`n`$. The constant term of $`F`$ vanishes because its initial term is $`q`$. [Siegel's theorem for a polynomial with simple roots, Theorem 5.7](https://vkuperberg.math.ethz.ch/siegel%27stheoremtalk.pdf)

The coefficient has an ordinary partition interpretation. Let $`B`$ consist of all multiples of 31 together with the $`m`$ for which $`c_m=1`$. These two sets are disjoint. From the discriminant product,

~~~math
                    F(q)=q\prod_{m\in B}(1+q^{8m})^3 .
~~~

Thus $`[q^{t^4}]F`$ is the parity of the number of partitions of $`(t^4-1)/8`$ into parts in $`B`$ with three distinguishable colors, each colored part usable at most once. In the choice $`t=3^j`$ the tested integer is $`(81^j-1)/8`$. This describes the missing infinitude entirely in terms of the unrestricted scores.

## A quantitative meaning of closeness on the square indices

Write $`C_F(N)=\#\{1\le n\le N:[q^n]F=1\}`$. In the case of a drop put $`w=|S|`$. Positive odd squares up to $`N`$ number $`\sqrt N/2+O(1)`$. For each $`h\in S`$, its translate of the $`31`$-fold odd squares contributes $`\sqrt N/(2\sqrt{31})+O_h(1)`$ terms. Distinct translates overlap at only finitely many positions: an overlap gives $`31(u-u')(u+u')=h'-h\ne0`$. Summing contributions and removing cancellations changes the total by $`O_S(1)`$. Also $`w`$ is even since $`v(1)=0`$ by $`c_1=1`$. Hence

~~~math
 \lim_{N\to\infty}\frac{2C_F(N)}{\sqrt N}=
 \begin{cases}
 1 &\text{if there is no first drop},
 \\ w/\sqrt{31},\quad w\text{ a positive even integer}
     &\text{if there is a first drop}.
 \end{cases}
~~~

Consequently an absolute error strictly less than $`6/\sqrt{31}-1`$ around one in this single limiting statistic suffices to prove the sharp benchmark bound.

There is also an elementary test using agreement on squares alone. In the drop case at most $`O_S(\log(2T))`$ positive odd $`t\le T`$ have $`[q^{t^2}]F=1`$. Indeed, for fixed $`h`$ such a $`t`$ must have $`u/t=\sqrt{(1-h/t^2)/31}`$. For sufficiently large $`t`$ the derivative of the right hand side has absolute value at most $`C_h/t^3`$ and has constant nonzero sign. In a dyadic interval $`[D,2D]`$ two distinct solutions yield distinct fractions, separated by at least $`1/(4D^2)`$. The whole range of that function on the interval has length at most $`C_h/D^2`$. Only $`O_h(1)`$ such fractions fit in each interval. In the other case every odd $`t`$ gives coefficient one. In particular agreement at a positive upper proportion of odd squares also suffices. Agreement at a density-one set of unrestricted integer indices is automatic in both cases because both series have only $`O_F(\sqrt N)`$ nonzero coefficients up to $`N`$.
