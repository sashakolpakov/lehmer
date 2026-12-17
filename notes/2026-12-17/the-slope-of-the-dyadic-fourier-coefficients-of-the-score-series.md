# The slope of the dyadic Fourier coefficients of the score series

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Write $`P^{[m]}`$ for the monic polynomial obtained by raising all roots to the $`m`$th power, with multiplicity. Write $`\|\cdot\|_1`$ for the sum of the absolute coefficients. Set $`L=\ln2`$ and

~~~math
 g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1),\qquad
 h=\inf_P\ln M(P),\qquad
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad c_j=[q^{2^j}]B(q).
~~~

Let $`\tau`$ be the degree-ten Lehmer number and $`\lambda=\ln\tau`$. A first drop is the first dyadic width $`2^j\ge64`$ at which the minimum score is strictly below the score of the degree-ten benchmark polynomial. Such a width exists exactly when $`h<\lambda`$. Once a drop occurs, every later dyadic width has a strict drop and all its winners have degree at least 56. These inputs use the degree census and the finite comparison at the initial dyadic widths. [Dyadic comparison and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Mossinghoff, Rhin and Wu, Minimal Mahler measures](https://doi.org/10.1080/10586458.2008.10128872)

**Theorem.** If the benchmark attains the infimum, every limit point of $`-c_j/j`$ belongs to $`[11L,18L]`$. If any unit has smaller measure, $`\liminf_{j\to\infty}(-c_j/j)\ge56L`$. More generally, this lower limit is finite exactly when a unit attains the infimum. If it is finite and equal to $`K`$, the least attaining degree is at most $`\lfloor K/L\rfloor`$. Thus an independent finite bound on a subsequence would prove a positive gap. An upper bound strictly below $`56L`$ on a subsequence would establish optimality of the benchmark. Both conclusions require an upper estimate for the unrestricted scores.

## The level-two coefficient identity

The nonconstant part of $`(2E_2(2z)-E_2(z))/24`$ is $`E_0(q)=\sum_{m\ge1}m q^m/(1+q^m)`$, where $`q=e^{2\pi iz}`$. This is a weight-two modular form on $`\Gamma_0(2)`$ after restoring the constant $`1/24`$. Its coefficient at $`2^j`$ equals $`2^j-\sum_{i<j}2^i=1`$, with $`i`$ starting at zero. Thus subtracting any fixed multiple of the modular form leaves all differences $`c_A-c_B`$ unchanged. [Stein, Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

In the actual Lambert series, a divisor $`m`$ of $`2^j`$ enters with positive sign if the quotient is odd and negative sign otherwise. Therefore

~~~math
 c_j=g_{2^j}-\sum_{i=0}^{j-1}g_{2^i},\qquad
 c_j-c_{j+1}=2g_{2^j}-g_{2^{j+1}}\ge d_{2^j}L,                 \tag{1}
~~~

where $`d_m`$ is the degree of any winner at width $`m`$. Indeed, multiplying $`P^{[m]}(T)`$ by $`P^{[m]}(-T)`$ gives $`P^{[2m]}(T^2)`$ up to sign, so the one-norm after squaring is at most the square of the original one-norm. This proves (1) by testing the same winner at the next width. [The coefficients of the doubling difference](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md#one-inequality-on-a-dyadic-sequence)

For a unit of degree $`d`$ and log measure $`H`$, its log score lies between $`mH+dL`$ and $`mH+2dL`$. Hence $`g_m/m\to h`$. Any bounded-degree subsequence of winners has bounded measure, so its polynomials range over a finite set by the elementary symmetric coefficient bounds. A recurrent winner then attains $`h`$. If the infimum is unattained, $`d_m\to\infty`$, and summing (1) gives $`-c_j/j\to\infty`$.

If a unit of least degree $`d_0`$ attains $`h`$, then $`0\le g_m-mh\le2d_0L`$ by testing it. The first identity in (1) cancels the linear-in-width terms up to the constant $`h`$, giving bounded $`-c_j/j`$. Eventually every winner has degree at least $`d_0`$, since any infinite subsequence of smaller degrees would give a smaller-degree attaining unit. Summing (1) gives $`\liminf(-c_j/j)\ge d_0 L`$. Every nontorsion unit has positive log measure by Kronecker's theorem. After any first drop the lower bound $`56L`$ follows in the same way from persistence.

## Two coefficients on a finite interval

Let $`6\le A<B`$ be integers. If the first drop occurs by width $`2^A`$, (1) gives $`c_A-c_B\ge56L(B-A)`$. If the first drop has yet to occur through width $`2^B`$, the following bound holds with $`t=\tau^{-2^A}`$,

~~~math
 c_A-c_B\le18L(B-A)+7L+2\ln\frac{1+t}{1-t}.                    \tag{2}
~~~

A violation of (2) certifies a drop by width $`2^B`$. A difference strictly below $`56L(B-A)`$ certifies that the first drop, if it exists, is later than $`2^A`$.

To prove (2), put $`a_j=g_{2^j}-2^j\lambda`$ and $`t_j=\tau^{-2^j}`$. At a benchmark width $`m=2^j`$ the eight powered roots on the unit circle give a monic polynomial $`V_m`$ of norm between 2 and 256. Its end coefficients have modulus one, and each of its eight linear factors has norm two. The remaining factor is $`T^2-(t_j+t_j^{-1})T+1`$. The triangle and reverse triangle inequalities bound the norm of the full polynomial between $`t_j^{-1}(1-t_j)^2\|V_m\|_1`$ and $`t_j^{-1}(1+t_j)^2\|V_m\|_1`$. Consequently

~~~math
 11L+2\ln(1-t_j)\le a_j\le18L+2\ln(1+t_j).
~~~

Summing (1) before the inequality gives $`c_A-c_B=\sum_{j=A}^{B-1}a_j+a_A-a_B`$. Insert the two bounds and use $`\prod_{j=A}^{B-1}(1+t_j)=(1-t_B)/(1-t_A)`$ to obtain (2). On the benchmark branch, fixing $`A=6`$ and dividing by $`B`$ gives the upper bound $`18L`$. The lower bound $`11L`$ follows from the same sum and $`t_j\to0`$. This uses only the locations of the eight roots on the unit circle, including when their successive doublings approach one another.

## An exact sum and the precision of the modular approximation

Multiplying the first identity in (1) by $`2^{-j}`$ and summing cancels all but one weight on each score,

~~~math
 \sum_{j=0}^K 2^{-j}c_j=2^{-K}\sum_{j=0}^K g_{2^j}
      \ \longrightarrow\ 2h .                                      \tag{3}
~~~

Indeed $`g_{2^j}/2^j\to h`$, and the weights $`2^{j-K}`$ sum to $`2-2^{-K}`$ with vanishing weight on every finite prefix. By (1) the $`c_j`$ are eventually negative, so (3) converges absolutely. Equivalently, the Abel limit of $`\sum_{j\ge0}2^{-j}c_j s^j`$ as $`s\uparrow1`$ is $`2h`$.

To see which precision is needed from a modular estimate, take the comparison sequence $`\widetilde g_m=\lambda m+C`$ for an arbitrary real $`C\ge0`$. Its series is $`\widetilde B=\lambda E_0+CJ`$ with $`J(q)=\sum_{m\ge1}q^m/(1+q^m)`$. On $`|q|=e^{-1/X}`$ the triangle inequality bounds $`|J(q)|`$ by $`\sum_{m\ge1}1/(e^{m/X}-1)=O(X\ln X)`$ for $`X\ge2`$, by splitting at $`m=X`$. Thus $`\widetilde B-\lambda E_0=o(X^2)`$ uniformly, while $`[q^{2^j}]\widetilde B=\lambda+(1-j)C`$. Every nonnegative slope occurs with that same leading Eisenstein approximation. This comparison concerns analytic series. To bound the slope for the polynomial minima requires information on their residual coefficients. [Uniform leading approximation for the minima](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#applying-the-estimate-to-the-minima)

## A weaker regularity condition for a positive gap

The same coefficients give a test that permits unbounded slopes and an unbounded third derivative. Put $T(s)=\sum_{j\ge0}2^{-j}c_j s^j$ and $`\mathcal D=s\,d/ds`$. Then

~~~math
 h=0\quad\Longrightarrow\quad
 \limsup_{s\uparrow1}
 \frac{-\mathcal D^3T(s)}{(\ln(1/(1-s)))^4}
 \ \ge\ \frac{27}{8(\ln2)^3}.                                      \tag{4}
~~~

In particular, a bound $|\mathcal D^3T(s)|=O((\ln(1/(1-s)))^3)$ on the real interval near one would prove the positive gap. Only interior values of the differentiated series enter this condition. The estimate at the boundary is open. At an attained infimum $c_j=O(j)$, so $T$ already extends holomorphically to $|s|<2$.

For the proof assume $h=0$, let $a_j=-2^{-j}c_j$ and put $F(k)=\sum_{j\ge k}a_j$. All sufficiently late $a_j$ are nonnegative. By (3) the tail is exactly $F(k)=2^{1-k}\sum_{j<k}g_{2^j}$ for $k\ge1$. The degree bound for a winner at width $m$ is $O(m)$ by comparison with a fixed unit. Louboutin's lower bound in growing degree and finiteness in bounded degree consequently give

~~~math
 \frac{g_{2^j}}{2^j}\ge (b-o(1))(\ln j/j)^3,
 \qquad b=\frac{9}{4(\ln2)^3}.
~~~

In the formula for $F(k)$ the last $l$ widths have weights $1,1/2,\ldots,2^{1-l}$. Keep those widths, send $k$ to infinity and then $l$ to infinity. This gives $F(k)\ge(2b-o(1))(\ln k/k)^3$. [Degree bound at dyadic widths](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Louboutin's lower bound, Smyth, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

For $t>0$ let $V(t)=\sum_{j\ge0}a_j(1-e^{-jt})^3$. By summation by parts this is the sum of $F(k)$ times the successive increments of $(1-e^{-kt})^3$ for $k\ge1$. On the range from any sufficiently large fixed $k_0$ to $1/(t\ln(1/t))$ these increments are at least $(3-o(1)-O(1/k_0))t^3k^2$. This follows by integrating the derivative $3t e^{-ut}(1-e^{-ut})^2$ over $k-1\le u\le k$. All the tails $F(k)$ are nonnegative. Since $\sum_{k\le y}(\ln k)^3/k\sim(\ln y)^4/4$, we obtain

~~~math
 \liminf_{t\downarrow0}\frac{V(t)}{t^3(\ln(1/t))^4}\ge\frac{3b}{2}.
~~~

On the other hand, integrating each exponential three times gives the exact identity

~~~math
 V(t)=\int_{[0,t]^3} -\mathcal D^3T\big(e^{-(u+v+w)}\big)\,du\,dv\,dw .
~~~

The finite initial coefficients can be integrated separately and the tail follows by Tonelli. If the upper limit in (4) were strictly below $3b/2$, the integrand would be at most $C(\ln(1/(u+v+w)))^4$ near the origin for a fixed $C<3b/2$. Here $1-e^{-y}\sim y$ and the constant can be chosen with strict slack. Scaling the cube to $[0,1]^3$ gives an upper limit of at most $C$ for $V(t)/(t^3(\ln(1/t))^4)$. The fourth power of the logarithm of the coordinate sum is integrable on the unit cube, which justifies passage to the limit. This contradicts the lower bound and proves (4).

The constant in (4) is attained by the abstract integer scores that preserve any prescribed finite prefix and obey the degree, height and powering bounds. In that construction $g_{2^j}/2^j=f(j)+O(2^{-j})$, where $f(u)=(9/4)(\ln(uL)/(uL))^3$ for large $u$. From (1),

~~~math
 a_j=\sum_{r=1}^j 2^{-r}f(j-r)-f(j)+O(j2^{-j})
     \sim -2 f'(j)\sim 6b(\ln j)^3/j^4 .
~~~

Extend $f$ by bounded values at the finitely many early indices. Terms with $r>j/2$ have exponentially small total. For the rest, Taylor's theorem gives total error $O(j^{-5}(\ln j)^3)$ after the linear term, since the geometric second moment is finite and $\sum_{r\ge1}r2^{-r}=2$. Therefore $-\mathcal D^3T(e^{-t})\sim(3b/2)(\ln(1/t))^4$. Indeed the partial sums of $j^3a_j$ through $N$ are asymptotic to $(3b/2)(\ln N)^4$. The exponential weight changes that sum at $N=\lfloor1/t\rfloor$ by $O((\ln N)^3)$, using $1-e^{-jt}\le jt$ below $N$ and geometric decay on dyadic intervals above it. These artificial competitors need not be polynomial scores. They show that the finite prefix and the cited degree and powering inequalities alone cannot improve (4). [Construction of the abstract integer scores](degree-windows-and-sharpness-of-the-two-radius-eisenstein-criterion.md#sharpness-for-abstract-integer-scores)
