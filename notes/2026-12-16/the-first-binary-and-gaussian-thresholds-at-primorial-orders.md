# The first binary and Gaussian thresholds at primorial orders

Let $r$ run through the primorials, the products of all primes through $y$, and consider the primes

~~~math
    2^{r-1}<p<2^r,\qquad p\equiv1\pmod{2r}.
~~~

For each such prime the binary width $\lceil\log_2 p\rceil$ is exactly $r$. Write $S_m(x)$ for the sums of the first $m$ powers $1,x,\ldots,x^{m-1}$ with digits zero or one, and $C_m(x)$ for the subset with palindromic digits. For $0<\delta<1$, let $m_\delta$ be the first width such that $|S_m(x)|\ge p^\delta$. Write $N_i$ for the first width at which two nonzero differences of elements of $C_m(x)$ have ratio $i_p$, where $i_p^2=-1$. Write $N_{\rm all}$ for the first width at which all nonzero slopes occur in this way and $N_{1/2}$ for the first width at which $|C_m(x)|>\sqrt p$. Either choice of $i_p$ gives the same $N_i$.

For a proportion tending to one of the primes **within these progressions and intervals**, simultaneously for every $x$ of order $r$, one has

~~~math
 \begin{aligned}
 m_\delta&=r(\ln r)^{\max(0,\,\delta e^\gamma\ln2-1/2)+o(1)},\qquad 0<\delta<1,\\
 N_i,\ N_{\rm all},\ N_{1/2}
      &=r(\ln r)^{e^\gamma\ln2-1/2+o(1)} .
 \end{aligned}
~~~

The first estimate holds for each fixed $\delta$. For $\delta<e^{-\gamma}/(2\ln2)=0.4050074\ldots$ one has the stronger $m_\delta=\Theta_\delta(r)$. In the second line the exponent is $0.7345453\ldots$. Thus even the prescribed Gaussian direction requires a superlinear width on this family. These orders lie at the lower endpoint of eligibility. The Gaussian criterion for orders greater than $\sqrt p$ remains open. [High-order Gaussian criterion](when-differences-of-palindromic-binary-sums-realize-every-slope.md)

## Counting ordinary values before reduction

Fix a primitive complex $r$th root $\zeta$, put $d=\varphi(r)$, and let $A_B$ be the sums of all $r$ powers with integral digits from zero to $B$. For $\lambda>0$ take $B=\lceil(\ln r)^\lambda\rceil$. Then

~~~math
       \frac{\ln |A_B|}{r}\longrightarrow
          e^{-\gamma}(1/2+\lambda).
       \tag{1}
~~~

Indeed let $V$ have the $r$ powers as columns in the integral power basis. The cyclotomic discriminant and Fourier orthogonality give

~~~math
  \ln\sqrt{\det(VV^{\mathsf T})}
     =\frac d2\sum_{\ell\mid r}\frac{\ln\ell}{\ell-1}
     =(e^{-\gamma}/2+o(1))r ,
  \qquad \frac dr\sim\frac{e^{-\gamma}}{\ln y}.
~~~

Here $\ln y\sim\ln\ln r$ by the prime number theorem, and the two estimates use Mertens' theorems. Append a fundamental unit cube to each endpoint in the power basis. These translates have disjoint interiors and fit inside $(B+1)$ times the zonotope of $V$, since the basis columns occur in $V$. The zonotope volume is the sum of the absolute maximal minors, at most $\binom rd^{1/2}\sqrt{\det(VV^{\mathsf T})}$ by Cauchy–Binet. Since $\ln\binom rd=o(r)$, this gives the upper bound in (1). The same bound applies to any fixed positive multiple of $B$. [Cyclotomic Gram calculation and Mertens estimates](../2026-12-15/the-sharp-wide-digit-entropy-of-distinct-roots-of-unity.md#full-primorial-cycles-attain-the-constant)

For the lower bound choose integral $b\to\infty$ with $\ln b=o(\ln y)$ and put $k=\lfloor(B+1)/(b+1)\rfloor$. The uniform support bound for wide digits on distinct complex roots of unity gives $\ln|A_b|\ge(e^{-\gamma}/2-o(1))r$. Add to each element of $\{ka:a\in A_b\}$ a vector with digits $0,\ldots,k-1$ on the first $d$ power-basis columns. All $k^d|A_b|$ results are distinct. Reduction modulo $k\mathbb Z[\zeta]$ first identifies the basis vector, then division by $k$ recovers $a$. They all belong to $A_B$, since $kb+k-1\le B$. Now $d\ln k/r\to e^{-\gamma}\lambda$, proving (1). For each $\varepsilon>0$, choosing a sufficiently large *fixed* $b$ also ensures $\ln|A_b|/r\ge e^{-\gamma}/2-\varepsilon$ for every $r$. [Uniform wide-digit lower bound](../2026-12-15/the-sharp-wide-digit-entropy-of-distinct-roots-of-unity.md)

## Counting trace values

Set $T_B=\{a+\bar a:a\in A_B\}$. Multiplication by $\zeta$ permutes $A_B$. Since

~~~math
   (\zeta-\zeta^{-1})a
     =\operatorname{Tr}(\zeta a)-\zeta^{-1}\operatorname{Tr}(a),
       \qquad \operatorname{Tr}(a)=a+\bar a,
~~~

the two traces recover $a$ and $|T_B|^2\ge |A_B|$. In the other direction $(u,v)\mapsto u+\zeta v$ is injective on $T_B^2$ since its arguments are real and $\zeta$ is nonreal. Both traces are sums on a complete cycle with digits at most $2B$, so the image lies in $A_{4B}$. Consequently $\ln |T_B|/r\to e^{-\gamma}(1/2+\lambda)/2$.

For an element of order $r$ modulo $p$, grouping its positions by their residue modulo $r$ identifies the reduction of $A_B$ with $S_{Br}(x)$. The reduction of $T_B$, multiplied by $x^{Br}$, sits in $C_{2Br+1}(x)$. Use the reflected positions at distances $1,\ldots,Br$ from the center and set the center bit to zero.

## Transferring the positive counts to primes

Write $X=2^r$. Siegel–Walfisz gives $\gg X/(\varphi(2r)\ln X)$ primes in the displayed interval and progression, since $2r=O(\ln X)$. Take $E=A_B$ or $E=T_B$, also allowing fixed $B$. For distinct $u,v\in E$, the nonzero integer norm of $u-v$ has absolute value at most $(4Br)^d$. A prime at which the difference vanishes at **any** order-$r$ generator must divide this norm. Each pair therefore concerns at most $O(d\ln(4Br)/\ln X)$ primes of the progression. [Siegel–Walfisz, Theorem 10.11](https://kskedlaya.org/ant/chap-errorbounds2.html)

At each prime choose the generator with the largest probability that two *distinct* independent uniform draws from $E$ agree after reduction, counting the event under the unconditioned product law. The preceding divisor count makes the average of that probability at most $X^{-1}r^{O(1)}$. Markov's inequality thus bounds it by $X^{-1}e^{\sqrt r}$ outside a relative $o(1)$ fraction of these primes. The diagonal contributes exactly $1/|E|$. Cauchy–Schwarz gives, simultaneously at all generators of every retained prime,

~~~math
     \ln |E\bmod (p,x)|=\min(\ln |E|,\ln p)+o(r).
     \tag{2}
~~~

The upper bound follows from the sizes of the source and target sets. The estimate holds for each fixed $\lambda$, and for finitely many chosen exponents together. Taking a countable grid of positive rational exponents and admitting its members sufficiently slowly gives one sequence of relative proportion tending to one on which it holds for each fixed grid member. The same diagonal choice includes every fixed positive integer $B$.

By (1) and (2) the support exponent $\ln|S_{Br}(x)|/\ln p$ tends to $\min(1,e^{-\gamma}(1/2+\lambda)/\ln2)$. Monotonicity and rational exponents bracketing a positive critical exponent give the formula for $m_\delta$. At zero critical exponent use $m_\delta\ge\delta\ln p/\ln2$ and arbitrary positive exponents for the upper bound. Below the critical density $e^{-\gamma}/(2\ln2)$ the fixed-$b$ estimate already crosses $p^\delta$ in $br$ sites.

## The first width for the Gaussian direction

If $\lambda>e^\gamma\ln2-1/2$, equations (1) and (2) for $T_B$ give $|C_{2Br+1}(x)|>\sqrt p$. For every $s\ne0$ the map $(u,v)\mapsto u+sv$ on this set squared has a collision. Both differences must be nonzero. Thus $N_i\le N_{\rm all}\le N_{1/2}\le 2Br+1$.

For the reverse inequality fix $0<\lambda<e^\gamma\ln2-1/2$. At each width $m\le Br$ let $D_m$ be the complex values at $\zeta$ of signed differences of two width-$m$ palindromes. After division by $\exp(\pi i(m-1)/r)$ all these numbers are real, by reversing coefficients (choose $\zeta=\exp(2\pi i/r)$). The map $(u,v)\mapsto u+\zeta v$ is therefore injective on $D_m^2$. Its image has digits between $-2B$ and $2B$ on the complete cycle after collecting positions, so it lies in a translate of $A_{4B}$. For any $(u,v)\ne(0,0)$ in $D_m^2$, the common phase ensures $u^2+v^2\ne0$. Its absolute norm is at most $(2m^2)^d$, since the bound holds at every complex embedding.

A nontrivial modular Gaussian collision at any generator makes its prime divide at least one of these nonzero norms. For all the widths together the number of affected primes is at most

~~~math
        Br\,|A_{4B}|\,O\bigl(1+d\ln(2Br)/\ln X\bigr)
         =\exp\bigl([e^{-\gamma}(1/2+\lambda)+o(1)]r\bigr).
~~~

The exponent coefficient is strictly smaller than $\ln2$. Dividing by the progression prime count shows that a relative proportion tending to one has $N_i>Br$ at every generator. Diagonalizing the rational lower exponents as above supplies the common asymptotic for all three widths.
