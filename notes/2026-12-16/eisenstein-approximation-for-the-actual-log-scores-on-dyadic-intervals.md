# Eisenstein approximation for the actual log scores on dyadic intervals

The unthresholded log-score Lambert series follows the Fourier coefficients of one weight-two Eisenstein series throughout almost every dyadic interval, with a scalar given by a single arithmetic score. The relative estimate holds even if that scalar tends to zero.

For the minimal polynomials $P$ of nontorsion algebraic units let $G_b=\min_P 2^{\deg P}\|P^{[b]}\|_1$, where the roots are raised to the indicated power with multiplicities and the norm sums the absolute coefficients. Put $A(b)=b^{-1}\ln G_b$, $a_j=A(2^j)$, $q=e^{2\pi iz}$ and

~~~math
 F(q)=\sum_{31\nmid b}\ln G_b\,\frac{q^b}{1-q^b},\qquad
 E(z)=\frac{31E_2(31z)-E_2(z)}{24}.
~~~

For a positive index $n$, let $s=n/31^{v_{31}(n)}$. The coefficient $e_n=[q^n]E=\sigma_1(s)$ is the sum of the divisors of $s$. For every sufficiently large integer $J$, all but $O(\sqrt J(\ln J)^3)$ integers $j\in[J,2J]$ have

~~~math
     [q^n]F=\big(1+O(J^{-1/2})\big)a_j e_n
      \qquad\text{simultaneously for all }2^j\le s<2^{j+1}.             \tag{1}
~~~

In particular (1) concerns the original coefficients before applying any Hecke operator. It also holds after replacing $F$ by $T_K F/\sigma_1(K)$ and $s$ in the interval constraint by $Ks$, simultaneously for **every** positive $K$ prime to 31. Here $T_K$ acts on positive Fourier coefficients by the ordinary weight-two formula with trivial character. The bound on exceptional scales is common to all these Hecke operators. Every scalar $a_j$ is positive; proving a positive lower bound independent of $j$ is open. [Classical Eisenstein series and coefficients](https://wstein.org/books/modform/modform/eisenstein.html)

## Where the contributing divisors lie

Write $N=Ks$. The eigenvalue of $T_K$ on $E$ is $\sigma_1(K)$. Dividing the coefficient of $T_K F$ by $\sigma_1(K)e_n$ gives an average of the numbers $A(d)$ with nonnegative weights. First choose $c\mid\gcd(K,s)$ with probability

~~~math
             \frac{c\,\sigma_1(N/c^2)}{\sigma_1(K)\sigma_1(s)} .
~~~

Then choose $d\mid N/c^2$ with probability $d/\sigma_1(N/c^2)$. This follows from $[q^n]T_KF=\sum_{c\mid\gcd(K,n)}c[q^{Kn/c^2}]F$ and the Lambert divisor formula. For $K=1$ only the second choice remains. [Hecke coefficient formula](https://www.wstein.org/books/ribet-stein/main.pdf#page=77)

For $2^J\le N<2^{2J+1}$ there is an absolute constant $C$ such that

~~~math
      \Pr\{d<N\,2^{-C(\ln J)^2}\}\ll J^{-8}.                          \tag{2}
~~~

To prove this, set $Y=3J$ and $\theta=1/(4\ln Y)$. The first choice factors across primes $p\mid N$. At valuations $\alpha=v_p(K)$ and $\beta=v_p(s)$ the chance of $v_p(c)=b$ is at most $p^{-b}$. Indeed the exact probability is $p^b\sigma_1(p^{\alpha+\beta-2b})/(\sigma_1(p^\alpha)\sigma_1(p^\beta))$, and the product of the two geometric sums in the denominator, after scaling out $p^{\alpha+\beta}$, dominates the sum of length $\alpha+\beta-2b+1$ in the scaled numerator. Likewise for $U=(N/c^2)/d$, conditional on $c$, the distribution of its valuations factors with $\Pr(v_p(U)=b\mid c)\le p^{-b}$.

For either local random variable $B$ and $0<\eta\le2\theta$, summing the geometric tail gives $\mathbb E p^{\eta B}\le 1+O((p^\eta-1)/p)$. The implied constant is absolute, since $\eta\le1/2$. The sum of these error terms over all $p\mid N$ is $O(1)$. Indeed for $p\le Y$, $p^\eta-1\ll\eta\ln p$ and $\sum_{p\le Y}(\ln p)/p\ll\ln Y$ by counting prime factors of $\lfloor Y\rfloor!$. For $p>Y$, each term is $O(1/Y)$ and there are at most $\ln N/\ln Y$ primes. Thus $\mathbb E U^\theta$ conditionally and $\mathbb E c^{2\theta}$ unconditionally are bounded absolutely, giving $\mathbb E(N/d)^\theta=O(1)$. Markov's inequality proves (2).

## Comparing the arithmetic scores on the interval

One has $A(M)\le A(m)$ for any $M\ge2m$. In fact a winner at $m$ of degree $u$ and log measure $H$ gives $A(m)\ge H+u\ln2/m$ and $A(M)\le H+2u\ln2/M$. In particular the $a_j$ decrease to $h=\inf_P\ln M(P)$ by testing each fixed source. They obey $a_j\gg(\ln j/j)^3$ by the degree-height estimate, and $A(d)$ is bounded above by testing a fixed competitor. [Dyadic degree and height estimates](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

Take $j=\lfloor\log_2 N\rfloor$ and $L=\lceil C(\ln J)^2\rceil+2$. Every sampled $d$ has $A(d)\ge a_{j+2}$. Except with probability $O(J^{-8})$, (2) gives $d\ge 2^{j-L+1}$, so $A(d)\le a_{j-L}$. Consequently the normalized coefficient lies between $a_{j+2}$ and $a_{j-L}+O(J^{-8})$. Uniformly over $J\le j\le2J$, the additive error is $o(J^{-1/2}a_j)$.

The nonnegative differences $\ln(a_i/a_{i+1})$ have sum $O(\ln J)$ through $3J$, by the lower bound for $a_{3J}$. Each difference occurs at most $L+2$ times in the sum of $\ln(a_{j-L}/a_{j+2})$ over the specified $j$. At most $O(\sqrt J(\ln J)^3)$ scales have such a logarithmic discrepancy exceeding $J^{-1/2}$. This proves (1). More generally the same proof gives error $O(J^{-\gamma})$ with $O(J^\gamma(\ln J)^3)$ exceptional scales for each fixed $0<\gamma<1$.

There is also a prefix statement for a single Hecke transform. For $R=\lfloor J/(\ln J)^2\rfloor$, all but $O(J/\sqrt{\ln J})$ integers $k\in[J,2J]$ satisfy

~~~math
   \frac{[q^n]T_{2^k}F}{\sigma_1(2^k)e_n}
     =\big(1+O((\ln J)^{-1/2})\big)a_k
      \qquad(1\le s\le2^R).
~~~

Indeed the same moment estimate works through $N=2^{2J+R}$, since $\ln N=O(J)$. All sampled slopes are between $a_{k+R+1}$ and $a_{k-L}$ apart from the tail in (2). Summing the logarithmic discrepancies now gives $O((R+L)\ln J)$. This proves the prefix statement with the indicated error. It includes all positive Fourier indices through $2^R$ at once.

Both approximations determine the relative profile at their scales. The remaining quantity for a positive gap is their common normalization $a_j$. A local continuation criterion and a monotone Hecke average give independent ways to test it. [Dyadic local factor](the-dyadic-local-factor-of-the-unthresholded-score-series.md) · [Hecke averages of the unthresholded scores](hecke-averages-of-the-unrestricted-score-series.md)
