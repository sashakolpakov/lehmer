# The first positive Fourier coefficient of the prime theta difference

Let $`\tau=1.1762808\ldots`$ be the Mahler measure of the degree-ten Lehmer polynomial. A first strict dyadic score drop below its benchmark exists exactly when a nontorsion algebraic unit has Mahler measure below $`\tau`$. For a family of real cusp forms defined without knowing any winning polynomial, it suffices to prove **one negative coefficient somewhere in a specified interval** for almost all primes. The index can depend on the prime. [First-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Prime theta construction and lifting estimate](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md)

## The sign throughout the interval

For a large odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and $`r=4\lfloor\sqrt n/6\rfloor`$. Let $`h,k`$ be the two largest distinct primes at most $`(n-1)/r`$, write $`b=h+k`$, and let $`S_p`$ consist of the elements of $`\mathbb F_p^\times`$ of order at least $`n`$. For $`a\in\mathbb Z^r`$ set $`A(T)=\sum_{i=0}^{r-1}a_iT^i`$. Define

~~~math
 W_x=\{\bar a:A(x^h)=A(x^k)=0\}\subset\mathbb F_p^r,\qquad
 L_p=\min_{x\in S_p}\min_{0\ne a\in\mathbb Z^r,\ \bar a\in W_x}\|a\|_2^2.
~~~

For a subspace $`W`$ write $`\Theta_W=\sum_{\bar a\in W}q^{\|a\|_2^2}`$, summing over its integer preimage. Write $`\theta=\sum_{v\in\mathbb Z}q^{v^2}`$. For $`g`$ uniform in the orthogonal group of the standard quadratic form over $`\mathbb F_p`$, use the cusp form

~~~math
 f_p=\theta^4\sum_{x\in S_p}\big(\Theta_{W_x}-\mathbb E_g\Theta_{gW_x}\big)
       \in S_{r/2+2}(\Gamma_0(4p^2)).
~~~

Each $`W_x`$ has codimension two. Rotation preserves the genus of its integer preimage, so the theta difference is cuspidal. The extra four squares give a positive contribution at every integer distance beyond the first represented squared norm. [Level, genus and cuspidality](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#isolating-the-coefficient-of-a-cusp-form)

**Theorem.** Fix $`1<t<\sqrt2`$ and put $`K_p(t)=\lceil t^{2b}\rceil-1`$. At every sufficiently large prime and simultaneously at all $`1\le j\le K_p(t)`$,

~~~math
 [q^j]f_p<0\quad(j\lt L_p),\qquad [q^j]f_p>0\quad(j\ge L_p).
~~~

Subtract the zero-vector contribution on both sides. The unaveraged coefficient is an integer, zero before $`L_p`$ and at least one thereafter by the four-square theorem, including a contribution of one at distance zero. Denote the remaining orthogonal average by $`B_{p,j}`$. Uniformly throughout the interval,

~~~math
                  0\lt B_{p,j}\le p^{2\log_2t-1+o(1)}<1.
~~~

Each nonzero candidate vector has squared norm less than $`p`$. Its orbit is the full sphere of that nonzero norm. A codimension-two subspace contains an $`O(p^{-2})`$ proportion of the sphere, uniformly in the subspace and norm. There are at most $`(2t^b+1)^r=p^{2\log_2t+o(1)}`$ integer vectors to consider since $`rb\sim2n`$. The four-square weights are $`p^{o(1)}`$ by Jacobi's divisor formula, and $`|S_p|<p`$. For strict positivity take the norm-one vector $`e_1`$. The restriction to $`W_x`$ has rank at least $`r-4`$, so eventually contains a nonsingular binary form. Such a form represents one over an odd prime field because two sets of scaled squares, one translated and reflected, each have $`(p+1)/2`$ elements and must intersect. Witt's extension theorem puts $`e_1`$ in some rotation of $`W_x`$. The four-square weight at $`j-1`$ is positive. [Sphere count and orbit argument](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#isolating-the-coefficient-of-a-cusp-form) · [Jacobi's four-square formula](https://dlmf.nist.gov/27.13)

## An unconditional interval of negative coefficients

Put $`u_r=\tfrac18(\log\log r/\log r)^3`$ for large $`r`$. In each dyadic interval $`(X,2X]`$, outside at most $`X^{o(1)}`$ primes, **every** coefficient at an integer index

~~~math
                        1\le j\lt \exp(2b u_r)
~~~

is strictly negative. This interval grows faster than every fixed power of $`\log p`$.

Indeed put $`R=\exp(bu_r)`$. On the dyad there are at most two choices of $`n`$. For each, the number of nonzero vectors of norm less than $`R`$ is bounded by $`(2R+1)^r=X^{o(1)}`$, since $`rb=O(\log X)`$ and $`u_r\to0`$. For each vector, the two-stride lifting argument removes at most $`O((\log X)^2)`$ primes dividing the nonzero resultant of the coprime cofactors of its two substitutions. At any remaining incidence with an eligible multiplier, that argument produces a nontorsion unit of degree less than $`r`$ with log measure strictly below $`(\log R)/b=u_r`$. This is impossible for large $`r`$. Voutier's bound has coefficient $`1/4`$ in sufficiently large degrees, the function $`(\log\log d/\log d)^3`$ eventually decreases, and bounded degrees have a fixed positive minimum. Hence outside the stated union of primes no nonzero vector occurs at these lengths. The sign theorem applies since $`u_r\to0`$. [Lifting and resultant bound](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#lifting-the-two-congruences) · [Voutier's explicit degree bound](https://arxiv.org/pdf/1211.3110#page=2)

## A freely chosen coefficient near the benchmark

Write $`K=K_p(\tau)`$. Call a prime good if $`[q^j]f_p<0`$ for at least one $`\lceil K/2\rceil\le j\le K`$. The following are equivalent.

1. The degree-ten benchmark persists.
2. The proportion of good primes in $`(X,2X]`$ tends to one.
3. That proportion has limit superior one.

Under persistence, the prime mean of the unaveraged excess at $`K`$ is at most $`X^{2\log_2\tau-1+o(1)}`$. The cutoff is strict since the degree-ten polynomial has measure exactly equal to the threshold. Every prime with $`L_p\le K`$ contributes at least one to the excess. Thus all but at most $`X^{2\log_2\tau+o(1)}`$ primes in the dyad have every tested coefficient negative. [Prime-mean bound including equality](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md)

Conversely let $`P`$ be a fixed minimal unit polynomial of degree $`d`$ and measure $`\mu<\tau`$. At a sufficiently large prime where $`P`$ has a root $`x`$, this root belongs to $`S_p`$. Otherwise some $`1\le i<n`$ would give $`p\le|N(\alpha^i-1)|\le 2^d\mu^i<p`$, where $`\alpha`$ is a root in characteristic zero. Write $`P^{[h]}`$ for the monic polynomial whose roots are the $`h`$th powers of those of $`P`$, retaining multiplicities. The coefficients of $`Q=P^{[h]}P^{[k]}`$ give a nonzero vector in the preimage of $`W_x`$ once $`r>2d`$. As $`\|Q\|_2\le\|Q\|_1\le4^d\mu^b`$, its squared length is $`o(K)`$. Every tested coefficient is positive at these primes. They occupy at least a proportion $`1/d-o(1)`$ in every sufficiently large dyad. In the transitive Galois action on the $`d`$ roots, the mean fixed-point count is one and the maximum is $`d`$. Apply Chebotarev to the finitely many conjugacy classes. This proves the equivalence. The signed estimate for the unrestricted family remains open. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

The same equivalence holds for a smooth average of Fourier coefficients. Fix any nonzero nonnegative smooth function $`v`$ compactly supported in $`(1/2,1)`$. Set $`w=r/2+2`$, $`a_p(j)=[q^j]f_p`$ and

~~~math
 I_p=\sum_{j\ge1}v(j/K)\,a_p(j)j^{-(w-1)/2}.
~~~

Replace “good” by $`I_p<0`$ in statements 2 and 3. The same proof applies since on each of the prime sets in the proof all summands with nonzero weight have the same strict sign, and their number tends to infinity. In particular a classical analytic expression that would suffice is

~~~math
 I_p=\frac{1}{2\pi i}\int_{\Re s=2}
       \widehat v(s)K^s L_p^\circ(s)\,ds,\qquad
 L_p^\circ(s)=\sum_{j\ge1}\frac{a_p(j)}{j^{s+(w-1)/2}} .
~~~

Here $`\widehat v(s)=\int_0^\infty v(y)y^{s-1}\,dy`$. Mellin inversion proves the identity. At each fixed prime the normalized Dirichlet series converges absolutely on the line of integration by the finite newform expansion and the divisor bound. No uniform bound for its value there is assumed.

## Absolute values in the newform expansion

Use normalized newforms $`f`$ with first coefficient one and the unscaled oldforms $`f(dz)`$. Write $`f_p=\sum_{f,d}c_{f,d}f(dz)`$ and $`A_p=\sum_f|c_{f,1}|`$. On every sufficiently large prime where the degree-ten polynomial has a root, with $`\delta=1/100`$,

~~~math
 \log A_p\ \ge\ \left(\frac{\delta}{6\sqrt{\log 2}}-o(1)\right)(\log p)^{3/2}.
~~~

This holds unconditionally on a set of primes of density at least one tenth by the same fixed-point argument. Take an odd integer $`J=p^\delta+O(1)`$ and $`R=\sqrt J`$. Use the degree-ten polynomial in the construction of $`Q`$ above. Every nonzero $`QC`$ with $`\deg C<r-20`$ and coefficient magnitudes at most $`\lfloor R/(2\sqrt r\,4^{10}\tau^b)\rfloor`$ gives a distinct vector of norm at most $`R/2`$. Four squares extend it to the coefficient at $`J`$. The logarithm of this lower bound for the unaveraged excess is at least

~~~math
        (r-20)\big(\log R-b\log\tau-O(\log r)\big).
~~~

After removing zero the orthogonal average is $`\ll p^{-1}(2R+1)^r J^{1+o(1)}`$, by the sphere estimate and four-square formula, since $`J<p`$. Its ratio to the unaveraged lower bound is at most $`p^{-1+11\delta+2\log_2\tau+o(1)}=o(1)`$. At the actual benchmark cutoff $`K`$, every nonzero integer-polynomial multiple $`QC`$ of this particular $`Q`$ has $`\|QC\|_2\ge M(QC)\ge\tau^b`$ and contributes zero.

At odd $`J<p`$, every dilation $`d>1`$ gives zero because $`d\mid4p^2`$. With weight $`w=r/2+2`$, Deligne's bound gives

~~~math
 |[q^J]f_p|\le A_p\,d(J)J^{(w-1)/2},
~~~

where $`d(J)`$ is the divisor count. Combining the estimates gives $`\log A_p\ge(r/4)\delta\log p-O(\log p)`$, and $`r\sim(2/3)\sqrt{\log_2p}`$. Even a polynomial upper bound on the sum of absolute newform amplitudes is therefore impossible on a density-one set of primes. In the same normalization $`\sum_f c_{f,1}=[q]f_p`$ is strictly negative and has absolute value $`O(r/p)`$. Indeed the $`2r`$ coordinate unit vectors are absent from the actual kernels, while each occurs with orthogonal probability $`O(p^{-2})`$ for each of fewer than $`p`$ multipliers. Cancellation already occurs at the first coefficient. Whether it gives a negative coefficient at the moving benchmark interval is open. [Newforms, oldforms and the Deligne bound](https://link.springer.com/article/10.1007/s40993-017-0091-9)
