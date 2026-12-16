# Concentration of prime-width block mergers over multiplier sets

Fix a prime $p$, put $N=\lceil\log_2p\rceil$, and take any set $T\subseteq\mathbb F_p^\times$ with at least two elements. Probability and norms over $T$ use the uniform distribution. Put $m=\lfloor\log_2|T|\rfloor$ and $L=\log2$. For $x\in T$, let $Y_j(x)$ count the distinct subset sums of $1,x,\ldots,x^{j-1}$. Define the merger at width $\ell$ and its prime-weighted sum by

~~~math
 b_\ell(x)=\log\frac{3\log Y_\ell(x)}{\log Y_{3\ell}(x)},\qquad
 A_N(x)=\sum_{\substack{3\ell\le N\\\ell\ \mathrm{prime}}}
                      \frac{\log\ell}{\ell}b_\ell(x).
~~~

These use three consecutive blocks at their original spacing $\ell$. The earlier integral formula bounds the discrepancy from a log support ratio by $O(1)$. The following probability estimates apply directly to the observed sum, including when its size tends to zero. [Original merger sum and the integral formula](prime-width-block-mergers-in-the-original-cyclic-subset-sums.md)

* For any fixed $B>0$ and $1\le q<\infty$, uniformly over every $T$ with $|T|\ge p/N^B$, one has $\|A_N\|_{L^q(T)}\ll_{B,q}(\log N)^3/N^2$ as $p\to\infty$. This includes the generators of each subgroup of index at most a fixed power of $N$, after increasing $B$.
* Define $\Psi(v)=v^2/2$ for $0\le v\le\log3$ and $\Psi(v)=v\log3-(\log3)^2/2$ for $v\ge\log3$. For every $0<\kappa_0<1$ and $\epsilon>0$ there are $c>0$ and $p_0$, depending only on $\kappa_0,\epsilon$, such that for every $p\ge p_0$ and every $|T|\ge p^{\kappa_0}$,

~~~math
 \Pr_{x\in T}\left(A_N(x)>\Psi(\log(N/m))+\epsilon\right)
                         \le e^{-cN}.                                 \tag{1}
~~~

In particular, for any sequence with $|T|=p^{\kappa+o(1)}$, $0<\kappa\le1$, the upper bound in (1) holds with threshold $\Psi(\log(1/\kappa))+\epsilon$ and suitable $c,p_0$. At each order $r>\sqrt p$ dividing $p-1$, at most an $e^{-c_\epsilon N}$ fraction of its generators have $A_N>\tfrac12(\log2)^2+\epsilon$. The threshold is uniform in $r$, by $\varphi(r)\ge r^{1-o(1)}$. This is an upper-tail estimate for the generators at each prime. It permits isolated exceptions, including a generator minimizing the binary growth rate. The elementary totient bound follows, for instance, by splitting the primes dividing $r$ at a fixed cutoff in $\prod_{s\mid r,\ s\ {\rm prime}}(1-1/s)$. For the polylogarithmic-index assertion in the first conclusion one may use the elementary bound $r/\varphi(r)\le1+\log_2 r$: the $j$th distinct prime dividing $r$ is at least $j+1$, so the product of the factors $s/(s-1)$ is at most the number of distinct primes plus one.

## Expected collisions at every width

Write $\Delta_j=jL-\log Y_j$, the loss from injective binary words. It is nonnegative and nondecreasing in $j$, since $Y_{j+1}\le2Y_j$. At each width the following finite inequality holds:

~~~math
 \mathbb E_T(e^{\Delta_j}-1)\le (j-1)(2^j-1)/|T|.                    \tag{2}
~~~

Indeed, if $n_y$ binary words give $y$, then $2^j/Y_j\le 2^{-j}\sum_y n_y^2$ by Cauchy–Schwarz. Each ordered pair of distinct binary words at this width yields a nonzero difference polynomial over $\mathbb F_p$ of degree at most $j-1$. It vanishes at at most $j-1$ members of $T$. Summing over pairs and subtracting the diagonal gives (2).

For every fixed $q\ge1$, put $a_j=j2^j/|T|$. Then

~~~math
 \|\Delta_j\|_{L^q(T)}
   \ll_q \min\{a_j^{1/q},\,1+\log(1+a_j)\}.                           \tag{3}
~~~

The first inequality uses $t^q\ll_q e^t-1$ for $t\ge0$. For the second, $\Pr(\Delta_j>u)\le(1+a_j)e^{-u}$ by (2), so the positive part above $\log(1+a_j)$ has $q$th moment at most $\Gamma(q+1)$.

## The prime widths contributing to the moment

Let $w=3\ell$. Splitting and extending binary words give $0\le b_\ell\le\log3$. Since $\log Y_\ell\le\ell L$,

~~~math
                   b_\ell\ll \Delta_w/w .                              \tag{4}
~~~

For $\Delta_w\le wL/2$ use $-\log(1-\Delta_w/(wL))\le2\Delta_w/(wL)$, and otherwise use the upper bound $\log3$.

First sum over $w\le m$. The terms with $w\le m/2$ contribute $O_q(e^{-c_q m})$ in $L^q$, by (3), (4) and the triangle inequality. For $m/2<w\le m$, each coefficient $\log\ell/(\ell w)$ is $O(\log m/m^2)$. Write $v=m-w$, so that $a_w\le m2^{-v}$. For $0\le v\le\lceil\log_2 m\rceil$ the sum over these integer gaps of $1+\log(1+m2^{-v})$ is $O((\log m)^2)$. Beyond this range the sum of $(m2^{-v})^{1/q}$ is $O_q(1)$. Thus the whole prefix through $w\le m$ contributes $O_q((\log m)^3/m^2)$.

For $m<w\le N$ monotonicity gives $\log Y_w\ge mL-\Delta_m$. Hence

~~~math
 b_\ell\le \min\{\log3,\log(w/m)\}+O(\Delta_m/m).                    \tag{5}
~~~

Use the logarithmic inequality from (4) when $\Delta_m\le mL/2$, and the uniform bound otherwise. If $|T|\ge p/N^B$, then $N-m=O_B(\log N)$. There are at most $O_B(\log N)$ integer widths in (5), each with coefficient $O(\log N/N)$ and $L^q$ norm $O_{B,q}(\log N/N)$ by (3). Adding this to the prefix estimate proves the first conclusion.

For (1) let $m\asymp_{\kappa_0}N$. With probability at least $1-e^{-c m}$ all words of width $j_0=\lfloor m/2\rfloor$ are distinct. In fact there are fewer than $3^{j_0}$ nonzero signed polynomials of smaller degree than $j_0$, each vanishing at fewer than $j_0$ members of $T$, and $|T|\ge2^m$. On this event all mergers with $w\le j_0$ vanish. Between $j_0$ and $m$, (4) gives $b_\ell\ll\Delta_m/m$. The sum of prime weights between $j_0/3$ and $N/3$ is $O_{\kappa_0}(1)$ by the prime number theorem and partial summation. By (2), $\Pr(\Delta_m>\delta m)\le(1+m)e^{-\delta m}$ for each fixed $\delta>0$. Apart from an exponentially small fraction, the excess above the sum of the deterministic terms in (5) is therefore $O_{\kappa_0}(\delta)$.

Finally the prime number theorem and partial summation give, uniformly for $m\asymp_{\kappa_0} N$,

~~~math
 \sum_{m<3\ell\le N,\ \ell\ {\rm prime}}
 \frac{\log\ell}{\ell}\min\{\log3,\log(3\ell/m)\}
 =\int_0^{\log(N/m)}\min\{u,\log3\}\,du+o_{\kappa_0}(1).
~~~

The integrand before the logarithmic substitution is piecewise smooth with bounded variation on this bounded-ratio interval. The integral is exactly $\Psi(\log(N/m))$. Choosing $\delta$ sufficiently small and then $p$ sufficiently large proves (1). [Prime number theorem and partial summation used for these widths](prime-width-block-mergers-in-the-original-cyclic-subset-sums.md#uniformity-in-the-word-and-the-cutoff)

## Number of triples in the sampled fiber

For one integer $\ell\ge1$ with $3\ell\le N$, first choose $x$ uniformly from $T$. At that $x$, choose $u,v,w$ independently and uniformly from the **distinct endpoint values** of $\ell$ sites. Let $R$ count the triples of distinct-endpoint choices giving the observed value $u+x^\ell v+x^{2\ell}w$; entries of a triple may coincide. For $2^\ell\le|T|$ and all $t\ge0$,

~~~math
 \Pr\!\left(\log R>[3\ell\log2-\log|T|]_+ +t\right)
       \ll \ell e^{-t/4},\qquad
 \Pr(R>1)\ll \ell 2^{3\ell}/|T|.                                      \tag{6}
~~~

The probabilities include both the multiplier choice and the subsequent tuple choice. They also upper-bound the corresponding tails if one instead chooses uniformly among distinct **resulting values** after fixing $x$, since the tuple law weights each fiber by its size.

For the proof, write $r_y$ for the number of triples giving the value $y$ at $x$. Choose one canonical binary word for each $\ell$-site endpoint. Concatenating three such words injects distinct triples into binary words of width $3\ell$ and preserves their value. Therefore $C_x=\sum_y r_y(r_y-1)$ is at most the number of ordered pairs of distinct raw words of width $3\ell$ with the same value. As in (2),

~~~math
       \mathbb E_T C_x\le (3\ell-1)2^{3\ell}(2^{3\ell}-1)/|T|.
~~~

Conditionally on $x$, the mean of $R-1$ under the tuple law is $C_x/Y_\ell^3$. For $t\ge4\log2$, remove the event $\Delta_\ell>t/4$. Its probability is at most $2\ell e^{-t/4}$ by (2) and $2^\ell\le|T|$. On the other multipliers one has $Y_\ell^{-3}\le2^{-3\ell}e^{3t/4}$. Markov's inequality applied at half of $e^t\max(1,2^{3\ell}/|T|)$ now gives the first bound in (6). Smaller $t$ are covered by probability at most one. For the second bound remove just $\Delta_\ell>\log2$, use $Y_\ell^{-3}\le8\,2^{-3\ell}$ on the complement, and use $R-1\ge1$ when two triples occur.

For instance, take the generators of any subgroup of order $r>\sqrt p$. For all sufficiently large primes $2^\ell\le\varphi(r)$ simultaneously at every $3\ell\le N$. Given any fixed $\epsilon>0$, apart from a fraction $O(N^2 e^{-\epsilon N/8})$ of these generators, at every such integer width all but a fraction at most $e^{-\epsilon N/8}$ of their endpoint triples satisfy

~~~math
         \log R\le [3\ell\log2-\log\varphi(r)]_+ +\epsilon N .
~~~

This follows by applying (6) with $t=\epsilon N$, then Markov's inequality to the conditional fraction of violating triples and a union bound over the widths.
