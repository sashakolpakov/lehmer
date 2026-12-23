# The critical constant in a single-width Abel test

## The finite counts

At bit length $n=2^j$ for $j\ge4$, take primes $p$ and multipliers $x$ of order at least $n$. Let $S(I)$ be the natural log of the number of ordinary binary sums of the $x^i$ on positions $I\subseteq[0,n)$. Write

~~~math
                    s_j=\min_{p,x} S([0,n))/n .
~~~

For each pair select $q$ by comparing the first prime above $\sqrt n$ with the first prime above $2\sqrt n$. Use the one with larger $S(q[0,L))/L$, where $L=\lfloor n/q\rfloor$ for each candidate, breaking ties toward the smaller prime.

Fix $`0<\lambda`$ sufficiently small and $A>1$. For each $1\le t\le q$ count the nonzero steps $a\bmod q$ for which there is a nonempty $I$ supported in a translate of $a[0,t)\bmod q$ with

~~~math
                      S(I)\le |I|\min\{\lambda,A s_j\}.
~~~

Call the count $`N_{p,x}(t,A)`$. Define

~~~math
 \begin{aligned}
       C_j(A)&=\max_{p,x,\ 1\le t\le q}\frac{N_{p,x}(t,A)}{t},
       \\ \mathcal K(A)&=\limsup_{z\uparrow1}
         \left(\frac{\sum_{j\ge4}C_j(A)^{1/3}z^j/j}
                    {\ln(1/(1-z))}\right)^3 .
 \end{aligned}
~~~

All the inputs for one coefficient come from **that same bit length**, including its reference rate $`s_j`$.

**Theorem.** With an absolute implied constant,

~~~math
   \boxed{\displaystyle
           \mathcal K(A)\ll A\ln(2+A).}                               \tag{1}
~~~

There are two alternatives.

* Under uniform positive exponential growth, $\mathcal K(A)$ is bounded independently of $A$.
* If uniform growth fails, then $\mathcal K(A)\ge A$ for every fixed $A>1$.

In particular a strict bound $`\mathcal K(A)<A`$ for just one $A>1$ suffices. One can also take the liminf of the analogous logarithmic averages of the coefficients through $J$ in this test. The proved upper estimate misses the critical constant by a logarithmic factor in the **fixed rate multiplier** $A$. It has no growing factor in the index of the series.

## Upper estimates at each index

Let $`h_i`$ be the minimum positive log Mahler measure of an algebraic unit of degree at most $2^i$ and $`B_i=\ln(1/h_i)`$. The [degree estimate (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives

~~~math
         0\lt B_i\le 3\ln i-3\ln\ln i+O(1)
~~~

for all large $i$, and $`B_i`$ is nondecreasing. Take $`l_j=\lceil 12\log_2 j\rceil`$ at sufficiently large indices and put

~~~math
                    \Delta_j=B_{j+l_j}-B_{j-l_j}.
~~~

Two pointwise upper bounds will suffice.

~~~math
 \begin{aligned}
       C_j(A)&\ll A\ln(2+A)(1+\Delta_j)e^{\Delta_j},
       \\ C_j(A)&\ll \frac{j^3}{(\ln j)^2}.
 \end{aligned}                                                       \tag{2}
~~~

Indeed take the reference rate $\sigma$ at the larger length $`m_n`$ in the [finite comparison (1)](a-linear-count-at-the-minimum-rate-of-a-larger-prime-cycle.md#a-finite-comparison-of-ordinary-subset-sums). We need only $`n\le m_n\le 2^{j+l_j}`$. At the original and larger lengths,

~~~math
                   s_j\ll h_{j-l_j},\qquad \sigma\gg h_{j+l_j}.
~~~

For the first inequality use the [embedding box and prime comparison](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#charging-the-exceptional-bands) at degree at most $n/j^{12}$. If $`h_{j-l_j}\ge\ln\sqrt2`$, the trivial bound $\ln2$ suffices. Otherwise the same proof gives $`s_j\le h_{j-l_j}+O(j^{-11})`$ since the degree times its log is $o(n)$. For the second inequality apply the [common lift (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) when $\sigma$ is small. It gives a unit of degree at most $`m_n`$ and log measure at most $48\sigma$. Larger $\sigma$ requires only the absolute upper bound on $`h_i`$.

Now apply the finite comparison with multiplier $`\min(\lambda,A s_j)/\sigma`$. This is $`O(Ae^{\Delta_j})`$, proving the first bound of (2). It is also $`O(1/h_{j+l_j})\ll j^3/(\ln j)^3`$, proving the second. Taking $\lambda$ small enough ensures that the allowed threshold in this application is never exceeded.

## The logarithmic average at the cube root

We show that the indices with $`\Delta_j>1`$ contribute

~~~math
                  \sum_{\substack{j\le J\\\Delta_j>1}}
                           \frac{C_j(A)^{1/3}}{j}
                       \ll_A 1+(\ln J)^{1/3}.                        \tag{3}
~~~

Only large indices need be included. Group them into $`e^U\le j<e^{2U}`$ for dyadic $U$. Within this range each increment $`B_i-B_{i-1}`$ occurs in $O(U)$ of the differences, since $`l_j\ll U`$. The total of the increments used is $O(U)$ by monotonicity and the bound on $`B_i`$. Thus $`\sum\Delta_j\ll U^2`$ in this group.

There are $O(U^2)$ indices with $`1<\Delta_j\le U`$. Each contributes $`O_A((1+U)^{1/3}e^{-2U/3})`$ by the first line of (2). For $`\Delta_j>U`$ there are only $O(U)$ indices, each contributing $O(U^{-2/3})$ by the second line. This gives $`O_A(1+U^{1/3})`$ in the group. Summation over the dyadic $U$ proves (3).

On the remaining indices the first line of (2) gives $`C_j(A)\ll A\ln(2+A)`$. The contribution of (3) to the Abel numerator is $`O_A(1+\ln^{1/3}(1/(1-z)))`$, by summation through $X=(1-z)^{-1}$ and then on intervals $`2^i X<j\le2^{i+1} X`$ using $z^j\le\exp(-2^i)$. Thus for every fixed $A$ the exceptional contribution divided by $\ln(1/(1-z))$ tends to zero. The other indices give (1) with an absolute constant since $\sum z^j/j=\ln(1/(1-z))$.

## The lower constant

If uniform growth holds, the comparison rate $\sigma$ is bounded away from zero. The capped multiplier in the proof of (2) is then bounded independently of $A$, proving the first alternative.

Suppose growth fails. The [fixed-unit reduction](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) gives $`s_j\to0`$. For every fixed $A>1$, eventually $`A s_j<\lambda`$. At any minimizing pair take

~~~math
                          t=\lceil n/(A L)\rceil .
~~~

As $j\to\infty$ we have $qL/n\to1$, so $t\le q$ eventually and $(q-1)/t\to A$. For **every** step the first $t$ whole rows give $tL$ positions, and padding by zeros gives

~~~math
                     S(I)\le ns_j\le A s_j tL.
~~~

Thus $`\liminf_j C_j(A)\ge A`$. Both the logarithmic Abel average and the logarithmic partial average of the cube roots have liminf at least $A^{1/3}$. This proves the second alternative and the asserted test.

The same proof works if the count uses only the first $l$ whole rows for some $l\le t$, without any extra translate or deletions. The upper bound then follows by inclusion, and the lower bound already uses precisely these rows.
