# Binary entropy after arbitrary erasures at subpower orders

Let $R(p)=p^{o(1)}$ be any prescribed order cap and $n=\lceil\log_2p\rceil$. For a set $J\subseteq\{0,\ldots,n-1\}$ of $m$ sites, take independent fair bits and put

~~~math
                 W_J(z)=\sum_{j\in J}\varepsilon_j z^j.
~~~

At a set of primes of relative density one the following holds simultaneously for every multiplier $x$ of order $r\le R(p)$ and every nonempty $J$, including masks chosen using $p$ and $x$. For $s=1,2$, with $H_s$ the Shannon or collision entropy in nats and $\zeta_r$ a primitive complex $r$th root,

~~~math
      0\le H_s(W_J(\zeta_r))-H_s(W_J(x))=o(m).                         \tag{1}
~~~

In particular, at every $n\le r\le R(p)$ all these masks have at least $\exp((1/5-o(1))m)$ subset sums. If $r/n\to\infty$, or the smallest prime factor of $r\ge n$ tends to infinity, then the collision entropy and log support of every mask are $(\ln2-o(1))m$. Both assertions use the original width. The earlier comparison for rough orders allowed a mask prescribed before examining the primes. [Entropy of distinct complex roots](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Rough orders and prescribed masks](../2026-12-15/the-sharp-wide-digit-entropy-of-distinct-roots-of-unity.md)

There is also a range of exact transfer. Define $h(t)=-t\ln t-(1-t)\ln(1-t)$ and let $\theta_*=0.22709219\ldots$ be the solution in $(0,1/2)$ to $h(\theta_*)+\theta_*\ln2=\ln2$. For any fixed $0<\theta<\theta_*$, every mask of size $m\le\theta n$ has exactly the native equality partition of its binary words. At every $m\le2\lfloor\theta n\rfloor+1$, (1) holds for **every** Rényi entropy $0\le s\le\infty$, including log support and negative log largest atom. One may take a single density-one set and all fixed $\theta<\theta_*$. A larger allowed proportion of retained sites in this exact-partition assertion has not been excluded.

## Counting new equalities across a whole prime interval

Use dyads $X=2^{n-1}<p<2X$, omitting the prime two. Write $Q=\ln X$. Over a dyad the supremum $R_X$ of the caps is $X^{o(1)}$, so $D_X=\sum_{r\le R_X}\varphi(r)=X^{o(1)}$ (use $D_X\ge1$). For any signed polynomial $F$ of degree below $n$ with $F(\zeta_r)\ne0$, the nonzero integer norm of $F(\zeta_r)$ has absolute value at most $n^{\varphi(r)}$. Here signed means coefficients in $\{-1,0,1\}$. At a prime where $F$ vanishes at $k$ distinct order-$r$ generators, the norm is divisible by $p^k$. In fact the cokernel of multiplication by $F$ on $\mathbb Z[T]/(\Phi_r)$ surjects onto the product of the $k$ residue fields by evaluation. Consequently there are at most $\varphi(r)\ln n/Q$ such prime-generator pairs over the dyad for this $F$. A native equality transfers at every mark of the same order by monic division. [Weighted cyclotomic resultant count](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#transfer-to-prime-cycles)

There are at most $(n+1)\exp(n[h(\theta)+\theta\ln2])$ signed polynomials of weight at most $\theta n$. Summing over these polynomials and all orders bounds the number of primes admitting any new such relation by

~~~math
                 X^{(h(\theta)+\theta\ln2)/\ln2+o(1)}.                 \tag{2}
~~~

Outside this set any two words differing at most $\lfloor\theta n\rfloor$ sites agree modulo $p$ if and only if they agree natively. For a single set valid for all fixed $\theta<\theta_*$, use $\theta_X\uparrow\theta_*$ sufficiently slowly that (2) is $o(X/Q)$, or diagonalize over a fixed increasing sequence. This proves the sparse assertion.

Write $J_2(J,z)=\Pr(W_J(z)=W'_J(z))$ for the collision probability of two independent words. Given the full site set $I$, average the norm count over these two words, separately for each order, and sum over $r$. The sum over all primes and marks of the absolute excess $J_2(I,x)-J_2(I,\zeta_r)$ is at most $D_X\ln n/Q$. With relative probability $1-o(1)$ among dyadic primes, every mark therefore has excess at most $X^{-1}\exp(o(n))$. For instance remove primes whose summed excess is more than $e^{\sqrt Q}$ times the mean, using the prime number theorem. If the errors in the two words vanish on the complement of $J$, their full-word difference is precisely the difference on $J$. This independent event has probability $2^{-(n-m)}$. Thus, uniformly in every mask,

~~~math
  0\le J_2(J,x)-J_2(J,\zeta_r)
      \le 2^{n-m}\big(J_2(I,x)-J_2(I,\zeta_r)\big)
      \le 2^{-m}\exp(o(n)).
~~~

The native collision probability is at least $2^{-m}$. The entropy loss is therefore $o(n)$, which is $o(m)$ if $m\ge\theta n$ for any fixed $\theta>0$. Below that size choose $\theta<\theta_*$ and use exact transfer.

## Shannon entropy under restriction of the mask

For each $r$ let $A$ be the set of distinct native full-word values and $w$ their fair-word probability law. For $b\in A$ let $N_{p,x}(b)$ count the elements of $A$ reducing to the same residue as $b$. For each ordered pair of distinct native values use one representing word per endpoint in the norm count. Weight the first endpoint by $w(b)$ and sum over the second. Summing the resulting weighted quantities $\sum_b w(b)(N_{p,x}(b)-1)$ over primes and marks costs at most $2^nD_X\ln n/Q$, since $|A|\le2^n$. The dyadic mean over primes is $\exp(o(n))$. Off a relative $o(1)$ set the bound $\exp(o(n))$ holds for every mark, by the same Markov threshold. Jensen's inequality gives

~~~math
 H(W_I(\zeta_r)\mid W_I(x))
       \le\sum_b w(b)\ln N_{p,x}(b)
       \le\ln\sum_b w(b)N_{p,x}(b)=o(n).
~~~

Condition also on the independent native sum on $I\setminus J$. Its reduction is then known. Subtracting both known complementary sums gives

~~~math
 H(W_J(\zeta_r)\mid W_J(x))
    =H(W_I(\zeta_r)\mid W_I(x),W_{I\setminus J}(\zeta_r))
    \le H(W_I(\zeta_r)\mid W_I(x)).
~~~

Since reduction is deterministic the conditional entropy equals the loss. Exact sparse transfer gives (1) also for Shannon entropy. Dyadic exceptional fractions tending to zero give natural relative density zero on summation. For each fixed $A>0$ these results can also be taken at relative density one within each dyadic progression $p\equiv1\pmod r$, uniformly for $r\le(\ln X)^A$ in the cap. Indeed each Markov exception fraction is at most $e^{-\sqrt Q}$, and (2) at fixed $\theta<\theta_*$ saves a fixed power. Diagonalize sufficiently slowly for the moving threshold. Siegel–Walfisz supplies $\asymp X/(\varphi(r)\ln X)$ progression primes. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

## From agreement distances to all Rényi entropies

Put $t=\lfloor\theta n\rfloor$. In a modular fiber of the words on $J$, choose one word for each different native endpoint. Every two selected words have Hamming distance at least $t+1$. If there are $B$ words, summing distances over unordered pairs gives

~~~math
          (t+1)B(B-1)/2\le mB^2/4.
~~~

Indeed at each site with $a$ ones the contribution is $a(B-a)\le B^2/4$. At $m\le2t+1$ this gives $B\le 2(t+1)/(2(t+1)-m)\le2(t+1)$. A map with at most $B$ preimages per value loses at most $\ln B$ of any Rényi entropy: apply the power-mean inequality on each fiber, the chain rule at order one, and the support and peak bounds at the endpoints. This includes the native fair law however unequal its endpoint weights may be. For $m>t$ the loss $O(\ln n)$ is $o(m)$, and it is zero for $m\le t$.

For completeness, the native near-full min-entropy estimate at $r/n\to\infty$ works on every subset of the interval. Its phase interpolation bound allows arbitrary complex coefficients, so set the coefficients outside $J$ to zero. The subsequent binary Fourier estimate is on the $m$ retained sites. It bounds the maximum atom by $4\exp[-m(\ln2-o(1))]$ uniformly when $m\to\infty$. For bounded $m$ every mask is eventually dissociated. Indeed, on the support of a proposed signed relation prescribe target character phases equal to one except for a single minus one. The interpolation error tends to zero, so each of these boundedly many phases tends to its target. Their product with the exponents given by the signs would tend to minus one, whereas the relation forces it to be one. For rough $r$ the native bound on arbitrary sets of distinct roots already gives the stated rate. Combine these native bounds with (1). The all-prime estimate for $r/n$ in compact positive intervals is known, with a constant depending on the interval. The density-one results above supply sharper entropy rates at intermediate orders and leave the all-prime positive rate for unbounded $r/n$ open. [Native phase interpolation](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#choosing-the-phases-on-a-short-interval) · [All-prime compact order band](../2026-12-09/fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)
