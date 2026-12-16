# A lower bound for the cyclic modular density from ordinary word fibers

Write $N_p=\lceil\log_2p\rceil$. For $x\in\mathbb F_p^\times$ let $m_\delta(p,x)$ be the first width at which subset sums on $1,x,\ldots,x^{m-1}$ occupy at least $p^\delta$ residues. Write $L=\log p$ and $F(L)=(\log L/\log\log L)^3$. For each fixed $0<\delta<1/2$, there is a density-one set of primes on which, uniformly over every $x$ of order at least $N_p$,

~~~math
             m_\delta(p,x)\le(4\delta/9+o(1))\,L F(L).                 \tag{1}
~~~

In fact at every fixed width coefficient strictly greater than $4\delta/9$ the fair binary word has collision probability at most $p^{-\delta}$. For $\delta<1/3$ the same width coefficient gives the stronger estimate that **every individual endpoint** has probability at most $p^{-\delta}$. The proofs count genuinely different algebraic relations appearing at the same residue. The estimates hold also for prescribed sets of nonconsecutive positions, with an order condition depending on their span.

The component with particularly slow ordinary words at natural width was already known to reach $p^{1-o(1)}$ residues at a width depending on its lifted polynomial. Here one fixed width works for all eligible multipliers, with at most $X^{2\delta+o(1)}$ exceptional primes in $(X,2X]$ for collisions and $X^{3\delta+o(1)}$ for maximum atoms at any fixed admissible width coefficient. [Earlier estimate along slow sequences](../2026-12-09/how-many-subset-sums-a-slow-multiplier-reaches-at-longer-widths.md)

## A finite estimate for one set of positions

Fix a dyad $X<p\le2X$. Let $E$ be a specified set of $k$ integer positions. Translate its least position to zero, and let its span be $J=1+\max E$ in this normalization. Write $\mu_{p,x}$ for the law of $W(x)$, where $W(T)=\sum_{j\in E}B_j T^j$ has independent fair bits. For a monic noncyclotomic irreducible unit polynomial $P$ of degree below $J$, define

~~~math
 b = \max\left(2^{-k},\sup_{P,R}\Pr(W\equiv R\bmod P)\right).
~~~

Here $R$ runs over characteristic-zero residue classes and an empty supremum is zero. For any $t\ge2b$, the number of pairs $(p,x)$ of order $r$ with $\varphi(r)\ge J$ violating the indicated probability bound satisfies

~~~math
 \begin{aligned}
 \#\{(p,x):\textstyle\sum_s\mu_{p,x}(s)^2>t\}
       &\ll \frac{J\log(2k)}{t^2\log X},\\
 \#\{(p,x):\textstyle\max_s\mu_{p,x}(s)>t\}
       &\ll \frac{J\log(2k)}{t^3\log X}.                              \tag{2}
 \end{aligned}
~~~

For the common counting argument, fix two differences $D,V$ of sampled word polynomials, each having at most $k$ coefficients of magnitude one and degree below $J$. Discard samples with $D=0$, strip off powers of $T$ and normalize its leading sign. The distinct irreducible factors of the remainder are monic unit polynomials with degree sum below $J$ and sum of logarithmic measures at most $(\log k)/2$ by the circle mean-square bound. For each such factor $P$ with $P\nmid V$, the nonzero resultant satisfies

~~~math
       \log|\operatorname{Res}(P,V)|
          \le (\deg P)\log k+(J-1)\log M(P).
~~~

If $V=0$ there are no such factors. Each common root of $P,V$ modulo $p$ costs a factor of $p$ in the resultant since the determinant of multiplication by $V$ on $\mathbb Z[T]/P$ is divisible by $p$ to at least its nullity modulo $p$. Thus any fixed tapes can pay for at most $O(J\log(2k)/\log X)$ distinct pairs at which a marked factor of $D$ fails to divide $V$ but $V(x)=0$. Under $\varphi(r)\ge J$, the marked factor cannot be cyclotomic: if $\Phi_j(x)=0$ modulo $p$, then $x^j=1$, so $r\mid j$ and $\varphi(j)\ge\varphi(r)$. [Resultant counting at the natural width](../2026-12-09/the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

For the first line take $D,V$ from disjoint pairs of independent words. At a given pair $(p,x)$ abbreviate the collision probability by $c$. The probability $D\ne0$ and $D(x)=0$ is $c-2^{-k}$. Choose any marked factor $P$ there as a function of the first pair. The unconditioned probability that $P\mid V$ is the sum of squares of the native word probabilities modulo $P$, at most $b$. Thus the marked pair consumes at least $(c-2^{-k})(c-b)\ge t^2/4$ in the expected budget if $c>t$.

For the second line choose an endpoint $s$ of maximum probability $v$ separately at each $(p,x)$. For independent $W_1,W_2,W_3$, put $D=W_2-W_1$, $V=W_3-W_1$. The probability $W_1(x)=W_2(x)=s$ and $D\ne0$ equals $v(v-2^{-k})$. After seeing these two tapes, choose a marked factor $P$ of $D$. The conditional probability that $P\mid V$ is bounded by $b$, even though the anchor $W_1$ has already been fixed. Therefore the probability $W_3(x)=s$ and $P\nmid V$ is at least $v-b$. A pair with $v>t$ thus consumes at least $t^3/4$. This proves (2) and permits the heavy endpoint to depend on both the prime and multiplier.

## The height estimate and the order cutoff

Put $w=\log X$ and take consecutive positions of width $k=J=\lceil Cw F(w)\rceil$ with $C>4\delta/9$. For any monic noncyclotomic unit $P$ of degree below $J$, the native peak bound is $\exp[-k I(H)]$, where $H=\log M(P)$, $I$ is increasing, and $I(H)=H+O(H^2)$ near zero. Louboutin's degree bound, with bounded degrees handled by finiteness below any fixed measure cap, then yields

~~~math
       I(H)\ge (9/4-o(1))\left(\frac{\log\log J}{\log J}\right)^3,
       \qquad b\le X^{-(9/4)C+o(1)}.
~~~

Here $\log J\sim\log w$ and $\log\log J\sim\log\log w$. The native peak bound uses the number $k$ of occupied sites and remains valid for arbitrary gaps. [Peak bound through gaps](../2026-12-13/what-one-large-binary-fiber-forces-on-the-common-factors-of-its-returns.md#a-peak-bound-that-survives-arbitrary-gaps) · [Louboutin's refinement of Dobrowolski's estimate](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf#page=109)

For consecutive positions the same argument includes every eligible order, even when its totient is small. Indeed every possible marked cyclotomic $\Phi_s$ satisfies $s\ge r\ge N_p$. Write $n=\lfloor\log_2 X\rfloor$, so $n\sim w/\log2$. We only need to consider $\varphi(s)<J$. The elementary inequality $s/\varphi(s)\le1+\log_2s$ then gives $s\ll J\log(2J)$. Uniformly throughout this range Landau's totient bound gives $\varphi(s)\ge(e^{-\gamma}-o(1))s/\log\log n$. If $s> n(\log\log n)^2$, then $\varphi(s)/n\to\infty$. The first $\varphi(s)$ powers of a primitive complex $s$th root are rationally independent, so these bits alone have peak $2^{-\varphi(s)}=X^{-\omega(1)}$. Adding independent bits can only decrease the peak. [Minimal order of the totient](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/209/0/114968/large-values-of-n-varphi-n-and-sigma-n-n)

For $n\le s\le n(\log\log n)^2$, let $h=\lfloor J/s\rfloor$. On each of the first $\varphi(s)$ residue classes modulo $s$, retain exactly $h$ sites. Their digit sum has the $\operatorname{Binomial}(h,1/2)$ law; the primitive-root powers at the retained classes are rationally independent. Hence the native peak is at most $[2^{-h}\binom{h}{\lfloor h/2\rfloor}]^{\varphi(s)}$. Since $\log h=(3+o(1))\log\log n$ uniformly here, Stirling's formula bounds its negative logarithm below by

~~~math
     \varphi(s)\big(\tfrac12\log h-O(1)\big)
          \ge (3e^{-\gamma}/2-o(1))n.
~~~

The constant $3e^{-\gamma}/2$ exceeds $\log 2$. Thus all the marked cyclotomic factors have native peak at most $X^{-1-c}$ for some absolute $c>0$ at sufficiently large $X$. This step uses the repetitions in the original binary word.

Take $t=(2X)^{-\delta}$. At every eligible mark all its possible factors, including the cyclotomic ones, now have peak at most $t/2$ for large $X$. The proof of (2) therefore applies to these marks at once, with $X^{2\delta+o(1)}$ exceptions for the collision estimate and $X^{3\delta+o(1)}$ for the maximum atom estimate. Cauchy–Schwarz gives at least $p^\delta$ endpoints from the first estimate. Sending $C$ down to $4\delta/9$ on successive dyadic tails proves (1).

For prescribed gapped sets of $k=\lceil Cw F(w)\rceil$ sites of span $J=w^{1+o(1)}$, one still has $\log J\sim\log w$ and hence the same quantitative exceptions for marks with $\varphi(r)\ge J$. To get all eligible marks on a density-one set of primes, remove those primes with a divisor $r$ of $p-1$ between $N_p$ and $O(J\log(2J))$. Ford's shifted-prime divisor estimate and his Theorem 1(v) remove a relative $o(1)$ because the endpoint logarithms are asymptotic. This last estimate for arbitrary gapped sets need not have a power saving. One can use $X^{o(1)}$ prescribed sets simultaneously by adding their quantitative exception counts and using the maximum span in the order exclusion. [Ford, Theorems 1(v) and 6](https://arxiv.org/pdf/math/0401223) · [Order exclusion for ordinary subset sums](../2026-12-15/the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

## A smaller exceptional set for the support at a slow original multiplier

There is an absolute $\delta_0>0$ with the following improvement. Fix **any** $0<\delta<1$ and $C>4\delta/9$. At the same width $J=\lceil Cw F(w)\rceil$, all but $X^{\delta+o(1)}$ pairs $(p,x)$ satisfying

~~~math
              \operatorname{ord}_p x\ge N_p,\qquad
              Y_{N_p}(x)\le p^{\delta_0}
~~~

have fair collision probability at most $p^{-\delta}$, hence at least $p^\delta$ distinct endpoints. In particular for fixed $0<\delta\le\delta_0$ the number of eligible pairs at which the **support** misses $p^\delta$ at width $J$ is at most $X^{\delta+o(1)}$, without any extra assumption at the natural width.

Choose $\delta_0$ sufficiently small in the deterministic inverse theorem at the natural width. It gives each such pair a marked monic irreducible nontorsion unit polynomial $P$ with degree at most $N_p$ and a fixed absolute bound on its Mahler measure. The bounded-measure census puts all possible $P$ for this dyad on one list of size $\exp(O(w/\log w))=X^{o(1)}$. [All-prime degree and measure bound (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Subexponential count at fixed measure](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For a fixed listed $P$, let $c_P$ be the native collision probability at width $J$ and $c_{p,x}$ the modular one. The previous native bound gives $c_P=o(X^{-\delta})$ uniformly. Every native collision remains a modular collision at each marked root of $P$. For a signed difference $V$ with $P\nmid V$, its nonzero resultant pays for every prime and root at which it causes an additional collision. Averaging this time over just **one** difference yields

~~~math
     \sum_{X<p\le2X}\sum_{x:P(x)=0\ (p)}(c_{p,x}-c_P)
       \le \frac{(\deg P)\log J+(J-1)\log M(P)}{\log X}
       \ll \log J+F(w).
~~~

Consequently each listed polynomial accounts for only $X^{\delta+o(1)}$ pairs with $c_{p,x}>p^{-\delta}$. Summing over the list proves the claim. For $\delta\le\delta_0$, monotonicity gives $Y_{N_p}\le Y_J<p^\delta\le p^{\delta_0}$ at every support failure, so the list already includes it. The same argument keeps the polynomial exceptional count if $C$ tends sufficiently slowly to $4\delta/9$.

## The resulting lower bound on density modulo seven

In the cyclic Lambert series whose cutoff is $2^{m_\delta-1}$, the natural density $D(p,x,\delta)$ of nonzero coefficients modulo seven has order $m_\delta^{-\kappa}(\log m_\delta)^{-3/2}$, where $\kappa=1-(1+\log\log2)/\log2$. By (1), for every fixed $0<\delta<1/2$ the following holds on a density-one set of primes for every eligible $x$:

~~~math
 D(p,x,\delta)\gg_\delta
      (\log p)^{-\kappa}(\log\log p)^{-3/2}
       \left(\frac{\log\log\log p}{\log\log p}\right)^{3\kappa}.
~~~

This uses the arithmetic height bound and a finite-field estimate independent of the divisor-density theorem. The remaining loss relative to the sufficient lower bound is the displayed iterated-log factor. Establishing a positive growth exponent at width $N_p$ remains open. [Cyclic Lambert series and its two-sided density theorem](../2026-12-15/how-close-the-score-lambert-series-is-to-modular-forms-in-density-modulo-seven.md#a-modular-coefficient-density-for-ordinary-binary-subset-sums)
