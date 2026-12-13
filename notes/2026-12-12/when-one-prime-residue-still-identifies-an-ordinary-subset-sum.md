# When one prime residue still identifies an ordinary subset sum

Write $S_t(v)$ for the subset sums of the first $t$ powers of $v$, and $h_t(v)$ for their Shannon entropy under independent fair bits, in nats. Put $n=\lceil\log_2p\rceil$ and $Q=\ln p$. The following comparison follows the original multiplier through **all widths**, including the transition where reductions of distinct sums begin to merge.

Take primes $2^{n-1}<p<2^n$. Apart from $O(2^n/n^3)$ primes, the following holds simultaneously. Let $x$ have order greater than $2n^2$ and suppose $Y=|S_n(x)|<2^n$. Take a shortest nonzero signed relation at $x$ within this window, remove its initial monomial, and let $j$ be its width. For **any** monic irreducible factor $P$ of this word reducing to zero at $x$, write $\alpha$ for a complex root. It is a nontorsion unit. There is an absolute constant $C$ such that, with $b=j\ln3+C\ln(2n)$, for all $t\ge1$,
 
```math
 \begin{aligned}
 0&\le \min\{Q,\ln |S_t(\alpha)|\}-\ln |S_t(x)|\le b+C,
 \\ 0&\le \min\{Q,h_t(\alpha)\}-h_t(x)\le b+C\sqrt Q+C .
 \end{aligned}                                                         \tag{1}
```

Since $j\le 1+\log_2Y$, both errors are $o(Q)$ along **every** sequence with $\ln Y=o(n)$ on these primes. The degree and field may vary with the prime. The comparison uses the actual characteristic-zero binary experiment at each width. This avoids an extra condition such as $d\ln n=o(n)$ for a degree-$`d`$ source. [Earlier all-prime profile with a restriction on the first relation](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md)

There is also a statement about individual sums. Observe only the residue of a fair native endpoint $Z$ at $x$ and try to recover $Z$. Write $h=h_t(\alpha)$. For absolute $c>0$ and any $g>0$,

```math
 \begin{aligned}
 h\le Q-b-g&\quad\Longrightarrow\quad
       \Pr[\text{most likely lift is wrong}]
       \le 2e^{-c g^2/(h+g)}+e^{-g/2},
 \\ h\ge Q+g&\quad\Longrightarrow\quad
       \Pr[\text{any prescribed decoder succeeds}]
       \le 2e^{-c g^2/(h+g)}+e^{-g/2}.
 \end{aligned}                                                         \tag{2}
```

The first conclusion applies to a most likely lift with ties broken by any fixed rule. At slow multipliers the two thresholds differ by $o(\ln p)$. If instead the prior is uniform on the $V=|S_t(\alpha)|$ distinct sums, the fraction having another native lift is at most $V e^{b-Q}$ whenever $t\le n^2$. Thus one can track the actual distinct sums well beyond square-root-sized supports.

## The information in a fair binary sum

Here is a group estimate used in (1) and (2). Let $Z=\sum_i a_i B_i$ in any abelian group for arbitrary fixed directions $a_i$ and independent fair bits. With $\mu$ its law, $J=-\ln\mu(Z)$ and $h=\mathbb E J$, one has

```math
                 \Pr[|J-h|\ge u]\le 2e^{-c u^2/(h+u)}
                       \qquad(u>0).                                     \tag{3}
```

In particular $`\mathop{\mathrm{Var}}(J)\le C h`$, including for small $h$, by the moment-generating-function bound below. The parameter is the entropy of the observed sum, and can be much smaller than the number of input bits. For the integer affine walk, Eberhard and Varjú use an omitted-digit comparison to bound the variance by a constant times the word length. Here tensorization gives both tails on the entropy scale for arbitrary fixed additive directions. Related work on discrete groups treats continuous-time walks. [Eberhard and Varjú, section 2](https://arxiv.org/pdf/2003.08117#page=6) [Entropy tensorization](https://ocw.mit.edu/courses/18-465-topics-in-statistics-statistical-learning-theory-spring-2007/toc.pdf#page=111) · [Hermon, Huang, Pedrotti and Salez](https://arxiv.org/abs/2409.16869)

Put $f(z)=-\ln\mu(z)$ on its support and $F=e^{\lambda f(Z)}$, with $|\lambda|\le1/2$. For a given coordinate let $\nu$ be the other-bit sum law. On the edge starting at $z$ with $\nu(z)>0$, take $A,B$ to be the two endpoint masses $\mu(z),\mu(z+a_i)$, interchanging endpoints if necessary so $A\ge B$. Put $u=\nu(z)/(2A)$, $v=\nu(z)/(2B)$ and $r=B/A=u/v$. These are the posterior probabilities of the two corresponding bit values at their respective endpoints. Let $d(u)=u\ln(2u)+(1-u)\ln(2(1-u))$, extended continuously at the endpoints.

Define $`\mathop{\mathrm{Ent}} F=\mathbb E(F\ln F)-\mathbb E F\ln\mathbb E F`$. Tensorization bounds it by the sum of the expected one-bit entropies. By the two-point covariance bound on each edge, its contribution is at most $C\lambda^2\nu(z)(A^{-\lambda}+B^{-\lambda})(\ln r)^2$. The following inequality bounds the coefficient after division by $2A^{1-\lambda}$:

```math
 u(1+r^{-\lambda})(\ln r)^2
       \le C\bigl(d(u)+r^{1-\lambda}d(v)\bigr).
```

Indeed $u\le r$, so the left side is uniformly bounded, which suffices when $u$ is outside $[1/4,3/4]$. Inside this interval $r\ge1/4$, $v\ge u\ge1/4$, the logarithm is Lipschitz on $[1/4,1]$, and $(u-v)^2\le C(d(u)+d(v))$. After restoring the factor, charge the two terms to the two endpoints. Each endpoint is charged at most twice per bit, with the same divergence since $d(w)=d(1-w)$. Conditional on $Z=z$, the input is uniform on its fiber. The sum of the posterior one-bit divergences at $z$ is at most the divergence of the joint posterior from the uniform cube, by entropy subadditivity. The latter equals $f(z)$. Consequently

```math
       \mathop{\mathrm{Ent}}(e^{\lambda J})
            \le C\lambda^2\mathbb E[J e^{\lambda J}].
```

Writing $\phi(\lambda)=\ln\mathbb E e^{\lambda J}$ gives $(\phi/\lambda)'\le C\phi'$. Integration from zero on each side yields $\phi(\lambda)\le \lambda h/(1-C\lambda)$ for all sufficiently small $|\lambda|$, with an absolute range. Expanding at zero gives the variance bound. Exponential Markov applied with either sign gives (3). As an example, take $k$ independent copies of the binary weights $(1,2,3)$ at distinct base-seven places. The surprise is exactly $(3k-\mathrm{Bin}(k,1/4))\ln2$. Thus fluctuations of order $\sqrt h$ occur.

In particular $-\ln\max_z\mu(z)\ge c_1h$ with an absolute $c_1>0$. For large $h$ each atom is at most $e^{-h/2}$ or is contained in the event $J<h/2$, whose mass is exponentially small in $h$ by (3). For bounded $h$ every nonconstant fair sum has maximum atom at most $1/2$, by retaining one nonzero direction. For a constant sum both sides vanish. Thus the positive Shannon exponent in the [finite-field entropy doubling test](entropy-growth-across-doubling-bands-in-the-original-binary-word.md) bounds every individual atom as well.

## A single set of primes for all the sources and widths

For each signed host of width $j\le n$ and each nontorsion marked factor, $d=\deg P\le n$ and $\ln M(P)\le(\ln n)/2$ by the circle mean-square bound. Cyclotomic factors of the host have conductor at most $2n^2$ since $m\le 2\varphi(m)^2$. At a root of order greater than $2n^2$ none can be marked. The shortest-width bound follows by counting binary words in a prefix longer than $\log_2Y$.

At each $t\le n^2$ use two laws chosen before examining the primes. One is the fair word law. The other is uniform on one representative per distinct native endpoint. Under either law write $\mu$ for the native endpoint distribution and $\mu_p$ for its reduction at a specified root. For two independent draws, the excess collision probability is

```math
       D_p=\mathbb E_{Z\sim\mu}\big[\mu_p(\bar Z)-\mu(Z)\big]\ge0 .
```

For a particular difference $W$ nonzero at $\alpha$, a collision at any reducing root costs a prime divisor of its nonzero absolute norm, whose logarithm is at most $d\ln(2t)+(t-1)\ln M(P)$. Thus the sum over dyadic primes of the maximum $D_p$ over reducing roots is $O(n\ln(2n))$ for each law, factor and width. This follows by bounding the maximum by the expectation of the indicator that *some* root gives an extra collision. Markov's inequality at threshold $3^j n^{12}2^{-n}$, summed over at most $3^j$ hosts of each width, $n$ factors per host, two laws and $n^2$ observation widths, costs $O(2^n/n^3)$ primes. By increasing $C$ the surviving bounds are at most $e^{b-Q}/4$.

For $t>n^2$ the reduced fair collision probability cannot exceed its value at $n^2$, by convolution. The native collision probability there is at most $2^{-2n}$ for large $n$, uniformly over the nontorsion factors. Indeed the native atom bound is $\exp[-n^2 I(H)]$ with $H=\ln M(P)$, $I$ increasing and $I(H)/H\to1$ at zero. Dobrowolski's theorem gives $H\gg(\ln(2n))^{-3}$. Hence $D_p\le e^{b-Q}$ also at every later fair width. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dobrowolski's theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

For uniform representatives up to $n^2$, the reduced collision probability is at most $1/V+e^{b-Q}$. Cauchy–Schwarz gives $|S_t(x)|\ge V/(1+Ve^{b-Q})$. Each nonunique representative contributes at least $1/V^2$ to the ordered off-diagonal probability, giving the stated fraction. At later widths use the fair collision bound at $n^2$ and monotonicity of the support. This proves the support estimate in (1).

## Entropy and decoding after reduction

Set $\delta=e^{b-Q}$. The log ratio between the reduced mass at $\bar Z$ and $\max(\mu(Z),1/p)$ is at most $\ln(1+p[\mu_p(\bar Z)-\mu(Z)])$. Taking expectations gives
```math
       h_t(x)\ge\mathbb E\min(J,Q)-\ln(1+p\delta).
```
The reverse upper bound by $\min(h,Q)$ follows from deterministic reduction. Replacing the clipped expectation by $\min(h,Q)$ costs at most $C\sqrt Q+C$. For $h\le2Q$ use the variance bound and the Lipschitz property of clipping. For $h>2Q$ use $(Q-J)_+\le (J-h)^2/[4(h-Q)]$. This proves (1).

For a most likely decoder to fail at an endpoint of surprise at most $a$, the extra mass in its residue must be at least $e^{-a}$. Hence its error probability is at most $\Pr(J>a)+\delta e^a$. Conversely, any decoder can correctly label at most $p$ native endpoints, so its success probability is at most $\Pr(J<a)+p e^{-a}$. Apply (3) with $a=h+g/2$ in the first case of (2) and $a=h-g/2$ in the second.

In particular let $\ln Y=o(n)$ along the surviving primes. The support bound at $t=n$ gives $\ln|S_n(\alpha)|=o(n)$, so the native atom bound forces $H\to0$. At $t=\lceil Q/I(H)\rceil=(1+o(1))Q/H$, the native Shannon entropy is at least $Q$ by the same atom bound. Equation (1) gives both $h_t(x)=Q-o(Q)$ and $|S_t(x)|=p^{1-o(1)}$, uniformly along such sequences. This determines a width by which almost all logarithmic support has been gained. At the original width $n$, a uniform positive lower bound for $\ln|S_n(x)|/n$ is still missing.

## A product bound involving only two counts in the prime field

Write $F(n)=(\ln n/\ln\ln n)^3$ for large $n$. There are absolute constants $A,C$ such that on the same type of density-one set of primes, **at every** $x$ of order greater than $2n^2$, with $L=\lceil A n F(n)\rceil$,

```math
        |S_n(x)|\,|S_L(x)|\ge p/n^C,\qquad
        \Pr[G_n(x)=0]\,\Pr[G_L(x)=0]\le n^C/p .                    \tag{4}
```

Here $G_m$ is the difference of two independent fair words of width $m$. This does not require choosing a short relation at the observed multiplier. In particular $|S_n(x)|\le p^\epsilon$ forces $|S_L(x)|\ge p^{1-\epsilon}/n^C$ at the very same $x$.

For a nontorsion unit factor $P$ of a nonzero width-$`n`$ signed word, Dobrowolski's full bound gives $\ln M(P)\gg 1/F(n)$ uniformly, including bounded degrees by finiteness at bounded measure. The native atom estimate therefore gives $\Pr[P\mid G_L]\le 2^{-n}$ for $A$ large enough. Draw $W=G_n$ and $V=G_L$ independently. For each fixed prime and eligible root $x$, whenever $W\ne0$ and $W(x)=0$, choose a nontorsion monic factor $P$ of $W$ marked at $x$, after trimming. If $V(x)=0$ and $P\nmid V$, the prime divides a nonzero resultant. Writing $c_m=\Pr[G_m(x)=0]$, for this prime the event that **some** eligible root gives a nonzero resultant in this way has probability at least $(c_n-2^{-n})(c_L-2^{-n})_+$, even when $x$ is chosen to maximize this expression before the draw.

For fixed $W,V$ the number of such primes in the dyad is polynomial in $n$. Indeed there are at most $n$ factors, and each nonzero resultant has log magnitude at most $n\ln(2L)+L\ln(n)/2$. This bound also covers $V$ with leading or trailing zero coefficients; $V=0$ gives no such event. Average over the two draws and apply Markov to see that the maximum product above is at most $n^C/2^n$ apart from $O(2^n/n^3)$ primes. Adding back the diagonal gives (4), using $|S_m|\ge 1/c_m$. Intersecting the two good sets preserves the exceptional-prime bound. [Dobrowolski's lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## The exact threshold for a fixed multiple of the original width

For a nontorsion algebraic unit let $s(\alpha)=\lim_{t\to\infty}\ln|S_t(\alpha)|/t$. Concatenation makes the limit the infimum over widths. Put $`s_*=\inf_\alpha s(\alpha)`$. For each real $k\ge1$, measure at each prime the minimum over $\mathop{\rm ord}_p(x)>2n^2$ of

```math
        \min\left(1,\frac{\ln (|S_n(x)|\,|S_{\lceil kn\rceil}(x)|)}
                               {\ln p}\right).
```

Its essential lower limit over primes is exactly
```math
                        \min(1,(1+k)s_*/\ln2).                         \tag{5}
```
Here the essential lower limit is the supremum of the lower limits after discarding sets of primes of relative density zero. For example, (4) achieves $p^{1-o(1)}$ in the product using a width multiplier of order $F(n)$. Equation (5) shows that the infimum of the *fixed* multipliers achieving $p^{1-o(1)}$ on a density-one set is $`\ln2/s_*-1`$, with value infinity if $`s_*=0`$. When finite, the endpoint itself works. The known bound $`s_*\le\ln(1.17629)<(\ln2)/4`$ puts this threshold above the domain endpoint $k=1$. Positivity of $`s_*`$ is equivalent to Lehmer's conjecture. [Binary support infimum and gap equivalence](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy)

Indeed, fix $\epsilon>0$. Wherever the product is below $p^{1-\epsilon}$, monotonicity gives $|S_n(x)|\le p^{(1-\epsilon)/2}$. At the shorter prefix of width $n-1=\lfloor\log_2p\rfloor$ the support is also this small. Choose a fixed cutoff exponent strictly between $(1-\epsilon)/2$ and $1/2$. The square-root-scale factor theorem at that cutoff supplies, outside a relative-density-zero set, a marked nontorsion unit factor of degree at most $n$ and bounded measure for the shorter prefix. [Square-root-scale factor theorem](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md) · [Count of bounded-measure polynomials](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

The list of all such bounded-measure, degree-at-most-$`n`$ labels has size $e^{o(n)}$. For each use uniform representatives at the two observed widths. The same norm count and Markov argument as in (1), now weighted uniformly over this list, bounds every excess collision probability by $p^{-1+o(1)}$ outside $O(2^n/n^3)$ further primes. Thus for $t=n,\lceil kn\rceil$ one has $`\ln|S_t(x)|\ge\min(Q,t s_*)-o(n)`$, since the native support is at least $`e^{t s_*}`$. This gives the lower bound in (5) wherever the product is below $p^{1-\epsilon}$. Elsewhere the clipped exponent is at least $1-\epsilon$. Let $\epsilon$ decrease to zero, using a diagonal density-one set. One may take the common good set for all positive integer tolerances $1/j$ by starting its $`j`$th condition after the relative frequency of the union of the first $j$ exceptional sets is below $1/j$.

Conversely fix a unit with $`s(\alpha)<s_*+\epsilon`$. On a positive proportion of each large dyad it has a reduction $x$ of order above $2n^2$. Split primes have positive density and the excluded low orders divide the product of the nonzero norms of $\alpha^i-1$ through $2n^2$, of log magnitude polynomial in $n$. For both observed widths the modular support cannot exceed the native support. These primes give the upper bound in (5) as $\epsilon\downarrow0$, even after discarding any density-zero set. [Split-prime and order estimate](counting-one-binary-collision-through-successive-squarings.md#split-reductions-in-the-absence-of-a-gap)
