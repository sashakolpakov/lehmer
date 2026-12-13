# Distance travelled by the random walk on the original power generators

On $C_p$ take the undirected Cayley graph with all the generators $\pm y^i$, $0\le i<n=\lfloor\log_2p\rfloor$. Distance counts the fewest generator steps, with arbitrary repetition. At each time the walk holds with probability one half and otherwise chooses a uniformly random signed generator. Let $X_t$ be its position when started at zero, and $K$ the number of binary subset sums of the $n$ powers.

The uniform Lehmer bound is equivalent to **positive expected speed up to the original width**. More precisely, there must be an absolute $c>0$ and a set of primes of relative natural density one such that, at every sufficiently large prime in that set and every $y$ of order greater than $p^{1/3}$,

```math
                        \mathbb E\,d(0,X_n)\ \ge\ cn .
```

This uses the ordinary word metric on the explicit generating set. The statements below also show that, under the same condition, with probability tending to one every segment of the random path of length at least $C\ln n$ has endpoint distance at least a fixed positive fraction of its length. The finite-group problem is to prove such a positive speed with constants uniform in $p$ and $y$. [Finite-field formulation](https://arxiv.org/abs/1810.13363) · [High-order quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1319)

## The finite inequalities

All arguments apply to any list of $n$ generators of a finite abelian group. Write $P$ for the lazy walk above and $b$ for the largest number of sites on which all binary subset sums are distinct. Use the following established comparison,

```math
       K^{-1}\le P^n(0,0)\le ((1+e^{-1})/2)^b,\qquad
       K\le\sum_{j=0}^b \binom nj .
```

The Fourier eigenvalues of $P$ are nonnegative by laziness, so $P^n(0,0)$ is also the maximum endpoint probability. [Fourier proof and the sharp finite-rank version](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md)

Put $D_t=d(0,X_t)$. Changing one independent step changes $D_t$ by at most two, since translation is an isometry and the group is abelian. The bounded-differences inequality implies $P^n(0,0)\le\exp(-(\mathbb E D_n)^2/(2n))$. Consequently

```math
                 \ln K\ \ge\ \frac{(\mathbb E D_n)^2}{2n}.
```

Conversely, suppose $\ln K\ge\delta n$. The binomial inequality gives $b\ge c_\delta n$, hence every endpoint has probability at most $e^{-a_\delta n}$ for some $a_\delta>0$. A ball of radius $u$ contains at most $\binom{2n+u}{u}$ points, by encoding a walk by the multiplicities of its $2n$ signed labels. At $u=\lfloor\eta n\rfloor$ the logarithm of this bound divided by $n$ tends to zero as $\eta$ tends to zero, uniformly in the generating list. Choosing $\eta=\eta(\delta)>0$ small gives $\Pr(D_n\le\eta n)\le e^{-a_\delta n/2}$ for all sufficiently large $n$. This proves the equivalence.

## How far the walk already travels at every eligible prime

There is an explicit lower bound short of constant speed. Combining the prime rank estimate with the ball count above gives, uniformly at every sufficiently large prime and every multiplier of order at least $(\log_2 p)^2$,

```math
                  \mathbb E D_n\ \gg
                  \ n\,\frac{(\ln\ln n)^2}{(\ln n)^3}.
```

Here are the losses in this estimate. The finite-rank source theorem at width $n+1=\lceil\log_2p\rceil$ says that either the dissociated rank there is at least a fixed positive fraction of $n$, or there is a nontorsion algebraic unit of degree at most $n+1$ and logarithmic Mahler measure at most $C(b+1)/n$. Adding one site increases the rank by at most one. Dobrowolski's theorem gives a lower bound of order $(\ln\ln n/\ln n)^3$ on that measure, allowing a fixed positive minimum at bounded degrees. Hence $b\gg n(\ln\ln n/\ln n)^3$ in both cases. [Finite-rank source estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

For $u=\lfloor c_0 b/\ln(2n/b)\rfloor$, the ball estimate $\binom{2n+u}{u}\le(e(2n+u)/u)^u$ is at most $\exp(c_1 b/2)$ for sufficiently small absolute $c_0$, where $c_1=-\ln((1+e^{-1})/2)>0$. The point-mass bound $e^{-c_1 b}$ then gives $\Pr(D_n\le u)\le e^{-c_1 b/2}$. Substitution of the rank lower bound proves the displayed estimate and gives the same travel scale with probability tending to one. The factor multiplying $n$ still tends to zero.

## All sufficiently long path segments

Write $m_t=\mathbb E D_t$. If $2s\le2t$, take independent positions $U,U'$ with the $s$-step law, and an independent position $V$ with the $(t-s)$-step law. Symmetry gives $U-U'$ the $2s$-step law. The triangle inequality through zero applied to $U+V,U'+V$ gives $m_{2s}\le2m_t$. Thus $m_r\le2m_t+1$ for all $r\le t$, using the one-step bound for an odd $r$. Breaking an $n$-step path into blocks of size $t$ and a remainder gives

```math
       m_n\ \le\ (\lfloor n/t\rfloor+2)m_t+1,\qquad
       m_t\ \ge\ \frac{(m_n-1)t}{3n}\quad(1\le t\le n).
```

If $m_n\ge cn$ and $n\ge2/c$, then $m_t\ge ct/6$. Bounded differences gives $\Pr(D_t<ct/12)\le e^{-c^2t/288}$. Every contiguous segment has the same displacement law as a walk of its length. A union bound over at most $n(n+1)/2$ segments shows that, for any $A>0$, choosing $C>288(A+3)/c^2$ makes the probability of any failure on lengths $t\ge C\ln n$ at most $n^{-A}$ for all sufficiently large $n$. Conversely a path satisfying this distance condition with probability bounded below has $m_n\gg n$. Thus looking at the entire path imposes the same finite-group growth requirement.
