# Correlated choices from many binary blocks at the same prime

Write $w_x(a)=\sum_{j=0}^{b-1}a_jx^j$ for a binary word $a$ of length $b$ at $x\in\mathbb F_p^\times$. Fix $k\ge2$, arbitrary nonzero scalars $u_1,\ldots,u_k$, and a nonempty selection $`E_i\subseteq\{0,1\}^b`$ for each block. Put $M=(\prod_i|E_i|)^{1/k}$. From their Cartesian product keep any family $\Gamma$ of at least a fraction $\sigma>0$ of the tuples. Count the distinct sums

~~~math
 W=\left\{\sum_{i=1}^k u_i w_x(a_i):(a_1,\ldots,a_k)\in\Gamma\right\},
 \qquad \lambda_k=2k-\log_2\binom{2k}{k}.
~~~

At every prime the following implication holds:

~~~math
 \begin{gathered}
 \sum_{j=0}^{b-1}c_j x^j\ne0\quad
 \text{for every nonzero }c\in[-k,k]^b\cap\mathbb Z^b
 \\ \Longrightarrow\qquad |W|\ge \sigma^2 M^{\lambda_k}.             \tag{1}
 \end{gathered}
~~~

The hypothesis tests sums within **one** block. It imposes no restriction on additive relations between different scaled blocks. For full local selections the lower bound is $\sigma^2(4^k/\binom{2k}{k})^b$. When $u_i=x^{(i-1)b}$ and $kb\le n$, all these sums occur in the original width-$`n`$ binary word. Local selections can encode correlations among the bits of a block, and the family $\Gamma$ can impose further correlations between blocks.

## The moment estimate and its transfer

Kovač proved that the $k$-fold additive energy of any set $`E\subseteq\{0,1\}^b`$ is at most $|E|^{2k-\lambda_k}$, for every $k,b$. This energy counts ordered pairs of $k$-tuples having the same sum as integer vectors. The exponent is exact for the whole cube. Under the hypothesis of (1), a difference of two such sums vanishes at $x$ exactly when its vector vanishes over the integers. Multiplication by $u_i$ preserves all these equalities. [Kovač, Corollary 2](https://arxiv.org/pdf/2206.01591#page=1)

Let $\mu_i$ be the law of $u_iw_x(a_i)$ for a uniform $a_i\in E_i$. On the dual of the prime group use probability Haar measure and the unnormalized character transform of each probability law. Orthogonality and the cube estimate give $\int|\widehat\mu_i|^{2k}\le |E_i|^{-\lambda_k}$. For independent inputs with total law $\mu$, Hölder yields

~~~math
 \sum_z\mu(z)^2=\int\prod_{i=1}^k|\widehat\mu_i|^2
 \le\prod_{i=1}^k\left(\int|\widehat\mu_i|^{2k}\right)^{1/k}
 \le M^{-\lambda_k}.
~~~

The restricted tuples have total probability at least $\sigma$ before restriction. Cauchy–Schwarz gives $\sigma^2\le |W|\sum_z\mu(z)^2$, proving (1). The geometric mean permits different selection sizes on every block.

## Allowing many relations inside a block

There is an unconditional version of (1). Let $e$ be the smallest number of positions whose deletion leaves no nonzero relation with all coefficients in $[-k,k]$ on the remaining positions. Then, for all $p,x,b,k$ and the same arbitrary scalars and tuple restrictions,

~~~math
 |W|\ge \sigma^2
       \left(\prod_{i=1}^k \max(1,|E_i|/2^e)\right)^{\lambda_k/k}.     \tag{2}
~~~

One may replace $e$ by the rational dimension of the span of the bounded relation vectors in $\mathbb Z^b$. Indeed, that many coordinate rows determine a vector in the span uniquely. Deleting those coordinates leaves no relation of the prescribed size. For full local selections (2) reads $\sigma^2(4^k/\binom{2k}{k})^{b-e}$.

To prove (2), partition each selection $E$ by its digits at the deleted positions, writing $E_v$ for the nonempty slices. There are at most $2^e$ slices. Their unnormalized Fourier sums differ by characters from sums in the retained positions, where the cube energy theorem applies. Set $a=\lambda_k/(2k)$, so $0<a<1$. The triangle inequality in $L^{2k}$ followed by concavity gives

~~~math
 \|\widehat\mu_E\|_{2k}\le |E|^{-1}\sum_v |E_v|^{1-a}
                   \le (2^e/|E|)^a.
~~~

The left side is also at most one. Insert these bounds into the same Hölder and Cauchy–Schwarz argument. The proof permits different position lists and different deletion budgets $e_i$ in each block, replacing $e$ by $e_i$ in its own factor.

In particular, take $k$ fixed, $b=\lfloor n/k\rfloor$, consecutive blocks, and full local selections. If at least $\theta b$ positions can be retained in each block free of bounded relations, any fixed positive fraction of all block tuples yields

~~~math
              \ln |W|\ge
              \frac{\theta n}{k}\ln\!\left(\frac{4^k}{\binom{2k}{k}}\right)
                  - O_{k,\sigma}(1).
~~~

This gives a positive exponential rate for that class at every prime. The bound also permits different erased positions in each block. The needed uniform supply of retained positions for unrestricted multipliers remains open.

## Transferring an ordinary exponential rate through restrictions

The number $Y_n$ alone also supplies a deletion budget in (2). Fix $2\le k<p$, $b=\lfloor n/k\rfloor\ge1$, $s=n-kb$ and put

~~~math
 u=\frac{(\ln Y_n-s\ln2)_+}{kb\ln2},\qquad
 R=\frac{c b}{k^2}\,H_2^{-1}(u).
~~~

Here $H_2^{-1}$ is the inverse of the binary entropy in bits on $[0,1/2]$, and $c>0$ is absolute. At this same prime **at least $R$ positions in each block can be retained**. Consequently if $|E_i|\ge2^{b-l}$ for all $i$, then

~~~math
                    |W|\ge \sigma^2\,2^{\lambda_k (R-l)_+}.            \tag{3}
~~~

Indeed splitting the word into its $k$ complete blocks and the last $s$ bits gives $Y_n\le Y_b^k2^s$, hence $\log_2 Y_b\ge bu$. Choose the lexicographically least word for each endpoint of a block. By Sauer–Shelah, these $Y_b$ representatives shatter a set of at least $b H_2^{-1}(u)$ positions. Those powers have distinct binary subset sums. Otherwise choose a representative whose restriction to the shattered positions is the larger of two words with equal sum there. Replacing just that restriction contradicts lexicographic minimality. The finite proportional extraction theorem in $C_p$ retains at least $c/k^2$ of any such set free of nonzero relations with coefficients of magnitude at most $k$. Apply (2). [Finite extraction and explicit dependence on the digit bound](../2026-12-09/how-many-permutations-of-one-prime-power-list-recover-every-binary-word.md#extracting-positions-with-a-wider-digit-alphabet) · [Hare and Yang, proportional degree independence](https://arxiv.org/pdf/1808.03128#page=5)

For fixed $k$ and $0<\epsilon\le\ln2$, suppose $Y_n\ge e^{\epsilon n}$. At sufficiently large $n$, take $v=c k^{-2}H_2^{-1}(\epsilon/(2\ln2))$. Even after keeping only a fraction $2^{-vb/2}$ of each local alphabet and a further fraction $2^{-\lambda_k vb/8}$ of their joint tuples, (3) guarantees at least $2^{\lambda_k vb/4}$ different outputs. This holds for arbitrary nonzero scalings at the original prime. Conversely, any uniform exponential lower bound for all these choices includes consecutive blocks with all tuples retained, whose outputs are a subset of $S_n(x)$. Hence the ordinary exponential-growth assertion, with its original order threshold and prime-exception quantifiers, is equivalent to exponential growth for all these restricted choices at each fixed $k$, with constants allowed to depend on $k$ and the rate. The argument transfers a rate at each individual multiplier. Establishing such a rate uniformly remains open.

For two consecutive blocks this criterion has a simple constant. Let $r$ be the largest number of positions one can retain from the first $\lfloor n/2\rfloor$ powers so that their ternary sums, using digits $0,1,2$, are all distinct modulo $p$. Then any fraction $\sigma$ of the binary word pairs in the two blocks produces at least $\sigma^2(8/3)^r$ different endpoints. This is (2) with $k=2$, since $16/\binom42=8/3$. Conversely, for an exponential ordinary count the proportional extraction above forces $r$ to be at least a positive fraction of $n$. Thus it suffices to establish such a fraction in this one half-word with ternary digits, on the primes and at the multipliers required by the ordinary conjecture.

## How long a block is certified at every slow prime

Set $n=\lceil\log_2p\rceil$, let $Y_n$ count the distinct ordinary subset sums at $x$, and put $g=(\ln Y_n)/n$. Assume $\mathop{\mathrm{ord}}_p(x)\ge n$. There is an absolute $a>0$ such that whenever $p$ is sufficiently large and $g$ is sufficiently small, (1) holds for **every** pair of parameters in the simultaneous ranges

~~~math
 1\le b\le \exp\!\big(a g^{-1/3}\ln(1/g)\big),\qquad
 2\le k\le \exp\!\big(a g^{-1}\ln(1/g)\big).                          \tag{4}
~~~

There are no exceptional primes in (4). In fact the all-prime marking theorem supplies a nontorsion monic unit polynomial $P$ reducing to zero at $x$, of degree $d\ll ng/\ln(1/g)$ and log Mahler measure $H\le2g$. The degree estimate follows by taking the fixed accuracy exponent three in its inequality (1). Bounded-degree finiteness and Voutier's height bound give $\ln d\gg g^{-1/3}\ln(1/g)$ as $g\to0$. Indeed $\ln d/\ln\ln d\gg g^{-1/3}$, which gives first $\ln d\gg g^{-1/3}$ and then the extra logarithm. Hence $b\le d$ for small enough $a$. [All-prime degree and measure estimates](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's height bound](https://arxiv.org/abs/1211.3110)

For every nonzero coefficient vector in (1), its polynomial $C$ has degree below $d$ and cannot share a complex root with $P$. A modular zero at $x$ would make their nonzero integer resultant divisible by $p$. Multiplication over all roots of the monic $P$ bounds its log absolute value by $d\ln(kb)+(b-1)H$. The more precise finite condition $b\le d,\ d\ln(kb)+(b-1)H<\ln p$ thus suffices. In (4), $d\ln(kb)\ll an$ and $(b-1)H\le 2dg=o(n)$. Choosing $a$ small gives the required strict inequality since $\ln p/n\to\ln2$. This argument uses the same mark for every choice of $b,k,E_i,u_i$ and $\Gamma$.

## At the full degree of a marked unit

For every $0<\eta<1$, outside $O_\eta(X^\eta)$ primes up to $X$, at sufficiently small $g\le s(\eta)$ choose the witness with exact transfer on the original word. One can take **every** $b\le d$ and $k b\le n$ for the conclusion of (1) if $u_i=x^{s_i}$ correspond to disjoint width-$`b`$ intervals inside that word. To prove this, first work in the integral lattice $\mathbb Z[\alpha]$ at a root of $P$. Since $b\le d$, each local word is an injective linear image of a binary cube and all integer-vector sum equalities agree there. Scaling by $\alpha^{s_i}$ is invertible. Character orthogonality on the dual torus and the same Hölder argument prove the lower bound for the native image of $\Gamma$. All totals are binary words in the original $n$ positions. The exact transfer on this set preserves its image cardinality at $x$. This argument uses no bound on the moment order in terms of $g$. At **every** sufficiently large prime, the all-prime mark has at most $\exp(Cne^{-c/g})$ native values over each endpoint of a width-$`n`$ word. For that mark the same bound holds with the additional factor $\exp(-Cne^{-c/g})$ on the right of (1). [Exact transfer with prime-exception count](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime) · [All-prime bound on each fiber](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

In particular, take $b=d$ and $k=\lfloor n/d\rfloor$ in the exact-transfer case. If the geometric mean selection size is at least $2^{\theta d}$, with $0<\theta\le1$, then

~~~math
               |W|\ge \sigma^2
                    \left(\frac{4^k}{\binom{2k}{k}}\right)^{\theta d}.
~~~

Thus even selections exponentially sparse inside each local cube, followed by a joint restriction of fixed relative density, contribute at least $(\theta d/2)\ln(\pi k)+2\ln\sigma-O(d/k)$ to the log count, by Stirling's formula. A single counting theorem works at every number of blocks. This contribution can be $o(n)$ when $n/d$ grows, so it does not yet give a uniform exponential rate in the original width.
