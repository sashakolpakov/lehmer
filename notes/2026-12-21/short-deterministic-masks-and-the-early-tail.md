# Short deterministic masks and the early tail

Use the [random order experiment](when-one-power-becomes-hard-to-detect-in-random-order.md#a-stopping-time-in-the-prime-cycle) for $N\ge2$ powers of $x\ne0$ modulo a prime $p$. Let $m$ be the maximum size of a set of positions with distinct binary sums. Fix a position $i$ and write $y=x^i$. For any set $A$ of the other positions let $\nu_A$ be the law of a uniformly chosen subset sum on $A$, and put

~~~math
     O_y(A)=\sum_{z\bmod p}\min(\nu_A(z),\nu_A(z-y)).
~~~

If $A_k$ is the first $k$ positions in a uniform permutation of the other $N-1$ positions, then $V_k=1-O_y(A_k)$ and $T$ is the first $k$ with $V_k\le1/2$, with default $N$. Write

~~~math
            w=\min\{|A|:O_y(A)\ge1/2\},\qquad\min\varnothing=\infty .
~~~

**Theorem.** There is an absolute $C>1$ such that for every integer $0\le r<w$ and $0\le k<N$,

~~~math
              \boxed{\displaystyle
        \Pr(T\le k)\le \left(C^{r+1}\frac{k}{m}\right)^{r+1}.}         \tag{1}
~~~

For instance, if $m/k$ is sufficiently large and $k>0$, take $r+1$ to be the smaller of $w$ and $\lfloor\ln(m/k)/(2\ln C)\rfloor$. Then

~~~math
        \Pr(T\le k)\le
         \exp\!\left[-c\ln(m/k)\min\{w,\ln(m/k)\}\right]
~~~

for an absolute $c>0$. Any overlap requires a signed representation of $y$ on the mask. Thus exclusion of such representations on at most $r$ sites suffices in (1).

For finite $w$ and $w\le k<N$, a single attaining set gives

~~~math
               \Pr(T\le k)\ge\frac{\binom{k}{w}}{\binom{N-1}{w}} .
~~~

Indeed overlap increases weakly on adding positions by contraction of total variation under convolution. Consequently for bounded $w$ and $m\asymp N$, the exponent $w$ in (1) with $r=w-1$ is sharp.

## A cubic error after accounting for the opposite power

If $`\mathop{\mathrm{ord}}_p(x)\ge N`$, put $\epsilon_i=1$ if another position equals $-x^i$ in value and zero otherwise. Uniformly for $0\le k<N$,

~~~math
    \boxed{\displaystyle
      0\le \Pr(T\le k)-\epsilon_i\frac{k}{N-1}
                                     \ll (k/m)^3 .}                   \tag{2}
~~~

Indeed all the powers are distinct and $p$ is odd. The opposite position, if present, reaches overlap $1/2$ by itself. Conditional on avoiding it the sample is uniform on the remaining positions. On that list no single position attains the threshold. For two values $a,b$ from the list, the four words have sums $0,a,b,a+b$. Since $y\ne\pm a,\pm b$, only the two diagonals can give a difference $y$. Among $a+b,-a-b,a-b,b-a$ a nonzero $y$ occurs at most once, even if $a=-b$. Thus the overlap is at most $1/4$. Applying the sublist form of (1) below with $r=2$ proves (2), since the remaining list has size at least $N/3$ when $N\ge3$. Empty lists and the case $N=2$ follow directly.

## Forcing positions in an independent mask

Work on any nonempty list $J$ of $M$ other positions. Use $w_J$ for the least attaining size in this list. Let $A$ include each position of $J$ independently with probability $\rho$, and set

~~~math
             f(A)=\mathbf1_{\{O_y(A)\ge1/2\}},
             \qquad F(\rho)=\mathbb E_\rho f .
~~~

For each fixed $S\subseteq J$ of size $1\le s<w_J$,

~~~math
                \mathbb E_\rho f(A\cup S)\le 4^s\,2N\rho/m .          \tag{3}
~~~

To prove this, write $B=A\setminus S$. Cancel the common mass of $\nu_S$ and its translate by $y$. The two remaining measures have disjoint supports and equal total mass. Each is a sum of at most $2^s$ point masses of weight $2^{-s}$, allowing repeated points. After convolution with $\nu_B$, their overlap equals the increase $O_y(B\cup S)-O_y(S)$, because the cancelled measure contributes its full mass to both sides.

The overlap of the remaining sums is at most the sum of the overlaps over all pairs of their point masses after convolution. This follows pointwise from $\min(\sum a_i,\sum b_j)\le\sum_{i,j}\min(a_i,b_j)$ for nonnegative entries. Each pair contributes $2^{-s}O_z(B)$ for a **nonzero** shift $z$ fixed by the pair. By the [bound for any nonzero translation](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation), $\mathbb E O_z(B)\le 2N\rho/m$. The expected increase is therefore at most $`2^s\,2N\rho/m`$. For $s\ge1$ the starting overlap is a multiple of $2^{-s}$ strictly below $1/2$, so reaching the threshold requires an increase of at least $2^{-s}$. This proves (3) for $s\ge1$. For $s=0$ the direct bound is $F(\rho)\le4N\rho/m$, which we use in place of (3).

## Integrating the influence bound

Assume $1\le r<w_J$. If no set succeeds, the conclusion is immediate. Put

~~~math
       \rho_0=\frac{m}{N\,10^{6(r+1)}},\qquad
       \delta=4^{r+1}N\rho/m \qquad(0<\rho\le\rho_0).
~~~

By (3) and the empty-set estimate, $F(\rho)<\delta$, and forcing any set of at most $r$ coordinates to one leaves probability at most $\delta$. In particular $f$ is $(r,\delta)$-global in [Keevash, Lifshitz, Long and Minzer, Definition 4.1](https://arxiv.org/pdf/1906.05568#page=10). In the orthonormal expansion under the product law of bias $\rho$, [their Corollary 5.5](https://arxiv.org/pdf/1906.05568#page=12) gives

~~~math
              \sum_{|U|\le r}\widehat f_\rho(U)^2
                         \le 10^r\delta^{1/3}F(\rho).
~~~

Since $f$ is increasing and Boolean,

~~~math
      \rho(1-\rho)F'(\rho)=\sum_U |U|\,\widehat f_\rho(U)^2 .
~~~

Indeed, differentiating the product law sums the expected changes on switching one coordinate from zero to one. Each change equals its square. In the product basis of normalized centered coordinates, switching a coordinate removes that factor and divides by $\sqrt{\rho(1-\rho)}$, giving the identity by orthogonality. Parseval now yields

~~~math
       \rho\frac{F'(\rho)}{F(\rho)}
                      \ge(r+1)(1-10^r\delta^{1/3}).
~~~

Integrate with measure $d\rho/\rho$ up to $\rho_0$. The integrated error is at most $3(r+1)10^r(4^{r+1}10^{-6(r+1)})^{1/3}<1$. Thus

~~~math
                F(\rho)\le\mathrm e(\rho/\rho_0)^{r+1},
~~~

also trivially for $\rho>\rho_0$.

For $1\le k\le M/2$ take $\rho=2k/M$. The probability of at least $k$ sites is at least $1/6$ by the second moment bound, since the mean is $2k$ and the variance is at most $2k$. Conditional on the size the set is uniform, and success is increasing. Hence the probability for a uniform $k$-set in $J$ is at most $6F(\rho)$, giving

~~~math
        \Pr(O_y(A_k)\ge1/2)
                   \le\left(10^{8(r+1)}\frac{Nk}{Mm}\right)^{r+1}    \tag{4}
~~~

when $A_k$ is sampled from $J$. The estimate for $r=0$ follows from $F(\rho)\le4N\rho/m$. For $k>M/2$ the right side exceeds one, and for $k=0$ success is impossible. Taking $M=N-1$ gives (1), for example with $C=10^9$.

## The Abel sum and negative moments

For $G_i(z)$ from the [Abel comparison](when-one-power-becomes-hard-to-detect-in-random-order.md#the-abel-and-tauberian-comparisons), every integer $1\le l\le w$ gives

~~~math
     1-(1-z)G_i(z)=\mathbb E z^T
         \le l!\left(\frac{C^l}{m(1-z)}\right)^l
                                  \qquad(0\le z<1).
~~~

Indeed (1) with $r=l-1$ remains a trivial upper bound for $k\ge N$. Sum it with weights $(1-z)z^k$ using $k^l\le l!\binom{k+l}{l}$.

For any fixed $s>0$ with $w>s$, one also has $\mathbb E T^{-s}\asymp_s m^{-s}$. For the upper bound take $l=\lfloor s\rfloor+1$ and integrate (1) in the tail of $m/T$. The lower bound follows from Jensen's inequality and $\mathbb E T\ll m$ from the late tail. For fixed finite $w$ and $m\asymp N\to\infty$, the deterministic attaining set gives the precise transition

~~~math
         \mathbb E(m/T)^s\asymp
          \begin{cases}
             1 & s\lt w,
             \\ \ln m & s=w,
             \\ m^{s-w} & s>w .
          \end{cases}
~~~

Indeed the upper tail of $m/T$ at level $t\ge1$ is $O_w(t^{-w})$ and vanishes above $m$. For $1\le t\le m/(4w)$ the fixed-set lower bound at $k=\lfloor m/t\rfloor$ gives a matching lower bound of order $t^{-w}$, using probability one if $k=N$. Integrating against $s t^{s-1}$ gives the three cases.

In particular, under $`\mathop{\mathrm{ord}}_p(x)\ge N`$, even when $m/N$ is small, (2) gives

~~~math
        \mathbb E T^{-1}\asymp m^{-1}+\epsilon_i\frac{\ln N}{N},
        \qquad
        \mathbb E T^{-2}\asymp m^{-2}+\epsilon_i\frac1N .
~~~

Indeed the distribution function in (2) dominates $\epsilon_i$ times that of a uniform position in $1,\ldots,N-1$. The two corresponding moments give the second terms. For $s=1,2$ the remaining contribution to $\mathbb E T^{-s}$ is bounded above by

~~~math
       \sum_{k=1}^{N-1} \big(k^{-s}-(k+1)^{-s}\big)
                   \min\{1,C'(k/m)^3\}+N^{-s}\ll m^{-s}
~~~

by summation by parts and splitting at $m$. Jensen supplies the lower bound $\mathbb E T^{-s}\gg m^{-s}$ as before.
